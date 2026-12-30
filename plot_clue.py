#!/usr/bin/env python3
"""Plot the signals of CluE output directories.

usage: plot_clue.py [options] DIR [DIR ...]

Each DIR is a directory with a signal.csv written by CluE: an output directory,
or a structure_<n>, run_<k>, or orientation directory inside of one.

<DIR>/fig_signal.png (replaced if it exists)
  The real part of the highest-order signal, the column re_signal_<n> with the
  largest n.
  1D: against the total delay time of the pulse sequence: 2 tau for "hahn",
      2N tau for "cp-N", tau for "fid" and "free_evolution", 2 tau + 2 tau2
      for "refocused_hahn_echo", and the sum of all delays for a custom
      sequence. If a custom sequence has inverse delays, or the total does not
      increase along the signal, the delay that is varied is used instead.
  2D (tau and tau2 are both varied): as a color map over the two delay times,
      2 tau and 2 tau2 for "refocused_hahn_echo", tau and tau2 for a custom
      sequence. Contour lines are drawn at the values marked on the colorbar.
      The color map is viridis with red contour lines for a signal of one sign,
      and coolwarm centered at zero with black contour lines for a signal with
      both signs.

./fig_signals_<k>.png
  All 1D signals in one plot, in the current directory; k = 1, 2, ... is the
  lowest number that is not in use.

The pulse sequence and the unit of time are read from the clue_manifest.toml of
the output. Without it, the signal is plotted against tau, with a warning.

Scale of the signals
  Signals are plotted as saved: "gcce", and "cce" with a temperature, start at
  the zero-delay amplitude (about 0.008 for S = 1/2 at 1.2 T and 50 K), and the
  others start at 1. With --normalize, each signal is divided by the amplitude
  in the zero_delay.csv beside it before the real part is taken, so that all
  start at 1 (if the sequence has no fixed delays).

Options for all plots
  --font-size, --line-width (signals and contour lines), --fig-width,
  --fig-height, --dpi, and --format; --contour-levels and --contour-color are
  used for 2D plots. With --format pdf, for example, the files are named
  fig_signal.pdf and fig_signals_<k>.pdf. Write --contour-levels=-0.5,0,0.5,
  with "=", if the first level is negative.

Options for matplotlib
  --mpl-1d, --mpl-2d, and --mpl-all take one KEY=VALUE each and can be repeated:

    plot_clue.py --mpl-1d color=black --mpl-1d xlim=0,10 \\
      --mpl-2d cmap=magma --mpl-all title="My runs" DIR1 DIR2

  figsize and dpi are used for the figure; title, xlabel, ylabel, xlim, ylim,
  xscale, yscale, xticks, and yticks for the axes; every other key is passed to
  Axes.plot (1D) or Axes.pcolormesh (2D). They replace the defaults of this
  script. VALUE is read as a Python literal if it is one, and as text otherwise;
  a number that must be text needs quotes: --mpl-1d "color='0.5'". For their
  plot, they take precedence over the options for all plots.

From Python, the same options are keyword arguments:

    import plot_clue
    signal = plot_clue.load_signal('DIR1')        # Trace (1D) or Map (2D)
    plot_clue.plot_1d(signal, 'a.png', color='black', xlim=(0, 10))
    plot_clue.plot_2d(plot_clue.load_signal('DIR2'), 'b.png', cmap='magma')
    plot_clue.plot_all([signal], 'c.png', linewidth=1)
    plot_clue.plot_2d(plot_clue.load_signal('DIR2'), 'b.pdf', font_size=12,
      contour_levels=[0.2, 0.5], contour_color='white', line_width=0.8,
      fig_width=5, fig_height=4)
    plot_clue.plot_directory('DIR1', kwargs_1d={'color': 'black'},
      image_format='svg')
    plot_clue.load_signal('DIR1', normalize=True)  # also plot_directory()

Requires Python 3.11 or later, numpy, pandas, and matplotlib.
"""
import argparse
import ast
import io
import re
import sys
import tomllib
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

from matplotlib import cbook, pyplot as plt
from matplotlib.backend_bases import FigureCanvasBase
from matplotlib.collections import QuadMesh
from matplotlib.colors import is_color_like, to_rgba
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

SIGNAL_FILE = 'signal.csv'
ZERO_DELAY_FILE = 'zero_delay.csv'
MANIFEST_FILE = 'clue_manifest.toml'
# An orientation directory is <output>/structure_<n>/run_<k>/ori_<...>.
MAX_DEPTH = 3

TIME_UNITS = {1e-15: 'fs', 1e-12: 'ps', 1e-9: 'ns', 1e-6: 'μs', 1e-3: 'ms',
  1.0: 's'}

# Hues with adjacent colors that are distinguishable with color blindness.
COLORS = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17',
  '#6a4ce2', '#ec4647']
# After all colors are used, they repeat with the next line style.
LINE_STYLES = ['-', '--', ':', '-.']

CONTOUR_COLOR = 'tab:red'
# For signals with positive and negative values.
CONTOUR_COLOR_BOTH_SIGNS = 'black'
LINE_WIDTH = 1.8
CONTOUR_LINE_WIDTH = 1.0

Y_LABEL = 'Re(signal)'
Y_LABEL_NORMALIZED = 'Re(signal/V(0))'
# A combined plot of signals whose scales differ by more than this factor prints
# a hint to use --normalize.
MAX_SCALE_RATIO = 10
DPI = 200

# The options that are not passed to Axes.plot or Axes.pcolormesh.
FIGURE_OPTIONS = ('figsize', 'dpi')
AXES_OPTIONS = ('title', 'xlabel', 'ylabel', 'xlim', 'ylim', 'xscale', 'yscale',
  'xticks', 'yticks')
#-------------------------------------------------------------------------------
class PlotError(Exception):
  """A directory cannot be plotted."""
#-------------------------------------------------------------------------------
@dataclass
class Experiment:
  """The pulse sequence of a run, from its manifest.

  name is the variant of the Rust enum PulseSequence, or None if unknown.
  n_pi is the number of pi pulses of a CarrPurcell sequence. steps is the text
  of the steps of a Custom sequence. The increments are in seconds; unit is
  units.time in seconds, or None if unknown.
  """
  name: str | None = None
  n_pi: int = 0
  steps: str = ''
  unit: float | None = None
  number_timepoints: tuple = ()
  number_timepoints2: tuple = ()
  tau_increments: tuple = ()
  tau2_increments: tuple = ()
#-------------------------------------------------------------------------------
@dataclass
class Trace:
  """A 1D signal; x is in units of `unit` seconds.

  scale is the absolute value of the signal at zero delay, or None if unknown.
  """
  name: str
  x: np.ndarray
  y: np.ndarray
  x_label: str
  unit: float | None
  signal_label: str = Y_LABEL
  scale: float | None = None
#-------------------------------------------------------------------------------
@dataclass
class Map:
  """A 2D signal: z[j, i] is the signal at (x[i], y[j]).

  x and y are in units of `unit` seconds.
  """
  name: str
  x: np.ndarray
  y: np.ndarray
  z: np.ndarray
  x_label: str
  y_label: str
  unit: float | None
  signal_label: str = Y_LABEL
#-------------------------------------------------------------------------------
def warn(message):
  print(f'warning: {message}', file=sys.stderr)
#-------------------------------------------------------------------------------
def find_manifest(directory):
  """Return the manifest of the output that contains directory, or None."""
  path = directory.resolve()
  for candidate in [path, *path.parents][:MAX_DEPTH + 1]:
    if (candidate/MANIFEST_FILE).is_file():
      return candidate/MANIFEST_FILE
  return None
#-------------------------------------------------------------------------------
def read_experiment(manifest_file):
  """Read the pulse sequence from the manifest.

  config_fingerprint is the pretty-printed Debug text of the Rust Config, with
  its fields indented by four spaces.
  """
  try:
    with open(manifest_file, 'rb') as file:
      config = tomllib.load(file)['config_fingerprint']
  except (OSError, ValueError, KeyError) as err:
    raise PlotError(f'cannot read {manifest_file}: {err!r}') from err

  def field(name):
    # A value on several lines ends at the next line indented by four spaces.
    match = re.search(rf'^    {name}: (.*?),\n(?=    \w|\}})', config,
        re.MULTILINE | re.DOTALL)
    return match[1] if match else ''

  def numbers(name, kind):
    return tuple(kind(x) for x in re.findall(r'[-+.\w]+', field(name)))

  experiment = Experiment(
    number_timepoints=numbers('number_timepoints', int),
    number_timepoints2=numbers('number_timepoints2', int),
    tau_increments=numbers('tau_increments', float),
    tau2_increments=numbers('tau2_increments', float))

  unit = re.search(r'Some\(\s*([^\s,]+)', field('unit_of_time_to_seconds'))
  if unit:
    experiment.unit = float(unit[1])

  sequence = re.match(r'Some\(\s*(\w+)(.*)', field('pulse_sequence'), re.DOTALL)
  if sequence:
    experiment.name = sequence[1]
    if experiment.name == 'CarrPurcell':
      experiment.n_pi = int(re.search(r'\d+', sequence[2])[0])
    elif experiment.name == 'Custom':
      experiment.steps = sequence[2]
  return experiment
#-------------------------------------------------------------------------------
def read_zero_delay(directory):
  """Return the zero-delay amplitude (complex) and its tolerance.

  Returns None if there is no zero_delay.csv.
  """
  file = directory/ZERO_DELAY_FILE
  if not file.is_file():
    return None
  try:
    data = pd.read_csv(file)
    real, imag, tolerance = (float(data[column].item())
      for column in ['re_zero_delay', 'im_zero_delay', 'tolerance'])
  except (OSError, KeyError, ValueError) as err:
    raise PlotError(f'cannot read {file}: {err}') from err
  return complex(real, imag), tolerance
#-------------------------------------------------------------------------------
def read_signal(directory, amplitude=None):
  """Return tau, tau2, and the real part of the highest-order signal.

  With amplitude, the signal is divided by it before the real part is taken.
  """
  file = directory/SIGNAL_FILE
  if not file.is_file():
    raise PlotError(f'there is no {SIGNAL_FILE}')
  try:
    data = pd.read_csv(file)
  except (OSError, ValueError) as err:
    raise PlotError(f'cannot read {file}: {err}') from err

  orders = [int(match[1]) for column in data.columns
    if (match := re.fullmatch(r're_signal_(\d+)', column))]
  if not orders or 'tau' not in data or 'tau2' not in data:
    raise PlotError(f'{file} needs the columns tau, tau2, and re_signal_<n>; '
      'files written before CluE 1.0.0 do not have them')
  if data.empty:
    raise PlotError(f'{file} has no time points')

  def values(column):
    return data[column].to_numpy(dtype=float)

  order = max(orders)
  try:
    signal = values(f're_signal_{order}')
    if amplitude is not None:
      signal = ((signal + 1j*values(f'im_signal_{order}'))/amplitude).real
    return values('tau'), values('tau2'), signal
  except KeyError as err:
    raise PlotError(f'{file} has no column {err}') from err
  except ValueError as err:
    raise PlotError(f'{file}: {err}') from err
#-------------------------------------------------------------------------------
def delay_factors(experiment):
  """Return how often a named sequence has the delays tau and tau2."""
  if experiment.name == 'RefocusedHahnEcho':
    return 2, 2
  if experiment.name == 'CarrPurcell' and experiment.n_pi > 0:
    return 2*experiment.n_pi, 0
  return 1, 0
#-------------------------------------------------------------------------------
def delay_label(factor, symbol):
  return f'${factor if factor != 1 else ""}{symbol}$'
#-------------------------------------------------------------------------------
def custom_total_delay(experiment, tau, tau2):
  """Return the sum of the delays of a custom sequence at each point.

  Returns None if there are inverse delays, which make the total ambiguous.
  This follows get_custom_delays() in src/signal/decoherence_time.rs: a fixed
  delay is a multiple of the increment it names, or else of the increment of
  the segment of the point.
  """
  # Points are saved with tau in the outer loop and tau2 in the inner loop.
  n, n2 = experiment.number_timepoints, experiment.number_timepoints2
  segment = np.repeat(np.repeat(np.arange(len(n)), n), sum(n2))
  segment2 = np.tile(np.repeat(np.arange(len(n2)), n2), sum(n))
  if experiment.unit is None or len(segment) != len(tau):
    return None

  total = np.zeros(len(tau))
  for step in re.finditer(
      r'\b(?:(Inv)?Tau(2?)Delay\b'
      r'|FixedDelay(2?)\(\s*(-?\d+),\s*(?:None|Some\(\s*(\d+)))',
      experiment.steps):
    inverse, is_tau2, is_fixed2, number, index = step.groups()
    if inverse or (number and int(number) < 0):
      return None
    if number is None:
      total += tau2 if is_tau2 else tau
      continue
    increments = np.array(experiment.tau2_increments if is_fixed2
      else experiment.tau_increments)/experiment.unit
    segments = segment2 if is_fixed2 else segment
    total += int(number)*increments[segments if index is None else int(index)]
  return total
#-------------------------------------------------------------------------------
def delay_axis(experiment, tau, tau2):
  """Return the x values of a 1D signal and their label."""
  if experiment.name == 'Custom':
    total = custom_total_delay(experiment, tau, tau2)
    label = 'total delay time'
  else:
    factor, factor2 = delay_factors(experiment)
    total = factor*tau + factor2*tau2
    label = delay_label(factor, r'\tau')
    if factor2 and np.any(tau2 != 0):
      label += ' + ' + delay_label(factor2, r'\tau_2')

  if total is not None and np.all(np.diff(total) > 0):
    return total, label
  if np.ptp(tau2) > 0:
    return tau2, delay_label(1, r'\tau_2')
  return tau, delay_label(1, r'\tau')
#-------------------------------------------------------------------------------
def with_unit(label, unit):
  if unit is None:
    return label
  return f'{label} ({TIME_UNITS.get(unit, f"{unit:g} s")})'
#-------------------------------------------------------------------------------
def style_axes(ax):
  ax.spines[['top', 'right']].set_visible(False)
  ax.grid(False)
#-------------------------------------------------------------------------------
def split_options(kwargs, artist):
  """Split the options for matplotlib into those of figure, axes, and artist.

  Aliases of the artist class, such as lw, are replaced by their full names, so
  that they replace the defaults.
  """
  figure = {k: v for k, v in kwargs.items() if k in FIGURE_OPTIONS}
  axes = {k: v for k, v in kwargs.items() if k in AXES_OPTIONS}
  other = {k: v for k, v in kwargs.items() if k not in figure and k not in axes}
  return figure, axes, cbook.normalize_kwargs(other, artist)
#-------------------------------------------------------------------------------
@contextmanager
def new_figure(size, options, font_size, fig_width, fig_height):
  """Make a figure and its axes, and close the figure at the end.

  size is the default (width, height) in inches; options are those of
  matplotlib for the figure. The font size is that of the axis labels; the
  other text scales with it.
  """
  size = (size[0] if fig_width is None else fig_width,
    size[1] if fig_height is None else fig_height)
  with plt.rc_context({} if font_size is None else {'font.size': font_size}):
    fig, ax = plt.subplots(**({'figsize': size, 'layout': 'constrained'}
      | options))
    try:
      yield fig, ax
    finally:
      plt.close(fig)
#-------------------------------------------------------------------------------
def draw_trace(ax, x, y, **kwargs):
  """Draw a line; kwargs are passed to Axes.plot."""
  # A line through a single point is invisible.
  defaults = {'linewidth': LINE_WIDTH, 'marker': 'o' if len(x) == 1 else None}
  ax.plot(x, y, **(defaults | kwargs))
#-------------------------------------------------------------------------------
def plot_1d(trace, file, /, *, font_size=None, line_width=None, fig_width=None,
    fig_height=None, **kwargs):
  """Plot a Trace to file, whose extension sets the image format.

  fig_width and fig_height are in inches; kwargs are options for matplotlib
  (see the top).
  """
  figure, axes, line = split_options(kwargs, Line2D)
  dpi = figure.pop('dpi', DPI)
  defaults = {'color': COLORS[0],
    'linewidth': LINE_WIDTH if line_width is None else line_width}

  with new_figure((6, 4), figure, font_size, fig_width, fig_height) \
      as (fig, ax):
    draw_trace(ax, trace.x, trace.y, **(defaults | line))
    style_axes(ax)
    ax.set(**({'xlabel': with_unit(trace.x_label, trace.unit),
      'ylabel': trace.signal_label} | axes))
    fig.savefig(file, dpi=dpi)
#-------------------------------------------------------------------------------
def draw_contours(ax, colorbar, signal, levels, color, line_width):
  """Draw contour lines of a Map, and mark their values on the colorbar.

  Without levels, the values are the ticks of the colorbar. Only values within
  the signal and the color range are used. The marks are lines across the whole
  colorbar.
  """
  values = np.unique(colorbar.get_ticks() if levels is None else levels)
  low, high = np.nanmin(signal.z), np.nanmax(signal.z)
  inside = ((values > max(low, colorbar.vmin))
    & (values < min(high, colorbar.vmax)))
  if levels is not None and not np.all(inside):
    outside = ', '.join(f'{value:g}' for value in values[~inside])
    warn(f'{signal.name}: no contour lines at {outside}: not within the signal '
      f'({low:g} to {high:g}) and the color range')
  values = values[inside]
  if len(values) == 0:
    return
  color = to_rgba(color)
  ax.contour(signal.x, signal.y, signal.z, levels=values, colors=[color],
    linewidths=line_width, linestyles='solid')
  # Colorbar.add_lines() interpolates, so it is not exact for nonlinear norms.
  for value in values:
    colorbar.ax.axhline(value, color=color, linewidth=line_width)
  colorbar.set_ticks(values)
  colorbar.ax.tick_params(which='both', length=0)
  colorbar.minorticks_off()
#-------------------------------------------------------------------------------
def plot_2d(signal, file, /, *, contour_levels=None, contour_color=None,
    font_size=None, line_width=None, fig_width=None, fig_height=None, **kwargs):
  """Plot a Map to file, whose extension sets the image format.

  contour_levels is a list of signal values; line_width is that of the contour
  lines. fig_width and fig_height are in inches; kwargs are options for
  matplotlib (see the top).
  """
  figure, axes, mesh_options = split_options(kwargs, QuadMesh)
  dpi = figure.pop('dpi', DPI)

  # "nearest" centers each cell on its point, also for unequal time steps.
  defaults = {'cmap': 'viridis', 'shading': 'nearest', 'rasterized': True}
  # Rounding errors around zero do not count as a second sign.
  limit = np.nanmax(np.abs(signal.z))
  both_signs = (np.nanmin(signal.z) < -1e-12*limit
    and np.nanmax(signal.z) > 1e-12*limit)
  if both_signs and 'cmap' not in mesh_options:
    defaults['cmap'] = 'coolwarm'
    # The neutral color is zero. matplotlib does not accept limits with a norm.
    if mesh_options.get('norm') is None:
      defaults |= {'vmin': -limit, 'vmax': limit}
  if contour_color is None:
    contour_color = CONTOUR_COLOR_BOTH_SIGNS if both_signs else CONTOUR_COLOR
  if line_width is None:
    line_width = CONTOUR_LINE_WIDTH

  with new_figure((6, 4.8), figure, font_size, fig_width, fig_height) \
      as (fig, ax):
    mesh = ax.pcolormesh(signal.x, signal.y, signal.z,
      **(defaults | mesh_options))
    colorbar = fig.colorbar(mesh, ax=ax, label=signal.signal_label)
    draw_contours(ax, colorbar, signal, contour_levels, contour_color,
      line_width)
    ax.set(**({'xlabel': with_unit(signal.x_label, signal.unit),
      'ylabel': with_unit(signal.y_label, signal.unit)} | axes))
    fig.savefig(file, dpi=dpi)
#-------------------------------------------------------------------------------
def plot_all(traces, file=None, /, *, image_format='png', font_size=None,
    line_width=None, fig_width=None, fig_height=None, **kwargs):
  """Plot several Traces together and return the name of the file.

  Without file, it is fig_signals_<k>.<image_format> in the current directory,
  with the lowest k = 1, 2, ... that is not in use; otherwise, the extension of
  file sets the image format. fig_width and fig_height are in inches; kwargs are
  options for matplotlib (see the top); those of the lines are used for every
  line.
  """
  if not traces:
    raise PlotError('there are no 1D signals to plot together')
  figure, axes, line = split_options(kwargs, Line2D)
  dpi = figure.pop('dpi', DPI)

  units = {trace.unit for trace in traces}
  unit = traces[0].unit
  if None in units and len(units) > 1:
    unit = None
    warn('the unit of time of some signals is unknown; the times in the '
      'combined plot are not converted to a common unit')

  # A signal that is zero at zero delay has no scale.
  scales = [trace.scale for trace in traces if trace.scale]
  if scales and max(scales) > MAX_SCALE_RATIO*min(scales):
    warn('the signals of the combined plot have different scales: they start '
      f'at values from {min(scales):.2g} to {max(scales):.2g}; use --normalize '
      '(normalize=True) to divide each by its zero-delay amplitude')

  signal_labels = {trace.signal_label for trace in traces}
  signal_label = signal_labels.pop() if len(signal_labels) == 1 else Y_LABEL

  same_label = len({trace.x_label for trace in traces}) == 1

  # The legend is below the axes, so that long directory names do not cover the
  # signals; each of its rows adds to the height of the figure.
  row = 0.02*(10 if font_size is None else font_size)
  size = (7, 4.2 + row*len(traces))
  with new_figure(size, figure, font_size, fig_width, fig_height) as (fig, ax):
    for i, trace in enumerate(traces):
      x = trace.x if unit is None else trace.x*(trace.unit/unit)
      name = trace.name if same_label else f'{trace.name}: {trace.x_label}'
      defaults = {'label': name, 'color': COLORS[i % len(COLORS)],
        'linestyle': LINE_STYLES[i//len(COLORS) % len(LINE_STYLES)],
        'linewidth': LINE_WIDTH if line_width is None else line_width}
      draw_trace(ax, x, trace.y, **(defaults | line))
    style_axes(ax)
    x_label = traces[0].x_label if same_label else 'delay time'
    ax.set(**({'xlabel': with_unit(x_label, unit), 'ylabel': signal_label}
      | axes))
    fig.legend(loc='outside lower center', frameon=False, fontsize='small')

    if file is not None:
      fig.savefig(file, dpi=dpi)
      return Path(file)
    # Drawn before the file is created, so that an error leaves no empty file.
    image = io.BytesIO()
    fig.savefig(image, dpi=dpi, format=image_format)

  k = 1
  while True:
    file = Path(f'fig_signals_{k}.{image_format}')
    try:
      # Mode "x" fails if the file exists, so nothing is overwritten.
      with open(file, 'xb') as out:
        out.write(image.getvalue())
      return file
    except FileExistsError:
      k += 1
#-------------------------------------------------------------------------------
def make_map(name, experiment, tau, tau2, signal, signal_label):
  """Return the Map of a signal with both delays varied."""
  try:
    grid = pd.DataFrame({'tau': tau, 'tau2': tau2, 'signal': signal}).pivot(
      index='tau2', columns='tau', values='signal')
  except ValueError as err:
    raise PlotError(f'a pair (tau, tau2) is repeated: {err}') from err
  if grid.size != len(signal):
    raise PlotError('the points (tau, tau2) do not form a grid')

  factor, factor2 = delay_factors(experiment)
  factor2 = factor2 or 1
  return Map(name, factor*grid.columns.to_numpy(),
    factor2*grid.index.to_numpy(), grid.to_numpy(),
    delay_label(factor, r'\tau'), delay_label(factor2, r'\tau_2'),
    experiment.unit, signal_label)
#-------------------------------------------------------------------------------
def load_signal(directory, normalize=False):
  """Return the highest-order signal of directory: a Trace (1D) or Map (2D).

  With normalize, the signal is divided by its zero-delay amplitude.
  """
  directory = Path(directory)
  amplitude, scale, signal_label = None, None, Y_LABEL
  if normalize:
    zero_delay = read_zero_delay(directory)
    if zero_delay is None:
      raise PlotError(f'there is no {ZERO_DELAY_FILE}, so the scale of the '
        'signal is unknown, and it cannot be normalized')
    amplitude, tolerance = zero_delay
    if not abs(amplitude) > tolerance:
      raise PlotError(f'the zero-delay amplitude in {ZERO_DELAY_FILE} is zero '
        f'({abs(amplitude):.2g} with the tolerance {tolerance:.2g}), so the '
        'signal cannot be normalized')
    scale, signal_label = 1.0, Y_LABEL_NORMALIZED
  else:
    # The scale is only used for a hint, so a file that is missing, or cannot be
    # read, is no error.
    try:
      zero_delay = read_zero_delay(directory)
    except PlotError:
      zero_delay = None
    if zero_delay is not None and abs(zero_delay[0]) > zero_delay[1]:
      scale = abs(zero_delay[0])
  tau, tau2, signal = read_signal(directory, amplitude)

  manifest_file = find_manifest(directory)
  experiment = read_experiment(manifest_file) if manifest_file else Experiment()
  if experiment.name is None:
    warn(f'{directory}: the pulse sequence is unknown (no {MANIFEST_FILE} with '
      'a pulse sequence); the signal is plotted against tau, not the total '
      'delay time')

  # The "$" of a directory name would start math text in the legend.
  name = str(directory).replace('$', r'\$')
  if np.ptp(tau) > 0 and np.ptp(tau2) > 0:
    return make_map(name, experiment, tau, tau2, signal, signal_label)
  x, label = delay_axis(experiment, tau, tau2)
  return Trace(name, x, signal, label, experiment.unit, signal_label, scale)
#-------------------------------------------------------------------------------
def plot_directory(directory, kwargs_1d=None, kwargs_2d=None,
    image_format='png', normalize=False):
  """Write fig_signal.<image_format> in directory; return the Trace or Map.

  kwargs_1d and kwargs_2d are the keyword arguments of plot_1d() and plot_2d();
  the one for the kind of the signal is used. With normalize, the signal is
  divided by its zero-delay amplitude.
  """
  signal = load_signal(directory, normalize)
  file = Path(directory)/f'fig_signal.{image_format}'
  if isinstance(signal, Map):
    plot_2d(signal, file, **(kwargs_2d or {}))
  else:
    plot_1d(signal, file, **(kwargs_1d or {}))
  print(file)
  return signal
#-------------------------------------------------------------------------------
def parse_option(text):
  """Parse KEY=VALUE; VALUE is a Python literal, or else text."""
  key, equals, value = text.partition('=')
  key = key.strip()
  if not equals or not key.isidentifier():
    raise argparse.ArgumentTypeError(f'"{text}" is not of the form KEY=VALUE')
  try:
    return key, ast.literal_eval(value.strip())
  except (ValueError, SyntaxError, TypeError):
    return key, value
#-------------------------------------------------------------------------------
def positive_number(text):
  try:
    value = float(text)
  except ValueError:
    value = 0.0
  if not 0 < value < float('inf'):
    raise argparse.ArgumentTypeError(f'"{text}" is not a positive number')
  return value
#-------------------------------------------------------------------------------
def parse_levels(text):
  """Parse a comma-separated list of numbers."""
  try:
    levels = [float(value) for value in text.split(',')]
  except ValueError:
    levels = []
  if not levels or not np.all(np.isfinite(levels)):
    raise argparse.ArgumentTypeError(
      f'"{text}" is not a list of numbers such as 0.2,0.5')
  return levels
#-------------------------------------------------------------------------------
def parse_color(text):
  if not is_color_like(text):
    raise argparse.ArgumentTypeError(f'"{text}" is not a color of matplotlib')
  return text
#-------------------------------------------------------------------------------
def main():
  # Only files are written, so no display is needed.
  plt.switch_backend('Agg')

  parser = argparse.ArgumentParser(description=__doc__,
    usage='%(prog)s [options] DIR [DIR ...]',
    formatter_class=argparse.RawDescriptionHelpFormatter)
  parser.add_argument('directories', metavar='DIR', type=Path, nargs='+',
    help=f'directory with a {SIGNAL_FILE}')
  parser.add_argument('--normalize', action='store_true',
    help=f'divide each signal by its zero-delay amplitude ({ZERO_DELAY_FILE})')
  parser.add_argument('--contour-levels', metavar='V1,V2,...',
    type=parse_levels, help='signal values of the contour lines of 2D plots')
  parser.add_argument('--contour-color', metavar='COLOR', type=parse_color,
    help='color of the contour lines and their marks on the colorbar')
  parser.add_argument('--font-size', metavar='POINTS', type=positive_number,
    help='font size of the axis labels; the other text scales with it')
  parser.add_argument('--line-width', metavar='POINTS', type=positive_number,
    help=f'width of the signal lines (default {LINE_WIDTH}) and the contour '
      f'lines (default {CONTOUR_LINE_WIDTH})')
  parser.add_argument('--fig-width', metavar='INCHES', type=positive_number,
    help='width of the figures')
  parser.add_argument('--fig-height', metavar='INCHES', type=positive_number,
    help='height of the figures')
  parser.add_argument('--dpi', type=positive_number,
    help=f'resolution of png and other pixel images (default {DPI})')
  parser.add_argument('--format', default='png', type=str.lower,
    choices=sorted(FigureCanvasBase.get_supported_filetypes()),
    help='image format (default png)')
  for flags, dest, plot in [
      (('--mpl-1d', '--mpl--1d'), 'mpl_1d', 'the plots of 1D signals'),
      (('--mpl-2d',), 'mpl_2d', 'the plots of 2D signals'),
      (('--mpl-all',), 'mpl_all', 'the combined plot fig_signals_<k>')]:
    parser.add_argument(*flags, dest=dest, metavar='KEY=VALUE',
      type=parse_option, action='append', default=[],
      help=f'option for matplotlib for {plot}; can be repeated')
  args = parser.parse_args()

  def given(*names):
    return {name: getattr(args, name) for name in names
      if getattr(args, name) is not None}

  # The options of --mpl-... take precedence.
  common = given('font_size', 'line_width', 'fig_width', 'fig_height', 'dpi')
  kwargs_1d = common | dict(args.mpl_1d)
  kwargs_2d = (common | given('contour_levels', 'contour_color')
    | dict(args.mpl_2d))
  kwargs_all = {'image_format': args.format} | common | dict(args.mpl_all)

  def option_error(flag, mpl_options, err):
    # Without options, the error is not one of the user's input.
    if not mpl_options:
      raise err
    parser.error(f'matplotlib does not accept the options of {flag}: {err}')

  # A directory that is given twice is plotted once.
  directories = {}
  for path in args.directories:
    directories.setdefault(path.resolve(), path)

  traces = []
  failed = False
  for directory in directories.values():
    try:
      signal = plot_directory(directory, kwargs_1d, kwargs_2d, args.format,
        args.normalize)
    except (PlotError, OSError) as err:
      print(f'error: {directory}: {err}', file=sys.stderr)
      failed = True
      continue
    except (AttributeError, TypeError, ValueError) as err:
      option_error('--mpl-1d or --mpl-2d', args.mpl_1d or args.mpl_2d, err)
    if isinstance(signal, Trace):
      traces.append(signal)

  if traces:
    try:
      print(plot_all(traces, **kwargs_all))
    except (AttributeError, TypeError, ValueError) as err:
      option_error('--mpl-all', args.mpl_all, err)
  return 1 if failed else 0
#-------------------------------------------------------------------------------
if __name__ == '__main__':
  sys.exit(main())
