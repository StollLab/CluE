// Integration tests of the gCCE for each matrix element of the detection 
// operator, and of the resonant part of "S+", "S-", "Sx" and "Sy" in the Zeeman
// frame (plan_norm.md, step 5). They run the clue_oxide binary as a subprocess,
// so that no other test shares the output log.
use clue_oxide::signal::load_csv_to_vec_signals;
use clue_oxide::signal::zero_delay::load_zero_delay;

use num_complex::Complex;
use std::path::{Path,PathBuf};
use std::process::Command;

type Signals = Vec::<Vec::<Complex::<f64>>>;

// S = 1 with the zero-field splitting D = 15 GHz along z.
const TRIPLET: &str = "multiplicity = 3
transition = [0, 1]
zerofield.values = [-5000.0, -5000.0, 10000.0]
zerofield.axes.x = [1.0, 0.0, 0.0]
zerofield.axes.y = [0.0, 1.0, 0.0]";
const ANISOTROPIC_G: &str = "g_matrix.values = [1.0, 1.0, 6.0]
g_matrix.axes.x = [1.0, 0.0, 0.0]
g_matrix.axes.y = [0.0, 1.0, 0.0]";
// Directions off the axes, with their weights.
const FIELDS: [[f64;4]; 4] = [[0.48, 0.60, 0.64, 0.4], [0.36, 0.48, -0.80, 0.3],
  [-0.96, 0.0, 0.28, 0.2], [0.0, 0.28, 0.96, 0.1]];
const PROTONS: [[f64;3]; 3] = [[2.2, 1.0, 1.5], [3.3, -0.4, 1.9], 
  [1.4, 2.4, 2.3]];

//------------------------------------------------------------------------------
// The input of an electron with three protons.
struct Input<'a>{
  name: &'a str,
  // The lines of [central_spin] without the position.
  central_spin: String,
  // A toml value.
  sequence: &'a str,
  field: f64,
  // The directions of the field with their weights.
  orientations: Vec::<[f64;4]>,
  protons: [[f64;3]; 3],
  ensemble: bool,
  max_cluster_size: usize,
  // The lines of [output] without the directory.
  output: &'a str,
}
impl<'a> Input<'a>{
  //----------------------------------------------------------------------------
  fn new(name: &'a str, central_spin: &str) -> Self{
    Input{
      name,
      central_spin: central_spin.to_string(),
      sequence: "\"hahn\"",
      field: 1.2,
      orientations: FIELDS.to_vec(),
      protons: PROTONS,
      ensemble: true,
      max_cluster_size: 2,
      output: "",
    }
  }
  //----------------------------------------------------------------------------
  // This function writes the input to an empty directory, which it returns.
  fn write(&self) -> PathBuf{
    let dir = std::env::temp_dir().join(format!(
          "clue_oxide_int_test_elements_{}_{}", self.name, std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let pdb = self.protons.iter().enumerate().map(|(i, r)| format!(
          "HETATM{:5}  H{}  LIG A{:4}    {:8.3}{:8.3}{:8.3}  1.00  0.00           H\n",
          i + 1, i + 1, i + 1, r[0], r[1], r[2])).collect::<String>();
    std::fs::write(dir.join("h3.pdb"), pdb).unwrap();
    std::fs::write(dir.join("input.toml"), format!(r##"
[structure]
file = "h3.pdb"
radius = 100
infer_bonds = false
[central_spin]
position = [0.0, 0.0, 0.0]
{}
[conditions]
magnetic_field = {:?}
temperature = 50
[pulse_sequence]
sequence = {}
number_timepoints = [21]
tau_increments = [0.05]
[cluster_expansion]
method = "gcce"
max_cluster_size = {}
ensemble = {}
[orientations]
grid = "vector_grid"
vector_grid = {:?}
[run]
rng_seed = 1
[output]
directory = "out"
{}
"##, self.central_spin, self.field, self.sequence, self.max_cluster_size, 
      self.ensemble, self.orientations, self.output)).unwrap();
    dir
  }
  //----------------------------------------------------------------------------
  // This function runs the input and returns the averaged signals of all 
  // orders, the zero-delay amplitude, and the terminal output.
  fn run(&self) -> (Signals, Complex::<f64>, String){
    let dir = self.write();
    let text = run_in(&dir);
    let signals = read_signals(&dir.join("out/signal.csv"));
    let a = load_zero_delay(dir.join("out/zero_delay.csv").to_str().unwrap())
      .unwrap().amplitude;
    std::fs::remove_dir_all(&dir).unwrap();
    (signals, a, text)
  }
  //----------------------------------------------------------------------------
}
//------------------------------------------------------------------------------
fn run_in(dir: &Path) -> String{
  let output = Command::new(env!("CARGO_BIN_EXE_clue_oxide"))
    .arg("input.toml").current_dir(dir).output().unwrap();
  let text = format!("{}{}", String::from_utf8(output.stdout).unwrap(),
      String::from_utf8(output.stderr).unwrap());
  assert!(output.status.success(), "{}", text);
  text
}
//------------------------------------------------------------------------------
fn read_signals(file: &Path) -> Signals{
  load_csv_to_vec_signals(file.to_str().unwrap()).unwrap().1.into_iter()
    .map(|s| s.data).collect()
}
//------------------------------------------------------------------------------
// The largest |f(a) - b| over all orders and points.
fn max_difference(a: &Signals, b: &Signals, 
    f: impl Fn(Complex::<f64>) -> Complex::<f64>) -> f64
{
  assert_eq!((a.len(), a[0].len()), (b.len(), b[0].len()));
  a.iter().flatten().zip(b.iter().flatten()).map(|(v, w)| (f(*v) - w).norm())
    .fold(0.0, f64::max)
}
fn same(v: Complex::<f64>) -> Complex::<f64>{ v }
//------------------------------------------------------------------------------
// "Sx" and "Sy" have two matrix elements, and their signals are the real and
// the imaginary part of that of "S+", at every order. In one CCE product of 
// both elements, they were not, for a sampled bath. The FID has an imaginary 
// part, since the resonance frequencies differ from their mean.
#[test]
fn int_test_sx_and_sy_are_parts_of_s_plus(){
  for (spin_name, frame, spin, field) in [("half", "eigen", "", 1.2),
    ("half_zeeman", "zeeman", ANISOTROPIC_G, 1.2), 
    ("triplet", "eigen", TRIPLET, 1.2),
    ("triplet_zeeman", "zeeman", TRIPLET, 0.34)]
  {
    for (sequence_name, sequence) in [("hahn", "\"hahn\""), ("fid", "\"fid\"")]{
      let run = |operator: &str|{
        let name = format!("parts_{}_{}_{}", spin_name, sequence_name, 
            operator);
        Input{sequence, ensemble: false, field, ..Input::new(&name, &format!(
              "{}\nframe = \"{}\"\ndensity_matrix = \"thermal\"\n\
detection_operator = \"{}\"", spin, frame, operator))}.run()
      };
      let (plus, a, _) = run("S+");
      let (x, a_x, _) = run("Sx");
      let (y, a_y, _) = run("Sy");
      let tolerance = 1e-10*a.norm();
      assert!(a.norm() > 1e-3);
      assert!((a_x - a.re).norm() < tolerance && (a_y - a.im).norm() < tolerance);
      let real = max_difference(&plus, &x, |v| v.re.into());
      let imaginary = max_difference(&plus, &y, |v| v.im.into());
      assert!(real < tolerance && imaginary < tolerance, "{} {}: {} {}", 
          spin_name, sequence_name, real, imaginary);
      // The bath contributes, and "Sy" is not zero.
      assert!(max_difference(&vec![plus[0].clone()], &vec![plus[2].clone()], 
            same) > 1e-2*a.norm());
      let max_y = y[2].iter().map(|v| v.norm()).fold(0.0, f64::max);
      assert!(max_y > 1e-3*a.norm(), "{} {}", spin_name, max_y/a.norm());
    }
  }
}
//------------------------------------------------------------------------------
// The signal is linear in D: that of a matrix D is Σ_ij D_ij times that of 
// detection_operator = [i, j], at every order. In the eigen frame, the matrix
// index is 1 - level for S = 1/2. The state has different populations and a
// coherence, so that all elements have a signal.
#[test]
fn int_test_signal_is_linear_in_the_detection_operator(){
  let sequence = r#"[["pulse","pi/2"], ["delay","tau"], ["detect"]]"#;
  let c = |re: f64, im: f64| Complex::new(re, im);
  // The states of the central spin, and whether they are Hermitian.
  for (state_name, rho) in [
    ("hermitian", "[[0.4, [0.1, 0.2]], [[0.1, -0.2], 0.6]]"),
    ("not_hermitian", "[[0.4, [0.1, 0.2]], [0.3, 0.6]]")]
  {
    let run = |detect_name: &str, detect: &str|{
      let name = format!("linear_{}_{}", state_name, detect_name);
      Input{sequence, ensemble: false, ..Input::new(&name, &format!(
          "density_matrix = {}\ndetection_operator = {}", rho, detect))}.run()
    };
    let matrix = "[[0.7, [0.5, 0.3]], [[0.2, -0.6], -0.4]]";
    let (total, a, _) = run("all", matrix);
    let mut sum = vec![vec![c(0.0, 0.0); 21]; 3];
    for (i, j, d) in [(1, 1, c(0.7, 0.0)), (1, 0, c(0.5, 0.3)), 
      (0, 1, c(0.2, -0.6)), (0, 0, c(-0.4, 0.0))]
    {
      let (part, _, text) = run(&format!("{}{}", i, j), &format!("[{}, {}]", 
            i, j));
      assert!(!text.contains("are left out"), "{}", text);
      for (s, v) in sum.iter_mut().flatten().zip(part.iter().flatten()){
        *s += d*v;
      }
    }
    let difference = max_difference(&total, &sum, same);
    assert!(difference < 1e-10*a.norm(), "{}: {}", state_name, difference);
  }
}
//------------------------------------------------------------------------------
// A rotation of the whole system, the field directions included, changes 
// nothing physical, but it changes the rotation about the field of each 
// orientation, which the code chooses. The cyclic permutation of the axes is
// exact in the coordinates of the pdb file. 
// The averages of "S+" and "Sx" in the Zeeman frame must not change; a matrix 
// equal to S+ changes by more than 10%, so the test can tell the difference.
// Without a bath, the signals agree up to rounding (of the phase of the FID in 
// the lab frame). With the bath, they differ by up to 1.3e-4 when written: the
// bath mixes the levels, and then the phase of an ideal pulse relative to the 
// field direction matters. At 12 T, this difference is 100 times smaller for 
// the echo and 10 times smaller for the FID.
#[test]
fn int_test_zeeman_averages_do_not_depend_on_the_axes(){
  let permute = |r: [f64;3]| [r[2], r[0], r[1]];
  // The axes x and y of the tensors after the permutation are y and z.
  let permute_axes = |lines: &str| lines
    .replace("axes.x = [1.0, 0.0, 0.0]", "axes.x = [0.0, 1.0, 0.0]")
    .replace("axes.y = [0.0, 1.0, 0.0]", "axes.y = [0.0, 0.0, 1.0]");

  let matrix_half = "[[0.0, 1.0], [0.0, 0.0]]";
  let matrix_one = "[[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 0.0]]";
  for (spin_name, spin, field, matrix) in [
    ("triplet", TRIPLET, 1.2, matrix_one), 
    ("triplet_low", TRIPLET, 0.34, matrix_one),
    ("half", ANISOTROPIC_G, 1.2, matrix_half)]
  {
    for (sequence_name, sequence) in [("hahn", "\"hahn\""), ("fid", "\"fid\"")]{
      // The change of the averaged signals, relative to |a|.
      let change = |detect_name: &str, detect: &str|{
        let lines = format!("{}\nframe = \"zeeman\"\ndetection_operator = {}", 
            spin, detect);
        let name = format!("axes_{}_{}_{}", spin_name, sequence_name, 
            detect_name);
        let (before, a, _) = Input{sequence, field, 
          ..Input::new(&name, &lines)}.run();
        let (after, a_after, _) = Input{
          sequence, 
          field, 
          protons: PROTONS.map(permute),
          orientations: FIELDS.iter().map(|v|{
            let [x, y, z] = permute([v[0], v[1], v[2]]);
            [x, y, z, v[3]]
          }).collect(),
          ..Input::new(&name, &permute_axes(&lines))
        }.run();
        let of_order = |n: usize| max_difference(&vec![before[n].clone()],
            &vec![after[n].clone()], same)/a.norm();
        ((a - a_after).norm()/a.norm(), of_order(0), of_order(2))
      };
      for name in ["S+", "Sx"]{
        let (amplitude, bare, signal) = change(name, 
            &format!("\"{}\"", name));
        assert!(amplitude < 1e-12 && bare < 1e-8 && signal < 2e-4, 
            "{} {} {}: {} {} {}", spin_name, sequence_name, name, amplitude, 
            bare, signal);
      }
      let (amplitude, _, signal) = change("matrix", matrix);
      assert!(amplitude > 0.1 && signal > 0.1, "{} {}: {} {}", spin_name, 
          sequence_name, amplitude, signal);
    }
  }
}
//------------------------------------------------------------------------------
// "S+" is the element |v_1⟩⟨v_0| at every orientation, for the electron and 
// transition = [0, 1], although its larger matrix element changes from 
// ⟨v_1|S-|v_0⟩ for a field near the axis of the zero-field splitting to 
// ⟨v_1|S+|v_0⟩ (at 0.34 T; plan_norm.md, Q26). The other element has the complex 
// conjugate signal, so the FID would turn in the opposite sense. "S-" is the 
// element |v_0⟩⟨v_1|.
// The weights are the larger of |⟨v_1|S±|v_0⟩|, from a separate numpy model.
#[test]
fn int_test_s_plus_is_one_element_at_every_orientation(){
  let fields = [([0.6, 0.0, 0.8], 0.818), ([0.8, 0.0, 0.6], 0.876), 
    ([1.0, 0.0, 0.0], 1.336)];
  for (operator, element) in [("S+", "[1, 0]"), ("S-", "[0, 1]")]{
    let run = |name: &str, detect: &str, output: &str|{
      let input = Input{
        sequence: "\"fid\"",
        field: 0.34, 
        orientations: fields.iter().map(|(v, _)| 
            [v[0], v[1], v[2], 1.0/3.0]).collect(),
        output,
        ..Input::new(name, &format!(
            "{}\nframe = \"zeeman\"\ndetection_operator = {}", TRIPLET, 
            detect))};
      let dir = input.write();
      run_in(&dir);
      // The signals of the orientations, in the order of the angle to z.
      let mut files = Vec::<(f64,PathBuf)>::new();
      for entry in std::fs::read_dir(dir.join("out/structure_1/run_1")).unwrap(){
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_str().unwrap().to_string();
        if let Some(angles) = name.strip_prefix("ori_theta_"){
          let theta = angles.split("deg").next().unwrap().parse().unwrap();
          files.push((theta, path.join("signal.csv")));
        }
      }
      files.sort_by(|a, b| a.0.total_cmp(&b.0));
      let signals = files.iter().map(|(_, file)| read_signals(file))
        .collect::<Vec::<Signals>>();
      std::fs::remove_dir_all(&dir).unwrap();
      signals
    };
    let on = "orientation_signals = true";
    let named = run(&format!("one_element_{}", operator), 
        &format!("\"{}\"", operator), on);
    let levels = run(&format!("one_element_levels_{}", operator), element, on);
    assert_eq!((named.len(), levels.len()), (3, 3));
    for ((signal, unit), (field, weight)) in named.iter().zip(levels.iter())
      .zip(fields.iter())
    {
      let max = signal[2].iter().map(|v| v.norm()).fold(0.0, f64::max);
      let ratio = signal[2][0]/unit[2][0];
      assert!((ratio - weight).norm() < 1e-3, "{:?}: {}", field, ratio);
      assert!(max_difference(unit, signal, |v| v*ratio) < 1e-10*max);
      // The signal is not real, so it differs from its complex conjugate.
      assert!(max_difference(signal, signal, |v| v.conj()) > 0.1*max);
    }
  }
}
//------------------------------------------------------------------------------
// The elements [2, 1] and [1, 2] of S = 1 have no signal after a π/2 pulse on
// the levels 0 and 1, unless the bath mixes the levels. The run says once that
// they are left out, and gives the other element.
#[test]
fn int_test_element_without_a_bare_signal_is_left_out(){
  let run = |name: &str, detect: &str| Input::new(name, &format!(
        "{}\ndetection_operator = {}", TRIPLET, detect)).run();
  let warning = |levels: &str| format!("Warning: the matrix elements {} of \
central_spin.detection_operator", levels);

  let (all, a, text) = run("left_out_all", "\"Sx\"");
  assert_eq!(text.matches(&warning("[2, 1] and [1, 2]")).count(), 1, "{}", 
      text);
  let (driven, _, text) = run("left_out_driven", "[1, 0]");
  assert!(!text.contains("are left out"), "{}", text);
  // Sx has the element 1/√2, twice.
  let difference = max_difference(&driven, &all, 
      |v| (2.0f64.sqrt()*v.re).into());
  assert!(difference < 1e-10*a.norm(), "{}", difference);

  // Nothing is left of D = |v_2⟩⟨v_1|.
  let (none, _, text) = run("left_out_none", "[2, 1]");
  assert_eq!(text.matches(&warning("[2, 1]")).count(), 1, "{}", text);
  assert!(none.iter().flatten().all(|v| v.norm() == 0.0));
  assert_eq!((none.len(), none[0].len()), (3, 21));
}
//------------------------------------------------------------------------------
// The other files of an orientation, for D with several elements: each element
// has its own batch files, which a resumed run loads; the files with sums are 
// the sums of the files of the elements.
#[test]
fn int_test_files_of_several_elements(){
  let lines = |detect: &str| format!(
      "density_matrix = [[0.4, 0.2], [0.2, 0.6]]\ndetection_operator = {}", 
      detect);
  let sequence = r#"[["pulse","pi/2"], ["delay","tau"], ["detect"]]"#;
  let output = "orientation_signals = true\nauxiliary_signals = true\n\
cluster_signals = true\nsans_spin_signals = true\nmethyl_partitions = true";
  let write = |name: &str, detect: &str| Input{
    sequence, output, ensemble: false, orientations: vec![[0.0, 0.0, 1.0, 1.0]],
    ..Input::new(name, &lines(detect))}.write();
  let ori = "out/structure_1/run_1/ori_theta_0deg_phi_0deg";

  let dir = write("files_all", "[[0.7, 0.5], [0.5, 0.0]]");
  run_in(&dir);
  let subdirs = |name: &str|{
    let mut names = std::fs::read_dir(dir.join(ori).join(name)).unwrap()
      .map(|e| e.unwrap().file_name().into_string().unwrap())
      .collect::<Vec::<String>>();
    names.sort();
    names
  };
  for name in ["auxiliary_signals", "cluster_signals"]{
    assert_eq!(subdirs(name), ["element_1_0", "element_1_1"]);
  }

  // A run without the averages loads the batches, including a changed one.
  let signal_file = dir.join(ori).join("signal.csv");
  let first = std::fs::read(&signal_file).unwrap();
  let restart = |dir: &Path|{
    for file in [ori, "out/structure_1/run_1", "out/structure_1", "out"]{
      let _ = std::fs::remove_file(dir.join(file).join("signal.csv"));
    }
    run_in(dir);
  };
  restart(&dir);
  assert_eq!(std::fs::read(&signal_file).unwrap(), first);

  // The sums from runs with one element each.
  let read = |dir: &Path, name: &str| read_signals(&dir.join(ori).join(name));
  let parts = [("files_10", "[1, 0]"), ("files_11", "[1, 1]")]
    .map(|(name, detect)|{
      let dir = write(name, detect);
      run_in(&dir);
      assert!(dir.join(ori).join("auxiliary_signals/cluster_size_0_batch_0.csv")
          .exists());
      dir
    });
  let [d10, d11] = &parts;
  let combine = |u: &Signals, v: &Signals| -> Signals{
    u.iter().zip(v.iter()).map(|(u, v)| u.iter().zip(v.iter())
        .map(|(u, v)| Complex::from(2.0*0.5*u.re) + 0.7*v).collect()).collect()
  };
  for name in ["signal.csv", "sans_spin_signals.csv"]{
    let expected = combine(&read(d10, name), &read(d11, name));
    assert!(max_difference(&read(&dir, name), &expected, same) < 1e-12, "{}", 
        name);
  }
  // The only partition, "bath", holds the empty cluster.
  let bath = read(&dir, "methyl_partitions/bath.csv");
  assert!(max_difference(&bath, &vec![read(&dir, "signal.csv")[2].clone()], 
        same) < 1e-12);

  for dir in [&dir, d10, d11]{
    std::fs::remove_dir_all(dir).unwrap();
  }
}
//------------------------------------------------------------------------------
