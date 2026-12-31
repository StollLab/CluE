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
const ONE_FIELD: [[f64;4]; 1] = [[0.48, 0.60, 0.64, 1.0]];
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
  number_runs: usize,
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
      number_runs: 1,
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
number_runs = {}
[output]
directory = "out"
{}
"##, self.central_spin, self.field, self.sequence, self.max_cluster_size, 
      self.ensemble, self.orientations, self.number_runs, self.output)).unwrap();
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
  // One run needs one expansion here, and the left-out elements are not counted.
  assert!(!text.contains("cluster correlation expansions, for"), "{}", text);
  let (driven, _, text) = run("left_out_driven", "[1, 0]");
  assert!(!text.contains("are left out"), "{}", text);
  // Sx has the element 1/√2, twice.
  let difference = max_difference(&driven, &all, 
      |v| (2.0f64.sqrt()*v.re).into());
  assert!(difference < 1e-10*a.norm(), "{}", difference);

  // Nothing is left of D = |v_2⟩⟨v_1|.
  let (none, _, text) = run("left_out_none", "[2, 1]");
  assert_eq!(text.matches(&warning("[2, 1]")).count(), 1, "{}", text);
  // The zero-delay amplitude is zero, so the size has another reference.
  assert!(text.contains("of the largest possible amplitude"), "{}", text);
  let size = left_out_size(&text).unwrap();
  assert!(size > 1e-6 && size < 1e-2, "{}", size);
  assert!(none.iter().flatten().all(|v| v.norm() == 0.0));
  assert_eq!((none.len(), none[0].len()), (3, 21));
}
//------------------------------------------------------------------------------
// The estimated size in the warning about left-out elements.
fn left_out_size(text: &str) -> Option<f64>{
  let (_, rest) = text.split_once("give a left-out signal of up to ")?;
  rest.split(' ').next()?.parse().ok()
}
//------------------------------------------------------------------------------
// The size of the left-out signal comes from the mixing of the levels by the 
// bath, so it vanishes for distant protons. The run has one warning, also if the 
// size differs between instances (sampled bath states).
#[test]
fn int_test_size_of_the_left_out_signal(){
  let input = |name|{
    let mut input = Input::new(name, 
        &format!("{}\ndetection_operator = \"S+\"\n\
density_matrix = \"thermal\"", TRIPLET));
    input.orientations = ONE_FIELD.to_vec();
    input
  };
  let count = |text: &str| text.matches("are left out").count();

  let (_, _, text) = input("size_near").run();
  let near = left_out_size(&text).unwrap();
  assert!(near > 1e-5 && near < 1e-2, "{}", near);

  let far = Input{protons: PROTONS.map(|r| r.map(|x| x + 55.0)), 
    ..input("size_far")};
  let far = left_out_size(&far.run().2).unwrap();
  assert!(far < 1e-8, "{}", far);

  let sampled = |name, number_runs| Input{ensemble: false, number_runs, 
    ..input(name)}.run().2;
  let (one, two) = (sampled("size_one", 1), sampled("size_two", 2));
  assert_eq!((count(&one), count(&two)), (1, 1), "{}", two);
  assert!(left_out_size(&two) >= left_out_size(&one));

  // There are no clusters for an estimate.
  let (_, _, text) = Input{max_cluster_size: 0, ..input("size_zero")}.run();
  assert_eq!((count(&text), left_out_size(&text)), (1, None), "{}", text);
}
//------------------------------------------------------------------------------
// A density matrix with the coherence ε between the levels 1 and 2 gives the
// element [2, 1] of "S+" a bare signal of the order of ε. Every cluster signal is
// divided by it.
#[test]
fn int_test_warning_about_a_small_bare_signal(){
  for (epsilon, is_small, is_left_out) in [("0.0", false, true), 
    ("1e-7", true, false), ("1e-6", true, false), ("1e-2", false, false)]
  {
    let mut input = Input{field: 0.34, 
      ..Input::new("small_bare_signal", &format!(
          "{}\ndetection_operator = \"S+\"\ndensity_matrix = [[0.3, {}, 0.0], \
[{}, 0.33, 0.0], [0.0, 0.0, 0.37]]", TRIPLET, epsilon, epsilon))};
    input.orientations = ONE_FIELD.to_vec();
    let text = input.run().2;
    let small = "Warning: the matrix elements [2, 1] of \
central_spin.detection_operator (between energy levels, 0 = ground state) have \
a very small signal";
    assert_eq!(text.matches(small).count(), usize::from(is_small), "{}: {}", 
        epsilon, text);
    assert_eq!(text.contains("are left out"), is_left_out, "{}: {}", epsilon, 
        text);
  }
}
//------------------------------------------------------------------------------
// The warning about left-out elements is saved in the output, so runs that load
// all signals, or those of some orientations, print the same text once. The 
// estimate of the first orientation is the larger one, and is not calculated
// again in the last run.
#[test]
fn int_test_warnings_of_a_loaded_output(){
  let dir = Input{
    orientations: vec![[0.48, 0.60, 0.64, 0.5], [0.0, 0.0, 1.0, 0.5]],
    output: "orientation_signals = true",
    ..Input::new("loaded_warnings", 
        &format!("{}\ndetection_operator = \"S+\"", TRIPLET))}.write();
  let warnings = |text: &str| text.lines()
    .filter(|line| line.contains("are left out")).map(|line| line.to_string())
    .collect::<Vec::<String>>();

  let first = warnings(&run_in(&dir));
  assert_eq!(first.len(), 1);
  assert!(left_out_size(&first[0]).unwrap() > 1e-5, "{}", first[0]);

  let text = run_in(&dir);
  assert!(text.contains("already complete"), "{}", text);
  assert_eq!(warnings(&text), first);

  for file in ["signal.csv", "structure_1/signal.csv", 
    "structure_1/run_1/signal.csv", 
    "structure_1/run_1/ori_theta_0deg_phi_0deg/signal.csv"]
  {
    std::fs::remove_file(dir.join("out").join(file)).unwrap();
  }
  let text = run_in(&dir);
  assert_eq!(text.matches("Loaded the saved signal of this orientation").count(),
      1, "{}", text);
  assert_eq!(warnings(&text), first);
  std::fs::remove_dir_all(&dir).unwrap();
}
//------------------------------------------------------------------------------
// A run says how many expansions it makes, if there are several.
#[test]
fn int_test_number_of_expansions(){
  let run = |name: &str, lines: &str|{
    let mut input = Input::new(name, lines);
    input.orientations = ONE_FIELD.to_vec();
    input.run().2
  };
  let text = run("number_general", &format!("{}\ndetection_operator = \
[[0.1, 0.2, 0.3], [0.2, 0.0, 0.4], [0.3, 0.4, -0.1]]\ndensity_matrix = \
[[0.3, 0.1, 0.05], [0.1, 0.3, 0.1], [0.05, 0.1, 0.4]]", TRIPLET));
  let line = text.lines().find(|line| line.contains("expansions, for"))
    .unwrap_or_else(|| panic!("{}", text));
  assert!(line.starts_with("5 cluster correlation expansions, for the matrix \
elements"), "{}", line);
  for levels in ["[1, 0] and [0, 1]", "[2, 0] and [0, 2]", "[2, 1] and [1, 2]", 
    "[0, 0]", "[2, 2]"]
  {
    assert!(line.contains(levels), "{}: {}", levels, line);
  }
  for detect in ["S+", "Sx"]{
    let text = run(&format!("number_{}", detect), 
        &format!("detection_operator = \"{}\"", detect));
    assert!(!text.contains("expansions, for"), "{}", text);
  }
}
//------------------------------------------------------------------------------
// A methyl partition without the empty cluster is a ratio P that starts at 1.
// For "Sx", it is the average of P and P* with the bare signals E and E* as 
// weights, Re(E P)/Re(E), where P and E are those of "S+". The FID has two
// orientations, so that E, in the frame of the mean frequency, is not real.
#[test]
fn int_test_methyl_partitions_of_several_elements(){
  let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("assets");
  let asset = std::fs::read_to_string(
      root.join("1omp_K26R1_0.003228966616048703_gcce.toml")).unwrap();
  let old_operator = "[
    [0.0,1.0],
    [0.0,0.0],
  ]";
  for (sequence, increment) in [("hahn", "5e-1"), ("fid", "2e-3")]{
    let run = |detect: &str|{
      let mut toml = asset.clone();
      for (old, new) in [("assets/", format!("{}/", root.display())), 
        ("radius = 300", "radius = 8".to_string()), 
        ("[301]", "[11]".to_string()), 
        ("[5e-2]", format!("[{}]", increment)),
        ("\"hahn\"", format!("\"{}\"", sequence)),
        (old_operator, format!("\"{}\"", detect)),
        ("grid = \"vector\"", "grid = \"vector_grid\"".to_string()),
        ("vector = [0.67436015, 0.67436015, 0.3007936 ]", "vector_grid = \
[[0.67436015, 0.67436015, 0.3007936, 0.5], [0.64, 0.70, 0.3170, 0.5]]"
         .to_string()),
        ("[output]", "[output]\n  directory = \"out\"".to_string())]
      {
        assert!(toml.contains(old), "{}", old);
        toml = toml.replace(old, &new);
      }
      let dir = std::env::temp_dir().join(format!(
            "clue_oxide_int_test_methyl_{}_{}_{}", sequence, detect, 
            std::process::id()));
      let _ = std::fs::remove_dir_all(&dir);
      std::fs::create_dir_all(&dir).unwrap();
      std::fs::write(dir.join("input.toml"), toml).unwrap();
      run_in(&dir);
      dir
    };
    let (plus, x) = (run("S+"), run("Sx"));

    let instance = "out/structure_1/run_1";
    let mut number_partitions = 0;
    let mut largest_phase = 0.0f64;
    for entry in std::fs::read_dir(plus.join(instance)).unwrap(){
      let name = entry.unwrap().file_name().into_string().unwrap();
      if !name.starts_with("ori_"){ continue; }
      let ori = Path::new(instance).join(&name);
      let bare = read_signals(&plus.join(&ori).join("signal.csv"))[0].clone();
      largest_phase = bare.iter().map(|e| (e.im/e.re).abs())
        .fold(largest_phase, f64::max);

      let partitions = ori.join("methyl_partitions");
      for entry in std::fs::read_dir(plus.join(&partitions)).unwrap(){
        let file = entry.unwrap().file_name();
        if file == "bath.csv"{ continue; }
        let p = &read_signals(&plus.join(&partitions).join(&file))[0];
        let expected = p.iter().zip(bare.iter())
          .map(|(p, e)| Complex::from((e*p).re/e.re)).collect();
        let found = read_signals(&x.join(&partitions).join(&file));
        let difference = max_difference(&found, &vec![expected], same);
        assert!(difference < 1e-10, "{} {:?}: {}", sequence, file, difference);
        number_partitions += 1;
      }
    }
    assert!(number_partitions > 2, "{}", number_partitions);
    if sequence == "fid"{
      assert!(largest_phase > 0.1, "{}", largest_phase);
    }
    std::fs::remove_dir_all(&plus).unwrap();
    std::fs::remove_dir_all(&x).unwrap();
  }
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
    assert_eq!(subdirs(name), ["detect_1_pathway_0-1", "detect_1_pathway_1-1"]);
  }

  // A run without the averages gives the same signal.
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

  // The batches of each element are loaded: twice the empty cluster of the 
  // element [1, 1] gives twice its part, 0.7 times the signal of `d11`.
  let before = read(&dir, "signal.csv");
  let batch = dir.join(ori)
    .join("auxiliary_signals/detect_1_pathway_1-1/cluster_size_0_batch_0.csv");
  let text = std::fs::read_to_string(&batch).unwrap();
  let (header, values) = text.split_once('\n').unwrap();
  let doubled = values.lines().map(|line| line.split(',')
      .map(|v| (2.0*v.trim().parse::<f64>().unwrap()).to_string())
      .collect::<Vec::<String>>().join(",") + "\n").collect::<String>();
  std::fs::write(&batch, format!("{}\n{}", header, doubled)).unwrap();
  restart(&dir);
  let expected = before.iter().zip(read(d11, "signal.csv")).map(|(u, v)| 
      u.iter().zip(v).map(|(u, v)| u + 0.7*v).collect()).collect();
  assert!(max_difference(&before, &expected, same) > 1e-3);
  assert!(max_difference(&read(&dir, "signal.csv"), &expected, same) < 1e-12);

  for dir in [&dir, d10, d11]{
    std::fs::remove_dir_all(dir).unwrap();
  }
}
//------------------------------------------------------------------------------
