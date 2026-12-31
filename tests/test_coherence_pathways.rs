// Integration tests of the gCCE for each coherence transfer pathway and each 
// `detect` step of a custom pulse sequence (plan_norm.md, step 6a). They run the 
// clue_oxide binary as a subprocess, so that no other test shares the output 
// log.
use clue_oxide::signal::load_csv_to_vec_signals;
use clue_oxide::signal::zero_delay::load_zero_delay;

use num_complex::Complex;
use std::path::{Path,PathBuf};
use std::process::Command;

type Signals = Vec::<Vec::<Complex::<f64>>>;

const PROTONS: [[f64;3]; 3] = [[2.2, 1.0, 1.5], [3.3, -0.4, 1.9], 
  [1.4, 2.4, 2.3]];
const STIMULATED: &str = r#"[["pulse","pi/2"], ["delay",8], ["pulse","pi/2"], 
  ["delay","tau"], ["pulse","pi/2"], ["delay",8], ["detect"]]"#;
const S_PLUS: &str = "\"S+\"";
const DROPPED: &str = "Warning: the coherence transfer pathways without a signal \
of the central spin alone are dropped";

//------------------------------------------------------------------------------
// The input of an electron with protons.
struct Input<'a>{
  name: &'a str,
  // A toml value.
  sequence: &'a str,
  detect: &'a str,
  field: f64,
  protons: &'a [[f64;3]],
  ensemble: bool,
  max_cluster_size: usize,
  // The directions of the field with their weights.
  orientations: Vec::<[f64;4]>,
  // The lines of [output] without the directory.
  output: &'a str,
}
impl<'a> Input<'a>{
  //----------------------------------------------------------------------------
  fn new(name: &'a str, sequence: &'a str) -> Self{
    Input{
      name,
      sequence,
      detect: S_PLUS,
      field: 1.2,
      protons: &PROTONS,
      ensemble: false,
      max_cluster_size: 3,
      orientations: vec![[0.48, 0.60, 0.64, 1.0]],
      output: "",
    }
  }
  //----------------------------------------------------------------------------
  // This function writes the input to an empty directory, which it returns.
  fn write(&self) -> PathBuf{
    let dir = std::env::temp_dir().join(format!(
          "clue_oxide_int_test_pathways_{}_{}", self.name, std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let pdb = self.protons.iter().enumerate().map(|(i, r)| format!(
          "HETATM{:5}  H{}  LIG A{:4}    {:8.3}{:8.3}{:8.3}  1.00  0.00           H\n",
          i + 1, i + 1, i + 1, r[0], r[1], r[2])).collect::<String>();
    std::fs::write(dir.join("h.pdb"), pdb).unwrap();
    std::fs::write(dir.join("input.toml"), format!(r##"
[structure]
file = "h.pdb"
radius = 100
infer_bonds = false
[central_spin]
position = [0.0, 0.0, 0.0]
detection_operator = {}
density_matrix = "thermal"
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
"##, self.detect, self.field, self.sequence, self.max_cluster_size, 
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
// The largest |a - b| of two signals.
fn max_difference(a: &[Complex::<f64>], b: &[Complex::<f64>]) -> f64{
  assert_eq!(a.len(), b.len());
  a.iter().zip(b.iter()).map(|(v, w)| (v - w).norm()).fold(0.0, f64::max)
}
//------------------------------------------------------------------------------
// One cluster holds the whole bath at order 3, where every pathway is exact, so
// the lower orders must converge to it. With one expansion for the sum of the 
// pathways, order 1 was wrong by up to 1.5 |a|, and order 2 by up to 54 |a|.
#[test]
fn int_test_stimulated_echo_converges(){
  for ensemble in [true, false]{
    let name = format!("converges_{}", ensemble);
    let (signals, a, text) = Input{ensemble, 
      ..Input::new(&name, STIMULATED)}.run();
    let error = |order: usize| 
      max_difference(&signals[order], &signals[3])/a.norm();
    // The bath contributes.
    assert!(error(0) > 0.1, "{}", error(0));
    assert!(error(1) < 0.05 && error(2) < 1e-3, "{}: {} {}", ensemble, 
        error(1), error(2));
    assert!((signals[0][0]/a - 1.0).norm() < 1e-9);
    assert_eq!(text.matches("8 cluster correlation expansions, for 8 coherence \
transfer pathways.").count(), 1, "{}", text);
    assert!(!text.contains("Warning: the"), "{}", text);
  }
}
//------------------------------------------------------------------------------
// The mirror image of a pathway has the complex conjugate signal, so "Sx" needs
// 8 expansions for its 16 pathways, and gives the real part of "S+".
#[test]
fn int_test_mirror_images(){
  let (plus, a, _) = Input::new("mirror_plus", STIMULATED).run();
  let (x, _, text) = Input{detect: "\"Sx\"", 
    ..Input::new("mirror_x", STIMULATED)}.run();
  assert!(text.contains("8 cluster correlation expansions, for 16 coherence \
transfer pathways."), "{}", text);
  for (plus, x) in plus.iter().zip(x.iter()){
    let real = plus.iter().map(|v| v.re.into()).collect::<Vec::<_>>();
    assert!(max_difference(&real, x) < 1e-10*a.norm());
  }
  // The imaginary part is not zero for a sampled bath.
  assert!(plus[2].iter().any(|v| v.im.abs() > 1e-2*a.norm()));
}
//------------------------------------------------------------------------------
// The signals of several `detect` steps are added after the expansions, so they 
// are the sums of runs with one step each, at every order. This holds for one 
// pathway (a Hahn echo detected at two times), and for steps with different 
// numbers of pulses before them (a primary and a stimulated echo).
#[test]
fn int_test_several_detect_steps(){
  let hahn = r#"["pulse","pi/2"], ["delay","tau"], ["pulse","pi"], 
    ["delay","tau"]"#;
  let primary = r#"["pulse","pi/2"], ["delay",8], ["pulse","pi/2"], 
    ["delay",8]"#;
  let later = r#"["delay",3]"#;
  let third = r#"["delay","tau"], ["pulse","pi/2"], ["delay",8]"#;
  let detect = r#"["detect"]"#;
  for (name, first, second, number) in [("hahn", hahn, later, 2), 
    ("echoes", primary, third, 10)]
  {
    let run = |part: &str, sequence: String| Input::new(
        &format!("detect_{}_{}", name, part), &sequence).run();
    let (both, a, text) = run("both", format!("[{}, {}, {}, {}]", first, 
          detect, second, detect));
    let (one, a_one, _) = run("one", format!("[{}, {}]", first, detect));
    let (two, a_two, _) = run("two", format!("[{}, {}, {}]", first, second, 
          detect));
    assert!(text.contains(&format!("{} cluster correlation expansions", 
            number)), "{}", text);
    assert!((a - a_one - a_two).norm() < 1e-12*a_two.norm());
    for order in 0..=3{
      let sum = one[order].iter().zip(two[order].iter()).map(|(v, w)| v + w)
        .collect::<Vec::<_>>();
      let difference = max_difference(&both[order], &sum)/a_two.norm();
      assert!(difference < 1e-12, "{} {}: {}", name, order, difference);
    }
  }
}
//------------------------------------------------------------------------------
// The estimated size of the dropped pathways in the record of the output.
fn dropped_size(dir: &Path) -> f64{
  let record = std::fs::read_to_string(dir.join("out/clue_manifest.toml"))
    .unwrap();
  let (_, warning) = record.split_once("problem = \"dropped_pathways\"")
    .unwrap();
  let line = warning.lines()
    .find(|line| line.starts_with("largest_cluster_signal")).unwrap();
  line.split(" = ").nth(1).unwrap().parse().unwrap()
}
//------------------------------------------------------------------------------
// The bath mixes the levels more at a low field, so the dropped pathways have a 
// larger signal. The run warns above 1e-3 of the zero-delay amplitude, also if 
// the output is loaded.
#[test]
fn int_test_signal_of_the_dropped_pathways(){
  let near = &PROTONS[..1];
  let far = [[57.2, 56.0, 56.5]];
  let run = |name: &str, detect: &str, field: f64, protons: &[[f64;3]]|{
    let dir = Input{detect, field, protons, ensemble: true, max_cluster_size: 1, 
      ..Input::new(name, STIMULATED)}.write();
    let text = run_in(&dir);
    let a = load_zero_delay(dir.join("out/zero_delay.csv").to_str().unwrap())
      .unwrap().amplitude;
    let size = dropped_size(&dir)/a.norm();
    (dir, text, size)
  };
  let (dir_far, text, size) = run("dropped_far", S_PLUS, 1.2, &far);
  assert!(size < 1e-8 && !text.contains(DROPPED), "{}", size);
  // "Sx" has pairs of pathways in one expansion.
  let [dir_near, dir_x] = [("dropped_near", S_PLUS), ("dropped_x", "\"Sx\"")]
    .map(|(name, detect)|{
      let (dir, text, size) = run(name, detect, 1.2, near);
      assert!(size > 1e-6 && size < 1e-4 && !text.contains(DROPPED), "{} {}", 
          detect, size);
      dir
    });

  let (dir, text, size) = run("dropped_low_field", S_PLUS, 0.02, near);
  assert!(size > 1e-3 && size < 1e-2, "{}", size);
  assert_eq!(text.matches(DROPPED).count(), 1, "{}", text);
  assert!(text.contains(&format!("up to {:.1e} of the zero-delay amplitude",
          size)), "{}", text);
  let text = run_in(&dir);
  assert!(text.contains("already complete"), "{}", text);
  assert_eq!(text.matches(DROPPED).count(), 1, "{}", text);

  // Without clusters, there is no estimate.
  let dir_empty = Input{max_cluster_size: 0, 
    ..Input::new("dropped_empty", STIMULATED)}.write();
  run_in(&dir_empty);
  let record = std::fs::read_to_string(
      dir_empty.join("out/clue_manifest.toml")).unwrap();
  assert!(!record.contains("dropped_pathways"), "{}", record);
  for dir in [dir_far, dir_near, dir_x, dir, dir_empty]{
    std::fs::remove_dir_all(&dir).unwrap();
  }
}
//------------------------------------------------------------------------------
// Each pathway and `detect` step has its own batch files, which a run loads if 
// the signals are missing: a changed batch changes only the part of its pathway.
#[test]
fn int_test_batch_files_of_the_pathways(){
  let sequence = r#"[["pulse","pi/2"], ["delay",8], ["detect"], ["pulse","pi/2"], 
    ["delay","tau"], ["pulse","pi"], ["delay","tau"], ["detect"]]"#;
  let dir = Input{
    orientations: vec![[0.0, 0.0, 1.0, 1.0]],
    output: "orientation_signals = true\nauxiliary_signals = true", 
    ..Input::new("batches", sequence)}.write();
  run_in(&dir);
  let ori = "out/structure_1/run_1/ori_theta_0deg_phi_0deg";
  let mut names = std::fs::read_dir(dir.join(ori).join("auxiliary_signals"))
    .unwrap().map(|e| e.unwrap().file_name().into_string().unwrap())
    .collect::<Vec::<String>>();
  names.sort();
  // S+ detects the element |0⟩⟨1|, which the π pulse makes from |1⟩⟨0|. The name
  // has no entry for this pulse.
  assert_eq!(names, ["detect_1_pathway_0-1", "detect_2_pathway_0-1_1-0", 
      "detect_2_pathway_1-0_1-0"]);

  // Twice the empty cluster of the first step gives twice its part.
  let first_step = Input{orientations: vec![[0.0, 0.0, 1.0, 1.0]],
    ..Input::new("batches_first", 
        r#"[["pulse","pi/2"], ["delay",8], ["detect"]]"#)}.run().0;
  let before = read_signals(&dir.join("out/signal.csv"));
  let batch = dir.join(ori).join("auxiliary_signals").join(&names[0])
    .join("cluster_size_0_batch_0.csv");
  let text = std::fs::read_to_string(&batch).unwrap();
  let (header, values) = text.split_once('\n').unwrap();
  let doubled = values.lines().map(|line| line.split(',')
      .map(|v| (2.0*v.trim().parse::<f64>().unwrap()).to_string())
      .collect::<Vec::<String>>().join(",") + "\n").collect::<String>();
  std::fs::write(&batch, format!("{}\n{}", header, doubled)).unwrap();
  for file in [ori, "out/structure_1/run_1", "out/structure_1", "out"]{
    let _ = std::fs::remove_file(dir.join(file).join("signal.csv"));
  }
  run_in(&dir);
  let after = read_signals(&dir.join("out/signal.csv"));
  for order in 0..=3{
    let expected = before[order].iter().zip(first_step[order].iter())
      .map(|(v, w)| v + w).collect::<Vec::<_>>();
    assert!(max_difference(&before[order], &expected) > 1e-3);
    assert!(max_difference(&after[order], &expected) < 1e-12);
  }
  std::fs::remove_dir_all(&dir).unwrap();
}
//------------------------------------------------------------------------------
