// Integration tests of the gCCE for each coherence transfer pathway and each 
// `detect` step of a custom pulse sequence, and for selected pathways 
// (plan_norm.md, steps 6a and 6b). They run the 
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
  density_matrix: &'a str,
  // More lines of [central_spin].
  central_spin: &'a str,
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
      density_matrix: "\"thermal\"",
      central_spin: "",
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
density_matrix = {}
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
"##, self.detect, self.density_matrix, self.central_spin, self.field, 
      self.sequence, self.max_cluster_size, 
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
// pathways, order 1 was wrong by up to 1.7 |a|, and order 2 by up to 3.8 |a|.
// An error that all orders share does not show here, but in the next test.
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
// The orders 1 and 2 of the stimulated echo at τ = 0, 0.25, 0.5 and 1 μs, against 
// a numpy program that uses no CluE code, assets/stimulated_echo_pathways.py. It
// forms its own CCE product for each pathway, but takes the sense of the pulses 
// from CluE. This covers S = 1/2, a thermal bath, and a field along z.
#[test]
fn int_test_stimulated_echo_reference(){
  // The index of τ, and Re(V/a) at the orders 1 and 2.
  let reference = [
    (0, 0.98196222, 0.98193005),
    (5, 0.85386223, 0.85377917),
    (10, 0.56066006, 0.56055138),
    (20, 0.34233842, 0.34237507),
  ];
  let (signals, a, _) = Input{ensemble: true, max_cluster_size: 2, 
    orientations: vec![[0.0, 0.0, 1.0, 1.0]],
    ..Input::new("reference", STIMULATED)}.run();
  for (index, order_1, order_2) in reference{
    for (order, expected) in [(1, order_1), (2, order_2)]{
      let v = (signals[order][index]/a).re;
      assert!((v - expected).abs() < 1e-6, "order {}, point {}: {} {}", order, 
          index, v, expected);
    }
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
// S = 1 with the zero-field splitting D = 15 GHz along z.
const TRIPLET: &str = "multiplicity = 3
transition = [0, 1]
zerofield.values = [-5000.0, -5000.0, 10000.0]
zerofield.axes.x = [1.0, 0.0, 0.0]
zerofield.axes.y = [0.0, 1.0, 0.0]";
//------------------------------------------------------------------------------
// A pathway with a very small signal of the central spin alone, here from the
// coherence ε in the density matrix, does not diverge: the projections make the 
// cluster signals as small, so the ratio does not depend on ε. (For the named 
// echo, it does: int_test_diverging_signal_is_reported in test_raw_gcce.rs.)
#[test]
fn int_test_pathway_with_a_small_signal(){
  let hahn = r#"[["pulse","pi/2"], ["delay","tau"], ["pulse","pi"], 
    ["delay","tau"], ["detect"]]"#;
  let [large, small] = ["1e-2", "1e-7"].map(|epsilon|{
    let density_matrix = format!("[[0.3, {}, 0.0], [{}, 0.33, 0.0], \
[0.0, 0.0, 0.37]]", epsilon, epsilon);
    let (signals, a, text) = Input{detect: "[2, 1]", field: 0.34, 
      density_matrix: &density_matrix, central_spin: TRIPLET, 
      max_cluster_size: 2,
      ..Input::new(&format!("small_{}", epsilon), hahn)}.run();
    assert!(!text.contains("very small signal"), "{}", text);
    signals[2].iter().map(|v| v/a).collect::<Vec::<_>>()
  });
  assert!(max_difference(&large, &small) < 1e-8);
  // The bath contributes.
  assert!(large.iter().any(|v| (v - 1.0).norm() > 1e-3));
}
//------------------------------------------------------------------------------
// Near a level crossing, the bath mixes the levels strongly, and the expansion
// diverges. The estimate of the dropped pathways reports it.
#[test]
fn int_test_level_crossing_is_reported(){
  let run = |name: &str, field: f64| Input{detect: "[1, 0]", field, 
    central_spin: TRIPLET, ensemble: true, max_cluster_size: 2,
    orientations: vec![[0.0, 0.0, 1.0, 1.0]], 
    ..Input::new(name, STIMULATED)}.run();
  let largest = |signals: &Signals, a: Complex::<f64>| signals[2].iter()
    .map(|v| v.norm()).fold(0.0, f64::max)/a.norm();
  let (signals, a, text) = run("crossing", 0.5358);
  assert!(largest(&signals, a) > 10.0, "{}", largest(&signals, a));
  assert_eq!(text.matches(DROPPED).count(), 1, "{}", text);
  let (signals, a, text) = run("no_crossing", 1.2);
  assert!(largest(&signals, a) < 1.0 + 1e-9 && !text.contains(DROPPED), "{}", 
      text);
}
//------------------------------------------------------------------------------
// More than 32 pathways give one warning, before the calculation, also for two
// orientations.
#[test]
fn int_test_many_pathways_are_reported(){
  let run = |n: usize|{
    let pulses = r#"["pulse","pi/2"], ["delay",1], "#.repeat(n);
    Input{protons: &PROTONS[..1], max_cluster_size: 1,
      orientations: vec![[0.48, 0.60, 0.64, 0.5], [0.0, 0.0, 1.0, 0.5]],
      ..Input::new(&format!("many_{}", n), 
          &format!(r#"[{}["delay","tau"], ["detect"]]"#, pulses))}.run().2
  };
  let warning = "coherence transfer pathways. gCCE makes one cluster \
correlation expansion for each";
  let text = run(5);
  assert_eq!(text.matches(warning).count(), 1, "{}", text);
  assert!(text.contains("Warning: the pulse sequence has 128 coherence"), "{}", 
      text);
  assert!(text.find(warning) < text.find("128 cluster correlation expansions"));
  // 32 pathways are not more than 32.
  assert!(!run(4).contains(warning));
}
//------------------------------------------------------------------------------
// The name and the signal of a file.
type NamedSignal = (String,Vec::<Complex::<f64>>);
//------------------------------------------------------------------------------
// The files of `methyl_partitions/` of the 1omp structure, and the terminal 
// output of two runs into the same output.
fn run_methyl_partitions(name: &str, sequence: &str) 
  -> (Vec::<NamedSignal>, [String;2])
{
  let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("assets");
  let mut toml = std::fs::read_to_string(
      root.join("1omp_K26R1_0.003228966616048703_gcce.toml")).unwrap();
  for (old, new) in [("assets/", format!("{}/", root.display())), 
    ("radius = 300", "radius = 8".to_string()), 
    ("[301]", "[11]".to_string()), 
    ("\"hahn\"", sequence.to_string()),
    ("[output]", "[run]\n  rng_seed = 0\n[output]\n  directory = \"out\"".to_string())]
  {
    assert_eq!(toml.matches(old).count(), 1, "{}", old);
    toml = toml.replace(old, &new);
  }
  assert!(toml.contains("methyl_partitions = true"));
  let dir = std::env::temp_dir().join(format!(
        "clue_oxide_int_test_pathways_methyl_{}_{}", name, std::process::id()));
  let _ = std::fs::remove_dir_all(&dir);
  std::fs::create_dir_all(&dir).unwrap();
  std::fs::write(dir.join("input.toml"), toml).unwrap();
  let texts = [run_in(&dir), run_in(&dir)];

  let ori = std::fs::read_dir(dir.join("out/structure_1/run_1")).unwrap()
    .map(|entry| entry.unwrap().path())
    .find(|path| path.is_dir()).unwrap();
  let mut files = std::fs::read_dir(ori.join("methyl_partitions")).unwrap()
    .map(|entry|{
      let path = entry.unwrap().path();
      (path.file_stem().unwrap().to_str().unwrap().to_string(), 
       read_signals(&path).remove(0))
    }).collect::<Vec::<_>>();
  files.sort_by(|a, b| a.0.cmp(&b.0));
  std::fs::remove_dir_all(&dir).unwrap();
  (files, texts)
}
//------------------------------------------------------------------------------
// The methyl partitions without the empty cluster are averages, weighted by the
// signals of the central spin alone. For π/2 – τ – π/2, these cancel, so the 
// averages do not exist and are not written (values of up to 1e12 before).
#[test]
fn int_test_methyl_partitions_of_pathways_that_cancel(){
  let message = "methyl partitions are not written";
  let (files, texts) = run_methyl_partitions("cancel", 
      r#"[["pulse","pi/2"], ["delay","tau"], ["pulse","pi/2"], ["detect"]]"#);
  let names = files.iter().map(|(name, _)| name.as_str())
    .collect::<Vec::<_>>();
  assert_eq!(names, ["bath"]);
  assert!(files[0].1.iter().all(|v| v.norm() < 0.081), "{:?}", files[0].1);
  assert_eq!(texts[0].matches(message).count(), 1, "{}", texts[0]);
  assert!(texts[1].contains("already complete"), "{}", texts[1]);

  let (files, texts) = run_methyl_partitions("exist", STIMULATED);
  assert!(files.len() > 2, "{}", files.len());
  for (name, signal) in files.iter().filter(|(name, _)| name != "bath"){
    assert!((signal[0] - 1.0).norm() < 0.1, "{}: {}", name, signal[0]);
    assert!(signal.iter().all(|v| v.norm() < 1.1), "{}: {:?}", name, signal);
  }
  assert!(!texts[0].contains(message), "{}", texts[0]);
}
//------------------------------------------------------------------------------
// The input lines of a selection of pathways.
fn select(rows: &str) -> String{
  format!("coherence_transfer_pathways = {}", rows)
}
//------------------------------------------------------------------------------
// Selected pathways that together are all pathways add up to the signal without
// a selection, and different names of the same pathway give the same signal.
#[test]
fn int_test_selected_pathways_add_up(){
  let run = |name: &str, detect: &str, rows: &str|{
    let central_spin = if rows.is_empty(){ String::new() }else{ select(rows) };
    let (signals, a, text) = Input{detect, central_spin: &central_spin, 
      protons: &PROTONS[..2], max_cluster_size: 2,
      ..Input::new(&format!("select_{}", name), STIMULATED)}.run();
    let number = if rows.is_empty(){ 8 }else{ rows.matches("], [").count() + 1 };
    (signals, a, text, number)
  };
  let sum_is = |parts: &[&(Signals, Complex::<f64>, String, usize)], 
      whole: &(Signals, Complex::<f64>, String, usize)|
  {
    let a = parts.iter().map(|part| part.1).sum::<Complex::<f64>>();
    assert!((a - whole.1).norm() < 1e-12*whole.1.norm(), "{} {}", a, whole.1);
    for order in 0..=2{
      let sum = (0..whole.0[order].len()).map(|ii| parts.iter()
          .map(|part| part.0[order][ii]).sum()).collect::<Vec::<_>>();
      let difference = max_difference(&sum, &whole.0[order])/whole.1.norm();
      assert!(difference < 1e-12, "{}: {}", order, difference);
    }
  };
  let all = run("all", S_PLUS, "");
  let plus = run("plus", S_PLUS, r#"[["+", "*", "*"]]"#);
  let minus = run("minus", S_PLUS, r#"[["-", "*", "*"]]"#);
  sum_is(&[&plus, &minus], &all);
  let every = run("every", S_PLUS, r#"[["*", "*", "*"], ["+", "0", "-"]]"#);
  sum_is(&[&every], &all);
  assert!(every.2.contains("8 cluster correlation expansions"), "{}", every.2);

  let zero = run("zero", S_PLUS, r#"[["+", "0", "-"]]"#);
  let upper = run("upper", S_PLUS, r#"[["+", "a", "-"]]"#);
  let lower = run("lower", S_PLUS, r#"[["+", "b", "-"]]"#);
  sum_is(&[&upper, &lower], &zero);
  assert!(upper.2.contains("\"detect\" step 1: [1, 0] -> [1, 1] -> [0, 1]; "), 
      "{}", upper.2);
  sum_is(&[&run("levels", S_PLUS, "[[[1, 0], [1, 1], [0, 1]]]")], &upper);
  // The bath contributes, and differs between the pathways.
  assert!(max_difference(&upper.0[2], &lower.0[2]) > 1e-3*upper.1.norm());

  // Sx = (S+ + S-)/2 also detects the mirror image, which is not selected.
  let mut half = run("half", "\"Sx\"", r#"[["+", "0", "-"]]"#);
  assert!(!half.2.contains("mirror image"), "{}", half.2);
  half.1 *= 2.0;
  half.0.iter_mut().flatten().for_each(|v| *v *= 2.0);
  sum_is(&[&half], &zero);
}
//------------------------------------------------------------------------------
// A row applies to the `detect` steps with as many pulses before them as it has
// entries. The rows select the primary and the stimulated echo. If the sequence
// starts with a delay, every initial element is used. An empty row belongs to a 
// `detect` step before the first pulse.
#[test]
fn int_test_rows_of_several_detect_steps(){
  let first = r#"["pulse","pi/2"], ["delay",8], ["pulse","pi/2"], 
    ["delay",8]"#;
  let second = r#"["delay","tau"], ["pulse","pi/2"], ["delay",8]"#;
  let detect = r#"["detect"]"#;
  let run = |name: &str, sequence: String, rows: &str| Input{
    central_spin: &select(rows), max_cluster_size: 2,
    ..Input::new(&format!("rows_{}", name), &sequence)}.run();
  let (both, a, text) = run("both", format!("[{}, {}, {}, {}]", first, detect,
        second, detect), r#"[["+", "-"], ["+", "0", "-"]]"#);
  assert!(text.contains("3 cluster correlation expansions"), "{}", text);
  let (one, a_one, _) = run("one", format!("[{}, {}]", first, detect), 
      r#"[["+", "-"]]"#);
  let (two, a_two, _) = run("two", format!("[{}, {}, {}]", first, second, 
        detect), r#"[["+", "0", "-"]]"#);
  assert!((a - a_one - a_two).norm() < 1e-12*a_two.norm());
  for order in 0..=2{
    let sum = one[order].iter().zip(two[order].iter()).map(|(v, w)| v + w)
      .collect::<Vec::<_>>();
    assert!(max_difference(&both[order], &sum) < 1e-12*a_two.norm());
  }

  let fid = r#"["pulse","pi/2"], ["delay","tau"], ["detect"]"#;
  let (delayed, a, text) = run("delay", format!("[[\"delay\",8], {}]", fid), 
      r#"[["-"]]"#);
  assert!(text.contains("2 cluster correlation expansions"), "{}", text);
  let (all, a_all, _) = Input{max_cluster_size: 2, 
    ..Input::new("rows_delay_all", &format!("[[\"delay\",8], {}]", fid))}.run();
  assert_eq!((delayed, a), (all, a_all));

  // The thermal state has no coherence before the first pulse.
  let (_, a, text) = run("empty_row", format!("[{}, {}]", detect, fid), 
      r#"[[], ["-"]]"#);
  assert!(a.norm() > 1e-3 && text.contains("1 cluster correlation expansions"),
      "{}", text);
  assert_eq!(text.matches("Warning: row 1 of").count(), 1, "{}", text);
}
//------------------------------------------------------------------------------
// The population of a level outside `transition` has only its own name. "0" does
// not include it, which the input check reports.
#[test]
fn int_test_populations_of_other_levels(){
  let fid = r#"[["pulse","pi/2"], ["delay","tau"], ["detect"]]"#;
  let input = |name: &str, rows: &str|{
    let central_spin = format!("{}\n{}", TRIPLET, select(rows));
    Input{detect: "[2, 2]", central_spin: &central_spin, max_cluster_size: 1,
      ..Input::new(name, fid)}.write()
  };
  let [any, level] = [("level_any", "[[\"*\"]]"), ("level_2", "[[[2, 2]]]")]
    .map(|(name, rows)|{
      let dir = input(name, rows);
      run_in(&dir);
      let signals = read_signals(&dir.join("out/signal.csv"));
      std::fs::remove_dir_all(&dir).unwrap();
      signals
    });
  assert!(any[1].iter().all(|v| v.norm() > 1e-3));
  assert_eq!(any, level);

  let dir = input("level_0", "[[\"0\"]]");
  for args in [vec!["-c", "input.toml"], vec!["input.toml"]]{
    let output = Command::new(env!("CARGO_BIN_EXE_clue_oxide")).args(&args)
      .current_dir(&dir).output().unwrap();
    let text = format!("{}{}", String::from_utf8(output.stdout).unwrap(),
        String::from_utf8(output.stderr).unwrap());
    assert!(!output.status.success() && text.contains("row 1 of \
central_spin.coherence_transfer_pathways selects no pathway"), "{}", text);
  }
  std::fs::remove_dir_all(&dir).unwrap();
}
//------------------------------------------------------------------------------
// In the Zeeman frame, "S+" detects the other coherence if the central spin 
// precesses in the opposite sense to an electron. It is "-" in both cases.
#[test]
fn int_test_sign_of_the_detected_coherence(){
  let fid = r#"[["pulse","pi/2"], ["delay","tau"], ["detect"]]"#;
  for (name, g, label) in [("electron", 2.0, "[0, 1];"), 
    ("reversed", -2.0, "[1, 0];")]
  {
    let central_spin = format!("frame = \"zeeman\"
g_matrix = [[{g:?}, 0.0, 0.0], [0.0, {g:?}, 0.0], [0.0, 0.0, {g:?}]]\n{}", 
        select("[[\"-\"]]"));
    let (_, a, text) = Input{central_spin: &central_spin, max_cluster_size: 1,
      ..Input::new(&format!("sign_{}", name), fid)}.run();
    assert!(a.norm() > 1e-3 && text.contains(&format!("step 1: {}", label)), 
        "{}", text);
  }
}
//------------------------------------------------------------------------------
// The populations after the first pulse are equal for a thermal S = 1/2, so this 
// row has no signal. The run says so once, and gives zero.
#[test]
fn int_test_row_without_a_signal(){
  let (signals, a, text) = Input{
    central_spin: &select(r#"[["0", "+", "-"]]"#), max_cluster_size: 1,
    orientations: vec![[0.48, 0.60, 0.64, 0.5], [0.0, 0.0, 1.0, 0.5]],
    ..Input::new("no_signal", STIMULATED)}.run();
  assert_eq!(a, Complex{re: 0.0, im: 0.0});
  assert!(signals.iter().flatten().all(|v| v.norm() == 0.0));
  for message in ["Warning: row 1 of central_spin.coherence_transfer_pathways \
has no pathway with a signal", 
    "Warning: the zero-delay amplitude of the averaged signal is zero"]
  {
    assert_eq!(text.matches(message).count(), 1, "{}: {}", message, text);
  }
}
//------------------------------------------------------------------------------
// The estimate of the dropped pathways is that of the whole sequence, with and 
// without a selection. It is compared with the amplitude of the whole sequence:
// it is above 1e-3 of that of the selected pathway, which has a quarter of it.
#[test]
fn int_test_estimate_with_a_selection(){
  let central_spin = select(r#"[["+", "a", "-"]]"#);
  let run = |name: &str, central_spin: &str|{
    let dir = Input{field: 0.08, protons: &PROTONS[..1], ensemble: true, 
      max_cluster_size: 1, central_spin, ..Input::new(name, STIMULATED)}
      .write();
    let text = run_in(&dir);
    let size = dropped_size(&dir);
    let a = load_zero_delay(dir.join("out/zero_delay.csv").to_str().unwrap())
      .unwrap().amplitude;
    std::fs::remove_dir_all(&dir).unwrap();
    assert!(!text.contains(DROPPED), "{}", text);
    (size, a)
  };
  let (size_all, a_all) = run("estimate_all", "");
  let (size, a) = run("estimate_selected", &central_spin);
  assert_eq!(size, size_all);
  assert!(size < 1e-3*a_all.norm() && size > 1e-3*a.norm(), "{} {} {}", size, 
      a_all, a);

  // Near the level crossing, the run warns, also if the output is loaded or 
  // completed from saved orientations. The amplitude of the selected pathways is
  // calculated again if its file cannot be read.
  let central_spin = format!("{}\n{}", TRIPLET, central_spin);
  let dir = Input{detect: "[1, 0]", field: 0.5358, ensemble: true, 
    central_spin: &central_spin, max_cluster_size: 1,
    orientations: vec![[0.0, 0.0, 1.0, 1.0]], 
    output: "orientation_signals = true",
    ..Input::new("crossing_selected", STIMULATED)}.write();
  let message = "of the zero-delay amplitude of the whole sequence";
  let first = run_in(&dir);
  assert_eq!(first.matches(message).count(), 1, "{}", first);
  let loaded = run_in(&dir);
  assert!(loaded.contains("already complete"), "{}", loaded);
  assert_eq!(loaded.matches(message).count(), 1, "{}", loaded);

  let zero_delay = |dir: &Path| load_zero_delay(
      dir.join("out/zero_delay.csv").to_str().unwrap()).unwrap();
  let (signals, a) = (read_signals(&dir.join("out/signal.csv")), 
      zero_delay(&dir));
  for path in ["structure_1/run_1", "structure_1", "."]{
    std::fs::remove_file(dir.join("out").join(path).join("signal.csv")).unwrap();
  }
  std::fs::write(dir.join(
        "out/structure_1/run_1/ori_theta_0deg_phi_0deg/zero_delay.csv"), 
      "re_zero_delay,im_zero_delay\n0,0\n").unwrap();
  let resumed = run_in(&dir);
  assert!(resumed.contains("Loaded the saved signal of this orientation"), "{}", 
      resumed);
  assert_eq!(resumed.matches(message).count(), 1, "{}", resumed);
  assert_eq!(read_signals(&dir.join("out/signal.csv")), signals);
  assert_eq!(zero_delay(&dir), a);
  std::fs::remove_dir_all(&dir).unwrap();
}
//------------------------------------------------------------------------------
// One pathway of 30 π/2 pulses, which have 2·4^28. A run that listed or 
// propagated the others would not finish.
#[test]
fn int_test_one_pathway_of_many(){
  let sequence = format!(r#"[{}["delay","tau"], ["detect"]]"#, 
      r#"["pulse","pi/2"], ["delay",1], "#.repeat(30));
  let row = format!(r#"[["+", {}"-"]]"#, "\"a\", ".repeat(28));
  let (signals, a, text) = Input{central_spin: &select(&row), 
    max_cluster_size: 2, ..Input::new("thirty", &sequence)}.run();
  assert!(text.contains("1 cluster correlation expansions"), "{}", text);
  assert!(!text.contains("Warning: the pulse sequence has"), "{}", text);
  assert!(!text.contains("Warning: the zero-delay amplitude"), "{}", text);
  assert!(a.norm() > 0.0 && signals[2].iter().all(|v| v.is_finite()));
  assert!((signals[0][0]/a - 1.0).norm() < 1e-9, "{} {}", signals[0][0], a);
}
//------------------------------------------------------------------------------
