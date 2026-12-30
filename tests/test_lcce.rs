// Integration tests of local CCE (cluster_expansion.clustering.local) and of
// the reported decoherence time (plan_lcce.md). They run the clue_oxide
// binary as a subprocess, so that no other test shares the output log.
use clue_oxide::signal::load_csv_to_vec_signals;
use clue_oxide::signal::zero_delay::load_zero_delay;

use std::path::{Path,PathBuf};
use std::process::Command;

const ASSET: &str = "assets/1omp_K26R1_0.003228966616048703.toml";
const STRUCTURE: &str = "assets/1omp_K26R1_0.003228966616048703.pdb";
const LOCAL: &str = "[cluster_expansion.clustering.local]";

type Signals = Vec::<Vec::<num_complex::Complex::<f64>>>;

//------------------------------------------------------------------------------
// This function runs the 1omp test input (Hahn echo, one orientation) with
// single spins, a radius of `radius` Å, clusters of up to `size` spins, and
// the lines `extra` at its end, in an empty directory for `name`. It returns
// the directory and the terminal output.
fn run(name: &str, radius: usize, size: usize, extra: &str) 
  -> (PathBuf,String)
{
  let dir = std::env::temp_dir().join(format!(
        "clue_oxide_int_test_lcce_{}_{}", name, std::process::id()));
  let _ = std::fs::remove_dir_all(&dir);
  std::fs::create_dir_all(&dir).unwrap();

  let root = Path::new(env!("CARGO_MANIFEST_DIR"));
  let mut toml = std::fs::read_to_string(root.join(ASSET)).unwrap();
  for (old, new) in [
    (STRUCTURE, root.join(STRUCTURE).to_str().unwrap().to_string()),
    ("radius = 300", format!("radius = {}", radius)),
    ("number_timepoints = [301]", "number_timepoints = [41]".to_string()),
    ("tau_increments = [5e-2]", "tau_increments = [0.25]".to_string()),
    ("max_cluster_size = 2", format!("max_cluster_size = {}", size)),
    ("max_spins = 3", format!("max_spins = {}", size)),
    ("partitioning = \"rotors\"", "partitioning = \"singles\"".to_string()),
    ("  hahn_mod_depth = 2e-7\n  hahn_taylor_4 = 4e-13\n", String::new()),
    ("auxiliary_signals = false", "auxiliary_signals = true".to_string()),
    ("[output]", "[output]\n  directory = \"out\"".to_string()),
  ]{
    assert!(toml.contains(old), "{}", old);
    toml = toml.replace(old, &new);
  }
  std::fs::write(dir.join("input.toml"), 
      format!("{}\n[run]\nrng_seed = 0\n{}\n", toml, extra)).unwrap();

  let output = rerun(&dir);
  (dir, output)
}
//------------------------------------------------------------------------------
// This function runs the input in `dir` (again).
fn rerun(dir: &Path) -> String{
  let output = Command::new(env!("CARGO_BIN_EXE_clue_oxide"))
    .arg("input.toml").current_dir(dir).output().unwrap();
  let text = format!("{}{}", String::from_utf8(output.stdout).unwrap(),
      String::from_utf8(output.stderr).unwrap());
  assert!(output.status.success(), "{}", text);
  text
}
//------------------------------------------------------------------------------
// The signals of all orders, divided by the zero-delay amplitude.
fn signals(dir: &Path) -> Signals{
  let path = |file: &str| dir.join("out").join(file).to_str().unwrap()
    .to_string();
  let v0 = load_zero_delay(&path("zero_delay.csv")).unwrap().amplitude;
  load_csv_to_vec_signals(&path("signal.csv")).unwrap().1.into_iter()
    .map(|signal| signal.scale(1.0/v0).data).collect()
}
//------------------------------------------------------------------------------
fn max_difference(a: &Signals, b: &Signals, order: usize) -> f64{
  assert_eq!(a[order].len(), 41);
  assert_eq!(a[order].len(), b[order].len());
  a[order].iter().zip(b[order].iter()).map(|(x,y)| (x - y).norm())
    .fold(0.0, f64::max)
}
//------------------------------------------------------------------------------
// The remote pairs of Eq. (5) make 2-LCCE equal to 2-CCE. At order 3, LCCE
// leaves out most clusters, so the signal is close to that of CCE, but not
// equal; the pairs are still all there.
#[test]
fn test_2_lcce_equals_2_cce(){
  let mut dirs = Vec::<PathBuf>::new();
  for size in [2,3]{
    let (dir_cce, _) = run(&format!("cce_{}", size), 8, size, "");
    let (dir_lcce, output) = run(&format!("lcce_{}", size), 8, size, LOCAL);
    assert!(output.contains("distinct local clusters (localizer: distance)"));

    let (cce, lcce) = (signals(&dir_cce), signals(&dir_lcce));
    for order in 0..=2{
      assert!(max_difference(&cce, &lcce, order) < 1e-12, "{}", order);
    }
    if size == 3{
      let difference = max_difference(&cce, &lcce, 3);
      assert!(difference > 1e-9, "{}", difference);
    }
    dirs.append(&mut vec![dir_cce, dir_lcce]);
  }
  for dir in dirs.iter(){
    std::fs::remove_dir_all(dir).unwrap();
  }
}
//------------------------------------------------------------------------------
// An interrupted run reads its saved auxiliary signals back by the position
// of the clusters, so a second process must build the same cluster list.
// All signal.csv files and the clusters' auxiliary signals of the largest 
// size are removed; the resumed run must give the same signal.
#[test]
fn test_lcce_resumes_from_auxiliary_signals(){
  let (dir, _) = run("resume", 8, 3, LOCAL);
  let expected = signals(&dir);
  let find = |suffix: &str| -> Vec::<PathBuf>{
    let mut found = Vec::<PathBuf>::new();
    let mut todo = vec![dir.join("out")];
    while let Some(path) = todo.pop(){
      for entry in std::fs::read_dir(path).unwrap(){
        let path = entry.unwrap().path();
        if path.is_dir(){
          todo.push(path);
        }else if path.to_str().unwrap().ends_with(suffix){
          found.push(path);
        }
      }
    }
    found
  };
  assert!(!find("cluster_size_2_batch_0.csv").is_empty());
  let last_batch = find("cluster_size_3_batch_0.csv");
  assert_eq!(last_batch.len(), 1);
  let last_batch_text = std::fs::read_to_string(&last_batch[0]).unwrap();
  for path in find("signal.csv").iter().chain(last_batch.iter()){
    std::fs::remove_file(path).unwrap();
  }

  rerun(&dir);
  assert!(max_difference(&expected, &signals(&dir), 3) < 1e-12);
  // The header names the clusters, in order.
  let header = |text: &str| text.lines().next().unwrap().to_string();
  assert_eq!(header(&std::fs::read_to_string(&last_batch[0]).unwrap()),
      header(&last_batch_text));
  std::fs::remove_dir_all(&dir).unwrap();
}
//------------------------------------------------------------------------------
// The decoherence time is reported for the orientation and the three 
// averages, which are equal here, without LCCE, and again when the complete 
// output is loaded. It is the trapezoidal integral of signal.csv over 2τ.
#[test]
fn test_decoherence_time_is_reported(){
  let (dir, output) = run("t_dec", 8, 2, "");
  let v = signals(&dir).pop().unwrap();
  let t_dec = v.windows(2).map(|v| 0.5*(2.0*0.25)*(v[0] + v[1]).re)
    .sum::<f64>()/v[0].re;

  let value = |output: &str, label: &str, name: &str| -> f64{
    let start = format!("{}: T_dec = ", label);
    let lines = output.lines().filter(|l| l.starts_with(&start))
      .collect::<Vec::<&str>>();
    assert_eq!(lines.len(), 1, "{}: {}", label, output);
    let (_, text) = lines[0].split_once(&format!("{} = ", name)).unwrap();
    text.split([' ',';']).next().unwrap().trim_end_matches('.').parse()
      .unwrap()
  };
  for label in ["Orientation", "Orientation average",
    "System instance average", "Structure average"]
  {
    assert!((value(&output,label,"T_dec") - t_dec).abs() < 1e-9);
    assert!((value(&output,label,"delay_max") - 20.0).abs() < 1e-9);
    let ratio = value(&output,label,"|V(delay_max)/V(0)|");
    assert!((ratio - (v[40]/v[0]).norm()).abs() < 1e-9);
  }
  assert!(output.contains(" μs; delay_max"));

  let output = rerun(&dir);
  assert!(output.contains("already complete"));
  assert!((value(&output,"Structure average","T_dec") - t_dec).abs() < 1e-9);
  let log = std::fs::read_to_string(dir.join("out/output_log.txt")).unwrap();
  assert_eq!(log.matches("Structure average: T_dec").count(), 2);
  std::fs::remove_dir_all(&dir).unwrap();
}
//------------------------------------------------------------------------------
