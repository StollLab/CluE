// Integration tests of raw gCCE signals and their zero-delay amplitude
// (plan_norm.md, step 2). They run the clue_oxide binary as a subprocess, so
// that no other test shares the output log.
use clue_oxide::physical_constants::{BOLTZMANN,MUB};
use clue_oxide::signal::load_csv_to_vec_signals;
use clue_oxide::signal::zero_delay::{ZeroDelay,load_zero_delay};

use num_complex::Complex;
use std::path::{Path,PathBuf};
use std::process::Command;

const ASSET: &str = "assets/1omp_K26R1_0.003228966616048703_gcce.toml";
const STRUCTURE: &str = "assets/1omp_K26R1_0.003228966616048703.pdb";
const N: usize = 31;
// Hahn echoes, without and with a fixed delay of 4 steps of τ in each half.
const HAHN: &str = r#"[["pulse","pi/2"], ["delay","tau"], ["pulse","pi"], 
  ["delay","tau"], ["detect"]]"#;
const HAHN_FIXED: &str = r#"[["pulse","pi/2"], ["delay",4], ["delay","tau"], 
  ["pulse","pi"], ["delay",4], ["delay","tau"], ["detect"]]"#;

//------------------------------------------------------------------------------
// This function writes the 1omp gCCE input with a radius of 8 Å, 31 time 
// points in steps of 0.5 μs, the custom sequence `sequence`, and the 
// replacements `edits` to an empty directory for `name`, which it returns.
fn write_input(name: &str, sequence: &str, edits: &[(&str,&str)]) -> PathBuf{
  let dir = std::env::temp_dir().join(format!(
        "clue_oxide_int_test_raw_gcce_{}_{}", name, std::process::id()));
  let _ = std::fs::remove_dir_all(&dir);
  std::fs::create_dir_all(&dir).unwrap();

  let root = Path::new(env!("CARGO_MANIFEST_DIR"));
  let structure = root.join(STRUCTURE);
  let mut toml = std::fs::read_to_string(root.join(ASSET)).unwrap();
  for (old, new) in [
    (STRUCTURE, structure.to_str().unwrap()),
    ("radius = 300", "radius = 8"),
    ("number_timepoints = [301]", "number_timepoints = [31]"),
    ("tau_increments = [5e-2]", "tau_increments = [0.5]"),
    ("sequence = \"hahn\"", &format!("sequence = {}", sequence)),
    ("[output]", "[output]\n  directory = \"out\""),
  ].iter().chain(edits.iter()){
    assert_eq!(toml.matches(old).count(), 1, "{}", old);
    toml = toml.replace(old, new);
  }
  std::fs::write(dir.join("input.toml"), 
      format!("{}\n[run]\nrng_seed = 0\n", toml)).unwrap();
  dir
}
//------------------------------------------------------------------------------
// This function runs the input in `dir` and returns if it succeeded, and the
// terminal output.
fn run(dir: &Path) -> (bool,String){
  let output = Command::new(env!("CARGO_BIN_EXE_clue_oxide"))
    .arg("input.toml").current_dir(dir).output().unwrap();
  (output.status.success(), format!("{}{}", 
      String::from_utf8(output.stdout).unwrap(),
      String::from_utf8(output.stderr).unwrap()))
}
//------------------------------------------------------------------------------
// This function runs an input (`write_input()`) and returns the signals of
// all orders, the zero-delay amplitude, and the terminal output.
fn simulate(name: &str, sequence: &str, edits: &[(&str,&str)])
  -> (Vec::<Vec::<Complex::<f64>>>, ZeroDelay, String)
{
  let dir = write_input(name, sequence, edits);
  let (success, text) = run(&dir);
  assert!(success, "{}", text);
  let path = |file: &str| dir.join("out").join(file).to_str().unwrap()
    .to_string();
  let signals = load_csv_to_vec_signals(&path("signal.csv")).unwrap().1
    .into_iter().map(|s| s.data).collect();
  let zero_delay = load_zero_delay(&path("zero_delay.csv")).unwrap();
  std::fs::remove_dir_all(&dir).unwrap();
  (signals, zero_delay, text)
}
//------------------------------------------------------------------------------
// The amplitude enters the CCE product once, whatever the clusters are: the
// first point of a Hahn echo is the zero-delay amplitude at every order.
// It is tanh(g μ_B B/(2 k_B T))/2 for an isotropic g.
#[test]
fn int_test_amplitude_enters_the_product_once(){
  let (g, field, temperature) = (2.0023, 1.2, 50.0);
  let expected = 0.5*(g*MUB*field/(2.0*BOLTZMANN*temperature)).tanh();
  // The values of the input are replaced by g; those of the field and the
  // temperature are in the asset.
  let isotropic = ("g_matrix.values = [2.00841, 2.00604, 2.00223]", 
      "g_matrix.values = [2.0023, 2.0023, 2.0023]");
  let singles = ("partitioning = \"rotors\"", "partitioning = \"singles\"");
  for (name, edits) in [("rotors", &[isotropic][..]), 
    ("singles", &[isotropic, singles][..])]
  {
    let (signals, zero_delay, _) = simulate(name, HAHN, edits);
    let a = zero_delay.amplitude;
    assert!((a - expected).norm() < 1e-12*expected, "{} {}", a, expected);
    assert_eq!(signals.len(), 3);
    for signal in signals.iter(){
      assert!((signal[0]/a - 1.0).norm() < 1e-7, "{}: {}", name, signal[0]);
    }
    // The bath contributes at the orders 1 and 2.
    assert!((signals[2][N-1] - signals[0][N-1]).norm() > 1e-2*a.norm());
  }
}
//------------------------------------------------------------------------------
// The decay during a fixed delay stays in the signal: with 4 fixed steps, 
// point n is point n + 4 of the echo without them, and the amplitude is the
// same. (Divided by their first points, the signals would not agree.) T_dec
// is not calculated, since the signal before the fixed delay is not known.
#[test]
fn int_test_fixed_delay_keeps_the_decay(){
  let (plain, a_plain, text_plain) = simulate("plain", HAHN, &[]);
  let (fixed, a_fixed, text_fixed) = simulate("fixed", HAHN_FIXED, &[]);
  let a = a_plain.amplitude;
  assert_eq!(a, a_fixed.amplitude);
  for (v, v0) in fixed[2].iter().zip(plain[2].iter().skip(4)){
    assert!((v - v0).norm() < 1e-9*a.norm(), "{} {}", v, v0);
  }
  assert!((fixed[2][0]/a - 1.0).norm() > 1e-3, "{}", fixed[2][0]/a);

  // The trapezoidal sum over 2τ of the signal divided by the amplitude.
  let expected = plain[2].windows(2).map(|v| 0.5*((v[0] + v[1])/a).re)
    .sum::<f64>();
  let line = text_plain.lines().find(|l| l.starts_with("Structure average: "))
    .unwrap();
  let t_dec = line.split_once("T_dec = ").unwrap().1.split(' ').next()
    .unwrap().parse::<f64>().unwrap();
  assert!((t_dec - expected).abs() < 1e-9, "{} {}", t_dec, expected);

  assert!(!text_fixed.contains("T_dec = "));
  assert!(text_fixed.contains("T_dec is not calculated: the first point of \
the signal has the total delay time 4 μs, not 0"), "{}", text_fixed);
}
//------------------------------------------------------------------------------
// Two π/2 pulses leave no coherence at zero delay. The run warns about the 
// pathways and the amplitude, does not calculate T_dec, and saves the signal.
#[test]
fn int_test_negligible_amplitude_is_reported(){
  let (signals, zero_delay, text) = simulate("two_pulses", 
      r#"[["pulse","pi/2"], ["delay","tau"], ["pulse","pi/2"], ["detect"]]"#,
      &[]);
  assert!(zero_delay.is_negligible());
  assert_eq!(signals[2].len(), N);
  assert!(!text.contains("T_dec = "), "{}", text);
  for message in ["Warning: the pulse sequence has 2 \"pi/2\" pulses",
    "Structure average: T_dec is not calculated: the zero-delay amplitude is \
zero", "Warning: the zero-delay amplitude of the averaged signal is zero"]
  {
    assert_eq!(text.matches(message).count(), 1, "{}: {}", message, text);
  }

  let (_, _, text) = simulate("one_pulse", HAHN, &[]);
  assert!(!text.contains("Warning: the"), "{}", text);
}
//------------------------------------------------------------------------------
// An output with gCCE signals divided by their first point is not resumed.
// Its record has no signal convention.
#[test]
fn int_test_normalized_output_is_not_resumed(){
  let dir = write_input("convention", HAHN, &[]);
  assert!(run(&dir).0);
  let (success, text) = run(&dir);
  assert!(success && text.contains("already complete"), "{}", text);

  let manifest = dir.join("out/clue_manifest.toml");
  let record = std::fs::read_to_string(&manifest).unwrap();
  let marker = "\nsignal_convention: raw (not divided by the first point)";
  assert_eq!(record.matches(marker).count(), 1);
  std::fs::write(&manifest, record.replace(marker, "")).unwrap();
  let signal = std::fs::read(dir.join("out/signal.csv")).unwrap();

  let (success, text) = run(&dir);
  assert!(!success);
  assert!(text.contains("+ signal_convention: raw"), "{}", text);
  assert_eq!(std::fs::read(dir.join("out/signal.csv")).unwrap(), signal);
  std::fs::remove_dir_all(&dir).unwrap();
}
//------------------------------------------------------------------------------
