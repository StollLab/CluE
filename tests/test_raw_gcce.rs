// Integration tests of raw gCCE signals, CCE signals on the same scale, their
// zero-delay amplitude, and the unpolarized part of the initial state 
// (plan_norm.md, steps 2 to 4). They run the clue_oxide binary as a subprocess, so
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
// points in steps of 0.5 μs, the sequence `sequence` (a toml value), and the 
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
// amplitude, does not calculate T_dec, and saves the signal.
#[test]
fn int_test_negligible_amplitude_is_reported(){
  let (signals, zero_delay, text) = simulate("two_pulses", 
      r#"[["pulse","pi/2"], ["delay","tau"], ["pulse","pi/2"], ["detect"]]"#,
      &[]);
  assert!(zero_delay.is_negligible());
  assert_eq!(signals[2].len(), N);
  assert!(!text.contains("T_dec = "), "{}", text);
  for message in ["Structure average: T_dec is not calculated: the zero-delay amplitude is \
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
// CCE with a temperature and gCCE start at the same value, the zero-delay 
// amplitude, at every order. The two orientations have different weights and,
// for S = 1, very different amplitudes. In the asset, 
// detection_operator = |v_1⟩⟨v_0| for transition = [0, 1] and S = 1/2.
#[test]
fn int_test_cce_has_the_scale_of_gcce(){
  let orientations = [("grid = \"vector\"", "grid = \"vector_grid\""),
    ("vector = [0.67436015, 0.67436015, 0.3007936 ]", "vector_grid = \
[[0.67436015, 0.67436015, 0.3007936, 0.25], [0.0, 0.0, 1.0, 0.75]]")];
  let detection = "  detection_operator = [\n    [0.0,1.0],\n    [0.0,0.0],\n  ]";
  let triplet = |i: usize, j: usize| format!("  multiplicity = 3
  transition = [{}, {}]
  detection_operator = [{}, {}]
  zerofield.values = [-5000.0, -5000.0, 10000.0]
  zerofield.axes.x = [1.0, 0.0, 0.0]
  zerofield.axes.y = [0.0, 1.0, 0.0]", i, j, j, i);
  for (name, spin) in [("half", detection.to_string()), ("01", triplet(0,1)),
    ("12", triplet(1,2)), ("21", triplet(2,1))]
  {
    for sequence in ["hahn", "fid"]{
      let results = ["cce", "gcce"].map(|method|{
        let method_line = format!("method = \"{}\"", method);
        // A product state, so that the hyperfine couplings do not change the
        // amplitude of the gCCE clusters.
        let spin = format!("  density_matrix = \"thermal\"\n{}", spin);
        let (signals, zero_delay, _) = simulate(
            &format!("scale_{}_{}_{}", name, sequence, method), 
            &format!("\"{}\"", sequence), &[orientations[0], orientations[1],
            ("method = \"gcce\"", &method_line), (detection, &spin)]);
        let a = zero_delay.amplitude;
        assert!(a.norm() > 1e-3, "{}", a);
        assert_eq!(signals.len(), 3);
        for signal in signals.iter(){
          assert!((signal[0]/a - 1.0).norm() < 1e-9, "{} {} {}: {} {}", name, 
              sequence, method, signal[0], a);
        }
        a
      });
      assert!((results[0]/results[1] - 1.0).norm() < 1e-12, "{} {}: {:?}", 
          name, sequence, results);
    }
  }
}
//------------------------------------------------------------------------------
// CCE without a temperature starts at 1.
#[test]
fn int_test_cce_without_a_temperature_starts_at_one(){
  let (signals, zero_delay, _) = simulate("no_temperature", "\"hahn\"", &[
      ("method = \"gcce\"", "method = \"cce\""), 
      ("  temperature = 50\n", "")]);
  assert_eq!(zero_delay.amplitude, Complex::new(1.0, 0.0));
  assert!(signals.iter().all(|s| (s[0] - 1.0).norm() < 1e-12));
}
//------------------------------------------------------------------------------
// The largest difference of two highest-order signals.
fn max_difference(a: &[Vec::<Complex::<f64>>], b: &[Vec::<Complex::<f64>>]) 
  -> f64
{
  a[2].iter().zip(b[2].iter()).map(|(v,w)| (v - w).norm()).fold(0.0, f64::max)
}
const KEEP: &str = "[central_spin]\n  drop_unpolarized_density_matrix = false";
//------------------------------------------------------------------------------
// One π/2 pulse gives no signal from the unpolarized part, apart from the 
// mixing of the electron levels, for the joint thermal state and for a 
// product state. For the named echo, the difference is not zero (8e-8 when 
// written), so the key is used; for the FID, it is of the size of rounding 
// errors. A custom sequence has no pathway for this part.
#[test]
fn int_test_unpolarized_part_does_not_change_an_echo(){
  for (name, sequence) in [("hahn", "\"hahn\""), ("custom", HAHN), ("fid", 
        r#"[["pulse","pi/2"], ["delay","tau"], ["detect"]]"#)]
  {
    for (state, line) in [("joint", ""), 
      ("product", "\n  density_matrix = \"thermal\"")]
    {
      let run = |key: &str|{
        let lines = format!("{}{}", key, line);
        simulate(&format!("unpolarized_{}_{}_{}", name, state, key.len()),
            sequence, &[("[central_spin]", &lines)])
      };
      let (dropped, a, _) = run("[central_spin]");
      let (kept, a_kept, _) = run(KEEP);
      assert!((a.amplitude - a_kept.amplitude).norm() 
          < 1e-12*a.amplitude.norm());
      let difference = max_difference(&dropped, &kept)/a.amplitude.norm();
      assert!(difference < 1e-6, "{} {}: {}", name, state, difference);
      if name == "hahn"{
        assert!(difference > 1e-9, "{} {}: {}", name, state, difference);
      }
    }
  }
}
//------------------------------------------------------------------------------
// A stimulated echo with fixed delays of 40 steps before and after the storage.
const STIMULATED: &str = r#"[["pulse","pi/2"], ["delay",40], ["pulse","pi/2"], 
  ["delay","tau"], ["pulse","pi/2"], ["delay",40], ["detect"]]"#;
//------------------------------------------------------------------------------
// This function runs an electron with three protons in one cluster of the
// largest size, for which the CCE product is the exact signal, with the 
// replacements `edits`. It returns the highest-order signals of the instances,
// the zero-delay amplitude, and the terminal output.
fn simulate_three_spins(name: &str, edits: &[(&str,&str)]) 
  -> (Vec::<Vec::<Complex::<f64>>>, Complex::<f64>, String)
{
  let dir = std::env::temp_dir().join(format!(
        "clue_oxide_int_test_three_spins_{}_{}", name, std::process::id()));
  let _ = std::fs::remove_dir_all(&dir);
  std::fs::create_dir_all(&dir).unwrap();
  let pdb = [[2.2, 1.0, 1.5], [3.3, -0.4, 1.9], [1.4, 2.4, 2.3]].iter()
    .enumerate().map(|(i, r)| format!("HETATM{:5}  H{}  LIG A{:4}    {:8.3}\
{:8.3}{:8.3}  1.00  0.00           H\n", i + 1, i + 1, i + 1, r[0], r[1], r[2]))
    .collect::<String>();
  std::fs::write(dir.join("h3.pdb"), pdb).unwrap();

  let mut toml = format!(r##"
[structure]
file = "h3.pdb"
radius = 100
infer_bonds = false
[central_spin]
position = [0.0, 0.0, 0.0]
detection_operator = "S+"
density_matrix = "thermal"
drop_unpolarized_density_matrix = true
[conditions]
magnetic_field = 1.2
temperature = 50
[pulse_sequence]
sequence = {}
number_timepoints = [101]
tau_increments = [0.01]
[cluster_expansion]
method = "gcce"
max_cluster_size = 3
ensemble = true
[run]
rng_seed = 1
number_runs = 1
[output]
directory = "out"
"##, STIMULATED);
  for (old, new) in edits.iter(){
    assert_eq!(toml.matches(old).count(), 1, "{}", old);
    toml = toml.replace(old, new);
  }
  std::fs::write(dir.join("input.toml"), toml).unwrap();
  let (success, text) = run(&dir);
  assert!(success, "{}", text);

  let signals = (1..).map(|k| dir.join(format!(
          "out/structure_1/run_{}/signal.csv", k)))
    .take_while(|file| file.exists())
    .map(|file| load_csv_to_vec_signals(file.to_str().unwrap()).unwrap().1
        .pop().unwrap().data).collect();
  let a = load_zero_delay(dir.join("out/zero_delay.csv").to_str().unwrap())
    .unwrap().amplitude;
  std::fs::remove_dir_all(&dir).unwrap();
  (signals, a, text)
}
const KEEP_THREE: (&str,&str) = ("drop_unpolarized_density_matrix = true",
    "drop_unpolarized_density_matrix = false");
//------------------------------------------------------------------------------
// The unpolarized part of a stimulated echo is the polarization of the nuclei,
// transferred to the electron. For a thermal bath, a separate numpy model of
// these spins (report_norm.md, 15.7) gives 1.8e-5 of the amplitude. A sampled
// bath is fully polarized: with the part, some instances exceed the 
// amplitude, which the polarization of the electron alone does not allow.
#[test]
fn int_test_unpolarized_part_of_a_stimulated_echo(){
  // The largest difference of the signals of all instances.
  let difference = |a: &[Vec::<Complex::<f64>>], b: &[Vec::<Complex::<f64>>]|{
    assert_eq!(a.len(), b.len());
    a.iter().flatten().zip(b.iter().flatten()).map(|(v, w)| (v - w).norm())
      .fold(0.0, f64::max)
  };
  let sampled = [("ensemble = true", "ensemble = false"), 
    ("number_runs = 1", "number_runs = 50")];
  let whole = ("density_matrix = \"thermal\"", 
      "density_matrix = [[0.492, 0.0], [0.0, 0.508]]");
  let traceless = ("density_matrix = \"thermal\"", 
      "density_matrix = [[-0.008, 0.0], [0.0, 0.008]]");
  // The runs are independent, so they run at the same time.
  let inputs = [
    ("thermal", vec![]),
    ("thermal_keep", vec![KEEP_THREE]),
    ("sampled", sampled.to_vec()),
    ("sampled_keep", vec![sampled[0], sampled[1], KEEP_THREE]),
    ("whole", vec![sampled[0], sampled[1], whole]),
    ("traceless", vec![sampled[0], sampled[1], traceless, KEEP_THREE]),
  ];
  let results = std::thread::scope(|scope|{
    let threads = inputs.iter().map(|(name, edits)| 
        scope.spawn(move || simulate_three_spins(name, edits)))
      .collect::<Vec::<_>>();
    threads.into_iter().map(|thread| thread.join().unwrap())
      .collect::<Vec::<_>>()
  });
  let [thermal, thermal_keep, sampled, sampled_keep, whole, traceless] 
    = results.as_slice() else{ panic!("{}", results.len()); };

  let ((dropped, a, _), (kept, a_kept, _)) = (thermal, thermal_keep);
  assert!((a - a_kept).norm() < 1e-12*a.norm());
  let change = difference(dropped, kept)/a.norm();
  assert!(change > 1e-6 && change < 1e-4, "{}", change);

  let largest = |(signals, a, _): &(Vec::<Vec::<Complex::<f64>>>, 
        Complex::<f64>, String)|{
    assert_eq!(signals.len(), 50);
    signals.iter().flatten().map(|v| v.norm()).fold(0.0, f64::max)/a.norm()
  };
  let max_dropped = largest(sampled);
  assert!(max_dropped < 1.0 + 1e-9, "{}", max_dropped);
  let max_kept = largest(sampled_keep);
  assert!(max_kept > 1.1, "{}", max_kept);

  // Dropping the part is the same as giving the traceless matrix.
  let ((dropped, a, _), (expected, _, _)) = (whole, traceless);
  assert!((a.norm() - 0.008).abs() < 1e-12, "{}", a);
  assert!(difference(dropped, expected) < 1e-9*a.norm());
}
//------------------------------------------------------------------------------
// A run warns if the dropped part is not small: with electrons in the bath, or
// a nucleus as central spin. Changing any one condition removes the warning.
#[test]
fn int_test_polarized_bath_is_reported(){
  let electrons = ("[output]", "[[groups]]\nname = \"bath\"\n\
require.elements = \"H\"\nisotopes = {e = 1.0}\n[output]");
  let short = ("number_timepoints = [101]", "number_timepoints = [3]");
  let sequence = format!("sequence = {}", STIMULATED);
  let hahn = (sequence.as_str(), "sequence = \"hahn\"");
  let proton = ("position = [0.0, 0.0, 0.0]", 
      "position = [0.0, 0.0, 0.0]\nidentity = \"1H\"");
  // The name, the number of warnings, and the replacements.
  type Case<'a> = (&'a str, usize, Vec::<(&'a str,&'a str)>);
  let cases: [Case; 10] = [
    ("electrons", 1, vec![electrons]),
    ("cce", 1, vec![electrons, ("method = \"gcce\"", "method = \"cce\"")]),
    ("two_instances", 1, vec![electrons, 
     ("number_runs = 1", "number_runs = 2")]),
    ("proton", 1, vec![proton]),
    ("protons", 0, vec![]),
    ("one_pulse", 0, vec![electrons, hahn]),
    ("keep", 0, vec![electrons, KEEP_THREE]),
    ("no_temperature", 0, vec![electrons, ("temperature = 50\n", ""),
     ("density_matrix = \"thermal\"", 
      "density_matrix = [[-0.008, 0.0], [0.0, 0.008]]")]),
    ("cce", 0, vec![electrons, hahn, 
     ("method = \"gcce\"", "method = \"cce\"")]),
    ("proton_one_pulse", 0, vec![proton, hahn]),
  ];
  for (name, expected, mut edits) in cases{
    edits.push(short);
    let (_, _, text) = simulate_three_spins(name, &edits);
    assert_eq!(text.matches("Warning: the bath has spins whose polarization \
is not small").count(), expected, "{}: {}", name, text);
  }
}
//------------------------------------------------------------------------------
// The CCE product diverges if the central spin alone has a very small signal, 
// here in the element [2, 1] of "S+", from a coherence of 1e-6 in the density
// matrix. The run says so, also when the output is loaded. A Hahn echo has no 
// such warning, and neither has a stimulated echo, which diverged when its 
// pathways were in one expansion.
#[test]
fn int_test_diverging_signal_is_reported(){
  let diverges = "Warning: the cluster correlation expansion diverges";
  let detection = "  detection_operator = [\n    [0.0,1.0],\n    [0.0,0.0],\n  ]";
  let dir = write_input("diverging", "\"hahn\"", &[(detection, 
    "  multiplicity = 3
  transition = [0, 1]
  detection_operator = \"S+\"
  density_matrix = [[0.3, 1e-6, 0.0], [1e-6, 0.33, 0.0], [0.0, 0.0, 0.37]]
  zerofield.values = [-5000.0, -5000.0, 10000.0]
  zerofield.axes.x = [1.0, 0.0, 0.0]
  zerofield.axes.y = [0.0, 1.0, 0.0]")]);
  let (success, text) = run(&dir);
  assert!(success, "{}", text);
  assert_eq!(text.matches(diverges).count(), 1, "{}", text);
  let (success, text) = run(&dir);
  assert!(success && text.contains("already complete"), "{}", text);
  assert_eq!(text.matches(diverges).count(), 1, "{}", text);
  std::fs::remove_dir_all(&dir).unwrap();

  let stimulated = r#"[["pulse","pi/2"], ["delay",1], ["pulse","pi/2"], 
    ["delay","tau"], ["pulse","pi/2"], ["delay",1], ["detect"]]"#;
  for (name, sequence) in [("hahn", HAHN), ("stimulated", stimulated)]{
    let (_, _, text) = simulate(&format!("not_diverging_{}", name), sequence, 
        &[]);
    assert!(!text.contains(diverges), "{}", text);
  }
}
//------------------------------------------------------------------------------
// Without a field, the levels have equal populations, so the amplitude and all
// CCE signals are zero. Without a temperature, the signal starts at 1.
#[test]
fn int_test_cce_without_polarization_is_reported(){
  let cce = ("method = \"gcce\"", "method = \"cce\"");
  let no_field = ("magnetic_field = 1.2", "magnetic_field = 0.0");
  let warning = "Warning: the zero-delay amplitude of the averaged signal is \
zero";
  let (signals, zero_delay, text) = simulate("no_field", "\"hahn\"", 
      &[cce, no_field]);
  assert!(zero_delay.is_negligible());
  assert!(signals.iter().flatten().all(|v| v.norm() == 0.0));
  assert_eq!(text.matches(warning).count(), 1, "{}", text);
  for message in ["The signals of method = \"cce\" are multiplied by this \
amplitude at each orientation", 
    "but the bath is then at infinite temperature as well"]
  {
    assert!(text.contains(message), "{}: {}", message, text);
  }
  assert!(!text.contains("T_dec = "), "{}", text);

  let (signals, _, text) = simulate("no_field_no_temperature", "\"hahn\"", 
      &[cce, no_field, ("  temperature = 50\n", "")]);
  assert!((signals[2][0] - 1.0).norm() < 1e-12);
  assert!(!text.contains(warning) && text.contains("T_dec = "), "{}", text);
}
//------------------------------------------------------------------------------
