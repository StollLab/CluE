// Integration tests of conditions.rotating_frame_frequency
// (plan_rotating_frame.md): full runs of the FID with CCE and gCCE.
use clue_oxide::config::Config;
use clue_oxide::io::FromTOMLString;
use clue_oxide::run;
use clue_oxide::signal::load_csv_to_vec_signals;
use clue_oxide::signal::zero_delay::load_zero_delay;

use num_complex::Complex;
use std::f64::consts::PI;

type Data = Vec::<Complex::<f64>>;

const ASSET_GCCE: &str = "assets/1omp_K26R1_0.003228966616048703_gcce.toml";
const ISOTROPIC: &str = "g_matrix.values = [2.0023, 2.0023, 2.0023]";
const ANISOTROPIC: &str = "g_matrix.values = [2.00841, 2.00604, 2.00223]";
// μ_B/h (Hz/T), CODATA 2018.
const MUB_OVER_H: f64 = 1.399_624_493_61e10;
const FIELD: f64 = 1.2;
const DT: f64 = 1.0e-9;

//------------------------------------------------------------------------------
// An FID of the gCCE asset with 1 ns steps. `frequency` is the rotating frame
// frequency in MHz, `None` if the key is not set. `edits` are replacements.
struct Input<'a>{
  name: &'a str,
  method: &'a str,
  g_matrix: &'a str,
  frequency: Option<f64>,
  edits: &'a [(&'a str, &'a str)],
}
impl Input<'_>{
  //----------------------------------------------------------------------------
  fn directory(&self) -> String{
    std::env::temp_dir().join(format!("clue_oxide_int_test_frame_{}_{}_{}",
          self.name, self.method, std::process::id()))
      .to_str().unwrap().to_string()
  }
  //----------------------------------------------------------------------------
  fn config(&self) -> Config{
    let mut toml = std::fs::read_to_string(ASSET_GCCE).unwrap();
    let method = format!("method = \"{}\"", self.method);
    let field = match self.frequency{
      Some(frequency) => format!(
          "magnetic_field = {}\n  rotating_frame_frequency = {:?}", FIELD, 
          frequency),
      None => format!("magnetic_field = {}", FIELD),
    };
    let output = format!("[output]\n  directory = '{}'", self.directory());
    let edits = [
      ("method = \"gcce\"", method.as_str()),
      ("magnetic_field = 1.2", field.as_str()),
      ("sequence = \"hahn\"", "sequence = \"fid\""),
      ("tau_increments = [5e-2]", "tau_increments = [1e-3]"),
      (ANISOTROPIC, self.g_matrix),
      ("[output]", output.as_str()),
    ];
    for (old, new) in edits.iter().chain(self.edits.iter()){
      assert_eq!(toml.matches(old).count(), 1, "{}", old);
      toml = toml.replace(old, new);
    }
    Config::from_toml_string(&toml).unwrap()
  }
  //----------------------------------------------------------------------------
  // The signals of orders 0, 1, ... of a run into an empty directory. The
  // gCCE signals are divided by the zero-delay amplitude, so that they start
  // at 1 like those of CCE.
  fn signals(&self) -> Vec::<Data>{
    self.signals_and_amplitude().0
  }
  //----------------------------------------------------------------------------
  // The result of `signals()` and the amplitude by which it was divided.
  fn signals_and_amplitude(&self) -> (Vec::<Data>, Complex::<f64>){
    let dir = self.directory();
    let _ = std::fs::remove_dir_all(&dir);
    run(self.config()).unwrap();
    let (_, signals) = load_csv_to_vec_signals(
        &format!("{}/signal.csv", dir)).unwrap();
    let zero_delay = load_zero_delay(&format!("{}/zero_delay.csv", dir))
      .unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    let v0 = match self.method{
      "gcce" => zero_delay.amplitude,
      _ => Complex::new(1.0, 0.0),
    };
    (signals.into_iter().map(|s| s.scale(1.0/v0).data).collect(), v0)
  }
  //----------------------------------------------------------------------------
}
//------------------------------------------------------------------------------
fn rmsd(a: &[Complex::<f64>], b: &[Complex::<f64>]) -> f64{
  assert_eq!(a.len(), b.len());
  (a.iter().zip(b.iter()).map(|(v,w)| (v - w).norm_sqr()).sum::<f64>()
    /(a.len() as f64)).sqrt()
}
//------------------------------------------------------------------------------
// exp(i2πνt) at the time points of the FID.
fn phase(frequency: f64) -> Data{
  (0..301).map(|n| 
      Complex::new(0.0, 2.0*PI*frequency*(n as f64)*DT).exp()).collect()
}
//------------------------------------------------------------------------------
// For an isotropic g-matrix and no zero-field splitting, the 0-cluster
// signals of CCE and gCCE are equal: exp(i2π(ν_e - ν_rotating_frame)t). It is
// one with the default frequency, since every orientation is on resonance.
// ν_e is known only to the digits of the constants, so the analytic phase has
// a looser tolerance than the comparison of the methods.
#[test]
fn int_test_zero_cluster_signals_of_cce_and_gcce_are_equal(){
  let nu_e = 2.0023*MUB_OVER_H*FIELD;
  for (name, frequency) in [("lab", Some(0.0)), ("default", None), 
    ("offset", Some(nu_e*1e-6 - 20.0))]
  {
    let bare = |method| Input{name: &format!("zero_{}", name), method, 
      g_matrix: ISOTROPIC, frequency, edits: &[
        ("max_cluster_size = 2", "max_cluster_size = 0"),
        ("radius = 300", "radius = 8")]}.signals().remove(0);
    let cce = bare("cce");
    let gcce = bare("gcce");
    let difference = rmsd(&cce, &gcce);
    println!("{}: RMSD of the 0-cluster signals = {}", name, difference);
    assert!(difference < 1e-9, "{}: {}", name, difference);

    let offset = match frequency{
      Some(f) => nu_e - f*1e6,
      None => 0.0,
    };
    assert!(rmsd(&cce, &phase(offset)) < 1e-2, "{}", name);
  }
}
//------------------------------------------------------------------------------
// The FIDs of the full proton bath, without the 14N and with an isotropic g:
// the conditions of int_test_gcce_agrees_with_cce_without_14n (Hahn), whose
// tolerance is used. In the lab frame, the CCE FID is the one in the
// rotating frame times the phase of the frame, once (report_issues.md FD1).
#[test]
fn int_test_fid_of_cce_and_gcce_agree(){
  let edits = [("  14N.hyperfine.values = [14.7,14.7,101.4]",
    "  14N.active = false\n  14N.hyperfine.values = [14.7,14.7,101.4]")];
  let nu_mhz = 33.0e3;
  let fid = |name, method, frequency| Input{name, method, frequency,
    g_matrix: ISOTROPIC, edits: &edits}.signals().pop().unwrap();

  let cce = fid("bath_default", "cce", None);
  let gcce = fid("bath_default", "gcce", None);
  let difference = rmsd(&cce, &gcce);
  println!("RMSD of the FIDs, CCE vs gCCE = {}", difference);
  assert!(difference < 3e-4, "{}", difference);
  // The FID decays, so the comparison is not of constants.
  assert!(cce[50].norm() < 0.5);

  for (method, default) in [("cce", &cce), ("gcce", &gcce)]{
    let lab = fid("bath_lab", method, Some(0.0));
    let rotating = fid("bath_rotating", method, Some(nu_mhz));
    let expected = lab.iter().zip(phase(-nu_mhz*1e6))
      .map(|(v, p)| v*p).collect::<Data>();
    assert!(rmsd(&rotating, &expected) < 1e-9, "{}", method);
    assert!(rmsd(&lab, default) > 0.1, "{}", method);
  }
}
//------------------------------------------------------------------------------
// With a sampled, polarized bath state, the FID of the bath is complex, so
// the comparison is sensitive to the sense of rotation of the bath part
// relative to the phase of the central spin (report_issues.md FR1, FR4). A
// negative g gives a central spin with a positive gyromagnetic ratio, whose
// ground state is m_S = +1/2.
// When written, the RMSD was 2.5e-3 (the non-secular terms that CCE drops)
// and 1.4 for the complex conjugate.
#[test]
fn int_test_sense_of_rotation_with_a_polarized_bath(){
  let edits = [
    ("  14N.hyperfine.values = [14.7,14.7,101.4]",
     "  14N.active = false\n  14N.hyperfine.values = [14.7,14.7,101.4]"),
    ("ensemble = true", "ensemble = false"),
    ("[central_spin]", "[central_spin]\n  density_matrix = \"thermal\""),
    // The same sampled bath states for both methods.
    ("[orientations]", "[run]\n  rng_seed = 5\n\n[orientations]"),
  ];
  let nu_mhz = 2.0023*MUB_OVER_H*FIELD*1e-6;
  for (name, g_matrix) in [("electron", ISOTROPIC), 
    ("positive_gamma", "g_matrix.values = [-2.0023, -2.0023, -2.0023]")]
  {
    for (frame, frequency) in [("default", None), 
      ("offset", Some(nu_mhz - 20.0)), ("lab", Some(0.0))]
    {
      let fid = |method| Input{name: &format!("{}_{}", name, frame), method, 
        g_matrix, frequency, edits: &edits}.signals().pop().unwrap();
      let cce = fid("cce");
      let gcce = fid("gcce");
      let conjugate = gcce.iter().map(|v| v.conj()).collect::<Data>();
      let difference = rmsd(&cce, &gcce);
      println!("{}, {}: RMSD of the FIDs = {}", name, frame, difference);
      assert!(difference < 1e-2, "{} {}: {}", name, frame, difference);
      assert!(rmsd(&cce, &conjugate) > 0.5, "{} {}", name, frame);
    }
  }
}
//------------------------------------------------------------------------------
// The frame has one frequency for all orientations, by default the mean of
// the resonance frequencies, so the g-anisotropy stays in the FID: with two
// orientations of equal weight, the bare signal is 
// (a_0 exp(iπΔν t) + a_1 exp(-iπΔν t))/(a_0 + a_1). The amplitudes a_i of the
// orientations are 1 for CCE, which gives cos(πΔν t). For gCCE, they follow
// the polarization of the electron, tanh(hν_i/(2 k_B T))/2.
// The g-matrix is that of the nitroxide; its axes come from the structure, 
// so ν_i is measured from the lab-frame signal of each orientation.
#[test]
fn int_test_default_frequency_is_the_mean_over_orientations(){
  let vectors = ["[1.0, 0.0, 0.0]", "[0.0, 0.0, 1.0]"];
  let vector = "  grid = \"vector\"\n  vector = \
[0.67436015, 0.67436015, 0.3007936 ]";
  let small = [("max_cluster_size = 2", "max_cluster_size = 0"),
    ("radius = 300", "radius = 8")];

  for method in ["cce", "gcce"]{
    let (lab, amplitudes): (Vec::<Data>, Data) = vectors.iter().map(|v|{
      let new = format!("  grid = \"vector\"\n  vector = {}", v);
      let (mut signals, amplitude) = Input{name: "one_orientation", method, 
        g_matrix: ANISOTROPIC, frequency: Some(0.0), 
        edits: &[small[0], small[1], (vector, &new)]}.signals_and_amplitude();
      (signals.remove(0), amplitude)
    }).unzip();

    let new = "  grid = \"vector_grid\"\n  vector_grid = \
[[1.0, 0.0, 0.0, 0.5], [0.0, 0.0, 1.0, 0.5]]";
    let averaged = Input{name: "two_orientations", method, 
      g_matrix: ANISOTROPIC, frequency: None, 
      edits: &[small[0], small[1], (vector, new)]}.signals().remove(0);

    // exp(i2πΔν t), Δν < 104 MHz, is known at 1 ns without aliasing.
    let delta_nu = (lab[0][1]*lab[1][1].conj()).arg()/(2.0*PI*DT);
    println!("{}: Δν = {} MHz", method, delta_nu*1e-6);
    assert!(delta_nu.abs() > 1e6);
    if method == "gcce"{
      // The polarizations differ by Δν/ν in the limit hν << k_B T.
      let ratio = (amplitudes[0]/amplitudes[1] - 1.0).re;
      assert!((ratio*33.6e9/delta_nu - 1.0).abs() < 1e-2, "{}", ratio);
    }
    let expected = phase(0.5*delta_nu).iter().map(|p| 
        (amplitudes[0]*p + amplitudes[1]*p.conj())
        /(amplitudes[0] + amplitudes[1])).collect::<Data>();
    let difference = rmsd(&averaged, &expected);
    assert!(difference < 1e-6, "{}: {}", method, difference);
  }
}
//------------------------------------------------------------------------------
// A resumed run uses the frequency in clue_manifest.toml.
#[test]
fn int_test_resumed_run_uses_the_recorded_frequency(){
  let input = Input{name: "resume", method: "cce", g_matrix: ISOTROPIC,
    frequency: None, edits: &[("radius = 300", "radius = 8"),
      ("max_cluster_size = 2", "max_cluster_size = 0")]};
  let dir = input.directory();
  let _ = std::fs::remove_dir_all(&dir);
  let mut config = input.config();
  config.rng_seed = Some(7);
  let (_, first, _) = run(config.clone()).unwrap();
  assert!(first.iter().all(|v| (v - 1.0).norm() < 1e-9));

  // Another recorded frequency shows that it is read. The second instance
  // is computed, and the first is loaded.
  let manifest = format!("{}/clue_manifest.toml", dir);
  let text = std::fs::read_to_string(&manifest).unwrap();
  let line = text.lines().find(|l| l.starts_with("rotating_frame_frequency"))
    .unwrap();
  let recorded = line.split('=').nth(1).unwrap().trim().parse::<f64>()
    .unwrap();
  let offset = 5.0e6;
  std::fs::write(&manifest, text.replace(line, &format!(
          "rotating_frame_frequency = {:?}", recorded - offset))).unwrap();

  config.number_runs = Some(2);
  let (_, both, _) = run(config).unwrap();
  let _ = std::fs::remove_dir_all(&dir);
  let expected = phase(offset).iter().map(|p| (p + 1.0)*0.5)
    .collect::<Data>();
  assert!(rmsd(&both, &expected) < 1e-9);
}
