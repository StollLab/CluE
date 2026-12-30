use clue_oxide::config::{Config,ClusterMethod};
use clue_oxide::io::FromTOMLString;
use clue_oxide::run;
use clue_oxide::signal::Signal;

use num_complex::Complex;

const ASSET_GCCE: &str = "assets/1omp_K26R1_0.003228966616048703_gcce.toml";

// RMSD between two signals of equal length.
fn rmsd(signal: &Signal, ref_signal: &Signal) -> f64{
  assert_eq!(signal.len(),ref_signal.len());
  let c = 1.0/(signal.len() as f64).sqrt();
  c*(signal - ref_signal).norm()
}

// This function returns the signal of a run divided by its V(0), the 
// zero-delay amplitude. The reference files start at 1.
fn normalized(signal: Vec::<Complex::<f64>>, v0: Complex::<f64>) -> Signal{
  Signal{data: signal}.scale(1.0/v0)
}

// The reference was calculated with the unpolarized part of the initial state.
// Without it, the signal of this thermal bath changes by an RMSD of 3.4e-8
// (when written).
#[test]
fn int_test_gcce(){
 for (drop_unpolarized, tolerance) in [(false, 1e-12), (true, 1e-6)]{
   compare_gcce_with_the_references(drop_unpolarized, tolerance);
 }
}
//------------------------------------------------------------------------------
fn compare_gcce_with_the_references(drop_unpolarized: bool, tolerance: f64){
 let mut config = Config::from_toml_file(ASSET_GCCE).unwrap();

 config.cluster_method = Some(ClusterMethod::GCCE);
 config.central_spin_multiplicity = Some(2);
 config.drop_unpolarized_density_matrix = Some(drop_unpolarized);

 // A fresh output directory, so that the run computes the signal.
 let out_dir = std::env::temp_dir().join(format!(
       "clue_oxide_int_test_gcce_{}_{}", drop_unpolarized, std::process::id()));
 let _ = std::fs::remove_dir_all(&out_dir);
 config.output_directory = Some(out_dir.to_str().unwrap().to_string());

 let (_tau_axes, signal, v0) = run(config).unwrap();
 let signal = normalized(signal, v0);
 let _ = std::fs::remove_dir_all(&out_dir);

 // The first point of this Hahn echo is at zero delay. It differs from the
 // zero-delay amplitude of the bare central spin only by the hyperfine 
 // couplings in the joint thermal state (relative difference 1.9e-9 when 
 // written).
 let v0 = signal.data[0];
 assert!((v0 - 1.0).norm() < 1e-7, "{}", v0);
 let signal = signal.scale(1.0/v0);

 // Regression: the gCCE signal of this input (detection_operator = S+),
 // written by commit 0db497d, which divided the signal by its first point.
 let ref_gcce = Signal::read_from_csv(
     "assets/1omp_K26R1_0.003228966616048703_gcce_signal.csv").unwrap();
 let rmsd_gcce = rmsd(&signal, &ref_gcce);
 println!("RMSD vs gCCE reference = {}",rmsd_gcce);
 assert!(rmsd_gcce < tolerance);

 // Against the older CCE reference the RMSD is 1.78e-2: CCE drops the
 // non-secular hyperfine terms of the nitroxide 14N, which gCCE keeps
 // (see int_test_gcce_agrees_with_cce_without_14n).
 let ref_cce = Signal::read_from_csv(
     "assets/1omp_K26R1_0.003228966616048703_signal.csv").unwrap();
 let rmsd_cce = rmsd(&signal, &ref_cce);
 println!("RMSD vs CCE reference = {}",rmsd_cce);
 assert!(rmsd_cce < 2e-2);
}
//------------------------------------------------------------------------------
// CCE keeps only the secular hyperfine terms along the field and quantizes
// the electron along the field; gCCE diagonalizes the full electron +
// cluster Hamiltonian. The terms CCE drops shift nuclear frequencies by
// about A²/ν_e. In the full input this is dominated by the nitroxide 14N
// (A_zz = 101.4 MHz; CCE vs gCCE RMSD 1.78e-2 when written) and then by
// the anisotropic g (RMSD 7.6e-4 with the 14N inactive). With the 14N
// inactive and an isotropic g, the two methods agree to an RMSD of
// 1.1e-4 (when written) on the full proton bath.
#[test]
fn int_test_gcce_agrees_with_cce_without_14n(){
  let mut signals = Vec::<Signal>::with_capacity(2);
  for method in ["cce", "gcce"]{
    let dir = std::env::temp_dir().join(format!(
          "clue_oxide_int_test_gcce_vs_cce_{}_{}", method,
          std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let dir = dir.to_str().unwrap().to_string();

    let mut toml = std::fs::read_to_string(ASSET_GCCE).unwrap();
    for (old, new) in [
      ("method = \"gcce\"", format!("method = \"{}\"", method)),
      ("g_matrix.values = [2.00841, 2.00604, 2.00223]",
       "g_matrix.values = [2.0023, 2.0023, 2.0023]".to_string()),
      ("  14N.hyperfine.values = [14.7,14.7,101.4]",
       "  14N.active = false\n  14N.hyperfine.values = [14.7,14.7,101.4]"
       .to_string()),
      ("[output]", format!("[output]\n  directory = '{}'", dir)),
    ]{
      assert_eq!(toml.matches(old).count(), 1, "{}", old);
      toml = toml.replace(old, &new);
    }
    let config = Config::from_toml_string(&toml).unwrap();
    let (_, signal, v0) = run(config).unwrap();
    assert_eq!(signal.len(), 301);
    signals.push(normalized(signal, v0));
    let _ = std::fs::remove_dir_all(&dir);
  }

  let rmsd_cce_gcce = rmsd(&signals[1], &signals[0]);
  println!("RMSD CCE vs gCCE = {}",rmsd_cce_gcce);
  assert!(rmsd_cce_gcce < 3e-4);
}
//------------------------------------------------------------------------------
// central_spin.transition names energy levels (0 = ground state) for CCE as
// for gCCE (report_issues.md FD3, FR1). For S = 1 with D = 100 GHz along the 
// field, larger than the Zeeman splitting (34 GHz), the levels 0, 1, 2 are
// m_S = 0, -1, 1. In the order of m_S, CCE would simulate other
// transitions: the RMSD was 0.19 for [0, 1] and 0.34 for [1, 2]. In the
// order of energy it was 2.4e-3 and 5.7e-5 when written.
#[test]
fn int_test_cce_and_gcce_drive_the_same_levels_of_a_triplet(){
  for (transition, detection) in [("[0, 1]", "[1, 0]"), ("[1, 2]", "[2, 1]")]{
    let mut signals = Vec::<Signal>::with_capacity(2);
    for method in ["cce", "gcce"]{
      let dir = std::env::temp_dir().join(format!(
            "clue_oxide_int_test_triplet_{}_{}_{}", method, 
            &transition[1..2], std::process::id()));
      let _ = std::fs::remove_dir_all(&dir);
      let dir = dir.to_str().unwrap().to_string();

      let mut toml = std::fs::read_to_string(ASSET_GCCE).unwrap();
      for (old, new) in [
        ("method = \"gcce\"", format!("method = \"{}\"", method)),
        ("g_matrix.values = [2.00841, 2.00604, 2.00223]",
         "g_matrix.values = [2.0023, 2.0023, 2.0023]".to_string()),
        ("  14N.hyperfine.values = [14.7,14.7,101.4]",
         "  14N.active = false\n  14N.hyperfine.values = [14.7,14.7,101.4]"
         .to_string()),
        ("vector = [0.67436015, 0.67436015, 0.3007936 ]", 
         "vector = [0.0, 0.0, 1.0]".to_string()),
        ("  detection_operator = [\n    [0.0,1.0],\n    [0.0,0.0],\n  ]",
         format!("  detection_operator = {}", detection)),
        ("ensemble = true", "ensemble = false".to_string()),
        ("[central_spin]", format!("[run]\n  rng_seed = 5\n\n[central_spin]
  multiplicity = 3
  transition = {}
  density_matrix = \"thermal\"
  zerofield.values = [-33333.0, -33333.0, 66666.0]
  zerofield.axes.x = [1.0, 0.0, 0.0]
  zerofield.axes.y = [0.0, 1.0, 0.0]", transition)),
        ("[output]", format!("[output]\n  directory = '{}'", dir)),
      ]{
        assert_eq!(toml.matches(old).count(), 1, "{}", old);
        toml = toml.replace(old, &new);
      }
      let (_, signal, v0) = run(Config::from_toml_string(&toml).unwrap())
        .unwrap();
      signals.push(normalized(signal, v0));
      let _ = std::fs::remove_dir_all(&dir);
    }
    let difference = rmsd(&signals[1], &signals[0]);
    println!("{}: RMSD CCE vs gCCE = {}", transition, difference);
    assert!(difference < 1e-2, "{}: {}", transition, difference);
  }
}
