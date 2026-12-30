use clue_oxide::config::Config;
use clue_oxide::run;
use clue_oxide::signal::Signal;

const ERROR_THRESHOLD: f64 = 1e-12;
#[test]
fn int_test_1omp(){
 let mut config = Config::from_toml_file(
     "assets/1omp_K26R1_0.003228966616048703.toml").unwrap();

 // A fresh output directory, so that the run computes the signal.
 let out_dir = std::env::temp_dir().join(format!(
       "clue_oxide_int_test_1omp_{}", std::process::id()));
 let _ = std::fs::remove_dir_all(&out_dir);
 config.output_directory = Some(out_dir.to_str().unwrap().to_string());
 
 let (_tau_axes, signal, v0) = run(config).unwrap();
 let _ = std::fs::remove_dir_all(&out_dir);

 // The reference starts at 1; the signals of a run with a temperature start
 // at the zero-delay amplitude V(0).
 let signal = Signal{data: signal}.scale(1.0/v0);

 // The reference of the Stage 1 bath state (plan_populations.md):
 // ensemble CCE with exp(-βH_C⁰)/Z, and correct eigenvectors
 // (src/ndarray_linalg_eigh_workaround.rs). The older reference
 // assets/1omp_K26R1_0.003228966616048703_signal.csv is kept for test_gcce.
 // The reference below was regenerated when the electron Zeeman term was
 // removed from the CCE m_S blocks (rotating frame, report_issues.md FD1).
 // That term cancels in a Hahn echo, but its size (m_S·ν_e ≈ 17 GHz at
 // 1.2 T) added rounding error: the previous reference differs from this
 // one by an RMSD of 7.8e-11.
 let ref_signal = Signal::read_from_csv(
     "assets/1omp_K26R1_0.003228966616048703_signal_bath_thermal.csv")
   .unwrap();

 assert_eq!(signal.len(),ref_signal.len());

 let c = 1.0/(signal.len() as f64).sqrt(); 
 let rmsd = c*(&signal - &ref_signal).norm();

 println!("DB: RMSD = {}.",rmsd);
 assert!(rmsd < ERROR_THRESHOLD);
}
