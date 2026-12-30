use clue_oxide::config::Config;
use clue_oxide::io::FromTOMLString;
use clue_oxide::run;
use clue_oxide::signal::Signal;

const ERROR_THRESHOLD: f64 = 1e-12;
// This test runs tests/test_1omp.rs with the mmCIF version of the 1omp
// structure, assets/1omp_K26R1_0.003228966616048703.cif, which was written
// from the PDB file with every CONECT bond in _chem_comp_bond or 
// _struct_conn, and compares the signal with the same reference.
#[test]
fn int_test_1omp_mmcif(){
 let toml = std::fs::read_to_string(
     "assets/1omp_K26R1_0.003228966616048703.toml").unwrap();
 let pdb = "assets/1omp_K26R1_0.003228966616048703.pdb";
 assert!(toml.contains(pdb));
 let toml = toml.replace(pdb, "assets/1omp_K26R1_0.003228966616048703.cif");
 let mut config = Config::from_toml_string(&toml).unwrap();

 // A fresh output directory, so that the run computes the signal.
 let out_dir = std::env::temp_dir().join(format!(
       "clue_oxide_int_test_1omp_mmcif_{}", std::process::id()));
 let _ = std::fs::remove_dir_all(&out_dir);
 config.output_directory = Some(out_dir.to_str().unwrap().to_string());

 let (_tau_axes, signal, v0) = run(config).unwrap();
 let _ = std::fs::remove_dir_all(&out_dir);

 // The reference starts at 1; the signals of a run with a temperature start
 // at the zero-delay amplitude V(0).
 let signal = Signal{data: signal}.scale(1.0/v0);
 let ref_signal = Signal::read_from_csv(
     "assets/1omp_K26R1_0.003228966616048703_signal_bath_thermal.csv")
   .unwrap();

 assert_eq!(signal.len(),ref_signal.len());

 let c = 1.0/(signal.len() as f64).sqrt(); 
 let rmsd = c*(&signal - &ref_signal).norm();

 println!("DB: RMSD = {}.",rmsd);
 assert!(rmsd < ERROR_THRESHOLD);
}
