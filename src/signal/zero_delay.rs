//! The zero-delay amplitude a = Tr[ρ_S P† D P]: the signal of the bare 
//! central spin with every delay of the pulse sequence set to zero. ρ_S is
//! the central-spin density matrix, P the product of the pulses before a
//! detection step, and D the detection operator; the detection steps are 
//! summed.
//!
//! The ideal pulses and the detection act only on the central spin, so a is
//! the amplitude of every cluster signal for an initial state ρ_S ⊗ ρ_bath
//! with Tr ρ_bath = 1. For the joint thermal state of gCCE
//! (cluster_expansion.ensemble = true without central_spin.density_matrix),
//! ρ_S is the thermal state of the bare central spin; the hyperfine 
//! couplings, which change the amplitude of a cluster slightly, are left out.
use crate::clue_errors::CluEError;
use crate::clue_println;
use crate::config::{CentralSpinPopulation,ClusterMethod,Config,DetectionOp};
use crate::config::pulse_sequence::PulseSequence;
use crate::io::write_atomically;
use crate::physical_constants::{ONE,ZERO};
use crate::quantum::cluster_operators::ClusterSpinOperators;
use crate::quantum::general_spin_hamiltonian::build_central_spin_hamiltonian;
use crate::quantum::pulse_sequences::{
  PulseStep,
  generate_pulse_sequence,
  get_standard_pulses,
};
use crate::quantum::tensors::HamiltonianTensors;
use crate::signal::load_csv_to_vec_signals;

use ndarray::Array2;
use num_complex::Complex64;

type CxMat = Array2::<Complex64>;

// The headers of the columns of a zero-delay file.
const ZERO_DELAY_HEADERS: [&str; 2] = ["re_zero_delay", "im_zero_delay"];

//------------------------------------------------------------------------------
/// This function returns the zero-delay amplitude at the orientation to 
/// which `tensors` are rotated.
/// * gCCE uses `central_spin.density_matrix` (or the thermal state of the
///   bare central spin if it is not set) and 
///   `central_spin.detection_operator`.
/// * CCE uses neither setting: its signal is the coherence of 
///   `central_spin.transition = [i, j]`, so ρ_S is the thermal state and
///   D = |v_j⟩⟨v_i|. Without a temperature, the amplitude is 1.
/// * APPA and LCE have no temperature, so the amplitude is 1.
pub fn calculate_zero_delay_amplitude(tensors: &HamiltonianTensors, 
    config: &Config) -> Result<Complex64,CluEError>
{
  let mut config = config.clone();
  match config.cluster_method{
    Some(ClusterMethod::GCCE) => {
      if config.central_spin_population.is_none(){
        config.central_spin_population = Some(CentralSpinPopulation::Thermal);
      }
    },
    Some(ClusterMethod::CCE) => {
      if config.temperature.is_none(){
        return Ok(ONE);
      }
      let Some([level_i, level_j]) = config.central_spin_transition else{
        return Err(CluEError::NoCentralSpinTransition);
      };
      config.central_spin_population = Some(CentralSpinPopulation::Thermal);
      config.detection_operator 
        = Some(DetectionOp::Transition(level_j, level_i));
    },
    Some(ClusterMethod::APPA) | Some(ClusterMethod::LCE) => return Ok(ONE),
    None => return Err(CluEError::NoClusterMethod),
  }

  // The operators of a cluster of only the central spin, from the same code
  // as those of the gCCE clusters.
  let central_spin = build_central_spin_hamiltonian(tensors)?;
  let multiplicity = central_spin.0.len();
  let spin_ops = ClusterSpinOperators::new(central_spin, &[multiplicity], 1,
      &config)?;
  let density_matrix = spin_ops.get_density_matrix(multiplicity, 1)?;

  let Some(pulse_sequence) = &config.pulse_sequence else{
    return Err(CluEError::NoPulseSequence);
  };
  let steps = match pulse_sequence{
    PulseSequence::Custom(specifiers) => generate_pulse_sequence(specifiers,
        &spin_ops, multiplicity, 1)?,
    named => {
      let [pi_over_2, pi, detect]: [PulseStep; 3] 
        = match get_standard_pulses(&spin_ops, multiplicity, 1)?.try_into(){
          Ok(pulses) => pulses,
          Err(_) => return Err(CluEError::UnexpectedPulseStep(2,
                "a detection operator".to_string())),
      };
      // The pulses of `propagate_pulse_sequence()`.
      let mut steps = match named{
        PulseSequence::FreeEvolution => Vec::<PulseStep>::new(),
        _ => vec![pi_over_2],
      };
      let number_pi_pulses = match named{
        PulseSequence::CarrPurcell(n_pi) => *n_pi,
        PulseSequence::RefocusedHahnEcho => 2,
        PulseSequence::FreeEvolution | PulseSequence::Custom(_) => 0,
      };
      steps.extend(std::iter::repeat_n(pi, number_pi_pulses));
      steps.push(detect);
      steps
    },
  };

  Ok(amplitude_without_delays(&steps, density_matrix))
}
//------------------------------------------------------------------------------
// This function returns Σ Tr[ρ P† D P] over the detection steps D of `steps`,
// where P is the product of the pulses before D. Every delay, fixed and
// inverse delays included, is zero, so its propagator is the identity, and
// so is the transformation to the rotating frame.
fn amplitude_without_delays(steps: &[PulseStep], density_matrix: &CxMat) 
  -> Complex64
{
  let mut pulses = CxMat::eye(density_matrix.dim().0);
  let mut amplitude = ZERO;
  for step in steps.iter(){
    match step{
      PulseStep::Pulse(p) => pulses = p.dot(&pulses),
      PulseStep::Detect(detection_op) => {
        let pulses_dag = pulses.t().map(|p_ij| p_ij.conj());
        amplitude += density_matrix
          .dot(&pulses_dag.dot(&detection_op.dot(&pulses)))
          .diag().sum();
      },
      PulseStep::FixedDelay(..) | PulseStep::InvFixedDelay(..) 
        | PulseStep::FixedDelay2(..) | PulseStep::InvFixedDelay2(..)
        | PulseStep::TauDelay | PulseStep::InvTauDelay
        | PulseStep::Tau2Delay | PulseStep::InvTau2Delay => (),
    }
  }
  amplitude
}
//------------------------------------------------------------------------------
/// This function writes the zero-delay amplitude to the csv file `filename`:
/// one row with the columns `re_zero_delay` and `im_zero_delay`.
pub fn write_zero_delay(amplitude: Complex64, filename: &str)
  -> Result<(),CluEError>
{
  let text = format!("{}\n{},{}\n", ZERO_DELAY_HEADERS.join(","), 
      amplitude.re, amplitude.im);
  write_atomically(filename, |tmp_file|
    match std::fs::write(tmp_file, text){
      Ok(()) => Ok(()),
      Err(err) => Err(CluEError::CannotWriteFile(filename.to_string(),
            err.to_string())),
    }
  )
}
//------------------------------------------------------------------------------
/// This function loads the zero-delay amplitude from a file written by 
/// `write_zero_delay()`. It returns `None`, with a message, if the file 
/// cannot be read or does not hold one amplitude; it is then calculated 
/// again.
pub fn load_zero_delay(filename: &str) -> Option<Complex64>{
  match load_csv_to_vec_signals(filename){
    Ok((None, signals)) if signals.len() == 1 && signals[0].len() == 1 
      => Some(signals[0].data[0]),
    Ok(_) => {
      clue_println!("\"{}\" does not have one zero-delay amplitude; it is \
calculated again.", filename);
      None
    },
    Err(err) => {
      clue_println!("{}; it is calculated again.", err);
      None
    },
  }
}
//------------------------------------------------------------------------------


#[cfg(test)]
mod tests{
  use super::*;
  use crate::io::FromTOMLString;
  use crate::physical_constants::{BOLTZMANN,JOULES_TO_HERTZ};
  use crate::quantum::tensors::{Spin1Tensors,Spin2Tensors,SpinSphericalTensors};
  use crate::space_3d::{SymmetricTensor3D,Vector3D};
  //----------------------------------------------------------------------------
  // This function returns the tensors of a central spin without a bath, with
  // the Zeeman frequency 33 GHz and, for S > 1/2, a tilted zero-field 
  // splitting, so that the eigenvectors are not the Zeeman states.
  fn central_spin_tensors(multiplicity: usize) -> HamiltonianTensors{
    let mut spin1_tensors = Spin1Tensors::new(1);
    spin1_tensors.set(0, Vector3D::from([0.0, 0.0, 33.0e9]));
    let mut spin2_tensors = Spin2Tensors::new(1);
    if multiplicity > 2{
      spin2_tensors.set(0, 0, SymmetricTensor3D::from([ 
            -3.0e9, 0.5e9, 2.0e9, 
                   -7.0e9, 1.0e9, 
                          10.0e9]));
    }
    let ge = -1.7609e11;
    HamiltonianTensors{
      spin_multiplicities: vec![multiplicity],
      bath_gamma_matrices: vec![None],
      spin1_tensors,
      spin2_tensors,
      central_spin_gamma_matrix: SymmetricTensor3D::from([ge, 0.0, 0.0,
                                                              ge, 0.0,
                                                                  ge]),
      magnetic_field: Vector3D::from([0.0,0.0,1.2]),
      mean_field_couplings: None,
      spin_spherical_tensors: SpinSphericalTensors::new(),
      max_spherical_tensor_rank: 0,
    }
  }
  //----------------------------------------------------------------------------
  // This function returns a config with the cluster method `method`, the 
  // pulse sequence `sequence` (a toml value) and the lines `central_spin` of
  // the table [central_spin].
  fn get_config(method: &str, sequence: &str, temperature: Option<f64>,
      central_spin: &str) -> Config
  {
    let temperature = temperature
      .map_or(String::new(), |t| format!("conditions.temperature = {:?}", t));
    let mut config = Config::from_toml_string(&format!(r##"
      cluster_expansion.method = "{}"
      cluster_expansion.ensemble = true
      conditions.magnetic_field = 1.2
      {}
      pulse_sequence.sequence = {}
      pulse_sequence.number_timepoints = [3]
      pulse_sequence.tau_increments = [0.1]
      [central_spin]
      {}
    "##, method, temperature, sequence, central_spin)).unwrap();
    config.set_defaults().unwrap();
    config
  }
  //----------------------------------------------------------------------------
  // For a thermal state and D = |v_j⟩⟨v_i|, N π pulses after the π/2 pulse 
  // give a = (-1)^(N+1) (P_i - P_j)/2, with the populations P of the levels 
  // of transition = [i, j]. CCE uses this D by itself; gCCE with 
  // detection_operator = [j, i] must agree, with density_matrix = "thermal"
  // and without a density matrix.
  #[test]
  fn test_amplitude_is_half_the_population_difference(){
    let temperature = 5.0;
    let sequences = [("\"fid\"", -1.0), ("\"hahn\"", 1.0), 
      ("\"cp-2\"", -1.0), ("\"cp-3\"", 1.0), 
      ("\"refocused_hahn_echo\"", -1.0)];
    for (multiplicity, i, j) in [(2,0,1), (2,1,0), (3,0,1), (3,2,1), (6,2,3)]{
      let tensors = central_spin_tensors(multiplicity);
      let (energies, _) = build_central_spin_hamiltonian(&tensors).unwrap();
      let weights = energies.mapv(
          |e| (-(e - energies[0])/(JOULES_TO_HERTZ*BOLTZMANN*temperature))
          .exp());
      let half_difference = 0.5*(weights[i] - weights[j])/weights.sum();
      assert!(half_difference.abs() > 1e-3);

      let levels = format!("multiplicity = {}\ntransition = [{}, {}]",
          multiplicity, i, j);
      let detect = format!("{}\ndetection_operator = [{}, {}]", levels, j, i);
      for (sequence, sign) in sequences.iter(){
        for (method, central_spin) in [("cce", levels.clone()),
          ("gcce", detect.clone()), 
          ("gcce", format!("{}\ndensity_matrix = \"thermal\"", detect))]
        {
          let config = get_config(method, sequence, Some(temperature), 
              &central_spin);
          let a = calculate_zero_delay_amplitude(&tensors, &config).unwrap();
          assert!((a - ONE*sign*half_difference).norm() < 1e-14, 
              "{} {} {}: {}", method, sequence, central_spin, a);
        }
      }
    }
  }
  //----------------------------------------------------------------------------
  // For S = 1/2, ρ = -Sz and D = S+, a π/2 pulse turns ρ into -Sx, so 
  // a = Tr[-Sx S+] = -1/2, and each further pulse rotates it about y. Delays
  // of any kind do not change a, and detection steps add up.
  #[test]
  fn test_amplitude_of_custom_sequences(){
    let tensors = central_spin_tensors(2);
    let amplitude = |sequence: &str| calculate_zero_delay_amplitude(&tensors,
        &get_config("gcce", sequence, None, r##"
          transition = [0, 1]
          detection_operator = "S+"
          density_matrix = [[-0.5, 0.0], [0.0, 0.5]]"##)).unwrap();
    for (sequence, expected) in [
      (r#""free_evolution""#, 0.0),
      (r#"[["detect"]]"#, 0.0),
      (r#"[["pulse","pi/2"], ["detect"]]"#, -0.5),
      (r#"[["pulse","pi/2"], ["delay","tau"], ["pulse","pi"], 
        ["delay","tau"], ["detect"]]"#, 0.5),
      (r#"[["pulse","pi/2"], ["delay",4], ["delay","tau"], ["pulse","pi"], 
        ["delay",-3,0], ["delay","-tau"], ["delay2","tau2"], ["delay2",2], 
        ["delay2",-1], ["delay2","-tau2"], ["detect"]]"#, 0.5),
      // The stored state +Sz after two π/2 pulses has no coherence.
      (r#"[["pulse","pi/2"], ["delay",1], ["pulse","pi/2"], ["detect"]]"#, 
       0.0),
      // Stimulated echo.
      (r#"[["pulse","pi/2"], ["delay","tau"], ["pulse","pi/2"], ["delay",1],
        ["pulse","pi/2"], ["delay","tau"], ["detect"]]"#, 0.5),
      // -1/2 at the first detection step and +1/2 at the second and third.
      (r#"[["pulse","pi/2"], ["detect"], ["pulse","pi"], ["detect"], 
        ["delay","tau"], ["detect"]]"#, 0.5),
    ]{
      let a = amplitude(sequence);
      assert!((a - ONE*expected).norm() < 1e-14, "{}: {}", sequence, a);
    }
  }
  //----------------------------------------------------------------------------
  // CCE without a temperature, APPA and LCE have signals that start at 1.
  #[test]
  fn test_amplitude_is_one_without_a_temperature(){
    let tensors = central_spin_tensors(2);
    for method in ["cce", "appa", "lce"]{
      let config = get_config(method, "\"hahn\"", None, "transition = [0, 1]");
      assert_eq!(calculate_zero_delay_amplitude(&tensors, &config), Ok(ONE));
    }
  }
  //----------------------------------------------------------------------------
  // The file gives back the same floating point numbers. A missing file and
  // a signal file are not read as an amplitude.
  #[test]
  fn test_write_and_load_zero_delay(){
    let dir = std::env::temp_dir().join(format!(
          "clue_oxide_test_zero_delay_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("zero_delay.csv").to_str().unwrap().to_string();
    assert_eq!(load_zero_delay(&file), None);

    let a = Complex64{re: -8.082633123456789e-3, im: 1.0/3.0*1e-17};
    write_zero_delay(a, &file).unwrap();
    assert_eq!(std::fs::read_to_string(&file).unwrap().lines().next(), 
        Some("re_zero_delay,im_zero_delay"));
    assert_eq!(load_zero_delay(&file), Some(a));

    std::fs::write(&file, "tau,tau2,re_signal_0,im_signal_0\n0,0,1,0\n")
      .unwrap();
    assert_eq!(load_zero_delay(&file), None);
    let _ = std::fs::remove_dir_all(&dir);
  }
  //----------------------------------------------------------------------------
}
