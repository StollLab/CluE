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
//! With central_spin.drop_unpolarized_density_matrix = true (default), ρ_S is
//! replaced by ρ_S - Tr(ρ_S)/d in gCCE, for the amplitude as for the clusters,
//! and in CCE for the amplitudes of the pathways of a custom pulse sequence.
use crate::clue_errors::CluEError;
use crate::clue_println;
use crate::config::{CentralSpinPopulation,ClusterMethod,Config,DetectionOp};
use crate::config::pulse_sequence::PulseSequence;
use crate::io::write_atomically;
use crate::physical_constants::{ONE,ZERO};
use crate::quantum::cluster_operators::ClusterSpinOperators;
use crate::quantum::general_spin_hamiltonian::{
  build_central_spin_hamiltonian,
  remove_unpolarized_central_spin,
};
use crate::quantum::pulse_sequences::{
  PulseStep,
  generate_pulse_sequence,
  get_standard_pulses,
};
use crate::quantum::tensors::HamiltonianTensors;

use ndarray::Array2;
use num_complex::Complex64;
use std::path::Path;

type CxMat = Array2::<Complex64>;

// The headers of the columns of a zero-delay file.
const ZERO_DELAY_HEADERS: [&str; 3] = ["re_zero_delay", "im_zero_delay",
  "tolerance"];

// The amplitude is negligible below this fraction of ‖ρ_S - Tr(ρ_S)/d‖ ‖D‖ 
// (Frobenius norms, d = 2S + 1). The ratio is 0.71 for S = 1/2, a π/2 pulse
// and D = S+, and about 1e-8 for the residue that hyperfine couplings leave 
// in the electron polarization at 50 K.
const RELATIVE_TOLERANCE: f64 = 1e-6;
// The same for rounding errors, relative to ‖ρ_S‖ ‖D‖; it applies if ρ_S has
// almost no polarization.
const ROUNDING_TOLERANCE: f64 = 1e-14;
// A gCCE signal above this multiple of |a| has diverged 
// (`warn_if_diverged()`). An exact signal is at most of the order of |a|.
const DIVERGED_SIGNAL: f64 = 10.0;

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `ZeroDelay` is the zero-delay amplitude of an orientation or of an 
/// average, and the absolute value up to which it counts as zero. The 
/// tolerance is averaged like the amplitude, so that orientations that
/// cancel each other are recognized.
#[derive(Debug,Clone,Copy,PartialEq)]
pub struct ZeroDelay{
  pub amplitude: Complex64,
  pub tolerance: f64,
}
impl ZeroDelay{
  //----------------------------------------------------------------------------
  /// This function returns the start value of an average.
  pub fn zero() -> Self{
    ZeroDelay{amplitude: ZERO, tolerance: 0.0}
  }
  //----------------------------------------------------------------------------
  // This function returns the amplitude of methods without a temperature, 
  // whose signals start at 1.
  fn one() -> Self{
    ZeroDelay{amplitude: ONE, tolerance: 0.0}
  }
  //----------------------------------------------------------------------------
  /// This function returns the sum of `amplitudes`, those of selected coherence
  /// transfer pathways. The tolerance is `RELATIVE_TOLERANCE` times the sum of 
  /// their absolute values, since each π/2 pulse halves the amplitude of a 
  /// pathway, so that a long one is small compared with ρ_S and D 
  /// (plan_norm.md, Q44).
  pub fn from_pathways(amplitudes: impl Iterator<Item = Complex64>) -> Self{
    amplitudes.fold(Self::zero(), |sum, a| ZeroDelay{
      amplitude: sum.amplitude + a,
      tolerance: sum.tolerance + RELATIVE_TOLERANCE*a.norm(),
    })
  }
  //----------------------------------------------------------------------------
  /// This function adds `other` with the weight `weight`.
  pub fn add_weighted(&mut self, other: &ZeroDelay, weight: f64){
    self.amplitude += other.amplitude*weight;
    self.tolerance += other.tolerance*weight.abs();
  }
  //----------------------------------------------------------------------------
  /// This function returns the scale ‖ρ_S - Tr(ρ_S)/d‖ ‖D‖ of the amplitude,
  /// from the tolerance. It is larger if ρ_S has almost no polarization, since 
  /// the tolerance is then that for rounding errors. For selected coherence 
  /// transfer pathways, it is the sum of the absolute values of their amplitudes
  /// (`from_pathways()`).
  pub fn scale(&self) -> f64{
    self.tolerance/RELATIVE_TOLERANCE
  }
  //----------------------------------------------------------------------------
  /// This function returns `true` if the amplitude is zero within the 
  /// tolerance.
  pub fn is_negligible(&self) -> bool{
    self.amplitude.norm() <= self.tolerance
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `BareCentralSpin` holds the operators of a cluster of only the central 
/// spin, from the same code as those of the gCCE clusters, in the Zeeman basis.
pub struct BareCentralSpin{
  multiplicity: usize,
  // Its density matrix is the whole one, which gives the scale of the rounding
  // errors in the tolerance of the amplitude.
  spin_ops: ClusterSpinOperators,
  /// The eigenvectors (columns) in ascending energy order.
  pub eigvecs: CxMat,
  /// `central_spin.density_matrix`, or the thermal state if it is not set, 
  /// without its unpolarized part if this part is dropped.
  pub density_matrix: CxMat,
}
impl BareCentralSpin{
  //----------------------------------------------------------------------------
  /// This function builds the operators at the orientation to which `tensors`
  /// are rotated.
  pub fn new(tensors: &HamiltonianTensors, config: &Config) 
    -> Result<Self,CluEError>
  {
    let mut config = config.clone();
    if config.central_spin_population.is_none(){
      config.central_spin_population = Some(CentralSpinPopulation::Thermal);
    }
    let drop_unpolarized = config.drop_unpolarized_density_matrix;
    config.drop_unpolarized_density_matrix = Some(false);

    let (eigvals, eigvecs) = build_central_spin_hamiltonian(tensors)?;
    let multiplicity = eigvals.len();
    let spin_ops = ClusterSpinOperators::new((eigvals, eigvecs.clone()), 
        &[multiplicity], 1, &config)?;
    let whole_density_matrix = spin_ops.get_density_matrix(multiplicity, 1)?;
    let density_matrix = match drop_unpolarized{
      Some(true) => remove_unpolarized_central_spin(whole_density_matrix, 
          multiplicity)?,
      Some(false) => whole_density_matrix.clone(),
      None => return Err(CluEError::NoDropUnpolarizedDensityMatrix),
    };
    Ok(BareCentralSpin{multiplicity, spin_ops, eigvecs, density_matrix})
  }
  //----------------------------------------------------------------------------
  pub fn detection_operator(&self) -> Result<&CxMat,CluEError>{
    self.spin_ops.get_detection_operator(self.multiplicity, 1)
  }
  //----------------------------------------------------------------------------
  pub fn pulse(&self, name: &str) -> Result<&CxMat,CluEError>{
    self.spin_ops.get_pulse_operator(name, self.multiplicity, 1)
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//------------------------------------------------------------------------------
/// This function returns `config` with the initial state and the detection 
/// operator that the cluster method uses. CCE ignores those of the input: its
/// signal is the coherence of `central_spin.transition = [i, j]`, so ρ_S is the
/// thermal state and D = |v_j⟩⟨v_i|. Other methods do not change `config`.
pub(crate) fn with_central_spin_of_method(config: &Config) 
  -> Result<Config,CluEError>
{
  let mut config = config.clone();
  if config.cluster_method == Some(ClusterMethod::CCE){
    let Some([level_i, level_j]) = config.central_spin_transition else{
      return Err(CluEError::NoCentralSpinTransition);
    };
    config.central_spin_population = Some(CentralSpinPopulation::Thermal);
    config.detection_operator 
      = Some(DetectionOp::Transition(level_j, level_i));
  }
  Ok(config)
}
//------------------------------------------------------------------------------
/// This function returns the zero-delay amplitude at the orientation to 
/// which `tensors` are rotated, with its tolerance.
/// * gCCE uses `central_spin.density_matrix` (or the thermal state of the
///   bare central spin if it is not set) and 
///   `central_spin.detection_operator`.
/// * CCE uses neither setting: its signal is the coherence of 
///   `central_spin.transition = [i, j]`, so ρ_S is the thermal state and
///   D = |v_j⟩⟨v_i|. The CCE signals of an orientation are multiplied by 
///   this amplitude (`calculate_signal_at_orientation()`), which puts them
///   on the scale of gCCE signals. For a custom pulse sequence, those of each
///   coherence transfer pathway have the amplitude of the pathway. Without a 
///   temperature, it is 1.
/// * APPA and LCE have no temperature, so the amplitude is 1.
pub fn calculate_zero_delay_amplitude(tensors: &HamiltonianTensors, 
    config: &Config) -> Result<ZeroDelay,CluEError>
{
  match config.cluster_method{
    Some(ClusterMethod::GCCE) => (),
    Some(ClusterMethod::CCE) => if config.temperature.is_none(){
      return Ok(ZeroDelay::one());
    },
    Some(ClusterMethod::APPA) | Some(ClusterMethod::LCE) => return Ok(ZeroDelay::one()),
    None => return Err(CluEError::NoClusterMethod),
  }

  let config = with_central_spin_of_method(config)?;
  let central_spin = BareCentralSpin::new(tensors, &config)?;
  let BareCentralSpin{multiplicity, spin_ops, density_matrix, ..} 
    = &central_spin;
  let multiplicity = *multiplicity;

  let Some(pulse_sequence) = &config.pulse_sequence else{
    return Err(CluEError::NoPulseSequence);
  };
  let steps = match pulse_sequence{
    PulseSequence::Custom(specifiers) => generate_pulse_sequence(specifiers,
        spin_ops, multiplicity, 1)?,
    named => {
      let [pi_over_2, pi, detect]: [PulseStep; 3] 
        = match get_standard_pulses(spin_ops, multiplicity, 1)?.try_into(){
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

  Ok(ZeroDelay{
    amplitude: amplitude_without_delays(&steps, density_matrix),
    tolerance: amplitude_tolerance(
        spin_ops.get_density_matrix(multiplicity, 1)?, 
        central_spin.detection_operator()?),
  })
}
//------------------------------------------------------------------------------
// This function returns the absolute value up to which an amplitude 
// Tr[ρ P† D P] counts as zero. `density_matrix` is ρ with its unpolarized 
// part, whether or not this part is dropped.
fn amplitude_tolerance(density_matrix: &CxMat, detection_op: &CxMat) -> f64{
  let norm = |mat: &CxMat| 
    mat.iter().map(|v| v.norm_sqr()).sum::<f64>().sqrt();
  let dim = density_matrix.dim().0;
  let mean_population = density_matrix.diag().sum()/(dim as f64);
  let polarization = density_matrix - &(CxMat::eye(dim)*mean_population);

  norm(detection_op)*f64::max(RELATIVE_TOLERANCE*norm(&polarization),
      ROUNDING_TOLERANCE*norm(density_matrix))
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
/// one row with the columns `re_zero_delay`, `im_zero_delay`, and 
/// `tolerance`.
pub fn write_zero_delay(zero_delay: &ZeroDelay, filename: &str)
  -> Result<(),CluEError>
{
  let text = format!("{}\n{},{},{}\n", ZERO_DELAY_HEADERS.join(","), 
      zero_delay.amplitude.re, zero_delay.amplitude.im, zero_delay.tolerance);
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
/// again. `is_zero_delay_file()` makes the same check without a message.
pub fn load_zero_delay(filename: &str) -> Option<ZeroDelay>{
  let text = match std::fs::read_to_string(filename){
    Ok(text) => text,
    Err(err) => {
      clue_println!("{}; it is calculated again.", CluEError::CannotOpenFile(
            filename.to_string(), err.to_string()));
      return None;
    },
  };
  let zero_delay = parse_zero_delay(&text);
  if zero_delay.is_none(){
    clue_println!("\"{}\" does not have one zero-delay amplitude with its \
tolerance; it is calculated again.", filename);
  }
  zero_delay
}
//------------------------------------------------------------------------------
/// This function returns `true` if `load_zero_delay()` can load the file 
/// `filename`. It prints nothing.
pub fn is_zero_delay_file(filename: &Path) -> bool{
  std::fs::read_to_string(filename).ok()
    .and_then(|text| parse_zero_delay(&text)).is_some()
}
//------------------------------------------------------------------------------
// This function reads the text of a zero-delay file, or returns `None` if it
// is not the header and one row of three numbers.
fn parse_zero_delay(text: &str) -> Option<ZeroDelay>{
  let mut lines = text.lines();
  if lines.next()? != ZERO_DELAY_HEADERS.join(","){
    return None;
  }
  let values = lines.next()?.split(',').map(|v| v.parse::<f64>().ok())
    .collect::<Option<Vec::<f64>>>()?;
  match (values.as_slice(), lines.next()){
    (&[re, im, tolerance], None) => Some(ZeroDelay{
      amplitude: Complex64{re, im}, 
      tolerance,
    }),
    _ => None,
  }
}
//------------------------------------------------------------------------------
/// This function prints a warning if the zero-delay amplitude `v0` of the 
/// averaged signal is zero within its tolerance.
pub fn warn_if_negligible(v0: &ZeroDelay, config: &Config){
  if !v0.is_negligible(){
    return;
  }
  if config.cluster_method == Some(ClusterMethod::CCE) 
    && matches!(config.pulse_sequence, Some(PulseSequence::Custom(_)))
  {
    // Each pathway has its own amplitude, so the signal need not be zero.
    clue_println!("Warning: the zero-delay amplitude of the averaged signal \
is zero ({} with the tolerance {}), so the signal cannot be normalized and \
T_dec is not calculated. The raw signal is saved. For method = \"cce\" with a \
custom pulse sequence, each coherence transfer pathway is multiplied by its own \
amplitude. Either these amplitudes cancel each other at zero delay, and the \
signal can differ from zero later, or all of them are zero, as for \
conditions.magnetic_field = 0.", v0.amplitude, v0.tolerance);
  }else if config.cluster_method == Some(ClusterMethod::CCE){
    // The CCE signals are multiplied by the amplitude of each orientation.
    clue_println!("Warning: the zero-delay amplitude of the averaged signal \
is zero ({} with the tolerance {}), so the signal cannot be normalized and \
T_dec is not calculated. The signals of method = \"cce\" are multiplied by \
this amplitude at each orientation: the two levels of central_spin.transition \
have equal populations, as for conditions.magnetic_field = 0, or the \
orientations cancel each other. Without conditions.temperature, the signals \
start at 1, but the bath is then at infinite temperature as well.", v0.amplitude, v0.tolerance);
  }else{
    clue_println!("Warning: the zero-delay amplitude of the averaged signal \
is zero ({} with the tolerance {}), so the signal cannot be normalized and \
T_dec is not calculated. The raw signal is saved. It is zero if the central \
spin has no signal without a bath at any time, since the cluster correlation \
expansion is then undefined and left out. Check central_spin.density_matrix, \
central_spin.detection_operator, \
central_spin.coherence_transfer_pathways, conditions.temperature, and the pulse \
sequence.", v0.amplitude, v0.tolerance);
  }
}
//------------------------------------------------------------------------------
/// This function prints a warning if the averaged highest-order gCCE signal
/// `signal` is not finite, or larger than `DIVERGED_SIGNAL` times its 
/// zero-delay amplitude `v0`. The CCE product then diverges, as it can if the
/// signal of the bare central spin is very small in a matrix element of the 
/// detection operator, since cluster signals are divided by it. If `v0` is negligible, there is no
/// scale, and `warn_if_negligible()` prints a warning.
pub fn warn_if_diverged(signal: &[Complex64], v0: &ZeroDelay, config: &Config){
  if config.cluster_method != Some(ClusterMethod::GCCE) || v0.is_negligible(){
    return;
  }
  let limit = DIVERGED_SIGNAL*v0.amplitude.norm();
  let number = signal.iter().map(|v| v.norm())
    .filter(|v| v.is_nan() || *v > limit).count();
  if number > 0{
    clue_println!("Warning: the cluster correlation expansion diverges: {} \
of the {} points of the averaged signal are not finite, or larger than {} \
times the zero-delay amplitude. Do not use this signal.", number, 
        signal.len(), DIVERGED_SIGNAL);
  }
}
//------------------------------------------------------------------------------


#[cfg(test)]
mod tests{
  use super::*;
  use crate::io::FromTOMLString;
  use crate::physical_constants::{BOLTZMANN,JOULES_TO_HERTZ,PI};
  use crate::quantum::tensors::{Spin1Tensors,Spin2Tensors,SpinSphericalTensors};
  use crate::space_3d::{SymmetricTensor3D,UnitSpherePoint,Vector3D};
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
  // D† = |v_i⟩⟨v_j| gives the same a, since the pulses about y leave a real
  // symmetric coherence. The test therefore cannot tell [i, j] from [j, i].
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
          let a = calculate_zero_delay_amplitude(&tensors, &config).unwrap()
            .amplitude;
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
          density_matrix = [[-0.5, 0.0], [0.0, 0.5]]"##)).unwrap().amplitude;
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
      assert_eq!(calculate_zero_delay_amplitude(&tensors, &config), Ok(ZeroDelay::one()));
    }
  }
  //----------------------------------------------------------------------------
  // Amplitudes that are zero up to rounding are negligible, and small ones
  // are not: the polarization of an electron at 33 GHz and 300 K is 2.6e-3.
  #[test]
  fn test_negligible_amplitudes(){
    let is_negligible = |multiplicity: usize, lines: &str, sequence: &str|{
      let config = get_config("gcce", sequence, Some(300.0), &format!(
            "multiplicity = {}\ntransition = [0, 1]\n{}", multiplicity, 
            lines));
      calculate_zero_delay_amplitude(&central_spin_tensors(multiplicity), 
          &config).unwrap().is_negligible()
    };
    let hahn = "\"hahn\"";
    let two_pulses = r#"[["pulse","pi/2"], ["delay","tau"], ["pulse","pi/2"], 
      ["detect"]]"#;
    let two_echoes = r#"[["pulse","pi/2"], ["pulse","pi"], ["detect"], 
      ["pulse","pi"], ["detect"]]"#;
    let no_polarization = "density_matrix = [[0.5, 0.0], [0.0, 0.5]]\n\
detection_operator = \"S+\"";
    for (multiplicity, lines, sequence, expected) in [
      (2, "detection_operator = \"S+\"", hahn, false),
      (3, "detection_operator = [1, 0]", hahn, false),
      // The state after an even number of π/2 pulses has no coherence.
      (2, "detection_operator = \"S+\"", two_pulses, true),
      // Two echoes with opposite signs.
      (2, "detection_operator = \"S+\"", two_echoes, true),
      // Not the pulsed transition.
      (3, "detection_operator = [2, 1]", hahn, true),
      (2, "detection_operator = \"Sz\"", hahn, true),
      (2, no_polarization, hahn, true),
    ]{
      assert_eq!(is_negligible(multiplicity, lines, sequence), expected,
          "{} {} {}", multiplicity, lines, sequence);
    }
  }
  //----------------------------------------------------------------------------
  // For ρ = -Sz and D = Sz + ε S+, a Hahn echo gives a = ε/2: the echo of Sz
  // is zero. The tolerance is RELATIVE_TOLERANCE ‖Sz‖ ‖Sz‖ = 1e-6/2, so a is
  // negligible for ε below 1e-6.
  #[test]
  fn test_tolerance(){
    let tensors = central_spin_tensors(2);
    for (epsilon, expected) in [(1e-7, true), (1e-5, false)]{
      let config = get_config("gcce", "\"hahn\"", None, &format!(r##"
          transition = [0, 1]
          detection_operator = [[0.5, {:e}], [0.0, -0.5]]
          density_matrix = [[-0.5, 0.0], [0.0, 0.5]]"##, epsilon));
      let a = calculate_zero_delay_amplitude(&tensors, &config).unwrap();
      assert!((a.amplitude - ONE*0.5*epsilon).norm() < 1e-15, "{:?}", a);
      assert_eq!(a.is_negligible(), expected, "{} {:?}", epsilon, a);
    }
  }
  //----------------------------------------------------------------------------
  // Without its unpolarized part, a density matrix with equal populations is
  // zero, also if the subtraction leaves a rounding error, and an identity 
  // part of D adds nothing: for ρ = |0⟩⟨0| = 1/2 - Sz and D = S+ + 1, a Hahn
  // echo gives 1/2, and with the unpolarized part 3/2.
  #[test]
  fn test_amplitude_without_the_unpolarized_part(){
    let amplitude = |multiplicity: usize, lines: &str|{
      let config = get_config("gcce", "\"hahn\"", None, &format!(
            "multiplicity = {}\ntransition = [0, 1]\n{}", multiplicity, 
            lines));
      calculate_zero_delay_amplitude(&central_spin_tensors(multiplicity), 
          &config).unwrap()
    };
    let ground = "density_matrix = [[0.0, 0.0], [0.0, 1.0]]
detection_operator = [[1.0, 1.0], [0.0, 1.0]]";
    let keep = "drop_unpolarized_density_matrix = false";
    let dropped = amplitude(2, ground);
    let kept = amplitude(2, &format!("{}\n{}", ground, keep));
    assert!((dropped.amplitude - ONE*0.5).norm() < 1e-14, "{:?}", dropped);
    assert!((kept.amplitude - ONE*1.5).norm() < 1e-14, "{:?}", kept);
    assert_eq!(dropped.tolerance, kept.tolerance);

    // Populations that do not sum exactly to 6 times their mean.
    let rows = (0..6).map(|i| format!("[{}]", (0..6).map(|j| 
            if i == j {"0.1"} else {"0.0"}).collect::<Vec::<&str>>().join(",")))
      .collect::<Vec::<String>>().join(",");
    let equal = format!("density_matrix = [{}]\ndetection_operator = \"S+\"",
        rows);
    assert!(amplitude(6, &equal).is_negligible());
  }
  //----------------------------------------------------------------------------
  // Orientations with opposite amplitudes cancel up to rounding.
  #[test]
  fn test_average_of_amplitudes(){
    let a = |amplitude: f64| ZeroDelay{amplitude: ONE*amplitude, 
      tolerance: 1e-6};
    let mut average = ZeroDelay::zero();
    average.add_weighted(&a(0.1), 0.25);
    average.add_weighted(&a(0.3), 0.75);
    assert!((average.amplitude - ONE*0.25).norm() < 1e-15);
    assert!((average.tolerance - 1e-6).abs() < 1e-20);
    assert!(!average.is_negligible());

    let mut cancelled = ZeroDelay::zero();
    cancelled.add_weighted(&a(0.3), 1.0/3.0);
    cancelled.add_weighted(&a(-0.15), 2.0/3.0);
    assert!(cancelled.is_negligible());
  }
  //----------------------------------------------------------------------------
  // The rotation by χ about the field is not set by a field direction. The
  // average of a over directions must not depend on it for "S+", "S-", "Sx" and 
  // "Sy" in the Zeeman frame (plan_norm.md, step 5). For a matrix equal to S+, 
  // it does.
  #[test]
  fn test_average_does_not_depend_on_the_rotation_about_the_field(){
    let z_axis_turn = |chi: f64| UnitSpherePoint::new(0.0, chi*PI/180.0);
    let axial = |xy: f64, z: f64| SymmetricTensor3D::from([xy, 0.0, 0.0,
                                                               xy, 0.0,
                                                                   z]);
    let ge = -1.7609e11;
    // The multiplicity, the field, g/g_e, and D (Hz).
    for (multiplicity, field, g, d) in [(3, 1.2, axial(1.0, 1.0), 15.0e9),
      (3, 0.34, axial(1.0, 1.0), 15.0e9), (2, 1.2, axial(0.5, 3.0), 0.0)]
    {
      let mut tensors = central_spin_tensors(multiplicity);
      tensors.magnetic_field = Vector3D::from([0.0, 0.0, field]);
      if multiplicity > 2{
        tensors.spin2_tensors.set(0, 0, axial(-d/3.0, 2.0*d/3.0));
      }
      let average = |detect: &str, chi: f64|{
        let config = get_config("gcce", "\"hahn\"", Some(50.0), &format!(
              "multiplicity = {}\ntransition = [0, 1]\nframe = \"zeeman\"\n\
detection_operator = {}", multiplicity, detect));
        let mut sum = ZeroDelay::zero();
        for (theta, phi, weight) in [(0.3, 0.2, 0.2), (1.0, 2.0, 0.5), 
          (1.5, 4.0, 0.3)]
        {
          let mut rotated = tensors.clone();
          rotated.central_spin_gamma_matrix = g.scale(ge);
          let direction = UnitSpherePoint::new(theta, phi);
          rotated.rotate_pasive(&direction).unwrap();
          // `rotate_pasive()` starts from the unrotated gamma matrix.
          rotated.central_spin_gamma_matrix = g.scale(ge)
            .rotate_pasive(&direction);
          rotated.rotate_pasive(&z_axis_turn(chi)).unwrap();
          sum.add_weighted(&calculate_zero_delay_amplitude(&rotated, &config)
              .unwrap(), weight);
        }
        sum.amplitude
      };
      let matrix = if multiplicity == 2{
        "[[0.0, 1.0], [0.0, 0.0]]"
      }else{
        "[[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 0.0]]"
      };
      let s_plus = average("\"S+\"", 0.0);
      assert!(s_plus.norm() > 1e-3);
      for chi in [0.0, 45.0, 90.0]{
        for (name, expected) in [("S+", s_plus), ("S-", s_plus), 
          ("Sx", s_plus), ("Sy", ZERO)]
        {
          let a = average(&format!("\"{}\"", name), chi);
          assert!((a - expected).norm() < 1e-13, "{} {} {}: {} {}", 
              multiplicity, field, name, a, expected);
        }
      }
      let change = average(matrix, 90.0) - average(matrix, 0.0);
      assert!(change.norm() > 0.05*s_plus.norm(), "{} {}", change, s_plus);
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
    assert!(!is_zero_delay_file(Path::new(&file)));

    let a = ZeroDelay{
      amplitude: Complex64{re: -8.082633123456789e-3, im: 1.0/3.0*1e-17},
      tolerance: 1.0/7.0*1e-8,
    };
    write_zero_delay(&a, &file).unwrap();
    assert_eq!(std::fs::read_to_string(&file).unwrap().lines().next(), 
        Some("re_zero_delay,im_zero_delay,tolerance"));
    assert_eq!(load_zero_delay(&file), Some(a));
    assert!(is_zero_delay_file(Path::new(&file)));

    for text in ["tau,tau2,re_signal_0,im_signal_0\n0,0,1,0\n",
      // Without the tolerance.
      "re_zero_delay,im_zero_delay\n1,0\n",
      "re_zero_delay,im_zero_delay,tolerance\n",
      "re_zero_delay,im_zero_delay,tolerance\n1,0\n",
      "re_zero_delay,im_zero_delay,tolerance\n1,0,x\n",
      "re_zero_delay,im_zero_delay,tolerance\n1,0,0\n1,0,0\n"]
    {
      std::fs::write(&file, text).unwrap();
      assert_eq!(load_zero_delay(&file), None, "{}", text);
      assert!(!is_zero_delay_file(Path::new(&file)), "{}", text);
    }
    let _ = std::fs::remove_dir_all(&dir);
  }
  //----------------------------------------------------------------------------
}
