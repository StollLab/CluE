//! The frame of the free induction decay, `conditions.rotating_frame_frequency`
//! (plan_rotating_frame.md; report_issues.md FD1 and FD2).
//!
//! ν_rotating_frame is one number for the whole run: 0 is the lab frame, and
//! by default it is the mean resonance frequency of the central spin over the
//! orientation grid. The spread of the resonance frequency over the
//! orientations (g-anisotropy) therefore stays in the signal.

use crate::clue_errors::CluEError;
use crate::config::Config;
use crate::integration_grid::IntegrationGrid;
use crate::physical_constants::{I,ONE,PI};
use crate::quantum::block_diagonal_spin_hamiltonian::{
  BlockDiagSpinHamiltonian,
  propagate_pathway_block_diag,
};
use crate::quantum::cluster_operators::DetectionSpinOpList;
use crate::quantum::coherence_pathways::CoherencePathway;
use crate::quantum::general_spin_hamiltonian::build_central_spin_hamiltonian;
use crate::quantum::tensors::HamiltonianTensors;
use crate::signal::Signal;
use crate::space_3d::UnitSpherePoint;

use ndarray::{Array1,Array2};
use num_complex::Complex64;

type CxMat = Array2::<Complex64>;

//------------------------------------------------------------------------------
/// This function returns the lower and the higher of the two levels of
/// `transition`, whichever order they are given in.
pub(crate) fn lower_and_upper(transition: &[usize;2]) -> (usize,usize){
  let [level_0, level_1] = *transition;
  (level_0.min(level_1), level_0.max(level_1))
}
//------------------------------------------------------------------------------
/// This function returns the resonance frequency (Hz, not negative) of
/// `transition`: the difference of the energies of its two levels, where
/// `eigvals` are the eigenvalues of the central-spin Hamiltonian in ascending
/// order (`build_central_spin_hamiltonian`).
pub fn resonance_frequency(eigvals: &Array1::<f64>, transition: &[usize;2])
  -> f64
{
  let (lower, upper) = lower_and_upper(transition);
  eigvals[upper] - eigvals[lower]
}
//------------------------------------------------------------------------------
/// This function returns Σ_i w_i ν_i / Σ_i w_i (Hz), where ν_i is the
/// resonance frequency of `central_spin.transition` at the orientation i of
/// `grid`, and w_i its weight.
/// `tensors` are the tensors before any rotation to an orientation.
pub fn mean_resonance_frequency(tensors: &HamiltonianTensors,
    grid: &IntegrationGrid, config: &Config) -> Result<f64,CluEError>
{
  let Some(transition) = &config.central_spin_transition else{
    return Err(CluEError::NoCentralSpinTransition);
  };
  let central_spin = tensors.central_spin_tensors();

  let mut sum = 0.0;
  let mut total_weight = 0.0;
  for iori in 0..grid.len(){
    let mut rotated = central_spin.clone();
    rotated.rotate_pasive(&UnitSpherePoint::from(grid.xyz(iori)?))?;
    let (eigvals, _) = build_central_spin_hamiltonian(&rotated)?;

    sum += grid.weight(iori)*resonance_frequency(&eigvals, transition);
    total_weight += grid.weight(iori);
  }

  if !(total_weight.is_finite() && total_weight > 0.0){
    return Err(CluEError::CannotAverageResonanceFrequency(total_weight));
  }
  Ok(sum/total_weight)
}
//------------------------------------------------------------------------------
/// This function returns the factor exp(i2π(ν_res - ν_rotating_frame)τ) that
/// the FID ⟨S+⟩ of the central spin has in the rotating frame, at the
/// points of `tau_axis` (seconds).
/// The m_S blocks of `build_block_diag_hamiltonian` leave it out, so `cce`
/// multiplies the signal of every cluster, the empty one included, by it.
/// Then it cancels in every nonempty auxiliary signal and enters the CCE
/// product once (report_issues.md FD1).
/// The m_S blocks take the levels in the order of their energies
/// (`central_spin_ms_by_energy`), as `transition` does here, so that the bath
/// part of the signal has the same sense of rotation as this factor.
/// If `transition` names the upper level first, the two m_S blocks are
/// swapped, CCE returns ⟨S-⟩, and the factor is the complex conjugate.
pub fn cce_fid_phase(resonance_frequency: f64, rotating_frame_frequency: f64,
    transition: &[usize;2], tau_axis: &[f64]) -> Signal
{
  let sign = if transition[0] <= transition[1] { 1.0 } else { -1.0 };
  let offset = sign*(resonance_frequency - rotating_frame_frequency);
  Signal{
    data: tau_axis.iter().map(|tau| (I*2.0*PI*offset*tau).exp()).collect()
  }
}
//------------------------------------------------------------------------------
/// This function returns the phase factor of the central spin in the rotating 
/// frame for the coherence transfer pathway `pathway` of a custom pulse 
/// sequence: the product over the delays t of exp(-i2π(E_k - E_b)t) for the element 
/// |k⟩⟨b| in the delay. E is the energy in the frame, 0 for the lower level of 
/// `central_spin.transition` and ν_res - ν_rotating_frame for the upper one. 
/// Populations have no phase, and inverse delays count negatively.
/// It is the same for every cluster, so `cce` multiplies the signals of the 
/// pathway by it after the CCE product (report_norm.md, 14.1).
pub fn cce_pathway_phase(resonance_frequency: f64, 
    rotating_frame_frequency: f64, pathway: &CoherencePathway, config: &Config) 
  -> Result<Signal,CluEError>
{
  let Some(transition) = &config.central_spin_transition else{
    return Err(CluEError::NoCentralSpinTransition);
  };
  let (_, upper) = lower_and_upper(transition);
  let offset = resonance_frequency - rotating_frame_frequency;
  let energy = |level: usize| 
    Array1::from_vec(vec![if level == upper{ offset }else{ 0.0 }]);
  // The central spin without a bath, whose two blocks are numbers.
  let hamiltonian = BlockDiagSpinHamiltonian{
    beta_eigvals: energy(transition[0]),
    beta_eigvecs: CxMat::eye(1),
    alpha_eigvals: energy(transition[1]),
    alpha_eigvecs: CxMat::eye(1),
  };
  propagate_pathway_block_diag(&CxMat::eye(1), &hamiltonian, pathway, config)
}
//------------------------------------------------------------------------------

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `RotatingFrameOperators` holds, for gCCE, the frequency (Hz) of the frame
/// and the projectors onto the upper and the lower level of
/// `central_spin.transition` at the current orientation, tensored with the
/// identity of the bath spins, for each bath multiplicity.
pub struct RotatingFrameOperators{
  frequency: f64,
  upper: Vec::<DetectionSpinOpList>,
  lower: Vec::<DetectionSpinOpList>,
}
impl RotatingFrameOperators{
  //----------------------------------------------------------------------------
  /// This function builds the operators for clusters of up to `max_size` 
  /// spins, the central spin included. The columns of `eigvecs` are the 
  /// eigenvectors of the central-spin Hamiltonian in ascending energy order.
  pub fn new(frequency: f64, eigvecs: &CxMat, transition: &[usize;2],
      bath_multiplicities: &[usize], max_size: usize)
    -> Result<Self,CluEError>
  {
    let (lower, upper) = lower_and_upper(transition);
    let det_multiplicity = eigvecs.dim().0;

    let projector_lists = |level: usize|
      -> Result<Vec::<DetectionSpinOpList>,CluEError>
    {
      let v = eigvecs.column(level);
      let projector = CxMat::from_shape_fn(
          (det_multiplicity,det_multiplicity), |(m,n)| v[m]*v[n].conj());
      bath_multiplicities.iter().map(|&spin_multiplicity|
          DetectionSpinOpList::new(&projector, det_multiplicity,
            spin_multiplicity, max_size)).collect()
    };

    Ok(Self{
      frequency,
      upper: projector_lists(upper)?,
      lower: projector_lists(lower)?,
    })
  }
  //----------------------------------------------------------------------------
  /// This function returns the frame for clusters of `cluster_size` spins,
  /// the central spin included, with the bath multiplicity at
  /// `multiplicity_index` in the list given to `new`.
  pub fn get(&self, multiplicity_index: usize, cluster_size: usize)
    -> Result<RotatingFrame<'_>,CluEError>
  {
    Ok(RotatingFrame{
      frequency: self.frequency,
      upper: self.upper[multiplicity_index].get(cluster_size)?,
      lower: self.lower[multiplicity_index].get(cluster_size)?,
    })
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `RotatingFrame` is the frame that rotates by 
/// R(t) = exp(-i2π ν_rotating_frame K t), K = (|upper⟩⟨upper| - |lower⟩⟨lower|)/2,
/// where upper and lower are the levels of `central_spin.transition`.
/// The Hamiltonian stays in the lab frame, so that the non-secular terms
/// keep their size; instead, an operator O that is fixed in the rotating
/// frame (a pulse, the detection operator) is R(t) O R(t)† at time t.
#[derive(Debug,Clone,PartialEq)]
pub struct RotatingFrame<'a>{
  frequency: f64,
  upper: &'a CxMat,
  lower: &'a CxMat,
}
impl RotatingFrame<'_>{
  //----------------------------------------------------------------------------
  // This function returns exp(-i2π ν_rotating_frame K t).
  fn rotation(&self, t: f64) -> CxMat{
    let half_turn = (-I*PI*self.frequency*t).exp();
    CxMat::eye(self.upper.dim().0)
      + self.upper*(half_turn - ONE)
      + self.lower*(half_turn.conj() - ONE)
  }
  //----------------------------------------------------------------------------
  /// This function returns R(t)† U. With it, the detection operator at time 
  /// t gives U† R(t) D R(t)† U = (R(t)† U)† D (R(t)† U).
  pub fn to_rotating_frame(&self, u: &CxMat, t: f64) -> CxMat{
    // R(t)† = R(-t).
    self.rotation(-t).dot(u)
  }
  //----------------------------------------------------------------------------
  /// This function returns R(t) P R(t)† U: the propagator `u` followed by
  /// the pulse `pulse` at time `t`.
  pub fn apply_pulse(&self, pulse: &CxMat, u: &CxMat, t: f64) -> CxMat{
    self.rotation(t).dot(&pulse.dot(&self.to_rotating_frame(u, t)))
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[cfg(test)]
mod tests{
  use super::*;

  use crate::cluster_methods::cce::gcce;
  use crate::io::FromTOMLString;
  use crate::math::cxmat_pow_n;
  use crate::quantum::block_diagonal_spin_hamiltonian::get_propagators;
  use crate::quantum::cluster_operators::{ClusterSpinOperators,SpinOp};
  use crate::quantum::spin_states::SpinStates;
  use crate::quantum::tensors::{construct_zeeman_tensor,Spin1Tensors,
    Spin2Tensors,SpinSphericalTensors};
  use crate::signal::zero_delay::calculate_zero_delay_amplitude;
  use crate::space_3d::{SymmetricTensor3D,Vector3D};

  use rand_chacha::{rand_core::SeedableRng, ChaCha20Rng};

  // The time steps (s) of the input of `config`.
  const DT: f64 = 1.1e-9;
  const DT2: f64 = 3.0e-10;

  //----------------------------------------------------------------------------
  // An electron at 1.2 T with the g values `g`, and a spin-1/2 nucleus with
  // an anisotropic hyperfine tensor of the size of a nitroxide 14N, whose
  // non-secular terms are not small.
  fn tensors(g: [f64;3]) -> HamiltonianTensors{
    let gamma = |g: f64| -g*8.794_100e10;
    let gamma_matrix = SymmetricTensor3D::from([gamma(g[0]), 0.0, 0.0,
        gamma(g[1]), 0.0, gamma(g[2])]);
    let magnetic_field = Vector3D::from([0.0, 0.0, 1.2]);

    let mut spin1_tensors = Spin1Tensors::new(2);
    spin1_tensors.set(0, construct_zeeman_tensor(&gamma_matrix, 
          &magnetic_field));
    spin1_tensors.set(1, Vector3D::from([0.0, 0.0, -3.7e6]));
    let mut spin2_tensors = Spin2Tensors::new(2);
    spin2_tensors.set(0,1, SymmetricTensor3D::from([30.0e6, 5.0e6, 25.0e6,
          20.0e6, 8.0e6, 80.0e6]));

    HamiltonianTensors{
      spin_multiplicities: vec![2,2],
      bath_gamma_matrices: vec![None; 2],
      spin1_tensors,
      spin2_tensors,
      central_spin_gamma_matrix: gamma_matrix,
      magnetic_field,
      mean_field_couplings: None,
      spin_spherical_tensors: SpinSphericalTensors::new(),
      max_spherical_tensor_rank: 0,
    }
  }
  //----------------------------------------------------------------------------
  // `sequence` and `detection_operator` are TOML values.
  fn config(sequence: &str, detection_operator: &str) -> Config{
    let mut config = Config::from_toml_string(&format!(r##"
      conditions.magnetic_field = 1.2
      conditions.temperature = 20
      cluster_expansion.method = "gcce"
      cluster_expansion.max_cluster_size = 1
      cluster_expansion.ensemble = true
      central_spin.detection_operator = {}
      pulse_sequence.sequence = {}
      pulse_sequence.number_timepoints = [23]
      pulse_sequence.tau_increments = [1.1e-3]
      pulse_sequence.number_timepoints2 = [1]
      pulse_sequence.tau2_increments = [0.3e-3]
    "##, detection_operator, sequence)).unwrap();
    config.set_defaults().unwrap();
    config.set_tau_axis().unwrap();
    config
  }
  //----------------------------------------------------------------------------
  // The zero-delay amplitude of the bare central spin.
  fn amplitude(config: &Config) -> Complex64{
    calculate_zero_delay_amplitude(&tensors([2.0023; 3]), config).unwrap()
      .amplitude
  }
  //----------------------------------------------------------------------------
  // The gCCE signal of the cluster `cluster`, divided by the zero-delay 
  // amplitude, so that the bare signals start at 1; the frame is not set if
  // `frequency` is `None`.
  fn gcce_signal(cluster: &[usize], config: &Config, frequency: Option<f64>)
    -> Vec::<Complex64>
  {
    let tensors = tensors([2.0023; 3]);
    let central_spin = build_central_spin_hamiltonian(&tensors).unwrap();
    let mut spin_ops = ClusterSpinOperators::new(central_spin.clone(), &[2], 
        2, config).unwrap();
    if let Some(frequency) = frequency{
      spin_ops.set_rotating_frame(frequency, &central_spin.1, 
          &config.central_spin_transition.unwrap()).unwrap();
    }
    let mut rng = ChaCha20Rng::seed_from_u64(0);
    let states = SpinStates::generate(&mut rng, &tensors, config).unwrap();
    gcce(cluster, &states, &spin_ops, &tensors, config).unwrap().unwrap()
      .scale(ONE/amplitude(config)).data
  }
  //----------------------------------------------------------------------------
  fn resonance() -> f64{
    let (eigvals, _) = build_central_spin_hamiltonian(&tensors([2.0023; 3]))
      .unwrap();
    resonance_frequency(&eigvals, &[0,1])
  }
  //----------------------------------------------------------------------------
  fn rmsd(a: &[Complex64], b: &[Complex64]) -> f64{
    assert_eq!(a.len(), b.len());
    (a.iter().zip(b.iter()).map(|(v,w)| (v - w).norm_sqr()).sum::<f64>()
      /(a.len() as f64)).sqrt()
  }
  //----------------------------------------------------------------------------
  const CUSTOM_FID: &str 
    = r##"[["pulse","pi/2"], ["delay","tau"], ["detect"]]"##;
  const CUSTOM_HAHN: &str = r##"[["pulse","pi/2"], ["delay","tau"], 
    ["pulse","pi"], ["delay","tau"], ["detect"]]"##;
  const S_PLUS: &str = "\"S+\"";
  //----------------------------------------------------------------------------
  // For a field along the principal axis i of the g-matrix, ν_res = g_i μ_B B/h.
  #[test]
  fn test_mean_resonance_frequency(){
    let tensors = tensors([2.01, 2.006, 2.002]);
    let config = config("\"fid\"", S_PLUS);
    let grid = IntegrationGrid{
      dim: 3,
      points: vec![1.0,0.0,0.0,  0.0,0.0,1.0],
      weights: vec![0.5, 1.5],
    };
    let nu = |g: f64| g*8.794_100e10*1.2/(2.0*PI);

    let mean = mean_resonance_frequency(&tensors, &grid, &config).unwrap();
    let expected = 0.25*nu(2.01) + 0.75*nu(2.002);
    assert!((mean - expected).abs() < 1e-3, "{} {}", mean, expected);

    let no_weight = IntegrationGrid{weights: vec![0.5, -0.5], ..grid};
    assert_eq!(mean_resonance_frequency(&tensors, &no_weight, &config)
        .unwrap_err(), CluEError::CannotAverageResonanceFrequency(0.0));
  }
  //----------------------------------------------------------------------------
  // The FID of the bare central spin: S+ and S- have opposite phases, and
  // Sx is the real part.
  #[test]
  fn test_detection_operator_in_the_rotating_frame(){
    let offset = 7.0e6;
    let phase = cce_fid_phase(resonance(), resonance() - offset, &[0,1],
        &(0..23).map(|n| n as f64*DT).collect::<Vec::<f64>>()).data;
    assert!((phase[5] - (I*2.0*PI*offset*5.0*DT).exp()).norm() < 1e-9);

    let conj = phase.iter().map(|v| v.conj()).collect::<Vec::<Complex64>>();
    let real = phase.iter().map(|v| ONE*v.re).collect::<Vec::<Complex64>>();
    for (operator, expected) in [(S_PLUS, &phase), ("\"S-\"", &conj),
      ("\"Sx\"", &real)]
    {
      let signal = gcce_signal(&[], &config("\"fid\"", operator),
          Some(resonance() - offset));
      assert!(rmsd(&signal, expected) < 1e-9, "{}", operator);
    }

    // CCE returns <S-> if the transition names the upper level first.
    let reversed = cce_fid_phase(resonance(), resonance() - offset, &[1,0],
        &[0.0, DT]).data;
    assert!((reversed[1] - phase[1].conj()).norm() < 1e-12);
  }
  //----------------------------------------------------------------------------
  // The lab-frame FID times exp(-i2πν_rotating_frame τ) is the FID in the
  // rotating frame, and a frequency of 0 is exactly the lab frame.
  #[test]
  fn test_change_of_frame(){
    for sequence in ["\"fid\"", CUSTOM_FID]{
      let config = config(sequence, S_PLUS);
      let lab = gcce_signal(&[1], &config, None);
      assert_eq!(gcce_signal(&[1], &config, Some(0.0)), lab);

      for frequency in [resonance(), 0.9*resonance()]{
        let expected = lab.iter().enumerate().map(|(n, v)| 
            v*(-I*2.0*PI*frequency*(n as f64)*DT).exp())
          .collect::<Vec::<Complex64>>();
        let signal = gcce_signal(&[1], &config, Some(frequency));
        assert!(rmsd(&signal, &expected) < 1e-9);
      }
    }
  }
  //----------------------------------------------------------------------------
  // Custom sequences are transformed at every pulse and detection. The
  // custom FID equals "fid". The custom Hahn echo refocuses the phase of the
  // frame; it differs from "hahn", whose pulses are fixed in the lab frame,
  // only by the non-secular terms, of the order (A/ν_e) = 1e-3 at most.
  // Without the transformation of the pi pulse, the RMSD would be about 1.
  #[test]
  fn test_custom_sequences_match_named_sequences(){
    let frequency = Some(resonance());
    let named = |sequence| gcce_signal(&[1], &config(sequence, S_PLUS),
        frequency);

    assert!(rmsd(&named(CUSTOM_FID), &named("\"fid\"")) < 1e-12);

    let hahn = named("\"hahn\"");
    assert_eq!(hahn, gcce_signal(&[1], &config("\"hahn\"", S_PLUS), None));
    let difference = rmsd(&named(CUSTOM_HAHN), &hahn);
    assert!(difference < 1e-3, "{}", difference);

    // A delay followed by its inverse returns to the start. The amplitude of
    // the cluster is not exactly that of the bare central spin (5e-9 when 
    // written), since the hyperfine coupling enters the joint thermal state.
    let there_and_back = named(r##"[["pulse","pi/2"], ["delay","tau"], 
      ["delay","-tau"], ["delay",3], ["delay",-3], ["detect"]]"##);
    for v in there_and_back.iter(){
      assert!((v/there_and_back[0] - ONE).norm() < 1e-9, "{}", v);
      assert!((v - ONE).norm() < 1e-7, "{}", v);
    }
  }
  //----------------------------------------------------------------------------
  // A sequence with every kind of delay and two detections, against the
  // product of the operators P(t) = R(t) P R(t)†, D(t) = R(t) D R(t)†, with
  // R(t) = exp(-i2πν S_z t).
  #[test]
  fn test_custom_sequence_with_fixed_delays_and_two_detections(){
    let mut config = config(r##"[["pulse","pi/2"], ["delay","tau"], ["delay",2],
      ["pulse","pi"], ["delay2",5], ["detect"], ["delay","tau"], 
      ["delay",-1], ["delay2",-2], ["pulse","pi/2"], ["delay",3],
      ["detect"]]"##, S_PLUS);
    // The product below starts from the whole thermal state.
    config.drop_unpolarized_density_matrix = Some(false);
    let frequency = 0.7*resonance();
    let signal = gcce_signal(&[1], &config, Some(frequency));

    let tensors = tensors([2.0023; 3]);
    let central_spin = build_central_spin_hamiltonian(&tensors).unwrap();
    let ops = ClusterSpinOperators::new(central_spin, &[2], 2, &config)
      .unwrap();
    let sz = ops.get(&SpinOp::Sz, 2, 2, 0).unwrap();
    let (e, v) = crate::quantum::general_spin_hamiltonian::
      build_spin_hamiltonian(&[0,1], &ops, &tensors).unwrap();
    let dagger = |m: &CxMat| m.t().map(|x| x.conj());
    let h = v.dot(&CxMat::from_diag(&e.map(|x| ONE*x))).dot(&dagger(&v));
    let rho = crate::quantum::general_spin_hamiltonian::
      get_electron_cluster_thermal_density_matrix(&e, &v, &config).unwrap();
    let expm = |m: &CxMat, t: f64| get_propagators(m, &[t]).unwrap().remove(0);
    let rotate = |op: &CxMat, t: f64|{
      let r = expm(&(sz*(ONE*frequency)), t);
      r.dot(op).dot(&dagger(&r))
    };
    let half_pi = ops.get_pulse_operator("pi/2", 2, 2).unwrap();
    let pi = ops.get_pulse_operator("pi", 2, 2).unwrap();
    let detect = ops.get_detection_operator(2, 2).unwrap();
    let measure = |u: &CxMat, t: f64| -> Complex64 {
      rho.dot(&dagger(u)).dot(&rotate(detect, t)).dot(u).diag().sum()
    };

    let mut expected = (0..23).map(|n|{
      let tau = n as f64*DT;
      let t1 = tau + 2.0*DT;
      let t2 = t1 + 5.0*DT2;
      let t3 = t2 + tau - DT - 2.0*DT2;
      let t4 = t3 + 3.0*DT;
      let u1 = rotate(pi, t1).dot(&expm(&h, t1)).dot(half_pi);
      let u2 = expm(&h, t2 - t1).dot(&u1);
      let u3 = rotate(half_pi, t3).dot(&expm(&h, t3 - t2)).dot(&u2);
      let u4 = expm(&h, t4 - t3).dot(&u3);
      measure(&u2, t2) + measure(&u4, t4)
    }).collect::<Vec::<Complex64>>();
    let v0 = amplitude(&config);
    for v in expected.iter_mut(){ *v /= v0; }

    // The signal is not trivial.
    assert!(rmsd(&expected, &[ONE; 23]) > 0.1);
    let difference = rmsd(&signal, &expected);
    assert!(difference < 1e-8, "{}", difference);
    // An identity used by the propagation: U(3 dt) = U(dt)^3.
    assert!((cxmat_pow_n(&expm(&h, DT), 3) - expm(&h, 3.0*DT)).iter()
        .all(|x| x.norm() < 1e-9));
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
