use crate::config::{
  Config,
  pulse_sequence::PulseSequence,
};
use crate::clue_errors::CluEError;
use crate::signal::Signal;
use crate::HamiltonianTensors;
use crate::quantum::block_diagonal_spin_hamiltonian::*;
use crate::quantum::general_spin_hamiltonian::{
  build_bath_spin_hamiltonian,
  build_spin_hamiltonian,
  get_electron_cluster_thermal_density_matrix,
  get_gcce_product_density_matrix,
  propagate_custom_pulse_sequence,
  propagate_pulse_sequence,
  remove_unpolarized_central_spin,
};
use crate::quantum::pulse_sequences::{
  get_standard_pulses,
  generate_pulse_sequence,  
};
use crate::quantum::cluster_operators::ClusterSpinOperators;
use crate::quantum::spin_states::SpinStates;

use ndarray::Array2;
use ndarray::linalg::kron;
use num_complex::Complex64;

type CxMat = Array2::<Complex64>;

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// This function calculates the cluster correlation expansion (CCE)
/// approximation of the echo decay.
/// The CCE method is developed  in
/// W. Yang and R.-B. Liu, “Quantum many-body theory of qubit decoherence
/// in a finite-size spin bath baths,” Phys. Rev. B 78, 085315 (2008).
/// and 
/// W. Yang and R.-B. Liu, “Quantum many-body theory of qubit decoherence
/// in a finite-size spin bath. II. Ensemble dynamics,” Phys. Rev. B 79, 115320
/// (2009).
//------------------------------------------------------------------------------
// This function calculate the cluster signal for the cluster specified by
// tensor_indices. For a custom pulse sequence, it is that of the coherence 
// transfer pathway set by `ClusterSpinOperators::set_pathway()`, without the 
// amplitude and the phase of the central spin.
pub fn cce(tensor_indices: &[usize],states: &SpinStates, 
    spin_ops: &ClusterSpinOperators, tensors: &HamiltonianTensors, 
    config: &Config) 
  -> Result<Option<Signal>,CluEError>
{

  if tensor_indices.is_empty(){
    let number_timepoints = &config.number_timepoints;
    if number_timepoints.is_empty(){
      return Err(CluEError::NoTimepoints);
    }
    let n_tot = config.get_total_number_timesteps();
    return Ok(Some(with_fid_phase(Signal::ones(n_tot), spin_ops)));
  }

  let hamiltonian = build_block_diag_hamiltonian(
      tensor_indices,spin_ops, tensors,config)?;

  let Some(ensemble_cce) = config.ensemble_cce else{
    return Err(CluEError::NoEnsembleCCE);
  };

  // The bath initial state (plan_populations.md, §2).
  let density_matrix = if ensemble_cce{
    match config.temperature{
      // exp(-βH_C⁰)/Z, without the coupling to the central spin.
      Some(temperature) => get_bath_thermal_density_matrix(tensor_indices,
          spin_ops, tensors, temperature)?,
      // T = ∞.
      None => {
        let dim = hamiltonian.alpha_eigvals.len();
        CxMat::eye(dim)/(dim as f64)
      },
    }
  }else{
    // A product of sampled one-spin eigenstates (SpinStates::generate).
    states.density_matrix_for(tensor_indices)?
  };

  let signal = match spin_ops.get_pathway(){
    Some(pathway) => propagate_pathway_block_diag(
        &density_matrix, &hamiltonian, pathway, config)?,
    None => propagate_pulse_sequence_block_diag(
        &density_matrix, &hamiltonian, config)?,
  };
  Ok(Some(with_fid_phase(signal, spin_ops)))
}
//------------------------------------------------------------------------------
// This function multiplies a CCE cluster signal by the phase factor of the
// FID (`rotating_frame::cce_fid_phase`), if there is one. 
// The empty cluster and the nonempty clusters must both have the factor: 
// each nonempty cluster signal is divided by that of the empty cluster, and
// a factor in only one of them would enter the CCE product once per cluster
// (report_issues.md FD1).
fn with_fid_phase(signal: Signal, spin_ops: &ClusterSpinOperators) -> Signal{
  match spin_ops.get_cce_fid_phase(){
    Some(phase) => &signal * phase,
    None => signal,
  }
}
//------------------------------------------------------------------------------
// This function calculate the cluster signal for the cluster specified by
// tensor_indices. For a custom pulse sequence, it is that of the coherence 
// transfer pathway set by `ClusterSpinOperators::set_pathway()`, of the sum of the
// pathways (`set_sum_of_pathways()`), or of the whole sequence if none is set.
pub fn gcce(tensor_indices: &[usize], states: &SpinStates, 
    spin_ops: &ClusterSpinOperators, tensors: &HamiltonianTensors, 
    config: &Config) 
  -> Result<Option<Signal>,CluEError>
{

  let mut spin_indices = Vec::<usize>::with_capacity(1 + tensor_indices.len());
  spin_indices.push(0);
  for idx in tensor_indices.iter(){
    spin_indices.push(*idx);
  }

  let spin_multiplicities: Vec::<usize> =
      spin_indices.iter().map(|idx| tensors.spin_multiplicities[*idx])
      .collect();

  let spin_multiplicity = match spin_multiplicities.len(){
    0 => return Err(CluEError::NoCentralSpinMultiplicity),
    1 => spin_multiplicities[0], // TODO: check if this is right.
    _ => spin_multiplicities[1],
  };

  let cluster_size = spin_multiplicities.len();

  let (h_eigvals, h_eigvecs) = build_spin_hamiltonian(
      &spin_indices,spin_ops,tensors)?;

  let Some(ensemble_cce) = config.ensemble_cce else{
    return Err(CluEError::NoEnsembleCCE);
  };

  // The cluster initial state (plan_populations.md, §2), without the 
  // unpolarized part of the central spin if drop_unpolarized_density_matrix
  // is true (report_norm.md, 15).
  let density_matrix = match (ensemble_cce, &config.central_spin_population){
    // ρ_S ⊗ exp(-βH_C⁰)/Z, or ρ_S ⊗ 1/d_C without a temperature.
    (true, Some(_)) => {
      let central_spin_density_matrix = spin_ops.get_density_matrix(
          spin_multiplicity, 1)?;  
      let bath_ham = build_bath_spin_hamiltonian(&spin_indices, spin_ops,
          tensors)?;
      get_gcce_product_density_matrix(central_spin_density_matrix, 
          &bath_ham, config.temperature)?
    },
    // exp(-βH_{S+C})/Z of the central spin and the cluster.
    (true, None) => {
      let rho = get_electron_cluster_thermal_density_matrix(
          &h_eigvals, &h_eigvecs, config)?;
      match config.drop_unpolarized_density_matrix{
        // For a given ρ_S, `ClusterSpinOperators` has already subtracted it.
        Some(true) => remove_unpolarized_central_spin(&rho, 
            spin_multiplicities[0])?,
        Some(false) => rho,
        None => return Err(CluEError::NoDropUnpolarizedDensityMatrix),
      }
    },
    // ρ_S ⊗ a product of sampled one-spin eigenstates.
    (false, Some(_)) => {
      let rho = states.density_matrix_for(tensor_indices)?;
      let central_spin_density_matrix = spin_ops.get_density_matrix(
          spin_multiplicity, 1)?;  
      kron(central_spin_density_matrix,&rho)
    },
    (false, None) => return Err(CluEError::NoCentralSpinDensityMatrix),
  };

  let Some(pulse_sequence) = &config.pulse_sequence else{
    return Err(CluEError::NoPulseSequence);
  }; 

  let rotating_frame = spin_ops.get_rotating_frame(spin_multiplicity,
      cluster_size)?;

  let signal = match pulse_sequence{
    PulseSequence::Custom(whole_sequence) =>{
      let pathway = spin_ops.get_pathway();
      let propagation = spin_ops.get_pathway_propagation(spin_multiplicity, 
          cluster_size)?;
      let pulse_sequence_specifier = pathway
        .map_or(whole_sequence, |pathway| &pathway.steps);
      let pulse_sequence = generate_pulse_sequence(
          pulse_sequence_specifier, spin_ops,
          spin_multiplicity,cluster_size)?;

      propagate_custom_pulse_sequence(
          &pulse_sequence, &density_matrix,&h_eigvals, &h_eigvecs,
          rotating_frame.as_ref(), &propagation, config
      )?
    }  
    PulseSequence::CarrPurcell(_) | PulseSequence::RefocusedHahnEcho =>{ 
      let pulses = get_standard_pulses(
          spin_ops,spin_multiplicity,cluster_size)?;

      propagate_pulse_sequence(&pulses,&density_matrix,
          &h_eigvals, &h_eigvecs, rotating_frame.as_ref(), config,
          )?
    },  
    PulseSequence::FreeEvolution => {
      let pulses = get_standard_pulses(
          spin_ops,spin_multiplicity,cluster_size)?;

      propagate_pulse_sequence(&pulses,&density_matrix,
          &h_eigvals, &h_eigvecs, rotating_frame.as_ref(), config,
          )?
    },  
  };
  Ok(Some(signal))
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>



//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[cfg(test)]
mod tests{
  use super::*;

  use crate::quantum::tensors::*;
  use crate::space_3d::{SymmetricTensor3D,Vector3D};
  use crate::cluster_methods::appa;

  use rand_chacha::ChaCha20Rng;
  use rand::SeedableRng;


  use num_complex::Complex64;
  use ndarray::{Array1,Array2};
  type CxMat = Array2::<Complex64>;
  //----------------------------------------------------------------------------
  #[test]
  fn test_cce(){


    let z0 = 33.0e9;
    let z1 = 80.0e6;
    let a1 = 10.0e6;
    let a2 = -10.0e6;
    let b = 10.0e3;
    let tensors = build_restricted_three_spin_tensors(z0, z1, a1, a2, b);
  
    let spin_indices = vec![1,2];

    let mut config = Config::new();
    config.set_defaults().unwrap();
    
    let det_h = (Array1::<f64>::zeros(1) ,CxMat::eye(1));
    let spin_ops = ClusterSpinOperators::new(det_h,&[2],2,&config).unwrap();

    let mut config = Config::new();
    config.number_timepoints = vec![21];
    let delta_hf = a1 - a2;
    let freq = appa::appa_hahn_frequency(delta_hf,b);
    config.tau_increments = vec![0.05/freq];
    config.pulse_sequence = Some(PulseSequence::CarrPurcell(1));

    config.set_defaults().unwrap();
    config.set_tau_axis().unwrap();

    // The analytic pair signal (appa_hahn) is that of the unpolarized bath,
    // ρ = 1/4: ensemble CCE without a temperature.
    config.ensemble_cce = Some(true);
    config.temperature = None;

    let mut rng = ChaCha20Rng::seed_from_u64(5);
    let states = SpinStates::generate(&mut rng, &tensors,&config).unwrap();
  
    let signal_opt  = cce(&[1,2], &states,&spin_ops, &tensors, 
        &config).unwrap();

    let Some(signal) = signal_opt else{
      panic!("Could not calculate signal.");
    }; 
    assert_eq!(signal.data.len(),21);


    let ref_signal_opt = appa::appa_hahn(
        &spin_indices,&tensors,&config).unwrap();
    let Some(ref_signal) = ref_signal_opt else{
      panic!("Could not calculate reference signal.");
    };

    for (ii,v) in signal.data.iter().enumerate(){
      let v0 = ref_signal.data[ii];
      let err: f64 = if (v+v0).norm() < 1e12{
        (v-v0).norm()
      }else{
        (2.0+(v-v0)/(v+v0)).norm()
      };
      assert!(err < 1e-9);
    }
  }
  //----------------------------------------------------------------------------
  fn build_restricted_three_spin_tensors(z0: f64, z1: f64, a1: f64, a2: f64, 
      b: f64) -> HamiltonianTensors{
    let spin_multiplicities = vec![2,2,2,2,2];

    let mut spin1_tensors = Spin1Tensors::new(5);
    let zeeman0 = Vector3D::from([0.0, 0.0, z0]);
    let zeeman1 = Vector3D::from([0.0, 0.0, z1]);
    spin1_tensors.set(0,zeeman0);
    spin1_tensors.set(1,zeeman1.clone());
    spin1_tensors.set(2,zeeman1.clone());
    spin1_tensors.set(3,zeeman1.clone());
    spin1_tensors.set(4,zeeman1);

    let mut spin2_tensors = Spin2Tensors::new(5);
    let hf1 = SymmetricTensor3D::from([ 0.0, 0.0, 0.0,
                                             0.0, 0.0,
                                                    a1]);
    let hf2 = SymmetricTensor3D::from([ 0.0, 0.0, 0.0,
                                             0.0, 0.0,
                                                   a2]);

    let dip = SymmetricTensor3D::from([ -b/2.0,    0.0, 0.0,
                                                -b/2.0, 0.0,
                                                         b]);

    spin2_tensors.set(0,1,hf1.clone());
    spin2_tensors.set(0,2,hf2.clone());
    spin2_tensors.set(1,2,dip.clone());

    spin2_tensors.set(0,3,hf1);
    spin2_tensors.set(0,4,hf2);
    spin2_tensors.set(3,4,dip);

    let ge = -1.7609e11;
    HamiltonianTensors{
      spin_multiplicities,
      // No bath gamma matrices: every bath Zeeman vector is fixed.
      bath_gamma_matrices: vec![None; spin1_tensors.len()],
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
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
