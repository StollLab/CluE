
use crate::quantum::cluster_operators::*;

use crate::physical_constants::*;
use crate::clue_errors::*;
use crate::config::Config;
use crate::config::pulse_sequence::PulseSequence;
use crate::HamiltonianTensors;
use crate::signal::Signal;
use crate::quantum::coherence_pathways::CoherencePathway;
use crate::quantum::general_spin_hamiltonian::{
  SequenceState,
  build_single_spin_hamiltonian,
  get_free_evolutions_propagators,
  get_2nd_free_evolutions_propagators,
  propagate_sequence_state,
  trace_of_product,
};
use crate::quantum::pulse_sequences::pulse_steps;
use crate::quantum::rotating_frame::RotatingFrame;

use ndarray::{Array1,Array2};
use ndarray_linalg::UPLO;
use crate::ndarray_linalg_eigh_workaround::eigh_hermitian;
use num_complex::Complex;

type CxMat = Array2::<Complex<f64>>;
//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// This function evolves the quantum system according to the specified
/// pulse sequence and returns the time dependent expectation value of the
/// measurement: ⟨S+⟩ = Tr[ρ(t) |α⟩⟨β|] of the central-spin transition
/// (β = m_S of `transition[0]`, α = m_S of `transition[1]`, see
/// `build_block_diag_hamiltonian`), for every pulse sequence.
/// S+ = |α⟩⟨β| detects the coherence |β⟩⟨α| ⊗ ρ_bath(t) of the density
/// matrix. Ideal π pulses swap α and β, so this coherence starts as
/// |β⟩⟨α| after the π/2 pulse for an even number of π pulses and as
/// |α⟩⟨β| for an odd number. With U the product of the bath propagators
/// (Uα, Uβ of the m_S blocks) along the ket path and V along the bra
/// path, the bath part of the coherence at detection is U ρ V†, and the
/// signal is Tr[ρ u] with u = V† U.
pub fn propagate_pulse_sequence_block_diag(
    density_matrix: &CxMat, hamiltonian: &BlockDiagSpinHamiltonian, config: &Config)
  -> Result<Signal,CluEError>
{

  let Some(pulse_sequence) = &config.pulse_sequence else{
    return Err(CluEError::NoPulseSequence);
  };

  let tau_increments = &config.tau_increments;
  if tau_increments.is_empty(){
    return Err(CluEError::NoTimeIncrements);
  }

  let number_timepoints = &config.number_timepoints;
  if number_timepoints.is_empty(){
    return Err(CluEError::NoTimepoints);
  }
  let n_tot = config.get_total_number_timesteps();

  let mut signal = Vec::<Complex<f64>>::with_capacity(n_tot);

  let (_du_betas,u_betas) = get_free_evolutions_propagators(
      &hamiltonian.beta_eigvals,&hamiltonian.beta_eigvecs,
      config)?;

  let (_du_alphas,u_alphas) = get_free_evolutions_propagators(
      &hamiltonian.alpha_eigvals,&hamiltonian.alpha_eigvecs,
      config)?;

  let (_du2_betas,u2_betas) = match pulse_sequence{
    PulseSequence::RefocusedHahnEcho =>
      get_2nd_free_evolutions_propagators(
          &hamiltonian.beta_eigvals,&hamiltonian.beta_eigvecs, config)?,

    _ => (vec![CxMat::eye(0)],vec![CxMat::eye(0)]),
  }; 

  let (_du2_alphas,u2_alphas) = match pulse_sequence{
    PulseSequence::RefocusedHahnEcho =>
      get_2nd_free_evolutions_propagators(
          &hamiltonian.alpha_eigvals,&hamiltonian.alpha_eigvecs, config)?,

    _ => (vec![CxMat::eye(0)],vec![CxMat::eye(0)]),
  }; 


  for (idt,u_beta) in u_betas.iter().enumerate(){
    let u_alpha = &u_alphas[idt];
    let u_beta_dag = u_beta.t().map(|u_ij| u_ij.conj() );
    let u_alpha_dag = u_alpha.t().map(|u_ij| u_ij.conj() );
    
    let u: CxMat;
    match pulse_sequence{
      PulseSequence::CarrPurcell(0) => // FID
        // No π pulse: |β⟩⟨α| ⊗ ρ evolves to |β⟩⟨α| ⊗ Uβ ρ Uα†, so
        // U = Uα† Uβ.
        u = u_alpha_dag.dot(u_beta),

      PulseSequence::CarrPurcell(1) => // Hahn echo
        // One π pulse: |α⟩⟨β| ⊗ ρ evolves to |α⟩⟨β| ⊗ Uα ρ Uβ†, the π
        // pulse makes it |β⟩⟨α|, and it evolves to
        // |β⟩⟨α| ⊗ Uβ Uα ρ Uβ† Uα†, so U = Uβ† Uα† Uβ Uα
        // (its adjoint Uα† Uβ† Uα Uβ would give ⟨S−⟩).
        u = u_beta_dag.dot(&u_alpha_dag.dot(&u_beta.dot(u_alpha))),
      
      PulseSequence::CarrPurcell(2) => // CP-2
        // U = (Uα† Uβ† Uβ† Uα†)  (Uβ Uα Uα Uβ) 
        u = u_alpha_dag.dot(&u_beta_dag.dot(&u_beta_dag.dot(&u_alpha_dag
              .dot(&u_beta.dot(&u_alpha.dot(&u_alpha.dot(u_beta))))))),
      
      PulseSequence::CarrPurcell(n_pi) => { // CP-n
        let u_aa = u_alpha.dot(u_alpha);
        let u_bb = u_beta.dot(u_beta);
        let exponent = ((*n_pi as f64 - 1.0)/2.0) as usize;
        let aabb1 = u_aa.dot(&u_bb);
        let bbaa1 = u_bb.dot(&u_aa);
        let mut aabb = aabb1.clone();
        let mut bbaa = bbaa1.clone();
        for _ii in 1..exponent{
          aabb = aabb1.dot(&aabb);
          bbaa = bbaa1.dot(&bbaa);
        }
        if n_pi%2 == 0{
          u = ((u_alpha.dot(&bbaa.dot(&u_bb.dot(u_alpha))))
              .t().map(|v| v.conj()))
            .dot( &(u_beta.dot(&aabb.dot(&u_aa.dot(u_beta)))));
        }else{
          // Odd number of π pulses: the coherence starts as |α⟩⟨β|, as
          // for the Hahn echo; ket path Uβ aabb Uα, bra path Uα bbaa Uβ
          // (the adjoint (Uβ aabb Uα)† (Uα bbaa Uβ) would give ⟨S−⟩).
          u = ((u_alpha.dot(&bbaa.dot(u_beta))).t().map(|v| v.conj()))
            .dot( &(u_beta.dot(&aabb.dot(u_alpha))) );
        }
      },

      PulseSequence::RefocusedHahnEcho => {
        // Initialize u to satisfy the compiler.
        u = CxMat::eye(0);

        for (idt2,u2_beta) in u2_betas.iter().enumerate(){
          let u2_alpha = &u2_alphas[idt2];
          let u2_beta_dag = u2_beta.t().map(|u_ij| u_ij.conj() );
          let u2_alpha_dag = u2_alpha.t().map(|u_ij| u_ij.conj() );

          // In the full spin Hamiltonian,
          // U(2τ1 + 2τ2) = U0(τ2)Up(π)U0(τ2)U0(τ1)Up(π)U0(τ1)Up(π/2).
          // In the reduced spin-space where only spin Hamiltonian
          // is block diagonal is the electron spin's ms, U reduces to
          // U(2τ1 + 2τ2,-) = U0(τ2,-)U0(τ2,+)U0(τ1,+)U0(τ1,-).
          // or
          // U(2τ1 + 2τ2,+) = U0(τ2,+)U0(τ2,-)U0(τ1,-)U0(τ1,+)
          // with
          // U(2τ1 + 2τ2,+)^† = U0(τ1,+)^†U0(τ1,-)^†U0(τ2,-)^†U0(τ2,+)^†
          // With S+ as the detection operator,
          // <S+(2τ1 + 2τ2)> = <U(2τ1 + 2τ2,+)^† U(2τ1 + 2τ2,-)>.

          // U0(τ2,-)U0(τ2,+)U0(τ1,+)U0(τ1,-)
          let u_baab = u2_beta.dot(&u2_alpha.dot(&u_alpha.dot(u_beta)));

          // U0(τ1,+)^† U0(τ1,-)^† U0(τ2,-)^† U0(τ2,+)^†
          let u_abba_dag 
            = u_alpha_dag.dot(&u_beta_dag.dot(&u2_beta_dag.dot(&u2_alpha_dag)));
  
          let u_re = u_abba_dag.dot(&u_baab);
          let it = std::iter::zip(density_matrix.t(),&u_re);
          let v = it.map(|(rho_ji,u_ij)| rho_ji*u_ij).sum::<Complex<f64>>();
          signal.push(v);
        }
      },
      PulseSequence::FreeEvolution => return Err(
          CluEError::PulseSequenceNotImplemented(
            "cluster_expansion.method = \"cce\"".to_string(),
            "pulse_sequence.sequence = \"free_evolution\"".to_string(),
            )),
      PulseSequence::Custom(_) => return Err(
          CluEError::PulseSequenceNotImplemented(
            "cluster_expansion.method = \"cce\"".to_string(),
            "custom pulse sequences without a coherence transfer pathway"
              .to_string(),
            )),
    }

    if *pulse_sequence == PulseSequence::RefocusedHahnEcho { continue; }
    let it = std::iter::zip(density_matrix.t(),&u);
    let v = it.map(|(rho_ji,u_ij)| rho_ji*u_ij).sum::<Complex<f64>>();
    signal.push(v);
  }

  Ok(Signal{data: signal})
}
//------------------------------------------------------------------------------
/// This function returns the bath part Tr[ρ V† U] of the CCE signal of the 
/// coherence transfer pathway `pathway` of a custom pulse sequence. U and V are
/// the products of the bath propagators of the ket and of the bra: in each delay,
/// those of the m_S blocks of the levels k and b of the current element 
/// |k⟩⟨b| (report_norm.md, 14.1). 
/// The pulses act only on the central spin. They, the detection operator, and 
/// the phase of the central spin (`rotating_frame::cce_pathway_phase()`) are the
/// same for every cluster and are left out, so the signal starts at Tr ρ = 1.
pub fn propagate_pathway_block_diag(density_matrix: &CxMat, 
    hamiltonian: &BlockDiagSpinHamiltonian, pathway: &CoherencePathway, 
    config: &Config) -> Result<Signal,CluEError>
{
  let Some(transition) = config.central_spin_transition else{
    return Err(CluEError::NoCentralSpinTransition);
  };
  // The blocks are in the order of `transition`: 0 is β, and 1 is α.
  let to_blocks = |element: &[usize;2]| -> Result<[usize;2],CluEError>{
    let block = |level: usize| transition.iter().position(|l| *l == level)
      .ok_or(CluEError::PathwayLevelNotInTransition(level, transition));
    Ok([block(element[0])?, block(element[1])?])
  };
  let initial = pathway.initial.as_ref().map(to_blocks).transpose()?;
  let after_pulses = pathway.after_pulses.iter().map(to_blocks)
    .collect::<Result<Vec::<[usize;2]>,CluEError>>()?;

  // `BathPropagators` does not use the operators of the steps.
  let no_operator = CxMat::eye(0);
  let steps = pulse_steps(&pathway.steps, |_| Ok(&no_operator), 
      || Ok(&no_operator))?;

  let dim = density_matrix.dim().0;
  propagate_sequence_state(&steps, 
      &[(&hamiltonian.beta_eigvals, &hamiltonian.beta_eigvecs),
        (&hamiltonian.alpha_eigvals, &hamiltonian.alpha_eigvecs)], None, 
      || BathPropagators{
        density_matrix,
        sides: [CxMat::eye(dim), CxMat::eye(dim)],
        blocks: initial,
        after_pulses: after_pulses.iter(),
      }, config)
}
//------------------------------------------------------------------------------
// `BathPropagators` holds the bath propagators of the ket and of the bra for the
// pathway so far. `blocks` are the m_S blocks of the two in the next delay, and 
// `after_pulses` those after the pulses that are still to come.
struct BathPropagators<'a>{
  density_matrix: &'a CxMat,
  sides: [CxMat;2],
  blocks: Option<[usize;2]>,
  after_pulses: std::slice::Iter<'a,[usize;2]>,
}
impl SequenceState for BathPropagators<'_>{
  //----------------------------------------------------------------------------
  // `blocks` is set in every delay: a pathway has an initial element if the 
  // sequence starts with a delay (`CoherencePathway::initial`).
  fn evolve(&mut self, u_steps: &[CxMat]){
    for (side, block) in self.sides.iter_mut()
      .zip(self.blocks.iter().flatten())
    {
      *side = u_steps[*block].dot(side);
    }
  }
  //----------------------------------------------------------------------------
  fn apply_pulse(&mut self, _pulse: &CxMat, 
      _rotating_frame: Option<&RotatingFrame>, _time: f64)
  {
    self.blocks = self.after_pulses.next().copied();
  }
  //----------------------------------------------------------------------------
  fn detect(&self, _detection_op: &CxMat, 
      _rotating_frame: Option<&RotatingFrame>, _time: f64) -> Complex<f64>
  {
    let [ket, bra] = &self.sides;
    let bra_dag = bra.t().map(|v| v.conj());
    trace_of_product(self.density_matrix, &bra_dag.dot(ket))
  }
  //----------------------------------------------------------------------------
}
//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
//------------------------------------------------------------------------------
/// This function returns the thermal density matrix of the bath spins of
/// a CCE cluster, exp(-βH_C⁰)/Tr, with β = h/(k_B T).
/// H_C⁰ is the bath-only cluster Hamiltonian (`build_bath_cluster_hamiltonian`
/// without mean fields): Zeeman, quadrupole and zero-field terms of each
/// bath spin, and the couplings within the cluster. The coupling to the
/// central spin and its polarization are not included.
/// The energies are shifted by their minimum before exponentiating, which
/// avoids overflow and does not change the result.
pub fn get_bath_thermal_density_matrix(spin_indices: &[usize],
    spin_ops: &ClusterSpinOperators, tensors: &HamiltonianTensors,
    temperature: f64)
  -> Result<CxMat,CluEError>
{
  let ham0 = build_bath_cluster_hamiltonian(spin_indices, spin_ops, tensors,
      false)?;
  thermal_density_matrix(&ham0, temperature)
}
//------------------------------------------------------------------------------
/// This function returns exp(-βH)/Tr[exp(-βH)] for the Hermitian matrix
/// `hamiltonian` (Hz), with β = h/(k_B T). The energies are shifted by 
/// their minimum before exponentiating.
pub fn thermal_density_matrix(hamiltonian: &CxMat, temperature: f64)
  -> Result<CxMat,CluEError>
{
  let Ok((eigvals, eigvecs)) = eigh_hermitian(hamiltonian, UPLO::Lower) else{
    return Err(CluEError::CannotDiagonalizeHamiltonian(
          crate::math::cx_matrix_summary(hamiltonian)));
  };
  thermal_density_matrix_from_eig(&eigvals, &eigvecs, temperature)
}
//------------------------------------------------------------------------------
/// This function returns V exp(-β(E - E_min)) V† / Σ_k exp(-β(E_k - E_min)),
/// the thermal density matrix of the Hamiltonian with eigenvalues `eigvals`
/// (Hz) and eigenvectors `eigvecs` (columns), with β = h/(k_B T).
pub fn thermal_density_matrix_from_eig(eigvals: &Array1::<f64>,
    eigvecs: &CxMat, temperature: f64)
  -> Result<CxMat,CluEError>
{
  if temperature.is_nan() || temperature <= 0.0{
    return Err(CluEError::NoTemperature);
  }
  // β in 1/Hz.
  let beta = 1.0/(JOULES_TO_HERTZ*BOLTZMANN*temperature);

  let e_min = eigvals.iter().cloned().fold(f64::INFINITY, f64::min);
  let weights = eigvals.map(|e| (-beta*(e - e_min)).exp());
  let z: f64 = weights.sum();
  if !(z.is_finite() && z > 0.0){
    return Err(CluEError::DensityMatrixTraceVanishes(
          "Σ exp(-β(E - E_min))".to_string(), z));
  }

  let n = eigvals.len();
  let mut scaled = eigvecs.clone();
  for k in 0..n{
    let w = weights[k]/z;
    scaled.column_mut(k).mapv_inplace(|v| v*w);
  }
  let eigvecs_dag = eigvecs.t().map(|v| v.conj());
  Ok(scaled.dot(&eigvecs_dag))
}
//------------------------------------------------------------------------------
/// This function takes a Hamiltonian (Hz) and a vector of times (s), 
/// and calculates the propagator for each time.
/// For each time _t_, the propagator _U_(_t_) = exp(-i2π_tH_), 
/// where _H_ is a Hamiltonian in frequency units.
pub fn get_propagators(hamiltonian: &CxMat, times: &[f64]  )
  -> Result<Vec::<CxMat>,CluEError> 
{
  let Ok((eigvals, eigvecs)) = eigh_hermitian(hamiltonian, UPLO::Lower) else{
    return Err(
        CluEError::CannotDiagonalizeHamiltonian(
          crate::math::cx_matrix_summary(hamiltonian)));
  };

  let mut propagators = Vec::<CxMat>::with_capacity(times.len());

  let inv_eigvecs = eigvecs.t().map(|v| v.conj());

  for &t in times.iter(){
    let u_eig = CxMat::from_diag(&eigvals.map(|nu| 
          { let i_phase: Complex<f64> = (-I*2.0*PI*nu)*t;
            i_phase.exp() 
          }  
          )
        );

    let u = eigvecs.dot( &u_eig.dot( &inv_eigvecs) );

    propagators.push(u);

  }

  Ok(propagators)
}
//------------------------------------------------------------------------------
/// This function takes a Hamiltonian (Hz) and a vector of times (s), 
/// and calculates the propagator for each time.
/// For each time _t_, the propagator _U_(_t_) = exp(-i2π_tH_), 
/// where _H_ is a Hamiltonian in frequency units.
pub fn get_propagators_from_eig(
    eigvals: &Array1::<f64>, eigvecs: &CxMat, 
    times: &[f64]  )
  -> Result<Vec::<CxMat>,CluEError> 
{

  let mut propagators = Vec::<CxMat>::with_capacity(times.len());

  let inv_eigvecs = eigvecs.t().map(|v| v.conj());

  for &t in times.iter(){
    let u_eig = CxMat::from_diag(&eigvals.map(|nu| 
          { let i_phase: Complex<f64> = (-I*2.0*PI*nu)*t;
            i_phase.exp() 
          }  
          )
        );

    let u = eigvecs.dot( &u_eig.dot( &inv_eigvecs) );

    propagators.push(u);

  }

  Ok(propagators)
}
//------------------------------------------------------------------------------
/// This function takes a Hamiltonian (Hz) and a vector of times (s), 
/// and calculates the propagator for each time.
/// For each time _t_, the propagator _U_(_t_) = exp(-i2π_tH_), 
/// where _H_ is a Hamiltonian in frequency units.
pub fn get_propagators_complex_time(hamiltonian: &CxMat, 
    times: &[Complex<f64>]  )
  -> Result<Vec::<CxMat>,CluEError> 
{
  let Ok((eigvals, eigvecs)) = eigh_hermitian(hamiltonian, UPLO::Lower) else{
    return Err(
        CluEError::CannotDiagonalizeHamiltonian(
          crate::math::cx_matrix_summary(hamiltonian)));
  };

  let mut propagators = Vec::<CxMat>::with_capacity(times.len());

  let inv_eigvecs = eigvecs.t().map(|v| v.conj());

  for &t in times.iter(){
    let u_eig = CxMat::from_diag(&eigvals.map(|nu| 
          { let i_phase: Complex<f64> = (-I*2.0*PI*nu)*t;
            i_phase.exp() 
          }  
          )
        );

    let u = eigvecs.dot( &u_eig.dot( &inv_eigvecs) );

    propagators.push(u);

  }

  Ok(propagators)
}
//------------------------------------------------------------------------------
/// This function takes a Hamiltonian (Hz) and a vector of times (s), 
/// and calculates the propagator for each time.
/// For each time _t_, the propagator _U_(_t_) = exp(-i2π_tH_), 
/// where _H_ is a Hamiltonian in frequency units.
pub fn get_propagators_complex_time_from_eig(
    eigvals: &Array1::<f64>, eigvecs: &CxMat,
    times: &[Complex<f64>]  )
  -> Result<Vec::<CxMat>,CluEError> 
{

  let mut propagators = Vec::<CxMat>::with_capacity(times.len());

  let inv_eigvecs = eigvecs.t().map(|v| v.conj());

  for &t in times.iter(){
    let u_eig = CxMat::from_diag(&eigvals.map(|nu| 
          { let i_phase: Complex<f64> = (-I*2.0*PI*nu)*t;
            i_phase.exp() 
          }  
          )
        );

    let u = eigvecs.dot( &u_eig.dot( &inv_eigvecs) );

    propagators.push(u);

  }

  Ok(propagators)
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `BlockDiagSpinHamiltonian` defines a block diagonal spin Hamiltonian, where
/// the central spin's eigenstates are beta and alpha.
pub struct BlockDiagSpinHamiltonian{
  pub beta_eigvals: Array1::<f64>,
  pub beta_eigvecs: CxMat,
  pub alpha_eigvals: Array1::<f64>,
  pub alpha_eigvecs: CxMat,
}
impl BlockDiagSpinHamiltonian{
  pub fn new(beta: &CxMat,alpha: &CxMat) -> Result<Self,CluEError>
  {

    let Ok((beta_eigvals, beta_eigvecs)) = eigh_hermitian(beta, UPLO::Lower) else{
      return Err(
          CluEError::CannotDiagonalizeHamiltonian(
          crate::math::cx_matrix_summary(beta)));
    };
    let Ok((alpha_eigvals, alpha_eigvecs)) = eigh_hermitian(alpha, UPLO::Lower) else{
      return Err(
          CluEError::CannotDiagonalizeHamiltonian(
          crate::math::cx_matrix_summary(alpha)));
    };
  
    Ok(BlockDiagSpinHamiltonian{
      beta_eigvals, beta_eigvecs,
      alpha_eigvals, alpha_eigvecs,
    })
  }
  //----------------------------------------------------------------------------
  pub fn beta(&self) -> CxMat{
    let eigvals = CxMat::from_diag(&self.beta_eigvals
        .map(|v| Complex::<f64>{re: *v, im: 0.0}));
    let inv_eigvecs = self.beta_eigvecs.t().map(|v| v.conj());  

    self.beta_eigvecs.dot(&eigvals.dot(&inv_eigvecs))
  }
  //----------------------------------------------------------------------------
  pub fn alpha(&self) -> CxMat{
    let eigvals = CxMat::from_diag(&self.alpha_eigvals
        .map(|v| Complex::<f64>{re: *v, im: 0.0}));
    let inv_eigvecs = self.alpha_eigvecs.t().map(|v| v.conj());  

    self.alpha_eigvecs.dot(&eigvals.dot(&inv_eigvecs))
  }
}
//------------------------------------------------------------------------------
/// This function builds the cluster spin Hamiltonian assuming
/// < mS | H | mS' > = 0, for mS != mS',
/// in the frame rotating at the detected-spin transition (on resonance):
/// the block of m_S is H_C⁰ + m_S Σ_i (A_zx I_x + A_zy I_y + A_zz I_z)_i,
/// without the detected-spin Zeeman and zero-field terms, which are scalars
/// within a block. Their phase in an FID, relative to the frame of 
/// `conditions.rotating_frame_frequency`, is a factor of the cluster signals
/// that `cce` applies (`rotating_frame::cce_fid_phase`).
pub fn build_block_diag_hamiltonian(spin_indices: &[usize],
    spin_ops: &ClusterSpinOperators, tensors: &HamiltonianTensors, 
    config: &Config)
  -> Result<BlockDiagSpinHamiltonian,CluEError>
{

  let spin_ms = central_spin_ms_by_energy(tensors)?;

  let Some(transition) = config.central_spin_transition else {
    return Err(CluEError::NoCentralSpinTransition);
  };

  let ms_beta = spin_ms[transition[0]];
  let ms_alpha = spin_ms[transition[1]];


  let ham0 = build_bath_cluster_hamiltonian(spin_indices, spin_ops, tensors,
      true)?;

  let dim = ham0.dim().0;
  // No detected-spin Zeeman term: within a block it is the scalar
  // m_S·ν_e, whose phase in an FID `cce` applies to every cluster signal,
  // the empty cluster's included (report_issues.md FD1).
  let mut ham_ms = CxMat::zeros((dim,dim));

  let cluster_size = spin_indices.len();

  for (sop_idx0, &ten_idx0) in spin_indices.iter().enumerate(){

    let spin_mult0 = tensors.spin_multiplicities[ten_idx0];
    let sx0 = spin_ops.get(&SpinOp::Sx,spin_mult0,cluster_size,sop_idx0)?;
    let sy0 = spin_ops.get(&SpinOp::Sy,spin_mult0,cluster_size,sop_idx0)?;
    let sz0 = spin_ops.get(&SpinOp::Sz,spin_mult0,cluster_size,sop_idx0)?;

    // nuclear hyperfine
    if let Some(ten) = tensors.spin2_tensors.get(0,ten_idx0){
      ham_ms = ham_ms + sx0*ten.zx();
      ham_ms = ham_ms + sy0*ten.zy();
      ham_ms = ham_ms + sz0*ten.zz();
    }
  }

  let beta = ham0.clone() + ham_ms.clone()*ms_beta;
  let alpha = ham0 + ham_ms*ms_alpha;

  BlockDiagSpinHamiltonian::new(&beta,&alpha)
}
//------------------------------------------------------------------------------
/// This function returns the m_S values of the central spin (index 0) in
/// ascending order of their energies ⟨m_S|H_S|m_S⟩ (Zeeman and zero-field
/// terms), so that entry l is the m_S of level l of `central_spin.transition`
/// (0 = ground state), as in gCCE. States of equal energy are in ascending
/// order of m_S.
/// For an electron with a small zero-field splitting this is -S, ..., S; for 
/// a positive gyromagnetic ratio it is S, ..., -S.
/// CCE assumes that the levels are states of m_S; if the zero-field term
/// mixes them strongly, they are not, and CCE does not apply.
pub fn central_spin_ms_by_energy(tensors: &HamiltonianTensors)
  -> Result<Vec::<f64>,CluEError>
{
  // Index i is m_S = S - i.
  let ham = build_single_spin_hamiltonian(tensors, 0, true)?;
  let energies = ham.diag();
  let s = (energies.len() as f64 - 1.0)/2.0;

  let mut levels = energies.iter().enumerate().rev()
    .map(|(ii,energy)| (s - ii as f64, energy.re))
    .collect::<Vec::<(f64,f64)>>();
  // The sort is stable.
  levels.sort_by(|a,b| a.1.total_cmp(&b.1));

  Ok(levels.into_iter().map(|(ms,_)| ms).collect())
}
//------------------------------------------------------------------------------
/// This function builds the part of the CCE cluster Hamiltonian that does
/// not depend on m_S, H_C⁰ (Hz): for each bath spin in `spin_indices` the
/// Zeeman term and, if `include_mean_field` and mean-field couplings are
/// set, the mean field of the spins outside the cluster; and for each pair
/// in the cluster, including a spin with itself, the spin-2 tensor
/// (dipole-dipole, exchange, quadrupole, zero-field).
/// The hyperfine terms are added by `build_block_diag_hamiltonian`.
pub fn build_bath_cluster_hamiltonian(spin_indices: &[usize],
    spin_ops: &ClusterSpinOperators, tensors: &HamiltonianTensors,
    include_mean_field: bool)
  -> Result<CxMat,CluEError>
{
  let spin_multiplicities: Vec::<usize> = 
    spin_indices.iter().map(|idx| tensors.spin_multiplicities[*idx]).collect();

  let mut dim: usize = 1;
  spin_multiplicities.iter().for_each(|spin_mul| dim *= spin_mul);

  let mut ham0 = CxMat::zeros((dim,dim));

  let cluster_size = spin_indices.len();


  for (sop_idx0, &ten_idx0) in spin_indices.iter().enumerate(){

    let spin_mult0 = tensors.spin_multiplicities[ten_idx0];
    let sx0 = spin_ops.get(&SpinOp::Sx,spin_mult0,cluster_size,sop_idx0)?;
    let sy0 = spin_ops.get(&SpinOp::Sy,spin_mult0,cluster_size,sop_idx0)?;
    let sz0 = spin_ops.get(&SpinOp::Sz,spin_mult0,cluster_size,sop_idx0)?;

    // nuclear Zeeman
    if let Some(vec) = tensors.spin1_tensors.get(ten_idx0){
      ham0 = ham0 + sx0*vec.x();
      ham0 = ham0 + sy0*vec.y();
      ham0 = ham0 + sz0*vec.z();
    }

    if include_mean_field{
      if let Some(vec) = tensors.get_mean_field_couplings(ten_idx0,
          spin_indices)
      {
        ham0 = ham0 + sx0*vec.x();
        ham0 = ham0 + sy0*vec.y();
        ham0 = ham0 + sz0*vec.z();
      }
    }

    for (sop_idx1, &ten_idx1) in spin_indices.iter().enumerate().skip(sop_idx0){

      let spin_mult1 = tensors.spin_multiplicities[ten_idx1];
      let sx1 = spin_ops.get(&SpinOp::Sx,spin_mult1,cluster_size,sop_idx1)?;
      let sy1 = spin_ops.get(&SpinOp::Sy,spin_mult1,cluster_size,sop_idx1)?;
      let sz1 = spin_ops.get(&SpinOp::Sz,spin_mult1,cluster_size,sop_idx1)?;
      
      // dipole-dipole, and electric quadrupole
      if let Some(ten) = tensors.spin2_tensors.get(ten_idx0,ten_idx1){
        ham0 = ham0 + sx0.dot(sx1)*ten.xx();
        ham0 = ham0 + sx0.dot(sy1)*ten.xy();
        ham0 = ham0 + sx0.dot(sz1)*ten.xz();
        ham0 = ham0 + sy0.dot(sx1)*ten.yx();
        ham0 = ham0 + sy0.dot(sy1)*ten.yy();
        ham0 = ham0 + sy0.dot(sz1)*ten.yz();
        ham0 = ham0 + sz0.dot(sx1)*ten.zx();
        ham0 = ham0 + sz0.dot(sy1)*ten.zy();
        ham0 = ham0 + sz0.dot(sz1)*ten.zz();
      }
     
      
    }
  }

  Ok(ham0)
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


#[cfg(test)]
mod tests {
  use super::*;
  use crate::space_3d::{SymmetricTensor3D,Vector3D};
  use crate::quantum::tensors::*;
  use ndarray::array;
  use crate::cluster_methods::appa::{
    appa_hahn,
    appa_hahn_frequency,
  };
  use crate::quantum::spin_states::SpinStates;
  use crate::quantum::general_spin_hamiltonian::build_single_spin_hamiltonian;


  //----------------------------------------------------------------------------
  #[test]
  fn test_propagate_pulse_sequence_block_diag(){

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

    let delta_hf = a1 - a2;
    let freq = appa_hahn_frequency(delta_hf,b);
    // One segment, and two segments (the second starts at τ = 11·dt_1).
    let time_axes = [(vec![21], vec![0.05/freq]),
      (vec![11, 10], vec![0.05/freq, 0.13/freq])];
    for (number_timepoints, tau_increments) in time_axes{
      let nt = number_timepoints.iter().sum::<usize>();
      config.number_timepoints = number_timepoints;
      config.tau_increments = tau_increments;
      config.pulse_sequence = Some(PulseSequence::CarrPurcell(1));

      config.set_defaults().unwrap();
      config.set_tau_axis().unwrap();
  
      let hamiltonian = build_block_diag_hamiltonian(&spin_indices,&spin_ops, &tensors,
          &config).unwrap();

      // The analytic pair signal (appa_hahn) is that of the unpolarized bath.
      // Average the signal exactly over the four product eigenstates of the
      // one-spin Hamiltonians (each sampled with p = 1/4 without a
      // temperature), which equals the signal of ρ = 1/4.
      let mut signal = Signal{data: vec![ZERO; nt]};
      let eigvecs: Vec::<CxMat> = spin_indices.iter().map(|&n| {
          let h = build_single_spin_hamiltonian(&tensors, n, false).unwrap();
          eigh_hermitian(&h, UPLO::Lower).unwrap().1
        }).collect();
      for k1 in 0..2{
        for k2 in 0..2{
          let states = SpinStates{ states: vec![
            CxMat::eye(2).column(0).to_owned().into_shape_with_order((2,1))
              .unwrap(),
            eigvecs[0].column(k1).to_owned().into_shape_with_order((2,1))
              .unwrap(),
            eigvecs[1].column(k2).to_owned().into_shape_with_order((2,1))
              .unwrap(),
          ]};
          let density_matrix = states.density_matrix_for(&spin_indices)
            .unwrap();
          let s = propagate_pulse_sequence_block_diag(
              &density_matrix, &hamiltonian, &config).unwrap();
          for (v, w) in signal.data.iter_mut().zip(s.data.iter()){
            *v += w*0.25;
          }
        }
      }

      assert_eq!(signal.data.len(),nt);

      let ref_signal_opt = appa_hahn(
          &spin_indices,&tensors,&config).unwrap();
      let Some(ref_signal) = ref_signal_opt else{
        panic!("Could not calculate reference signal.");
      };
      assert_eq!(ref_signal.data.len(),nt);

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
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_build_block_diag_hamiltonian(){

    let z0 = 1000.0;
    let z1 = 100.0;
    let a1 = 2.0;
    let a2 = -1.0;
    let b = 0.1;

    let tensors = build_restricted_three_spin_tensors(z0, z1, a1, a2, b);
  

    let mut config = Config::new();
    config.set_defaults().unwrap();

    let spin_indices = vec![1,2];
    let det_h = (Array1::<f64>::zeros(1) ,CxMat::eye(1));
    let spin_ops = ClusterSpinOperators::new(det_h,&[2],2,&config).unwrap();
    let mut config = Config::new();
    config.set_defaults().unwrap();

    let hamiltonian = build_block_diag_hamiltonian(&spin_indices,&spin_ops, &tensors,
        &config).unwrap();

    // The blocks hold no electron Zeeman term m_S·z0 (rotating frame,
    // report_issues.md FD1).
    let z1 = z1*ONE;
    let a1 = a1*ONE;
    let a2 = a2*ONE;
    let b = b*ONE;

    let beta = array![
      [z1 - (a1+a2)/4.0 + b/4.0,ZERO,ZERO,ZERO],
      [ZERO,-(a1-a2)/4.0 - b/4.0 ,-b/4.0,ZERO],
      [ZERO,-b/4.0, (a1-a2)/4.0 - b/4.0,ZERO],
      [ZERO,ZERO,ZERO,-z1 + (a1+a2)/4.0 + b/4.0],
    ];

      let alpha = array![
      [z1 + (a1+a2)/4.0 + b/4.0,ZERO,ZERO,ZERO],
      [ZERO,(a1-a2)/4.0 - b/4.0 ,-b/4.0,ZERO],
      [ZERO,-b/4.0, -(a1-a2)/4.0 - b/4.0,ZERO],
      [ZERO,ZERO,ZERO,-z1 - (a1+a2)/4.0 + b/4.0],
    ];


    let halpha = hamiltonian.alpha();
    let hbeta = hamiltonian.beta();

    assert!(approx_eq(&hbeta, &beta, 1e-12));
    assert!(approx_eq(&halpha, &alpha, 1e-12));

    // The blocks do not depend on the electron Zeeman vector.
    let tensors_2 = build_restricted_three_spin_tensors(7.0*z0, 100.0, 2.0,
        -1.0, 0.1);
    let hamiltonian_2 = build_block_diag_hamiltonian(&spin_indices,&spin_ops,
        &tensors_2, &config).unwrap();
    assert_eq!(hamiltonian_2.alpha(), halpha);
    assert_eq!(hamiltonian_2.beta(), hbeta);
  }
  //----------------------------------------------------------------------------
  // Level 0 is the ground state (report_issues.md FD3, FR1). H_S = ν S_z
  // + D S_z²: for S = 1 the energies of m_S = -1, 0, 1 are D-ν, 0, D+ν.
  #[test]
  fn test_central_spin_ms_by_energy(){
    let ms = |multiplicity: usize, nu: f64, d: f64|{
      let mut tensors = build_restricted_three_spin_tensors(nu, 80.0e6, 0.0,
          0.0, 0.0);
      tensors.spin_multiplicities[0] = multiplicity;
      tensors.spin2_tensors.set(0,0, SymmetricTensor3D::from(
            [0.0, 0.0, 0.0,  0.0, 0.0,  d]));
      central_spin_ms_by_energy(&tensors).unwrap()
    };

    // Electron (ν > 0) and a positive gyromagnetic ratio (ν < 0).
    assert_eq!(ms(2, 33.0e9, 0.0), vec![-0.5, 0.5]);
    assert_eq!(ms(2, -33.0e9, 0.0), vec![0.5, -0.5]);
    assert_eq!(ms(4, 33.0e9, 0.0), vec![-1.5, -0.5, 0.5, 1.5]);

    // S = 1 with |D| smaller and larger than ν.
    assert_eq!(ms(3, 33.0e9, 1.0e9), vec![-1.0, 0.0, 1.0]);
    assert_eq!(ms(3, 33.0e9, 100.0e9), vec![0.0, -1.0, 1.0]);
    assert_eq!(ms(3, 33.0e9, -100.0e9), vec![-1.0, 1.0, 0.0]);

    // Equal energies.
    assert_eq!(ms(3, 0.0, 0.0), vec![-1.0, 0.0, 1.0]);
  }
  //----------------------------------------------------------------------------
  // The CCE FID does not carry the electron Larmor phase (report_issues.md
  // FD1). For a nuclear spin with secular hyperfine coupling a_i and
  // ρ = 1/2, the FID is Tr[ρ e^{i2π H_α t} e^{-i2π H_β t}]
  // = Tr[ρ e^{i2π a_i I_z t}] = cos(π a_i t) (m_S: β = -1/2, α = +1/2);
  // without the dipolar coupling, the pair FID is the product of the two,
  // so the auxiliary pair signal L_12/(L_1 L_2) is one. Before the fix,
  // every cluster FID carried e^{∓i2π z0 t}, and L_12/(L_1 L_2) the
  // inverse phase.
  #[test]
  fn test_cce_fid_has_no_electron_larmor_phase(){
    let z0 = 33.0e9;
    let z1 = 80.0e6;
    let a1 = 10.0e6;
    let a2 = -3.0e6;

    let mut config = Config::new();
    config.number_timepoints = vec![41];
    config.tau_increments = vec![7.3e-9];
    config.pulse_sequence = Some(PulseSequence::CarrPurcell(0));
    config.set_defaults().unwrap();
    config.set_tau_axis().unwrap();
    let tau = config.get_tau_axis().unwrap();

    let det_h = (Array1::<f64>::zeros(1) ,CxMat::eye(1));
    let spin_ops = ClusterSpinOperators::new(det_h,&[2],2,&config).unwrap();

    let fid = |tensors: &HamiltonianTensors, spin_indices: &[usize]|
      -> Vec::<Complex<f64>>
    {
      let hamiltonian = build_block_diag_hamiltonian(spin_indices,&spin_ops,
          tensors, &config).unwrap();
      let dim = hamiltonian.alpha_eigvals.len();
      let rho = CxMat::eye(dim)/(dim as f64);
      propagate_pulse_sequence_block_diag(&rho, &hamiltonian, &config)
        .unwrap().data
    };

    // No dipolar coupling.
    let tensors = build_restricted_three_spin_tensors(z0, z1, a1, a2, 0.0);
    let l1 = fid(&tensors, &[1]);
    let l2 = fid(&tensors, &[2]);
    let l12 = fid(&tensors, &[1,2]);
    for (it, &t) in tau.iter().enumerate(){
      let c1 = (PI*a1*t).cos();
      let c2 = (PI*a2*t).cos();
      assert!((l1[it] - c1).norm() < 1e-9, "{} {}", l1[it], c1);
      assert!((l2[it] - c2).norm() < 1e-9, "{} {}", l2[it], c2);
      assert!((l12[it] - c1*c2).norm() < 1e-9, "{} {}", l12[it], c1*c2);
    }

    // With the dipolar coupling, the CCE-2 product L_1·L_2·L_12/(L_1 L_2)
    // = L_12 and the CCE-1 product L_1·L_2 do not depend on z0.
    let b = 20.0e3;
    let tensors = build_restricted_three_spin_tensors(z0, z1, a1, a2, b);
    let tensors_2 = build_restricted_three_spin_tensors(3.0*z0, z1, a1, a2,
        b);
    for spin_indices in [vec![1], vec![2], vec![1,2]]{
      let l = fid(&tensors, &spin_indices);
      let l_2 = fid(&tensors_2, &spin_indices);
      for (v, w) in l.iter().zip(l_2.iter()){
        assert!((v - w).norm() < 1e-9, "{:?}: {} {}", spin_indices, v, w);
      }
    }
  }
  //----------------------------------------------------------------------------
  fn build_restricted_three_spin_tensors(z0: f64, z1: f64, a1: f64, a2: f64, 
      b: f64) -> HamiltonianTensors{
    let spin_multiplicities = vec![2,2,2];

    let mut spin1_tensors = Spin1Tensors::new(3);
    let zeeman0 = Vector3D::from([0.0, 0.0, z0]);
    let zeeman1 = Vector3D::from([0.0, 0.0, z1]);
    spin1_tensors.set(0,zeeman0);
    spin1_tensors.set(1,zeeman1.clone());
    spin1_tensors.set(2,zeeman1);

    let mut spin2_tensors = Spin2Tensors::new(3);
    let hf1 = SymmetricTensor3D::from([ 0.0, 0.0, 0.0,
                                             0.0, 0.0,
                                                    a1]);
    let hf2 = SymmetricTensor3D::from([ 0.0, 0.0, 0.0,
                                             0.0, 0.0,
                                                   a2]);

    let dip = SymmetricTensor3D::from([ -b/2.0,    0.0, 0.0,
                                                -b/2.0, 0.0,
                                                         b]);

    spin2_tensors.set(0,1,hf1);
    spin2_tensors.set(0,2,hf2);
    spin2_tensors.set(1,2,dip);

    let ge = -1.7609e+11;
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
  //----------------------------------------------------------------------------
  #[test]
  fn test_get_bath_thermal_density_matrix(){
    // Bath spins 1 and 2 of build_restricted_three_spin_tensors: Zeeman z1
    // and the secular dipolar coupling b. In the basis ↑↑, ↑↓, ↓↑, ↓↓
    // (index i is m = S - i), H⁰ = diag(z1 + b/4, ., ., -z1 + b/4) with the
    // flip-flop block M = -b/4 [[1,1],[1,1]], whose eigenvalues are 0 for
    // (1,-1)/√2 and -b/2 for (1,1)/√2.
    let z1 = 100.0;
    let b = 30.0;
    let beta = 0.01; // 1/Hz
    let temperature = 1.0/(JOULES_TO_HERTZ*BOLTZMANN*beta);

    let mut config = Config::new();
    config.set_defaults().unwrap();
    let det_h = (Array1::<f64>::zeros(1) ,CxMat::eye(1));
    let spin_ops = ClusterSpinOperators::new(det_h,&[2],2,&config).unwrap();
    let spin_indices = vec![1,2];

    let tensors = build_restricted_three_spin_tensors(1000.0, z1, 2.0, -1.0, b);
    let rho = get_bath_thermal_density_matrix(&spin_indices, &spin_ops,
        &tensors, temperature).unwrap();

    let e_flip = (beta*b/2.0).exp();
    let mut expected = Array2::<f64>::zeros((4,4));
    expected[[0,0]] = (-beta*(z1 + b/4.0)).exp();
    expected[[3,3]] = (-beta*(-z1 + b/4.0)).exp();
    expected[[1,1]] = 0.5*(1.0 + e_flip);
    expected[[2,2]] = 0.5*(1.0 + e_flip);
    expected[[1,2]] = 0.5*(e_flip - 1.0);
    expected[[2,1]] = 0.5*(e_flip - 1.0);
    let z: f64 = (0..4).map(|i| expected[[i,i]]).sum();
    let expected = expected.map(|x| x/z*ONE);
    assert!(approx_eq(&rho, &expected, 1e-12));

    // The hyperfine coupling (and the electron Zeeman) do not enter.
    let tensors2 = build_restricted_three_spin_tensors(5000.0, z1, 40.0, 7.0,
        b);
    let rho2 = get_bath_thermal_density_matrix(&spin_indices, &spin_ops,
        &tensors2, temperature).unwrap();
    assert_eq!(rho, rho2);

    // T → ∞ gives 1/4.
    let rho_inf = get_bath_thermal_density_matrix(&spin_indices, &spin_ops,
        &tensors, 1e30).unwrap();
    assert!(approx_eq(&rho_inf, &(CxMat::eye(4)/4.0), 1e-12));

    // H⁰ is the m_S-independent part of the block-diagonal Hamiltonian:
    // (H_α + H_β)/2 for m_S = ±1/2.
    let hamiltonian = build_block_diag_hamiltonian(&spin_indices,&spin_ops,
        &tensors, &config).unwrap();
    let ham0 = build_bath_cluster_hamiltonian(&spin_indices, &spin_ops,
        &tensors, false).unwrap();
    let mean = (hamiltonian.alpha() + hamiltonian.beta())*0.5;
    assert!(approx_eq(&ham0, &mean, 1e-12));

    // Errors.
    assert_eq!(thermal_density_matrix(&ham0, 0.0), 
        Err(CluEError::NoTemperature));
    assert_eq!(thermal_density_matrix(&ham0, -1.0), 
        Err(CluEError::NoTemperature));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_get_propagators_complex_time() {
    let sy = spin_y(2);
    let ham = sy*2.0;

    let times = vec![ONE/8.0];

    let propagators = get_propagators_complex_time(&ham,&times).unwrap();
    let u = &propagators[0];

    for irow in  0..2 {
      for icol in 1..2 {
        let err: f64 = (u[[irow,icol]].conj()*u[[irow,icol]] - 0.5*ONE).norm();
        assert!(err < 1e-12);
      }
    }

  }  
  //----------------------------------------------------------------------------
  #[test]
  fn test_get_propagators() {
    let sy = spin_y(2);
    let ham = sy*2.0;

    let times = vec![1.0/8.0];

    let propagators = get_propagators(&ham,&times).unwrap();
    let u = &propagators[0];

    for irow in  0..2 {
      for icol in 1..2 {
        let err: f64 = (u[[irow,icol]].conj()*u[[irow,icol]] - 0.5).norm();
        assert!(err < 1e-12);
      }
    }

  }  
  //----------------------------------------------------------------------------
  fn approx_eq(m0: &CxMat, m1: &CxMat, tol: f64) -> bool {

    assert!(tol > 0.0);

    if m0.ncols() != m1.ncols() || m0.nrows() != m1.nrows() {
      return false;
    }
  
    for irow in 0..m0.nrows() {
      for icol in 0..m0.ncols(){
        let err = ( m0[[irow,icol]] - m1[[irow,icol]] ).norm();
        if err >= tol {
          return false;
        }
      }
    }
    true
  }
  //----------------------------------------------------------------------------
  //>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

}



