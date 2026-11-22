use crate::Config;
use crate::config::pulse_sequence::PulseSequence;
use crate::signal::Signal;
use crate::HamiltonianTensors;
use crate::CluEError;
use crate::cluster_methods::check_analytic_cce_pair;
use crate::physical_constants::PI;

use num_complex::Complex;


pub fn lce(
    vertices: &[usize],
    tensors: &HamiltonianTensors, config: &Config)
  -> Result<Option<Signal>,CluEError>
{
  let Some(pulse_sequence_name) = &config.pulse_sequence else{
    return Err(CluEError::NoPulseSequence);
  };

  match pulse_sequence_name{
      PulseSequence::CarrPurcell(1) 
          => lce_hahn_2spin_2order(vertices,tensors,config),
      _ => Err(
          CluEError::PulseSequenceNotSupported(
            "lce".to_string(),
            "hahn".to_string(),
          )),
  }
}

/// This function calculates the 2-spin 2nd order LCE signal
/// v(2τ) = exp(D2mn),
/// where `vertices = [m,n]`, and in energy units
/// D_2mn(2\tau) = -(2b_mn/ΔA_mn)^2 sin^4( ΔA_mn/8ħ 2τ).
/// This function assumes that `tensors` is in frequency units
/// The empty cluster and single spins get a signal of one; clusters of more
/// than two spins, and pairs that are not two spin-1/2 spins with equal 
/// nuclear Zeeman frequencies (`check_analytic_cce_pair()`), are errors.
/// The exponent is evaluated as
/// D_2mn = -(2b_mn·c·2τ·sinc(x))^2 sin^2(x), x = c·ΔA_mn·2τ, c = 2π/8,
/// sinc(x) = sin(x)/x, which equals the form above for ΔA_mn ≠ 0 and is 
/// continuous at ΔA_mn = 0, where D_2mn = 0 and the signal is one.
pub fn lce_hahn_2spin_2order(
    vertices: &[usize],
    tensors: &HamiltonianTensors, 
    config: &Config
    ) ->Result<Option<Signal>,CluEError>
{
  let tau_axis = config.get_tau_axis_as_ref()?;
  let nt = tau_axis.len();

  // Only the secular hyperfine couplings A_zz and the flip-flop coupling b
  // of pairs enter. The empty cluster and a single bath spin do not 
  // modulate the echo: their signal is one, so the auxiliary signal of a
  // pair is its pair signal.
  match vertices.len(){
    0 | 1 => return Ok(Some(Signal::ones(nt))),
    2 => (),
    n => return Err(CluEError::WrongClusterSizeForAnalyticCCE(
          "lce".to_string(), n)),
  }
  let idx0 = vertices[0];
  let idx1 = vertices[1];

  // The pair formula holds for two spin-1/2 spins with equal nuclear 
  // Zeeman frequencies.
  check_analytic_cce_pair("lce", idx0, idx1, tensors)?;

  // A pair without a coupling does not modulate the echo.
  let Some(dipdip) = &tensors.spin2_tensors.get(idx0,idx1) else {
    return Ok(Some(Signal::ones(nt)));
  };
  let Some(hf0) =  &tensors.spin2_tensors.get(0,idx0) else {
    return Ok(Some(Signal::ones(nt)));
  }; 
  let Some(hf1) =  &tensors.spin2_tensors.get(0,idx1) else {
    return Ok(Some(Signal::ones(nt)));
  }; 

  // For a point dipole b_zz = -(b_xx + b_yy), but
  // -(b_xx + b_yy) account for isotropic coupling as well.
  let b = -(dipdip.xx() + dipdip.yy() );
  let delta_hf = (hf0.zz() - hf1.zz()).abs();

  // k·sin^4(x) = (2b/ΔA)^2 sin^4(x) with x = c·ΔA·2τ is written as
  // (2b·c·2τ·sinc(x))^2 sin^2(x), using sin(x)/ΔA = c·2τ·sinc(x), so that
  // ΔA → 0 gives the limit D = 0 (signal one) instead of ∞·0 = NaN.
  let c = 2.0*PI/8.0;
  let omega = c*delta_hf;

  let mut data = Vec::<Complex<f64>>::with_capacity(nt);

  for t in tau_axis.iter(){
    let twotau = 2.0*(*t);
    let x = omega*twotau;
    let sin_x = x.sin();
    let sinc_x = if x == 0.0 { 1.0 } else { sin_x/x };
    let r = 2.0*b*c*twotau*sinc_x;
    let exponent = -(r*r)*(sin_x*sin_x);
    data.push( Complex::<f64>{ re: exponent.exp(), im: 0.0} );
  }

  Ok(Some(Signal{data}))
}
