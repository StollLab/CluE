pub mod appa;
pub mod lce;
pub mod cce;

use crate::CluEError;
use crate::HamiltonianTensors;
use crate::space_3d::Vector3D;

/// Relative tolerance for equal nuclear Zeeman vectors in
/// `check_analytic_cce_pair()`: |ν_Z,m − ν_Z,n| ≤ tolerance·max(|ν_Z,m|,
/// |ν_Z,n|). Spins of one isotope without chemical shifts have identical
/// Zeeman vectors, so the tolerance only absorbs rounding.
const ANALYTIC_CCE_ZEEMAN_RELATIVE_TOLERANCE: f64 = 1e-12;

/// This function checks that the pair of bath spins with tensor indices
/// `idx0` and `idx1` meets the assumptions of the analytic pair signals of
/// APPA (`appa::appa_hahn()`) and LCE (`lce::lce_hahn_2spin_2order()`):
/// both spins are spin-1/2, so that the flip-flop subspace
/// {|↑↓⟩, |↓↑⟩} is two-dimensional, and both have the same nuclear Zeeman
/// vector, so that the flip-flop conserves the Zeeman energy (the formulas
/// contain no Zeeman mismatch). `method` names the cluster method in the
/// error messages.
pub fn check_analytic_cce_pair(method: &str, idx0: usize, idx1: usize,
    tensors: &HamiltonianTensors) -> Result<(),CluEError>
{
  let mult0 = tensors.spin_multiplicities[idx0];
  let mult1 = tensors.spin_multiplicities[idx1];
  if mult0 != 2 || mult1 != 2{
    return Err(CluEError::AnalyticCCEPairNotSpinHalf(method.to_string(),
          idx0, idx1, mult0, mult1));
  }

  // A missing Zeeman vector is a zero vector.
  let zero = Vector3D::zeros();
  let zeeman0 = tensors.spin1_tensors.get(idx0).unwrap_or(&zero);
  let zeeman1 = tensors.spin1_tensors.get(idx1).unwrap_or(&zero);
  let delta_zeeman = (zeeman1 - zeeman0).norm();
  let scale = zeeman0.norm().max(zeeman1.norm());
  if delta_zeeman.is_nan()
    || delta_zeeman > ANALYTIC_CCE_ZEEMAN_RELATIVE_TOLERANCE*scale
  {
    return Err(CluEError::AnalyticCCEPairZeemanMismatch(method.to_string(),
          idx0, idx1, delta_zeeman));
  }
  Ok(())
}
