use crate::physical_constants::{ANGSTROM,PI};
use crate::space_3d::Vector3D;

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// This function returns the unit cell edges a, b, and c from the cell
/// parameters: the edge lengths `a`, `b`, and `c` in Angstroms, and the angles
/// `alpha` (between b and c), `beta` (between a and c), and `gamma`
/// (between a and b) in degrees.
/// The edges follow the convention of the PDB CRYST1 record: a is along x,
/// and b is in the xy plane.
/// The unit cell is empty for the placeholder 1 A cubic cell that PDB files
/// use for structures without a unit cell, and for cells without volume.
// https://www.wwpdb.org/documentation/file-format-content/format33/sect8.html
pub(crate) fn cell_edges_from_parameters(a: f64, b: f64, c: f64,
    alpha: f64, beta: f64, gamma: f64) -> Vec::<Vector3D>
{
  // Placeholder cell for structures without a unit cell.
  if [a,b,c] == [1.0,1.0,1.0] && [alpha,beta,gamma] == [90.0,90.0,90.0]{
    return Vec::<Vector3D>::new();
  }

  let alpha = alpha*(PI/180.0);
  let beta = beta*(PI/180.0);
  let gamma = gamma*(PI/180.0);

  let a = a*ANGSTROM;
  let b = b*ANGSTROM;
  let c = c*ANGSTROM;

  let a_vec = Vector3D::from([a, 0.0, 0.0]);
  let b_vec = Vector3D::from([b*f64::cos(gamma), b*f64::sin(gamma), 0.0]);
  let cx = c * f64::cos(beta);
  let cy = c*(f64::cos(alpha) - f64::cos(beta)*f64::cos(gamma))/f64::sin(gamma);
  let cz = f64::sqrt( c*c -cx*cx - cy*cy);
  let c_vec = Vector3D::from([cx, cy, cz]);

  let cell_edges = vec![a_vec,b_vec,c_vec];
  if crate::structure::reciprocal_vectors(&cell_edges).is_none(){
    return Vec::<Vector3D>::new();
  }

  cell_edges
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[cfg(test)]
mod tests{
  use super::*;
  //----------------------------------------------------------------------------
  // This function returns the angle between `u` and `v` in degrees.
  fn angle(u: &Vector3D, v: &Vector3D) -> f64{
    f64::acos(u.dot(v)/(u.norm()*v.norm()))*180.0/PI
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_cell_edges_from_parameters_orthorhombic(){
    let edges = cell_edges_from_parameters(50.0, 60.0, 70.0, 90.0, 90.0, 90.0);
    assert_eq!(edges.len(), 3);
    let expected = [[50.0, 0.0, 0.0], [0.0, 60.0, 0.0], [0.0, 0.0, 70.0]];
    for (edge, r) in edges.iter().zip(expected.iter()){
      let r = Vector3D::from(*r).scale(ANGSTROM);
      assert!((edge - &r).norm() < 1e-12*ANGSTROM, "{:?} != {:?}", edge, r);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_cell_edges_from_parameters_triclinic(){
    let (a, b, c) = (8.0, 9.0, 10.0);
    let (alpha, beta, gamma) = (75.0, 85.0, 100.0);
    let edges = cell_edges_from_parameters(a, b, c, alpha, beta, gamma);
    assert_eq!(edges.len(), 3);

    // The convention: a along x, b in the xy plane.
    assert_eq!(edges[0].y(), 0.0);
    assert_eq!(edges[0].z(), 0.0);
    assert_eq!(edges[1].z(), 0.0);

    // The lengths and angles are the cell parameters.
    let tol = 1e-10;
    for (edge, length) in edges.iter().zip([a, b, c]){
      assert!((edge.norm()/ANGSTROM - length).abs() < tol);
    }
    assert!((angle(&edges[1], &edges[2]) - alpha).abs() < tol);
    assert!((angle(&edges[0], &edges[2]) - beta).abs() < tol);
    assert!((angle(&edges[0], &edges[1]) - gamma).abs() < tol);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_cell_edges_from_parameters_without_unit_cell(){
    for (edges, angles) in [
      ([1.0, 1.0, 1.0], [90.0, 90.0, 90.0]),
      ([0.0, 0.0, 0.0], [90.0, 90.0, 90.0]),
      ([10.0, 10.0, 10.0], [90.0, 90.0, 180.0]),
    ]{
      assert!(cell_edges_from_parameters(edges[0], edges[1], edges[2],
            angles[0], angles[1], angles[2]).is_empty());
    }
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
