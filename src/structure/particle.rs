use crate::space_3d::Vector3D;
use crate::elements::Element;
use crate::isotopes::Isotope;

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `Particle` specifies possible particles.
/// 'Element' specifies a generalized chemical element.
/// 'Isotope' specifies a generalized isotope.
/// 'Coordinate' specifies the coordinates in 3D space of the particle.
/// 'active' indicates whether the particle is used for simulations.
/// 'serial' is the PDB serial ID.
/// 'residue' is the PDB residue.
/// 'residue_sequence_number' is the PDB residue sequence number.
/// `alt_loc` is the alternate location (PDB altLoc, mmCIF
/// `_atom_site.label_alt_id`, or a positive core CIF
/// `_atom_site_disorder_group`); atoms of different alternate locations
/// get no inferred bonds (`Structure::infer_bonds()`).
/// `symmetry_image` is `None` for a particle of a structure that was not
/// expanded to space group P 1, and otherwise the symmetry image the
/// particle is: `Some(0)` for an atom of the file (the identity image,
/// which includes atoms on special positions), and `Some(k)` for its image
/// under the k-th other operator (`RawStructure::into_structure()`).
/// Periodic copies keep it.
#[derive(Debug,Clone)]
pub struct Particle{
  pub element: Element,
  pub isotope: Isotope,
  pub coordinates: Vector3D,
  pub active: bool,

  pub serial: Option<u32>,
  pub name: Option<String>,
  pub residue: Option<String>,
  pub residue_sequence_number: Option<u32>,
  pub chain_id: Option<String>,
  pub alt_loc: Option<String>,
  pub symmetry_image: Option<u32>,

  //pub state: Vec::<Complex64>,

}

impl Particle{
  /// This function generates a 'Particle' of the specified element at
  /// the specified coordinates.
  pub fn new(element: Element, x: f64, y: f64, z: f64) -> Self{
    let isotope = Isotope::most_common_for(&element);
    let coordinates = Vector3D::from([x,y,z]);

    Particle{
      element,
      isotope,
      coordinates,
      active: true,
      serial: None,
      name: None,
      residue: None,
      residue_sequence_number: None,
      chain_id: None,
      alt_loc: None,
      symmetry_image: None,
      //state: Vec::<Complex64>::new(),
    }
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>






