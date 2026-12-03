use crate::config::MetalRadii;
use crate::elements::Element;
use crate::physical_constants::ANGSTROM;

// This module holds the atomic radii that `structure.infer_bonds` uses to
// infer bonds from interatomic distances (`Structure::infer_bonds()`).

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `VdwSource` names the paper that a van der Waals radius is from.
#[derive(Debug,Clone,Copy,PartialEq)]
pub enum VdwSource{
  Mantina2009,
  Alvarez2013,
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//------------------------------------------------------------------------------
/// This function returns the van der Waals radius of `element` in meters,
/// with the paper it is from, or `None` if neither paper gives one.
///
/// The radius is from Table 12 of
/// M. Mantina, A. C. Chamberlin, R. Valero, C. J. Cramer, D. G. Truhlar,
/// "Consistent van der Waals Radii for the Whole Main Group",
/// J. Phys. Chem. A 113, 5806-5812 (2009), DOI 10.1021/jp8111556
/// (that table combines the radii of the paper with the H radius of 
/// Rowland and Taylor and the radii of Bondi), for the 44 main-group
/// elements it lists. For the other elements it is r_vdW of Table 1 of
/// S. Alvarez, "A cartography of the van der Waals territories",
/// Dalton Trans. 42, 8617-8636 (2013), DOI 10.1039/c3dt50599e;
/// for Ac, Pa, Cm, Bk, Cf, and Es, the paper gives these radii in square
/// brackets, as rough estimates from very small datasets. The paper notes 
/// that differences of 0.1 Å or less should not be considered significant.
/// Neither paper gives a radius for Pm and the elements from Fm on.
pub fn van_der_waals_radius(element: &Element) -> Option<(f64,VdwSource)>{
  let (radius, source) = match element{
    Element::Hydrogen => (1.10, VdwSource::Mantina2009),
    Element::Helium => (1.40, VdwSource::Mantina2009),
    Element::Lithium => (1.81, VdwSource::Mantina2009),
    Element::Beryllium => (1.53, VdwSource::Mantina2009),
    Element::Boron => (1.92, VdwSource::Mantina2009),
    Element::Carbon => (1.70, VdwSource::Mantina2009),
    Element::Nitrogen => (1.55, VdwSource::Mantina2009),
    Element::Oxygen => (1.52, VdwSource::Mantina2009),
    Element::Fluorine => (1.47, VdwSource::Mantina2009),
    Element::Neon => (1.54, VdwSource::Mantina2009),
    Element::Sodium => (2.27, VdwSource::Mantina2009),
    Element::Magnesium => (1.73, VdwSource::Mantina2009),
    Element::Aluminium => (1.84, VdwSource::Mantina2009),
    Element::Silicon => (2.10, VdwSource::Mantina2009),
    Element::Phosphorus => (1.80, VdwSource::Mantina2009),
    Element::Sulfur => (1.80, VdwSource::Mantina2009),
    Element::Chlorine => (1.75, VdwSource::Mantina2009),
    Element::Argon => (1.88, VdwSource::Mantina2009),
    Element::Potassium => (2.75, VdwSource::Mantina2009),
    Element::Calcium => (2.31, VdwSource::Mantina2009),
    Element::Scandium => (2.58, VdwSource::Alvarez2013),
    Element::Titanium => (2.46, VdwSource::Alvarez2013),
    Element::Vanadium => (2.42, VdwSource::Alvarez2013),
    Element::Chromium => (2.45, VdwSource::Alvarez2013),
    Element::Manganese => (2.45, VdwSource::Alvarez2013),
    Element::Iron => (2.44, VdwSource::Alvarez2013),
    Element::Cobalt => (2.40, VdwSource::Alvarez2013),
    Element::Nickel => (2.40, VdwSource::Alvarez2013),
    Element::Copper => (2.38, VdwSource::Alvarez2013),
    Element::Zinc => (2.39, VdwSource::Alvarez2013),
    Element::Gallium => (1.87, VdwSource::Mantina2009),
    Element::Germanium => (2.11, VdwSource::Mantina2009),
    Element::Arsenic => (1.85, VdwSource::Mantina2009),
    Element::Selenium => (1.90, VdwSource::Mantina2009),
    Element::Bromine => (1.83, VdwSource::Mantina2009),
    Element::Krypton => (2.02, VdwSource::Mantina2009),
    Element::Rubidium => (3.03, VdwSource::Mantina2009),
    Element::Strontium => (2.49, VdwSource::Mantina2009),
    Element::Yttrium => (2.75, VdwSource::Alvarez2013),
    Element::Zirconium => (2.52, VdwSource::Alvarez2013),
    Element::Niobium => (2.56, VdwSource::Alvarez2013),
    Element::Molybdenum => (2.45, VdwSource::Alvarez2013),
    Element::Technetium => (2.44, VdwSource::Alvarez2013),
    Element::Ruthenium => (2.46, VdwSource::Alvarez2013),
    Element::Rhodium => (2.44, VdwSource::Alvarez2013),
    Element::Palladium => (2.15, VdwSource::Alvarez2013),
    Element::Silver => (2.53, VdwSource::Alvarez2013),
    Element::Cadmium => (2.49, VdwSource::Alvarez2013),
    Element::Indium => (1.93, VdwSource::Mantina2009),
    Element::Tin => (2.17, VdwSource::Mantina2009),
    Element::Antimony => (2.06, VdwSource::Mantina2009),
    Element::Tellurium => (2.06, VdwSource::Mantina2009),
    Element::Iodine => (1.98, VdwSource::Mantina2009),
    Element::Xenon => (2.16, VdwSource::Mantina2009),
    Element::Caesium => (3.43, VdwSource::Mantina2009),
    Element::Barium => (2.68, VdwSource::Mantina2009),
    Element::Lanthanum => (2.98, VdwSource::Alvarez2013),
    Element::Cerium => (2.88, VdwSource::Alvarez2013),
    Element::Praseodymium => (2.92, VdwSource::Alvarez2013),
    Element::Neodymium => (2.95, VdwSource::Alvarez2013),
    Element::Samarium => (2.90, VdwSource::Alvarez2013),
    Element::Europium => (2.87, VdwSource::Alvarez2013),
    Element::Gadolinium => (2.83, VdwSource::Alvarez2013),
    Element::Terbium => (2.79, VdwSource::Alvarez2013),
    Element::Dysprosium => (2.87, VdwSource::Alvarez2013),
    Element::Holmium => (2.81, VdwSource::Alvarez2013),
    Element::Erbium => (2.83, VdwSource::Alvarez2013),
    Element::Thulium => (2.79, VdwSource::Alvarez2013),
    Element::Ytterbium => (2.80, VdwSource::Alvarez2013),
    Element::Lutetium => (2.74, VdwSource::Alvarez2013),
    Element::Hafnium => (2.63, VdwSource::Alvarez2013),
    Element::Tantalum => (2.53, VdwSource::Alvarez2013),
    Element::Tungsten => (2.57, VdwSource::Alvarez2013),
    Element::Rhenium => (2.49, VdwSource::Alvarez2013),
    Element::Osmium => (2.48, VdwSource::Alvarez2013),
    Element::Iridium => (2.41, VdwSource::Alvarez2013),
    Element::Platinum => (2.29, VdwSource::Alvarez2013),
    Element::Gold => (2.32, VdwSource::Alvarez2013),
    Element::Mercury => (2.45, VdwSource::Alvarez2013),
    Element::Thallium => (1.96, VdwSource::Mantina2009),
    Element::Lead => (2.02, VdwSource::Mantina2009),
    Element::Bismuth => (2.07, VdwSource::Mantina2009),
    Element::Polonium => (1.97, VdwSource::Mantina2009),
    Element::Astatine => (2.02, VdwSource::Mantina2009),
    Element::Radon => (2.20, VdwSource::Mantina2009),
    Element::Francium => (3.48, VdwSource::Mantina2009),
    Element::Radium => (2.83, VdwSource::Mantina2009),
    Element::Actinium => (2.80, VdwSource::Alvarez2013),
    Element::Thorium => (2.93, VdwSource::Alvarez2013),
    Element::Protactinium => (2.88, VdwSource::Alvarez2013),
    Element::Uranium => (2.71, VdwSource::Alvarez2013),
    Element::Neptunium => (2.82, VdwSource::Alvarez2013),
    Element::Plutonium => (2.81, VdwSource::Alvarez2013),
    Element::Americium => (2.83, VdwSource::Alvarez2013),
    Element::Curium => (3.05, VdwSource::Alvarez2013),
    Element::Berkelium => (3.40, VdwSource::Alvarez2013),
    Element::Californium => (3.05, VdwSource::Alvarez2013),
    Element::Einsteinium => (2.70, VdwSource::Alvarez2013),
    _ => return None,
  };
  Some((radius*ANGSTROM, source))
}
//------------------------------------------------------------------------------
/// This function returns the single-bond covalent radius of `element` in 
/// meters, or `None` if the paper gives none.
///
/// The radii are r of Table 2 of
/// B. Cordero, V. Gómez, A. E. Platero-Prats, M. Revés, J. Echeverría,
/// E. Cremades, F. Barragán, S. Alvarez, "Covalent radii revisited",
/// Dalton Trans. 2008, 2832-2838, DOI 10.1039/b801115j,
/// which covers Z = 1-96 (H to Cm).
/// Where the table gives several radii, carbon has its sp3 radius (0.76 Å;
/// sp2 0.73 Å, sp 0.69 Å), and Mn, Fe, and Co have their low-spin (l.s.)
/// or high-spin (h.s.) radius by `spin`.
/// The table gives no e.s.d. for He, Ne, Pm, At, Rn, Fr, Ac, and Pa: their
/// radii are interpolated from the periodic trend or come from a single
/// bond distance. The average e.s.d. of the radii is 0.06 Å (largest 0.12 Å,
/// for K).
pub fn covalent_radius(element: &Element, spin: MetalRadii) -> Option<f64>{
  let radius = match element{
    Element::Hydrogen => 0.31,
    Element::Helium => 0.28,
    Element::Lithium => 1.28,
    Element::Beryllium => 0.96,
    Element::Boron => 0.84,
    Element::Carbon => 0.76,
    Element::Nitrogen => 0.71,
    Element::Oxygen => 0.66,
    Element::Fluorine => 0.57,
    Element::Neon => 0.58,
    Element::Sodium => 1.66,
    Element::Magnesium => 1.41,
    Element::Aluminium => 1.21,
    Element::Silicon => 1.11,
    Element::Phosphorus => 1.07,
    Element::Sulfur => 1.05,
    Element::Chlorine => 1.02,
    Element::Argon => 1.06,
    Element::Potassium => 2.03,
    Element::Calcium => 1.76,
    Element::Scandium => 1.70,
    Element::Titanium => 1.60,
    Element::Vanadium => 1.53,
    Element::Chromium => 1.39,
    Element::Manganese => match spin{
      MetalRadii::LowSpin => 1.39,
      MetalRadii::HighSpin => 1.61,
    },
    Element::Iron => match spin{
      MetalRadii::LowSpin => 1.32,
      MetalRadii::HighSpin => 1.52,
    },
    Element::Cobalt => match spin{
      MetalRadii::LowSpin => 1.26,
      MetalRadii::HighSpin => 1.50,
    },
    Element::Nickel => 1.24,
    Element::Copper => 1.32,
    Element::Zinc => 1.22,
    Element::Gallium => 1.22,
    Element::Germanium => 1.20,
    Element::Arsenic => 1.19,
    Element::Selenium => 1.20,
    Element::Bromine => 1.20,
    Element::Krypton => 1.16,
    Element::Rubidium => 2.20,
    Element::Strontium => 1.95,
    Element::Yttrium => 1.90,
    Element::Zirconium => 1.75,
    Element::Niobium => 1.64,
    Element::Molybdenum => 1.54,
    Element::Technetium => 1.47,
    Element::Ruthenium => 1.46,
    Element::Rhodium => 1.42,
    Element::Palladium => 1.39,
    Element::Silver => 1.45,
    Element::Cadmium => 1.44,
    Element::Indium => 1.42,
    Element::Tin => 1.39,
    Element::Antimony => 1.39,
    Element::Tellurium => 1.38,
    Element::Iodine => 1.39,
    Element::Xenon => 1.40,
    Element::Caesium => 2.44,
    Element::Barium => 2.15,
    Element::Lanthanum => 2.07,
    Element::Cerium => 2.04,
    Element::Praseodymium => 2.03,
    Element::Neodymium => 2.01,
    Element::Promethium => 1.99,
    Element::Samarium => 1.98,
    Element::Europium => 1.98,
    Element::Gadolinium => 1.96,
    Element::Terbium => 1.94,
    Element::Dysprosium => 1.92,
    Element::Holmium => 1.92,
    Element::Erbium => 1.89,
    Element::Thulium => 1.90,
    Element::Ytterbium => 1.87,
    Element::Lutetium => 1.87,
    Element::Hafnium => 1.75,
    Element::Tantalum => 1.70,
    Element::Tungsten => 1.62,
    Element::Rhenium => 1.51,
    Element::Osmium => 1.44,
    Element::Iridium => 1.41,
    Element::Platinum => 1.36,
    Element::Gold => 1.36,
    Element::Mercury => 1.32,
    Element::Thallium => 1.45,
    Element::Lead => 1.46,
    Element::Bismuth => 1.48,
    Element::Polonium => 1.40,
    Element::Astatine => 1.50,
    Element::Radon => 1.50,
    Element::Francium => 2.60,
    Element::Radium => 2.21,
    Element::Actinium => 2.15,
    Element::Thorium => 2.06,
    Element::Protactinium => 2.00,
    Element::Uranium => 1.96,
    Element::Neptunium => 1.90,
    Element::Plutonium => 1.87,
    Element::Americium => 1.80,
    Element::Curium => 1.69,
    _ => return None,
  };
  Some(radius*ANGSTROM)
}
//------------------------------------------------------------------------------
/// This function returns `true` if `element` is a free cation, which gets
/// no inferred bonds: Li, Na, K, Rb, Cs, Mg, Ca, Sr, and Ba.
/// Na, K, Ca, Mg, and Sr follow PyMOL's `pdb_unbond_cations` setting
/// (source: `layer2/ObjectMolecule2.cpp`), which also lists Mn; Mn is left
/// out, because Mn(II) is a common EPR spin centre whose ligand bonds
/// matter. Li, Rb, Cs, and Ba are added: their covalent radii are the
/// largest of the alkali and alkaline-earth metals (Cs-C cutoff
/// 2.44 + 0.76 + 0.45 = 3.65 Å), so a counterion next to a methyl carbon
/// would get a bond, and the carbon, with five bonds, would no longer be
/// the centre of a methyl rotor. Bonds of organolithium compounds are
/// therefore not inferred.
pub fn is_free_cation(element: &Element) -> bool{
  matches!(element, Element::Lithium | Element::Sodium | Element::Potassium
      | Element::Rubidium | Element::Caesium | Element::Magnesium
      | Element::Calcium | Element::Strontium | Element::Barium)
}
//------------------------------------------------------------------------------

#[cfg(test)]
mod tests{
  use super::*;

  //----------------------------------------------------------------------------
  // Spot checks against the tables of the papers (in angstroms), and the 
  // elements without radii.
  #[test]
  fn test_radii(){
    let vdw = |element: Element| van_der_waals_radius(&element)
      .map(|(r, source)| (r/ANGSTROM, source));
    let close = |a: Option<(f64,VdwSource)>, r: f64, s: VdwSource| {
      let (a_r, a_s) = a.unwrap();
      (a_r - r).abs() < 1e-12 && a_s == s
    };
    assert!(close(vdw(Element::Hydrogen), 1.10, VdwSource::Mantina2009));
    assert!(close(vdw(Element::Carbon), 1.70, VdwSource::Mantina2009));
    assert!(close(vdw(Element::Bromine), 1.83, VdwSource::Mantina2009));
    assert!(close(vdw(Element::Radium), 2.83, VdwSource::Mantina2009));
    assert!(close(vdw(Element::Copper), 2.38, VdwSource::Alvarez2013));
    assert!(close(vdw(Element::Gadolinium), 2.83, VdwSource::Alvarez2013));
    assert!(close(vdw(Element::Einsteinium), 2.70, VdwSource::Alvarez2013));
    assert_eq!(vdw(Element::Promethium), None);
    assert_eq!(vdw(Element::Fermium), None);
    assert_eq!(vdw(Element::Electron), None);

    let cov = |element: Element, spin: MetalRadii| 
      covalent_radius(&element, spin).map(|r| r/ANGSTROM);
    let low = MetalRadii::LowSpin;
    let high = MetalRadii::HighSpin;
    let close = |a: Option<f64>, r: f64| (a.unwrap() - r).abs() < 1e-12;
    assert!(close(cov(Element::Hydrogen, low), 0.31));
    assert!(close(cov(Element::Carbon, low), 0.76));
    assert!(close(cov(Element::Carbon, high), 0.76));
    assert!(close(cov(Element::Manganese, low), 1.39));
    assert!(close(cov(Element::Manganese, high), 1.61));
    assert!(close(cov(Element::Iron, low), 1.32));
    assert!(close(cov(Element::Iron, high), 1.52));
    assert!(close(cov(Element::Cobalt, low), 1.26));
    assert!(close(cov(Element::Cobalt, high), 1.50));
    assert!(close(cov(Element::Curium, low), 1.69));
    assert_eq!(cov(Element::Berkelium, low), None);
    assert_eq!(cov(Element::Electron, low), None);

    for element in [Element::Lithium, Element::Sodium, Element::Potassium,
      Element::Rubidium, Element::Caesium, Element::Magnesium,
      Element::Calcium, Element::Strontium, Element::Barium]
    {
      assert!(is_free_cation(&element), "{}", element);
    }
    for element in [Element::Beryllium, Element::Manganese, Element::Iron,
      Element::Copper, Element::Gadolinium, Element::Carbon]
    {
      assert!(!is_free_cation(&element), "{}", element);
    }
  }
  //----------------------------------------------------------------------------
}
