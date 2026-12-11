use crate::clue_println;
use crate::clue_errors::CluEError;
use crate::elements::Element;
use crate::space_3d::Vector3D;
use crate::structure::cell::cell_edges_from_parameters;
use crate::structure::cif::{SpaceGroupOperators, TaggedColumn,
  column_number, identity_code, optional_column, read_code, read_operators,
  remove_bonds_to_other_operators, required_column, single_number,
  space_group_operators};
use crate::structure::cif::syntax::{DataBlock, Value};
use crate::structure::infer_bonds::{count_with_noun, singular_or_plural};
use crate::structure::particle::Particle;
use crate::structure::pdb::{capitalize_element_symbol, report_hydrogen_symbols};
use crate::structure::raw_structure::{RawBond, RawStructure, SiteSymmetry};
use crate::structure::symmetry::SymmetryOperation;

use std::collections::{BTreeMap, HashMap, HashSet};

// This module reads core (small-molecule) CIF files, as written by SHELXL
// and distributed by the CSD and COD, into a `RawStructure`.
// Data names are from the IUCr core dictionary (coreCIF); each is looked up
// in its DDL1 spelling (_cell_length_a) and its DDLm spelling
// (_cell.length_a).

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
// Data names, each with its spellings.
const CELL_PARAMETERS: [[&str;2];6] = [
  ["_cell_length_a", "_cell.length_a"],
  ["_cell_length_b", "_cell.length_b"],
  ["_cell_length_c", "_cell.length_c"],
  ["_cell_angle_alpha", "_cell.angle_alpha"],
  ["_cell_angle_beta", "_cell.angle_beta"],
  ["_cell_angle_gamma", "_cell.angle_gamma"],
];
const LABEL: [&str;2] = ["_atom_site_label", "_atom_site.label"];
const FRACT: [[&str;2];3] = [
  ["_atom_site_fract_x", "_atom_site.fract_x"],
  ["_atom_site_fract_y", "_atom_site.fract_y"],
  ["_atom_site_fract_z", "_atom_site.fract_z"],
];
const TYPE_SYMBOL: [&str;2] = ["_atom_site_type_symbol",
  "_atom_site.type_symbol"];
const CALC_FLAG: [&str;2] = ["_atom_site_calc_flag", "_atom_site.calc_flag"];
// Disorder groups, from the definition of _atom_site.disorder_group in
// the core dictionary (https://github.com/COMCIFS/cif_core, cif_core.dic):
// "Sites belonging to the same group are simultaneously occupied, but 
// those belonging to different groups are not. A minus prefix (e.g. "-1")
// is used to indicate sites disordered about a special position."
// Group 0 is SHELXL's PART 0, atoms without disorder.
const DISORDER_GROUP: [&str;2] = ["_atom_site_disorder_group",
  "_atom_site.disorder_group"];
// Site symmetry (decision D4 of plan_cif.md):
// https://www.iucr.org/cif/cifdic_html/1/cif_core.dic/Iatom_site_site_symmetry_order.html
// https://www.iucr.org/cif/cifdic_html/1/cif_core.dic/Iatom_site_site_symmetry_multiplicity.html
// https://www.iucr.org/cif/cifdic_html/1/cif_core.dic/Iatom_site_symmetry_multiplicity.html
// `_atom_site_symetry_multiplicity` is the spelling of SHELXL-97.
const SITE_SYMMETRY_ORDER: [&str;2] = ["_atom_site_site_symmetry_order",
  "_atom_site.site_symmetry_order"];
const SITE_MULTIPLICITY: [&str;2] = ["_atom_site_site_symmetry_multiplicity",
  "_atom_site.site_symmetry_multiplicity"];
const AMBIGUOUS_MULTIPLICITY: [&str;3] = ["_atom_site_symmetry_multiplicity",
  "_atom_site.symmetry_multiplicity", "_atom_site_symetry_multiplicity"];
const BOND_LABEL: [[&str;2];2] = [
  ["_geom_bond_atom_site_label_1", "_geom_bond.atom_site_label_1"],
  ["_geom_bond_atom_site_label_2", "_geom_bond.atom_site_label_2"],
];
const BOND_SYMMETRY: [[&str;2];2] = [
  ["_geom_bond_site_symmetry_1", "_geom_bond.site_symmetry_1"],
  ["_geom_bond_site_symmetry_2", "_geom_bond.site_symmetry_2"],
];
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// This function returns `true` if `block` holds a core CIF structure:
/// atoms with fractional coordinates.
pub fn is_core_cif(block: &DataBlock) -> bool{
  block.find_tag(&FRACT[0]).is_some()
}
//------------------------------------------------------------------------------
/// This function reads the structure in the data block `block` of the core
/// CIF file `filename` into a `RawStructure`.
/// Core CIF files have one structure, so `model_idx` must be 0.
///
/// Each `_atom_site` row is an atom, in file order: its name is the label,
/// its serial the row number from 1, and it has no residue or chain.
/// The element is `_atom_site_type_symbol` without a charge ("O2-" is O),
/// or else the start of the label (see `element_symbol_from_label()`).
/// Atoms with `_atom_site_calc_flag` "dum" (dummy atoms) and atoms with
/// unknown elements are left out, with their bonds.
/// Coordinates are r = x a + y b + z c, with the cell edges of
/// `cell_edges_from_parameters()`.
/// The symmetry operators, space group, site symmetry (decision D4 of
/// plan_cif.md), and `_geom_bond` bonds with their symmetry codes are read
/// for `RawStructure::into_structure()`. Without an operator loop, the
/// operators come from the space group symbol (`cif::space_group_operators()`),
/// and bonds with codes of other operators than the first are left out.
/// Only bonds written in the file are used, so hydrogen atoms without
/// `_geom_bond` entries are reported (SHELXL leaves out bonds to riding
/// hydrogen atoms by default).
pub fn read_core_cif(block: &DataBlock, filename: &str, model_idx: usize)
  -> Result<RawStructure,CluEError>
{
  if model_idx != 0{
    return Err(CluEError::CifModelNotFound(filename.to_string(), model_idx,
          1));
  }

  // Unit cell.
  let mut parameters = [0.0;6];
  for (parameter, aliases) in parameters.iter_mut()
    .zip(CELL_PARAMETERS.iter())
  {
    *parameter = single_number(block, aliases, filename)?;
  }
  let [a, b, c, alpha, beta, gamma] = parameters;
  let cell_edges = cell_edges_from_parameters(a, b, c, alpha, beta, gamma);
  if cell_edges.len() != 3{
    return Err(CluEError::CifInvalidCell(filename.to_string(),
          block.name().to_string()));
  }

  // Symmetry operators, with their IDs, or from the space group symbol.
  let (listed_operators, operator_ids) = read_operators(block, filename)?;
  let SpaceGroupOperators{space_group, operators, from_symbol, message}
    = space_group_operators(block, filename, listed_operators, &cell_edges)?;
  if let Some(message) = message{
    clue_println!("{}", message);
  }

  let atoms = read_atoms(block, filename, &cell_edges)?;

  let mut bonds = read_bonds(block, filename, &atoms, &operators,
      &operator_ids)?;
  if from_symbol{
    bonds = remove_bonds_to_other_operators(bonds, filename);
  }

  let raw_structure = RawStructure{
    filename: filename.to_string(),
    particles: atoms.particles,
    site_symmetry: atoms.site_symmetry,
    bonds,
    cell_edges,
    space_group,
    operators,
    operators_from_symbol: from_symbol,
    cell_frame_error: None,
  };

  let (n_without_bonds, n_hydrogen) = hydrogens_without_bonds(&raw_structure);
  if n_without_bonds > 0{
    clue_println!("{} of the {} hydrogen atoms of \"{}\" have no bonds in \
_geom_bond (SHELXL leaves out bonds to riding hydrogen atoms by default). \
Their bonds are inferred from distances (structure.infer_bonds); with \
structure.infer_bonds = false, these atoms are molecules of their own: \
methyl groups with them are not found, and bonded_to filters do not select \
them.", n_without_bonds, n_hydrogen, filename);
  }

  Ok(raw_structure)
}
//------------------------------------------------------------------------------
// `CoreAtoms` holds the atoms of `_atom_site`: their particles and site
// symmetries, and the index of the particle of each label; labels of atoms
// that were left out map to `None`.
struct CoreAtoms{
  particles: Vec::<Particle>,
  site_symmetry: Vec::<Option<SiteSymmetry>>,
  label_to_index: HashMap::<String,Option<usize>>,
}
//------------------------------------------------------------------------------
// This function reads the atoms of `_atom_site`, with fractional
// coordinates in the cell `cell_edges`.
fn read_atoms(block: &DataBlock, filename: &str, cell_edges: &[Vector3D])
  -> Result<CoreAtoms,CluEError>
{
  let labels = required_column(block, &LABEL, filename)?;
  let mut fract = Vec::<TaggedColumn>::with_capacity(3);
  for aliases in FRACT.iter(){
    fract.push(required_column(block, aliases, filename)?);
  }
  let type_symbols = optional_column(block, &TYPE_SYMBOL, filename)?;
  let calc_flags = optional_column(block, &CALC_FLAG, filename)?;
  let disorder_groups = optional_column(block, &DISORDER_GROUP, filename)?;
  let site_columns = [
    (optional_column(block, &SITE_SYMMETRY_ORDER, filename)?,
     SiteSymmetry::Order as fn(usize) -> SiteSymmetry),
    (optional_column(block, &SITE_MULTIPLICITY, filename)?, SiteSymmetry::Multiplicity),
    (optional_column(block, &AMBIGUOUS_MULTIPLICITY, filename)?, SiteSymmetry::Ambiguous),
  ];

  // All items of _atom_site must be in one loop.
  let n_rows = labels.column.len();
  let columns = fract.iter().chain(type_symbols.iter())
    .chain(calc_flags.iter()).chain(disorder_groups.iter())
    .chain(site_columns.iter().filter_map(|(column,_)| column.as_ref()));
  for column in columns{
    if column.column.len() != n_rows{
      return Err(CluEError::CifSyntax(filename.to_string(),
            column.column.line(0).unwrap_or(0), format!("{} has {} values, \
but {} has {}; the _atom_site items must be in one loop", column.tag,
              column.column.len(), labels.tag, n_rows)));
    }
  }

  let mut particles = Vec::<Particle>::with_capacity(n_rows);
  let mut site_symmetry = Vec::<Option<SiteSymmetry>>::with_capacity(n_rows);
  let mut label_to_index = HashMap::<String,Option<usize>>::new();
  let mut unknown_elements = BTreeMap::<String,usize>::new();
  let mut elements_from_labels = BTreeMap::<String,usize>::new();
  let mut hydrogen_symbol_counts = [0,0];
  let mut n_dummy = 0;
  let mut n_negative_disorder = 0;

  for row in 0..n_rows{
    let line = labels.column.line(row).unwrap_or(0);
    let Some(label) = labels.column.get(row).and_then(|v| v.as_str())
      .map(|s| s.to_string())
    else{
      return Err(CluEError::CifSyntax(filename.to_string(), line,
            format!("an atom has no {}", labels.tag)));
    };
    if label_to_index.contains_key(&label){
      return Err(CluEError::CifSyntax(filename.to_string(), line,
            format!("the atom label \"{}\" is used twice", label)));
    }

    // Dummy atoms.
    let is_dummy = calc_flags.as_ref()
      .and_then(|flags| flags.column.get(row))
      .and_then(|value| value.as_str())
      .is_some_and(|flag| flag.eq_ignore_ascii_case("dum"));
    if is_dummy{
      n_dummy += 1;
      label_to_index.insert(label, None);
      continue;
    }

    // Element.
    let type_symbol = type_symbols.as_ref()
      .and_then(|symbols| symbols.column.get(row))
      .and_then(|value| value.as_str())
      .map(element_symbol_from_type_symbol)
      .filter(|symbol| !symbol.is_empty());
    let (symbol, from_label) = match type_symbol{
      Some(symbol) => (Some(symbol), false),
      None => (element_symbol_from_label(&label), true),
    };
    let element = symbol.as_deref().map(Element::from);
    let Some(Ok(element)) = element else{
      let symbol = symbol.unwrap_or_else(|| label.clone());
      *unknown_elements.entry(symbol).or_insert(0) += 1;
      label_to_index.insert(label, None);
      continue;
    };
    let symbol = symbol.unwrap_or_default();
    match symbol.as_str(){
      "D" => hydrogen_symbol_counts[0] += 1,
      "T" => hydrogen_symbol_counts[1] += 1,
      _ => (),
    }
    if from_label{
      *elements_from_labels.entry(element.to_string()).or_insert(0) += 1;
    }

    // Coordinates.
    let mut f = [0.0;3];
    for (f_i, column) in f.iter_mut().zip(fract.iter()){
      *f_i = column_number(column, row, filename)?;
    }
    let r = &(&cell_edges[0].scale(f[0]) + &cell_edges[1].scale(f[1]))
      + &cell_edges[2].scale(f[2]);

    let mut particle = Particle::new(element, r.x(), r.y(), r.z());
    particle.name = Some(label.clone());
    particle.serial = Some(row as u32 + 1);

    // A disorder group is the alternate location of the atom
    // (`Particle::alt_loc`), except for group 0, "." and "?" (no disorder),
    // and groups with a minus prefix, which are not used.
    let disorder_group = disorder_groups.as_ref()
      .and_then(|groups| groups.column.get(row))
      .filter(|value| !value.is_null())
      .and_then(|value| value.as_str())
      .map(|group| group.trim())
      .filter(|group| !group.is_empty() && *group != "0");
    match disorder_group{
      Some(group) if group.starts_with('-') => n_negative_disorder += 1,
      Some(group) => particle.alt_loc = Some(group.to_string()),
      None => (),
    }

    // Site symmetry: the first item of the file in the order of
    // `site_columns`.
    let mut site = None;
    for (column, variant) in site_columns.iter(){
      let Some(column) = column else{ continue; };
      let value = column.column.get(row).unwrap_or(&Value::Unknown);
      if value.is_null(){
        break;
      }
      let Some(v) = value.as_str().and_then(|s| s.trim().parse::<usize>().ok())
      else{
        return Err(CluEError::CifValueNotANumber(filename.to_string(),
              column.tag.to_string(), column.column.line(row).unwrap_or(0),
              value.as_str().unwrap_or_default().to_string()));
      };
      site = Some(variant(v));
      break;
    }

    label_to_index.insert(label, Some(particles.len()));
    particles.push(particle);
    site_symmetry.push(site);
  }

  for (symbol, n) in unknown_elements.iter(){
    clue_println!("Could not parse {} instances of element \"{}\".", n,
        symbol);
  }
  if n_negative_disorder > 0{
    clue_println!("{} of \"{}\" {} a negative \
_atom_site_disorder_group (disordered about a special position); CluE does \
not use these groups, so inferred bonds can join such an atom to its \
symmetry images.", count_with_noun(n_negative_disorder, "atom", "atoms"),
      filename, singular_or_plural(n_negative_disorder, "has", "have"));
  }
  if n_dummy > 0{
    clue_println!("{} dummy atoms (_atom_site_calc_flag dum) of \"{}\" were \
left out.", n_dummy, filename);
  }
  if !elements_from_labels.is_empty(){
    let counts = elements_from_labels.iter()
      .map(|(element, n)| format!("{} {}", n, element))
      .collect::<Vec::<String>>().join(", ");
    clue_println!("Element symbols of \"{}\" were taken from the atom labels, \
since _atom_site_type_symbol does not give them: {}.", filename, counts);
  }
  report_hydrogen_symbols(hydrogen_symbol_counts);

  Ok(CoreAtoms{particles, site_symmetry, label_to_index})
}
//------------------------------------------------------------------------------
// This function reads the bonds of `_geom_bond` between the atoms `atoms`.
// Bonds to atoms that were left out are left out; a label that is not in
// `_atom_site` is an error.
// A symmetry code "n" or "n_klm" names the operator with ID n if the file
// gives IDs, and the n-th operator otherwise; "." or a missing code is the
// identity.
fn read_bonds(block: &DataBlock, filename: &str, atoms: &CoreAtoms,
    operators: &[SymmetryOperation], operator_ids: &Option<Vec::<String>>)
  -> Result<Vec::<RawBond>,CluEError>
{
  let (Some(labels_1), Some(labels_2)) = (optional_column(block, &BOND_LABEL[0], filename)?, optional_column(block, &BOND_LABEL[1], filename)?)
  else{
    return Ok(Vec::new());
  };
  let codes = [optional_column(block, &BOND_SYMMETRY[0], filename)?,
    optional_column(block, &BOND_SYMMETRY[1], filename)?];

  let identity = identity_code(operators);

  let n_rows = labels_1.column.len();
  let columns = std::iter::once(&labels_2).chain(codes.iter().flatten());
  for column in columns{
    if column.column.len() != n_rows{
      return Err(CluEError::CifSyntax(filename.to_string(),
            column.column.line(0).unwrap_or(0), format!("{} has {} values, \
but {} has {}; the _geom_bond items must be in one loop", column.tag,
              column.column.len(), labels_1.tag, n_rows)));
    }
  }
  let mut bonds = Vec::<RawBond>::with_capacity(n_rows);
  'rows: for row in 0..n_rows{
    let line = labels_1.column.line(row).unwrap_or(0);
    let mut ends = [0;2];
    let mut end_codes = [identity;2];
    for (end, labels) in [&labels_1, &labels_2].iter().enumerate(){
      let label = labels.column.get(row).and_then(|v| v.as_str())
        .unwrap_or_default();
      match atoms.label_to_index.get(label){
        Some(Some(idx)) => ends[end] = *idx,
        Some(None) => continue 'rows,
        None => return Err(CluEError::CifUnknownBondAtom(
              filename.to_string(), line, label.to_string())),
      }

      let Some(code) = codes[end].as_ref()
        .and_then(|column| column.column.get(row))
        .and_then(|value| value.as_str())
      else{
        continue;
      };
      end_codes[end] = read_code(code, filename, operators, operator_ids)?;
    }
    bonds.push(RawBond{i: ends[0], j: ends[1], code_i: end_codes[0],
      code_j: end_codes[1]});
  }

  Ok(bonds)
}
//------------------------------------------------------------------------------
// This function returns how many hydrogen atoms of `raw_structure` have no
// bonds, and how many hydrogen atoms it has.
fn hydrogens_without_bonds(raw_structure: &RawStructure) -> (usize,usize){
  let bonded = raw_structure.bonds.iter()
    .flat_map(|bond| [bond.i, bond.j])
    .collect::<HashSet::<usize>>();
  let hydrogens = raw_structure.particles.iter().enumerate()
    .filter(|(_, p)| p.element == Element::Hydrogen)
    .map(|(idx, _)| idx).collect::<Vec::<usize>>();
  let n_without = hydrogens.iter().filter(|idx| !bonded.contains(idx)).count();
  (n_without, hydrogens.len())
}
//------------------------------------------------------------------------------
// This function returns the element symbol of an `_atom_site_type_symbol`:
// its leading letters, capitalized, without a charge or oxidation state
// ("O2-" is "O", "Fe3+" is "Fe", "ZN" is "Zn").
fn element_symbol_from_type_symbol(type_symbol: &str) -> String{
  let letters = type_symbol.trim().chars()
    .take_while(|c| c.is_ascii_alphabetic()).collect::<String>();
  capitalize_element_symbol(&letters)
}
//------------------------------------------------------------------------------
// This function returns the element symbol at the start of the atom label
// `label`, or `None` if it does not start with an upper case letter.
// Core CIF labels keep the case of element symbols, so the first two
// letters are an element only if the second is lower case and they form
// an element symbol: "Cl1" is Cl, "Ca1" is Ca, "C12A" and "CA1" are C.
fn element_symbol_from_label(label: &str) -> Option<String>{
  let mut chars = label.trim().chars();
  let first = chars.next().filter(|c| c.is_ascii_uppercase())?;
  if let Some(second) = chars.next().filter(|c| c.is_ascii_lowercase()){
    let symbol = format!("{}{}", first, second);
    if Element::from(&symbol).is_ok(){
      return Some(symbol);
    }
  }
  Some(first.to_string())
}
//------------------------------------------------------------------------------
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[cfg(test)]
mod tests{
  use super::*;
  use crate::structure::symmetry::SymmetryCode;
  use crate::physical_constants::ANGSTROM;
  use crate::structure::cif::atom_block;
  use crate::structure::cif::syntax::{Document, read_cif_text};
  use crate::structure::raw_structure::site_tolerance;
  use crate::structure::reciprocal_vectors;
  //----------------------------------------------------------------------------
  const VO_FILE: &str = "assets/VO(TCPP-Zn2-bpy).cif";
  //----------------------------------------------------------------------------
  // This function reads the core CIF text `text` as the file "test.cif".
  fn read_text(text: &str, model_idx: usize) -> Result<RawStructure,CluEError>{
    let document = Document::parse(text, "test.cif")?;
    let block = atom_block(&document, "test.cif")?;
    read_core_cif(block, "test.cif", model_idx)
  }
  //----------------------------------------------------------------------------
  // This function returns a core CIF file with a cubic 10 angstrom cell,
  // the symmetry and atom lines `body`.
  fn cubic(body: &str) -> String{
    format!("data_test\n_cell_length_a 10\n_cell_length_b 10\n\
_cell_length_c 10\n_cell_angle_alpha 90\n_cell_angle_beta 90\n\
_cell_angle_gamma 90\n{}\n", body)
  }
  //----------------------------------------------------------------------------
  // This function returns the number of bonds between particles named 
  // `name0` and `name1` in `structure`, and their lengths in angstroms
  // between closest periodic copies.
  fn bonds_between(structure: &Structure, name0: &str, name1: &str)
    -> Vec::<f64>
  {
    let cell = &structure.cell_offsets;
    let g = reciprocal_vectors(cell).unwrap();
    let mut lengths = Vec::<f64>::new();
    for (idx0, p0) in structure.bath_particles.iter().enumerate(){
      if p0.name.as_deref() != Some(name0){ continue; }
      let Some(neighbors) = structure.connections.get_neighbors(idx0) else{
        continue;
      };
      for &idx1 in neighbors.iter(){
        let p1 = &structure.bath_particles[idx1];
        if p1.name.as_deref() != Some(name1){ continue; }
        let dr = &p1.coordinates - &p0.coordinates;
        let d = [0,1,2].map(|ii| { let x = g[ii].dot(&dr); x - x.round() });
        let r = &(&cell[0].scale(d[0]) + &cell[1].scale(d[1]))
          + &cell[2].scale(d[2]);
        lengths.push(r.norm()/ANGSTROM);
      }
    }
    lengths
  }
  use crate::structure::Structure;
  //----------------------------------------------------------------------------
  #[test]
  fn test_read_vo_file(){
    let text = read_cif_text(VO_FILE).unwrap();
    let document = Document::parse(&text, VO_FILE).unwrap();
    let block = atom_block(&document, VO_FILE).unwrap();
    assert!(is_core_cif(block));
    let raw_structure = read_core_cif(block, VO_FILE, 0).unwrap();

    // 39 _atom_site rows, 4 operators of P4, 70 _geom_bond rows.
    assert_eq!(raw_structure.particles.len(), 39);
    assert_eq!(raw_structure.operators.len(), 4);
    assert_eq!(raw_structure.bonds.len(), 70);
    assert_eq!(raw_structure.space_group, Some("P4".to_string()));

    // C1 at (0.3301, 0.4332, 0.2509) in the orthogonal cell a = b = 16.644,
    // c = 13.854 angstroms.
    let c1 = &raw_structure.particles[0];
    assert_eq!(c1.name.as_deref(), Some("C1"));
    assert_eq!(c1.serial, Some(1));
    assert_eq!(c1.element, Element::Carbon);
    let expected = [5.4941844, 7.2101808, 3.4759686];
    for (x, y) in c1.coordinates.elements.iter().zip(expected.iter()){
      assert!((x/ANGSTROM - y).abs() < 1e-9, "{} {}", x/ANGSTROM, y);
    }
    let v2 = raw_structure.particles.last().unwrap();
    assert_eq!((v2.name.as_deref(), v2.serial, v2.element),
        (Some("V2"), Some(39), Element::Vanadium));

    // The SHELXL-97 multiplicity is read as ambiguous: 1 on general 
    // positions, 4 on the 4-fold axis.
    assert_eq!(raw_structure.site_symmetry[0], Some(SiteSymmetry::Ambiguous(1)));
    assert_eq!(raw_structure.site_symmetry[38], 
        Some(SiteSymmetry::Ambiguous(4)));

    // The 10 hydrogen atoms have no _geom_bond entries.
    assert_eq!(hydrogens_without_bonds(&raw_structure), (10,10));

    // "C4 C5 4_565": the code is on the second atom.
    let c4 = 5;
    let c5 = 6;
    assert!(raw_structure.bonds.contains(&RawBond{i: c4, j: c5, 
        code_i: SymmetryCode::first_operator(),
        code_j: SymmetryCode{operator: 3, translation: [0,1,0]}}));

    let structure = raw_structure.into_structure(site_tolerance(None))
      .unwrap();

    // 29 atoms on general positions with 4 images, and 10 on the 4-fold 
    // axis with one.
    assert_eq!(structure.bath_particles.len(), 126);
    for name in ["V1", "V2", "O1", "O2", "Zn1", "Zn2", "N2", "N3", "C15", 
      "C16"]
    {
      let n = structure.bath_particles.iter()
        .filter(|p| p.name.as_deref() == Some(name)).count();
      assert_eq!(n, 1, "{}", name);
    }
    for name in ["C1", "H1", "C13", "O3"]{
      let n = structure.bath_particles.iter()
        .filter(|p| p.name.as_deref() == Some(name)).count();
      assert_eq!(n, 4, "{}", name);
    }
    // The atoms of the file keep their coordinates.
    for (x, y) in structure.bath_particles[0].coordinates.elements.iter()
      .zip(expected.iter())
    {
      assert!((x/ANGSTROM - y).abs() < 1e-9);
    }

    // The four C4-C5 bonds, written as "C4 C5 4_565" and "C5 C4 3_655", are
    // 1.37326 angstroms long; _geom_bond_distance is 1.372(5).
    let lengths = bonds_between(&structure, "C4", "C5");
    assert_eq!(lengths.len(), 4);
    for d in lengths{
      assert!((d - 1.37326).abs() < 1e-5, "{}", d);
    }
    // "Zn2 N3 1_554" joins the cell to the next along c: both atoms are on
    // the axis, so the bond is |0.15526 - (1.0098 - 1)| c = 0.14546 c
    // = 2.0152 angstroms; _geom_bond_distance is 2.016(7).
    let lengths = bonds_between(&structure, "Zn2", "N3");
    assert_eq!(lengths.len(), 1);
    assert!((lengths[0] - 0.14546*13.854).abs() < 1e-9, "{}", lengths[0]);
    assert!((lengths[0] - 2.016).abs() < 7e-3, "{}", lengths[0]);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_cif_2_copy_of_the_vo_file(){
    // assets/VO(TCPP-Zn2-bpy)_cif2.cif is the VO file with the CIF 2.0 magic
    // code, dotted names for the items read here, the site symmetry as
    // _atom_site.site_symmetry_order, and one triple-quoted value.
    let cif_2 = "assets/VO(TCPP-Zn2-bpy)_cif2.cif";
    let text = read_cif_text(cif_2).unwrap();
    let document = Document::parse(&text, cif_2).unwrap();
    assert_eq!(document.version(), crate::structure::cif::syntax::CifVersion::V2_0);
    let raw_structure = read_core_cif(atom_block(&document, cif_2).unwrap(),
        cif_2, 0).unwrap();
    assert_eq!(raw_structure.site_symmetry[0], Some(SiteSymmetry::Order(1)));
    assert_eq!(raw_structure.site_symmetry[38], Some(SiteSymmetry::Order(4)));

    let tolerance = site_tolerance(None);
    let structure_2 = crate::structure::cif::parse_cif(cif_2, 0, tolerance,
      crate::structure::ReaderSettings::default())
      .unwrap();
    let structure_1 = crate::structure::cif::parse_cif(VO_FILE, 0, tolerance,
      crate::structure::ReaderSettings::default())
      .unwrap();
    assert_eq!(structure_2.bath_particles.len(), 126);
    assert_eq!(structure_1.bath_particles.len(), 126);
    for (p, q) in structure_2.bath_particles.iter()
      .zip(structure_1.bath_particles.iter())
    {
      assert_eq!(p.coordinates.elements, q.coordinates.elements);
      assert_eq!((&p.name, p.serial, p.element), (&q.name, q.serial, q.element));
    }
    for idx in 0..126{
      assert_eq!(structure_2.connections.get_neighbors(idx), 
          structure_1.connections.get_neighbors(idx));
    }
    assert_eq!(structure_2.cell_offsets, structure_1.cell_offsets);
    assert_eq!(structure_2.space_group, structure_1.space_group);

    // A list where a number is read.
    let text = text.replace("_cell.length_a                    16.644(2)",
        "_cell.length_a                    [16.644(2)]");
    let document = Document::parse(&text, cif_2).unwrap();
    assert_eq!(read_core_cif(atom_block(&document, cif_2).unwrap(), cif_2, 0)
        .unwrap_err(), CluEError::CifUnexpectedValueType(cif_2.to_string(),
          "_cell.length_a".to_string(), 82));
  }
  //----------------------------------------------------------------------------
  // Test 9 of plan_pdb_symmetry.md: the VO file without its operator loop,
  // with only its Hermann-Mauguin symbol "P4" or only the Hall symbol 
  // "P 4", gives the structure of the file with the loop. The loop is put
  // in the order of the operators of "P 4" in the table of settings, which
  // numbers the images. Without the loop, the 36 _geom_bond rows with codes
  // of operators 2 to 4 are left out (`remove_bonds_to_other_operators()`),
  // so the file with the loop is compared without them.
  #[test]
  fn test_symbol_only_vo_file(){
    use crate::structure::space_group::operators_from_symbol;
    // The file has CRLF line ends; CIF reads LF the same.
    let text = std::fs::read_to_string(VO_FILE).unwrap().replace("\r\n", "\n");
    let loop_lines = [" 'x, y, z' ", " '-x, -y, z' ", " '-y, x, z' ",
      " 'y, -x, z' "];
    let loop_text = format!("loop_ \n _symmetry_equiv_pos_as_xyz \n{}\n",
        loop_lines.join("\n"));
    assert_eq!(text.matches(&loop_text).count(), 1);
    let hermann_mauguin = "_symmetry_space_group_name_H-M    P4 \n";
    assert_eq!(text.matches(hermann_mauguin).count(), 1);

    let cell = cell_edges_from_parameters(16.644, 16.644, 13.854, 90.0, 90.0,
        90.0);
    let table = operators_from_symbol("P 4", &cell, VO_FILE).unwrap()
      .operators;
    let mut ordered = loop_lines.to_vec();
    ordered.sort_by_key(|line| {
      let op = SymmetryOperation::parse(line.trim().trim_matches('\'')).unwrap();
      table.iter().position(|other| *other == op).unwrap()
    });
    assert_ne!(ordered, loop_lines, "the test needs another order");
    let ordered_loop = format!("loop_ \n _symmetry_equiv_pos_as_xyz \n{}\n",
        ordered.join("\n"));

    let read = |text: &str| -> (Structure, bool){
      let document = Document::parse(text, VO_FILE).unwrap();
      let raw = read_core_cif(atom_block(&document, VO_FILE).unwrap(),
          VO_FILE, 0).unwrap();
      let from_symbol = raw.operators_from_symbol;
      (raw.into_structure(site_tolerance(None)).unwrap(), from_symbol)
    };
    // _geom_bond rows: label, label, distance, code, flag.
    let is_other_operator_bond = |line: &str| {
      let tokens = line.split_whitespace().collect::<Vec::<&str>>();
      tokens.len() == 5 && tokens[4] == "?" && tokens[3] != "."
        && SymmetryCode::parse(tokens[3]).unwrap().operator != 0
    };
    assert_eq!(text.lines().filter(|line| is_other_operator_bond(line))
        .count(), 36);
    let strip = |text: &str| text.lines()
      .filter(|line| !is_other_operator_bond(line))
      .collect::<Vec::<&str>>().join("\n");

    let (expected, from_symbol) = read(&strip(&text.replace(&loop_text,
          &ordered_loop)));
    assert!(!from_symbol);
    assert_eq!(expected.bath_particles.len(), 126);

    let without_loop = text.replace(&loop_text, "");
    let hall = without_loop.replace(hermann_mauguin,
        "_symmetry_space_group_name_Hall ' P 4'\n");
    for variant in [without_loop.clone(), strip(&without_loop), hall]{
      let (structure, from_symbol) = read(&variant);
      assert!(from_symbol);
      assert_eq!(structure.bath_particles.len(), 126);
      for (p, q) in structure.bath_particles.iter()
        .zip(expected.bath_particles.iter())
      {
        assert_eq!(p.coordinates.elements, q.coordinates.elements);
        assert_eq!((&p.name, p.serial, p.element, p.symmetry_image),
            (&q.name, q.serial, q.element, q.symmetry_image));
      }
      for idx in 0..126{
        assert_eq!(structure.connections.get_neighbors(idx),
            expected.connections.get_neighbors(idx));
      }
      assert_eq!(structure.cell_offsets, expected.cell_offsets);
      assert_eq!(structure.space_group, Some("P 1".to_string()));
      assert!(structure.symmetry_expanded);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_elements(){
    let text = cubic("loop_\n_atom_site_label\n_atom_site_type_symbol\n\
_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
O1 O2- 0.1 0.1 0.1\nFe1 Fe3+ 0.2 0.2 0.2\nZn1 ZN 0.3 0.3 0.3\n\
Cl1 ? 0.4 0.4 0.4\nC12A . 0.5 0.5 0.5\nCA1 ? 0.6 0.6 0.6\n\
Ca2 ? 0.7 0.7 0.7\nD1 D 0.8 0.8 0.8\nQ1 Q 0.9 0.9 0.9\n");
    let raw_structure = read_text(&text, 0).unwrap();
    let elements = raw_structure.particles.iter().map(|p| p.element)
      .collect::<Vec::<Element>>();
    // Q1 has an unknown element and is left out.
    assert_eq!(elements, [Element::Oxygen, Element::Iron, Element::Zinc,
        Element::Chlorine, Element::Carbon, Element::Carbon, Element::Calcium,
        Element::Hydrogen]);
    let serials = raw_structure.particles.iter().map(|p| p.serial.unwrap())
      .collect::<Vec::<u32>>();
    assert_eq!(serials, [1, 2, 3, 4, 5, 6, 7, 8]);
    assert!(raw_structure.particles.iter()
        .all(|p| p.residue.is_none() && p.chain_id.is_none()));

    assert_eq!(element_symbol_from_label("c1"), None);
    assert_eq!(element_symbol_from_label("1C"), None);
    assert_eq!(element_symbol_from_label("Cl"), Some("Cl".to_string()));
    assert_eq!(element_symbol_from_label("Cx3"), Some("C".to_string()));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_disorder_groups_are_alternate_locations(){
    // Groups 1 and 2 (and a word) are alternate locations; 0, ".", "?",
    // and negative groups are not.
    let text = cubic("loop_\n_atom_site_label\n_atom_site_fract_x\n\
_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_disorder_group\n\
C1 0.1 0.1 0.1 1\nC2 0.2 0.2 0.2 2\nC3 0.3 0.3 0.3 0\nC4 0.4 0.4 0.4 .\n\
C5 0.5 0.6 0.6 ?\nC6 0.6 0.7 0.7 -1\nC7 0.7 0.8 0.8 a\n");
    let raw_structure = read_text(&text, 0).unwrap();
    let alt_locs = raw_structure.particles.iter().map(|p| p.alt_loc.clone())
      .collect::<Vec::<Option<String>>>();
    assert_eq!(alt_locs, [Some("1".to_string()), Some("2".to_string()), None,
      None, None, None, Some("a".to_string())]);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_dummy_and_unknown_atoms_and_their_bonds(){
    let text = cubic("loop_\n_atom_site_label\n_atom_site_fract_x\n\
_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_calc_flag\n\
C1 0.1 0.1 0.1 d\nX1 0.2 0.2 0.2 dum\nQ1 0.3 0.3 0.3 .\nC2 0.4 0.4 0.4 calc\n\
loop_\n_geom_bond_atom_site_label_1\n_geom_bond_atom_site_label_2\n\
C1 C2\nC1 X1\nQ1 C2\n");
    let raw_structure = read_text(&text, 0).unwrap();
    assert_eq!(raw_structure.particles.len(), 2);
    assert_eq!(raw_structure.particles[1].serial, Some(4));
    assert_eq!(raw_structure.bonds, [RawBond{i: 0, j: 1, 
        code_i: SymmetryCode::first_operator(),
        code_j: SymmetryCode::first_operator()}]);

    // A label that is not in _atom_site.
    let text = cubic("loop_\n_atom_site_label\n_atom_site_fract_x\n\
_atom_site_fract_y\n_atom_site_fract_z\nC1 0.1 0.1 0.1\n\
loop_\n_geom_bond_atom_site_label_1\n_geom_bond_atom_site_label_2\n\
C1 C9\n");
    assert_eq!(read_text(&text, 0).unwrap_err(), 
        CluEError::CifUnknownBondAtom("test.cif".to_string(), 17, 
          "C9".to_string()));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_operators_ids_and_codes(){
    // Operators with IDs in another order than the list.
    let text = cubic("loop_\n_space_group_symop_id\n\
_space_group_symop_operation_xyz\n2 '-x,-y,z'\n1 'x,y,z'\n\
_space_group_name_H-M_alt 'P 1 1 2'\n\
loop_\n_atom_site_label\n_atom_site_fract_x\n\
_atom_site_fract_y\n_atom_site_fract_z\n\
_atom_site_site_symmetry_order\nC1 0.1 0.2 0.3 1\nC2 0.5 0.5 0.3 2\n\
loop_\n_geom_bond_atom_site_label_1\n_geom_bond_atom_site_label_2\n\
_geom_bond_site_symmetry_1\n_geom_bond_site_symmetry_2\n\
C1 C2 . 2_655\nC1 C1 1 2\n");
    let raw_structure = read_text(&text, 0).unwrap();
    assert_eq!(raw_structure.operators.len(), 2);
    assert!(raw_structure.operators[1].is_identity());
    assert_eq!(raw_structure.space_group, Some("P 1 1 2".to_string()));
    assert_eq!(raw_structure.site_symmetry, 
        [Some(SiteSymmetry::Order(1)), Some(SiteSymmetry::Order(2))]);
    // "." is the identity, operator ID 1, at index 1; ID 2 is at index 0.
    let code = |operator: usize, t: [i32;3]| SymmetryCode{operator, 
      translation: t};
    assert_eq!(raw_structure.bonds, [
        RawBond{i: 0, j: 1, code_i: code(1,[0,0,0]), code_j: code(0,[1,0,0])},
        RawBond{i: 0, j: 0, code_i: code(1,[0,0,0]), code_j: code(0,[0,0,0])}]);

    let structure = raw_structure.into_structure(site_tolerance(None))
      .unwrap();
    // C1 has 2 images, C2 on the 2-fold axis one.
    assert_eq!(structure.bath_particles.len(), 3);

    // An ID that is not in the list.
    let text = cubic("loop_\n_space_group_symop_id\n\
_space_group_symop_operation_xyz\n1 'x,y,z'\n2 '-x,-y,z'\n\
loop_\n_atom_site_label\n_atom_site_fract_x\n\
_atom_site_fract_y\n_atom_site_fract_z\nC1 0.1 0.2 0.3\n\
loop_\n_geom_bond_atom_site_label_1\n_geom_bond_atom_site_label_2\n\
_geom_bond_site_symmetry_2\nC1 C1 3_555\n");
    assert_eq!(read_text(&text, 0).unwrap_err(), 
        CluEError::SymmetryCodeUnknownOperator("test.cif".to_string(),
          "3_555".to_string(), 2));

    // The site multiplicity and the deprecated item.
    for (tag, site) in [("_atom_site_site_symmetry_multiplicity",
        SiteSymmetry::Multiplicity(2)), ("_atom_site_symmetry_multiplicity",
        SiteSymmetry::Ambiguous(2))]
    {
      let text = cubic(&format!("loop_\n_atom_site_label\n_atom_site_fract_x\n\
_atom_site_fract_y\n_atom_site_fract_z\n{}\nC1 0.1 0.2 0.3 2\n", tag));
      assert_eq!(read_text(&text, 0).unwrap().site_symmetry, [Some(site)]);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_errors(){
    let atoms = "loop_\n_atom_site_label\n_atom_site_fract_x\n\
_atom_site_fract_y\n_atom_site_fract_z\nC1 0.1 0.2 0.3\n";
    let s = |x: &str| x.to_string();

    // Models.
    assert_eq!(read_text(&cubic(atoms), 1).unwrap_err(),
        CluEError::CifModelNotFound(s("test.cif"), 1, 1));

    // A missing cell parameter, and a cell that is not a number.
    let text = cubic(atoms).replace("_cell_length_b 10\n", "");
    assert_eq!(read_text(&text, 0).unwrap_err(),
        CluEError::CifMissingItem(s("test.cif"), s("test"), 
          s("_cell_length_b")));
    let text = cubic(atoms).replace("_cell_length_b 10", "_cell_length_b ?");
    assert_eq!(read_text(&text, 0).unwrap_err(),
        CluEError::CifValueNotANumber(s("test.cif"), s("_cell_length_b"), 3,
          s("?")));

    // The placeholder cell of PDB files has no periodicity.
    let text = cubic(atoms).replace(" 10\n", " 1\n");
    assert_eq!(read_text(&text, 0).unwrap_err(),
        CluEError::CifInvalidCell(s("test.cif"), s("test")));

    // A coordinate that is not a number.
    let text = cubic(&atoms.replace("0.2", "x"));
    assert_eq!(read_text(&text, 0).unwrap_err(),
        CluEError::CifValueNotANumber(s("test.cif"), s("_atom_site_fract_y"),
          13, s("x")));

    // A label used twice.
    let text = cubic(&format!("{}C1 0.5 0.5 0.5\n", atoms));
    assert!(matches!(read_text(&text, 0), 
          Err(CluEError::CifSyntax(_, 14, _))));

    // _atom_site items in two loops.
    let text = cubic("loop_\n_atom_site_label\n_atom_site_fract_x\n\
_atom_site_fract_y\nC1 0.1 0.2\nC2 0.1 0.2\n_atom_site_fract_z 0.3\n");
    assert!(matches!(read_text(&text, 0), 
          Err(CluEError::CifSyntax(_, 14, _))));

    // Atoms in two data blocks, and no atoms.
    let text = format!("{}{}", cubic(atoms), 
        cubic(atoms).replace("data_test", "data_other"));
    assert_eq!(read_text(&text, 0).unwrap_err(),
        CluEError::CifMultipleAtomBlocks(s("test.cif"), 
          vec![s("test"), s("other")]));
    assert_eq!(read_text(&cubic(""), 0).unwrap_err(),
        CluEError::CifNoAtomBlock(s("test.cif")));
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
