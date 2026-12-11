use crate::{clue_print, clue_println};
use crate::clue_errors::CluEError;
use crate::config::{ResidueNumbering, SerialNumbering};
use crate::elements::Element;
use crate::physical_constants::ANGSTROM;
use crate::space_3d::Vector3D;
use crate::structure::cell::cell_edges_from_parameters;
use crate::structure::cif::{SpaceGroupOperators, TaggedColumn,
  check_same_loop, column_number, identity_code, optional_column, read_code,
  read_operators, remove_bonds_to_other_operators, required_column,
  single_value, space_group_operators};
use crate::structure::cif::syntax::DataBlock;
use crate::structure::particle::Particle;
use crate::structure::pdb::{capitalize_element_symbol,
  element_symbol_from_atom_name, report_hydrogen_symbols};
use crate::structure::raw_structure::{RawBond, RawStructure};
use crate::structure::residue_numbering::{RenumberedResidue,
  ResidueRenumbering};
use crate::structure::serial_numbering::SerialRenumbering;
use crate::structure::{ReaderSettings, reciprocal_vectors};

use std::collections::{BTreeMap, HashMap};

// This module reads PDBx/mmCIF files, the format of the wwPDB archive, into
// a `RawStructure`. Data names are those of the PDBx/mmCIF dictionary:
// https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Index/

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
// `_struct_conn.conn_type_id` values that are covalent bonds, which wwPDB
// writes as CONECT records in PDB files; hydrogen bonds ("hydrog") and
// mismatched base pairs ("mismat") are not bonds.
const COVALENT_CONNECTIONS: [&str;6] = ["covale", "covale_base",
  "covale_phosphate", "covale_sugar", "disulf", "metalc"];
// `_atom_site` items of mmCIF that the core CIF dictionary does not have.
pub(crate) const MMCIF_ONLY_ATOM_SITE_TAGS: [&str;3] = [
  "_atom_site.label_atom_id", "_atom_site.auth_atom_id",
  "_atom_site.group_PDB"];
// The tolerance for comparing `_atom_sites.fract_transf_matrix` with the
// inverse of the cell edges, relative to the largest element.
const FRACT_TRANSF_TOLERANCE: f64 = 1e-4;
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// This function returns `true` if `block` holds a PDBx/mmCIF structure:
/// atoms with Cartesian coordinates (`_atom_site.Cartn_x`) and an item that
/// only mmCIF has (`MMCIF_ONLY_ATOM_SITE_TAGS`).
/// The DDLm core dictionary spells its Cartesian coordinates
/// `_atom_site.Cartn_x` too, so the coordinates alone do not tell the
/// formats apart.
pub fn is_mmcif(block: &DataBlock) -> bool{
  block.contains("_atom_site.cartn_x")
    && block.find_tag(&MMCIF_ONLY_ATOM_SITE_TAGS).is_some()
}
//------------------------------------------------------------------------------
/// This function reads model `model_idx` (0 for the first) of the
/// PDBx/mmCIF data block `block` of the file `filename` into a
/// `RawStructure`.
///
/// Models are the distinct values of `_atom_site.pdbx_PDB_model_num`, in
/// the order of first appearance; without that item there is one model.
/// The particle fields are those of a PDB file of the same entry: the
/// `auth_*` items, or the `label_*` items if those are missing. The serial
/// is `_atom_site.id`, which must be unique; if an ID is not a number, the
/// atoms are numbered from 1 in file order. With 
/// `SerialNumbering::Sequential`, the rows of the model are always numbered
/// from 1 in file order, also rows that are left out, and IDs may repeat;
/// a message reports repeated IDs, IDs that are not numbers, and atoms
/// whose number differs from the ID. Bonds name atoms by residue and atom
/// name, not by ID, so they do not depend on the serials. The element is `_atom_site.type_symbol`, or else it is read from the
/// atom name with the rules for PDB files. Atoms with unknown elements are
/// left out, with their bonds.
/// With `settings.residue_numbering` = `ResidueNumbering::Sequential`, the
/// residue sequence numbers are
/// numbered from 1 in file order through the model instead: a new residue
/// starts at a row whose residue instance (`label_asym_id`, `label_seq_id` or
/// else `auth_seq_id`, and `pdbx_PDB_ins_code`) differs from that of the 
/// previous row; a message reports residues whose number changes.
///
/// Bonds are those of the file:
/// `_chem_comp_bond` rows apply to every residue instance of their
/// component (`label_asym_id`, `label_seq_id` or else `auth_seq_id`, and
/// `pdbx_PDB_ins_code`); rows with atoms that an instance does not have are
/// skipped for that instance, and atoms with different alternate locations
/// are not bonded.
/// `_struct_conn` rows with covalent `conn_type_id` (`COVALENT_CONNECTIONS`)
/// are bonds between the named atoms, with their symmetry codes; a row that
/// names an atom the model does not have is an error.
///
/// The cell (`_cell`) has the convention of PDB files; if the file gives
/// `_atom_sites.fract_transf_matrix`, it must match.
/// Without an operator loop, the symmetry operators come from the space
/// group symbol (`cif::space_group_operators()`), and bonds with codes of
/// other operators than the first are left out.
pub fn read_mmcif(block: &DataBlock, filename: &str, model_idx: usize,
    settings: ReaderSettings)
  -> Result<RawStructure,CluEError>
{
  let cell_edges = read_cell(block, filename)?;

  // Symmetry operators, with their IDs, or from the space group symbol.
  let (listed_operators, operator_ids) = read_operators(block, filename)?;
  let SpaceGroupOperators{space_group, operators, from_symbol, message}
    = space_group_operators(block, filename, listed_operators, &cell_edges)?;
  if let Some(message) = message{
    clue_println!("{}", message);
  }

  let atoms = read_atoms(block, filename, model_idx, settings)?;

  // Bonds.
  let identity = identity_code(&operators);
  let mut bonds = Vec::<RawBond>::new();
  for (idx0, idx1) in chem_comp_bonds(block, filename, &atoms)?{
    bonds.push(RawBond{i: idx0, j: idx1, code_i: identity, code_j: identity});
  }
  bonds.extend(struct_conn_bonds(block, filename, &atoms, &operators,
        &operator_ids)?);
  if from_symbol{
    bonds = remove_bonds_to_other_operators(bonds, filename);
  }

  report_residues_without_bonds(&atoms, &bonds, filename);

  Ok(RawStructure{
    filename: filename.to_string(),
    particles: atoms.particles,
    site_symmetry: Vec::new(),
    bonds,
    cell_edges,
    space_group,
    operators,
    operators_from_symbol: from_symbol,
    cell_frame_error: None,
  })
}
//------------------------------------------------------------------------------
// This function reads the unit cell, or returns no cell edges if `_cell` is
// missing or is the placeholder cell of structures without a unit cell.
// It errs if `_atom_sites.fract_transf_matrix` does not match the cell,
// since the coordinates would then be in another frame than the cell.
fn read_cell(block: &DataBlock, filename: &str)
  -> Result<Vec::<Vector3D>,CluEError>
{
  let tags = ["_cell.length_a", "_cell.length_b", "_cell.length_c",
    "_cell.angle_alpha", "_cell.angle_beta", "_cell.angle_gamma"];
  let mut parameters = [0.0;6];
  for (parameter, tag) in parameters.iter_mut().zip(tags.iter()){
    let Some(column) = optional_column(block, &[tag], filename)? else{
      return Ok(Vec::new());
    };
    if column.column.len() != 1 || column.column.get(0)
      .is_none_or(|value| value.is_null())
    {
      return Ok(Vec::new());
    }
    *parameter = column_number(&column, 0, filename)?;
  }
  let [a, b, c, alpha, beta, gamma] = parameters;
  let cell_edges = cell_edges_from_parameters(a, b, c, alpha, beta, gamma);

  // The orthogonalization of the file: f = M r + v, with r in angstroms.
  let Some(reciprocal) = reciprocal_vectors(&cell_edges) else{
    return Ok(cell_edges);
  };
  let mut largest = 0.0_f64;
  let mut largest_difference = 0.0_f64;
  for (ii, g) in reciprocal.iter().enumerate(){
    for (jj, g_ij) in g.elements.iter().enumerate(){
      let tag = format!("_atom_sites.fract_transf_matrix[{}][{}]", ii+1, jj+1);
      let Some(m) = single_value(block, &tag, filename)?
        .and_then(|value| value.as_f64())
      else{
        return Ok(cell_edges);
      };
      largest = largest.max(m.abs());
      largest_difference = largest_difference
        .max((m - g_ij*ANGSTROM).abs());
    }
  }
  let mut shifted = false;
  for ii in 1..=3{
    let tag = format!("_atom_sites.fract_transf_vector[{}]", ii);
    shifted |= single_value(block, &tag, filename)?
      .and_then(|value| value.as_f64()).is_some_and(|v| v != 0.0);
  }
  if shifted || largest_difference > FRACT_TRANSF_TOLERANCE*largest{
    return Err(CluEError::CifCellConventionMismatch(filename.to_string()));
  }

  Ok(cell_edges)
}
//------------------------------------------------------------------------------
// `MmcifAtoms` holds the atoms of the selected model: their particles, the
// alternate locations and indices of the atoms with each residue and 
// `label_atom_id` (`None` for atoms that were left out), and the residue
// instances with their component and atoms.
struct MmcifAtoms{
  particles: Vec::<Particle>,
  atoms_by_name: AtomsByName,
  residues: Vec::<ResidueInstance>,
}
//------------------------------------------------------------------------------
// `ResidueKey` identifies a residue instance: `label_asym_id`, the sequence
// number (`label_seq_id`, or `auth_seq_id` if that is `.`), and the
// insertion code; missing values are empty.
type ResidueKey = (String,String,String);
// `AtomsByName` lists, for each residue and `label_atom_id`, the alternate
// locations and particle indices of the atom (`None` for atoms left out).
type AtomsByName
  = HashMap::<(ResidueKey,String),Vec::<(String,Option<usize>)>>;
// `AtomKey` identifies an atom: its residue, `label_atom_id`, and its
// alternate location (`label_alt_id`, empty if `.` or `?`).
type AtomKey = (ResidueKey,String,String);
//------------------------------------------------------------------------------
// `ResidueInstance` is a residue instance with its component
// (`label_comp_id`) and its atoms: name, alternate location, and index
// (`None` for atoms that were left out).
struct ResidueInstance{
  component: String,
  atoms: Vec::<(String,String,Option<usize>)>,
}
//------------------------------------------------------------------------------
// This function reads the atoms of model `model_idx`.
fn read_atoms(block: &DataBlock, filename: &str, model_idx: usize,
    settings: ReaderSettings)
  -> Result<MmcifAtoms,CluEError>
{
  let sequential_serials 
    = settings.serial_numbering == SerialNumbering::Sequential;
  let column = |tags: &[&'static str]| optional_column(block, tags, filename);
  let x = required_column(block, &["_atom_site.Cartn_x"], filename)?;
  let y = required_column(block, &["_atom_site.Cartn_y"], filename)?;
  let z = required_column(block, &["_atom_site.Cartn_z"], filename)?;
  let ids = column(&["_atom_site.id"])?;
  let type_symbols = column(&["_atom_site.type_symbol"])?;
  let names = column(&["_atom_site.auth_atom_id", "_atom_site.label_atom_id"])?;
  let residues = column(&["_atom_site.auth_comp_id",
    "_atom_site.label_comp_id"])?;
  let sequence_numbers = column(&["_atom_site.auth_seq_id",
    "_atom_site.label_seq_id"])?;
  let chains = column(&["_atom_site.auth_asym_id", "_atom_site.label_asym_id"])?;
  let models = column(&["_atom_site.pdbx_PDB_model_num"])?;
  // Items that identify atoms for bonds.
  // Bonds and duplicate atoms are found by atom name, so a block without
  // atom names cannot be read.
  let label_names = Some(required_column(block, &["_atom_site.label_atom_id",
    "_atom_site.auth_atom_id"], filename)?);
  let label_components = column(&["_atom_site.label_comp_id",
    "_atom_site.auth_comp_id"])?;
  let label_asym = column(&["_atom_site.label_asym_id",
    "_atom_site.auth_asym_id"])?;
  let label_seq = column(&["_atom_site.label_seq_id"])?;
  let auth_seq = column(&["_atom_site.auth_seq_id"])?;
  let insertion_codes = column(&["_atom_site.pdbx_PDB_ins_code"])?;
  let alternates = column(&["_atom_site.label_alt_id"])?;

  let optional = [&ids, &type_symbols, &names, &residues, &sequence_numbers,
    &chains, &models, &label_names, &label_components, &label_asym,
    &label_seq, &auth_seq, &insertion_codes, &alternates];
  let mut in_loop = vec![&y, &z];
  in_loop.extend(optional.iter().filter_map(|column| column.as_ref()));
  check_same_loop(&x, &in_loop, "_atom_site", filename)?;
  let n_rows = x.column.len();
  let text = |column: &Option<TaggedColumn>, row: usize| -> Option<String>{
    column.as_ref().and_then(|c| c.text(row)).map(|s| s.to_string())
  };

  // Models, in the order of first appearance.
  let mut model_numbers = Vec::<String>::new();
  let model_of_row = (0..n_rows).map(|row| {
    let number = text(&models, row).unwrap_or_default();
    match model_numbers.iter().position(|m| *m == number){
      Some(idx) => idx,
      None => { model_numbers.push(number); model_numbers.len() - 1 },
    }
  }).collect::<Vec::<usize>>();
  let n_models = usize::max(model_numbers.len(), 1);
  if model_idx >= n_models{
    return Err(CluEError::CifModelNotFound(filename.to_string(), model_idx,
          n_models));
  }
  let rows = (0..n_rows).filter(|&row| model_of_row[row] == model_idx)
    .collect::<Vec::<usize>>();

  // Residue instances, and their sizes for elements read from names.
  let residue_key = |row: usize| -> ResidueKey{
    let sequence = text(&label_seq, row).or_else(|| text(&auth_seq, row))
      .unwrap_or_default();
    (text(&label_asym, row).unwrap_or_default(), sequence,
     text(&insertion_codes, row).unwrap_or_default())
  };
  let mut residue_sizes = HashMap::<ResidueKey,usize>::new();
  for &row in rows.iter(){
    *residue_sizes.entry(residue_key(row)).or_insert(0) += 1;
  }

  // Residue numbers in file order, for each row of the model: a new residue
  // starts where the residue key changes. Rows with unknown elements take
  // part too.
  let sequential_numbers = match settings.residue_numbering{
    ResidueNumbering::File => None,
    ResidueNumbering::Sequential => {
      let mut numbers = Vec::<u32>::with_capacity(rows.len());
      let mut renumbering = ResidueRenumbering::default();
      let mut previous_key: Option<ResidueKey> = None;
      let mut number = 0;
      for &row in rows.iter(){
        let key = residue_key(row);
        if previous_key.as_ref() != Some(&key){
          number += 1;
          let written = text(&sequence_numbers, row).unwrap_or_default();
          let written = written.trim();
          renumbering.add(RenumberedResidue{
              name: text(&residues, row).unwrap_or_default(),
              chain_id: text(&chains, row).unwrap_or_default(),
              written_number: format!("{}{}", written, 
                text(&insertion_codes, row).unwrap_or_default()),
              sequential_number: number},
            written.parse::<u32>().ok());
          previous_key = Some(key);
        }
        numbers.push(number);
      }
      if let Some(message) = renumbering.message(filename){
        clue_println!("{}", message);
      }
      Some(numbers)
    },
  };

  // Serials: `_atom_site.id`, or row numbers if an ID is not a number or
  // with `SerialNumbering::Sequential`.
  let file_serials = rows.iter()
    .map(|&row| text(&ids, row).and_then(|id| id.trim().parse::<u32>().ok()))
    .collect::<Vec::<Option<u32>>>();
  let serials = match file_serials.iter().copied()
    .collect::<Option<Vec::<u32>>>()
  {
    Some(serials) if !sequential_serials => serials,
    _ if sequential_serials => {
      let mut renumbering = SerialRenumbering::new("_atom_site rows",
          "_atom_site.id");
      for (row_idx, (&row, &file_serial)) in rows.iter()
        .zip(file_serials.iter()).enumerate()
      {
        renumbering.add(&text(&ids, row).unwrap_or_default(), file_serial,
            row_idx as u32 + 1);
      }
      for message in [renumbering.repeated_message(filename),
        renumbering.renumbering_message(filename)].into_iter().flatten()
      {
        clue_println!("{}", message);
      }
      (1..=rows.len() as u32).collect::<Vec::<u32>>()
    },
    _ => {
      clue_println!("Some atoms of \"{}\" have an _atom_site.id that is not \
a number, so the atoms are numbered from 1 in file order.", filename);
      (1..=rows.len() as u32).collect::<Vec::<u32>>()
    },
  };

  let mut particles = Vec::<Particle>::with_capacity(rows.len());
  let mut atom_index = HashMap::<AtomKey,Option<usize>>::new();
  let mut residue_instances = Vec::<ResidueInstance>::new();
  let mut residue_positions = HashMap::<ResidueKey,usize>::new();
  let mut used_serials = HashMap::<u32,()>::new();
  let mut unknown_elements = BTreeMap::<String,usize>::new();
  let mut elements_from_names = BTreeMap::<String,usize>::new();
  let mut hydrogen_symbol_counts = [0,0];
  let mut n_alternates = 0;

  for (row_idx, (&row, &serial)) in rows.iter().zip(serials.iter())
    .enumerate()
  {
    let name = text(&names, row);
    let key = residue_key(row);
    let label_name = text(&label_names, row).unwrap_or_default();
    let alternate = text(&alternates, row).unwrap_or_default();
    if !alternate.is_empty(){
      n_alternates += 1;
    }
    let position = *residue_positions.entry(key.clone()).or_insert_with(|| {
      residue_instances.push(ResidueInstance{
        component: text(&label_components, row).unwrap_or_default(),
        atoms: Vec::new()});
      residue_instances.len() - 1
    });

    // Element.
    let (symbol, from_name) = match text(&type_symbols, row){
      Some(symbol) => (Some(capitalize_element_symbol(symbol.trim())), false),
      None => {
        let single = residue_sizes.get(&key) == Some(&1);
        let (symbol, _other) = element_symbol_from_atom_name(
            name.as_deref().unwrap_or_default(), single, false);
        (symbol, true)
      },
    };
    let element = symbol.as_deref().map(Element::from);
    let Some(Ok(element)) = element else{
      let symbol = symbol.or_else(|| name.clone()).unwrap_or_default();
      *unknown_elements.entry(symbol).or_insert(0) += 1;
      atom_index.insert((key, label_name.clone(), alternate.clone()), None);
      residue_instances[position].atoms.push((label_name, alternate, None));
      continue;
    };
    match symbol.as_deref(){
      Some("D") => hydrogen_symbol_counts[0] += 1,
      Some("T") => hydrogen_symbol_counts[1] += 1,
      _ => (),
    }
    if from_name{
      *elements_from_names.entry(element.to_string()).or_insert(0) += 1;
    }

    let mut xyz = [0.0;3];
    for (x_i, column) in xyz.iter_mut().zip([&x, &y, &z]){
      *x_i = column_number(column, row, filename)?;
    }

    if !sequential_serials && used_serials.insert(serial, ()).is_some(){
      return Err(CluEError::DuplicateSerial(filename.to_string(), serial));
    }
    let mut particle = Particle::new(element, xyz[0]*ANGSTROM,
        xyz[1]*ANGSTROM, xyz[2]*ANGSTROM);
    particle.serial = Some(serial);
    particle.name = name;
    particle.residue = text(&residues, row);
    particle.residue_sequence_number = match &sequential_numbers{
      Some(numbers) => numbers.get(row_idx).copied(),
      None => text(&sequence_numbers, row)
        .and_then(|s| s.trim().parse::<u32>().ok()),
    };
    particle.chain_id = text(&chains, row);
    if !alternate.is_empty(){
      particle.alt_loc = Some(alternate.clone());
    }

    let idx = particles.len();
    let atom_key = (key, label_name.clone(), alternate.clone());
    if atom_index.insert(atom_key, Some(idx)).is_some(){
      return Err(CluEError::CifSyntax(filename.to_string(), x.line(row),
            format!("the atom \"{}\" is listed twice in its residue",
              label_name)));
    }
    residue_instances[position].atoms.push((label_name, alternate,
          Some(idx)));
    particles.push(particle);
  }

  for (symbol, n) in unknown_elements.iter(){
    clue_println!("Could not parse {} instances of element \"{}\".", n,
        symbol);
  }
  if !elements_from_names.is_empty(){
    let counts = elements_from_names.iter()
      .map(|(element, n)| format!("{} {}", n, element))
      .collect::<Vec::<String>>().join(", ");
    clue_println!("Element symbols of \"{}\" were taken from the atom names, \
since _atom_site.type_symbol does not give them: {}.", filename, counts);
  }
  if n_alternates > 0{
    clue_println!("{} atoms of \"{}\" have an alternate location \
(_atom_site.label_alt_id); all alternate locations are read.", n_alternates,
        filename);
  }
  report_hydrogen_symbols(hydrogen_symbol_counts);

  let mut atoms_by_name = AtomsByName::new();
  for ((residue, name, alternate), idx) in atom_index.into_iter(){
    atoms_by_name.entry((residue, name)).or_default().push((alternate, idx));
  }

  Ok(MmcifAtoms{particles, atoms_by_name, residues: residue_instances})
}
//------------------------------------------------------------------------------
// This function returns the bonds of `_chem_comp_bond` in every residue
// instance of their components, as pairs of particle indices.
fn chem_comp_bonds(block: &DataBlock, filename: &str, atoms: &MmcifAtoms)
  -> Result<Vec::<(usize,usize)>,CluEError>
{
  let (Some(components), Some(atoms_1), Some(atoms_2)) = (
      optional_column(block, &["_chem_comp_bond.comp_id"], filename)?,
      optional_column(block, &["_chem_comp_bond.atom_id_1"], filename)?,
      optional_column(block, &["_chem_comp_bond.atom_id_2"], filename)?)
  else{
    return Ok(Vec::new());
  };
  check_same_loop(&components, &[&atoms_1, &atoms_2], "_chem_comp_bond",
      filename)?;

  let mut bonds_of = HashMap::<&str,Vec::<(&str,&str)>>::new();
  for row in 0..components.column.len(){
    if let (Some(component), Some(atom_1), Some(atom_2)) = (
        components.text(row), atoms_1.text(row), atoms_2.text(row))
    {
      bonds_of.entry(component).or_default().push((atom_1, atom_2));
    }
  }

  let mut bonds = Vec::<(usize,usize)>::new();
  for residue in atoms.residues.iter(){
    let Some(component_bonds) = bonds_of.get(residue.component.as_str())
    else{
      continue;
    };
    for (atom_1, atom_2) in component_bonds.iter(){
      for (name_1, alternate_1, idx_1) in residue.atoms.iter(){
        if name_1 != atom_1{ continue; }
        for (name_2, alternate_2, idx_2) in residue.atoms.iter(){
          if name_2 != atom_2{ continue; }
          let same_alternate = alternate_1 == alternate_2
            || alternate_1.is_empty() || alternate_2.is_empty();
          if let (true, Some(idx_1), Some(idx_2))
            = (same_alternate, idx_1, idx_2)
          {
            bonds.push((*idx_1, *idx_2));
          }
        }
      }
    }
  }
  Ok(bonds)
}
//------------------------------------------------------------------------------
// This function returns the bonds of `_struct_conn` rows with covalent
// `conn_type_id`.
fn struct_conn_bonds(block: &DataBlock, filename: &str, atoms: &MmcifAtoms,
    operators: &[crate::structure::symmetry::SymmetryOperation],
    operator_ids: &Option<Vec::<String>>) -> Result<Vec::<RawBond>,CluEError>
{
  let Some(types) = optional_column(block, &["_struct_conn.conn_type_id"],
      filename)?
  else{
    return Ok(Vec::new());
  };
  let partner_columns = |n: usize| {
    let tag = |name: &str| -> &'static str{
      // The data names of partner `n`.
      match (name, n){
        ("asym", 1) => "_struct_conn.ptnr1_label_asym_id",
        ("asym", _) => "_struct_conn.ptnr2_label_asym_id",
        ("seq", 1) => "_struct_conn.ptnr1_label_seq_id",
        ("seq", _) => "_struct_conn.ptnr2_label_seq_id",
        ("auth_seq", 1) => "_struct_conn.ptnr1_auth_seq_id",
        ("auth_seq", _) => "_struct_conn.ptnr2_auth_seq_id",
        ("ins", 1) => "_struct_conn.pdbx_ptnr1_PDB_ins_code",
        ("ins", _) => "_struct_conn.pdbx_ptnr2_PDB_ins_code",
        ("atom", 1) => "_struct_conn.ptnr1_label_atom_id",
        ("atom", _) => "_struct_conn.ptnr2_label_atom_id",
        ("alt", 1) => "_struct_conn.pdbx_ptnr1_label_alt_id",
        ("alt", _) => "_struct_conn.pdbx_ptnr2_label_alt_id",
        ("symmetry", 1) => "_struct_conn.ptnr1_symmetry",
        _ => "_struct_conn.ptnr2_symmetry",
      }
    };
    ["asym", "seq", "auth_seq", "ins", "atom", "alt", "symmetry"].iter()
      .map(|name| optional_column(block, &[tag(name)], filename))
      .collect::<Result<Vec::<Option<TaggedColumn>>,CluEError>>()
  };
  let partners = [partner_columns(1)?, partner_columns(2)?];
  let in_loop = partners.iter().flatten().flatten()
    .collect::<Vec::<&TaggedColumn>>();
  check_same_loop(&types, &in_loop, "_struct_conn", filename)?;

  let identity = identity_code(operators);
  let mut bonds = Vec::<RawBond>::new();
  'rows: for row in 0..types.column.len(){
    let is_covalent = types.text(row).is_some_and(|t|
        COVALENT_CONNECTIONS.contains(&t.trim().to_lowercase().as_str()));
    if !is_covalent{
      continue;
    }

    // The atoms of each partner, with their alternate locations: the
    // named alternate location, or every alternate location of the atom if
    // the row names none.
    let mut ends = [Vec::<(String,usize)>::new(), Vec::new()];
    let mut codes = [identity;2];
    for (end, columns) in partners.iter().enumerate(){
      let text = |idx: usize| columns[idx].as_ref().and_then(|c| c.text(row))
        .unwrap_or_default().to_string();
      let sequence = columns[1].as_ref().and_then(|c| c.text(row))
        .or_else(|| columns[2].as_ref().and_then(|c| c.text(row)))
        .unwrap_or_default().to_string();
      let (residue, name, alternate) = ((text(0), sequence, text(3)), text(4),
          text(5));
      let candidates = atoms.atoms_by_name.get(&(residue.clone(), name.clone()))
        .map(|list| list.iter()
            .filter(|(alt, _)| alternate.is_empty() || *alt == alternate)
            .collect::<Vec::<&(String,Option<usize>)>>())
        .unwrap_or_default();
      if candidates.is_empty(){
        return Err(CluEError::CifUnknownBondAtom(filename.to_string(),
              types.line(row), format!("{} {} {}{}", residue.0, residue.1, 
                name, if alternate.is_empty(){ String::new() }
                else{ format!(" (alternate location {})", alternate) })));
      }
      // Atoms that were left out are not bonded.
      ends[end] = candidates.iter()
        .filter_map(|(alt, idx)| idx.map(|idx| (alt.clone(), idx)))
        .collect();
      if ends[end].is_empty(){
        continue 'rows;
      }
      if let Some(code) = columns[6].as_ref().and_then(|c| c.text(row)){
        codes[end] = read_code(code, filename, operators, operator_ids)?;
      }
    }
    // Atoms with different alternate locations are not bonded.
    for (alt_i, i) in ends[0].iter(){
      for (alt_j, j) in ends[1].iter(){
        if alt_i == alt_j || alt_i.is_empty() || alt_j.is_empty(){
          bonds.push(RawBond{i: *i, j: *j, code_i: codes[0], 
            code_j: codes[1]});
        }
      }
    }
  }
  Ok(bonds)
}
//------------------------------------------------------------------------------
// This function prints the components of residue instances that have no
// bonds, with their numbers of instances, since methyl groups and
// `bonded_to` filters need bonds.
fn report_residues_without_bonds(atoms: &MmcifAtoms, bonds: &[RawBond],
    filename: &str)
{
  let mut bonded = vec![false; atoms.particles.len()];
  for bond in bonds.iter(){
    bonded[bond.i] = true;
    bonded[bond.j] = true;
  }
  let mut counts = BTreeMap::<&str,usize>::new();
  for residue in atoms.residues.iter(){
    let indices = residue.atoms.iter().filter_map(|(_, _, idx)| *idx)
      .collect::<Vec::<usize>>();
    // Residues of one atom, such as ions, need no bonds.
    if indices.len() > 1 && indices.iter().all(|&idx| !bonded[idx]){
      *counts.entry(residue.component.as_str()).or_insert(0) += 1;
    }
  }
  if !counts.is_empty(){
    let list = counts.iter().map(|(component, n)| format!("{} {}", n,
          component)).collect::<Vec::<String>>().join(", ");
    clue_print!("Residues of \"{}\" without bonds in _chem_comp_bond or \
_struct_conn: {}. Methyl groups are not found and bonded_to filters do not \
select atoms in them.\n", filename, list);
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[cfg(test)]
mod tests{
  use super::*;
  use crate::structure::Structure;
  use crate::structure::cif::{atom_block, parse_cif};
  use crate::structure::cif::syntax::Document;
  use crate::structure::pdb::{parse_pdb, read_pdb};
  use crate::structure::raw_structure::site_tolerance;
  use crate::structure::symmetry::SymmetryCode;
  //----------------------------------------------------------------------------
  // This function reads the mmCIF text `text` as the file "test.cif".
  fn read_text(text: &str, model_idx: usize) -> Result<RawStructure,CluEError>{
    let document = Document::parse(text, "test.cif")?;
    let block = atom_block(&document, "test.cif")?;
    assert!(is_mmcif(block));
    read_mmcif(block, "test.cif", model_idx, ReaderSettings::default())
  }
  //----------------------------------------------------------------------------
  // This function returns an mmCIF file with the atom rows `atoms` (one 
  // model) and the other text `other`.
  fn mmcif(atoms: &str, other: &str) -> String{
    format!("data_test\nloop_\n_atom_site.id\n_atom_site.type_symbol\n\
_atom_site.label_atom_id\n_atom_site.label_alt_id\n_atom_site.label_comp_id\n\
_atom_site.label_asym_id\n_atom_site.label_seq_id\n_atom_site.Cartn_x\n\
_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.auth_seq_id\n\
_atom_site.auth_asym_id\n{}{}\n", atoms, other)
  }
  // Two residues of ALA-like components, ALA 1 in chain A and ALA 2.
  const ATOMS: &str = "\
1 N N . ALA A 1 0.0 0.0 0.0 11 X\n\
2 C CA . ALA A 1 1.5 0.0 0.0 11 X\n\
3 C CB . ALA A 1 1.5 1.5 0.0 11 X\n\
4 N N . ALA A 2 3.0 0.0 0.0 12 X\n\
5 C CA . ALA A 2 4.5 0.0 0.0 12 X\n\
6 O O . HOH B . 9.0 9.0 9.0 13 Y\n";
  //----------------------------------------------------------------------------
  // This function returns the sorted list of bonds of `raw_structure` as
  // pairs of serials.
  fn bond_serials(raw_structure: &RawStructure) -> Vec::<(u32,u32)>{
    let serial = |idx: usize| raw_structure.particles[idx].serial.unwrap();
    let mut bonds = raw_structure.bonds.iter()
      .map(|b| (u32::min(serial(b.i), serial(b.j)), 
            u32::max(serial(b.i), serial(b.j))))
      .collect::<Vec::<(u32,u32)>>();
    bonds.sort();
    bonds
  }
  //----------------------------------------------------------------------------
  // This function asserts that `structure` and `expected` have the same 
  // particles, field by field, and the same bonds, cell, and space group.
  fn assert_same_structure(structure: &Structure, expected: &Structure){
    assert_eq!(structure.bath_particles.len(), expected.bath_particles.len());
    for (p, q) in structure.bath_particles.iter()
      .zip(expected.bath_particles.iter())
    {
      assert_eq!(p.element, q.element);
      assert_eq!(p.isotope, q.isotope);
      assert_eq!(p.coordinates.elements, q.coordinates.elements);
      assert_eq!(p.active, q.active);
      assert_eq!(p.serial, q.serial);
      assert_eq!(p.name, q.name);
      assert_eq!(p.residue, q.residue);
      assert_eq!(p.residue_sequence_number, q.residue_sequence_number);
      assert_eq!(p.chain_id, q.chain_id, "{:?}", p.serial);
    }
    assert_eq!(structure.connections.len(), expected.connections.len());
    for idx in 0..structure.connections.len(){
      assert_eq!(structure.connections.get_neighbors(idx), 
          expected.connections.get_neighbors(idx), "{}", idx);
    }
    assert_eq!(structure.cell_offsets, expected.cell_offsets);
    assert_eq!(structure.space_group, expected.space_group);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_mmcif_sequential_residue_numbers(){
    // Rows 6 and 7 are one residue instance (label_asym_id B, auth_seq_id 
    // 13, since label_seq_id is "."); row 8 is another.
    let atoms = format!("{}{}", ATOMS, "\
7 O O2 . HOH B . 9.0 9.0 12.0 13 Y\n\
8 O O . HOH B . 9.0 12.0 9.0 14 Y\n");
    let text = mmcif(&atoms, "");
    let document = Document::parse(&text, "test.cif").unwrap();
    let block = atom_block(&document, "test.cif").unwrap();
    let numbers = |residue_numbering: ResidueNumbering| 
      read_mmcif(block, "test.cif", 0, ReaderSettings{residue_numbering,
        ..ReaderSettings::default()}).unwrap()
      .particles.iter().map(|p| p.residue_sequence_number.unwrap())
      .collect::<Vec::<u32>>();
    assert_eq!(numbers(ResidueNumbering::File), 
        vec![11, 11, 11, 12, 12, 13, 13, 14]);
    assert_eq!(numbers(ResidueNumbering::Sequential), 
        vec![1, 1, 1, 2, 2, 3, 3, 4]);
  }
  //----------------------------------------------------------------------------
  // The mmCIF copies of the PDB files give the same residue numbers in file
  // order as the PDB files.
  #[test]
  fn test_mmcif_sequential_residue_numbers_equal_pdb(){
    for (pdb, cif) in [("assets/TEMPO.pdb", "assets/TEMPO.cif"),
      ("assets/1omp_K26R1_0.003228966616048703.pdb",
       "assets/1omp_K26R1_0.003228966616048703.cif")]
    {
      let sequential_residues = ReaderSettings{
        residue_numbering: ResidueNumbering::Sequential,
        ..ReaderSettings::default()};
      let numbers = |structure: Structure| structure.bath_particles.iter()
        .map(|p| p.residue_sequence_number).collect::<Vec::<Option<u32>>>();
      let expected = read_pdb(pdb, 0, sequential_residues).unwrap()
        .into_structure(site_tolerance(None)).unwrap();
      let structure = parse_cif(cif, 0, site_tolerance(None),
          sequential_residues).unwrap();
      assert_eq!(numbers(structure), numbers(expected), "{}", cif);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_mmcif_files_equal_pdb_files(){
    // The mmCIF files were written from the PDB files, with every CONECT 
    // bond in _chem_comp_bond or _struct_conn.
    for (pdb, cif) in [("assets/TEMPO.pdb", "assets/TEMPO.cif"),
      ("assets/1omp_K26R1_0.003228966616048703.pdb",
       "assets/1omp_K26R1_0.003228966616048703.cif")]
    {
      let expected = parse_pdb(pdb, 0).unwrap();
      let structure = parse_cif(cif, 0, site_tolerance(None),
          ReaderSettings::default()).unwrap();
      assert_same_structure(&structure, &expected);
    }

    // Independent checks of the TEMPO file: 29 atoms, 29 bonds, the cell
    // of CRYST1, a blank chain ID, and C1 at (37.700, 36.150, 37.340).
    let structure = parse_cif("assets/TEMPO.cif", 0, site_tolerance(None),
        ReaderSettings::default())
      .unwrap();
    assert_eq!(structure.bath_particles.len(), 29);
    let n_bonds = (0..29).filter_map(|idx| 
        structure.connections.get_neighbors(idx))
      .map(|neighbors| neighbors.len()).sum::<usize>()/2;
    assert_eq!(n_bonds, 29);
    assert_eq!(structure.cell_offsets[0].elements, [72.5676*ANGSTROM, 0.0, 
        0.0]);
    let c1 = &structure.bath_particles[0];
    assert_eq!(c1.coordinates.elements, 
        [37.700*ANGSTROM, 36.150*ANGSTROM, 37.340*ANGSTROM]);
    assert_eq!(c1.chain_id.as_deref(), Some(" "));
    assert_eq!((c1.name.as_deref(), c1.residue.as_deref(), 
          c1.residue_sequence_number), (Some("C1"), Some("TEM"), Some(1)));
    // N (28) is bonded to C1, C7, and O.
    assert_eq!(structure.connections.get_neighbors(27).unwrap(), 
        &vec![0, 18, 28]);
  }
  //----------------------------------------------------------------------------
  // With structure.serials = "sequential", the rows of the model are 
  // numbered from 1 in file order, also a row that is left out, and IDs may
  // repeat or not be numbers; with "file", a repeated ID is an error.
  #[test]
  fn test_mmcif_sequential_serials(){
    let sequential = ReaderSettings{
      serial_numbering: SerialNumbering::Sequential,
      ..ReaderSettings::default()};
    let read = |atoms: &str, settings: ReaderSettings| {
      let text = mmcif(atoms, "");
      let document = Document::parse(&text, "test.cif").unwrap();
      let block = atom_block(&document, "test.cif").unwrap();
      read_mmcif(block, "test.cif", 0, settings).map(|raw| raw.particles
          .iter().map(|p| p.serial.unwrap()).collect::<Vec::<u32>>())
    };
    // The IDs of the file are 1-6 in file order.
    assert_eq!(read(ATOMS, sequential), Ok(vec![1, 2, 3, 4, 5, 6]));

    // ID 2 repeated, the third row left out (unknown element), and an ID 
    // that is not a number.
    let atoms = ATOMS.replace("3 C CB", "2 Qq CB").replace("5 C CA", "x C CA");
    assert_eq!(read(&atoms, sequential), Ok(vec![1, 2, 4, 5, 6]));
    let atoms = ATOMS.replace("3 C CB", "2 C CB");
    assert_eq!(read(&atoms, sequential), Ok(vec![1, 2, 3, 4, 5, 6]));
    assert_eq!(read(&atoms, ReaderSettings::default()),
        Err(CluEError::DuplicateSerial("test.cif".to_string(), 2)));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_particle_fields(){
    let raw_structure = read_text(&mmcif(ATOMS, ""), 0).unwrap();
    assert_eq!(raw_structure.particles.len(), 6);
    let p = &raw_structure.particles[1];
    // auth_seq_id and auth_asym_id are used; without auth_atom_id and 
    // auth_comp_id, label_atom_id and label_comp_id are.
    assert_eq!((p.serial, p.name.as_deref(), p.residue.as_deref(),
          p.residue_sequence_number, p.chain_id.as_deref(), p.element),
        (Some(2), Some("CA"), Some("ALA"), Some(11), Some("X"), 
         Element::Carbon));
    assert_eq!(p.coordinates.elements, [1.5*ANGSTROM, 0.0, 0.0]);
    assert!(raw_structure.cell_edges.is_empty());
    assert!(raw_structure.operators.is_empty());
    assert!(raw_structure.bonds.is_empty());

    // Elements from atom names, and IDs that are not numbers.
    let atoms = ATOMS.replace("1 N N", "a ? N").replace("2 C CA", "b ? CA")
      .replace(" N . ALA A 2", " NZ . ALA A 2");
    let raw_structure = read_text(&mmcif(&atoms, ""), 0).unwrap();
    let serials = raw_structure.particles.iter().map(|p| p.serial.unwrap())
      .collect::<Vec::<u32>>();
    assert_eq!(serials, [1, 2, 3, 4, 5, 6]);
    assert_eq!(raw_structure.particles[0].element, Element::Nitrogen);
    assert_eq!(raw_structure.particles[1].element, Element::Carbon);

    // Unknown elements are left out, and a serial used twice is an error.
    let atoms = ATOMS.replace("3 C CB", "3 Qq CB");
    let raw_structure = read_text(&mmcif(&atoms, ""), 0).unwrap();
    assert_eq!(raw_structure.particles.len(), 5);
    let atoms = ATOMS.replace("3 C CB", "2 C CB");
    assert_eq!(read_text(&mmcif(&atoms, ""), 0).unwrap_err(),
        CluEError::DuplicateSerial("test.cif".to_string(), 2));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_models(){
    let text = "data_test\nloop_\n_atom_site.id\n_atom_site.type_symbol\n\
_atom_site.label_atom_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n\
_atom_site.Cartn_z\n_atom_site.pdbx_PDB_model_num\n\
1 C C1 0 0 0 3\n2 C C2 1 0 0 3\n1 C C1 0 0 1 7\n2 C C2 1 0 1 7\n";
    let first = read_text(text, 0).unwrap();
    let second = read_text(text, 1).unwrap();
    assert_eq!(first.particles.len(), 2);
    assert_eq!(second.particles.len(), 2);
    assert_eq!(first.particles[0].coordinates.z(), 0.0);
    assert_eq!(second.particles[0].coordinates.z(), ANGSTROM);
    assert_eq!(read_text(text, 2).unwrap_err(),
        CluEError::CifModelNotFound("test.cif".to_string(), 2, 2));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_chem_comp_bonds(){
    // N-CA and CA-CB in every ALA; ALA 2 has no CB, so that bond is
    // skipped there. OXT is not in the model.
    let other = "loop_\n_chem_comp_bond.comp_id\n_chem_comp_bond.atom_id_1\n\
_chem_comp_bond.atom_id_2\nALA N CA\nALA CA CB\nALA C OXT\n";
    let raw_structure = read_text(&mmcif(ATOMS, other), 0).unwrap();
    assert_eq!(bond_serials(&raw_structure), [(1,2), (2,3), (4,5)]);

    // Alternate locations A and B of CB are bonded to CA, but not to each
    // other's partners.
    let atoms = ATOMS.replace("3 C CB . ALA A 1 1.5 1.5", 
        "3 C CB A ALA A 1 1.5 1.5")
      .replace("4 N N . ALA A 2", "7 C CB B ALA A 1 1.5 1.5 0.5 11 X\n\
8 C CG A ALA A 1 1.5 3.0 0.0 11 X\n4 N N . ALA A 2");
    let other = "loop_\n_chem_comp_bond.comp_id\n_chem_comp_bond.atom_id_1\n\
_chem_comp_bond.atom_id_2\nALA CA CB\nALA CB CG\n";
    let raw_structure = read_text(&mmcif(&atoms, other), 0).unwrap();
    assert_eq!(bond_serials(&raw_structure), [(2,3), (2,7), (3,8)]);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_struct_conn_bonds(){
    let conn = |rows: &str| format!("loop_\n_struct_conn.id\n\
_struct_conn.conn_type_id\n_struct_conn.ptnr1_label_asym_id\n\
_struct_conn.ptnr1_label_seq_id\n_struct_conn.ptnr1_auth_seq_id\n\
_struct_conn.ptnr1_label_atom_id\n_struct_conn.ptnr1_symmetry\n\
_struct_conn.ptnr2_label_asym_id\n_struct_conn.ptnr2_label_seq_id\n\
_struct_conn.ptnr2_auth_seq_id\n_struct_conn.ptnr2_label_atom_id\n\
_struct_conn.ptnr2_symmetry\n{}", rows);

    // A peptide bond, a hydrogen bond (skipped), and a metal bond to the 
    // water, whose label_seq_id is "." and is found by auth_seq_id.
    let rows = "c1 covale A 1 11 CA 1_555 A 2 12 N 1_555\n\
h1 hydrog A 1 11 N 1_555 A 2 12 N 1_555\n\
m1 metalc A 2 12 CA 1_555 B . 13 O 1_556\n";
    let raw_structure = read_text(&mmcif(ATOMS, &conn(rows)), 0).unwrap();
    assert_eq!(bond_serials(&raw_structure), [(2,4), (5,6)]);
    assert_eq!(raw_structure.bonds[1].code_j, 
        SymmetryCode{operator: 0, translation: [0,0,1]});

    // A partner that is not in the model.
    let rows = "c1 disulf A 1 11 SG 1_555 A 2 12 N 1_555\n";
    assert_eq!(read_text(&mmcif(ATOMS, &conn(rows)), 0).unwrap_err(),
        CluEError::CifUnknownBondAtom("test.cif".to_string(), 34, 
          "A 1 SG".to_string()));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_struct_conn_alternate_locations(){
    // CB has alternate locations A (3) and B (7); a row that names no
    // alternate location bonds every alternate location, and a row that 
    // names one bonds that one.
    let atoms = ATOMS.replace("3 C CB . ALA A 1 1.5 1.5",
        "3 C CB A ALA A 1 1.5 1.5")
      .replace("4 N N . ALA A 2", "7 C CB B ALA A 1 1.5 1.5 0.5 11 X\n\
4 N N . ALA A 2");
    let conn = |alt: &str| format!("loop_\n_struct_conn.id\n\
_struct_conn.conn_type_id\n_struct_conn.ptnr1_label_asym_id\n\
_struct_conn.ptnr1_label_seq_id\n_struct_conn.ptnr1_label_atom_id\n\
_struct_conn.pdbx_ptnr1_label_alt_id\n_struct_conn.ptnr2_label_asym_id\n\
_struct_conn.ptnr2_label_seq_id\n_struct_conn.ptnr2_label_atom_id\n\
_struct_conn.pdbx_ptnr2_label_alt_id\n\
c1 covale A 1 CB {} A 2 N ?\n", alt);
    let raw_structure = read_text(&mmcif(&atoms, &conn("?")), 0).unwrap();
    assert_eq!(bond_serials(&raw_structure), [(3,4), (4,7)]);
    // The alternate locations are those of the particles.
    let alt_loc = |serial: u32| raw_structure.particles.iter()
      .find(|p| p.serial == Some(serial)).unwrap().alt_loc.clone();
    assert_eq!(alt_loc(3), Some("A".to_string()));
    assert_eq!(alt_loc(7), Some("B".to_string()));
    assert_eq!(alt_loc(4), None);
    let raw_structure = read_text(&mmcif(&atoms, &conn("B")), 0).unwrap();
    assert_eq!(bond_serials(&raw_structure), [(4,7)]);
    assert!(matches!(read_text(&mmcif(&atoms, &conn("C")), 0),
        Err(CluEError::CifUnknownBondAtom(..))));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_auth_and_label_names(){
    // The particle has the auth_* names, as in a PDB file of the entry, and 
    // bonds use the label_* names.
    let text = "data_test\nloop_\n_atom_site.id\n_atom_site.type_symbol\n\
_atom_site.label_atom_id\n_atom_site.auth_atom_id\n\
_atom_site.label_comp_id\n_atom_site.auth_comp_id\n\
_atom_site.label_asym_id\n_atom_site.auth_asym_id\n\
_atom_site.label_seq_id\n_atom_site.auth_seq_id\n\
_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n\
1 C C1 CX1 LIG LGX A Z 1 101 0 0 0\n2 O O1 OX1 LIG LGX A Z 1 101 1.2 0 0\n\
loop_\n_chem_comp_bond.comp_id\n_chem_comp_bond.atom_id_1\n\
_chem_comp_bond.atom_id_2\nLIG C1 O1\nLGX CX1 OX1\n";
    let raw_structure = read_text(text, 0).unwrap();
    let p = &raw_structure.particles[0];
    assert_eq!((p.name.as_deref(), p.residue.as_deref(), p.chain_id.as_deref(),
          p.residue_sequence_number), (Some("CX1"), Some("LGX"), Some("Z"), 
          Some(101)));
    // Only the LIG row applies: the bond is found once.
    assert_eq!(bond_serials(&raw_structure), [(1,2)]);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_symmetry_in_mmcif(){
    // P 1 1 2 in a cubic 10 angstrom cell; S2 is bonded to the image of S1
    // under "-x,-y,z" in the cell at (1,1,0): S1 at (0.2, 0.2, 0.2) and 
    // S2 at (0.85, 0.85, 0.2), so the image of S2 is at (0.15, 0.15, 0.2),
    // 0.5 sqrt(2) angstroms from S1.
    let text = "data_test\n_cell.length_a 10\n_cell.length_b 10\n\
_cell.length_c 10\n_cell.angle_alpha 90\n_cell.angle_beta 90\n\
_cell.angle_gamma 90\nloop_\n_space_group_symop.id\n\
_space_group_symop.operation_xyz\n1 x,y,z\n2 -x,-y,z\n\
loop_\n_atom_site.id\n_atom_site.type_symbol\n_atom_site.label_atom_id\n\
_atom_site.label_asym_id\n_atom_site.label_seq_id\n\
_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n\
1 S S1 A 1 2.0 2.0 2.0\n2 S S2 B 1 8.5 8.5 2.0\n\
loop_\n_struct_conn.id\n_struct_conn.conn_type_id\n\
_struct_conn.ptnr1_label_asym_id\n_struct_conn.ptnr1_label_seq_id\n\
_struct_conn.ptnr1_label_atom_id\n_struct_conn.ptnr1_symmetry\n\
_struct_conn.ptnr2_label_asym_id\n_struct_conn.ptnr2_label_seq_id\n\
_struct_conn.ptnr2_label_atom_id\n_struct_conn.ptnr2_symmetry\n\
d1 disulf A 1 S1 1_555 B 1 S2 2_665\n";
    let raw_structure = read_text(text, 0).unwrap();
    assert_eq!(raw_structure.operators.len(), 2);
    assert_eq!(raw_structure.bonds[0].code_j, 
        SymmetryCode{operator: 1, translation: [1,1,0]});

    let structure = raw_structure.into_structure(site_tolerance(None))
      .unwrap();
    assert_eq!(structure.bath_particles.len(), 4);
    assert_eq!(structure.space_group, Some("P 1".to_string()));
    let mut n_bonds = 0;
    for idx0 in 0..4{
      for &idx1 in structure.connections.get_neighbors(idx0).unwrap().iter(){
        if idx1 < idx0{ continue; }
        n_bonds += 1;
        let d = (&structure.bath_particles[idx1].coordinates 
          - &structure.bath_particles[idx0].coordinates).elements
          .map(|x| { let f = x/(10.0*ANGSTROM); (f - f.round())*10.0 });
        let length = (d[0]*d[0] + d[1]*d[1] + d[2]*d[2]).sqrt();
        assert!((length - 0.5*2.0_f64.sqrt()).abs() < 1e-12, "{}", length);
      }
    }
    assert_eq!(n_bonds, 2);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_cell(){
    let cell = "_cell.length_a 10\n_cell.length_b 20\n_cell.length_c 30\n\
_cell.angle_alpha 90\n_cell.angle_beta 90\n_cell.angle_gamma 90\n\
_symmetry.space_group_name_H-M 'P 21 21 21'\n";
    let raw_structure = read_text(&mmcif(ATOMS, cell), 0).unwrap();
    // c is along z, up to 30 cos(90 degrees) = 1.8e-15 angstroms in 
    // floating point.
    let c = &raw_structure.cell_edges[2];
    assert!(c.x().abs() < 1e-14*ANGSTROM && c.y().abs() < 1e-14*ANGSTROM);
    assert_eq!(c.z(), 30.0*ANGSTROM);
    assert_eq!(raw_structure.space_group, Some("P 21 21 21".to_string()));

    // The orthogonalization matrix of the file must match the cell.
    let matrix = |m11: &str| format!("{}_atom_sites.fract_transf_matrix[1][1] {}\n\
_atom_sites.fract_transf_matrix[1][2] 0.0\n\
_atom_sites.fract_transf_matrix[1][3] 0.0\n\
_atom_sites.fract_transf_matrix[2][1] 0.0\n\
_atom_sites.fract_transf_matrix[2][2] 0.050000\n\
_atom_sites.fract_transf_matrix[2][3] 0.0\n\
_atom_sites.fract_transf_matrix[3][1] 0.0\n\
_atom_sites.fract_transf_matrix[3][2] 0.0\n\
_atom_sites.fract_transf_matrix[3][3] 0.033333\n", cell, m11);
    assert!(read_text(&mmcif(ATOMS, &matrix("0.100000")), 0).is_ok());
    assert_eq!(read_text(&mmcif(ATOMS, &matrix("0.050000")), 0).unwrap_err(),
        CluEError::CifCellConventionMismatch("test.cif".to_string()));

    // The placeholder cell of entries without a crystal is no cell.
    let placeholder = cell.replace("10\n", "1\n").replace("20\n", "1\n")
      .replace("30\n", "1\n");
    let raw_structure = read_text(&mmcif(ATOMS, &placeholder), 0).unwrap();
    assert!(raw_structure.cell_edges.is_empty());
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
