//! Reading of Crystallographic Information Files (CIF), the format of
//! PDBx/mmCIF and core (small-molecule) CIF files.
//! `syntax` reads a CIF file into data blocks of data items and loops.
//! `core_cif` reads the structure of a core CIF data block, and `mmcif`
//! that of a PDBx/mmCIF data block.
pub mod syntax;
pub mod core_cif;
pub mod mmcif;

use crate::clue_println;
use crate::clue_errors::CluEError;
use crate::space_3d::Vector3D;
use crate::structure::{ReaderSettings, Structure};
use crate::structure::infer_bonds::{count_with_noun, singular_or_plural};
use crate::structure::cif::syntax::{Column, DataBlock, Document, Value,
  read_cif_text};
use crate::structure::pdb::{describe_match, same_operators};
use crate::structure::raw_structure::{RawBond, RawStructure};
use crate::structure::reciprocal_vectors;
use crate::structure::space_group::{SpaceGroupMatch, operators_from_hall,
  operators_from_symbol};
use crate::structure::symmetry::{SymmetryCode, SymmetryOperation};

// Data names that show that a data block has atoms, in core CIF and in
// mmCIF spellings.
const ATOM_SITE_TAGS: [&str;6] = ["_atom_site_fract_x", "_atom_site.fract_x",
  "_atom_site_cartn_x", "_atom_site.cartn_x", "_atom_site_label",
  "_atom_site.id"];
// Symmetry operators, their IDs, and the space group, in the spellings of
// core CIF and mmCIF.
const OPERATOR: [&str;4] = ["_space_group_symop_operation_xyz",
  "_space_group_symop.operation_xyz", "_symmetry_equiv_pos_as_xyz",
  "_symmetry_equiv.pos_as_xyz"];
const OPERATOR_ID: [&str;4] = ["_space_group_symop_id",
  "_space_group_symop.id", "_symmetry_equiv_pos_site_id",
  "_symmetry_equiv.id"];
const SPACE_GROUP: [&str;4] = ["_space_group_name_H-M_alt",
  "_space_group.name_H-M_alt", "_symmetry_space_group_name_H-M",
  "_symmetry.space_group_name_H-M"];
const SPACE_GROUP_HALL: [&str;4] = ["_space_group_name_Hall",
  "_space_group.name_Hall", "_symmetry_space_group_name_Hall",
  "_symmetry.space_group_name_Hall"];
const SPACE_GROUP_NUMBER: [&str;4] = ["_space_group_IT_number",
  "_space_group.IT_number", "_symmetry_Int_Tables_number",
  "_symmetry.Int_Tables_number"];

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// This function reads the structure of model `model_idx` (0 for the first)
/// from the CIF file `filename`: a PDBx/mmCIF file if the data block with
/// atoms has Cartesian coordinates (`_atom_site.Cartn_x`), and a core CIF
/// file if it has fractional coordinates (`_atom_site_fract_x`).
/// Symmetry operators, listed in the file or generated from its space group
/// symbol (`space_group_operators()`), are applied with
/// `RawStructure::into_structure()`, with the site tolerance `site_tolerance` (meters).
/// The residue sequence numbers and the serials of mmCIF files follow 
/// `settings` (see `mmcif::read_mmcif()`); core CIF files have no residue
/// numbers and number their atoms in file order.
pub fn parse_cif(filename: &str, model_idx: usize, site_tolerance: f64,
    settings: ReaderSettings)
  -> Result<Structure,CluEError>
{
  let text = read_cif_text(filename)?;
  let document = Document::parse(&text, filename)?;
  let block = atom_block(&document, filename)?;
  let raw_structure = read_block(block, filename, model_idx, settings)?;
  raw_structure.into_structure(site_tolerance)
}
//------------------------------------------------------------------------------
// This function reads the structure of the data block `block` into a
// `RawStructure`, as described in `parse_cif()`.
// mmCIF is tested first, since an mmCIF block may also have fractional
// coordinates; a block is mmCIF only if it has an item that core CIF does
// not have (`mmcif::is_mmcif()`), since DDLm core CIF files may have
// Cartesian coordinates named `_atom_site.Cartn_x` next to fractional ones.
fn read_block(block: &DataBlock, filename: &str, model_idx: usize,
    settings: ReaderSettings)
  -> Result<RawStructure,CluEError>
{
  if mmcif::is_mmcif(block){
    mmcif::read_mmcif(block, filename, model_idx, settings)
  }else if core_cif::is_core_cif(block){
    core_cif::read_core_cif(block, filename, model_idx)
  }else if block.contains("_atom_site.cartn_x"){
    // Cartesian coordinates without atom names, or core CIF without
    // fractional coordinates.
    Err(CluEError::CifMissingItem(filename.to_string(),
          block.name().to_string(), "_atom_site.label_atom_id (mmCIF) or \
_atom_site.fract_x (core CIF)".to_string()))
  }else{
    Err(CluEError::CifMissingItem(filename.to_string(),
          block.name().to_string(),
          "_atom_site.Cartn_x or _atom_site_fract_x".to_string()))
  }
}
//------------------------------------------------------------------------------
/// This function returns the data block of `document` that has atoms
/// (`_atom_site` items).
/// It errs if no data block or several data blocks have atoms;
/// `filename` is used in the messages.
pub fn atom_block<'d,'a>(document: &'d Document<'a>, filename: &str)
  -> Result<&'d DataBlock<'a>,CluEError>
{
  let blocks = document.blocks().iter()
    .filter(|block| block.find_tag(&ATOM_SITE_TAGS).is_some())
    .collect::<Vec::<&DataBlock>>();
  match blocks.len(){
    0 => Err(CluEError::CifNoAtomBlock(filename.to_string())),
    1 => Ok(blocks[0]),
    _ => Err(CluEError::CifMultipleAtomBlocks(filename.to_string(),
          blocks.iter().map(|block| block.name().to_string()).collect())),
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
// Helpers for the readers of `core_cif` and `mmcif`.
//------------------------------------------------------------------------------
// This function reads the symmetry operators and their IDs;
// IDs are `None` if the file does not give them.
pub(crate) fn read_operators(block: &DataBlock, filename: &str)
  -> Result<(Vec::<SymmetryOperation>, Option<Vec::<String>>),CluEError>
{
  let Some(operators) = optional_column(block, &OPERATOR, filename)? else{
    return Ok((Vec::new(), None));
  };
  let mut list = Vec::<SymmetryOperation>::with_capacity(
      operators.column.len());
  for (row, value) in operators.column.iter().enumerate(){
    let Some(text) = value.as_str() else{
      return Err(CluEError::CifSyntax(filename.to_string(),
            operators.column.line(row).unwrap_or(0),
            format!("{} has no value", operators.tag)));
    };
    list.push(SymmetryOperation::parse(text)?);
  }

  // IDs are only used if they are in the loop of the operators.
  let ids = optional_column(block, &OPERATOR_ID, filename)?
    .filter(|ids| ids.column.len() == operators.column.len()
        && match (block.loop_of(ids.tag), block.loop_of(operators.tag)){
          (Some(loop_ids), Some(loop_ops)) => std::ptr::eq(loop_ids, loop_ops),
          _ => false,
        })
    .map(|ids| ids.column.iter()
        .map(|value| value.as_str().unwrap_or_default().trim().to_string())
        .collect::<Vec::<String>>());

  Ok((list, ids))
}
//------------------------------------------------------------------------------
// `SpaceGroupOperators` are the space group and symmetry operators of a
// data block, as `space_group_operators()` chooses them: `space_group` is
// the space group to keep in the `RawStructure`, `operators` the symmetry
// operators, `from_symbol` is `true` if they were generated from a space
// group symbol (`RawStructure::operators_from_symbol`), and `message` says
// where they came from, if that is to be reported.
#[derive(Debug,Clone,PartialEq)]
pub(crate) struct SpaceGroupOperators{
  pub(crate) space_group: Option<String>,
  pub(crate) operators: Vec::<SymmetryOperation>,
  pub(crate) from_symbol: bool,
  pub(crate) message: Option<String>,
}
//------------------------------------------------------------------------------
// This function returns the space group and the symmetry operators of the
// data block `block` of the file `filename`, given the operators
// `listed_operators` of its operator loop (`read_operators()`) and its unit
// cell `cell_edges` (empty without a cell).
// The space group is the Hermann-Mauguin symbol (`SPACE_GROUP`), or the
// Hall symbol (`SPACE_GROUP_HALL`) if the block gives no Hermann-Mauguin
// symbol.
// - A block with an operator loop uses its operators, as before; the
//   symbols and the number are not read.
// - Otherwise, the Hall symbol, which fixes the setting and the origin, gives
//   the operators (`space_group::operators_from_hall()`); without it, the
//   Hermann-Mauguin symbol does (`space_group::operators_from_symbol()`).
//   If the block also gives the Hermann-Mauguin symbol next to the Hall
//   symbol and its operators differ, a message says so; the Hall symbol is
//   used. The space group number (`SPACE_GROUP_NUMBER`), if given, must be
//   that of the symbol used (`SpaceGroupNumberMismatch`).
//   A symbol that is unknown, does not fix the origin, or does not fit the
//   cell is an error.
// - P 1 (as either symbol), or no symbol, gives no operators. A number
//   other than 1 without a symbol gives no operators either, since it does
//   not fix the setting; the space group is then kept as "No. <number>",
//   so that replicating the cell is an error (`SpaceGroupNotP1`), and a
//   message says so.
// - Without a unit cell, a symbol other than P 1 gives no operators, and a
//   message says so; the space group is kept.
// The rules are those of PDB files without REMARK 290 SMTRY records
// (`pdb::choose_operators()`).
pub(crate) fn space_group_operators(block: &DataBlock, filename: &str,
    listed_operators: Vec::<SymmetryOperation>, cell_edges: &[Vector3D])
  -> Result<SpaceGroupOperators,CluEError>
{
  let hermann_mauguin = single_text(block, &SPACE_GROUP, filename)?;
  let hall = single_text(block, &SPACE_GROUP_HALL, filename)?;
  let space_group = hermann_mauguin.clone().or_else(|| hall.clone());

  let none = |space_group: Option<String>, message: Option<String>|
    Ok(SpaceGroupOperators{space_group, operators: Vec::new(),
      from_symbol: false, message});

  if !listed_operators.is_empty(){
    return Ok(SpaceGroupOperators{space_group, operators: listed_operators,
      from_symbol: false, message: None});
  }

  let number = read_space_group_number(block, filename)?;
  let is_p1 = |symbol: &str| matches!(symbol.split_whitespace()
      .collect::<String>().to_uppercase().as_str(), "P1");
  let (tag, symbol) = match (&hall, &hermann_mauguin){
    (Some(hall), _) => ("Hall symbol", hall.as_str()),
    (None, Some(symbol)) => ("space group", symbol.as_str()),
    (None, None) => {
      return match number{
        Some((n, _)) if n != 1 => none(Some(format!("No. {}", n)),
            Some(format!("\"{}\" gives the space group number {} but no \
symbol and no symmetry operators, so the structure was not expanded.", 
              filename, n))),
        _ => none(None, None),
      };
    },
  };
  if is_p1(symbol){
    return none(space_group, None);
  }
  if reciprocal_vectors(cell_edges).is_none(){
    return none(space_group, Some(format!("\"{}\" has the {} \"{}\" \
but no unit cell, so the structure was not expanded with the operators of \
the space group.", filename, tag, symbol)));
  }

  let found = if hall.is_some(){
    operators_from_hall(symbol, cell_edges, filename)?
  }else{
    operators_from_symbol(symbol, cell_edges, filename)?
  };
  if let (Some((given, number_tag)), Some(number)) = (number, found.number){
    if given != number as u32{
      return Err(CluEError::SpaceGroupNumberMismatch(filename.to_string(),
            number_tag.to_string(), given, symbol.to_string(), number));
    }
  }

  let mut message = format!("\"{}\" lists no symmetry operators; its {} \
\"{}\" ({}) gave {} symmetry operators.", filename, tag, symbol,
      describe_match(&found), found.operators.len());
  if let (Some(_), Some(hermann_mauguin)) = (&hall, &hermann_mauguin){
    if let Ok(other) = operators_from_symbol(hermann_mauguin, cell_edges,
        filename)
    {
      if !same_operators(&found.operators, &other.operators){
        message.push_str(&format!(" The operators of its Hermann-Mauguin \
symbol \"{}\" ({}) differ; those of the Hall symbol are used.",
            hermann_mauguin, describe_match(&other)));
      }
    }
  }
  let SpaceGroupMatch{operators, ..} = found;
  Ok(SpaceGroupOperators{space_group, operators, from_symbol: true,
    message: Some(message)})
}
//------------------------------------------------------------------------------
// This function returns the text of the data item with a spelling in
// `aliases`, trimmed, or `None` if the block does not have it, if it has
// several values, or if it is `?`, `.`, or blank.
fn single_text(block: &DataBlock, aliases: &[&'static str], filename: &str)
  -> Result<Option<String>,CluEError>
{
  let Some(tag) = block.find_tag(aliases) else{
    return Ok(None);
  };
  Ok(single_value(block, tag, filename)?
    .and_then(|value| value.as_str())
    .map(|text| text.trim().to_string())
    .filter(|text| !text.is_empty()))
}
//------------------------------------------------------------------------------
// This function returns the space group number of the block
// (`SPACE_GROUP_NUMBER`) with the data name it was found under, or `None`
// if the block does not give it.
// It errs if the value is not a whole number, or is not 1 to 230.
fn read_space_group_number(block: &DataBlock, filename: &str)
  -> Result<Option<(u32,&'static str)>,CluEError>
{
  let Some(tag) = block.find_tag(&SPACE_GROUP_NUMBER) else{
    return Ok(None);
  };
  let Some(value) = single_value(block, tag, filename)? else{
    return Ok(None);
  };
  if value.is_null(){
    return Ok(None);
  }
  let text = value_text(value);
  let Ok(number) = text.trim().parse::<u32>() else{
    return Err(CluEError::CifValueNotANumber(filename.to_string(),
          tag.to_string(), block.column(tag).and_then(|c| c.line(0))
          .unwrap_or(0), text));
  };
  if !(1..=230).contains(&number){
    return Err(CluEError::UnknownSpaceGroupNumber(filename.to_string(),
          number));
  }
  Ok(Some((number, tag)))
}
//------------------------------------------------------------------------------
// This function removes the bonds of `bonds` with a symmetry code that
// names an operator other than the first, for operators generated from a
// space group symbol (`space_group_operators()`), and prints how many it
// removed. Symmetry codes number the operators of the file's operator loop;
// a file without one does not fix their order, and the order of the
// generated operators is that of the table of settings. The first
// generated operator is the identity, so codes "1" and "1_klm" keep their
// meaning.
pub(crate) fn remove_bonds_to_other_operators(bonds: Vec::<RawBond>,
    filename: &str) -> Vec::<RawBond>
{
  let n_bonds = bonds.len();
  let kept = bonds.into_iter()
    .filter(|bond| bond.code_i.operator == 0 && bond.code_j.operator == 0)
    .collect::<Vec::<RawBond>>();
  if kept.len() < n_bonds{
    let n_removed = n_bonds - kept.len();
    clue_println!("{} of \"{}\" {} a symmetry code with an operator other \
than 1, but the file lists no symmetry operators that the codes number; {} \
not added (structure.infer_bonds can infer bonds).",
        count_with_noun(n_removed, "bond", "bonds"), filename,
        singular_or_plural(n_removed, "has", "have"),
        singular_or_plural(n_removed, "it was", "they were"));
  }
  kept
}
//------------------------------------------------------------------------------
// This function reads the symmetry code `text`, whose number n is an
// operator ID if `operator_ids` is given, and the operator number from 1
// otherwise.
pub(crate) fn read_code(text: &str, filename: &str,
    operators: &[SymmetryOperation], operator_ids: &Option<Vec::<String>>)
  -> Result<SymmetryCode,CluEError>
{
  let mut code = SymmetryCode::parse(text)?;
  if let Some(ids) = operator_ids{
    let number = (code.operator + 1).to_string();
    match ids.iter().position(|id| *id == number){
      Some(idx) => code.operator = idx,
      None => return Err(CluEError::SymmetryCodeUnknownOperator(
            filename.to_string(), text.trim().to_string(), operators.len())),
    }
  }
  Ok(code)
}
//------------------------------------------------------------------------------
// This function returns the code of the identity operator in `operators`
// without translation; the code of the first operator if there is no
// identity or no operator.
pub(crate) fn identity_code(operators: &[SymmetryOperation]) -> SymmetryCode{
  SymmetryCode{
    operator: operators.iter().position(|op| op.is_identity()).unwrap_or(0),
    translation: [0;3],
  }
}
//------------------------------------------------------------------------------
// `TaggedColumn` is a column with the data name it was found under.
pub(crate) struct TaggedColumn<'b,'a>{
  pub(crate) tag: &'static str,
  pub(crate) column: Column<'b,'a>,
}
//------------------------------------------------------------------------------
impl TaggedColumn<'_,'_>{
  // This function returns the text of row `row`, or `None` if the value is
  // `?` or `.` or the row does not exist.
  pub(crate) fn text(&self, row: usize) -> Option<&str>{
    self.column.get(row).and_then(|value| value.as_str())
  }
  //----------------------------------------------------------------------------
  // This function returns the line of row `row`, or 0.
  pub(crate) fn line(&self, row: usize) -> usize{
    self.column.line(row).unwrap_or(0)
  }
  //----------------------------------------------------------------------------
}
//------------------------------------------------------------------------------
// This function returns the column of the first spelling in `aliases`
// that the block has, or `None`.
// It errs if a value of the column is a CIF 2.0 list or table, since the
// items that CluE reads have single values.
pub(crate) fn optional_column<'b,'a>(block: &'b DataBlock<'a>,
    aliases: &[&'static str], filename: &str)
  -> Result<Option<TaggedColumn<'b,'a>>,CluEError>
{
  let Some(tag) = block.find_tag(aliases) else{
    return Ok(None);
  };
  let Some(column) = block.column(tag) else{
    return Ok(None);
  };
  if let Some(row) = column.iter().position(|value| value.is_compound()){
    return Err(CluEError::CifUnexpectedValueType(filename.to_string(),
          tag.to_string(), column.line(row).unwrap_or(0)));
  }
  Ok(Some(TaggedColumn{tag, column}))
}
//------------------------------------------------------------------------------
// This function returns the single value of the data item `tag`, or `None`
// if the block does not have it or it has several values.
// It errs if the value is a CIF 2.0 list or table.
pub(crate) fn single_value<'b,'a>(block: &'b DataBlock<'a>, tag: &str,
    filename: &str) -> Result<Option<&'b Value<'a>>,CluEError>
{
  match block.value(tag){
    Some(value) if value.is_compound() => Err(
        CluEError::CifUnexpectedValueType(filename.to_string(), 
          tag.to_string(), block.column(tag).and_then(|c| c.line(0))
          .unwrap_or(0))),
    other => Ok(other),
  }
}
//------------------------------------------------------------------------------
// This function returns the column of the first spelling in `aliases`
// that the block has, or errs if it has none.
pub(crate) fn required_column<'b,'a>(block: &'b DataBlock<'a>,
    aliases: &[&'static str], filename: &str)
  -> Result<TaggedColumn<'b,'a>,CluEError>
{
  optional_column(block, aliases, filename)?.ok_or_else(|| 
      CluEError::CifMissingItem(filename.to_string(), 
        block.name().to_string(), aliases[0].to_string()))
}
//------------------------------------------------------------------------------
// This function errs if a column of `columns` does not have as many values
// as `first`, since the items of one category must be in one loop.
pub(crate) fn check_same_loop(first: &TaggedColumn,
    columns: &[&TaggedColumn], category: &str, filename: &str)
  -> Result<(),CluEError>
{
  let n_rows = first.column.len();
  for column in columns.iter(){
    if column.column.len() != n_rows{
      return Err(CluEError::CifSyntax(filename.to_string(), column.line(0),
            format!("{} has {} values, but {} has {}; the {} items must be \
in one loop", column.tag, column.column.len(), first.tag, n_rows, category)));
    }
  }
  Ok(())
}
//------------------------------------------------------------------------------
// This function returns the number in row `row` of `column`, without its
// standard uncertainty.
pub(crate) fn column_number(column: &TaggedColumn, row: usize,
    filename: &str) -> Result<f64,CluEError>
{
  let value = column.column.get(row).unwrap_or(&Value::Unknown);
  value.as_f64().ok_or_else(|| CluEError::CifValueNotANumber(
        filename.to_string(), column.tag.to_string(), column.line(row),
        value_text(value)))
}
//------------------------------------------------------------------------------
// This function returns the number of the data item with a spelling in
// `aliases`, which must have one value.
pub(crate) fn single_number(block: &DataBlock, aliases: &[&'static str],
    filename: &str) -> Result<f64,CluEError>
{
  let column = required_column(block, aliases, filename)?;
  if column.column.len() != 1{
    return Err(CluEError::CifSyntax(filename.to_string(), column.line(0),
          format!("{} has {} values, but it must have one", column.tag,
            column.column.len())));
  }
  column_number(&column, 0, filename)
}
//------------------------------------------------------------------------------
// This function returns `value` as it is written in the file, without
// quotes; lists and tables are written in CIF 2.0 form.
pub(crate) fn value_text(value: &Value) -> String{
  match value{
    Value::Text(text, _) => text.to_string(),
    Value::Unknown => "?".to_string(),
    Value::Inapplicable => ".".to_string(),
    Value::List(values) => format!("[{}]", values.iter().map(value_text)
        .collect::<Vec::<String>>().join(" ")),
    Value::Table(entries) => format!("{{{}}}", entries.iter()
        .map(|(key, value)| format!("'{}':{}", key, value_text(value)))
        .collect::<Vec::<String>>().join(" ")),
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[cfg(test)]
mod tests{
  use super::*;
  use crate::physical_constants::ANGSTROM;
  use crate::structure::cif::mmcif::MMCIF_ONLY_ATOM_SITE_TAGS;
  use crate::structure::cell::cell_edges_from_parameters;
  use crate::structure::raw_structure::DEFAULT_SITE_TOLERANCE;
  //----------------------------------------------------------------------------
  // This function reads the data block with atoms of `cif`.
  fn read_text(cif: &str) -> Result<RawStructure,CluEError>{
    let document = Document::parse(cif, "test.cif")?;
    let block = atom_block(&document, "test.cif")?;
    read_block(block, "test.cif", 0, ReaderSettings::default())
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_ddlm_core_file_with_cartesian_coordinates(){
    // A CIF 2.0 core file with dotted names, in which the Cartesian
    // coordinates are given next to the fractional ones, is core CIF.
    let cif = "#\\#CIF_2.0\ndata_core\n\
_cell.length_a 10\n_cell.length_b 10\n_cell.length_c 10\n\
_cell.angle_alpha 90\n_cell.angle_beta 90\n_cell.angle_gamma 90\n\
loop_\n_atom_site.label\n_atom_site.type_symbol\n\
_atom_site.fract_x\n_atom_site.fract_y\n_atom_site.fract_z\n\
_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n\
C1 C 0.1 0.1 0.1 1.0 1.0 1.0\n\
C2 C 0.25 0.1 0.1 2.5 1.0 1.0\n\
loop_\n_geom_bond.atom_site_label_1\n_geom_bond.atom_site_label_2\n\
C1 C2\n";
    let document = Document::parse(cif, "test.cif").unwrap();
    let block = atom_block(&document, "test.cif").unwrap();
    assert!(!mmcif::is_mmcif(block));
    assert!(core_cif::is_core_cif(block));

    let raw_structure = read_text(cif).unwrap();
    assert_eq!(raw_structure.particles.len(), 2);
    assert_eq!(raw_structure.particles[1].name.as_deref(), Some("C2"));
    assert!((raw_structure.particles[1].coordinates.x() - 2.5*ANGSTROM).abs()
        < 1e-9*ANGSTROM);
    // The bond comes from _geom_bond, which the mmCIF reader does not read.
    assert_eq!(raw_structure.bonds.len(), 1);
    assert_eq!((raw_structure.bonds[0].i, raw_structure.bonds[0].j), (0, 1));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_mmcif_detection_and_missing_atom_names(){
    let atoms = |tags: &str, row: &str| format!("data_x\nloop_\n{}\
_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n{}\n", tags, row);

    // Any one of the mmCIF-only items makes the block mmCIF.
    for tag in MMCIF_ONLY_ATOM_SITE_TAGS{
      let cif = atoms(&format!("_atom_site.id\n_atom_site.type_symbol\n{}\n",
            tag), "1 C ATOM 1.0 2.0 3.0");
      let document = Document::parse(&cif, "test.cif").unwrap();
      assert!(mmcif::is_mmcif(&document.blocks()[0]), "{}", tag);
    }

    // mmCIF without atom names: the names are missing, not "listed twice".
    let cif = atoms("_atom_site.group_PDB\n_atom_site.id\n\
_atom_site.type_symbol\n", "ATOM 1 C 1.0 2.0 3.0\nATOM 2 C 2.0 2.0 3.0");
    assert_eq!(read_text(&cif).unwrap_err(), CluEError::CifMissingItem(
          "test.cif".to_string(), "x".to_string(),
          "_atom_site.label_atom_id".to_string()));

    // Cartesian coordinates with neither mmCIF items nor fractional
    // coordinates.
    let cif = atoms("_atom_site.id\n_atom_site.type_symbol\n",
        "1 C 1.0 2.0 3.0");
    assert_eq!(read_text(&cif).unwrap_err(), CluEError::CifMissingItem(
          "test.cif".to_string(), "x".to_string(),
          "_atom_site.label_atom_id (mmCIF) or _atom_site.fract_x (core CIF)"
          .to_string()));
  }
  //----------------------------------------------------------------------------
  // This function writes the operator `op` as "x,y,z" text, with the
  // translations as fractions in twelfths.
  fn xyz(op: &SymmetryOperation) -> String{
    let gcd = |mut a: i64, mut b: i64| { while b != 0 { (a, b) = (b, a % b); }
      a.abs() };
    (0..3).map(|row| {
      let mut text = String::new();
      for (col, letter) in ["x", "y", "z"].iter().enumerate(){
        match op.rotation[row][col]{
          0 => (),
          1 => text.push_str(&format!("+{}", letter)),
          -1 => text.push_str(&format!("-{}", letter)),
          n => text.push_str(&format!("{:+}{}", n, letter)),
        }
      }
      let n = (op.translation[row]*12.0).round() as i64;
      if n != 0{
        let d = gcd(n, 12);
        text.push_str(&format!("{:+}/{}", n/d, 12/d));
      }
      text.trim_start_matches('+').to_string()
    }).collect::<Vec::<String>>().join(",")
  }
  //----------------------------------------------------------------------------
  // A core CIF block of two bonded carbon atoms in a monoclinic cell, with
  // the symmetry items `symmetry` and the bond symmetry codes `code_1` and
  // `code_2` of a second bond.
  fn monoclinic(symmetry: &str, code_1: &str, code_2: &str) -> String{
    format!("data_test\n_cell_length_a 10\n_cell_length_b 12\n\
_cell_length_c 14\n_cell_angle_alpha 90\n_cell_angle_beta 95\n\
_cell_angle_gamma 90\n{}\n\
loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
_atom_site_fract_y\n_atom_site_fract_z\n\
C1 C 0.1 0.2 0.3\nC2 C 0.25 0.2 0.3\n\
loop_\n_geom_bond_atom_site_label_1\n_geom_bond_atom_site_label_2\n\
_geom_bond_site_symmetry_1\n_geom_bond_site_symmetry_2\n\
C1 C2 . .\nC1 C2 {} {}\n", symmetry, code_1, code_2)
  }
  //----------------------------------------------------------------------------
  // This function returns what `space_group_operators()` returns for the
  // data block with atoms of `cif`, given the cell of that block.
  fn chosen(cif: &str, cell_edges: &[Vector3D])
    -> Result<SpaceGroupOperators,CluEError>
  {
    let document = Document::parse(cif, "test.cif")?;
    let block = atom_block(&document, "test.cif")?;
    let (listed, _) = read_operators(block, "test.cif")?;
    space_group_operators(block, "test.cif", listed, cell_edges)
  }
  //----------------------------------------------------------------------------
  // Section 6 of plan_pdb_symmetry.md: the operators of blocks without an
  // operator loop come from the Hall symbol, or else from the
  // Hermann-Mauguin symbol, checked against the space group number.
  #[test]
  fn test_space_group_operators(){
    let cell = cell_edges_from_parameters(10.0, 12.0, 14.0, 90.0, 95.0, 90.0);
    let p21c = operators_from_symbol("P 1 21/c 1", &cell, "test.cif").unwrap()
      .operators;
    let p21n = operators_from_symbol("P 1 21/n 1", &cell, "test.cif").unwrap()
      .operators;
    let loop_text = format!("loop_\n_space_group_symop_operation_xyz\n{}\n",
        p21c.iter().map(|op| format!("'{}'", xyz(op)))
        .collect::<Vec::<String>>().join("\n"));
    let block = |symmetry: &str| monoclinic(symmetry, ".", ".");
    let message = |tag: &str, symbol: &str| Some(format!("\"test.cif\" lists \
no symmetry operators; its {} \"{}\" (No. 14, P 1 21/c 1, Hall symbol \
\"-P 2ybc\") gave 4 symmetry operators.", tag, symbol));

    // An operator loop is used as it is; the symbols are not read.
    let result = chosen(&block(&format!("{}_space_group_name_H-M_alt \
'P 1 21/n 1'\n_space_group_IT_number 13\n", loop_text)), &cell).unwrap();
    assert_eq!(result, SpaceGroupOperators{space_group: Some("P 1 21/n 1"
        .to_string()), operators: p21c.clone(), from_symbol: false,
      message: None});

    // The Hermann-Mauguin symbol, in each spelling, or the Hall symbol.
    for tag in SPACE_GROUP{
      let result = chosen(&block(&format!("{} 'P 21/c'\n", tag)), &cell)
        .unwrap();
      assert_eq!(result, SpaceGroupOperators{space_group: Some("P 21/c"
          .to_string()), operators: p21c.clone(), from_symbol: true,
        message: message("space group", "P 21/c")}, "{}", tag);
    }
    for tag in SPACE_GROUP_HALL{
      let result = chosen(&block(&format!("{} '-P 2ybc'\n", tag)), &cell)
        .unwrap();
      assert_eq!(result, SpaceGroupOperators{space_group: Some("-P 2ybc"
          .to_string()), operators: p21c.clone(), from_symbol: true,
        message: message("Hall symbol", "-P 2ybc")}, "{}", tag);
    }

    // The Hall symbol wins over a Hermann-Mauguin symbol that differs; one
    // that does not fix the origin is not compared.
    let result = chosen(&block("_space_group_name_Hall '-P 2ybc'\n\
_space_group_name_H-M_alt 'P 1 21/n 1'\n"), &cell).unwrap();
    assert_eq!(result.operators, p21c);
    assert_eq!(result.space_group, Some("P 1 21/n 1".to_string()));
    assert_eq!(result.message, Some(format!("{} The operators of its \
Hermann-Mauguin symbol \"P 1 21/n 1\" (No. 14, P 1 21/n 1, Hall symbol \
\"-P 2yn\") differ; those of the Hall symbol are used.",
          message("Hall symbol", "-P 2ybc").unwrap())));
    let result = chosen(&block("_space_group_name_Hall '-P 2yn'\n\
_space_group_name_H-M_alt 'P 21/n'\n"), &cell).unwrap();
    assert_eq!(result.operators, p21n);
    assert!(!result.message.unwrap().contains("differ"));

    // The number must be that of the symbol used.
    for (symmetry, tag) in [
      ("_space_group_name_Hall '-P 2ybc'\n_space_group_IT_number", 
       "_space_group_IT_number"),
      ("_symmetry_space_group_name_H-M 'P 21/c'\n\
_symmetry_Int_Tables_number", "_symmetry_Int_Tables_number"),
    ]{
      assert_eq!(chosen(&block(&format!("{} 14\n", symmetry)), &cell)
          .unwrap().operators, p21c);
      let symbol = if tag == "_space_group_IT_number"{"-P 2ybc"}
        else{"P 21/c"};
      assert_eq!(chosen(&block(&format!("{} 13\n", symmetry)), &cell),
          Err(CluEError::SpaceGroupNumberMismatch("test.cif".to_string(),
              tag.to_string(), 13, symbol.to_string(), 14)));
    }
    assert!(matches!(chosen(&block("_space_group_IT_number 14.5\n"), &cell),
        Err(CluEError::CifValueNotANumber(_, _, _, ref text)) 
        if text == "14.5"));
    assert_eq!(chosen(&block("_space_group_IT_number 231\n"), &cell),
        Err(CluEError::UnknownSpaceGroupNumber("test.cif".to_string(), 231)));

    // A number without a symbol does not fix the setting.
    let result = chosen(&block("_space_group_IT_number 14\n"), &cell)
      .unwrap();
    assert_eq!(result, SpaceGroupOperators{space_group: Some("No. 14"
        .to_string()), operators: vec![], from_symbol: false,
      message: Some("\"test.cif\" gives the space group number 14 but no \
symbol and no symmetry operators, so the structure was not expanded."
        .to_string())});
    for symmetry in ["_space_group_IT_number 1\n", "", "_space_group_IT_number \
?\n_space_group_name_H-M_alt ?\n"]{
      assert_eq!(chosen(&block(symmetry), &cell).unwrap(),
          SpaceGroupOperators{space_group: None, operators: vec![],
            from_symbol: false, message: None}, "{}", symmetry);
    }

    // P 1 gives no operators.
    for symmetry in ["_space_group_name_H-M_alt 'P 1'", 
      "_space_group_name_Hall 'P 1'", "_space_group_name_H-M_alt P1"]
    {
      let result = chosen(&block(symmetry), &cell).unwrap();
      assert!(result.operators.is_empty() && !result.from_symbol 
          && result.message.is_none(), "{}", symmetry);
    }

    // Without a cell, the space group is kept but not used.
    let result = chosen(&block("_space_group_name_H-M_alt 'P 21/c'"), &[])
      .unwrap();
    assert_eq!(result, SpaceGroupOperators{space_group: Some("P 21/c"
        .to_string()), operators: vec![], from_symbol: false,
      message: Some("\"test.cif\" has the space group \"P 21/c\" but no unit \
cell, so the structure was not expanded with the operators of the space \
group.".to_string())});

    // Symbols that cannot be used.
    assert!(matches!(chosen(&block("_space_group_name_H-M_alt 'P 7'"), &cell),
        Err(CluEError::UnknownSpaceGroupSymbol(..))));
    assert!(matches!(chosen(&block("_space_group_name_H-M_alt 'P 4/n'"),
          &cell), Err(CluEError::AmbiguousSpaceGroupSymbol(..))));
    assert!(matches!(chosen(&block("_space_group_name_H-M_alt 'P 4'"), &cell),
        Err(CluEError::SpaceGroupIncompatibleCell(..))));
    assert!(matches!(chosen(&block("_space_group_name_Hall 'P 2 x'"), &cell),
        Err(CluEError::InvalidHallSymbol(..))));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_bond_codes_with_symbol_operators(){
    // With operators from a symbol, bonds with codes of other operators
    // than the first are left out; lattice translations of the identity
    // are kept.
    let cell = cell_edges_from_parameters(10.0, 12.0, 14.0, 90.0, 95.0, 90.0);
    let p21c = operators_from_symbol("P 1 21/c 1", &cell, "test.cif").unwrap()
      .operators;
    let loop_text = format!("loop_\n_space_group_symop_operation_xyz\n{}\n",
        p21c.iter().map(|op| format!("'{}'", xyz(op)))
        .collect::<Vec::<String>>().join("\n"));
    let codes = |cif: &str| read_text(cif).unwrap().bonds.iter()
      .map(|bond| (bond.code_i.to_string(), bond.code_j.to_string()))
      .collect::<Vec::<(String,String)>>();
    let identity = ("1_555".to_string(), "1_555".to_string());

    let symbol = "_space_group_name_H-M_alt 'P 21/c'";
    assert_eq!(codes(&monoclinic(symbol, ".", "2_555")), std::slice::from_ref(&identity));
    assert_eq!(codes(&monoclinic(symbol, "3_555", ".")), std::slice::from_ref(&identity));
    assert_eq!(codes(&monoclinic(symbol, ".", "1_655")),
        [identity.clone(), ("1_555".to_string(), "1_655".to_string())]);
    // With the operator loop, the codes number its operators.
    assert_eq!(codes(&monoclinic(&loop_text, ".", "2_555")),
        [identity.clone(), ("1_555".to_string(), "2_555".to_string())]);
  }
  //----------------------------------------------------------------------------
  // Test 9 of plan_pdb_symmetry.md for mmCIF: a block with only a Hall
  // symbol, or only a Hermann-Mauguin symbol, gives the structure of the
  // block with the operator loop.
  #[test]
  fn test_mmcif_symbol_only_block(){
    let cell = cell_edges_from_parameters(10.0, 20.0, 30.0, 90.0, 90.0, 90.0);
    let operators = operators_from_symbol("P 21 21 21", &cell, "test.cif")
      .unwrap().operators;
    let text = |symmetry: &str| format!("data_test\n_cell.length_a 10\n\
_cell.length_b 20\n_cell.length_c 30\n_cell.angle_alpha 90\n\
_cell.angle_beta 90\n_cell.angle_gamma 90\n{}\nloop_\n_atom_site.group_PDB\n\
_atom_site.id\n_atom_site.type_symbol\n_atom_site.label_atom_id\n\
_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n\
_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n\
HETATM 1 C C1 LIG A 1 1.0 2.0 3.0\nHETATM 2 C C2 LIG A 1 2.5 2.0 3.0\n\
loop_\n_struct_conn.id\n_struct_conn.conn_type_id\n\
_struct_conn.ptnr1_label_asym_id\n_struct_conn.ptnr1_label_comp_id\n\
_struct_conn.ptnr1_label_seq_id\n_struct_conn.ptnr1_label_atom_id\n\
_struct_conn.ptnr1_symmetry\n_struct_conn.ptnr2_label_asym_id\n\
_struct_conn.ptnr2_label_comp_id\n_struct_conn.ptnr2_label_seq_id\n\
_struct_conn.ptnr2_label_atom_id\n_struct_conn.ptnr2_symmetry\n\
covale1 covale A LIG 1 C1 1_555 A LIG 1 C2 1_555\n", symmetry);
    let read = |symmetry: &str| {
      let cif = text(symmetry);
      let document = Document::parse(&cif, "test.cif").unwrap();
      let block = atom_block(&document, "test.cif").unwrap();
      let raw = read_block(block, "test.cif", 0, ReaderSettings::default())
        .unwrap();
      let from_symbol = raw.operators_from_symbol;
      (raw.into_structure(DEFAULT_SITE_TOLERANCE).unwrap(), from_symbol)
    };
    let (expected, from_symbol) = read(&format!("loop_\n\
_space_group_symop.id\n_space_group_symop.operation_xyz\n{}\n",
        operators.iter().enumerate()
        .map(|(idx, op)| format!("{} '{}'", idx + 1, xyz(op)))
        .collect::<Vec::<String>>().join("\n")));
    assert!(!from_symbol);
    assert_eq!(expected.bath_particles.len(), 8);
    assert!(expected.connections.are_connected(6, 7));
    for symmetry in ["_symmetry.space_group_name_H-M 'P 21 21 21'",
      "_space_group.name_Hall 'P 2ac 2ab'"]
    {
      let (structure, from_symbol) = read(symmetry);
      assert!(from_symbol, "{}", symmetry);
      assert_eq!(structure.bath_particles.len(), 8);
      for (p, q) in structure.bath_particles.iter()
        .zip(expected.bath_particles.iter())
      {
        assert_eq!(p.coordinates.elements, q.coordinates.elements);
        assert_eq!((&p.name, p.serial, p.symmetry_image),
            (&q.name, q.serial, q.symmetry_image));
      }
      for idx in 0..8{
        assert_eq!(structure.connections.get_neighbors(idx),
            expected.connections.get_neighbors(idx));
      }
      assert_eq!(structure.space_group, Some("P 1".to_string()));
      assert!(structure.symmetry_expanded);
    }
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
