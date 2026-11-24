//! Reading of Crystallographic Information Files (CIF), the format of
//! PDBx/mmCIF and core (small-molecule) CIF files.
//! `syntax` reads a CIF file into data blocks of data items and loops.
//! `core_cif` reads the structure of a core CIF data block, and `mmcif`
//! that of a PDBx/mmCIF data block.
pub mod syntax;
pub mod core_cif;
pub mod mmcif;

use crate::clue_errors::CluEError;
use crate::structure::Structure;
use crate::structure::cif::syntax::{Column, DataBlock, Document, Value,
  read_cif_text};
use crate::structure::raw_structure::RawStructure;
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
pub(crate) const SPACE_GROUP: [&str;4] = ["_space_group_name_H-M_alt",
  "_space_group.name_H-M_alt", "_symmetry_space_group_name_H-M",
  "_symmetry.space_group_name_H-M"];

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// This function reads the structure of model `model_idx` (0 for the first)
/// from the CIF file `filename`: a PDBx/mmCIF file if the data block with
/// atoms has Cartesian coordinates (`_atom_site.Cartn_x`), and a core CIF
/// file if it has fractional coordinates (`_atom_site_fract_x`).
/// Symmetry operators are applied with `RawStructure::into_structure()`,
/// with the site tolerance `site_tolerance` (meters).
pub fn parse_cif(filename: &str, model_idx: usize, site_tolerance: f64)
  -> Result<Structure,CluEError>
{
  let text = read_cif_text(filename)?;
  let document = Document::parse(&text, filename)?;
  let block = atom_block(&document, filename)?;
  let raw_structure = read_block(block, filename, model_idx)?;
  raw_structure.into_structure(site_tolerance)
}
//------------------------------------------------------------------------------
// This function reads the structure of the data block `block` into a
// `RawStructure`, as described in `parse_cif()`.
// mmCIF is tested first, since an mmCIF block may also have fractional
// coordinates; a block is mmCIF only if it has an item that core CIF does
// not have (`mmcif::is_mmcif()`), since DDLm core CIF files may have
// Cartesian coordinates named `_atom_site.Cartn_x` next to fractional ones.
fn read_block(block: &DataBlock, filename: &str, model_idx: usize)
  -> Result<RawStructure,CluEError>
{
  if mmcif::is_mmcif(block){
    mmcif::read_mmcif(block, filename, model_idx)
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
  //----------------------------------------------------------------------------
  // This function reads the data block with atoms of `cif`.
  fn read_text(cif: &str) -> Result<RawStructure,CluEError>{
    let document = Document::parse(cif, "test.cif")?;
    let block = atom_block(&document, "test.cif")?;
    read_block(block, "test.cif", 0)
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
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
