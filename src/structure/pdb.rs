use crate::{clue_print,clue_println};
use crate::clue_errors::CluEError;
use crate::cluster::adjacency::AdjacencyList;
use crate::config::{ResidueNumbering, SerialNumbering};
use crate::elements::Element;
use crate::physical_constants::ANGSTROM;
use crate::structure::cell::cell_edges_from_parameters;
use crate::isotopes::Isotope;
use crate::structure::{ReaderSettings, Structure, particle::Particle,
  reciprocal_vectors};
use crate::structure::raw_structure::{DEFAULT_SITE_TOLERANCE, RawBond,
  RawStructure};
use crate::structure::residue_numbering::{RenumberedResidue,
  ResidueRenumbering};
use crate::structure::serial_numbering::SerialRenumbering;
use crate::structure::space_group::{SpaceGroupMatch, operators_from_symbol};
use crate::structure::symmetry::{SymmetryCode, SymmetryOperation};
use crate::space_3d::Vector3D;

use std::io::BufRead;
use std::io::BufWriter;
use std::collections::{BTreeMap, HashMap, HashSet};
use substring::Substring;
use std::fs::File;
use std::io::prelude::*;

// The PDB format has five columns for atom serial numbers and four for
// residue sequence numbers.
// `PDB_MAX_ATOMS` is the largest serial of a written particle, since the
// central spin is written with serial 0.
const PDB_MAX_ATOMS: usize = 99_999;
// The number of distinct serials 0...99 999, the most ATOM/HETATM records
// of a model that are read with the serials of the file 
// (`SerialNumbering::File`).
const PDB_MAX_RECORDS: usize = 100_000;
const PDB_MAX_RESIDUE_SEQUENCE_NUMBER: usize = 9_999;
// The tolerance for comparing the SCALE records with the CRYST1 cell, in
// fractional coordinates: each SCALEn row applied to the cell edges must give
// the n-th fractional coordinate of the edges (1 for the n-th edge, 0 for the
// others), and the SCALEn translation must be 0.
// Rounding the CRYST1 cell to 0.001 angstroms and 0.01 degrees changes the
// fractional coordinates by about 1e-4 for edges of at least 5 angstroms; a
// difference of 1e-3 moves atoms by 0.03 angstroms in a 30 angstrom cell.
const SCALE_TOLERANCE: f64 = 1e-3;
// SCALE matrix elements have six decimals (Real(10.6), inverse angstroms),
// so each is rounded by up to 5e-7. Applied to a cell edge, the rounding
// gives up to 5e-7 times the sum of the absolute components of the edge
// (angstroms); this (with a factor 2) is allowed on top of `SCALE_TOLERANCE`,
// which it approaches for edges of about 1000 angstroms.
const SCALE_ROUNDING: f64 = 1e-6;
// MTRIX matrix elements (six decimals) and translations (five decimals,
// angstroms) within this of the identity are the identity operator, which
// generates no copies; other noncrystallographic operators differ from it by
// far more.
const MTRIX_IDENTITY_TOLERANCE: f64 = 1e-4;

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// This function reads a PDB file and tries to build a `Structure`.
/// If it cannot it will err.
/// If the file lists symmetry operators (REMARK 290 SMTRY), or has a unit
/// cell and a CRYST1 space group other than P 1, the structure is expanded
/// to space group P 1 (see `read_pdb()`; MTRIX and SCALE records can make
/// that an error) with the default site tolerance
/// `DEFAULT_SITE_TOLERANCE`; runs read files with `read_structure_file()`,
/// which uses `structure.clash_distance_pbc`.
/// The residue sequence numbers and the serials are those of the file 
/// (`ReaderSettings::default()`).
pub fn parse_pdb(filename: &str,target_model: usize) 
  -> Result< Structure, CluEError>
{
  read_pdb(filename, target_model, ReaderSettings::default())?
    .into_structure(DEFAULT_SITE_TOLERANCE)
}
//------------------------------------------------------------------------------
/// This function reads model `target_model` (0 for the first) of the PDB 
/// file `filename` into a `RawStructure`: the atoms (ATOM and HETATM), the
/// bonds (CONECT), the unit cell and space group (CRYST1), and the symmetry
/// operators: those of the REMARK 290 SMTRY records (see
/// `parse_symmetry_operators()`), or, without SMTRY records, those of the
/// CRYST1 space group (see `choose_operators()`).
/// `RawStructure::into_structure()` builds the `Structure`; it expands the
/// structure to space group P 1 if an operator is not the identity, and
/// otherwise builds the `Structure` from the atoms, bonds, and cell as
/// they are.
/// An MTRIX operator whose copies are not in the file is an error
/// (`check_mtrix_records()`), since atoms of the asymmetric unit are missing.
/// SCALE records that do not fit the CRYST1 cell (`scale_mismatch()`) set
/// `RawStructure::cell_frame_error`: the expansion to P 1, an error in
/// building the symmetry operators, which act in the frame of the cell,
/// and later uses of the cell are then that error.
/// The residue sequence numbers follow `settings.residue_numbering`: those
/// of the file, where a chain with more than 9999 residues is an error, or
/// numbers in file order from 1 through the model (see 
/// `SequentialResidues`).
/// The serials follow `settings.serial_numbering` (see `parse_atoms()`): 
/// those of the file (columns 7-11), which must be unique decimal numbers, 
/// in a model of at most 100 000 ATOM/HETATM records; or numbers in file
/// order from 1 through the model, where the serials of the file may repeat
/// or be missing. CONECT records name atoms by the serials of the file;
/// with numbers in file order, a CONECT record that names a serial that
/// occurs more than once, or has a field that is not a decimal number, is 
/// an error, unless `settings.replace_file_bonds` (see 
/// `parse_connections()`).
/// If it cannot it will err.
pub fn read_pdb(filename: &str,target_model: usize, settings: ReaderSettings)
  -> Result<RawStructure, CluEError>
{

   let (n_atoms, _n_models) = count_pdb_atoms(filename)?;

   let particle_map = parse_atoms(filename, n_atoms, target_model,
       settings)?;
   let ParticleMap{ particles: bath_particles, map : serial_to_index,
     hydrogen_symbol_counts, serial_renumbering} = particle_map;

   report_hydrogen_symbols(hydrogen_symbol_counts);
   if let Some(renumbering) = serial_renumbering{
     for message in [renumbering.repeated_message(filename),
       renumbering.renumbering_message(filename)].into_iter().flatten()
     {
       clue_println!("{}", message);
     }
   }

   let connections = parse_connections(filename, &serial_to_index, 
       settings)?;

   let (cell_offsets, space_group) = parse_cell(filename)?;

   let matrix_records = parse_matrix_records(filename)?;
   check_mtrix_records(filename, &matrix_records)?;
   let cell_frame_error = scale_mismatch(&matrix_records, &cell_offsets)
     .map(|reason| CluEError::PdbScaleMismatch(filename.to_string(), reason));

   // Without SMTRY records, any operators come from the CRYST1 symbol.
   let chosen = parse_symmetry_operators(filename, &cell_offsets)
     .and_then(|smtry_operators| {
       let has_smtry = !smtry_operators.is_empty();
       choose_operators(filename, smtry_operators, space_group.as_deref(),
           &cell_offsets).map(|(operators, message)|
             (operators, message, has_smtry))
     });
   // The operators are built and checked in the frame of the cell, so their
   // errors may come from a cell in another frame.
   let (operators, message, has_smtry) = match (chosen, &cell_frame_error){
     (Ok(chosen), _) => chosen,
     (Err(_), Some(err)) => return Err(err.clone()),
     (Err(err), None) => return Err(err),
   };
   if let Some(message) = message{
     clue_println!("{}", message);
   }
   let identity = SymmetryCode{
     operator: operators.iter().position(|op| op.is_identity()).unwrap_or(0),
     translation: [0;3],
   };
   
   Ok(RawStructure{
     filename: filename.to_string(),
     particles: bath_particles,
     site_symmetry: Vec::new(),
     bonds: raw_bonds_from_adjacency(&connections, identity),
     cell_edges: cell_offsets,
     space_group,
     operators_from_symbol: !has_smtry && !operators.is_empty(),
     operators,
     cell_frame_error,
   })
}
//------------------------------------------------------------------------------
// This function returns the symmetry operators to expand the PDB file
// `filename` with, and a message about where they came from, given the
// operators of its REMARK 290 SMTRY records `smtry_operators`, its CRYST1
// space group `space_group`, and its unit cell `cell_edges` (empty for the
// 1 angstrom placeholder cell):
// - SMTRY records are used if there are any. If the CRYST1 space group is
//   not P 1, its operators are compared with them, and a message says if
//   they differ or cannot be compared; the SMTRY operators are still used.
// - Without SMTRY records and with a space group other than P 1, the
//   operators of the space group (`space_group::operators_from_symbol()`)
//   are used if there is a unit cell; a symbol that is unknown, does not
//   fix the origin, or does not fit the cell is an error. Without a unit
//   cell, no operators are used and a message says so; the space group is
//   kept (nothing is replicated without a cell, `set_cell_shifts()`).
// - Otherwise there are no operators.
fn choose_operators(filename: &str, smtry_operators: Vec::<SymmetryOperation>,
    space_group: Option<&str>, cell_edges: &[Vector3D])
  -> Result<(Vec::<SymmetryOperation>,Option<String>),CluEError>
{
  let symbol = space_group.map(|s| s.trim()).filter(|s| !s.is_empty()
      && s.split_whitespace().collect::<String>().to_uppercase() != "P1");
  let Some(symbol) = symbol else{
    return Ok((smtry_operators, None));
  };

  if !smtry_operators.is_empty(){
    let message = match operators_from_symbol(symbol, cell_edges, filename){
      Ok(found) if same_operators(&smtry_operators, &found.operators) => None,
      Ok(found) => Some(format!("The REMARK 290 SMTRY operators of \"{}\" \
differ from those of its CRYST1 space group \"{}\" ({}); the SMTRY operators \
are used. The operators of one space group also differ if the origin of the \
cell is placed differently.", filename, symbol, describe_match(&found))),
      Err(err) => Some(format!("The REMARK 290 SMTRY operators of \"{}\" \
are used; they could not be compared with its CRYST1 space group \"{}\": {}.",
            filename, symbol, err)),
    };
    return Ok((smtry_operators, message));
  }

  if cell_edges.is_empty(){
    return Ok((smtry_operators, Some(format!("\"{}\" has the CRYST1 space \
group \"{}\" but no unit cell, so the structure was not expanded with the \
operators of the space group.", filename, symbol))));
  }

  let found = operators_from_symbol(symbol, cell_edges, filename)?;
  let message = format!("\"{}\" has no REMARK 290 SMTRY records; its CRYST1 \
space group \"{}\" ({}) gave {} symmetry operators.", filename, symbol,
      describe_match(&found), found.operators.len());
  Ok((found.operators, Some(message)))
}
//------------------------------------------------------------------------------
// This function returns `true` if the operators `a` and `b` are the same
// sets, up to lattice translations.
pub(crate) fn same_operators(a: &[SymmetryOperation], b: &[SymmetryOperation]) -> bool{
  a.len() == b.len()
    && a.iter().all(|op| b.iter().any(|other| op.equals_up_to_lattice(other)))
    && b.iter().all(|op| a.iter().any(|other| op.equals_up_to_lattice(other)))
}
//------------------------------------------------------------------------------
// This function describes the space group setting `found` for messages,
// such as "No. 19, P 21 21 21, Hall symbol \"P 2ac 2ab\"".
pub(crate) fn describe_match(found: &SpaceGroupMatch) -> String{
  let mut parts = Vec::<String>::new();
  if let Some(number) = found.number{
    parts.push(format!("No. {}", number));
  }
  if let Some(hermann_mauguin) = &found.hermann_mauguin{
    parts.push(hermann_mauguin.clone());
  }
  parts.push(format!("Hall symbol \"{}\"", found.hall));
  parts.join(", ")
}
//------------------------------------------------------------------------------
// This function returns the bonds of `connections` as `RawBond`s between
// the images of their atoms under the operator of `code`, each bond once,
// with the lower index first.
// A vertex that is active but has no neighbors, which `connect(m,m)` makes,
// gives the bond (m,m), so that `RawStructure::into_structure()` builds the
// same `AdjacencyList`.
fn raw_bonds_from_adjacency(connections: &AdjacencyList, code: SymmetryCode)
  -> Vec::<RawBond>
{
  let mut bonds = Vec::<RawBond>::new();
  for m in 0..connections.len(){
    let Some(neighbors) = connections.get_neighbors(m) else{
      continue;
    };
    if neighbors.is_empty(){
      bonds.push(RawBond{i: m, j: m, code_i: code, code_j: code});
    }
    for &n in neighbors.iter().filter(|&&n| n > m){
      bonds.push(RawBond{i: m, j: n, code_i: code, code_j: code});
    }
  }
  bonds
}
//------------------------------------------------------------------------------
// This function reads the crystallographic symmetry operators of the PDB
// file `filename` from its REMARK 290 SMTRY records, in the order of their
// operator numbers' first appearance, and converts them to fractional
// coordinates of the cell `cell_edges` (`SymmetryOperation::from_cartesian`).
// Each operator has three records SMTRY1, SMTRY2, and SMTRY3, one for each
// row of its Cartesian rotation (angstroms), followed by its translation:
//   REMARK 290   SMTRY1   2 -1.000000  0.000000  0.000000       36.30027
// https://www.wwpdb.org/documentation/file-format-content/format33/remarks1.html
// It returns no operators if the file has no SMTRY records.
// Without a unit cell, operators that are the identity are kept, and
// any other operator is an error.
fn parse_symmetry_operators(filename: &str, cell_edges: &[Vector3D])
  -> Result<Vec::<SymmetryOperation>,CluEError>
{
  // Operator numbers with their rows: the rotation row and translation.
  let mut rows = Vec::<(String,[Option<([f64;3],f64)>;3])>::new();

  let file = match std::fs::File::open(filename){
    Ok(file) => file,
    Err(err) => return Err(CluEError::CannotOpenFile(
        filename.to_string(), err.to_string())),
  };
  for (line_idx, line_result) in std::io::BufReader::new(file).lines()
    .enumerate()
  {
    let line = match line_result{
      Ok(line) => line,
      Err(err) => return Err(CluEError::CannotReadFile(
          filename.to_string(), err.to_string())),
    };
    let Some(SmtryRecord{row, number, rotation_row, translation})
      = parse_smtry_line(&line)
        .map_err(|err| locate_line_error(err, filename, line_idx + 1))?
    else{
      continue;
    };
    let position = match rows.iter().position(|(n, _)| *n == number){
      Some(position) => position,
      None => {
        rows.push((number.clone(), [None;3]));
        rows.len() - 1
      },
    };
    if rows[position].1[row].is_some(){
      return Err(CluEError::InvalidSymmetryOperation(
            smtry_name(filename, &number), format!("SMTRY{} is given twice",
              row + 1)));
    }
    rows[position].1[row] = Some((rotation_row, translation));
  }

  let has_cell = reciprocal_vectors(cell_edges).is_some();
  let mut operators = Vec::<SymmetryOperation>::with_capacity(rows.len());
  for (number, operator_rows) in rows.iter(){
    let mut rotation = [[0.0;3];3];
    let mut translation = [0.0;3];
    for (row, operator_row) in operator_rows.iter().enumerate(){
      let Some((rotation_row, t)) = operator_row else{
        return Err(CluEError::InvalidSymmetryOperation(
              smtry_name(filename, number), format!("SMTRY{} is missing",
                row + 1)));
      };
      rotation[row] = *rotation_row;
      translation[row] = t*ANGSTROM;
    }

    if has_cell{
      operators.push(SymmetryOperation::from_cartesian(
            &smtry_name(filename, number), &rotation, &translation,
            cell_edges)?);
      continue;
    }
    // Without a cell, only the identity can be read.
    let is_identity = (0..3).all(|ii| translation[ii] == 0.0
        && (0..3).all(|jj| rotation[ii][jj] == if ii == jj {1.0} else {0.0}));
    if !is_identity{
      return Err(CluEError::SymmetryWithoutCell(filename.to_string()));
    }
    operators.push(SymmetryOperation::identity());
  }
  Ok(operators)
}
//------------------------------------------------------------------------------
// This function returns the name of the SMTRY operator `number` of the file 
// `filename` for messages.
fn smtry_name(filename: &str, number: &str) -> String{
  format!("REMARK 290 SMTRY operator {} of \"{}\"", number, filename)
}
//------------------------------------------------------------------------------
// `SmtryRecord` is a REMARK 290 SMTRY record: the row index `row` (0, 1, or
// 2) of the operator `number`, the row `rotation_row` of its Cartesian 
// rotation, and the element `translation` (angstroms) of its translation.
#[derive(Debug,Clone,PartialEq)]
struct SmtryRecord{
  row: usize,
  number: String,
  rotation_row: [f64;3],
  translation: f64,
}
//------------------------------------------------------------------------------
// This function reads a REMARK 290 SMTRY record (see
// `parse_symmetry_operators()`), or returns `None` if `line` is not an 
// SMTRY record.
// It errs with `CannotParseLine` if the record cannot be read.
fn parse_smtry_line(line: &str) -> Result<Option<SmtryRecord>,CluEError>{
  let Some(rest) = line.strip_prefix("REMARK 290") else{
    return Ok(None);
  };
  let tokens = rest.split_whitespace().collect::<Vec::<&str>>();
  let Some(row) = tokens.first().and_then(|t| t.strip_prefix("SMTRY")) else{
    return Ok(None);
  };
  let error = || CluEError::CannotParseLine(line.to_string());
  let row = match row{
    "1" => 0,
    "2" => 1,
    "3" => 2,
    _ => return Err(error()),
  };
  if tokens.len() != 6{
    return Err(error());
  }
  let number = tokens[1];
  if number.parse::<usize>().is_err(){
    return Err(error());
  }
  let mut values = [0.0;4];
  for (value, token) in values.iter_mut().zip(tokens[2..].iter()){
    *value = match token.parse::<f64>(){
      Ok(x) if x.is_finite() => x,
      _ => return Err(error()),
    };
  }
  Ok(Some(SmtryRecord{row, number: number.to_string(),
    rotation_row: [values[0], values[1], values[2]], translation: values[3]}))
}
//------------------------------------------------------------------------------
// `MatrixRecordKind` is the record type of a `MatrixRecord`: SCALEn, or
// MTRIXn with its serial number `serial` and `given`, which is `true` if
// column 60 (iGiven) is "1", that is, if the copies that the operator
// generates are in the file.
#[derive(Debug,Clone,Copy,PartialEq)]
enum MatrixRecordKind{
  Scale,
  Mtrix{serial: u32, given: bool},
}
//------------------------------------------------------------------------------
// `MatrixRecord` is a SCALEn or MTRIXn record: the row index `row` (0, 1, or
// 2, for n = 1, 2, or 3), the row `matrix_row` of its matrix, and the element
// `translation` of its translation.
#[derive(Debug,Clone,PartialEq)]
struct MatrixRecord{
  kind: MatrixRecordKind,
  row: usize,
  matrix_row: [f64;3],
  translation: f64,
}
//------------------------------------------------------------------------------
// This function reads a SCALEn or MTRIXn record, or returns `None` if
// `line` is neither.
// It errs with `CannotParseLine` if the record cannot be read.
// https://www.wwpdb.org/documentation/file-format-content/format33/sect8.html
/*
COLUMNS       DATA  TYPE    FIELD          DEFINITION
-------------------------------------------------------------
 1 -  6       Record name   "SCALEn"       n=1, 2, or 3
11 - 20       Real(10.6)    s[n][1]        Sn1
21 - 30       Real(10.6)    s[n][2]        Sn2
31 - 40       Real(10.6)    s[n][3]        Sn3
46 - 55       Real(10.5)    u[n]           Un

 1 -  6       Record name   "MTRIXn"       n=1, 2, or 3
 8 - 10       Integer       serial         Serial number.
11 - 20       Real(10.6)    m[n][1]        Mn1
21 - 30       Real(10.6)    m[n][2]        Mn2
31 - 40       Real(10.6)    m[n][3]        Mn3
46 - 55       Real(10.5)    v[n]           Vn
60            Integer       iGiven         1 if coordinates for the
                                           representations which are
                                           approximately related by the
                                           transformations of the molecule
                                           are contained in the entry.
                                           Otherwise, blank.
*/
fn parse_matrix_record(line: &str) -> Result<Option<MatrixRecord>,CluEError>{
  let is_scale = line.starts_with("SCALE");
  if !is_scale && !line.starts_with("MTRIX"){
    return Ok(None);
  }
  let error = || CluEError::CannotParseLine(line.to_string());
  let row = match line.get(5..6){
    Some("1") => 0,
    Some("2") => 1,
    Some("3") => 2,
    _ => return Err(error()),
  };
  if line.len() < 55{
    return Err(error());
  }
  let number = |first: usize, last: usize| -> Result<f64,CluEError>{
    match pdb_columns(line, first, last)?.map(|s| s.trim().parse::<f64>()){
      Some(Ok(x)) if x.is_finite() => Ok(x),
      _ => Err(error()),
    }
  };
  let matrix_row = [number(11,20)?, number(21,30)?, number(31,40)?];
  let translation = number(46,55)?;
  let kind = if is_scale{
    MatrixRecordKind::Scale
  }else{
    let Some(Ok(serial)) = pdb_columns(line, 8, 10)?
      .map(|s| s.trim().parse::<u32>())
    else{
      return Err(error());
    };
    let given = pdb_columns(line, 60, 60)? == Some("1");
    MatrixRecordKind::Mtrix{serial, given}
  };
  Ok(Some(MatrixRecord{kind, row, matrix_row, translation}))
}
//------------------------------------------------------------------------------
// This function reads the SCALEn and MTRIXn records of the PDB file
// `filename` (see `parse_matrix_record()`), in file order.
fn parse_matrix_records(filename: &str)
  -> Result<Vec::<MatrixRecord>,CluEError>
{
  let file = match std::fs::File::open(filename){
    Ok(file) => file,
    Err(err) => return Err(CluEError::CannotOpenFile(
        filename.to_string(), err.to_string())),
  };
  let mut records = Vec::<MatrixRecord>::new();
  for (line_idx, line_result) in std::io::BufReader::new(file).lines()
    .enumerate()
  {
    let line = match line_result{
      Ok(line) => line,
      Err(err) => return Err(CluEError::CannotReadFile(
          filename.to_string(), err.to_string())),
    };
    if let Some(record) = parse_matrix_record(&line)
      .map_err(|err| locate_line_error(err, filename, line_idx + 1))?
    {
      records.push(record);
    }
  }
  Ok(records)
}
//------------------------------------------------------------------------------
// This function checks the MTRIXn records of the PDB file `filename` in
// `records`. MTRIX operators relate noncrystallographic copies in the
// asymmetric unit; CluE does not apply them, so an operator whose copies are
// not in the file (iGiven is not 1 in one of its records) is an error
// (`PdbNcsCopiesMissing`), unless it is the identity (all three rows within
// `MTRIX_IDENTITY_TOLERANCE`), which generates no copies.
fn check_mtrix_records(filename: &str, records: &[MatrixRecord])
  -> Result<(),CluEError>
{
  // Each operator: serial, all records given, rows present, all records
  // identity rows.
  let mut operators = Vec::<(u32,bool,[bool;3],bool)>::new();
  for record in records.iter(){
    let MatrixRecordKind::Mtrix{serial, given} = record.kind else{
      continue;
    };
    let position = match operators.iter().position(|op| op.0 == serial){
      Some(position) => position,
      None => {
        operators.push((serial, true, [false;3], true));
        operators.len() - 1
      },
    };
    let is_identity_row = record.translation.abs() <= MTRIX_IDENTITY_TOLERANCE
      && record.matrix_row.iter().enumerate().all(|(jj, m)|
          (m - if jj == record.row {1.0} else {0.0}).abs()
          <= MTRIX_IDENTITY_TOLERANCE);
    let operator = &mut operators[position];
    operator.1 &= given;
    operator.2[record.row] = true;
    operator.3 &= is_identity_row;
  }
  for (serial, given, rows, identity) in operators{
    if !given && !(identity && rows.iter().all(|&row| row)){
      return Err(CluEError::PdbNcsCopiesMissing(filename.to_string(),
            serial));
    }
  }
  Ok(())
}
//------------------------------------------------------------------------------
// This function compares the SCALEn records in `records` with the unit cell
// `cell_edges`, and returns why they do not fit, or `None` if they fit or if
// there are no SCALE records or no unit cell.
// SCALEn maps the Cartesian coordinates (angstroms) to the n-th fractional
// coordinate, so it must be row n of the inverse of the matrix of cell
// edges, with translation 0, within `SCALE_TOLERANCE` (and `SCALE_ROUNDING`).
// https://www.wwpdb.org/documentation/file-format-content/format33/sect8.html
fn scale_mismatch(records: &[MatrixRecord], cell_edges: &[Vector3D])
  -> Option<String>
{
  // Without a unit cell there is nothing to compare with.
  reciprocal_vectors(cell_edges)?;
  let mut rows: [Option<([f64;3],f64)>;3] = [None;3];
  for record in records.iter()
    .filter(|record| record.kind == MatrixRecordKind::Scale)
  {
    if rows[record.row].is_some(){
      return Some(format!("SCALE{} is given twice", record.row + 1));
    }
    rows[record.row] = Some((record.matrix_row, record.translation));
  }
  if rows.iter().all(|row| row.is_none()){
    return None;
  }
  for (ii, row) in rows.iter().enumerate(){
    let Some((scale, translation)) = row else{
      return Some(format!("SCALE{} is missing", ii + 1));
    };
    if translation.abs() > SCALE_TOLERANCE{
      return Some(format!("SCALE{} has the translation {}, not 0", ii + 1,
            translation));
    }
    for (jj, edge) in cell_edges.iter().enumerate(){
      let edge = edge.elements.map(|x| x/ANGSTROM);
      let fractional = (0..3).map(|kk| scale[kk]*edge[kk]).sum::<f64>();
      let expected = if ii == jj {1.0} else {0.0};
      let tolerance = SCALE_TOLERANCE
        + SCALE_ROUNDING*edge.iter().map(|x| x.abs()).sum::<f64>();
      if (fractional - expected).abs() > tolerance{
        return Some(format!("SCALE{} applied to the cell edge {} gives {:.6} \
instead of {}", ii + 1, ["a", "b", "c"][jj], fractional, expected));
      }
    }
  }
  None
}
//------------------------------------------------------------------------------
/// This function prints how many atoms with the element symbols D and T, 
/// counted in `hydrogen_symbol_counts` in that order, were read as hydrogen.
/// D and T are read as hydrogen, starting as 1H, so that the isotope is set
/// by the groups of the config.
pub(crate) fn report_hydrogen_symbols(hydrogen_symbol_counts: [usize;2]){
   for (n, symbol, isotope, name) in [
       (hydrogen_symbol_counts[0], "D", "2H", "deuterium"),
       (hydrogen_symbol_counts[1], "T", "3H", "tritium")]
   {
     if n > 0{
       clue_println!("{} atoms with element symbol \"{}\" were read as hydrogen, \
starting as 1H; to make them {}, put them in a group with \
isotopes = {{{} = 1.0}}.",
           n, symbol, name, isotope);
     }
   }
}
//------------------------------------------------------------------------------
// This function tries to parse the crystallographic data, and returns 
// the unit cell edges and the space group.
// If it cannot it will err.
fn parse_cell(filename: &str) 
  -> Result<(Vec::<Vector3D>,Option<String>),CluEError>
{

   let mut cell_offsets = Vec::<Vector3D>::new();
   let mut space_group: Option<String> = None;

   let file = match std::fs::File::open(filename){
     Ok(file) => file,
     Err(err) => return Err(CluEError::CannotOpenFile(
         filename.to_string(), err.to_string())),
   };
   let lines = std::io::BufReader::new(file).lines();


   for (line_idx, line_result) in lines.enumerate() {
     let line = match line_result{
       Ok(line) => line,
       Err(err) => return Err(CluEError::CannotReadFile(
           filename.to_string(), err.to_string())),
     };
     if line.starts_with("CRYST1"){
       (cell_offsets, space_group) = parse_crystal_line(&line)
         .map_err(|err| locate_line_error(err, filename, line_idx + 1))?;
       break;
     }
   }
    
  Ok((cell_offsets, space_group))
}
//------------------------------------------------------------------------------
// This function tries to parse the connections data: the CONECT records,
// which name atoms by the serials of the file. `serial_to_index` lists, for
// each serial of the file, the bath index of every ATOM/HETATM record with 
// that serial, in file order (`None` for atoms that were left out); bonds to
// atoms that were left out are dropped, and a record whose first atom was 
// left out is skipped.
// With `SerialNumbering::File`, every serial occurs once (see 
// `parse_atoms()`), and a field that is not a decimal number is an error.
// With `SerialNumbering::Sequential`, a record with a field that is not a 
// decimal number or that names a serial that occurs more than once does not
// say which atoms are bonded: such records are an error
// (`AmbiguousConectSerial`), unless `settings.replace_file_bonds`, in which
// case they are skipped, since `structure.infer_bonds` then replaces the 
// bonds of the file. Records that name only serials that occur once are 
// read in both cases.
// A serial that occurs nowhere is an error.
// If it cannot it will err.
fn parse_connections(filename: &str,
    serial_to_index: &HashMap::<u32,Vec::<Option<usize>>>,
    settings: ReaderSettings) 
  -> Result<AdjacencyList,CluEError>
{
   let n_atoms = serial_to_index.values().flatten()
     .filter(|idx| idx.is_some()).count();
   let sequential = settings.serial_numbering == SerialNumbering::Sequential;

   let mut connections = AdjacencyList::with_capacity(n_atoms);
   // The number of ambiguous records, and the line number, the field, and
   // whether the field is a repeated serial (else not a decimal number) of
   // the first.
   let mut n_ambiguous = 0;
   let mut first_ambiguous: Option<(usize,String,bool)> = None;

   let file = match std::fs::File::open(filename){
     Ok(file) => file,
     Err(err) => return Err(CluEError::CannotOpenFile(
         filename.to_string(), err.to_string())),
   };

   let lines = std::io::BufReader::new(file).lines();

   'line_loop: for (line_idx, line_result) in lines.enumerate() {

     let line = match line_result{
       Ok(line) => line,
       Err(err) => return Err(CluEError::CannotReadFile(
           filename.to_string(), err.to_string())),
     };

     if !line.starts_with("CONECT"){
       continue;
     }
     let locate = |err| locate_line_error(err, filename, line_idx + 1);
     let fields = conect_fields(&line).map_err(locate)?;
     let serials = fields.iter().map(|field| field.parse::<u32>().ok())
       .collect::<Vec::<Option<u32>>>();
     if !sequential && serials.iter().any(|serial| serial.is_none()){
       return Err(locate(CluEError::CannotParseLine(line.clone())));
     }

     let mut bonds_index = Vec::<usize>::with_capacity(serials.len());
     let mut ambiguous: Option<(String,bool)> = None;
     for (field, serial) in fields.iter().zip(serials.iter()){
       let Some(serial) = serial else{
         ambiguous = Some((field.to_string(), false));
         break;
       };
       let Some(indices) = serial_to_index.get(serial) else{
         return Err(CluEError::CannotConvertSerialToIndex(*serial));
       };
       let [idx_opt] = indices.as_slice() else{
         ambiguous = Some((field.to_string(), true));
         break;
       };

       if let Some(idx) = idx_opt{
         bonds_index.push(*idx);
       }else if bonds_index.is_empty(){
         // If the first index correspond to an invalid atom, 
         // all the connections that would be to the invalid atom can be 
         // dropped.
         continue 'line_loop;
       }
     }
     if let Some((field, repeated)) = ambiguous{
       n_ambiguous += 1;
       if first_ambiguous.is_none(){
         first_ambiguous = Some((line_idx + 1, field, repeated));
       }
       continue;
     }

     for idx in 1..bonds_index.len(){
       connections.connect(bonds_index[0],bonds_index[idx]);
     }
   }

   if let Some((line_number, field, repeated)) = first_ambiguous{
     if !settings.replace_file_bonds{
       return Err(CluEError::AmbiguousConectSerial(filename.to_string(),
           n_ambiguous, line_number, field, repeated));
     }
     clue_println!("{} CONECT {} of \"{}\" that {} atoms by serial numbers \
that occur more than once or are not decimal numbers {} skipped; \
structure.infer_bonds.where = \"replace\" infers every bond from distances.",
         n_ambiguous, if n_ambiguous == 1 {"record"} else {"records"},
         filename, if n_ambiguous == 1 {"names"} else {"name"},
         if n_ambiguous == 1 {"was"} else {"were"});
   }
   Ok(connections)
}
//------------------------------------------------------------------------------
// `ParticleMap` contains a list of particles and a map from each serial of
// the file (columns 7-11) to the list index of every ATOM/HETATM record with
// that serial, in file order (`None` for atoms that were left out).
// `hydrogen_symbol_counts` counts the atoms with element symbol "D" and "T",
// which are read as hydrogen.
// `serial_renumbering` reports the serials of the file with serials in file
// order (`SerialNumbering::Sequential`), and is `None` otherwise.
struct ParticleMap{
  particles: Vec::<Particle>,
  map: HashMap::<u32,Vec::<Option<usize>>>,
  hydrogen_symbol_counts: [usize;2],
  serial_renumbering: Option<SerialRenumbering>,
}
//------------------------------------------------------------------------------
// `AtomNameContext` holds what is needed to read elements from atom names
// (see `element_symbol_from_atom_name()`): whether any atom name in the model
// follows the PDB layout, in which a blank column 13 is followed by a 
// non-blank column 14, and the residues, to tell whether an atom is the only
// one in its residue. With residue numbers from the file, `residue_sizes` is
// the number of atoms of each residue key (see `residue_key()`), and 
// `sequential` is `None`; with residue numbers in file order 
// (`ResidueNumbering::Sequential`), `sequential` holds the residues and the
// number of each ATOM/HETATM record, and `residue_sizes` is empty.
struct AtomNameContext{
  names_follow_layout: bool,
  residue_sizes: HashMap::<String,usize>,
  sequential: Option<SequentialResidues>,
}
//------------------------------------------------------------------------------
// `SequentialResidues` holds the residues of a model numbered in file order
// (`ResidueNumbering::Sequential`), from 1 through the model. A new residue
// starts at an ATOM or HETATM record (see `add_record()`) if
// - it is the first record, or
// - its residue key (columns 18-27, see `residue_key()`) differs from that of
//   the previous record, or
// - a TER record came after the previous record (see `add_ter()`), or
// - its residue sequence number is the placeholder "****", written for 
//   numbers that do not fit, and its atom name and alternate location are
//   already in the current residue: residues with the same placeholder 
//   number would otherwise merge.
// Every record takes part, including those whose element cannot be read.
#[derive(Debug,Default)]
struct SequentialResidues{
  // The residue number of each ATOM/HETATM record, in file order.
  record_residues: Vec::<u32>,
  // The number of records of each residue, indexed by its number - 1.
  residue_sizes: Vec::<usize>,
  // The residue key of the previous record, and whether a TER record 
  // followed it.
  previous_key: Option<String>,
  ter_after_previous: bool,
  // The atom names and alternate locations of the current residue, if its
  // residue sequence number is "****".
  current_atoms: HashSet::<(String,String)>,
  // The number of records with the residue sequence number "****", and the
  // number of residues they form.
  n_placeholder_records: usize,
  n_placeholder_residues: usize,
  renumbering: ResidueRenumbering,
}

impl SequentialResidues{
  //----------------------------------------------------------------------------
  // This function adds the ATOM or HETATM record `line` to its residue,
  // which is a new residue in the cases listed at `SequentialResidues`.
  // If it cannot read the line, it will err.
  fn add_record(&mut self, line: &str) -> Result<(),CluEError>{
    let column = |first: usize, last: usize| -> Result<String,CluEError>{
      Ok(pdb_columns(line, first, last)?.unwrap_or("").trim().to_string())
    };
    let key = residue_key(line)?;
    let written_number = column(23,26)?;
    let atom = if written_number == "****"{
      Some((column(13,16)?, column(17,17)?))
    }else{
      None
    };

    let is_new = self.ter_after_previous
      || self.previous_key.as_ref() != Some(&key)
      || atom.as_ref().is_some_and(|atom| self.current_atoms.contains(atom));
    if is_new{
      self.residue_sizes.push(0);
      self.current_atoms.clear();
      if atom.is_some(){
        self.n_placeholder_residues += 1;
      }
      // The number as it is read with residue numbers from the file
      // (see `parse_atom_line()`).
      let file_number = written_number.parse::<u32>().ok();
      self.renumbering.add(RenumberedResidue{name: column(18,20)?,
        chain_id: column(22,22)?, 
        written_number: format!("{}{}", written_number, column(27,27)?),
        sequential_number: self.residue_sizes.len() as u32}, file_number);
    }
    if let Some(atom) = atom{
      self.n_placeholder_records += 1;
      self.current_atoms.insert(atom);
    }
    if let Some(size) = self.residue_sizes.last_mut(){
      *size += 1;
    }
    self.record_residues.push(self.residue_sizes.len() as u32);
    self.previous_key = Some(key);
    self.ter_after_previous = false;
    Ok(())
  }
  //----------------------------------------------------------------------------
  // This function records a TER record: the next ATOM or HETATM record 
  // starts a new residue.
  fn add_ter(&mut self){
    self.ter_after_previous = true;
  }
  //----------------------------------------------------------------------------
  // This function returns the residue number of the ATOM/HETATM record 
  // `record` (counted from 0 in file order), or `None` if there is no such
  // record.
  fn number(&self, record: usize) -> Option<u32>{
    self.record_residues.get(record).copied()
  }
  //----------------------------------------------------------------------------
  // This function returns whether the ATOM/HETATM record `record` (counted 
  // from 0 in file order) is the only record of its residue.
  fn is_single_atom(&self, record: usize) -> bool{
    self.number(record)
      .and_then(|number| self.residue_sizes.get(number as usize - 1))
      == Some(&1)
  }
  //----------------------------------------------------------------------------
  // This function returns a message about the records of `filename` with
  // the residue sequence number "****" and the residues formed from them, 
  // or `None` if there are none.
  fn placeholder_message(&self, filename: &str) -> Option<String>{
    if self.n_placeholder_records == 0{
      return None;
    }
    Some(format!("{} atoms of \"{}\" have the residue sequence number \
\"****\", written for numbers that do not fit the PDB format; with \
structure.residue_numbers = \"sequential\" they form {} residues, a new \
residue starting where an atom name with its alternate location repeats. \
Check these residues if residues of one type have different atom names.",
      self.n_placeholder_records, filename, self.n_placeholder_residues))
  }
}
//------------------------------------------------------------------------------
// This function reads the `AtomNameContext` of model `target_model`, with
// the residues of `residue_numbering`.
// If it cannot it will err.
fn scan_atom_names(filename: &str, target_model: usize,
    residue_numbering: ResidueNumbering) 
  -> Result<AtomNameContext,CluEError>
{
   let sequential = match residue_numbering{
     ResidueNumbering::File => None,
     ResidueNumbering::Sequential => Some(SequentialResidues::default()),
   };
   let mut context = AtomNameContext{names_follow_layout: false,
     residue_sizes: HashMap::<String,usize>::new(), sequential};

   let mut model_idx = 0;

   let file = match std::fs::File::open(filename){
     Ok(file) => file,
     Err(err) => return Err(CluEError::CannotOpenFile(
         filename.to_string(), err.to_string())),
   };
   
   let lines = std::io::BufReader::new(file).lines();

   for (line_idx, line_result) in lines.enumerate() {

     let line = match line_result{
       Ok(line) => line,
       Err(err) => return Err(CluEError::CannotReadFile(
           filename.to_string(), err.to_string())),
     };

     if line.starts_with("ENDMDL"){
       model_idx += 1;
       if model_idx > target_model{
         break;
       }
       continue;
     }

     if model_idx != target_model{
       continue;
     }
     if line.starts_with("TER"){
       if let Some(sequential) = context.sequential.as_mut(){
         sequential.add_ter();
       }
       continue;
     }
     if !(line.starts_with("ATOM") || line.starts_with("HETATM")) {
       continue;
     }

     let locate = |err| locate_line_error(err, filename, line_idx + 1);
     let mut name = pdb_columns(&line,13,14).map_err(locate)?
       .unwrap_or("").chars();
     if name.next() == Some(' ') && name.next().is_some_and(|c| c != ' '){
       context.names_follow_layout = true;
     }

     match context.sequential.as_mut(){
       Some(sequential) => sequential.add_record(&line).map_err(locate)?,
       None => *context.residue_sizes
         .entry(residue_key(&line).map_err(locate)?).or_insert(0) += 1,
     }
   }
   Ok(context)
}
//------------------------------------------------------------------------------
// `ElementsFromNames` maps the residue name, atom name, and element symbol 
// of atoms whose element was read from the atom name to another element that
// the name could denote (see `element_symbol_from_atom_name()`) and the 
// number of such atoms.
type ElementsFromNames = BTreeMap::<(String,String,String),
  (Option<String>,usize)>;
//------------------------------------------------------------------------------
// This function returns a message about the elements that were read from
// atom names, or `None` if there are none: the number of atoms per element,
// and a list of the names that could denote another element or that were 
// read as D or T.
fn elements_from_names_message(elements_from_names: &ElementsFromNames) 
  -> Option<String>
{
  if elements_from_names.is_empty(){
    return None;
  }
  // D and T are listed as H.
  let element_string = |symbol: &str| Element::from(symbol)
    .map(|element| element.to_string())
    .unwrap_or_else(|_| symbol.to_string());

  let mut n_atoms = 0;
  let mut counts = BTreeMap::<String,usize>::new();
  let mut listed = String::new();
  for ((residue, name, symbol), (other, n)) in elements_from_names.iter(){
    let element = element_string(symbol);
    n_atoms += n;
    *counts.entry(element.clone()).or_insert(0) += n;

    let note = if let Some(other) = other{
      format!("could be {}", element_string(other))
    }else if symbol == "D" || symbol == "T"{
      format!("read as {}: hydrogen, starting as 1H", symbol)
    }else{
      continue;
    };
    listed.push_str(&format!("  {:<8} {:<5} {:<7} {:>6}  {}\n",
          residue, name, element, n, note));
  }

  let counts = counts.iter()
    .map(|(element, n)| format!("{} {}", n, element))
    .collect::<Vec::<String>>().join(", ");
  let mut message = format!("Element symbols were taken from the atom names \
for {} atoms, since their element columns (77-78) are blank: {}.\n",
      n_atoms, counts);
  if !listed.is_empty(){
    message.push_str("Check these atom names, and add element columns to \
the PDB file if an element is wrong:\n");
    message.push_str(&format!("  {:<8} {:<5} {:<7} {:>6}  {}\n{}",
      "residue", "name", "element", "atoms", "note", listed));
  }
  Some(message)
}
//------------------------------------------------------------------------------
// This function tries to parse the atom data, with the residue sequence 
// numbers of `settings.residue_numbering`: from the file, where a chain with
// more than PDB_MAX_RESIDUE_SEQUENCE_NUMBER residues is an error 
// (`check_residue_number()`), or in file order (see `SequentialResidues`);
// and the serials of `settings.serial_numbering`:
// - `SerialNumbering::File`: the serials of the file (columns 7-11). A 
//   serial that is not a decimal number (`SerialNotANumberInPDB`), a serial
//   that occurs twice, also for an atom that is left out such as a virtual
//   site (`DuplicateSerial`), and a model with more than PDB_MAX_RECORDS
//   ATOM/HETATM records (`TooManyAtomsInPDB`) are errors.
// - `SerialNumbering::Sequential`: every ATOM/HETATM record of the model, 
//   also one that is left out, is numbered from 1 in file order; the
//   serials of the file may repeat or be missing, which a message reports
//   (`SerialRenumbering`, printed by `read_pdb()`), as well as atoms whose
//   number differs from the file.
// The map of `ParticleMap` holds the serials of the file in both cases, 
// since CONECT records name atoms by them.
// If it cannot it will err.
fn parse_atoms(filename: &str,n_atoms: usize, target_model:usize,
    settings: ReaderSettings) 
  -> Result<ParticleMap,CluEError>
{
   let sequential_serials 
     = settings.serial_numbering == SerialNumbering::Sequential;
   let mut serial_to_index = HashMap::<u32,Vec::<Option<usize>>>::new(); 
   let mut serial_renumbering = SerialRenumbering::new("ATOM/HETATM records",
       "columns 7-11");
   let mut unknown_elements = HashMap::<String,usize>::new(); 
   let mut elements_from_names = ElementsFromNames::new();
   let mut hydrogen_symbol_counts = [0,0];
   let mut n_atom_records = 0;
   // For each chain ID, the last residue (sequence number and insertion
   // code) and the number of residues.
   let mut residues_per_chain = HashMap::<String,(String,usize)>::new();

   let capacity = if sequential_serials{
     n_atoms
   }else{
     usize::min(n_atoms, PDB_MAX_RECORDS)
   };
   let mut bath_particles = Vec::<Particle>::with_capacity(capacity);

   let context = scan_atom_names(filename, target_model,
       settings.residue_numbering)?;

   let mut model_idx = 0;

   let file = match std::fs::File::open(filename){
     Ok(file) => file,
     Err(err) => return Err(CluEError::CannotOpenFile(
         filename.to_string(), err.to_string())),
   };
   
   let lines = std::io::BufReader::new(file).lines();

   for (line_idx, line_result) in lines.enumerate() {

     let line = match line_result{
       Ok(line) => line,
       Err(err) => return Err(CluEError::CannotReadFile(
           filename.to_string(), err.to_string())),
     };

     if line.starts_with("ENDMDL"){
       model_idx += 1;
       if model_idx > target_model{
         break;
       }
       continue;
     }

     if model_idx != target_model
       || !(line.starts_with("ATOM") || line.starts_with("HETATM")) {
       continue;
     }

     // Atoms with unknown elements are counted too, since they use serials.
     // The limit is checked before the serial of the record is, so that a
     // model whose serials wrap after 99 999 gets this error.
     n_atom_records += 1;
     if !sequential_serials && n_atom_records > PDB_MAX_RECORDS{
       return Err(CluEError::TooManyAtomsInPDB(filename.to_string(),
           PDB_MAX_RECORDS));
     }
     // The index of the record among the ATOM/HETATM records of the model.
     let record = n_atom_records - 1;
     if context.sequential.is_none(){
       check_residue_number(&line, filename, &mut residues_per_chain)?;
     }

     let (particle, file_serial) 
       = match parse_atom_line(&line, &context, record){
       Ok(p) => {
         let serial = p.serial;
         (Some(p), serial)
       },

       Err((CluEError::CannotParseElement(unk_el),serial)) => {
         *unknown_elements.entry(unk_el).or_insert(0) += 1;
         (None, serial)
       },

       Err((err,_)) 
         => return Err(locate_line_error(err, filename, line_idx + 1)),
     };

     // The serial of the file, by which CONECT records name the atom.
     if !sequential_serials{
       match file_serial{
         None => return Err(CluEError::SerialNotANumberInPDB(
               filename.to_string(), line_idx + 1, line)),
         Some(serial) if serial_to_index.contains_key(&serial) => 
           return Err(CluEError::DuplicateSerial(filename.to_string(), 
                 serial)),
         Some(_) => (),
       }
     }
     let index = particle.as_ref().map(|_| bath_particles.len());
     if let Some(serial) = file_serial{
       serial_to_index.entry(serial).or_default().push(index);
     }
     // The serial in file order.
     let sequential_serial = n_atom_records as u32;
     if sequential_serials{
       let written = pdb_columns(&line,7,11).ok().flatten().unwrap_or("");
       serial_renumbering.add(written, file_serial, sequential_serial);
     }

     let Some(mut particle) = particle else{
       continue;
     };

     // Count the elements read from atom names, and the symbols D and T.
     if let Ok(ElementSymbol{symbol, from_name, other}) 
       = element_symbol_of_atom_line(&line, &context, record)
     {
       if let (true, Some(symbol)) = (from_name, &symbol){
         let key = (particle.residue.clone().unwrap_or_default(),
           particle.name.clone().unwrap_or_default(), symbol.clone());
         elements_from_names.entry(key).or_insert((other, 0)).1 += 1;
       }
       match symbol.as_deref(){
         Some("D") => hydrogen_symbol_counts[0] += 1,
         Some("T") => hydrogen_symbol_counts[1] += 1,
         _ => (),
       }
     }

     if let Some(sequential) = &context.sequential{
       particle.residue_sequence_number = sequential.number(record);
     }
     if sequential_serials{
       particle.serial = Some(sequential_serial);
     }

     bath_particles.push(particle);
   }

   if let Some(sequential) = &context.sequential{
     // Both passes read the same records.
     debug_assert_eq!(n_atom_records, sequential.record_residues.len());
     for message in [sequential.renumbering.message(filename),
       sequential.placeholder_message(filename)].into_iter().flatten()
     {
       clue_println!("{}", message);
     }
   }
   for (unk_el, unk_count) in unknown_elements.iter(){
     clue_println!("Could not parse {} instances of element \"{}\".",
         unk_count, unk_el);
   }
   if let Some(message) = elements_from_names_message(&elements_from_names){
     clue_print!("{}", message);
   }
   Ok( ParticleMap{
     particles: bath_particles,
     map: serial_to_index,
     hydrogen_symbol_counts,
     serial_renumbering: sequential_serials.then_some(serial_renumbering)})
}
//------------------------------------------------------------------------------
// This function errs if the residue sequence number of an ATOM or HETATM line
// is beyond what the four PDB columns can hold: written in another number
// system (hybrid-36, hexadecimal) or as placeholders, or in a chain with more
// than PDB_MAX_RESIDUE_SEQUENCE_NUMBER residues, as when the numbers wrap.
// Blank and negative numbers are allowed.
fn check_residue_number(line: &str, filename: &str,
    residues_per_chain: &mut HashMap::<String,(String,usize)>)
  -> Result<(),CluEError>
{
  let column = |first: usize, last: usize|
    pdb_columns(line, first, last).map(|s| s.unwrap_or("").to_string());
  let chain_id = column(22,22)?;
  let residue_sequence_number = column(23,26)?;
  let insertion_code = column(27,27)?;

  let number = residue_sequence_number.trim();
  if !number.is_empty() && number.parse::<i32>().is_err(){
    return Err(CluEError::ResidueNumberAboveMaxInPDB(filename.to_string(),
        line.to_string(), PDB_MAX_RESIDUE_SEQUENCE_NUMBER));
  }

  let residue = format!("{}{}", residue_sequence_number, insertion_code);
  let (last_residue, n_residues) = residues_per_chain
    .entry(chain_id.clone()).or_insert((String::new(), 0));
  if *n_residues == 0 || *last_residue != residue{
    *n_residues += 1;
    *last_residue = residue;
  }
  if *n_residues > PDB_MAX_RESIDUE_SEQUENCE_NUMBER{
    return Err(CluEError::TooManyResiduesInPDB(filename.to_string(),
        chain_id, PDB_MAX_RESIDUE_SEQUENCE_NUMBER));
  }
  Ok(())
}
//------------------------------------------------------------------------------
// This function adds the file name and the line number `line_number` 
// (counted from 1) to a `CannotParseLine` error; other errors are returned 
// unchanged.
fn locate_line_error(err: CluEError, filename: &str, line_number: usize)
  -> CluEError
{
  match err{
    CluEError::CannotParseLine(line) => CluEError::CannotParseLineInFile(
        filename.to_string(), line_number, line),
    other => other,
  }
}
//------------------------------------------------------------------------------
// This function tries to parse the crystallographic data line, and returns
// the unit cell edges and the space group.
// The unit cell is empty for the placeholder 1 A cubic cell that PDB files 
// use for structures without a unit cell, and for cells without volume.
// The space group is `None` if it is blank.
// If it cannot it will err.
// The expected format is as follows.
// https://www.wwpdb.org/documentation/file-format-content/format33/sect8.html
/*
COLUMNS       DATA  TYPE    FIELD          DEFINITION
-------------------------------------------------------------
 1 -  6       Record name   "CRYST1"
 7 - 15       Real(9.3)     a              a (Angstroms).
16 - 24       Real(9.3)     b              b (Angstroms).
25 - 33       Real(9.3)     c              c (Angstroms).
34 - 40       Real(7.2)     alpha          alpha (degrees).
41 - 47       Real(7.2)     beta           beta (degrees).
48 - 54       Real(7.2)     gamma          gamma (degrees).
56 - 66       LString       sGroup         Space  group.
67 - 70       Integer       z              Z value.
*/
fn parse_crystal_line(line: &str) 
  -> Result<(Vec::<Vector3D>,Option<String>),CluEError>
{
  // The numbers are required and must be complete.
  let parse_columns = |first: usize, last: usize| -> Result<f64,CluEError>{
    if line.len() < last{
      return Err(CluEError::CannotParseLine(line.to_string()));
    }
    match pdb_columns(line, first, last)?.map(|s| s.trim().parse::<f64>()){
      Some(Ok(x)) => Ok(x),
      _ => Err(CluEError::CannotParseLine(line.to_string())),
    }
  };
  if let (Ok(a),Ok(b),Ok(c),Ok(alpha),Ok(beta),Ok(gamma)) = (
      parse_columns(7,15),
      parse_columns(16,24),
      parse_columns(25,33),
      parse_columns(34,40),
      parse_columns(41,47),
      parse_columns(48,54) ){

    let space_group = pdb_columns(line, 56, 66)?
      .map(|s| s.trim().to_string()).filter(|s| !s.is_empty());

    let cell_edges = cell_edges_from_parameters(a, b, c, alpha, beta, gamma);

    return Ok((cell_edges, space_group));
  }
  Err(CluEError::CannotParseLine(line.to_string() ))
}

//------------------------------------------------------------------------------
// This function tries to parse an atom data line, the ATOM/HETATM record 
// `record` (counted from 0 in file order) of the model of `context`. The 
// residue sequence number and the serial are those of the file; 
// `parse_atoms()` replaces them with numbers in file order. The serial is
// `None` if columns 7-11 are not a decimal number (hybrid-36, "*****", or
// blank), which `parse_atoms()` reports with the serials of the file.
// If it cannot it will err; for an element that cannot be read, the error
// comes with the serial.
// https://www.wwpdb.org/documentation/file-format-content/format33/sect9.html
/*
COLUMNS        DATA  TYPE    FIELD        DEFINITION
-------------------------------------------------------------------------------------
 1 -  6        Record name   "ATOM  "
 7 - 11        Integer       serial       Atom  serial number.
13 - 16        Atom          name         Atom name.
17             Character     altLoc       Alternate location indicator.
18 - 20        Residue name  resName      Residue name.
22             Character     chainID      Chain identifier.
23 - 26        Integer       resSeq       Residue sequence number.
27             AChar         iCode        Code for insertion of residues.
31 - 38        Real(8.3)     x            Orthogonal coordinates for X in Angstroms.
39 - 46        Real(8.3)     y            Orthogonal coordinates for Y in Angstroms.
47 - 54        Real(8.3)     z            Orthogonal coordinates for Z in Angstroms.
55 - 60        Real(6.2)     occupancy    Occupancy.
61 - 66        Real(6.2)     tempFactor   Temperature  factor.
77 - 78        LString(2)    element      Element symbol, right-justified.
79 - 80        LString(2)    charge       Charge  on the atom.
*/
fn parse_atom_line(line: &str, context: &AtomNameContext, record: usize) 
  -> Result<Particle,(CluEError,Option<u32>)>
{

  let cannot_parse = || (CluEError::CannotParseLine(line.to_string()),None);
  let columns = |first: usize, last: usize| -> Result<Option<&str>,_>{
    pdb_columns(line, first, last).map_err(|_| cannot_parse())
  };
  // Required fields must be complete.
  let required_columns = |first: usize, last: usize| -> Result<&str,_>{
    if line.len() < last{
      return Err(cannot_parse());
    }
    columns(first,last)?.ok_or_else(cannot_parse)
  };

  // Required fields.
  let mut xyz = [0.0; 3];
  for (ii, first) in [31, 39, 47].into_iter().enumerate(){
    let Ok(x) = required_columns(first, first + 7)?.trim().parse::<f64>()
    else{
      return Err(cannot_parse());
    };
    xyz[ii] = x;
  }
  let coordinates = Vector3D::from(xyz).scale(ANGSTROM);

  let serial = columns(7,11)?.and_then(|s| s.trim().parse::<u32>().ok());

  // Optional fields.
  let name_columns = columns(13,16)?;
  let name = name_columns.map(|s| s.trim().to_string());
  let residue = columns(18,20)?.map(|s| s.trim().to_string());
  let chain_id = columns(22,22)?.map(|s| s.to_string());
  let alt_loc = columns(17,17)?.map(|s| s.trim().to_string())
    .filter(|s| !s.is_empty());
  let residue_sequence_number = columns(23,26)?
    .and_then(|s| s.trim().parse::<u32>().ok());

  // The element is in columns 77-78; if those are missing or blank,
  // it is read from the atom name.
  let ElementSymbol{symbol, from_name, ..} 
    = element_symbol_of_atom_line(line, context, record)
    .map_err(|_| cannot_parse())?;
  let Some(Ok(element)) = symbol.as_deref().map(Element::from) else{
    // Report the symbol as written.
    let written = if from_name{
      name_columns.unwrap_or("").trim()
    }else{
      columns(77,78)?.unwrap_or("").trim()
    };
    return Err((CluEError::CannotParseElement(written.to_string()), serial));
  };

  Ok(Particle{
      element,
      isotope: Isotope::most_common_for(&element),
      coordinates,
      active: true,
      serial,
      name,
      residue,
      residue_sequence_number,
      chain_id,
      alt_loc,
      symmetry_image: None,
      //state: Vec::<Complex64>::new(),
      })
}
//------------------------------------------------------------------------------
// This function returns the text in columns `first` to `last` (1-based, 
// inclusive, as in the PDB format specification) of `line`.
// It returns `Ok(None)` if the line does not reach column `first`, 
// and an error if the columns do not fall on character boundaries.
fn pdb_columns(line: &str, first: usize, last: usize) 
  -> Result<Option<&str>,CluEError>
{
  if line.len() < first{
    return Ok(None);
  }
  match line.get(first - 1..usize::min(last, line.len())){
    Some(s) => Ok(Some(s)),
    None => Err(CluEError::CannotParseLine(line.to_string())),
  }
}
//------------------------------------------------------------------------------
// This function writes an element symbol with an upper case first letter and
// lower case other letters, since PDB files write symbols in upper case,
// for example "FE" for "Fe".
pub(crate) fn capitalize_element_symbol(symbol: &str) -> String{
  let mut chars = symbol.chars();
  match chars.next(){
    Some(first) => first.to_uppercase().chain(chars.flat_map(|c| 
          c.to_lowercase())).collect(),
    None => String::new(),
  }
}
//------------------------------------------------------------------------------
// This function infers the element from the atom name (columns 13-16), 
// for PDB files without element columns.
// It returns the element symbol, or `None` if no element is found, and 
// another element that the name could also denote, if the rules below 
// cannot rule it out.
// In the PDB format, the element symbol is right-justified in columns 13-14,
// so that a name starts in column 13 only if it has four characters or a 
// two-letter element. Not every program follows this layout, so the rules 
// are, in this order:
// 1. column 13 blank or a digit: column 14 is the element (" CA " is carbon,
//    "1HB " is hydrogen);
// 2. column 13 a letter and column 14 not a letter: column 13 is the element
//    ("C1  ", "O   ");
// 3. an upper case letter and a lower case letter: the element as written 
//    ("Cl", "Fe");
// 4. two letters that form an element, for the only atom in its residue:
//    that element, since such atoms are usually ions ("CA" calcium, "CL" 
//    chloride, "HG" mercury);
// 5. first letter H: hydrogen, since many hydrogen names start in column 13
//    ("HG21", "HE  ", "HO  ");
// 6. if no atom name in the model follows the layout: column 13 is the 
//    element ("CA  " in an amino acid is carbon);
// 7. otherwise: the two letters if they form an element ("CL1 " is 
//    chlorine), else column 13.
// In rules 2-7, if the preferred reading is not an element, the other one 
// is used. In rules 5-7, two letters are read as an element only up to 
// uranium (Z = 92), so that names such as "OG" or "SG" in a residue are not
// read as the synthetic elements Og or Sg.
pub(crate) fn element_symbol_from_atom_name(name: &str, single_atom_residue: bool, 
    names_follow_layout: bool) -> (Option<String>, Option<String>)
{
  let chars = name.chars().collect::<Vec::<char>>();
  let Some(&col13) = chars.first() else{
    return (None, None);
  };
  let valid = |symbol: String| -> Option<String>{
    Element::from(&symbol).ok().map(|_| symbol)
  };
  // The first reading if it is an element, with the second one as the other
  // reading; otherwise the second reading.
  let prefer = |first: Option<String>, second: Option<String>|{
    if first.is_some(){ (first, second) }else{ (second, None) }
  };

  // Rule 1.
  if col13 == ' ' || col13.is_ascii_digit(){
    let symbol = chars.get(1).and_then(|col14| 
        valid(capitalize_element_symbol(&col14.to_string())));
    return (symbol, None);
  }
  if !col13.is_ascii_alphabetic(){
    return (None, None);
  }

  let one_letter = valid(capitalize_element_symbol(&col13.to_string()));

  // Rule 2.
  let col14 = chars.get(1).copied().unwrap_or(' ');
  if !col14.is_ascii_alphabetic(){
    return (one_letter, None);
  }

  let two_letters = valid(capitalize_element_symbol(
        &format!("{}{}", col13, col14)));

  // Rule 3.
  if col13.is_ascii_uppercase() && col14.is_ascii_lowercase(){
    return (two_letters.or(one_letter), None);
  }

  // Rule 4.
  if single_atom_residue && two_letters.is_some(){
    return (two_letters, None);
  }

  let two_letters = two_letters.filter(|symbol| Element::from(symbol)
      .is_ok_and(|element| element as usize <= Element::Uranium as usize));

  // Rule 5. Longer names such as "HG21" cannot be two-letter elements.
  if col13.eq_ignore_ascii_case(&'H'){
    let rest_is_blank = chars.iter().skip(2).all(|c| *c == ' ');
    let other = if rest_is_blank{ two_letters }else{ None };
    return (one_letter, other);
  }

  // Rules 6 and 7.
  if names_follow_layout{
    prefer(two_letters, one_letter)
  }else{
    prefer(one_letter, two_letters)
  }
}
//------------------------------------------------------------------------------
// `ElementSymbol` is the element symbol of an ATOM or HETATM line, 
// capitalized as in "Fe", whether it was read from the atom name, and 
// another element that the atom name could also denote 
// (see `element_symbol_from_atom_name()`).
#[derive(Debug,PartialEq)]
struct ElementSymbol{
  symbol: Option<String>,
  from_name: bool,
  other: Option<String>,
}
//------------------------------------------------------------------------------
// This function returns the element symbol of an ATOM or HETATM line, the
// record `record` (counted from 0 in file order) of the model of `context`.
// The symbol is read from columns 77-78, or from the atom name (columns 
// 13-16) if those are missing or blank; it is `None` if the atom name gives 
// no element.  A symbol from columns 77-78 is returned even if it is not an 
// element. Whether the atom is the only one of its residue follows the
// residues of `context` (see `AtomNameContext`).
fn element_symbol_of_atom_line(line: &str, context: &AtomNameContext,
    record: usize) 
  -> Result<ElementSymbol,CluEError>
{
  if let Some(symbol) = pdb_columns(line,77,78)?.map(|s| s.trim())
    .filter(|s| !s.is_empty())
  {
    return Ok(ElementSymbol{symbol: Some(capitalize_element_symbol(symbol)),
        from_name: false, other: None});
  }
  let name = pdb_columns(line,13,16)?.unwrap_or("");
  let single_atom_residue = match &context.sequential{
    Some(sequential) => sequential.is_single_atom(record),
    None => context.residue_sizes.get(&residue_key(line)?) == Some(&1),
  };
  let (symbol, other) = element_symbol_from_atom_name(name, 
      single_atom_residue, context.names_follow_layout);
  Ok(ElementSymbol{symbol, from_name: true, other})
}
//------------------------------------------------------------------------------
// This function returns columns 18-27 of an ATOM or HETATM line: the residue
// name, chain ID, residue sequence number, and insertion code, which together
// identify the residue of the atom.
fn residue_key(line: &str) -> Result<String,CluEError>{
  Ok(pdb_columns(line,18,27)?.unwrap_or("").to_string())
}
//------------------------------------------------------------------------------
// This function returns the five-column fields of a connections data line
// from column 7 to the last character that is not blank, trimmed: the 
// serials of the file of an atom and of the atoms bonded to it, which 
// `parse_connections()` reads.
// If a field does not fall on character boundaries, it will err.
// https://www.wwpdb.org/documentation/file-format-content/format33/sect10.html
/*
COLUMNS       DATA  TYPE      FIELD        DEFINITION
-------------------------------------------------------------------------
 1 -  6        Record name    "CONECT"
 7 - 11        Integer        serial       Atom  serial number
12 - 16        Integer        serial       Serial number of bonded atom
17 - 21        Integer        serial       Serial  number of bonded atom
22 - 26        Integer        serial       Serial number of bonded atom
27 - 31        Integer        serial       Serial number of bonded atom
*/
fn conect_fields(conect_line: &str) -> Result<Vec::<&str>,CluEError>{
  let Some(line) = conect_line.get(6..) else{
    return Err(CluEError::CannotParseLine(conect_line.to_string() ));
  };
  let line = line.trim_end();

  let num = line.len();
  let n = 5;
  let mut fields = Vec::<&str>::with_capacity(num/n + 1);
  let mut idx = 0;
  while idx < num {
    let idx_end = usize::min(idx+n,num);
    let Some(field) = line.get(idx .. idx_end) else{
      return Err(CluEError::CannotParseLine(conect_line.to_string() ));
    };
    fields.push(field.trim());
    idx += n;
  }

  Ok(fields)
}
//------------------------------------------------------------------------------
// This function tries to count the number of atoms in the PDB.
// If it cannot it will err.
fn count_pdb_atoms(filename: &str) -> Result<(usize,usize),CluEError> {

   let mut count = 0;
   let mut model_count = 0;
   let mut increment = 1;
   let file = match File::open(filename){
     Ok(file) => file,
     Err(err) => return Err(CluEError::CannotOpenFile(
         filename.to_string(), err.to_string())),
   };
   let lines = std::io::BufReader::new(file).lines();
   for line_result in lines {
     let line = match line_result{
       Ok(line) => line,
       Err(err) => return Err(CluEError::CannotReadFile(
           filename.to_string(), err.to_string())),
     };
     if line.starts_with("MODEL"){
       model_count += 1;
     }else if line.starts_with("ENDMDL"){
       increment = 0;
     }else if line.starts_with("ATOM") || line.starts_with("HETATM") {
       count += increment;
     }
   }

   if model_count==0{
     model_count += 1;
   }
   Ok((count,model_count))
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
impl Structure{
  /// This function writes a `Structure` in PDB format.
  pub fn write_pdb(&self,filename: &str) -> Result<(),CluEError>{

    let n_active = self.number_active();

    let pdb_chars_per_line = 80;
    let bytes_per_char = 32;
    let n_bytes = (n_active +1)*pdb_chars_per_line*bytes_per_char;

    let file = match File::create(filename){
      Ok(file) => file,
      Err(err) => return Err(CluEError::CannotCreateFile(
          filename.to_string(), err.to_string())),
    };
    let mut stream = BufWriter::with_capacity(n_bytes,file);

    let pdb_central_str = self.get_central_particle_pdb_string()?;

    if let Err(err) = stream.write_all(pdb_central_str.as_bytes()){
      return Err(CluEError::CannotWriteFile(filename.to_string(),
            err.to_string()));
    }

    let mut serial_num = 1;
    let mut line  = String::new();
    for particle in self.bath_particles.iter(){
      if !particle.active {continue;}
      self.set_bath_particle_pdb_string(&mut line, particle, &mut serial_num)?;

      
      let stream_result = stream.write_all(line.as_bytes());
      if let Err(err) = stream_result{
        return Err(CluEError::CannotWriteFile(filename.to_string(),
              err.to_string()));
      }
      

    }

    let stream_result = stream.flush();
    if let Err(err) = stream_result{
      return Err(CluEError::CannotWriteFile(filename.to_string(),
            err.to_string()));
    }

    Ok(())
  }
  //----------------------------------------------------------------------------
  /// This function writes the primary cell of a `Structure` in PDB format:
  /// a `CRYST1` record of the unit cell (`cryst1_record()`), if the 
  /// structure has one, the central spin (serial 0), every particle of the
  /// primary cell, active or not (serials 1, 2, ...), and `CONECT` records
  /// for the bonds of `Structure::connections` between the written 
  /// particles; each bond is listed from both of its atoms. The central
  /// spin has no `CONECT` record.
  /// The `CRYST1` record always names the space group P 1, and the file has
  /// no `REMARK 290 SMTRY` records, so that reading it again gives the 
  /// particles of the simulation without an expansion: for a structure 
  /// expanded to P 1 (`Structure::symmetry_expanded`), the primary cell 
  /// holds every symmetry image, so the file is the P 1 unit cell; for a
  /// structure that was not expanded, it holds the atoms of the file.
  /// The PDB format has five columns for serial numbers: with more than 
  /// 99 999 particles, no `CONECT` record is written and a message is 
  /// printed.
  pub fn write_primary_cell_pdb(&self, filename: &str) 
    -> Result<(),CluEError>
  {
    self.write_primary_cell_pdb_with_serial_limit(filename, PDB_MAX_ATOMS)
  }
  //----------------------------------------------------------------------------
  // This function writes the primary cell as `write_primary_cell_pdb()`, 
  // with the largest serial of the CONECT records `max_serial`.
  fn write_primary_cell_pdb_with_serial_limit(&self, filename: &str, 
      max_serial: usize) -> Result<(),CluEError>
  {
    // A particle without a cell ID is treated as being in the primary cell,
    // as in gro_string().
    let primary_indices = (0..self.number())
      .filter(|&idx| self.cell_ids.get(idx).is_none_or(|&id| id == 0))
      .collect::<Vec::<usize>>();

    let pdb_chars_per_line = 81;
    let mut pdb = String::with_capacity(
        (2*primary_indices.len() + 2)*pdb_chars_per_line);

    match self.cryst1_record(){
      Ok(Some(record)) => pdb.push_str(&record),
      Ok(None) => (),
      Err(reason) => clue_println!("{} has no CRYST1 record: {}.", filename,
          reason),
    }

    pdb.push_str(&self.get_central_particle_pdb_string()?);

    // The serial of each written particle, by bath index.
    let mut serials = vec![None; self.number()];
    let mut serial_num = 1;
    let mut line = String::new();
    for &idx in primary_indices.iter(){
      serials[idx] = Some(serial_num);
      self.set_bath_particle_pdb_string(&mut line, &self.bath_particles[idx],
          &mut serial_num)?;
      pdb.push_str(&line);
    }

    if primary_indices.len() > max_serial{
      clue_println!("{} has {} atoms, more than the {} serial numbers of the \
PDB format; no CONECT records were written.", filename, 
          primary_indices.len(), max_serial);
    }else{
      const BONDS_PER_LINE: usize = 4;
      for &idx in primary_indices.iter(){
        // The connections cover the particles that were read; copies of 
        // the unit cell have no stored bonds.
        if idx >= self.connections.len(){
          continue;
        }
        let Some(neighbors) = self.connections.get_neighbors(idx) else{
          continue;
        };
        let Some(serial) = serials[idx] else{
          continue;
        };
        let bonded = neighbors.iter()
          .filter_map(|&neighbor| serials.get(neighbor).copied().flatten())
          .collect::<Vec::<usize>>();
        for chunk in bonded.chunks(BONDS_PER_LINE){
          pdb.push_str(&format!("CONECT{: >5}", serial));
          for bonded_serial in chunk.iter(){
            pdb.push_str(&format!("{: >5}", bonded_serial));
          }
          pdb.push('\n');
        }
      }
    }

    let mut file = match File::create(filename){
      Ok(file) => file,
      Err(err) => return Err(CluEError::CannotCreateFile(
          filename.to_string(), err.to_string())),
    };
    if let Err(err) = file.write_all(pdb.as_bytes()){
      return Err(CluEError::CannotWriteFile(filename.to_string(),
            err.to_string()));
    }
    Ok(())
  }
  //----------------------------------------------------------------------------
  // This function returns the CRYST1 record of the unit cell 
  // `Structure::cell_edges`, with the cell lengths (A) and angles (degrees)
  // and the space group P 1 (Z = 1), whatever the space group of the
  // structure file: the written particles are those of the simulation (all
  // symmetry images for a structure expanded to P 1, only the atoms of the
  // file for one that was not expanded), so reading the file again gives
  // the same particles.
  // It returns `Ok(None)` for a structure without a unit cell, and the 
  // reason as `Err` if the record cannot describe the cell: edges that do 
  // not follow the PDB orthogonalisation (a along x, b in the xy plane, 
  // `cell_edges_from_parameters()`), in which the coordinates are written.
  // https://www.wwpdb.org/documentation/file-format-content/format33/sect8.html
  fn cryst1_record(&self) -> Result<Option<String>,String>{
    let [a, b, c] = match self.cell_edges.as_slice(){
      [] => return Ok(None),
      [a, b, c] => [a, b, c],
      edges => return Err(format!("the unit cell has {} edges", 
            edges.len())),
    };

    // The written coordinates are in the frame of the structure file;
    // the cell lengths and angles describe the same cell only in the PDB 
    // orthogonalisation.
    const FRAME_TOLERANCE: f64 = 1e-9;
    if a.y().abs() > FRAME_TOLERANCE*a.norm() 
      || a.z().abs() > FRAME_TOLERANCE*a.norm()
      || b.z().abs() > FRAME_TOLERANCE*b.norm()
    {
      return Err("the cell edges are not in the PDB orthogonalisation \
(a along x, b in the xy plane)".to_string());
    }

    // The file holds the particles of the simulation and no symmetry
    // operators, so its space group is P 1 whatever the space group of the
    // structure file: another symbol would make a reader expand the
    // particles again.
    let angle = |u: &Vector3D, v: &Vector3D|
      (u.dot(v)/(u.norm()*v.norm())).clamp(-1.0, 1.0).acos()
      *180.0/crate::physical_constants::PI;
    Ok(Some(format!("CRYST1{:9.3}{:9.3}{:9.3}{:7.2}{:7.2}{:7.2} {:<11}{:>4}\n",
        a.norm()/ANGSTROM, b.norm()/ANGSTROM, c.norm()/ANGSTROM,
        angle(b, c), angle(a, c), angle(a, b), "P 1", 1)))
  }
//------------------------------------------------------------------------------
//------------------------------------------------------------------------------
// This function write the central particle in PDB format.
fn get_central_particle_pdb_string(&self) 
  -> Result<String,CluEError>
{
  let pdb_str: String;

  // Write coordinate lines.
  if let Some(central_particle) = &self.central_particle{
    let det_isotope_str = &central_particle.isotope.to_string();

    let serial = format!("{: >5}", 0.to_string());
    let name =  format!(" {: <4}",det_isotope_str);
    let alt_loc = " ".to_string();
    let res_name = String::from("CEN");
    let chain_id = "  ".to_string();
    let res_seq = format!("{: >4}",0);
    let icode = "    ".to_string();
    let Some(r) = central_particle.weighted_coordinates.weighted_mean() else{
      return Err(CluEError::InvalidSpinGridWeights(
            central_particle.weighted_coordinates.weights.iter().fold(0.0, |sum, w| sum + w)));
    };
    let r0 = &self.pdb_origin;
    let x = format!("{: >8}",
      ((r[0] -r0.x())/ANGSTROM).to_string().substring(0,7));
    let y = format!("{: >8}",
      ((r[1]-r0.y())/ANGSTROM).to_string().substring(0,7));
    let z = format!("{: >8}",
      ((r[2]-r0.z())/ANGSTROM).to_string().substring(0,7));
    let occupancy = "  1.00";
    let temp_factor = "  0.00";
    let element =  format!("          {: >2}",det_isotope_str);
    pdb_str = format!("HETATM{}{}{}{}{}{}{}{}{}{}{}{}{}\n"
        ,serial, name, alt_loc, res_name, chain_id,
        res_seq, icode, x, y, z,
        occupancy, temp_factor, element);

    
  }else{
    pdb_str = String::new();
  }
  Ok(pdb_str)
}  
//------------------------------------------------------------------------------
// This function sets 'line' and a PDB formated line for a `Particle`.
// Serials above 99 999 are written modulo 100 000, and residue sequence
// numbers above 9999 modulo 10000.
fn set_bath_particle_pdb_string(&self, line: &mut String, particle: &Particle, 
    serial_num: &mut usize) 
  -> Result<(),CluEError>
{

  // Five columns: larger serials wrap, as other programs write them, so 
  // that the later columns stay in place.
  let serial = format!("{: >5}", *serial_num % (PDB_MAX_ATOMS + 1));
  let name = format!(" {: <4}",particle.element.to_string());
  let alt_loc = " ".to_string();
  let res_name: String;
  if let Some(res) = &particle.residue{
    res_name = format!("{: >3}",res);
  }else{
    res_name = "UNK".to_string();
  }
  let chain_id = "  ".to_string();
  let res_seq: String;
  if let Some(res_seq_num) = particle.residue_sequence_number{
    // Four columns: larger numbers wrap, as other programs write them, so 
    // that the later columns stay in place.
    res_seq = format!("{: >4}",
        res_seq_num as usize % (PDB_MAX_RESIDUE_SEQUENCE_NUMBER + 1));
  }else{
    res_seq = "   0".to_string();
  }
  let icode = "    ".to_string();
  let r = &particle.coordinates - &self.pdb_origin;
  let x = format!("{: >8}",
      (r.x()/ANGSTROM).to_string().substring(0,7));
  let y = format!("{: >8}",
      (r.y()/ANGSTROM).to_string().substring(0,7));
  let z = format!("{: >8}",
      (r.z()/ANGSTROM).to_string().substring(0,7));

  let occupancy = "  1.00";
  let temp_factor = "  0.00";
  let element = format!("          {: >2}",particle.element.to_string());

  *line = format!("HETATM{}{}{}{}{}{}{}{}{}{}{}{}{}\n"
      ,serial, name, alt_loc, res_name, chain_id,
      res_seq, icode, x, y, z,
      occupancy, temp_factor, element);

  *serial_num += 1;


  Ok(())
}
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[cfg(test)]
mod tests {
  use super::*;
  // Residue numbers in file order, serials of the file.
  const SEQUENTIAL_RESIDUES: ReaderSettings = ReaderSettings{
    residue_numbering: ResidueNumbering::Sequential,
    serial_numbering: SerialNumbering::File, replace_file_bonds: false};
  // Serials in file order, residue numbers of the file, bonds of the file 
  // kept.
  const SEQUENTIAL_SERIALS: ReaderSettings = ReaderSettings{
    residue_numbering: ResidueNumbering::File,
    serial_numbering: SerialNumbering::Sequential, replace_file_bonds: false};
  //----------------------------------------------------------------------------
  // This function parses a connections data line, whose fields must all be
  // decimal numbers.
  fn parse_connections_line(conect_line: &str) 
    -> Result<Vec::<u32>,CluEError>
  {
    conect_fields(conect_line)?.iter()
      .map(|field| field.parse::<u32>()
          .map_err(|_| CluEError::CannotParseLine(conect_line.to_string())))
      .collect()
  }
  //----------------------------------------------------------------------------
  // This function writes a CRYST1 line in the PDB format.
  fn cryst1_line(edges: [f64;3], angles: [f64;3], space_group: &str) 
    -> String
  {
    format!("CRYST1{:9.3}{:9.3}{:9.3}{:7.2}{:7.2}{:7.2} {:<11}{:>4}",
        edges[0], edges[1], edges[2], angles[0], angles[1], angles[2],
        space_group, 1)
  }
  //----------------------------------------------------------------------------
  // This function writes an ATOM line in the PDB format, with the atom name 
  // `name` (columns 13-16) and the element `element` (columns 77-78).
  fn atom_line(name: &str, element: &str) -> String{
    assert_eq!(name.len(),4);
    assert_eq!(element.len(),2);
    format!("ATOM  {:>5} {}{}{:>3} {}{:>4}{}   {:>8.3}{:>8.3}{:>8.3}\
{:>6.2}{:>6.2}          {}",
        7, name, " ", "SOL", "A", 12, " ", 1.0, -2.5, 30.25, 1.0, 0.0, element)
  }
  //----------------------------------------------------------------------------
  // This function writes a water oxygen ATOM line in the PDB format, with the
  // serial number `serial` (wrapped after 99999, as some programs write it),
  // the chain ID `chain_id` (column 22), and the residue sequence number 
  // columns `residue` (columns 23-26).
  fn numbered_atom_line(serial: usize, chain_id: &str, residue: &str) 
    -> String
  {
    assert_eq!(chain_id.len(),1);
    assert_eq!(residue.len(),4);
    format!("ATOM  {:>5} {}{}{:>3} {}{}{}   {:>8.3}{:>8.3}{:>8.3}\
{:>6.2}{:>6.2}          {}",
        serial % 100_000, " OW ", " ", "SOL", chain_id, residue, " ", 
        1.0, -2.5, 30.25, 1.0, 0.0, " O")
  }
  //----------------------------------------------------------------------------
  // This function writes `lines` to a temporary PDB file named after `label`,
  // reads model `target_model` with `parse_pdb`, removes the file, and 
  // returns the result.
  fn parse_pdb_lines(lines: &[String], label: &str, target_model: usize)
    -> Result<Structure,CluEError>
  {
    read_pdb_lines(lines, label, target_model, ReaderSettings::default())
  }
  //----------------------------------------------------------------------------
  // This function reads `lines` as `parse_pdb_lines()` does, with the 
  // reader settings `settings`.
  fn read_pdb_lines(lines: &[String], label: &str, target_model: usize,
      settings: ReaderSettings) -> Result<Structure,CluEError>
  {
    let filename = write_temporary_pdb(lines, label);
    let result = read_pdb(&filename, target_model, settings)
      .and_then(|raw| raw.into_structure(DEFAULT_SITE_TOLERANCE));
    std::fs::remove_file(&filename).unwrap();
    result
  }
  //----------------------------------------------------------------------------
  // This function writes `lines` to a temporary PDB file named after `label`
  // and returns its name.
  fn write_temporary_pdb(lines: &[String], label: &str) -> String{
    let filename = std::env::temp_dir().join(format!(
          "clue_oxide_test_{}_{}.pdb", label, std::process::id()));
    std::fs::write(&filename, lines.join("\n")).unwrap();
    filename.to_str().unwrap().to_string()
  }
  //----------------------------------------------------------------------------
  // This function returns a HETATM line with the serial `serial`, the atom
  // name `name` (columns 13-16), the alternate location `alt_loc`, the 
  // residue name `residue`, the chain ID `chain_id`, the residue sequence 
  // number `number` (columns 23-26), and the element `element`; without
  // element columns if `element` is empty.
  fn residue_atom_line(serial: usize, name: &str, alt_loc: &str, 
      residue: &str, chain_id: &str, number: &str, element: &str) -> String
  {
    assert_eq!(name.len(), 4);
    assert_eq!(number.len(), 4);
    let line = format!("HETATM{:>5} {}{:1}{:>3} {:1}{}    {:>8.3}{:>8.3}\
{:>8.3}{:>6.2}{:>6.2}          {:>2}", serial, name, alt_loc, residue,
        chain_id, number, serial as f64, 0.0, 0.0, 1.0, 0.0, element);
    if element.is_empty(){ line[..66].to_string() }else{ line }
  }
  //----------------------------------------------------------------------------
  // This function returns the residue sequence numbers of the particles of
  // `structure`.
  fn residue_numbers(structure: &Structure) -> Vec::<Option<u32>>{
    structure.bath_particles.iter().map(|p| p.residue_sequence_number)
      .collect()
  }
  //----------------------------------------------------------------------------
  // This function returns an `AtomNameContext` for files whose atom names
  // follow the PDB layout, without single-atom residues.
  fn layout_context() -> AtomNameContext{
    AtomNameContext{names_follow_layout: true, 
      residue_sizes: HashMap::<String,usize>::new(), sequential: None}
  }
  //----------------------------------------------------------------------------
  // This function writes an ATOM line without element columns, with the
  // atom name `name` (columns 13-16), residue name `residue`, and residue 
  // sequence number `residue_number`.
  fn atom_line_without_element(serial: usize, name: &str, residue: &str, 
      residue_number: usize) -> String
  {
    assert_eq!(name.len(),4);
    format!("ATOM  {:>5} {} {:>3} A{:>4}    {:>8.3}{:>8.3}{:>8.3}\
{:>6.2}{:>6.2}",
        serial, name, residue, residue_number, 1.0, -2.5, 30.25, 1.0, 0.0)
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_atom_line_columns(){
    let line = atom_line(" OW ", " O");
    assert_eq!(line.len(),78);
    let particle = parse_atom_line(&line, &layout_context(), 0).unwrap();
    assert_eq!(particle.element, Element::Oxygen);
    assert_eq!(particle.serial, Some(7));
    assert_eq!(particle.name, Some("OW".to_string()));
    assert_eq!(particle.residue, Some("SOL".to_string()));
    assert_eq!(particle.chain_id, Some("A".to_string()));
    assert_eq!(particle.residue_sequence_number, Some(12));
    assert_eq!(particle.coordinates, 
        Vector3D::from([1.0, -2.5, 30.25]).scale(ANGSTROM));
    // Column 17 (altLoc) is blank: no alternate location.
    assert_eq!(&line[16..17], " ");
    assert_eq!(particle.alt_loc, None);
    let mut with_alt_loc = line.clone();
    with_alt_loc.replace_range(16..17, "B");
    let particle = parse_atom_line(&with_alt_loc, &layout_context(), 0)
      .unwrap();
    assert_eq!(particle.alt_loc, Some("B".to_string()));
    assert_eq!(particle.residue, Some("SOL".to_string()));

    // The element is in column 77 and trailing spaces are removed.
    let line = atom_line(" CA ", "C ");
    let line = line.trim_end();
    assert_eq!(line.len(),77);
    assert_eq!(parse_atom_line(line, &layout_context(), 0).unwrap().element, 
        Element::Carbon);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_lines_that_are_too_short(){
    // Lines that are too short are errors rather than panics.
    let line = atom_line(" OW ", " O");
    for n in [10, 30, 50]{
      assert!(matches!(parse_atom_line(&line[..n], &layout_context(), 0),
            Err((CluEError::CannotParseLine(_),_))));
    }
    let line = cryst1_line([50.0, 60.0, 70.0], [90.0, 90.0, 90.0], "P 1");
    assert!(matches!(parse_crystal_line(&line[..40]),
          Err(CluEError::CannotParseLine(_))));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_lines_with_non_ascii_characters(){
    // Fixed columns that split characters are errors rather than panics.
    // The two-byte character Å replaces column 12, so that the atom name 
    // (columns 13-16) starts in the middle of it.
    let line = atom_line(" OW ", " O");
    let line = format!("{}Å{}",&line[..11],&line[12..]);
    assert!(parse_atom_line(&line, &layout_context(), 0).is_err());
    // Å replaces column 15, so that the edge a (columns 7-15) ends in the 
    // middle of it.
    let line = cryst1_line([50.0, 60.0, 70.0], [90.0, 90.0, 90.0], "P 1");
    let line = format!("{}Å{}",&line[..14],&line[15..]);
    assert!(parse_crystal_line(&line).is_err());
    // The second serial (columns 12-16) ends in the middle of Å.
    assert!(parse_connections_line("CONECT    1    Å").is_err());
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_atom_line_upper_case_elements(){
    // PDB files write element symbols in upper case.
    for (symbol, element) in [(" C", Element::Carbon), ("FE", Element::Iron),
        ("NA", Element::Sodium), ("CL", Element::Chlorine), 
        ("ZN", Element::Zinc), ("Fe", Element::Iron)]
    {
      let line = atom_line(" X  ", symbol);
      assert_eq!(parse_atom_line(&line, &layout_context(), 0).unwrap().element,
          element);
    }
    // Virtual sites are not elements.
    for symbol in ["Mw","MW"," M"]{
      let line = atom_line("MW  ", symbol);
      assert!(matches!(parse_atom_line(&line, &layout_context(), 0),
            Err((CluEError::CannotParseElement(_),Some(7)))));
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_atom_line_element_from_name(){
    // Without element columns, the element is read from the atom name, 
    // where it is right-justified in columns 13-14.
    for (name, element) in [(" CA ", Element::Carbon), ("CA  ", Element::Calcium),
        ("FE  ", Element::Iron), ("1HB ", Element::Hydrogen), 
        (" HW1", Element::Hydrogen), ("HW1 ", Element::Hydrogen),
        (" OW ", Element::Oxygen), ("HG21", Element::Hydrogen),
        ("HD11", Element::Hydrogen)]
    {
      let line = atom_line(name, "  ");
      for line in [&line[..66], line.as_str()]{
        assert_eq!(parse_atom_line(line, &layout_context(), 0).unwrap().element,
            element, "{}", name);
      }
    }
    let line = atom_line("MW  ", "  ");
    assert!(matches!(parse_atom_line(&line[..66], &layout_context(), 0),
          Err((CluEError::CannotParseElement(_),Some(7)))));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_element_symbol_from_atom_name_rules(){
    // (name, only atom in its residue, names follow the layout, element, 
    // other element)
    for (name, single, layout, symbol, other) in [
      // Rule 1: right-justified element.
      (" CA ", false, false, Some("C"), None),
      ("1HB ", false, true, Some("H"), None),
      ("    ", false, true, None, None),
      // Rule 2: one letter followed by something else.
      ("C1  ", false, true, Some("C"), None),
      ("O   ", false, false, Some("O"), None),
      // Rule 3: case as written.
      ("Cl1 ", false, false, Some("Cl"), None),
      ("Fe  ", false, true, Some("Fe"), None),
      // Rule 4: single-atom residues.
      ("CA  ", true, false, Some("Ca"), None),
      ("CL  ", true, false, Some("Cl"), None),
      ("HG  ", true, true, Some("Hg"), None),
      // Rule 5: hydrogen.
      ("HG  ", false, true, Some("H"), Some("Hg")),
      ("HE  ", false, false, Some("H"), Some("He")),
      ("HO  ", false, true, Some("H"), Some("Ho")),
      ("HG21", false, true, Some("H"), None),
      ("HD  ", false, true, Some("H"), None),
      // Rule 6: names that do not follow the layout.
      ("CA  ", false, false, Some("C"), Some("Ca")),
      ("NE  ", false, false, Some("N"), Some("Ne")),
      ("CL1 ", false, false, Some("C"), Some("Cl")),
      ("LI1 ", false, false, Some("Li"), None),
      // Rule 7: names that follow the layout.
      ("CA  ", false, true, Some("Ca"), Some("C")),
      ("CL1 ", false, true, Some("Cl"), Some("C")),
      ("NZ  ", false, true, Some("N"), None),
      // Names starting with D are read as deuterium.
      ("DC1 ", false, true, Some("D"), None),
      // No element.
      ("MW  ", false, true, None, None),
      ("LP1 ", false, false, None, None),
      // Synthetic elements only for single-atom residues.
      ("OG  ", false, false, Some("O"), None),
      ("SG  ", false, true, Some("S"), None),
      ("HS  ", false, true, Some("H"), None),
      ("PU  ", false, true, Some("P"), None),
      ("PU  ", true, true, Some("Pu"), None),
      ("*X  ", false, true, None, None),
    ]{
      assert_eq!(element_symbol_from_atom_name(name, single, layout),
          (symbol.map(|s| s.to_string()), other.map(|s| s.to_string())),
          "{:?}", (name, single, layout));
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_pdb_elements_from_names(){
    // (residue, residue number, atom name, element), in a file whose names 
    // do not follow the layout and in one whose names do.
    let left_justified = [
      ("ALA", 1, "N   ", Element::Nitrogen),
      ("ALA", 1, "CA  ", Element::Carbon),
      ("ALA", 1, "C   ", Element::Carbon),
      ("ALA", 1, "O   ", Element::Oxygen),
      ("ALA", 1, "CB  ", Element::Carbon),
      ("SER", 2, "OG  ", Element::Oxygen),
      ("SER", 2, "HG  ", Element::Hydrogen),
      ("LIG", 3, "C1  ", Element::Carbon),
      ("LIG", 3, "CL1 ", Element::Carbon),
      ("CA",  4, "CA  ", Element::Calcium),
    ];
    let pdb_layout = [
      ("ALA", 1, " N  ", Element::Nitrogen),
      ("ALA", 1, " CA ", Element::Carbon),
      ("ALA", 1, " C  ", Element::Carbon),
      ("ALA", 1, " O  ", Element::Oxygen),
      ("ALA", 1, " CB ", Element::Carbon),
      ("SER", 2, " OG ", Element::Oxygen),
      ("SER", 2, "HG  ", Element::Hydrogen),
      ("LIG", 3, " C1 ", Element::Carbon),
      ("LIG", 3, "CL1 ", Element::Chlorine),
      ("CA",  4, "CA  ", Element::Calcium),
    ];
    for (label, atoms) in [("left_justified", left_justified), 
        ("pdb_layout", pdb_layout)]
    {
      let lines = atoms.iter().enumerate()
        .map(|(ii, (residue, number, name, _))| 
            atom_line_without_element(ii + 1, name, residue, *number))
        .collect::<Vec::<String>>();
      let structure = parse_pdb_lines(&lines, label, 0).unwrap();
      let elements = structure.bath_particles.iter()
        .map(|p| p.element).collect::<Vec::<Element>>();
      let expected = atoms.iter()
        .map(|(_, _, _, element)| *element).collect::<Vec::<Element>>();
      assert_eq!(elements, expected, "{}", label);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_elements_from_names_message(){
    assert_eq!(elements_from_names_message(&ElementsFromNames::new()), None);

    let mut elements_from_names = ElementsFromNames::new();
    for (residue, name, symbol, other, n) in [
      ("ALA", "CA", "C", Some("Ca"), 5),
      ("ALA", "N", "N", None, 5),
      ("SER", "HG", "H", Some("Hg"), 2),
      ("DRU", "DC1", "D", None, 1),
    ]{
      elements_from_names.insert(
          (residue.to_string(), name.to_string(), symbol.to_string()),
          (other.map(|s| s.to_string()), n));
    }
    let message = elements_from_names_message(&elements_from_names).unwrap();
    let lines = message.lines().collect::<Vec::<&str>>();
    assert_eq!(lines[0], "Element symbols were taken from the atom names for \
13 atoms, since their element columns (77-78) are blank: 5 C, 3 H, 5 N.");
    assert!(lines[1].starts_with("Check these atom names"));
    // Names that cannot denote another element are not listed.
    let rows = lines[2..].iter()
      .map(|line| line.split_whitespace().collect::<Vec::<&str>>())
      .collect::<Vec::<Vec::<&str>>>();
    assert_eq!(rows, vec![
        vec!["residue", "name", "element", "atoms", "note"],
        vec!["ALA", "CA", "C", "5", "could", "be", "Ca"],
        vec!["DRU", "DC1", "H", "1", "read", "as", "D:", "hydrogen,", 
          "starting", "as", "1H"],
        vec!["SER", "HG", "H", "2", "could", "be", "Hg"],
    ]);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_central_particle_pdb_string_at_weighted_mean(){
    // The central spin is written at the weighted mean of its grid,
    // in the frame of the structure file.
    use crate::config::{Config, CentralSpinCoordinates};
    use crate::integration_grid::IntegrationGrid;
    use rand::SeedableRng;
    let mut grid = IntegrationGrid::new(3);
    grid.push(vec![36.0e-10, 37.0e-10, 38.0e-10], 0.9).unwrap();
    grid.push(vec![46.0e-10, 37.0e-10, 38.0e-10], 0.1).unwrap();
    let mut config = Config::new();
    config.central_spin_position = Some(
        CentralSpinCoordinates::ProbabilityDistribution(grid));
    config.set_defaults().unwrap();
    let mut structure = parse_pdb("./assets/TEMPO.pdb",0).unwrap();
    let mut rng = rand_chacha::ChaCha20Rng::seed_from_u64(0);
    structure.build_primary_structure(&mut rng,&config).unwrap();

    let line = structure.get_central_particle_pdb_string().unwrap();
    let xyz = [&line[30..38], &line[38..46], &line[46..54]].map(|s| 
        s.trim().parse::<f64>().unwrap());
    for (x, expected) in xyz.iter().zip([37.0, 37.0, 38.0]){
      assert!((x - expected).abs() < 1e-3, "{}", line);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_hydrogen_isotope_symbols(){
    // D and T are read as hydrogen, starting as 1H, and are counted.
    let text = std::fs::read_to_string("./assets/TEMPO.pdb").unwrap();
    let mut n_h = 0;
    let lines = text.lines().map(|line|{
      if line.starts_with("ATOM") && line.len() >= 78 
        && line[76..78].trim() == "H"
      {
        n_h += 1;
        let symbol = if n_h == 1 {" T"} else {" D"};
        format!("{}{}{}", &line[..76], symbol, &line[78..])
      }else{
        line.to_string()
      }
    }).collect::<Vec::<String>>();
    assert_eq!(n_h, 18);
    let filename = std::env::temp_dir().join(format!(
          "clue_oxide_test_tempo_dt_{}.pdb", std::process::id()));
    std::fs::write(&filename, lines.join("\n")).unwrap();
    let filename = filename.to_str().unwrap().to_string();

    let particle_map = parse_atoms(&filename, 29, 0, ReaderSettings::default())
      .unwrap();
    assert_eq!(particle_map.hydrogen_symbol_counts, [17,1]);
    let structure = parse_pdb(&filename,0).unwrap();
    std::fs::remove_file(&filename).unwrap();
    let hydrogens = structure.bath_particles.iter()
      .filter(|p| p.element == Element::Hydrogen).collect::<Vec::<_>>();
    assert_eq!(hydrogens.len(), 18);
    assert!(hydrogens.iter().all(|p| p.isotope == Isotope::Hydrogen1));

    // A deuteron named in the atom name, without element columns.
    let line = atom_line(" D1 ", "  ");
    assert_eq!(element_symbol_of_atom_line(&line[..66], &layout_context(), 0),
        Ok(ElementSymbol{symbol: Some("D".to_string()), from_name: true,
          other: None}));
    assert_eq!(parse_atom_line(&line[..66], &layout_context(), 0).unwrap()
      .element, 
        Element::Hydrogen);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_filter_missing_residue_sequence_number(){
    // parse_atom_line reads a residue sequence number that is not a number,
    // as in hybrid-36, as missing, so it is not selected by 
    // residue_sequence_numbers. (parse_atoms rejects files with such
    // numbers, see check_residue_number.)
    use crate::structure::particle_filter::ParticleFilter;
    let line = atom_line(" OW ", " O");
    let line = format!("{}A000{}", &line[..22], &line[26..]);
    let particle = parse_atom_line(&line, &layout_context(), 0).unwrap();
    assert_eq!(particle.residue_sequence_number, None);

    let mut structure = Structure::new(vec![particle], 
        AdjacencyList::with_capacity(1), Vec::<Vector3D>::new());
    structure.primary_cell_indices = vec![0];
    structure.cell_indices = vec![vec![Some(0)]];
    structure.cell_ids = vec![0];

    let mut filter = ParticleFilter::new();
    filter.residue_sequence_numbers = vec![1];
    assert!(filter.filter(&structure).is_empty());

    let mut filter = ParticleFilter::new();
    filter.not_residue_sequence_numbers = vec![1];
    assert_eq!(filter.filter(&structure), vec![0]);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_pdb_fields_unchanged(){
    // Files with element columns are read as the columns specify.
    for filename in ["./assets/TEMPO.pdb", "./assets/water_gly_20pc_vol.pdb"]{
      let structure = parse_pdb(filename,0).unwrap();
      let text = std::fs::read_to_string(filename).unwrap();
      let lines = text.lines()
        .filter(|l| l.starts_with("ATOM") || l.starts_with("HETATM"))
        .filter(|l| Element::from(l[76..78].trim()).is_ok())
        .collect::<Vec::<&str>>();
      assert_eq!(lines.len(), structure.bath_particles.len());
      for (line, particle) in lines.iter().zip(structure.bath_particles.iter()){
        assert_eq!(particle.element, Element::from(line[76..78].trim()).unwrap());
        assert_eq!(particle.serial, line[6..11].trim().parse::<u32>().ok());
        assert_eq!(particle.name.as_deref(), Some(line[12..16].trim()));
        assert_eq!(particle.residue.as_deref(), Some(line[17..20].trim()));
        assert_eq!(particle.chain_id.as_deref(), Some(&line[21..22]));
        assert_eq!(particle.residue_sequence_number, 
            line[22..26].trim().parse::<u32>().ok());
        let r = Vector3D::from([
            line[30..38].trim().parse::<f64>().unwrap(),
            line[38..46].trim().parse::<f64>().unwrap(),
            line[46..54].trim().parse::<f64>().unwrap()]).scale(ANGSTROM);
        assert_eq!(particle.coordinates, r);
      }
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_crystal_line_space_group(){
    let edges = [50.0, 60.0, 70.0];
    let angles = [90.0, 90.0, 90.0];
    for (space_group, expected) in [("P 21 21 21", Some("P 21 21 21")),
        ("P 1", Some("P 1")), ("", None)]
    {
      let line = cryst1_line(edges, angles, space_group);
      let (cell_edges, sg) = parse_crystal_line(&line).unwrap();
      assert_eq!(sg, expected.map(|s| s.to_string()));
      assert_eq!(cell_edges, vec![
          Vector3D::from([50.0, 0.0, 0.0]).scale(ANGSTROM),
          Vector3D::from([0.0, 60.0, 0.0]).scale(ANGSTROM),
          Vector3D::from([0.0, 0.0, 70.0]).scale(ANGSTROM),
      ]);
    }

    let structure = parse_pdb("./assets/TEMPO.pdb",0).unwrap();
    assert_eq!(structure.space_group, Some("P 1".to_string()));
    let structure = parse_pdb("./assets/water_gly_20pc_vol.pdb",0).unwrap();
    assert_eq!(structure.space_group, None);
    assert_eq!(structure.cell_offsets.len(), 3);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_crystal_line_without_unit_cell(){
    // The placeholder cell of structures without a unit cell, 
    // and cells without volume, are ignored.
    for (edges, angles) in [
      ([1.0, 1.0, 1.0], [90.0, 90.0, 90.0]),
      ([0.0, 0.0, 0.0], [90.0, 90.0, 90.0]),
      ([10.0, 10.0, 10.0], [90.0, 90.0, 180.0]),
    ]{
      let line = cryst1_line(edges, angles, "P 1");
      let (cell_edges, space_group) = parse_crystal_line(&line).unwrap();
      assert!(cell_edges.is_empty(), "{}", line);
      assert_eq!(space_group, Some("P 1".to_string()));
    }
  }
  #[test]
  fn test_parse_pdb_water(){
    let filename = "./assets/water.pdb";
    let structure = parse_pdb(filename,0).unwrap();
    assert_eq!(structure.bath_particles.len(),3);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_pdb_tempo_wat_gly_7nm(){
    // n    : Molecules    : Hydrons 
    // 1    : TEMPO        :    18
    // 1500 : glycerols    : 12000
    // 7469 : waters       : 14938
    //
    // total hydrons =  26956.
    //
    let filename = "./assets/TEMPO_wat_gly_70A.pdb";
    let structure = parse_pdb(filename,0).unwrap();
    assert_eq!(structure.bath_particles.len(),43436);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_pdb_atom_limit(){
    // 100000 atoms in 5001 residues can be read with the serials of the 
    // file: 1, ..., 99999, and 0, where the serial wraps.
    let mut lines = (1..=PDB_MAX_RECORDS)
      .map(|ii| numbered_atom_line(ii, "A", &format!("{:>4}", ii/20 + 1)))
      .collect::<Vec::<String>>();
    let structure = parse_pdb_lines(&lines, "atom_limit_ok", 0).unwrap();
    assert_eq!(structure.bath_particles.len(), PDB_MAX_RECORDS);
    assert_eq!(structure.bath_particles[PDB_MAX_ATOMS - 1].serial,
        Some(PDB_MAX_ATOMS as u32));
    assert_eq!(structure.bath_particles[PDB_MAX_RECORDS - 1].serial, Some(0));

    // One more atom is an error, not a repeated serial, although its serial
    // is 1 again.
    lines.push(numbered_atom_line(PDB_MAX_RECORDS + 1, "A", "5001"));
    let result = parse_pdb_lines(&lines, "atom_limit_err", 0);
    assert!(matches!(result, Err(CluEError::TooManyAtomsInPDB(_, max))
          if max == PDB_MAX_RECORDS));

    // With serials in file order, there is no limit: the atoms are numbered
    // 1, ..., 100001.
    let structure = read_pdb_lines(&lines, "atom_limit_sequential", 0, 
        SEQUENTIAL_SERIALS).unwrap();
    assert!(structure.bath_particles.iter().enumerate()
        .all(|(ii, p)| p.serial == Some(ii as u32 + 1)));
    assert_eq!(structure.bath_particles.len(), PDB_MAX_RECORDS + 1);

    // The limit applies to the selected model.
    let mut models = vec!["MODEL        1".to_string(), 
      numbered_atom_line(1, "A", "   1"), "ENDMDL".to_string(), 
      "MODEL        2".to_string()];
    models.extend(lines);
    models.push("ENDMDL".to_string());
    let structure = parse_pdb_lines(&models, "atom_limit_model_0", 0)
      .unwrap();
    assert_eq!(structure.bath_particles.len(), 1);
    let result = parse_pdb_lines(&models, "atom_limit_model_1", 1);
    assert!(matches!(result, Err(CluEError::TooManyAtomsInPDB(_, _))));
  }
  //----------------------------------------------------------------------------
  // This function returns `line` with the serial columns 7-11 replaced by
  // `serial` (five characters).
  fn with_serial(line: &str, serial: &str) -> String{
    assert_eq!(serial.len(), 5);
    format!("{}{}{}", &line[..6], serial, &line[11..])
  }
  //----------------------------------------------------------------------------
  // This function reads the `ParticleMap` of `lines` with the reader 
  // settings `settings`.
  fn particle_map_of_lines(lines: &[String], label: &str, 
      settings: ReaderSettings) -> Result<ParticleMap,CluEError>
  {
    let filename = write_temporary_pdb(lines, label);
    let result = parse_atoms(&filename, lines.len(), 0, settings);
    std::fs::remove_file(&filename).unwrap();
    result
  }
  //----------------------------------------------------------------------------
  // Serials of the file that repeat, a virtual site that shares a serial, 
  // and serials that are not decimal numbers: with the serials of the file,
  // these are errors that name structure.serials; with serials in file 
  // order, every ATOM/HETATM record is numbered 1, 2, ..., the virtual site
  // too, and the serials of the file are counted for the message.
  #[test]
  fn test_sequential_serials(){
    let line = |serial: usize, name: &str, element: &str| residue_atom_line(
        serial, name, "", "SOL", "A", "   1", element);
    let mut lines = vec![line(1, " OW ", "O"), line(2, " HW1", "H"),
      line(3, " HW2", "H"), line(1, " OW ", "O"), line(2, " HW1", "H"),
      line(3, " MW ", "MW")];
    for serial in ["A0000", "*****", "     "]{
      lines.push(with_serial(&line(4, " OW ", "O"), serial));
    }

    assert!(matches!(parse_pdb_lines(&lines, "serials_repeated_file", 0),
          Err(CluEError::DuplicateSerial(_, 1))));

    let structure = read_pdb_lines(&lines, "serials_repeated", 0, 
        SEQUENTIAL_SERIALS).unwrap();
    assert_eq!(structure.bath_particles.iter().map(|p| p.serial.unwrap())
        .collect::<Vec::<u32>>(), vec![1, 2, 3, 4, 5, 7, 8, 9]);
    // The residue numbers are not changed.
    assert!(structure.bath_particles.iter()
        .all(|p| p.residue_sequence_number == Some(1)));

    let renumbering = particle_map_of_lines(&lines, "serials_report", 
        SEQUENTIAL_SERIALS).unwrap().serial_renumbering.unwrap();
    // Serials 1, 2, and 3 repeat (3 by the virtual site); records 4-9 
    // differ from the file.
    assert_eq!((renumbering.n_records, renumbering.n_repeated, 
          renumbering.first_repeated, renumbering.n_without_file_serial,
          renumbering.n_differing, renumbering.first_differing),
        (9, 3, Some(1), 3, 6, Some(("1".to_string(), 4))));
    assert!(particle_map_of_lines(&lines[..3], "serials_report_file", 
        ReaderSettings::default()).unwrap().serial_renumbering.is_none());

    // With the serials of the file, a serial that is not a decimal number 
    // is an error that names the line.
    for serial in ["A0000", "*****", "     "]{
      let lines = vec![line(1, " OW ", "O"), 
        with_serial(&line(2, " HW1", "H"), serial)];
      let result = parse_pdb_lines(&lines, "serial_not_decimal", 0);
      assert!(matches!(result, Err(CluEError::SerialNotANumberInPDB(_, 2,
              ref written)) if *written == lines[1]), "{}", serial);
    }

    // A virtual site that shares a serial with an atom, before or after it:
    // an error with the serials of the file, read with serials in file 
    // order.
    for (lines, sequential_serial) in [
      (vec![line(1, " OW ", "O"), line(1, " MW ", "MW")], 1),
      (vec![line(1, " MW ", "MW"), line(1, " OW ", "O")], 2)]
    {
      assert!(matches!(parse_pdb_lines(&lines, "virtual_site_file", 0),
            Err(CluEError::DuplicateSerial(_, 1))));
      let structure = read_pdb_lines(&lines, "virtual_site", 0, 
          SEQUENTIAL_SERIALS).unwrap();
      assert_eq!(structure.bath_particles.len(), 1);
      assert_eq!(structure.bath_particles[0].serial, Some(sequential_serial));
    }
  }
  //----------------------------------------------------------------------------
  // In these asset files, the serials of the file are 1, 2, ... in file 
  // order, so structure.serials = "sequential" selects the same atoms; in 
  // water.pdb they start at 21030.
  #[test]
  fn test_sequential_serials_assets(){
    let renumbering = |filename: &str| {
      let (n_atoms, _) = count_pdb_atoms(filename).unwrap();
      parse_atoms(filename, n_atoms, 0, SEQUENTIAL_SERIALS).unwrap()
        .serial_renumbering.unwrap()
    };
    for filename in ["assets/1omp_K26R1_0.003228966616048703.pdb",
      "assets/TEMPO_3gly_1npr_50A.pdb", "assets/water_gly_20pc_vol.pdb"]
    {
      let report = renumbering(filename);
      assert!(report.n_records > 0, "{}", filename);
      assert_eq!((report.n_repeated, report.n_without_file_serial, 
            report.n_differing), (0, 0, 0), "{}", filename);
    }
    let report = renumbering("assets/water.pdb");
    assert_eq!((report.n_records, report.n_differing), (4, 4));
    assert_eq!(report.first_differing, Some(("21030".to_string(), 1)));
  }
  //----------------------------------------------------------------------------
  // With serials in file order, CONECT records that name only serials that
  // occur once are read; one that names a repeated serial, or has a field 
  // that is not a decimal number, is an error unless the bonds of the file
  // are replaced, and then it is skipped.
  #[test]
  fn test_sequential_serials_conect(){
    let atoms = vec![carbon_line(1, " C1 ", [0.0, 0.0, 0.0]),
      carbon_line(2, " C2 ", [1.5, 0.0, 0.0]),
      carbon_line(3, " C3 ", [3.0, 0.0, 0.0]),
      carbon_line(1, " C4 ", [4.5, 0.0, 0.0])];
    let replace = ReaderSettings{replace_file_bonds: true,
      ..SEQUENTIAL_SERIALS};
    let with_conect = |conect: &str| {
      let mut lines = atoms.clone();
      lines.push("CONECT    2    3".to_string());
      lines.push(conect.to_string());
      lines
    };

    // Unique serials: the bond 2-3 is read in both cases.
    let lines = with_conect("CONECT    3    2");
    let structure = read_pdb_lines(&lines, "conect_unique", 0, 
        SEQUENTIAL_SERIALS).unwrap();
    assert!(structure.connections.are_connected(1, 2));
    assert!(!structure.connections.are_connected(0, 1));

    for (conect, field, repeated) in [("CONECT    1    2", "1", true),
      ("CONECT    2    1", "1", true), ("CONECTA0000    2", "A0000", false),
      ("CONECT    2*****", "*****", false)]
    {
      let lines = with_conect(conect);
      let result = read_pdb_lines(&lines, "conect_ambiguous", 0, 
          SEQUENTIAL_SERIALS);
      assert!(matches!(result, Err(CluEError::AmbiguousConectSerial(_, 1, 6,
              ref f, r)) if f == field && r == repeated), "{}", conect);

      let structure = read_pdb_lines(&lines, "conect_ambiguous_replace", 0,
          replace).unwrap();
      assert_eq!(structure.bath_particles.len(), 4);
      assert!(structure.connections.are_connected(1, 2), "{}", conect);
      for (ii, jj) in [(0, 1), (1, 3)]{
        assert!(!structure.connections.are_connected(ii, jj), "{}", conect);
      }
    }
    // With the serials of the file, a field that is not a number is an 
    // error that names the line.
    let mut lines = atoms[..3].to_vec();
    lines.push("CONECTA0000    2".to_string());
    assert!(matches!(parse_pdb_lines(&lines, "conect_not_decimal_file", 0),
          Err(CluEError::CannotParseLineInFile(_, 4, _))));
  }
  //----------------------------------------------------------------------------
  // A model of 100 000 argon atoms on a grid, without bonds, followed by a
  // chloromethane whose serials wrap to 1-5. With serials in file order,
  // its CONECT record names repeated serials: an error with the default 
  // bonds, and skipped with structure.infer_bonds.where = "replace", which
  // finds the methyl group from distances; without CONECT records, the file
  // is read with the default where = "missing", which finds it too.
  #[test]
  fn test_sequential_serials_methyl_after_wrapped_serials(){
    use crate::config::{BondSelection, InferBonds};
    let atom = |serial: usize, name: &str, element: &str, r: [f64;3]|
      format!("HETATM{:>5} {} {:>3} A{:>4}    {:>8.3}{:>8.3}{:>8.3}\
{:>6.2}{:>6.2}          {:>2}", serial % 100_000, name, "LIG", 1, r[0], r[1],
        r[2], 1.0, 0.0, element);
    let n_grid = 47;
    let mut lines = (0..PDB_MAX_RECORDS).map(|ii| {
      let r = [ii % n_grid, (ii/n_grid) % n_grid, ii/(n_grid*n_grid)]
        .map(|n| 4.0*n as f64);
      atom(ii + 1, " AR ", "AR", r)
    }).collect::<Vec::<String>>();
    // C-H 1.09 A, C-Cl 1.78 A, H-C-Cl 108.5 degrees.
    let x_h = -20.0 + 1.09*(71.5_f64).to_radians().cos();
    let rho_h = 1.09*(71.5_f64).to_radians().sin();
    let first = PDB_MAX_RECORDS + 1;
    lines.push(atom(first, " C1 ", " C", [-20.0, 0.0, 0.0]));
    lines.push(atom(first + 1, "CL1 ", "CL", [-21.78, 0.0, 0.0]));
    for ii in 0..3{
      let phi = (120.0*ii as f64).to_radians();
      lines.push(atom(first + 2 + ii, &format!(" H{} ", ii + 1), " H", 
            [x_h, rho_h*phi.cos(), rho_h*phi.sin()]));
    }
    let n_atoms = lines.len();
    let infer = |structure: &mut Structure, selection: BondSelection| {
      let mut settings = InferBonds{selection: Some(selection), 
        ..InferBonds::default()};
      settings.set_defaults();
      structure.infer_bonds_with(&settings, "test.pdb").unwrap();
      structure.find_exchange_groups().len()
    };

    let mut structure = read_pdb_lines(&lines, "methyl_no_conect", 0, 
        SEQUENTIAL_SERIALS).unwrap();
    assert_eq!(structure.bath_particles.len(), n_atoms);
    assert_eq!(structure.bath_particles[n_atoms - 1].serial, 
        Some(n_atoms as u32));
    assert_eq!(infer(&mut structure, BondSelection::Missing), 1);

    lines.push("CONECT    1    2    3    4    5".to_string());
    let result = read_pdb_lines(&lines, "methyl_conect", 0, 
        SEQUENTIAL_SERIALS);
    assert!(matches!(result, Err(CluEError::AmbiguousConectSerial(_, 1, 
            line_number, ref field, true)) 
          if line_number == n_atoms + 1 && field == "1"));

    let replace = ReaderSettings{replace_file_bonds: true,
      ..SEQUENTIAL_SERIALS};
    let mut structure = read_pdb_lines(&lines, "methyl_conect_replace", 0, 
        replace).unwrap();
    assert_eq!(structure.connections.get_neighbors(n_atoms - 5), None);
    assert_eq!(infer(&mut structure, BondSelection::Replace), 1);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_pdb_residue_number_not_decimal(){
    // Residue sequence numbers written as for numbers above 9999 are errors.
    for residue in ["A000", "****", "270f", "a000"]{
      let lines = vec![numbered_atom_line(1, "A", "   1"),
        numbered_atom_line(2, "A", residue)];
      let result = parse_pdb_lines(&lines, "residue_not_decimal", 0);
      assert!(matches!(result, 
            Err(CluEError::ResidueNumberAboveMaxInPDB(_, ref line, max))
            if *line == lines[1] && max == PDB_MAX_RESIDUE_SEQUENCE_NUMBER),
            "{}", residue);
    }

    // Blank and negative numbers are read as missing.
    for residue in ["    ", "  -5"]{
      let lines = vec![numbered_atom_line(1, "A", residue)];
      let structure = parse_pdb_lines(&lines, "residue_missing", 0).unwrap();
      assert_eq!(structure.bath_particles[0].residue_sequence_number, None);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_pdb_residue_limit(){
    let is_too_many_residues = |result: &Result<Structure,CluEError>,
        chain: &str| matches!(result, 
          Err(CluEError::TooManyResiduesInPDB(_, ref chain_id, max)) 
          if chain_id == chain && *max == PDB_MAX_RESIDUE_SEQUENCE_NUMBER);

    // 9999 residues, with two atoms each, in one chain can be read.
    // The serials start at `first_serial`.
    let residue_lines = |chain_id: &str, numbers: &[i32], 
        first_serial: usize| numbers.iter()
      .flat_map(|n| std::iter::repeat_n(format!("{:>4}", n), 2))
      .enumerate()
      .map(|(ii, residue)| numbered_atom_line(first_serial + ii, chain_id, 
            &residue))
      .collect::<Vec::<String>>();
    let numbers = (1..=9999).collect::<Vec::<i32>>();
    let lines = residue_lines("A", &numbers, 1);
    let structure = parse_pdb_lines(&lines, "residue_limit_ok", 0).unwrap();
    assert_eq!(structure.bath_particles.len(), 2*9999);

    // 10000 residues in one chain are an error, whether they are numbered 
    // 0-9999 or wrap after 9999.
    let numbers = (0..=9999).collect::<Vec::<i32>>();
    let lines = residue_lines("A", &numbers, 1);
    let result = parse_pdb_lines(&lines, "residue_limit_err", 0);
    assert!(is_too_many_residues(&result, "A"));

    let numbers = (1..=10000).map(|n| n % 10000).collect::<Vec::<i32>>();
    let lines = residue_lines("B", &numbers, 1);
    let result = parse_pdb_lines(&lines, "residue_limit_wrap", 0);
    assert!(is_too_many_residues(&result, "B"));

    // Insertion codes make separate residues.
    let numbers = (1..=9999).collect::<Vec::<i32>>();
    let mut lines = residue_lines("A", &numbers, 1);
    let last = lines[lines.len() - 1].clone();
    lines.push(format!("{}{}{}", &last[..26], "A", &last[27..]));
    let result = parse_pdb_lines(&lines, "residue_limit_icode", 0);
    assert!(is_too_many_residues(&result, "A"));

    // The limit applies per chain, also when chains alternate.
    let numbers = (1..=5000).collect::<Vec::<i32>>();
    let lines_a = residue_lines("A", &numbers, 1);
    let lines_b = residue_lines("B", &numbers, 2*5000 + 1);
    let lines = lines_a.into_iter().zip(lines_b)
      .flat_map(|(a, b)| [a, b])
      .collect::<Vec::<String>>();
    let structure = parse_pdb_lines(&lines, "residue_limit_chains", 0)
      .unwrap();
    assert_eq!(structure.bath_particles.len(), 4*5000);
  }
  //----------------------------------------------------------------------------
  // With structure.residue_numbers = "sequential", a chain with more than
  // 9999 residues (wrapped numbers) is read, residues are numbered from 1
  // through the model (across chains), and the numbers are written modulo
  // 10000 in the fixed columns, so the written file reads back with the 
  // same numbers.
  #[test]
  fn test_sequential_residue_numbers_wrapped(){
    // 10000 residues of two atoms in chain A, numbered 1-9999 and then 0,
    // and two residues of chain B, numbered 1 and 2.
    let mut lines = (1..=10000)
      .flat_map(|n| std::iter::repeat_n(format!("{:>4}", n % 10000), 2))
      .enumerate()
      .map(|(ii, residue)| numbered_atom_line(ii + 1, "A", &residue))
      .collect::<Vec::<String>>();
    let n_lines = lines.len();
    lines.push(numbered_atom_line(n_lines + 1, "B", "   1"));
    lines.push(numbered_atom_line(n_lines + 2, "B", "   2"));
    let expected = (1..=10000).flat_map(|n| [Some(n), Some(n)])
      .chain([Some(10001), Some(10002)])
      .collect::<Vec::<Option<u32>>>();

    assert!(matches!(parse_pdb_lines(&lines, "sequential_wrap_file", 0),
          Err(CluEError::TooManyResiduesInPDB(..))));
    let structure = read_pdb_lines(&lines, "sequential_wrap", 0, 
        SEQUENTIAL_RESIDUES).unwrap();
    assert_eq!(residue_numbers(&structure), expected);

    // Written: four columns, modulo 10000, every line the same length.
    let mut written = Vec::<String>::new();
    let mut serial = 1;
    let mut line = String::new();
    for particle in structure.bath_particles.iter(){
      structure.set_bath_particle_pdb_string(&mut line, particle, &mut serial)
        .unwrap();
      let number = particle.residue_sequence_number.unwrap() % 10000;
      assert_eq!(&line[22..26], format!("{:>4}", number));
      // 78 columns and the newline.
      assert_eq!(line.len(), 79);
      written.push(line.trim_end().to_string());
    }
    let read_back = read_pdb_lines(&written, "sequential_wrap_written", 0,
        SEQUENTIAL_RESIDUES).unwrap();
    assert_eq!(residue_numbers(&read_back), expected);
  }
  //----------------------------------------------------------------------------
  // With structure.residue_numbers = "sequential", every ATOM/HETATM record
  // takes part in the numbering, also one whose element cannot be read;
  // insertion codes and TER records start new residues; residue numbers 
  // that are not decimal, blank, or negative get numbers.
  #[test]
  fn test_sequential_residue_numbers_rules(){
    let lines = vec![
      residue_atom_line(1, " OW ", "", "SOL", "A", "   1", "O"),
      residue_atom_line(2, " HW1", "", "SOL", "A", "   1", "H"),
      // A virtual site, left out, alone in residue 2.
      residue_atom_line(3, " MW ", "", "VS", "A", "   2", "MW"),
      residue_atom_line(4, " O  ", "", "ALA", "A", "  27", "O"),
      residue_atom_line(5, " O  ", "", "ALA", "A", "  27", "O"),
      residue_atom_line(6, "NA  ", "", "NA", "A", "  30", "NA"),
      "TER".to_string(),
      residue_atom_line(7, "NA  ", "", "NA", "A", "  30", "NA"),
      residue_atom_line(8, "CL  ", "", "CL", "A", "  31", "CL"),
      residue_atom_line(9, "CL  ", "", "CL", "A", "  31", "CL"),
      residue_atom_line(10, " O  ", "", "HOH", "A", "A000", "O"),
      residue_atom_line(11, " O  ", "", "HOH", "A", "270f", "O"),
      residue_atom_line(12, " O  ", "", "HOH", "A", "    ", "O"),
      residue_atom_line(13, " O  ", "", "HOH", "A", "  -5", "O"),
    ];
    // Residue 27A: the insertion code in column 27.
    let mut lines = lines;
    lines[4].replace_range(26..27, "A");

    let structure = read_pdb_lines(&lines, "sequential_rules", 0, 
        SEQUENTIAL_RESIDUES).unwrap();
    assert_eq!(structure.bath_particles.iter()
        .map(|p| p.serial.unwrap()).collect::<Vec::<u32>>(),
        vec![1, 2, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]);
    assert_eq!(residue_numbers(&structure), [1, 1, 3, 4, 5, 6, 7, 7, 8, 9, 
        10, 11].into_iter().map(Some).collect::<Vec::<Option<u32>>>());
  }
  //----------------------------------------------------------------------------
  // With structure.residue_numbers = "sequential", consecutive residues 
  // with the residue sequence number "****" are split where an atom name
  // with its alternate location repeats; alternate locations of one atom 
  // stay in one residue.
  #[test]
  fn test_sequential_residue_numbers_placeholder(){
    let lines = [(" OW ", "", "SOL"), (" HW1", "", "SOL"), (" HW2", "", "SOL"),
      (" OW ", "", "SOL"), (" HW1", "", "SOL"), (" HW2", "", "SOL"),
      (" CB ", "A", "ALA"), (" CB ", "B", "ALA"), (" CA ", "", "ALA"),
      (" CB ", "A", "ALA")].iter().enumerate()
      .map(|(ii, (name, alt_loc, residue))| residue_atom_line(ii + 1, name,
            alt_loc, residue, "A", "****", "C"))
      .collect::<Vec::<String>>();

    let structure = read_pdb_lines(&lines, "sequential_placeholder", 0, 
        SEQUENTIAL_RESIDUES).unwrap();
    assert_eq!(residue_numbers(&structure), [1, 1, 1, 2, 2, 2, 3, 3, 3, 4]
        .into_iter().map(Some).collect::<Vec::<Option<u32>>>());

    let filename = write_temporary_pdb(&lines, "sequential_placeholder_scan");
    let context = scan_atom_names(&filename, 0, ResidueNumbering::Sequential);
    std::fs::remove_file(&filename).unwrap();
    let sequential = context.unwrap().sequential.unwrap();
    assert_eq!(sequential.n_placeholder_records, 10);
    assert_eq!(sequential.n_placeholder_residues, 4);
    assert!(sequential.placeholder_message("a.pdb").unwrap()
        .starts_with("10 atoms of \"a.pdb\""));

    // With residue numbers from the file, "****" is an error.
    assert!(matches!(parse_pdb_lines(&lines, "placeholder_file", 0),
          Err(CluEError::ResidueNumberAboveMaxInPDB(..))));
  }
  //----------------------------------------------------------------------------
  // With structure.residue_numbers = "sequential", an ion whose residue key
  // (columns 18-27) occurs again later in the file, as when residue numbers
  // wrap, is still a single-atom residue, so "CL" without element columns 
  // is chlorine, whether or not the atom names follow the PDB layout; also
  // for consecutive ions with the residue sequence number "****".
  #[test]
  fn test_sequential_residue_numbers_single_atom_residues(){
    for (water_names, label) in [(["OW  ", "HW1 "], "no_layout"), 
      ([" OW ", " HW1"], "layout")]
    {
      let chloride = |serial: usize, number: &str| residue_atom_line(serial,
          "CL  ", "", "CL", "A", number, "");
      let mut lines = vec![chloride(1, "1234")];
      for (ii, name) in water_names.iter().enumerate(){
        lines.push(residue_atom_line(2 + ii, name, "", "SOL", "A", "   1", 
              ""));
      }
      lines.push(chloride(4, "1234"));
      lines.push(chloride(5, "****"));
      lines.push(chloride(6, "****"));

      let structure = read_pdb_lines(&lines, 
          &format!("sequential_chlorine_{}", label), 0, 
          SEQUENTIAL_RESIDUES).unwrap();
      let elements = structure.bath_particles.iter().map(|p| p.element)
        .collect::<Vec::<Element>>();
      assert_eq!(elements, vec![Element::Chlorine, Element::Oxygen,
          Element::Hydrogen, Element::Chlorine, Element::Chlorine,
          Element::Chlorine], "{}", label);
    }
  }
  //----------------------------------------------------------------------------
  // The residues of the asset files numbered in file order, and the 
  // residues whose number differs from the file.
  #[test]
  fn test_sequential_residue_numbers_assets(){
    let renumbering = |filename: &str| scan_atom_names(filename, 0, 
        ResidueNumbering::Sequential).unwrap().sequential.unwrap()
      .renumbering;

    // TEM 1, a second residue numbered 2, and SOL 1502, which becomes 3.
    let filename = "assets/a_TEMPO_a_water_a_glycerol.pdb";
    let report = renumbering(filename);
    assert_eq!((report.n_residues, report.n_differing), (3, 1));
    assert_eq!(report.first_differing, Some(RenumberedResidue{
      name: "SOL".to_string(), chain_id: String::new(),
      written_number: "1502".to_string(), sequential_number: 3}));
    let structure = read_pdb(filename, 0, SEQUENTIAL_RESIDUES)
      .unwrap();
    assert!(structure.particles.iter()
        .filter(|p| p.residue.as_deref() == Some("SOL"))
        .all(|p| p.residue_sequence_number == Some(3)));

    let report = renumbering("assets/TEMPO_3gly_1npr_50A.pdb");
    assert_eq!((report.n_residues, report.n_differing), (1027, 0));
    assert_eq!(report.message("x.pdb"), None);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_connections(){

    let filename = "./assets/water.pdb";
    let mut serial_to_index = HashMap::<u32,Vec::<Option<usize>>>::new();
    serial_to_index.insert(21030,vec![Some(0)]);
    serial_to_index.insert(21031,vec![Some(1)]);
    serial_to_index.insert(21032,vec![Some(2)]);
    serial_to_index.insert(21033,vec![None]);
    for settings in [ReaderSettings::default(), SEQUENTIAL_SERIALS]{
      let adjacency = parse_connections(filename, &serial_to_index, settings)
        .unwrap();

      assert!(adjacency.are_connected(0,1));
      assert!(adjacency.are_connected(0,2));
      assert!(!adjacency.are_connected(0,3));
      assert!(!adjacency.are_connected(1,3));
      assert!(!adjacency.are_connected(1,2));
      assert!(!adjacency.are_connected(2,3));
    }

    // A serial that two records have: with serials in file order, the 
    // CONECT records that name it are an error, unless the bonds of the file
    // are replaced; then they are skipped, and the others are read.
    // The records in lines 5 and 6 name 21031; the record of the virtual 
    // site in line 8 is skipped before 21031, since its first atom was left
    // out.
    serial_to_index.insert(21031,vec![Some(1), Some(4)]);
    let err = parse_connections(filename, &serial_to_index, 
        SEQUENTIAL_SERIALS).unwrap_err();
    assert_eq!(err, CluEError::AmbiguousConectSerial(filename.to_string(), 2,
          5, "21031".to_string(), true));
    let replace = ReaderSettings{replace_file_bonds: true, 
      ..SEQUENTIAL_SERIALS};
    let adjacency = parse_connections(filename, &serial_to_index, replace)
      .unwrap();
    // Only "CONECT210322103021033" is read: 2-0, and the virtual site is
    // dropped.
    assert!(adjacency.are_connected(0,2));
    assert!(!adjacency.are_connected(0,1));
    assert!(!adjacency.are_connected(1,4));

    // A serial that occurs nowhere is an error in both cases.
    serial_to_index.remove(&21032);
    serial_to_index.insert(21031,vec![Some(1)]);
    for settings in [ReaderSettings::default(), SEQUENTIAL_SERIALS, replace]{
      assert_eq!(parse_connections(filename, &serial_to_index, settings)
          .unwrap_err(), CluEError::CannotConvertSerialToIndex(21032));
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_pdb_tempo(){
    let filename = "./assets/TEMPO.pdb";
    let structure = parse_pdb(filename,0).unwrap();

    assert_eq!(structure.bath_particles.len(),29);
    assert_eq!(structure.bath_particles[27].element,Element::Nitrogen);
    assert_eq!(structure.bath_particles[28].element,Element::Oxygen);
    assert!(structure.connections.are_connected(27,28));

    assert_eq!(structure.bath_particles[27].serial, Some(28));
    assert_eq!(structure.bath_particles[27].residue,
        Some("TEM".to_string()));
    assert_eq!(structure.bath_particles[27].residue_sequence_number,
        Some(1));
    assert_eq!(structure.bath_particles[27].coordinates.x(),
        36.440*ANGSTROM);
    assert_eq!(structure.bath_particles[27].coordinates.y(),
        36.900*ANGSTROM);
    assert_eq!(structure.bath_particles[27].coordinates.z(),
        37.100*ANGSTROM);

    assert_eq!(structure.cell_offsets[0].x(),72.5676*ANGSTROM);
    assert_eq!(structure.cell_offsets[0].y(),0.0);
    assert_eq!(structure.cell_offsets[0].z(),0.0);

    assert!((structure.cell_offsets[1].x()-0.0).abs() < 1e12);
    assert_eq!(structure.cell_offsets[1].y(),72.5676*ANGSTROM);
    assert!((structure.cell_offsets[1].z()-0.0).abs() < 1e12);

    assert!((structure.cell_offsets[2].x()-0.0).abs() < 1e12);
    assert!((structure.cell_offsets[2].y()-0.0).abs() < 1e12);
    assert_eq!(structure.cell_offsets[2].z(),72.5676*ANGSTROM);


    //         O
    //   3HC   N  CH3
    //  3HC-C    C-CH3
    //    2HC    CH2
    //        CH2

    assert!(structure.connections.are_connected(0,1));
    assert!(structure.connections.are_connected(0,5));
    assert!(structure.connections.are_connected(0,9));
    assert!(structure.connections.are_connected(0,27));
    assert!(structure.connections.are_connected(1,2));
    assert!(structure.connections.are_connected(1,3));
    assert!(structure.connections.are_connected(1,4));
    assert!(structure.connections.are_connected(5,6));
    assert!(structure.connections.are_connected(5,7));
    assert!(structure.connections.are_connected(5,8));
    assert!(structure.connections.are_connected(9,10));
    assert!(structure.connections.are_connected(9,11));
    assert!(structure.connections.are_connected(9,12));
    assert!(structure.connections.are_connected(12,13));
    assert!(structure.connections.are_connected(12,14));
    assert!(structure.connections.are_connected(12,15));
    assert!(structure.connections.are_connected(15,16));
    assert!(structure.connections.are_connected(15,17));
    assert!(structure.connections.are_connected(15,18));
    assert!(structure.connections.are_connected(18,19));
    assert!(structure.connections.are_connected(18,23));
    assert!(structure.connections.are_connected(18,27));
    assert!(structure.connections.are_connected(19,20));
    assert!(structure.connections.are_connected(19,21));
    assert!(structure.connections.are_connected(19,22));
    assert!(structure.connections.are_connected(23,24));
    assert!(structure.connections.are_connected(23,25));
    assert!(structure.connections.are_connected(23,26));
    assert!(structure.connections.are_connected(27,28));

    assert!(!structure.connections.are_connected(0,28));
  }
  //----------------------------------------------------------------------------
  //----------------------------------------------------------------------------
  #[test]
  fn test_pdb_errors_locate_the_line(){
    let lines = vec![
      "ATOM      1  H   HOH A   1       0.000   0.000   0.000  1.00  0.00           H".to_string(),
      "CONECT    1  abc".to_string(),
    ];
    let err = parse_pdb_lines(&lines, "bad_conect", 0).unwrap_err();
    let CluEError::CannotParseLineInFile(file, line_number, line) = err else{
      panic!("unexpected error: {:?}", err);
    };
    assert!(file.ends_with(".pdb"));
    assert_eq!(line_number, 2);
    assert_eq!(line, lines[1]);

    // Other errors are not changed.
    assert_eq!(locate_line_error(CluEError::NoRadius, "f.pdb", 3),
        CluEError::NoRadius);

    // A missing file reports why it cannot be opened.
    let err = parse_pdb("assets/no_such_file.pdb", 0).unwrap_err();
    let CluEError::CannotOpenFile(file, reason) = err else{
      panic!("unexpected error: {:?}", err);
    };
    assert_eq!(file, "assets/no_such_file.pdb");
    assert!(!reason.is_empty());
  }
  //----------------------------------------------------------------------------
  // This function writes the REMARK 290 SMTRY records of the operator
  // `number` with the Cartesian rotation `rotation` and the translation
  // `translation` (angstroms).
  fn smtry_lines(number: usize, rotation: [[f64;3];3], translation: [f64;3])
    -> Vec::<String>
  {
    (0..3).map(|row| format!("REMARK 290   SMTRY{}{:>4}{:>10.6}{:>10.6}\
{:>10.6}{:>15.5}", row + 1, number, rotation[row][0], rotation[row][1],
          rotation[row][2], translation[row])).collect()
  }
  //----------------------------------------------------------------------------
  // This function writes a carbon ATOM line with the serial `serial`, the 
  // atom name `name` (four characters) and the coordinates `r` (angstroms).
  fn carbon_line(serial: usize, name: &str, r: [f64;3]) -> String{
    assert_eq!(name.len(), 4);
    format!("ATOM  {:>5} {} {:>3} A{:>4}    {:>8.3}{:>8.3}{:>8.3}\
{:>6.2}{:>6.2}          {:>2}", serial, name, "LIG", 1, r[0], r[1], r[2],
        1.0, 0.0, "C")
  }
  //----------------------------------------------------------------------------
  const IDENTITY: [[f64;3];3] = [[1.0,0.0,0.0],[0.0,1.0,0.0],[0.0,0.0,1.0]];
  // The twofold axis along b (the y axis of the PDB frame) in a monoclinic
  // cell.
  const TWOFOLD_Y: [[f64;3];3] = [[-1.0,0.0,0.0],[0.0,1.0,0.0],
    [0.0,0.0,-1.0]];
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_smtry_line(){
    let line = "REMARK 290   SMTRY2   2  0.000000  1.000000  0.000000       \
18.53000";
    assert_eq!(parse_smtry_line(line).unwrap(), Some(SmtryRecord{row: 1,
          number: "2".to_string(), rotation_row: [0.0, 1.0, 0.0],
          translation: 18.53}));
    for other in ["REMARK 290", "REMARK 290       2555   -X,Y+1/2,-Z",
      "REMARK 290   SMTRY",
      "REMARK 280   SMTRY1   1  1.000000  0.000000  0.000000        0.00000",
      "ATOM      1"]
    {
      if other == "REMARK 290   SMTRY"{
        assert!(parse_smtry_line(other).is_err());
      }else{
        assert_eq!(parse_smtry_line(other).unwrap(), None, "{}", other);
      }
    }
    for bad in [
      "REMARK 290   SMTRY4   1  1.000000  0.000000  0.000000        0.00000",
      "REMARK 290   SMTRY1   1  1.000000  0.000000  0.000000",
      "REMARK 290   SMTRY1   a  1.000000  0.000000  0.000000        0.00000",
      "REMARK 290   SMTRY1   1  1.000000  0.000000       NaN        0.00000",
      "REMARK 290   SMTRY1   1  1.000000  0.000000  0.000000  0.00000  1.0",
    ]{
      assert_eq!(parse_smtry_line(bad), 
          Err(CluEError::CannotParseLine(bad.to_string())), "{}", bad);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_pdb_symmetry_expansion(){
    use crate::structure::cell::cell_edges_from_parameters;
    // P 1 21 1 in a monoclinic cell with beta = 95 degrees: the screw axis
    // takes (x,y,z) to (-x,y+1/2,-z) in fractional coordinates.
    let edges = cell_edges_from_parameters(10.0, 12.0, 14.0, 90.0, 95.0,
        90.0);
    let mut lines = vec![cryst1_line([10.0,12.0,14.0], [90.0,95.0,90.0],
        "P 1 21 1")];
    lines.extend(smtry_lines(1, IDENTITY, [0.0;3]));
    lines.extend(smtry_lines(2, TWOFOLD_Y, [0.0, 6.0, 0.0]));
    lines.push(carbon_line(1, " C1 ", [2.0, 3.0, 4.0]));
    lines.push(carbon_line(2, " C2 ", [3.5, 3.0, 4.0]));
    lines.push("CONECT    1    2".to_string());
    lines.push("CONECT    2    1".to_string());

    let structure = parse_pdb_lines(&lines, "smtry_p21", 0).unwrap();
    assert_eq!(structure.bath_particles.len(), 4);
    assert_eq!(structure.space_group, Some("P 1".to_string()));
    assert_eq!(structure.bath_particles.iter().map(|p| p.serial)
        .collect::<Vec::<Option<u32>>>(), vec![Some(1),Some(2),Some(3),
        Some(4)]);
    assert_eq!(structure.bath_particles[2].name.as_deref(), Some("C1"));
    // The atoms of the file keep their coordinates, and the images are in
    // the unit cell.
    let reciprocal = reciprocal_vectors(&edges).unwrap();
    for idx in 0..2{
      let r = &structure.bath_particles[idx].coordinates;
      let f = [0,1,2].map(|ii| reciprocal[ii].dot(r));
      let f_image = [-f[0], f[1] + 0.5, -f[2]].map(|x| x - x.floor());
      let expected = &(&edges[0].scale(f_image[0]) 
          + &edges[1].scale(f_image[1])) + &edges[2].scale(f_image[2]);
      let image = &structure.bath_particles[idx + 2].coordinates;
      assert!((image - &expected).norm() < 1e-6*ANGSTROM, "{}", idx);
    }
    assert_eq!(structure.bath_particles[0].coordinates, 
        Vector3D::from([2.0*ANGSTROM, 3.0*ANGSTROM, 4.0*ANGSTROM]));
    // The bond is added for each operator.
    assert!(structure.connections.are_connected(0,1));
    assert!(structure.connections.are_connected(2,3));
    assert!(!structure.connections.are_connected(0,3));

    // P 1 2 1: an atom on the twofold axis has one image.
    let mut lines = vec![cryst1_line([10.0,12.0,14.0], [90.0,95.0,90.0],
        "P 1 2 1")];
    lines.extend(smtry_lines(1, IDENTITY, [0.0;3]));
    lines.extend(smtry_lines(2, TWOFOLD_Y, [0.0;3]));
    lines.push(carbon_line(1, " C1 ", [0.0, 3.0, 0.0]));
    lines.push(carbon_line(2, " C2 ", [1.5, 3.0, 1.0]));
    let structure = parse_pdb_lines(&lines, "smtry_p2", 0).unwrap();
    assert_eq!(structure.bath_particles.len(), 3);
    assert_eq!(structure.bath_particles[2].name.as_deref(), Some("C2"));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_pdb_identity_smtry_changes_nothing(){
    // TEMPO.pdb (P 1) read with and without the SMTRY records of P 1.
    let text = std::fs::read_to_string("assets/TEMPO.pdb").unwrap();
    let lines = text.lines().map(|line| line.to_string())
      .collect::<Vec::<String>>();
    let cryst1 = lines.iter().position(|line| line.starts_with("CRYST1"))
      .unwrap();
    let mut with_smtry = lines[..cryst1].to_vec();
    with_smtry.extend(smtry_lines(1, IDENTITY, [0.0;3]));
    with_smtry.extend(lines[cryst1..].iter().cloned());

    let expected = parse_pdb("assets/TEMPO.pdb", 0).unwrap();
    let structure = parse_pdb_lines(&with_smtry, "smtry_identity", 0)
      .unwrap();
    assert_eq!(structure.bath_particles.len(), expected.bath_particles.len());
    for (p, q) in structure.bath_particles.iter()
      .zip(expected.bath_particles.iter())
    {
      assert_eq!(p.coordinates, q.coordinates);
      assert_eq!((&p.name, p.serial, p.element, &p.residue, &p.chain_id),
          (&q.name, q.serial, q.element, &q.residue, &q.chain_id));
    }
    for idx in 0..expected.bath_particles.len(){
      assert_eq!(structure.connections.get_neighbors(idx),
          expected.connections.get_neighbors(idx));
    }
    assert_eq!(structure.cell_offsets, expected.cell_offsets);
    assert_eq!(structure.space_group, expected.space_group);
    assert!(!structure.symmetry_expanded && !expected.symmetry_expanded);
  }
  //----------------------------------------------------------------------------
  // This function checks that `structure` and `expected` have the same
  // particles (coordinates within 1e-9 angstroms), bonds, cell, and space
  // group.
  fn assert_same_structure(structure: &Structure, expected: &Structure){
    assert_eq!(structure.bath_particles.len(), expected.bath_particles.len());
    for (p, q) in structure.bath_particles.iter()
      .zip(expected.bath_particles.iter())
    {
      assert!((&p.coordinates - &q.coordinates).norm() < 1e-9*ANGSTROM,
          "{:?} {:?}", p.coordinates, q.coordinates);
      assert_eq!((&p.name, p.serial, p.element, &p.residue, &p.chain_id),
          (&q.name, q.serial, q.element, &q.residue, &q.chain_id));
    }
    for idx in 0..expected.bath_particles.len(){
      assert_eq!(structure.connections.get_neighbors(idx),
          expected.connections.get_neighbors(idx));
    }
    assert_eq!(structure.cell_offsets, expected.cell_offsets);
    assert_eq!(structure.space_group, expected.space_group);
    assert_eq!(structure.symmetry_expanded, expected.symmetry_expanded);
  }
  //----------------------------------------------------------------------------
  // Test 5 of plan_pdb_symmetry.md: without REMARK 290 SMTRY records, the
  // CRYST1 space group gives the structure that its SMTRY records give.
  #[test]
  fn test_pdb_cryst1_space_group_expansion(){
    let atoms = [carbon_line(1, " C1 ", [2.0, 3.0, 4.0]),
      carbon_line(2, " C2 ", [3.5, 3.0, 4.0]),
      "CONECT    1    2".to_string(),
      "CONECT    2    1".to_string()];
    let cryst1 = |symbol: &str| cryst1_line([10.0,12.0,14.0],
        [90.0,95.0,90.0], symbol);

    let mut with_smtry = vec![cryst1("P 1 21 1")];
    with_smtry.extend(smtry_lines(1, IDENTITY, [0.0;3]));
    with_smtry.extend(smtry_lines(2, TWOFOLD_Y, [0.0, 6.0, 0.0]));
    with_smtry.extend(atoms.iter().cloned());
    let expected = parse_pdb_lines(&with_smtry, "cryst1_smtry", 0).unwrap();
    assert_eq!(expected.bath_particles.len(), 4);
    assert!(expected.symmetry_expanded);

    for symbol in ["P 1 21 1", "P 21", "P21"]{
      let mut lines = vec![cryst1(symbol)];
      lines.extend(atoms.iter().cloned());
      let structure = parse_pdb_lines(&lines, "cryst1_symbol", 0).unwrap();
      assert_same_structure(&structure, &expected);
    }

    // A file that already holds the whole unit cell, with the CRYST1 space
    // group kept (audit 2, A2-2): expanding it again is an error.
    let mut whole_cell = vec![cryst1("P 1 21 1")];
    whole_cell.extend(expected.bath_particles.iter().enumerate()
        .map(|(idx, p)| carbon_line(idx + 1, &format!(" C{} ", idx + 1),
            [p.coordinates.x(), p.coordinates.y(), p.coordinates.z()]
            .map(|x| x/ANGSTROM))));
    assert!(matches!(parse_pdb_lines(&whole_cell, "cryst1_whole_cell", 0),
        Err(CluEError::SymmetryImagesOverlap(_, 4, 4, _))));
  }
  //----------------------------------------------------------------------------
  // Test 6 of plan_pdb_symmetry.md: SMTRY records win over a CRYST1 space
  // group that differs from them; a space group without a unit cell is
  // kept but not used; a space group that cannot be used is an error.
  #[test]
  fn test_pdb_smtry_and_cryst1_space_group(){
    let atom = carbon_line(1, " C1 ", [2.0, 3.0, 4.0]);
    // The SMTRY records of P 1 2 1 with CRYST1 "P 1 2 1" and "P 1 21 1".
    let lines = |symbol: &str|{
      let mut lines = vec![cryst1_line([10.0,12.0,14.0], [90.0,95.0,90.0],
          symbol)];
      lines.extend(smtry_lines(1, IDENTITY, [0.0;3]));
      lines.extend(smtry_lines(2, TWOFOLD_Y, [0.0;3]));
      lines.push(atom.clone());
      lines
    };
    let expected = parse_pdb_lines(&lines("P 1 2 1"), "smtry_p2", 0).unwrap();
    let structure = parse_pdb_lines(&lines("P 1 21 1"), "smtry_p2_cryst1_p21",
        0).unwrap();
    assert_same_structure(&structure, &expected);

    // Placeholder cell: the space group is kept, nothing is expanded.
    let lines = vec![cryst1_line([1.0,1.0,1.0], [90.0,90.0,90.0],
        "P 21 21 21"), atom.clone()];
    let structure = parse_pdb_lines(&lines, "placeholder_p212121", 0).unwrap();
    assert_eq!(structure.bath_particles.len(), 1);
    assert_eq!(structure.space_group, Some("P 21 21 21".to_string()));
    assert!(!structure.symmetry_expanded);
    assert!(structure.cell_offsets.is_empty());

    // Space groups that cannot be used.
    let error = |edges: [f64;3], symbol: &str|{
      let lines = vec![cryst1_line(edges, [90.0,90.0,90.0], symbol),
        atom.clone()];
      parse_pdb_lines(&lines, "cryst1_error", 0).unwrap_err()
    };
    assert!(matches!(error([10.0,10.0,10.0], "F d -3 m"),
        CluEError::AmbiguousSpaceGroupSymbol(_, ref symbol, _)
        if symbol == "F d -3 m"));
    assert!(matches!(error([10.0,11.0,12.0], "P 4"),
        CluEError::SpaceGroupIncompatibleCell(_, ref symbol, _)
        if symbol == "P 4"));
    assert!(matches!(error([10.0,11.0,12.0], "P 7"),
        CluEError::UnknownSpaceGroupSymbol(_, ref symbol) if symbol == "P 7"));
  }
  //----------------------------------------------------------------------------
  // The operators and messages of `choose_operators()` (table 4.1 of
  // plan_pdb_symmetry.md).
  #[test]
  fn test_choose_operators(){
    use crate::structure::cell::cell_edges_from_parameters;
    let edges = cell_edges_from_parameters(10.0, 12.0, 14.0, 90.0, 95.0,
        90.0);
    let ops = |texts: &[&str]| texts.iter()
      .map(|t| SymmetryOperation::parse(t).unwrap())
      .collect::<Vec::<SymmetryOperation>>();
    let p21 = ops(&["x,y,z", "-x,y+1/2,-z"]);
    let p2 = ops(&["x,y,z", "-x,y,-z"]);

    // No space group, or P 1: the SMTRY operators, if any, and no message.
    for symbol in [None, Some(""), Some("P 1"), Some(" p1 ")]{
      assert_eq!(choose_operators("a.pdb", p2.clone(), symbol, &edges)
          .unwrap(), (p2.clone(), None));
      assert_eq!(choose_operators("a.pdb", vec![], symbol, &edges)
          .unwrap(), (vec![], None));
    }
    // SMTRY records that agree with the space group, up to the order and
    // lattice translations.
    let p21_shuffled = ops(&["-x+2,y-1/2,-z", "x,y,z"]);
    assert_eq!(choose_operators("a.pdb", p21_shuffled.clone(),
          Some("P 1 21 1"), &edges).unwrap(), (p21_shuffled, None));
    // SMTRY records that differ: they are used, with a message.
    assert_eq!(choose_operators("a.pdb", p2.clone(), Some("P 1 21 1"),
          &edges).unwrap(), (p2.clone(), Some("The REMARK 290 SMTRY operators \
of \"a.pdb\" differ from those of its CRYST1 space group \"P 1 21 1\" (No. 4, \
P 1 21 1, Hall symbol \"P 2yb\"); the SMTRY operators are used. The \
operators of one space group also differ if the origin of the cell is placed \
differently.".to_string())));
    // A space group that cannot be compared does not stop the reading.
    let (operators, message) = choose_operators("a.pdb", p2.clone(),
        Some("P 7"), &edges).unwrap();
    assert_eq!(operators, p2);
    assert!(message.unwrap().starts_with("The REMARK 290 SMTRY operators \
of \"a.pdb\" are used; they could not be compared with its CRYST1 space \
group \"P 7\": the space group \"P 7\""));

    // Without SMTRY records: the operators of the space group.
    let (operators, message) = choose_operators("a.pdb", vec![],
        Some("P 21"), &edges).unwrap();
    assert!(same_operators(&operators, &p21));
    assert!(operators[0].is_identity());
    assert_eq!(message, Some("\"a.pdb\" has no REMARK 290 SMTRY records; \
its CRYST1 space group \"P 21\" (No. 4, P 1 21 1, Hall symbol \"P 2yb\") \
gave 2 symmetry operators.".to_string()));
    // Without a unit cell, nothing is used.
    assert_eq!(choose_operators("a.pdb", vec![], Some("P 21"), &[]).unwrap(),
        (vec![], Some("\"a.pdb\" has the CRYST1 space group \"P 21\" but no \
unit cell, so the structure was not expanded with the operators of the space \
group.".to_string())));
    assert!(matches!(choose_operators("a.pdb", vec![], Some("P 4"), &edges),
        Err(CluEError::SpaceGroupIncompatibleCell(..))));
  }
  //----------------------------------------------------------------------------
  // This function writes the SCALE1-3 records with the rows of `matrix`
  // (inverse angstroms) and the translations `translation`.
  fn scale_lines(matrix: [[f64;3];3], translation: [f64;3]) -> Vec::<String>{
    (0..3).map(|row| format!("SCALE{}    {:>10.6}{:>10.6}{:>10.6}     \
{:>10.5}", row + 1, matrix[row][0], matrix[row][1], matrix[row][2],
          translation[row])).collect()
  }
  //----------------------------------------------------------------------------
  // This function writes the MTRIX1-3 records of the operator `serial` with
  // the rotation `matrix`, the translation `translation` (angstroms), and the
  // column 60 (iGiven) `i_given`.
  fn mtrix_lines(serial: usize, matrix: [[f64;3];3], translation: [f64;3],
      i_given: &str) -> Vec::<String>
  {
    (0..3).map(|row| format!("MTRIX{}{:>4}{:>10.6}{:>10.6}{:>10.6}     \
{:>10.5}    {}", row + 1, serial, matrix[row][0], matrix[row][1],
          matrix[row][2], translation[row], i_given)).collect()
  }
  //----------------------------------------------------------------------------
  // This function returns the SCALE matrix of the cell with the edge lengths
  // `edges` (angstroms) and angles `angles` (degrees): the inverse of the
  // matrix of cell edges, in inverse angstroms.
  fn scale_matrix(edges: [f64;3], angles: [f64;3]) -> [[f64;3];3]{
    let cell_edges = cell_edges_from_parameters(edges[0], edges[1], edges[2],
        angles[0], angles[1], angles[2]);
    reciprocal_vectors(&cell_edges).unwrap()
      .map(|g| g.elements.map(|x| x*ANGSTROM))
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_matrix_record(){
    let line = "SCALE2      0.000000  0.053619  0.000000        0.00000";
    assert_eq!(parse_matrix_record(line).unwrap(), Some(MatrixRecord{
      kind: MatrixRecordKind::Scale, row: 1,
      matrix_row: [0.0, 0.053619, 0.0], translation: 0.0}));
    let line = "MTRIX3   2  0.000000  0.000000 -1.000000       12.50000    1";
    assert_eq!(parse_matrix_record(line).unwrap(), Some(MatrixRecord{
      kind: MatrixRecordKind::Mtrix{serial: 2, given: true}, row: 2,
      matrix_row: [0.0, 0.0, -1.0], translation: 12.5}));
    // A blank or missing iGiven column means that the copies are not given.
    for line in [
      "MTRIX1   2  1.000000  0.000000  0.000000        0.00000",
      "MTRIX1   2  1.000000  0.000000  0.000000        0.00000     ",
      "MTRIX1   2  1.000000  0.000000  0.000000        0.00000    0"]
    {
      assert_eq!(parse_matrix_record(line).unwrap().unwrap().kind,
          MatrixRecordKind::Mtrix{serial: 2, given: false}, "{}", line);
    }
    for other in ["CRYST1   40.960", "ATOM      1", "REMARK 290", "SCAL"]{
      assert_eq!(parse_matrix_record(other).unwrap(), None, "{}", other);
    }
    for bad in [
      "SCALE4      0.024414  0.000000  0.000328        0.00000",
      "SCALE       0.024414  0.000000  0.000328        0.00000",
      "SCALE1      0.024414  0.000000  0.000328",
      "SCALE1      0.024414       NaN  0.000328        0.00000",
      "SCALE1      0.024414  0.000000  0.000328        x.00000",
      "MTRIX1   a  1.000000  0.000000  0.000000        0.00000    1",
      "MTRIX1      1.000000  0.000000  0.000000        0.00000    1",
    ]{
      assert_eq!(parse_matrix_record(bad),
          Err(CluEError::CannotParseLine(bad.to_string())), "{}", bad);
    }
  }
  //----------------------------------------------------------------------------
  // Test 8 of plan_pdb_symmetry.md, MTRIX: an MTRIX operator whose copies
  // are not in the file is an error, unless it is the identity.
  #[test]
  fn test_pdb_mtrix(){
    let rotation = [[0.0,-1.0,0.0],[1.0,0.0,0.0],[0.0,0.0,1.0]];
    let atoms = [carbon_line(1, " C1 ", [2.0, 3.0, 4.0]),
      carbon_line(2, " C2 ", [3.5, 3.0, 4.0])];
    let expected = parse_pdb_lines(&atoms, "mtrix_none", 0).unwrap();
    let read = |mtrix: Vec::<String>| -> Result<Structure,CluEError>{
      let mut lines = mtrix;
      lines.extend(atoms.iter().cloned());
      parse_pdb_lines(&lines, "mtrix", 0)
    };

    // Copies given: the records change nothing.
    let mut given = mtrix_lines(1, IDENTITY, [0.0;3], "1");
    given.extend(mtrix_lines(2, rotation, [10.0, 0.0, 0.0], "1"));
    assert_same_structure(&read(given).unwrap(), &expected);

    // The identity generates no copies, whatever its iGiven.
    let identity = mtrix_lines(1, IDENTITY, [0.0;3], " ");
    assert_same_structure(&read(identity).unwrap(), &expected);

    // Copies not given.
    for i_given in [" ", "0", ""]{
      let mut lines = mtrix_lines(1, IDENTITY, [0.0;3], "1");
      lines.extend(mtrix_lines(2, rotation, [10.0, 0.0, 0.0], i_given));
      assert!(matches!(read(lines), 
            Err(CluEError::PdbNcsCopiesMissing(_, 2))), "{:?}", i_given);
    }
    // One row without iGiven is enough, and an identity matrix with a
    // translation is not the identity.
    let mut lines = mtrix_lines(3, rotation, [10.0, 0.0, 0.0], "1");
    lines[1].truncate(55);
    assert!(matches!(read(lines), Err(CluEError::PdbNcsCopiesMissing(_, 3))));
    let lines = mtrix_lines(4, IDENTITY, [0.0, 0.0, 5.0], " ");
    assert!(matches!(read(lines), Err(CluEError::PdbNcsCopiesMissing(_, 4))));
    // An identity with a missing row cannot be confirmed.
    let lines = mtrix_lines(5, IDENTITY, [0.0;3], " ")[..2].to_vec();
    assert!(matches!(read(lines), Err(CluEError::PdbNcsCopiesMissing(_, 5))));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_scale_mismatch(){
    let records = |lines: &[String]| lines.iter()
      .map(|line| parse_matrix_record(line).unwrap().unwrap())
      .collect::<Vec::<MatrixRecord>>();

    // SCALE records with six decimals, as wwPDB entries write them, fit 
    // their cells, also for edges of 1000 angstroms.
    let monoclinic = (cell_edges_from_parameters(40.96, 18.65, 22.52, 90.0,
          90.77, 90.0), [
      "SCALE1      0.024414  0.000000  0.000328        0.00000".to_string(),
      "SCALE2      0.000000  0.053619  0.000000        0.00000".to_string(),
      "SCALE3      0.000000  0.000000  0.044409        0.00000".to_string()]
      .to_vec());
    assert_eq!(scale_mismatch(&records(&monoclinic.1), &monoclinic.0), None);
    for (edges, angles) in [
      ([10.0, 12.0, 14.0], [90.0, 95.0, 90.0]),
      ([8.123, 9.456, 10.789], [75.12, 85.34, 100.56]),
      ([50.0, 50.0, 120.0], [90.0, 90.0, 120.0]),
      ([1000.0, 1000.0, 1000.0], [90.0, 90.0, 90.0]),
    ]{
      let cell_edges = cell_edges_from_parameters(edges[0], edges[1],
          edges[2], angles[0], angles[1], angles[2]);
      let lines = scale_lines(scale_matrix(edges, angles), [0.0;3]);
      assert_eq!(scale_mismatch(&records(&lines), &cell_edges), None,
          "{:?}", lines);
    }

    // No SCALE records, or no cell: nothing to compare.
    assert_eq!(scale_mismatch(&[], &monoclinic.0), None);
    assert_eq!(scale_mismatch(&records(&monoclinic.1), &[]), None);

    // SCALE records that do not fit.
    let mut swapped = monoclinic.1.clone();
    swapped[0] = swapped[0].replace("0.024414", "0.053619");
    let mut shifted = monoclinic.1.clone();
    shifted[2].replace_range(45..55, "   0.50000");
    let mut b_along_x = scale_lines(scale_matrix([40.96, 18.65, 22.52],
          [90.0, 90.77, 90.0]), [0.0;3]);
    b_along_x.swap(0, 1);
    b_along_x[0].replace_range(5..6, "1");
    b_along_x[1].replace_range(5..6, "2");
    for (lines, reason) in [
      (swapped, "SCALE1 applied to the cell edge a gives 2.196234 instead of 1"),
      (shifted, "SCALE3 has the translation 0.5, not 0"),
      (b_along_x, "SCALE1 applied to the cell edge a gives 0.000000 instead \
of 1"),
      (monoclinic.1[..2].to_vec(), "SCALE3 is missing"),
      ([&monoclinic.1[..], &monoclinic.1[1..2]].concat(),
       "SCALE2 is given twice"),
    ]{
      assert_eq!(scale_mismatch(&records(&lines), &monoclinic.0),
          Some(reason.to_string()), "{:?}", lines);
    }
    // MTRIX records are not SCALE records.
    let lines = mtrix_lines(1, IDENTITY, [0.0;3], "1");
    assert_eq!(scale_mismatch(&records(&lines), &monoclinic.0), None);
  }
  //----------------------------------------------------------------------------
  // Test 8 of plan_pdb_symmetry.md, SCALE: SCALE records that fit the cell
  // change nothing; SCALE records that do not fit are an error if the
  // structure is expanded with symmetry operators, and are kept as
  // `Structure::cell_frame_error` otherwise.
  #[test]
  fn test_pdb_scale(){
    let edges = [10.0, 12.0, 14.0];
    let angles = [90.0, 95.0, 90.0];
    let atoms = [carbon_line(1, " C1 ", [2.0, 3.0, 4.0]),
      carbon_line(2, " C2 ", [3.5, 3.0, 4.0]),
      "CONECT    1    2".to_string(),
      "CONECT    2    1".to_string()];
    let fitting = scale_lines(scale_matrix(edges, angles), [0.0;3]);
    let mut misfit = fitting.clone();
    // Columns 46-55: the translation U3.
    misfit[2].replace_range(45..55, "   0.25000");
    let read = |symbol: &str, scale: &[String]| -> Result<Structure,CluEError>{
      let mut lines = vec![cryst1_line(edges, angles, symbol)];
      lines.extend(scale.iter().cloned());
      lines.extend(atoms.iter().cloned());
      parse_pdb_lines(&lines, "scale", 0)
    };
    let mismatch = |result: Result<Structure,CluEError>| match result{
      Err(CluEError::PdbScaleMismatch(_, reason)) => reason,
      other => panic!("{:?}", other.map(|s| s.bath_particles.len())),
    };

    for symbol in ["P 1 21 1", "P 1"]{
      let expected = read(symbol, &[]).unwrap();
      let structure = read(symbol, &fitting).unwrap();
      assert_same_structure(&structure, &expected);
      assert_eq!(structure.cell_frame_error, None);
    }

    // Expanded with the symbol, or with SMTRY records.
    assert_eq!(mismatch(read("P 1 21 1", &misfit)),
        "SCALE3 has the translation 0.25, not 0");
    let mut smtry = smtry_lines(1, IDENTITY, [0.0;3]);
    smtry.extend(smtry_lines(2, TWOFOLD_Y, [0.0, 6.0, 0.0]));
    assert_eq!(mismatch(read("P 1 21 1", &[smtry, misfit.clone()].concat())),
        "SCALE3 has the translation 0.25, not 0");
    // Operators that cannot be built in the cell ("P 4" in a monoclinic
    // cell) give the SCALE error, which may be their cause.
    assert!(matches!(read("P 4", &[]),
          Err(CluEError::SpaceGroupIncompatibleCell(..))));
    assert_eq!(mismatch(read("P 4", &misfit)),
        "SCALE3 has the translation 0.25, not 0");

    // Not expanded: the structure is read, and keeps the error.
    let expected = read("P 1", &[]).unwrap();
    let structure = read("P 1", &misfit).unwrap();
    assert_same_structure(&structure, &expected);
    assert!(matches!(structure.cell_frame_error, 
          Some(CluEError::PdbScaleMismatch(_, ref reason))
          if reason == "SCALE3 has the translation 0.25, not 0"));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_pdb_conect_to_itself(){
    // A CONECT record that names its own atom activates the atom in the 
    // bond graph, as before the PDB reader used `RawStructure`.
    let lines = vec![carbon_line(1, " C1 ", [0.0;3]),
      carbon_line(2, " C2 ", [1.5, 0.0, 0.0]),
      "CONECT    1    1".to_string()];
    let structure = parse_pdb_lines(&lines, "conect_self", 0).unwrap();
    assert_eq!(structure.connections.get_neighbors(0), Some(&vec![]));
    assert_eq!(structure.connections.get_neighbors(1), None);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_pdb_symmetry_errors(){
    let cryst1 = cryst1_line([10.0,12.0,14.0], [90.0,95.0,90.0], "P 1 21 1");
    let atom = carbon_line(1, " C1 ", [2.0, 3.0, 4.0]);
    let operator_error = |result: Result<Structure,CluEError>, reason: &str|{
      match result{
        Err(CluEError::InvalidSymmetryOperation(name, error_reason)) => {
          assert!(name.starts_with("REMARK 290 SMTRY operator 2 of "),
              "{}", name);
          assert!(error_reason.contains(reason), "{}", error_reason);
        },
        other => panic!("{:?}", other),
      }
    };

    // A missing and a repeated row.
    let mut lines = vec![cryst1.clone()];
    lines.extend(smtry_lines(1, IDENTITY, [0.0;3]));
    lines.extend(smtry_lines(2, TWOFOLD_Y, [0.0, 6.0, 0.0])[0..2].to_vec());
    lines.push(atom.clone());
    operator_error(parse_pdb_lines(&lines, "smtry_missing", 0),
      "SMTRY3 is missing");
    lines.insert(6, lines[5].clone());
    operator_error(parse_pdb_lines(&lines, "smtry_twice", 0),
      "SMTRY2 is given twice");

    // A rotation that does not map the lattice onto itself.
    let mut lines = vec![cryst1.clone()];
    lines.extend(smtry_lines(1, IDENTITY, [0.0;3]));
    lines.extend(smtry_lines(2, [[0.0,-1.0,0.0],[1.0,0.0,0.0],[0.0,0.0,1.0]],
          [0.0;3]));
    lines.push(atom.clone());
    operator_error(parse_pdb_lines(&lines, "smtry_not_integer", 0),
      "not an integer");

    // A record that cannot be read names its line.
    let mut lines = vec![cryst1.clone()];
    lines.push("REMARK 290   SMTRY1   1  1.000000  0.000000".to_string());
    lines.push(atom.clone());
    assert!(matches!(parse_pdb_lines(&lines, "smtry_bad_line", 0),
        Err(CluEError::CannotParseLineInFile(_, 2, ref line)) 
        if *line == lines[1]));

    // Operators other than the identity need a unit cell; the identity
    // alone does not.
    let mut lines = smtry_lines(1, IDENTITY, [0.0;3]);
    lines.push(atom.clone());
    assert_eq!(parse_pdb_lines(&lines, "smtry_identity_no_cell", 0).unwrap()
        .bath_particles.len(), 1);
    lines.extend(smtry_lines(2, TWOFOLD_Y, [0.0, 6.0, 0.0]));
    assert!(matches!(parse_pdb_lines(&lines, "smtry_no_cell", 0),
        Err(CluEError::SymmetryWithoutCell(_))));

    // Operators without the identity.
    let mut lines = vec![cryst1.clone()];
    lines.extend(smtry_lines(2, TWOFOLD_Y, [0.0, 6.0, 0.0]));
    lines.push(atom.clone());
    assert!(matches!(parse_pdb_lines(&lines, "smtry_no_identity", 0),
        Err(CluEError::SymmetryOperatorsWithoutIdentity(_))));
  }
  //----------------------------------------------------------------------------
  // This function returns the atom lines (ATOM or HETATM) and the bonds of
  // the CONECT records of the PDB text `pdb`, as sorted serial pairs 
  // (smaller serial first), each with the number of times it is listed.
  fn pdb_atoms_and_bonds(pdb: &str) 
    -> (Vec::<String>, BTreeMap::<(u32,u32),usize>)
  {
    let atoms = pdb.lines()
      .filter(|l| l.starts_with("ATOM") || l.starts_with("HETATM"))
      .map(|l| l.to_string()).collect::<Vec::<String>>();
    let mut bonds = BTreeMap::<(u32,u32),usize>::new();
    for line in pdb.lines().filter(|l| l.starts_with("CONECT")){
      let serials = parse_connections_line(line).unwrap();
      assert!(serials.len() >= 2 && serials.len() <= 5, "{}", line);
      for &other in serials[1..].iter(){
        let pair = (u32::min(serials[0], other), u32::max(serials[0], other));
        *bonds.entry(pair).or_insert(0) += 1;
      }
    }
    (atoms, bonds)
  }
  //----------------------------------------------------------------------------
  // primary_cell.pdb holds the central spin and every particle of the 
  // primary cell, active or not, and the bonds of `connections` as CONECT
  // records, each listed from both atoms; copies of the unit cell are left
  // out; the PDB reader reads the bonds back.
  #[test]
  fn test_write_primary_cell_pdb(){
    use crate::config::Config;
    use crate::io::FromTOMLString;
    use rand_chacha::{rand_core::SeedableRng, ChaCha20Rng};

    // With the bonds of the file, and with inferred bonds only.
    for (replicate, infer_bonds) in [("false", "true"), ("true", "true"),
      ("false", "{where = \"replace\"}"), ("true", "{where = \"replace\"}")]
    {
      let mut config = Config::from_toml_string(&format!(r##"
        structure.file = "assets/TEMPO.pdb"
        structure.radius = 80
        structure.replicate_unit_cell = {}
        structure.infer_bonds = {}
        central_spin.position = [28,29]
        pulse_sequence.number_timepoints = [101]
        pulse_sequence.tau_increments = [1e-1]
        cluster_expansion.method = "cce"
        cluster_expansion.max_cluster_size = 2
        conditions.magnetic_field = 1.2

        [[groups]]
        name = "tempo_h"
        require.elements = ["H"]
        "##, replicate, infer_bonds)).unwrap();
      config.set_defaults().unwrap();

      let mut rng = ChaCha20Rng::seed_from_u64(0);
      let structure = Structure::build_structure(&mut rng,&config).unwrap();
      // The 29 atoms of TEMPO.pdb are the primary cell; carbon and oxygen
      // (12C, 16O) are inactive.
      let n_primary = 29;
      if replicate == "true"{
        assert!(structure.number() > n_primary);
      }else{
        assert_eq!(structure.number(), n_primary);
      }
      assert!((0..n_primary).any(|idx| !structure.bath_particles[idx].active));
      assert!((0..n_primary).any(|idx| structure.bath_particles[idx].active));

      let filename = std::env::temp_dir().join(format!(
            "clue_oxide_test_primary_cell_{}_{}.pdb", replicate,
            std::process::id()));
      let filename = filename.to_str().unwrap().to_string();
      structure.write_primary_cell_pdb(&filename).unwrap();
      let pdb = std::fs::read_to_string(&filename).unwrap();

      let (atoms, bonds) = pdb_atoms_and_bonds(&pdb);
      // The CRYST1 record of the file's cell (P 1), first.
      assert_eq!(pdb.lines().next().unwrap(), concat!("CRYST1   72.568",
            "   72.568   72.568  90.00  90.00  90.00 P 1           1"));
      // The central spin, then the primary cell in bath order.
      assert_eq!(atoms.len(), n_primary + 1);
      assert_eq!(&atoms[0][0..11], "HETATM    0");
      assert_eq!(&atoms[0][17..20], "CEN");
      let mut line = String::new();
      let mut serial = 1;
      for idx in 0..n_primary{
        structure.set_bath_particle_pdb_string(&mut line, 
            &structure.bath_particles[idx], &mut serial).unwrap();
        assert_eq!(format!("{}\n", atoms[idx + 1]), line);
      }

      // Each bond of `connections`, listed once from each atom; none for
      // the central spin (serial 0).
      let mut expected = BTreeMap::<(u32,u32),usize>::new();
      for idx in 0..n_primary{
        for &neighbor in structure.connections.get_neighbors(idx)
          .unwrap_or(&Vec::<usize>::new()).iter()
        {
          assert_ne!(neighbor, idx);
          let pair = ((usize::min(idx, neighbor) + 1) as u32, 
              (usize::max(idx, neighbor) + 1) as u32);
          *expected.entry(pair).or_insert(0) += 1;
        }
      }
      // TEMPO (C9H18NO) has one ring: 29 atoms and 29 bonds.
      assert_eq!(expected.len(), 29);
      assert!(expected.values().all(|&n| n == 2));
      assert_eq!(bonds, expected);

      // The PDB reader reads the atoms and bonds back. It skips the 
      // central spin (element "e", with a message), so particle `idx` is 
      // the atom with serial idx + 1.
      let raw = read_pdb(&filename, 0, ReaderSettings::default()).unwrap();
      assert_eq!(raw.particles.len(), n_primary);
      let read_bonds = raw.bonds.iter()
        .map(|b| (usize::min(b.i, b.j), usize::max(b.i, b.j)))
        .collect::<std::collections::BTreeSet::<(usize,usize)>>();
      assert_eq!(read_bonds, expected.keys()
          .map(|&(a,b)| (a as usize - 1, b as usize - 1))
          .collect::<std::collections::BTreeSet::<(usize,usize)>>());

      // With fewer serial numbers than atoms, no CONECT record is written.
      for (max_serial, has_bonds) in [(n_primary - 1, false), 
        (n_primary, true)]
      {
        structure.write_primary_cell_pdb_with_serial_limit(&filename, 
            max_serial).unwrap();
        let limited = std::fs::read_to_string(&filename).unwrap();
        let (limited_atoms, limited_bonds) = pdb_atoms_and_bonds(&limited);
        assert_eq!(limited_atoms, atoms);
        assert_eq!(!limited_bonds.is_empty(), has_bonds);
      }
      std::fs::remove_file(&filename).unwrap();
    }
  }
  //----------------------------------------------------------------------------
  // Test 13 of plan_pdb_symmetry.md: the primary_cell.pdb of a structure
  // expanded to P 1 is the P 1 unit cell, with a CRYST1 record of the
  // original cell and the space group P 1; read again, it is not expanded
  // a second time and gives the same cell and coordinates.
  #[test]
  fn test_primary_cell_pdb_of_expanded_structure(){
    use crate::config::Config;
    use crate::io::FromTOMLString;
    use rand_chacha::{rand_core::SeedableRng, ChaCha20Rng};

    // TEMPO.pdb with the CRYST1 space group P 1 21 1 in place of P 1.
    let text = std::fs::read_to_string("assets/TEMPO.pdb").unwrap();
    let mut lines = text.lines().filter(|line| !line.starts_with("CRYST1"))
      .map(|line| line.to_string()).collect::<Vec::<String>>();
    lines.insert(0, cryst1_line([72.5676; 3], [90.0; 3], "P 1 21 1"));
    let input = std::env::temp_dir().join(format!(
          "clue_oxide_test_tempo_p21_in_{}.pdb", std::process::id()));
    std::fs::write(&input, lines.join("\n")).unwrap();
    let input = input.to_str().unwrap().to_string();
    let edges = cell_edges_from_parameters(72.5676, 72.5676, 72.5676,
        90.0, 90.0, 90.0);

    for replicate in ["false", "true"]{
      let mut config = Config::from_toml_string(&format!(r##"
        structure.file = "{}"
        structure.radius = 20
        structure.replicate_unit_cell = {}
        central_spin.position = [28,29]
        "##, input, replicate)).unwrap();
      config.set_defaults().unwrap();
      let mut rng = ChaCha20Rng::seed_from_u64(0);
      let structure = Structure::build_structure(&mut rng,&config).unwrap();
      assert!(structure.symmetry_expanded);
      let n_primary = 58;
      assert_eq!((0..structure.number()).filter(|&idx|
            structure.cell_id(idx).unwrap() == 0).count(), n_primary);

      let output = std::env::temp_dir().join(format!(
            "clue_oxide_test_tempo_p21_out_{}_{}.pdb", replicate,
            std::process::id()));
      let output = output.to_str().unwrap().to_string();
      structure.write_primary_cell_pdb(&output).unwrap();
      let pdb = std::fs::read_to_string(&output).unwrap();
      assert_eq!(pdb.lines().next().unwrap(),
          concat!("CRYST1   72.568   72.568   72.568  90.00  90.00  90.00",
            " P 1           1"));
      assert_eq!(pdb_atoms_and_bonds(&pdb).0.len(), n_primary + 1);

      // Read again: P 1, so no second expansion; the same cell, and the
      // coordinates in the frame of the input file, to the precision of
      // the written coordinates.
      let read_back = parse_pdb(&output, 0).unwrap();
      std::fs::remove_file(&output).unwrap();
      assert!(!read_back.symmetry_expanded);
      assert_eq!(read_back.space_group.as_deref(), Some("P 1"));
      assert_eq!(read_back.number(), n_primary);
      for (edge, expected) in read_back.cell_edges.iter().zip(edges.iter()){
        assert!((edge - expected).norm() < 1e-3*ANGSTROM);
      }
      for idx in 0..n_primary{
        let r = &structure.bath_particles[idx].coordinates
          - &structure.pdb_origin;
        assert!((&read_back.bath_particles[idx].coordinates - &r).norm()
            < 1e-3*ANGSTROM, "{}", idx);
      }
    }
    std::fs::remove_file(&input).unwrap();
  }
  //----------------------------------------------------------------------------
  // The primary_cell.pdb of a structure that was not expanded although its
  // space group is not P 1 (the identity as the only SMTRY operator, which
  // takes precedence over the CRYST1 symbol P 1 21 1) holds the atoms of
  // the file with the space group P 1, so that reading it again gives the
  // same atoms and not their expansion with the operators of P 1 21 1.
  #[test]
  fn test_primary_cell_pdb_of_unexpanded_structure(){
    use crate::config::Config;
    use crate::io::FromTOMLString;
    use rand_chacha::{rand_core::SeedableRng, ChaCha20Rng};

    let text = std::fs::read_to_string("assets/TEMPO.pdb").unwrap();
    let mut lines = vec![cryst1_line([72.5676; 3], [90.0; 3], "P 1 21 1")];
    lines.extend(smtry_lines(1, IDENTITY, [0.0; 3]));
    lines.extend(text.lines().filter(|line| !line.starts_with("CRYST1"))
      .map(|line| line.to_string()));
    let input = std::env::temp_dir().join(format!(
          "clue_oxide_test_tempo_p21_identity_in_{}.pdb", std::process::id()));
    std::fs::write(&input, lines.join("\n")).unwrap();
    let input = input.to_str().unwrap().to_string();

    let mut config = Config::from_toml_string(&format!(r##"
      structure.file = "{}"
      structure.radius = 20
      structure.replicate_unit_cell = false
      central_spin.position = [28,29]
      "##, input)).unwrap();
    config.set_defaults().unwrap();
    let mut rng = ChaCha20Rng::seed_from_u64(0);
    let structure = Structure::build_structure(&mut rng,&config);
    std::fs::remove_file(&input).unwrap();
    let structure = structure.unwrap();
    assert!(!structure.symmetry_expanded);
    assert_eq!(structure.space_group.as_deref(), Some("P 1 21 1"));
    let n_atoms = 29;
    assert_eq!(structure.number(), n_atoms);

    let output = std::env::temp_dir().join(format!(
          "clue_oxide_test_tempo_p21_identity_out_{}.pdb", std::process::id()));
    let output = output.to_str().unwrap().to_string();
    structure.write_primary_cell_pdb(&output).unwrap();
    let pdb = std::fs::read_to_string(&output).unwrap();
    assert_eq!(pdb.lines().next().unwrap(),
        concat!("CRYST1   72.568   72.568   72.568  90.00  90.00  90.00",
          " P 1           1"));

    // Read again: the same atoms, not expanded.
    let read_back = parse_pdb(&output, 0);
    std::fs::remove_file(&output).unwrap();
    let read_back = read_back.unwrap();
    assert!(!read_back.symmetry_expanded);
    assert_eq!(read_back.number(), n_atoms);
    for idx in 0..n_atoms{
      let r = &structure.bath_particles[idx].coordinates
        - &structure.pdb_origin;
      assert!((&read_back.bath_particles[idx].coordinates - &r).norm()
          < 1e-3*ANGSTROM, "{}", idx);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_cryst1_record(){
    let edges = cell_edges_from_parameters(10.0, 12.0, 14.0, 80.0, 95.0,
        100.0);
    let mut structure = Structure::new(Vec::<Particle>::new(),
        AdjacencyList::with_capacity(0), edges.clone());
    let record = |structure: &Structure| structure.cryst1_record();

    // P 1 with Z = 1, whatever the space group of the structure file and
    // whether the structure was expanded: the file holds the particles of
    // the simulation, without symmetry operators.
    let p1 = concat!("CRYST1   10.000   12.000   14.000  80.00  95.00 100.00",
        " P 1           1\n").to_string();
    for space_group in [None, Some("p1"), Some("P 21 21 21"), Some("No. 14"),
        Some("-P 2ybc 2ybc 1")]
    {
      structure.space_group = space_group.map(|s| s.to_string());
      for expanded in [false, true]{
        structure.symmetry_expanded = expanded;
        assert_eq!(record(&structure), Ok(Some(p1.clone())), "{:?} {}",
            space_group, expanded);
      }
    }
    structure.symmetry_expanded = false;

    // Cell edges in another orientation than the PDB one.
    structure.space_group = None;
    structure.cell_edges = vec![edges[1].clone(), edges[0].clone(),
      edges[2].clone()];
    assert!(record(&structure).is_err());

    // No unit cell: no record.
    structure.cell_edges = Vec::<Vector3D>::new();
    assert_eq!(record(&structure), Ok(None));
  }
  //----------------------------------------------------------------------------
  // This function returns a `Structure` of `n_atoms` hydrogens on the x 
  // axis, 1 angstrom apart, with the bonds 0-1 and (n_atoms - 2)-(n_atoms - 1)
  // and a central spin (an electron) at the origin.
  fn hydrogen_chain_with_central_spin(n_atoms: usize) -> Structure{
    use crate::integration_grid::IntegrationGrid;
    use crate::space_3d::SymmetricTensor3D;
    use crate::structure::CentralSpin;
    let particles = (0..n_atoms)
      .map(|ii| Particle::new(Element::Hydrogen, (ii as f64)*1e-10, 0.0, 0.0))
      .collect::<Vec::<Particle>>();
    let mut connections = AdjacencyList::with_capacity(n_atoms);
    connections.connect(0, 1);
    connections.connect(n_atoms - 2, n_atoms - 1);
    let mut structure = Structure::new(particles, connections, 
        Vec::<Vector3D>::new());
    let mut weighted_coordinates = IntegrationGrid::new(3);
    weighted_coordinates.push(vec![0.0, 0.0, 0.0], 1.0).unwrap();
    structure.central_particle = Some(CentralSpin{
      gamma_matrix: SymmetricTensor3D::zeros(), isotope: Isotope::Electron,
      weighted_coordinates, spin_multiplicity: 2, zerofield_tensor: None,
      zerofield_spherical_coefficients: Vec::new()});
    structure
  }
  //----------------------------------------------------------------------------
  // primary_cell.pdb with 99 999 particles and the central spin (serial 0)
  // has 100 000 ATOM/HETATM records with unique serials, so it reads back
  // with the serials of the file, with its CONECT records; the central spin
  // is left out, since "e" is written as the element.
  #[test]
  fn test_primary_cell_pdb_reads_back_at_the_serial_limit(){
    let structure = hydrogen_chain_with_central_spin(PDB_MAX_ATOMS);
    let filename = std::env::temp_dir().join(format!(
          "clue_oxide_test_primary_cell_read_back_{}.pdb", 
          std::process::id()));
    let filename = filename.to_str().unwrap().to_string();
    structure.write_primary_cell_pdb(&filename).unwrap();
    let read_back = parse_pdb(&filename, 0);
    std::fs::remove_file(&filename).unwrap();
    let read_back = read_back.unwrap();

    assert_eq!(read_back.bath_particles.len(), PDB_MAX_ATOMS);
    assert!(read_back.bath_particles.iter().enumerate()
        .all(|(ii, p)| p.serial == Some(ii as u32 + 1)));
    assert!(read_back.connections.are_connected(0, 1));
    assert!(read_back.connections.are_connected(PDB_MAX_ATOMS - 2, 
          PDB_MAX_ATOMS - 1));
  }
  //----------------------------------------------------------------------------
  // write_pdb with more than 99 999 active particles writes the serials 
  // modulo 100 000 in the fixed columns; the file has more than 100 000 
  // records, so it is an error with the serials of the file and reads back
  // with serials in file order (the central spin is left out but numbered).
  #[test]
  fn test_write_pdb_above_the_serial_limit(){
    let n_atoms = PDB_MAX_ATOMS + 2;
    let structure = hydrogen_chain_with_central_spin(n_atoms);
    let filename = std::env::temp_dir().join(format!(
          "clue_oxide_test_write_pdb_limit_{}.pdb", std::process::id()));
    let filename = filename.to_str().unwrap().to_string();
    structure.write_pdb(&filename).unwrap();
    let pdb = std::fs::read_to_string(&filename).unwrap();
    let from_file = parse_pdb(&filename, 0);
    let sequential = read_pdb(&filename, 0, SEQUENTIAL_SERIALS)
      .and_then(|raw| raw.into_structure(DEFAULT_SITE_TOLERANCE));
    std::fs::remove_file(&filename).unwrap();

    let serials = pdb.lines().map(|l| l[6..11].to_string())
      .collect::<Vec::<String>>();
    assert_eq!(serials.len(), n_atoms + 1);
    assert_eq!(serials[..2], ["    0", "    1"]);
    assert_eq!(serials[n_atoms - 2..], ["99999", "    0", "    1"]);
    assert!(pdb.lines().all(|l| l.len() == 78));

    assert!(matches!(from_file, Err(CluEError::TooManyAtomsInPDB(_, max)) 
          if max == PDB_MAX_RECORDS));
    let sequential = sequential.unwrap();
    assert_eq!(sequential.bath_particles.len(), n_atoms);
    assert!(sequential.bath_particles.iter().enumerate()
        .all(|(ii, p)| p.serial == Some(ii as u32 + 2)));
    // The writer keeps the first 7 characters of each coordinate, which 
    // truncates by up to 0.1 angstroms above 10 000 angstroms (76746.99999
    // is written as 76746.9).
    for (p, q) in sequential.bath_particles.iter()
      .zip(structure.bath_particles.iter())
    {
      assert!((&p.coordinates - &q.coordinates).norm() < 0.11*ANGSTROM,
          "{:?} {:?}", p.coordinates, q.coordinates);
    }
  }
  //----------------------------------------------------------------------------
  // The limit of the PDB serial numbers: 99 999 atoms get CONECT records,
  // 100 000 atoms do not, and the file is still written.
  #[test]
  fn test_primary_cell_pdb_serial_limit(){
    for (n_atoms, has_bonds) in [(PDB_MAX_ATOMS, true), 
      (PDB_MAX_ATOMS + 1, false)]
    {
      let particles = (0..n_atoms)
        .map(|ii| Particle::new(Element::Hydrogen, (ii as f64)*1e-10, 0.0, 
              0.0))
        .collect::<Vec::<Particle>>();
      let mut connections = AdjacencyList::with_capacity(n_atoms);
      connections.connect(0, 1);
      connections.connect(n_atoms - 2, n_atoms - 1);
      let structure = Structure::new(particles, connections, 
          Vec::<Vector3D>::new());

      let filename = std::env::temp_dir().join(format!(
            "clue_oxide_test_primary_cell_limit_{}_{}.pdb", n_atoms,
            std::process::id()));
      let filename = filename.to_str().unwrap().to_string();
      structure.write_primary_cell_pdb(&filename).unwrap();
      let pdb = std::fs::read_to_string(&filename).unwrap();
      std::fs::remove_file(&filename).unwrap();

      // No unit cell and no central spin.
      assert!(!pdb.contains("CRYST1"));
      let atom_lines = pdb.lines().filter(|l| l.starts_with("HETATM"))
        .collect::<Vec::<&str>>();
      assert_eq!(atom_lines.len(), n_atoms);
      // Serials above 99 999 wrap, and the columns stay in place: every 
      // atom line has 78 columns.
      assert!(atom_lines.iter().all(|l| l.len() == 78));
      assert_eq!(&atom_lines[n_atoms - 1][6..11], 
          format!("{:>5}", n_atoms % 100_000));
      let conect = pdb.lines().filter(|l| l.starts_with("CONECT"))
        .collect::<Vec::<&str>>();
      if has_bonds{
        assert_eq!(conect, vec!["CONECT    1    2", "CONECT    2    1",
            "CONECT9999899999", "CONECT9999999998"]);
      }else{
        assert!(conect.is_empty());
      }
    }
  }

}
