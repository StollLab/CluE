use crate::clue_errors::CluEError;
use crate::physical_constants::{ANGSTROM,PI};
use crate::space_3d::Vector3D;
use crate::structure::reciprocal_vectors;
use crate::structure::symmetry::SymmetryOperation;

// This module gives the symmetry operators of a space group from its
// Hermann-Mauguin symbol, its Hall symbol, or its number, independent of
// the file format they are read from.
//
// The symbols of the 530 settings of the 230 space groups (`SETTINGS`) and
// the short monoclinic symbols (`SHORT_MONOCLINIC`) are transcribed from
// cctbx (cctbx/sgtbx/symbols.cpp, `main_symbol_dict` and
// `vol_a_short_mono_hm_dict`, https://github.com/cctbx/cctbx_project),
// whose table corresponds to International Tables for Crystallography,
// Vol. B (2001), Table A1.4.2.7. The Hall symbol parser follows
// cctbx/sgtbx/hall_in.cpp (rotation matrices from
// cctbx/sgtbx/rotation_matrices.h, centring vectors from
// cctbx/sgtbx/lattice_tr.cpp).
// Hall symbols: S. R. Hall, Acta Cryst. A37, 517-525 (1981),
// DOI 10.1107/S0567739481001228; R. W. Grosse-Kunstleve, Acta Cryst. A55,
// 383-395 (1999), DOI 10.1107/S0108767398010186.
//
// cctbx is distributed under the following license:
//
// cctbx Copyright (c) 2006 - 2026, The Regents of the University of
// California, through Lawrence Berkeley National Laboratory (subject to
// receipt of any required approvals from the U.S. Dept. of Energy).  All
// rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are
// met:
//
// (1) Redistributions of source code must retain the above copyright
// notice, this list of conditions and the following disclaimer.
//
// (2) Redistributions in binary form must reproduce the above copyright
// notice, this list of conditions and the following disclaimer in the
// documentation and/or other materials provided with the distribution.
//
// (3) Neither the name of the University of California, Lawrence Berkeley
// National Laboratory, U.S. Dept. of Energy nor the names of its
// contributors may be used to endorse or promote products derived from
// this software without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
// IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
// TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
// PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER
// OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
// EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
// PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
// PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
// LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
// NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
// SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
// You are under no obligation whatsoever to provide any bug fixes,
// patches, or upgrades to the features, functionality or performance of
// the source code ("Enhancements") to anyone; however, if you choose to
// make your Enhancements available either publicly, or directly to
// Lawrence Berkeley National Laboratory, without imposing a separate
// written license agreement for such Enhancements, then you hereby grant
// the following license: a  non-exclusive, royalty-free perpetual license
// to install, use, modify, prepare derivative works, incorporate into
// other computer software, distribute, and sublicense such enhancements or
// derivative works thereof, in binary and source code form.

// Translations are kept in twelfths of the cell edges, which represent
// every translation of a space group exactly.
const T_DEN: i32 = 12;
// The largest number of operators of a space group (F m -3 m).
const MAX_GROUP_ORDER: usize = 192;
// The largest relative deviation max_ij |(R^T G R - G)_ij|/sqrt(G_ii G_jj)
// for which an operator R counts as an isometry of the lattice with metric
// tensor G. Each element is compared with its own scale, so that a long
// third edge does not hide a mismatch of two short ones.
// It accepts the rounding of PDB CRYST1 records (three decimals for
// lengths, two for angles): a difference of 0.001 angstroms between two
// 3 angstrom edges gives 6.7e-4, and of 0.01 degrees in an angle 3.5e-4.
// It rejects a cell of the wrong crystal system, such as a 0.1 angstrom or
// 0.5 degree mismatch in a 10 angstrom cell (2.0e-2, 1.7e-2), whatever the
// length of the other edges.
const METRIC_TOLERANCE: f64 = 1e-3;

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `SpaceGroupMatch` is the space group setting that a symbol names.
/// `number` is its number in International Tables (1 to 230) and
/// `hermann_mauguin` its Hermann-Mauguin symbol with spaces and, for groups
/// with two origin choices or rhombohedral groups, the setting after a
/// colon ("F d -3 m :2", "R -3 :H"); both are `None` for a Hall symbol that
/// is not in the table of settings.
/// `hall` is its Hall symbol.
/// `operators` are its symmetry operators, on fractional coordinates, with
/// the identity first; centred lattices include the centring translations.
#[derive(Debug,Clone,PartialEq)]
pub struct SpaceGroupMatch{
  pub number: Option<u16>,
  pub hermann_mauguin: Option<String>,
  pub hall: String,
  pub operators: Vec::<SymmetryOperation>,
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// This function returns the space group setting named by the
/// Hermann-Mauguin symbol `symbol` (as given in the structure file
/// `filename`) and its symmetry operators, checked against the unit cell
/// `cell_edges`.
/// Letters may be upper or lower case; spaces are optional where the symbol
/// stays unique without them ("P212121", "Pbca"); underscores and the
/// parentheses of screw axes ("P2_1/c", "P2(1)/c") are ignored.
/// Accepted are the full symbols of the 530 settings ("P 1 21/c 1",
/// "P 21 21 21"), the short monoclinic symbols with unique axis b
/// ("P 21/c", "C 2"), and "H" for the hexagonal axes of a rhombohedral
/// group ("H 3", "H 3 2" as in PDB files).
/// A suffix ":1" or ":2" selects the origin choice of the 24 groups that
/// have two; without it, such a symbol is an error. A suffix ":H" or ":R"
/// selects hexagonal or rhombohedral axes; without it, the axes that fit
/// the cell are used.
/// It errs if the symbol is unknown, if the cell has no volume, or if an
/// operator does not map the lattice of the cell onto itself.
pub fn operators_from_symbol(symbol: &str, cell_edges: &[Vector3D],
    filename: &str) -> Result<SpaceGroupMatch,CluEError>
{
  let unknown = || CluEError::UnknownSpaceGroupSymbol(filename.to_string(),
      symbol.to_string());

  let Some((mut body, mut extension)) = normalize_symbol(symbol) else{
    return Err(unknown());
  };
  // "H": a rhombohedral group on hexagonal axes.
  let hexagonal_lattice = body.starts_with('H');
  if hexagonal_lattice{
    if extension.is_some_and(|e| e != 'H'){
      return Err(unknown());
    }
    body.replace_range(0..1, "R");
    extension = Some('H');
  }

  let Some(hermann_mauguin) = find_hermann_mauguin(&body) else{
    return Err(unknown());
  };
  if hexagonal_lattice && !hermann_mauguin.starts_with('R'){
    return Err(unknown());
  }
  select_setting(hermann_mauguin, extension, symbol, cell_edges, filename)
}
//------------------------------------------------------------------------------
/// This function returns the standard setting of the space group with
/// International Tables number `number` (as given in the structure file
/// `filename`), with its symmetry operators checked against the unit cell
/// `cell_edges`: unique axis b for monoclinic groups, and the axes that fit
/// the cell for rhombohedral groups.
/// It errs if the number is not 1 to 230, if the group has two origin
/// choices, if the cell has no volume, or if an operator does not map the
/// lattice of the cell onto itself.
pub fn operators_from_number(number: u32, cell_edges: &[Vector3D],
    filename: &str) -> Result<SpaceGroupMatch,CluEError>
{
  let Some(setting) = SETTINGS.iter().find(|s| s.number as u32 == number)
  else{
    return Err(CluEError::UnknownSpaceGroupNumber(filename.to_string(),
          number));
  };
  let label = format!("{} (No. {})", setting.hermann_mauguin, number);
  select_setting(setting.hermann_mauguin, None, &label, cell_edges, filename)
}
//------------------------------------------------------------------------------
/// This function returns the symmetry operators of the Hall symbol `hall`
/// (as given in the structure file `filename`), checked against the unit
/// cell `cell_edges`, with the number and Hermann-Mauguin symbol of the
/// setting if the table of settings lists the Hall symbol (written with
/// the same matrix symbols; spaces may differ). Three Hall symbols name two
/// settings with the same operators (" C 2 2 -1ac": "C c c a :1" and
/// "C c c b :1"; " A 2 2 -1ab"; " B 2 2 -1ab"); the first is returned.
/// The change-of-basis part of a Hall symbol may only be an origin shift
/// in twelfths of the cell edges, such as "(0 0 4)".
/// It errs if the Hall symbol cannot be read, if the cell has no volume, or
/// if an operator does not map the lattice of the cell onto itself.
pub fn operators_from_hall(hall: &str, cell_edges: &[Vector3D],
    filename: &str) -> Result<SpaceGroupMatch,CluEError>
{
  let operators = operators_of_hall(hall)
    .map_err(|reason| CluEError::InvalidHallSymbol(hall.to_string(), reason))?;
  check_cell(&operators, cell_edges, hall, filename)?;

  let key = hall.split_whitespace().collect::<Vec::<&str>>().join(" ");
  let setting = SETTINGS.iter().find(|s|
      s.hall.split_whitespace().collect::<Vec::<&str>>().join(" ") == key);
  Ok(SpaceGroupMatch{
    number: setting.map(|s| s.number),
    hermann_mauguin: setting.map(|s| s.label()),
    hall: hall.trim().to_string(),
    operators: operators.iter().map(|op| op.to_operation()).collect(),
  })
}
//------------------------------------------------------------------------------
// This function returns the setting of the space group with the
// Hermann-Mauguin symbol `hermann_mauguin` (from `SETTINGS`) and the
// setting `extension` ('1', '2', 'H', 'R', or none), with its operators
// checked against the cell `cell_edges`. `symbol` names the symbol in
// messages.
// A group with two origin choices needs an extension; for a rhombohedral
// group without one, the axes that fit the cell are used.
fn select_setting(hermann_mauguin: &str, extension: Option<char>,
    symbol: &str, cell_edges: &[Vector3D], filename: &str)
  -> Result<SpaceGroupMatch,CluEError>
{
  let settings = SETTINGS.iter()
    .filter(|s| s.hermann_mauguin == hermann_mauguin)
    .collect::<Vec::<&Setting>>();

  let setting = match (settings.as_slice(), extension){
    ([setting], None) => *setting,
    (settings, Some(e)) if settings.len() == 2 => {
      let Some(setting) = settings.iter().find(|s| s.extension == e) else{
        return Err(CluEError::UnknownSpaceGroupSymbol(filename.to_string(),
              symbol.to_string()));
      };
      setting
    },
    (settings, None) if settings.len() == 2 && hermann_mauguin.starts_with('R')
      => return rhombohedral_by_cell(settings, symbol, cell_edges, filename),
    (settings, None) if settings.len() == 2
      => return Err(CluEError::AmbiguousSpaceGroupSymbol(filename.to_string(),
            symbol.to_string(), format!("\"{}\" and \"{}\"",
              settings[0].label(), settings[1].label()))),
    _ => return Err(CluEError::UnknownSpaceGroupSymbol(filename.to_string(),
          symbol.to_string())),
  };
  setting_match(setting, symbol, cell_edges, filename)
}
//------------------------------------------------------------------------------
// This function returns the setting of `settings` (hexagonal axes ":H"
// first, rhombohedral axes ":R" second) whose operators fit the cell
// `cell_edges`: hexagonal axes need a = b, alpha = beta = 90 degrees, and
// gamma = 120 degrees; rhombohedral axes need a = b = c and
// alpha = beta = gamma. No cell fits both.
fn rhombohedral_by_cell(settings: &[&Setting], symbol: &str,
    cell_edges: &[Vector3D], filename: &str)
  -> Result<SpaceGroupMatch,CluEError>
{
  for setting in settings.iter(){
    let result = setting_match(setting, symbol, cell_edges, filename);
    if !matches!(result, Err(CluEError::SpaceGroupIncompatibleCell(..))){
      return result;
    }
  }
  Err(CluEError::SpaceGroupIncompatibleCell(filename.to_string(),
        symbol.to_string(), format!("the cell ({}) fits neither hexagonal \
axes (a = b, alpha = beta = 90°, gamma = 120°) nor rhombohedral axes \
(a = b = c, alpha = beta = gamma)", cell_parameters_text(cell_edges))))
}
//------------------------------------------------------------------------------
// This function returns the `SpaceGroupMatch` of `setting`, with its
// operators checked against the cell `cell_edges`.
fn setting_match(setting: &Setting, symbol: &str, cell_edges: &[Vector3D],
    filename: &str) -> Result<SpaceGroupMatch,CluEError>
{
  let operators = operators_of_hall(setting.hall)
    .map_err(|reason| CluEError::InvalidHallSymbol(setting.hall.to_string(),
          reason))?;
  check_cell(&operators, cell_edges, symbol, filename)?;
  Ok(SpaceGroupMatch{
    number: Some(setting.number),
    hermann_mauguin: Some(setting.label()),
    hall: setting.hall.trim().to_string(),
    operators: operators.iter().map(|op| op.to_operation()).collect(),
  })
}
//------------------------------------------------------------------------------
// This function checks that the cell `cell_edges` has a volume and that
// each operator maps its lattice onto itself: with the metric tensor
// G_ij = a_i·a_j of the cell edges a_i, the rotation R of an operator on
// fractional coordinates keeps all distances if R^T G R = G.
// An operator of another crystal system than the cell would put the
// symmetry images at wrong distances. Each element (i, j) of R^T G R - G
// is compared with |a_i||a_j| (`METRIC_TOLERANCE`).
// `symbol` names the space group in messages.
fn check_cell(operators: &[Seitz], cell_edges: &[Vector3D], symbol: &str,
    filename: &str) -> Result<(),CluEError>
{
  if reciprocal_vectors(cell_edges).is_none(){
    return Err(CluEError::SymmetryWithoutCell(filename.to_string()));
  }
  let mut g = [[0.0;3];3];
  for (ii, a_i) in cell_edges.iter().enumerate(){
    for (jj, a_j) in cell_edges.iter().enumerate(){
      g[ii][jj] = a_i.dot(a_j);
    }
  }

  for op in operators.iter(){
    let r = &op.rotation;
    let mut relative = 0.0_f64;
    for ii in 0..3{
      for jj in 0..3{
        let mut rgr = 0.0;
        for kk in 0..3{
          for ll in 0..3{
            rgr += (r[kk][ii]*r[ll][jj]) as f64*g[kk][ll];
          }
        }
        let scale = (g[ii][ii]*g[jj][jj]).sqrt();
        relative = relative.max((rgr - g[ii][jj]).abs()/scale);
      }
    }
    if relative > METRIC_TOLERANCE{
      return Err(CluEError::SpaceGroupIncompatibleCell(filename.to_string(),
            symbol.to_string(), format!("the operator {} does not map the \
lattice of the cell ({}) onto itself (max_ij |(R^T G R - G)_ij|/(|a_i||a_j|) \
= {:.1e}, above {:.0e})", op.text(), cell_parameters_text(cell_edges),
            relative, METRIC_TOLERANCE)));
    }
  }
  Ok(())
}
//------------------------------------------------------------------------------
// This function returns the cell parameters of the edges `cell_edges`
// (three edges) as text for messages.
fn cell_parameters_text(cell_edges: &[Vector3D]) -> String{
  let [a, b, c] = [&cell_edges[0], &cell_edges[1], &cell_edges[2]];
  let angle = |u: &Vector3D, v: &Vector3D|
    (u.dot(v)/(u.norm()*v.norm())).clamp(-1.0, 1.0).acos()*180.0/PI;
  format!("a = {:.3} Å, b = {:.3} Å, c = {:.3} Å, alpha = {:.2}°, \
beta = {:.2}°, gamma = {:.2}°", a.norm()/ANGSTROM, b.norm()/ANGSTROM,
    c.norm()/ANGSTROM, angle(b, c), angle(a, c), angle(a, b))
}
//------------------------------------------------------------------------------
// This function returns the Hermann-Mauguin symbol `symbol` with the
// lattice letter in upper case, the other letters in lower case, single
// spaces, and without underscores and the parentheses of screw axes
// ("2(1)" is "21"), and the setting after a colon (':1', ':2', ':H', ':R'),
// or `None` if the symbol is empty or the setting is not one of these.
fn normalize_symbol(symbol: &str) -> Option<(String,Option<char>)>{
  let (body, extension) = match symbol.split_once(':'){
    Some((body, extension)) => {
      let extension = extension.trim().to_uppercase();
      let mut chars = extension.chars();
      let (Some(e), None) = (chars.next(), chars.next()) else{
        return None;
      };
      if !"12HR".contains(e){
        return None;
      }
      (body, Some(e))
    },
    None => (symbol, None),
  };

  // Drop underscores, and the parentheses of "2(1)".
  let chars = body.chars().filter(|c| *c != '_').collect::<Vec::<char>>();
  let mut cleaned = String::with_capacity(chars.len());
  let mut ii = 0;
  while ii < chars.len(){
    if chars[ii] == '(' && ii > 0 && chars[ii - 1].is_ascii_digit()
      && chars.get(ii + 1).is_some_and(|c| c.is_ascii_digit())
      && chars.get(ii + 2) == Some(&')')
    {
      cleaned.push(chars[ii + 1]);
      ii += 3;
      continue;
    }
    cleaned.push(chars[ii]);
    ii += 1;
  }

  let words = cleaned.split_whitespace().collect::<Vec::<&str>>().join(" ");
  let mut letters = words.chars();
  let first = letters.next()?;
  let normalized = first.to_uppercase().chain(letters.flat_map(|c|
        c.to_lowercase())).collect::<String>();
  Some((normalized, extension))
}
//------------------------------------------------------------------------------
// This function returns the Hermann-Mauguin symbol of `SETTINGS` that the
// normalized symbol `body` (`normalize_symbol()`) names: the symbol with
// the same spaces, else the full symbol of a short monoclinic symbol
// (unique axis b), else the symbol that is the same without spaces.
// The symbols of `SETTINGS` differ without spaces too, so the match is
// unique.
fn find_hermann_mauguin(body: &str) -> Option<&'static str>{
  if let Some(setting) = SETTINGS.iter().find(|s| s.hermann_mauguin == body){
    return Some(setting.hermann_mauguin);
  }
  let compact = without_spaces(body);
  let compact = SHORT_MONOCLINIC.iter()
    .find(|(short, _)| without_spaces(short).to_lowercase()
        == compact.to_lowercase())
    .map(|(_, full)| full.to_string())
    .unwrap_or(compact);
  SETTINGS.iter()
    .find(|s| without_spaces(s.hermann_mauguin) == compact)
    .map(|s| s.hermann_mauguin)
}
//------------------------------------------------------------------------------
// This function returns `text` without whitespace.
fn without_spaces(text: &str) -> String{
  text.chars().filter(|c| !c.is_whitespace()).collect()
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
// `Seitz` is a symmetry operator f' = `rotation` f + `translation`/12 on
// fractional coordinates, with the translation in twelfths in [0, 12),
// so that operators equal up to a lattice translation are equal.
#[derive(Debug,Clone,Copy,PartialEq,Eq)]
struct Seitz{
  rotation: [[i32;3];3],
  translation: [i32;3],
}
//------------------------------------------------------------------------------
impl Seitz{
  // This function returns the operator with `rotation` and the translation
  // `translation` (twelfths) moved into [0, 12).
  fn new(rotation: [[i32;3];3], translation: [i32;3]) -> Self{
    Seitz{rotation, translation: translation.map(|t| t.rem_euclid(T_DEN))}
  }
  //----------------------------------------------------------------------------
  // This function returns the identity.
  fn identity() -> Self{
    Seitz::new(IDENTITY, [0;3])
  }
  //----------------------------------------------------------------------------
  // This function returns the operator that applies `first` and then
  // `self`: (R, t)(R_1, t_1) = (R R_1, R t_1 + t).
  fn after(&self, first: &Seitz) -> Seitz{
    let rotation = multiply(&self.rotation, &first.rotation);
    let mut translation = self.translation;
    for (row, t) in translation.iter_mut().enumerate(){
      *t += (0..3).map(|col| self.rotation[row][col]*first.translation[col])
        .sum::<i32>();
    }
    Seitz::new(rotation, translation)
  }
  //----------------------------------------------------------------------------
  // This function returns the operator in the setting whose origin is
  // shifted by `shift` (twelfths): with the change of basis (I, v), the
  // operator (R, t) becomes (I, v)(R, t)(I, -v) = (R, t + (I - R) v).
  fn shift_origin(&self, shift: &[i32;3]) -> Seitz{
    let mut translation = self.translation;
    for (row, t) in translation.iter_mut().enumerate(){
      *t += shift[row] - (0..3).map(|col| self.rotation[row][col]*shift[col])
        .sum::<i32>();
    }
    Seitz::new(self.rotation, translation)
  }
  //----------------------------------------------------------------------------
  // This function returns the operator as a `SymmetryOperation`.
  fn to_operation(self) -> SymmetryOperation{
    SymmetryOperation{
      rotation: self.rotation,
      translation: self.translation.map(|t| t as f64/T_DEN as f64),
    }
  }
  //----------------------------------------------------------------------------
  // This function returns the operator as text, such as "-y,x-y,z+1/3".
  fn text(&self) -> String{
    let mut parts = Vec::<String>::with_capacity(3);
    for row in 0..3{
      let mut part = String::new();
      for (col, name) in ["x","y","z"].iter().enumerate(){
        let element = self.rotation[row][col];
        if element == 0{
          continue;
        }
        let sign = if element < 0 {"-"} else if part.is_empty() {""}
          else {"+"};
        let factor = if element.abs() == 1 {String::new()}
          else {element.abs().to_string()};
        part.push_str(&format!("{}{}{}", sign, factor, name));
      }
      let t = self.translation[row];
      if t != 0{
        let divisor = gcd(t, T_DEN);
        part.push_str(&format!("{}{}/{}", if part.is_empty() {""} else {"+"},
            t/divisor, T_DEN/divisor));
      }
      if part.is_empty(){
        part.push('0');
      }
      parts.push(part);
    }
    parts.join(",")
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

const IDENTITY: [[i32;3];3] = [[1,0,0],[0,1,0],[0,0,1]];
// Rotation matrices on fractional coordinates (cctbx
// rotation_matrices.h): 2-fold axes along [001], [1-10], and [110], 3-fold
// axes along [001] (hexagonal axes) and [111], 4-fold and 6-fold axes along
// [001], and the inverse of the 3-fold axis along [111].
const R_2_001: [[i32;3];3] = [[-1,0,0],[0,-1,0],[0,0,1]];
const R_2_1B0: [[i32;3];3] = [[0,-1,0],[-1,0,0],[0,0,-1]];
const R_2_110: [[i32;3];3] = [[0,1,0],[1,0,0],[0,0,-1]];
const R_3_001: [[i32;3];3] = [[0,-1,0],[1,-1,0],[0,0,1]];
const R_3_111: [[i32;3];3] = [[0,0,1],[1,0,0],[0,1,0]];
const R_3I111: [[i32;3];3] = [[0,1,0],[0,0,1],[1,0,0]];
const R_4_001: [[i32;3];3] = [[0,-1,0],[1,0,0],[0,0,1]];
const R_6_001: [[i32;3];3] = [[1,-1,0],[1,0,0],[0,0,1]];

//------------------------------------------------------------------------------
// This function returns the product of the matrices `a` and `b`.
fn multiply(a: &[[i32;3];3], b: &[[i32;3];3]) -> [[i32;3];3]{
  let mut product = [[0;3];3];
  for (row, product_row) in product.iter_mut().enumerate(){
    for (col, element) in product_row.iter_mut().enumerate(){
      *element = (0..3).map(|ii| a[row][ii]*b[ii][col]).sum();
    }
  }
  product
}
//------------------------------------------------------------------------------
// This function returns the greatest common divisor of `a` and `b`, which
// are not both 0.
fn gcd(a: i32, b: i32) -> i32{
  let (mut a, mut b) = (a.abs(), b.abs());
  while b != 0{
    (a, b) = (b, a % b);
  }
  a
}
//------------------------------------------------------------------------------
// This function returns the centring translations (twelfths), other than
// 0, of the lattice symbol `lattice` (cctbx lattice_tr.cpp), or `None` if
// the symbol is unknown.
fn centring_translations(lattice: char) -> Option<Vec::<[i32;3]>>{
  match lattice{
    'P' => Some(vec![]),
    'A' => Some(vec![[0,6,6]]),
    'B' => Some(vec![[6,0,6]]),
    'C' => Some(vec![[6,6,0]]),
    'I' => Some(vec![[6,6,6]]),
    'R' => Some(vec![[8,4,4],[4,8,8]]),
    'F' => Some(vec![[0,6,6],[6,0,6],[6,6,0]]),
    _ => None,
  }
}
//------------------------------------------------------------------------------
// This function returns the translation (twelfths) of the Hall translation
// symbol `symbol`, or `None` if it is not one.
fn hall_translation(symbol: char) -> Option<[i32;3]>{
  match symbol.to_ascii_lowercase(){
    'a' => Some([6,0,0]),
    'b' => Some([0,6,0]),
    'c' => Some([0,0,6]),
    'n' => Some([6,6,6]),
    'u' => Some([3,0,0]),
    'v' => Some([0,3,0]),
    'w' => Some([0,0,3]),
    'd' => Some([3,3,3]),
    _ => None,
  }
}
//------------------------------------------------------------------------------
// This function returns the reference axis of the Hall symbol character
// `symbol` ('x', 'y', or 'z'), or `None` if it is not one.
fn hall_axis(symbol: char) -> Option<char>{
  let axis = symbol.to_ascii_lowercase();
  matches!(axis, 'x' | 'y' | 'z').then_some(axis)
}
//------------------------------------------------------------------------------
// This function returns the direction code of the Hall symbol character
// `symbol` ('\'' and its synonyms ',' and '.', '"' and its synonyms ';' and
// ':', or '*'), or `None` if it is not one.
fn hall_direction(symbol: char) -> Option<char>{
  match symbol{
    '\'' | ',' | '.' => Some('\''),
    '"' | ';' | ':' => Some('"'),
    '*' => Some('*'),
    _ => None,
  }
}
//------------------------------------------------------------------------------
// This function returns the symmetry operators of the Hall symbol `hall`,
// with the identity first, or the reason it cannot be read.
fn operators_of_hall(hall: &str) -> Result<Vec::<Seitz>,String>{
  let (generators, origin_shift) = parse_hall(hall)?;
  let group = close_group(&generators)?;
  Ok(group.iter().map(|op| op.shift_origin(&origin_shift)).collect())
}
//------------------------------------------------------------------------------
// This function returns the group generated by `generators`, with the
// identity first, or an error if it has more operators than a space group
// can have.
fn close_group(generators: &[Seitz]) -> Result<Vec::<Seitz>,String>{
  let mut group = vec![Seitz::identity()];
  let mut ii = 0;
  while ii < group.len(){
    for generator in generators.iter(){
      let product = generator.after(&group[ii]);
      if !group.contains(&product){
        group.push(product);
        if group.len() > MAX_GROUP_ORDER{
          return Err(format!("its matrices generate more than {} operators, \
so they are not the operators of a space group", MAX_GROUP_ORDER));
        }
      }
    }
    ii += 1;
  }
  Ok(group)
}
//------------------------------------------------------------------------------
// This function reads the Hall symbol `hall` (Hall 1981; cctbx
// hall_in.cpp) and returns its generators, among them the centring
// translations and the inversion, and its origin shift (twelfths), or the
// reason it cannot be read.
// A Hall symbol is an optional "-" (centrosymmetric), a lattice symbol
// (P, A, B, C, I, R, F), and up to three matrix symbols separated by
// spaces, each an optional "-" (improper), a rotation order (1, 2, 3, 4,
// 6), an optional screw digit, an axis (x, y, z), a direction (', ", *),
// and translation letters (a, b, c, n, u, v, w, d), followed by an
// optional origin shift such as "(0 0 4)". Axes and directions left out
// take the defaults of Hall (1981).
// Change-of-basis operators other than origin shifts are not supported.
fn parse_hall(hall: &str) -> Result<(Vec::<Seitz>,[i32;3]),String>{
  let chars = hall.chars().map(|c| if c == '_' {' '} else {c})
    .collect::<Vec::<char>>();
  let n_chars = chars.len();
  let skip_spaces = |pos: &mut usize|{
    while *pos < n_chars && chars[*pos].is_whitespace(){
      *pos += 1;
    }
  };

  let mut generators = Vec::<Seitz>::new();
  let mut pos = 0;
  skip_spaces(&mut pos);
  if chars.get(pos) == Some(&'-'){
    generators.push(Seitz::new(negate(&IDENTITY), [0;3]));
    pos += 1;
  }
  let Some(&lattice) = chars.get(pos) else{
    return Err("the lattice symbol is missing".to_string());
  };
  let Some(centring) = centring_translations(lattice.to_ascii_uppercase())
  else{
    return Err(format!("\"{}\" is not a lattice symbol (P, A, B, C, I, R, \
or F)", lattice));
  };
  for translation in centring{
    generators.push(Seitz::new(IDENTITY, translation));
  }
  pos += 1;
  if pos < n_chars && !chars[pos].is_whitespace(){
    return Err("a space must follow the lattice symbol".to_string());
  }
  skip_spaces(&mut pos);
  if pos == n_chars || chars[pos] == '('{
    return Err("a matrix symbol must follow the lattice symbol".to_string());
  }

  // The matrix symbols.
  let mut n_matrix = 0;
  let mut first_order = 0;
  let mut first_axis: Option<char> = None;
  while pos < n_chars && chars[pos] != '('{
    let start = pos;
    let symbol_text = |end: usize| chars[start..end].iter().collect::<String>();

    let improper = chars[pos] == '-';
    if improper{
      pos += 1;
    }
    let order = match chars.get(pos){
      Some('1') => 1,
      Some('2') => 2,
      Some('3') => 3,
      Some('4') => 4,
      Some('6') => 6,
      _ => return Err(format!("the matrix symbol starting at \"{}\" needs a \
rotation order of 1, 2, 3, 4, or 6", symbol_text(n_chars))),
    };
    pos += 1;
    let mut screw = 0;
    if let Some(digit) = chars.get(pos).and_then(|c| c.to_digit(10)){
      if (1..=5).contains(&digit){
        if digit as i32 >= order{
          return Err(format!("the screw component {} of a {}-fold axis must \
be smaller than {}", digit, order, order));
        }
        screw = digit as i32;
        pos += 1;
      }
    }

    let mut axis: Option<char> = None;
    let mut direction: Option<char> = None;
    let mut translation = [0;3];
    while pos < n_chars && !chars[pos].is_whitespace(){
      let c = chars[pos];
      if c == '('{
        return Err("a space must come before the origin shift".to_string());
      }
      if let Some(a) = hall_axis(c){
        if axis.is_some(){
          return Err(format!("the matrix symbol \"{}\" has two axes",
                symbol_text(pos + 1)));
        }
        if order == 1 || (order == 3 && direction == Some('*')){
          return Err(format!("the matrix symbol \"{}\" cannot have an axis",
                symbol_text(pos + 1)));
        }
        axis = Some(a);
      }else if let Some(d) = hall_direction(c){
        if direction.is_some(){
          return Err(format!("the matrix symbol \"{}\" has two directions",
                symbol_text(pos + 1)));
        }
        if !((order == 2 && (d == '"' || d == '\''))
            || (order == 3 && d == '*'))
        {
          return Err(format!("the direction {} does not fit the rotation \
order {} in \"{}\"", d, order, symbol_text(pos + 1)));
        }
        if screw != 0{
          return Err(format!("the matrix symbol \"{}\" has a screw component \
along a diagonal direction", symbol_text(pos + 1)));
        }
        direction = Some(d);
      }else if let Some(t) = hall_translation(c){
        for (sum, t_i) in translation.iter_mut().zip(t.iter()){
          *sum = (*sum + t_i).rem_euclid(T_DEN);
        }
      }else{
        return Err(format!("\"{}\" in the matrix symbol \"{}\" is not an \
axis, a direction, or a translation", c, symbol_text(pos + 1)));
      }
      pos += 1;
    }

    // Default axes and directions (Hall 1981; cctbx hall_in.cpp).
    if axis.is_none(){
      match n_matrix{
        0 => {
          if order != 1 && !(order == 3 && direction == Some('*')){
            axis = Some('z');
          }
        },
        1 => {
          if order == 2{
            if first_order == 2 || first_order == 4{
              if direction.is_none(){
                axis = Some('x');
              }
            }else if first_order == 3 || first_order == 6{
              if direction.is_none(){
                direction = Some('\'');
              }
              axis = first_axis;
            }
          }else if order == 3 && (first_order == 2 || first_order == 4)
            && direction.is_none()
          {
            direction = Some('*');
          }
        },
        2 if order == 3 && direction.is_none() => direction = Some('*'),
        _ => (),
      }
    }
    if axis.is_none() && matches!(direction, Some('"') | Some('\'')){
      axis = Some('z');
    }
    if axis.is_none() && order != 1 && direction != Some('*'){
      return Err(format!("the matrix symbol \"{}\" needs an axis",
            symbol_text(pos)));
    }

    let rotation = hall_rotation(improper, order, axis, direction);
    if screw != 0{
      let ii = match axis{
        Some('x') => 0,
        Some('y') => 1,
        _ => 2,
      };
      translation[ii] += T_DEN*screw/order;
    }
    generators.push(Seitz::new(rotation, translation));

    if n_matrix == 0{
      first_order = order;
      first_axis = axis;
    }
    n_matrix += 1;
    skip_spaces(&mut pos);
  }

  // The origin shift.
  let mut origin_shift = [0;3];
  if pos < n_chars{
    let Some(close) = chars[pos..].iter().position(|c| *c == ')') else{
      return Err("the origin shift has no closing parenthesis".to_string());
    };
    let inside = chars[pos + 1..pos + close].iter().collect::<String>();
    let values = inside.split(|c: char| c.is_whitespace() || c == ',')
      .filter(|s| !s.is_empty())
      .map(|s| s.parse::<i32>())
      .collect::<Result<Vec::<i32>,_>>();
    match values{
      Ok(values) if values.len() == 3 => {
        origin_shift = [values[0], values[1], values[2]];
      },
      _ => return Err(format!("\"({})\" is not an origin shift of three \
integers in twelfths of the cell edges, such as \"(0 0 4)\"; other \
change-of-basis operators are not supported", inside)),
    }
    pos += close + 1;
    skip_spaces(&mut pos);
    if pos < n_chars{
      return Err(format!("unexpected \"{}\" after the origin shift",
            chars[pos..].iter().collect::<String>()));
    }
  }
  Ok((generators, origin_shift))
}
//------------------------------------------------------------------------------
// This function returns the rotation matrix of a Hall matrix symbol with
// rotation order `order`, axis `axis`, and direction `direction`, inverted
// if `improper`; `parse_hall()` has checked that the combination exists.
// Axes x and y are obtained from z by the 3-fold rotation along [111].
fn hall_rotation(improper: bool, order: i32, axis: Option<char>,
    direction: Option<char>) -> [[i32;3];3]
{
  let rotation = match (order, direction){
    (2, Some('\'')) => R_2_1B0,
    (2, Some('"')) => R_2_110,
    (2, _) => R_2_001,
    (3, Some('*')) => R_3_111,
    (3, _) => R_3_001,
    (4, _) => R_4_001,
    (6, _) => R_6_001,
    _ => IDENTITY,
  };
  let rotation = if improper {negate(&rotation)} else {rotation};
  match axis{
    Some('x') => multiply(&multiply(&R_3_111, &rotation), &R_3I111),
    Some('y') => multiply(&multiply(&R_3I111, &rotation), &R_3_111),
    _ => rotation,
  }
}
//------------------------------------------------------------------------------
// This function returns -`m`.
fn negate(m: &[[i32;3];3]) -> [[i32;3];3]{
  m.map(|row| row.map(|x| -x))
}
//------------------------------------------------------------------------------

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
// `Setting` is a row of the table of space group settings: the number
// `number` of the space group, the origin choice or axes `extension` ('1',
// '2', 'H', 'R', or ' ' if the group has one setting), the
// Hermann-Mauguin symbol `hermann_mauguin`, which also names the cell
// choice of monoclinic and orthorhombic groups, and the Hall symbol `hall`.
struct Setting{
  number: u16,
  extension: char,
  hermann_mauguin: &'static str,
  hall: &'static str,
}
//------------------------------------------------------------------------------
impl Setting{
  // This function returns the Hermann-Mauguin symbol with the setting,
  // such as "F d -3 m :2".
  fn label(&self) -> String{
    if self.extension == ' '{
      self.hermann_mauguin.to_string()
    }else{
      format!("{} :{}", self.hermann_mauguin, self.extension)
    }
  }
}
//------------------------------------------------------------------------------
// This function returns a `Setting`; `extension` is "" or one character.
const fn row(number: u16, extension: &'static str,
    hermann_mauguin: &'static str, hall: &'static str) -> Setting
{
  let extension = match extension.as_bytes(){
    [byte] => *byte as char,
    _ => ' ',
  };
  Setting{number, extension, hermann_mauguin, hall}
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

// The 530 settings of the 230 space groups (cctbx symbols.cpp,
// `main_symbol_dict`; International Tables Vol. B, Table A1.4.2.7).
// For groups with two settings, the first row is origin choice 1 or
// hexagonal axes, and the second origin choice 2 or rhombohedral axes.
static SETTINGS: [Setting; 530] = [
  row(  1, "",  "P 1",           " P 1"),
  row(  2, "",  "P -1",          "-P 1"),
  row(  3, "",  "P 1 2 1",       " P 2y"),
  row(  3, "",  "P 1 1 2",       " P 2"),
  row(  3, "",  "P 2 1 1",       " P 2x"),
  row(  4, "",  "P 1 21 1",      " P 2yb"),
  row(  4, "",  "P 1 1 21",      " P 2c"),
  row(  4, "",  "P 21 1 1",      " P 2xa"),
  row(  5, "",  "C 1 2 1",       " C 2y"),
  row(  5, "",  "A 1 2 1",       " A 2y"),
  row(  5, "",  "I 1 2 1",       " I 2y"),
  row(  5, "",  "A 1 1 2",       " A 2"),
  row(  5, "",  "B 1 1 2",       " B 2"),
  row(  5, "",  "I 1 1 2",       " I 2"),
  row(  5, "",  "B 2 1 1",       " B 2x"),
  row(  5, "",  "C 2 1 1",       " C 2x"),
  row(  5, "",  "I 2 1 1",       " I 2x"),
  row(  6, "",  "P 1 m 1",       " P -2y"),
  row(  6, "",  "P 1 1 m",       " P -2"),
  row(  6, "",  "P m 1 1",       " P -2x"),
  row(  7, "",  "P 1 c 1",       " P -2yc"),
  row(  7, "",  "P 1 n 1",       " P -2yac"),
  row(  7, "",  "P 1 a 1",       " P -2ya"),
  row(  7, "",  "P 1 1 a",       " P -2a"),
  row(  7, "",  "P 1 1 n",       " P -2ab"),
  row(  7, "",  "P 1 1 b",       " P -2b"),
  row(  7, "",  "P b 1 1",       " P -2xb"),
  row(  7, "",  "P n 1 1",       " P -2xbc"),
  row(  7, "",  "P c 1 1",       " P -2xc"),
  row(  8, "",  "C 1 m 1",       " C -2y"),
  row(  8, "",  "A 1 m 1",       " A -2y"),
  row(  8, "",  "I 1 m 1",       " I -2y"),
  row(  8, "",  "A 1 1 m",       " A -2"),
  row(  8, "",  "B 1 1 m",       " B -2"),
  row(  8, "",  "I 1 1 m",       " I -2"),
  row(  8, "",  "B m 1 1",       " B -2x"),
  row(  8, "",  "C m 1 1",       " C -2x"),
  row(  8, "",  "I m 1 1",       " I -2x"),
  row(  9, "",  "C 1 c 1",       " C -2yc"),
  row(  9, "",  "A 1 n 1",       " A -2yab"),
  row(  9, "",  "I 1 a 1",       " I -2ya"),
  row(  9, "",  "A 1 a 1",       " A -2ya"),
  row(  9, "",  "C 1 n 1",       " C -2yac"),
  row(  9, "",  "I 1 c 1",       " I -2yc"),
  row(  9, "",  "A 1 1 a",       " A -2a"),
  row(  9, "",  "B 1 1 n",       " B -2ab"),
  row(  9, "",  "I 1 1 b",       " I -2b"),
  row(  9, "",  "B 1 1 b",       " B -2b"),
  row(  9, "",  "A 1 1 n",       " A -2ab"),
  row(  9, "",  "I 1 1 a",       " I -2a"),
  row(  9, "",  "B b 1 1",       " B -2xb"),
  row(  9, "",  "C n 1 1",       " C -2xac"),
  row(  9, "",  "I c 1 1",       " I -2xc"),
  row(  9, "",  "C c 1 1",       " C -2xc"),
  row(  9, "",  "B n 1 1",       " B -2xab"),
  row(  9, "",  "I b 1 1",       " I -2xb"),
  row( 10, "",  "P 1 2/m 1",     "-P 2y"),
  row( 10, "",  "P 1 1 2/m",     "-P 2"),
  row( 10, "",  "P 2/m 1 1",     "-P 2x"),
  row( 11, "",  "P 1 21/m 1",    "-P 2yb"),
  row( 11, "",  "P 1 1 21/m",    "-P 2c"),
  row( 11, "",  "P 21/m 1 1",    "-P 2xa"),
  row( 12, "",  "C 1 2/m 1",     "-C 2y"),
  row( 12, "",  "A 1 2/m 1",     "-A 2y"),
  row( 12, "",  "I 1 2/m 1",     "-I 2y"),
  row( 12, "",  "A 1 1 2/m",     "-A 2"),
  row( 12, "",  "B 1 1 2/m",     "-B 2"),
  row( 12, "",  "I 1 1 2/m",     "-I 2"),
  row( 12, "",  "B 2/m 1 1",     "-B 2x"),
  row( 12, "",  "C 2/m 1 1",     "-C 2x"),
  row( 12, "",  "I 2/m 1 1",     "-I 2x"),
  row( 13, "",  "P 1 2/c 1",     "-P 2yc"),
  row( 13, "",  "P 1 2/n 1",     "-P 2yac"),
  row( 13, "",  "P 1 2/a 1",     "-P 2ya"),
  row( 13, "",  "P 1 1 2/a",     "-P 2a"),
  row( 13, "",  "P 1 1 2/n",     "-P 2ab"),
  row( 13, "",  "P 1 1 2/b",     "-P 2b"),
  row( 13, "",  "P 2/b 1 1",     "-P 2xb"),
  row( 13, "",  "P 2/n 1 1",     "-P 2xbc"),
  row( 13, "",  "P 2/c 1 1",     "-P 2xc"),
  row( 14, "",  "P 1 21/c 1",    "-P 2ybc"),
  row( 14, "",  "P 1 21/n 1",    "-P 2yn"),
  row( 14, "",  "P 1 21/a 1",    "-P 2yab"),
  row( 14, "",  "P 1 1 21/a",    "-P 2ac"),
  row( 14, "",  "P 1 1 21/n",    "-P 2n"),
  row( 14, "",  "P 1 1 21/b",    "-P 2bc"),
  row( 14, "",  "P 21/b 1 1",    "-P 2xab"),
  row( 14, "",  "P 21/n 1 1",    "-P 2xn"),
  row( 14, "",  "P 21/c 1 1",    "-P 2xac"),
  row( 15, "",  "C 1 2/c 1",     "-C 2yc"),
  row( 15, "",  "A 1 2/n 1",     "-A 2yab"),
  row( 15, "",  "I 1 2/a 1",     "-I 2ya"),
  row( 15, "",  "A 1 2/a 1",     "-A 2ya"),
  row( 15, "",  "C 1 2/n 1",     "-C 2yac"),
  row( 15, "",  "I 1 2/c 1",     "-I 2yc"),
  row( 15, "",  "A 1 1 2/a",     "-A 2a"),
  row( 15, "",  "B 1 1 2/n",     "-B 2ab"),
  row( 15, "",  "I 1 1 2/b",     "-I 2b"),
  row( 15, "",  "B 1 1 2/b",     "-B 2b"),
  row( 15, "",  "A 1 1 2/n",     "-A 2ab"),
  row( 15, "",  "I 1 1 2/a",     "-I 2a"),
  row( 15, "",  "B 2/b 1 1",     "-B 2xb"),
  row( 15, "",  "C 2/n 1 1",     "-C 2xac"),
  row( 15, "",  "I 2/c 1 1",     "-I 2xc"),
  row( 15, "",  "C 2/c 1 1",     "-C 2xc"),
  row( 15, "",  "B 2/n 1 1",     "-B 2xab"),
  row( 15, "",  "I 2/b 1 1",     "-I 2xb"),
  row( 16, "",  "P 2 2 2",       " P 2 2"),
  row( 17, "",  "P 2 2 21",      " P 2c 2"),
  row( 17, "",  "P 21 2 2",      " P 2a 2a"),
  row( 17, "",  "P 2 21 2",      " P 2 2b"),
  row( 18, "",  "P 21 21 2",     " P 2 2ab"),
  row( 18, "",  "P 2 21 21",     " P 2bc 2"),
  row( 18, "",  "P 21 2 21",     " P 2ac 2ac"),
  row( 19, "",  "P 21 21 21",    " P 2ac 2ab"),
  row( 20, "",  "C 2 2 21",      " C 2c 2"),
  row( 20, "",  "A 21 2 2",      " A 2a 2a"),
  row( 20, "",  "B 2 21 2",      " B 2 2b"),
  row( 21, "",  "C 2 2 2",       " C 2 2"),
  row( 21, "",  "A 2 2 2",       " A 2 2"),
  row( 21, "",  "B 2 2 2",       " B 2 2"),
  row( 22, "",  "F 2 2 2",       " F 2 2"),
  row( 23, "",  "I 2 2 2",       " I 2 2"),
  row( 24, "",  "I 21 21 21",    " I 2b 2c"),
  row( 25, "",  "P m m 2",       " P 2 -2"),
  row( 25, "",  "P 2 m m",       " P -2 2"),
  row( 25, "",  "P m 2 m",       " P -2 -2"),
  row( 26, "",  "P m c 21",      " P 2c -2"),
  row( 26, "",  "P c m 21",      " P 2c -2c"),
  row( 26, "",  "P 21 m a",      " P -2a 2a"),
  row( 26, "",  "P 21 a m",      " P -2 2a"),
  row( 26, "",  "P b 21 m",      " P -2 -2b"),
  row( 26, "",  "P m 21 b",      " P -2b -2"),
  row( 27, "",  "P c c 2",       " P 2 -2c"),
  row( 27, "",  "P 2 a a",       " P -2a 2"),
  row( 27, "",  "P b 2 b",       " P -2b -2b"),
  row( 28, "",  "P m a 2",       " P 2 -2a"),
  row( 28, "",  "P b m 2",       " P 2 -2b"),
  row( 28, "",  "P 2 m b",       " P -2b 2"),
  row( 28, "",  "P 2 c m",       " P -2c 2"),
  row( 28, "",  "P c 2 m",       " P -2c -2c"),
  row( 28, "",  "P m 2 a",       " P -2a -2a"),
  row( 29, "",  "P c a 21",      " P 2c -2ac"),
  row( 29, "",  "P b c 21",      " P 2c -2b"),
  row( 29, "",  "P 21 a b",      " P -2b 2a"),
  row( 29, "",  "P 21 c a",      " P -2ac 2a"),
  row( 29, "",  "P c 21 b",      " P -2bc -2c"),
  row( 29, "",  "P b 21 a",      " P -2a -2ab"),
  row( 30, "",  "P n c 2",       " P 2 -2bc"),
  row( 30, "",  "P c n 2",       " P 2 -2ac"),
  row( 30, "",  "P 2 n a",       " P -2ac 2"),
  row( 30, "",  "P 2 a n",       " P -2ab 2"),
  row( 30, "",  "P b 2 n",       " P -2ab -2ab"),
  row( 30, "",  "P n 2 b",       " P -2bc -2bc"),
  row( 31, "",  "P m n 21",      " P 2ac -2"),
  row( 31, "",  "P n m 21",      " P 2bc -2bc"),
  row( 31, "",  "P 21 m n",      " P -2ab 2ab"),
  row( 31, "",  "P 21 n m",      " P -2 2ac"),
  row( 31, "",  "P n 21 m",      " P -2 -2bc"),
  row( 31, "",  "P m 21 n",      " P -2ab -2"),
  row( 32, "",  "P b a 2",       " P 2 -2ab"),
  row( 32, "",  "P 2 c b",       " P -2bc 2"),
  row( 32, "",  "P c 2 a",       " P -2ac -2ac"),
  row( 33, "",  "P n a 21",      " P 2c -2n"),
  row( 33, "",  "P b n 21",      " P 2c -2ab"),
  row( 33, "",  "P 21 n b",      " P -2bc 2a"),
  row( 33, "",  "P 21 c n",      " P -2n 2a"),
  row( 33, "",  "P c 21 n",      " P -2n -2ac"),
  row( 33, "",  "P n 21 a",      " P -2ac -2n"),
  row( 34, "",  "P n n 2",       " P 2 -2n"),
  row( 34, "",  "P 2 n n",       " P -2n 2"),
  row( 34, "",  "P n 2 n",       " P -2n -2n"),
  row( 35, "",  "C m m 2",       " C 2 -2"),
  row( 35, "",  "A 2 m m",       " A -2 2"),
  row( 35, "",  "B m 2 m",       " B -2 -2"),
  row( 36, "",  "C m c 21",      " C 2c -2"),
  row( 36, "",  "C c m 21",      " C 2c -2c"),
  row( 36, "",  "A 21 m a",      " A -2a 2a"),
  row( 36, "",  "A 21 a m",      " A -2 2a"),
  row( 36, "",  "B b 21 m",      " B -2 -2b"),
  row( 36, "",  "B m 21 b",      " B -2b -2"),
  row( 37, "",  "C c c 2",       " C 2 -2c"),
  row( 37, "",  "A 2 a a",       " A -2a 2"),
  row( 37, "",  "B b 2 b",       " B -2b -2b"),
  row( 38, "",  "A m m 2",       " A 2 -2"),
  row( 38, "",  "B m m 2",       " B 2 -2"),
  row( 38, "",  "B 2 m m",       " B -2 2"),
  row( 38, "",  "C 2 m m",       " C -2 2"),
  row( 38, "",  "C m 2 m",       " C -2 -2"),
  row( 38, "",  "A m 2 m",       " A -2 -2"),
  row( 39, "",  "A b m 2",       " A 2 -2b"),
  row( 39, "",  "B m a 2",       " B 2 -2a"),
  row( 39, "",  "B 2 c m",       " B -2a 2"),
  row( 39, "",  "C 2 m b",       " C -2a 2"),
  row( 39, "",  "C m 2 a",       " C -2a -2a"),
  row( 39, "",  "A c 2 m",       " A -2b -2b"),
  row( 40, "",  "A m a 2",       " A 2 -2a"),
  row( 40, "",  "B b m 2",       " B 2 -2b"),
  row( 40, "",  "B 2 m b",       " B -2b 2"),
  row( 40, "",  "C 2 c m",       " C -2c 2"),
  row( 40, "",  "C c 2 m",       " C -2c -2c"),
  row( 40, "",  "A m 2 a",       " A -2a -2a"),
  row( 41, "",  "A b a 2",       " A 2 -2ab"),
  row( 41, "",  "B b a 2",       " B 2 -2ab"),
  row( 41, "",  "B 2 c b",       " B -2ab 2"),
  row( 41, "",  "C 2 c b",       " C -2ac 2"),
  row( 41, "",  "C c 2 a",       " C -2ac -2ac"),
  row( 41, "",  "A c 2 a",       " A -2ab -2ab"),
  row( 42, "",  "F m m 2",       " F 2 -2"),
  row( 42, "",  "F 2 m m",       " F -2 2"),
  row( 42, "",  "F m 2 m",       " F -2 -2"),
  row( 43, "",  "F d d 2",       " F 2 -2d"),
  row( 43, "",  "F 2 d d",       " F -2d 2"),
  row( 43, "",  "F d 2 d",       " F -2d -2d"),
  row( 44, "",  "I m m 2",       " I 2 -2"),
  row( 44, "",  "I 2 m m",       " I -2 2"),
  row( 44, "",  "I m 2 m",       " I -2 -2"),
  row( 45, "",  "I b a 2",       " I 2 -2c"),
  row( 45, "",  "I 2 c b",       " I -2a 2"),
  row( 45, "",  "I c 2 a",       " I -2b -2b"),
  row( 46, "",  "I m a 2",       " I 2 -2a"),
  row( 46, "",  "I b m 2",       " I 2 -2b"),
  row( 46, "",  "I 2 m b",       " I -2b 2"),
  row( 46, "",  "I 2 c m",       " I -2c 2"),
  row( 46, "",  "I c 2 m",       " I -2c -2c"),
  row( 46, "",  "I m 2 a",       " I -2a -2a"),
  row( 47, "",  "P m m m",       "-P 2 2"),
  row( 48, "1", "P n n n",       " P 2 2 -1n"),
  row( 48, "2", "P n n n",       "-P 2ab 2bc"),
  row( 49, "",  "P c c m",       "-P 2 2c"),
  row( 49, "",  "P m a a",       "-P 2a 2"),
  row( 49, "",  "P b m b",       "-P 2b 2b"),
  row( 50, "1", "P b a n",       " P 2 2 -1ab"),
  row( 50, "2", "P b a n",       "-P 2ab 2b"),
  row( 50, "1", "P n c b",       " P 2 2 -1bc"),
  row( 50, "2", "P n c b",       "-P 2b 2bc"),
  row( 50, "1", "P c n a",       " P 2 2 -1ac"),
  row( 50, "2", "P c n a",       "-P 2a 2c"),
  row( 51, "",  "P m m a",       "-P 2a 2a"),
  row( 51, "",  "P m m b",       "-P 2b 2"),
  row( 51, "",  "P b m m",       "-P 2 2b"),
  row( 51, "",  "P c m m",       "-P 2c 2c"),
  row( 51, "",  "P m c m",       "-P 2c 2"),
  row( 51, "",  "P m a m",       "-P 2 2a"),
  row( 52, "",  "P n n a",       "-P 2a 2bc"),
  row( 52, "",  "P n n b",       "-P 2b 2n"),
  row( 52, "",  "P b n n",       "-P 2n 2b"),
  row( 52, "",  "P c n n",       "-P 2ab 2c"),
  row( 52, "",  "P n c n",       "-P 2ab 2n"),
  row( 52, "",  "P n a n",       "-P 2n 2bc"),
  row( 53, "",  "P m n a",       "-P 2ac 2"),
  row( 53, "",  "P n m b",       "-P 2bc 2bc"),
  row( 53, "",  "P b m n",       "-P 2ab 2ab"),
  row( 53, "",  "P c n m",       "-P 2 2ac"),
  row( 53, "",  "P n c m",       "-P 2 2bc"),
  row( 53, "",  "P m a n",       "-P 2ab 2"),
  row( 54, "",  "P c c a",       "-P 2a 2ac"),
  row( 54, "",  "P c c b",       "-P 2b 2c"),
  row( 54, "",  "P b a a",       "-P 2a 2b"),
  row( 54, "",  "P c a a",       "-P 2ac 2c"),
  row( 54, "",  "P b c b",       "-P 2bc 2b"),
  row( 54, "",  "P b a b",       "-P 2b 2ab"),
  row( 55, "",  "P b a m",       "-P 2 2ab"),
  row( 55, "",  "P m c b",       "-P 2bc 2"),
  row( 55, "",  "P c m a",       "-P 2ac 2ac"),
  row( 56, "",  "P c c n",       "-P 2ab 2ac"),
  row( 56, "",  "P n a a",       "-P 2ac 2bc"),
  row( 56, "",  "P b n b",       "-P 2bc 2ab"),
  row( 57, "",  "P b c m",       "-P 2c 2b"),
  row( 57, "",  "P c a m",       "-P 2c 2ac"),
  row( 57, "",  "P m c a",       "-P 2ac 2a"),
  row( 57, "",  "P m a b",       "-P 2b 2a"),
  row( 57, "",  "P b m a",       "-P 2a 2ab"),
  row( 57, "",  "P c m b",       "-P 2bc 2c"),
  row( 58, "",  "P n n m",       "-P 2 2n"),
  row( 58, "",  "P m n n",       "-P 2n 2"),
  row( 58, "",  "P n m n",       "-P 2n 2n"),
  row( 59, "1", "P m m n",       " P 2 2ab -1ab"),
  row( 59, "2", "P m m n",       "-P 2ab 2a"),
  row( 59, "1", "P n m m",       " P 2bc 2 -1bc"),
  row( 59, "2", "P n m m",       "-P 2c 2bc"),
  row( 59, "1", "P m n m",       " P 2ac 2ac -1ac"),
  row( 59, "2", "P m n m",       "-P 2c 2a"),
  row( 60, "",  "P b c n",       "-P 2n 2ab"),
  row( 60, "",  "P c a n",       "-P 2n 2c"),
  row( 60, "",  "P n c a",       "-P 2a 2n"),
  row( 60, "",  "P n a b",       "-P 2bc 2n"),
  row( 60, "",  "P b n a",       "-P 2ac 2b"),
  row( 60, "",  "P c n b",       "-P 2b 2ac"),
  row( 61, "",  "P b c a",       "-P 2ac 2ab"),
  row( 61, "",  "P c a b",       "-P 2bc 2ac"),
  row( 62, "",  "P n m a",       "-P 2ac 2n"),
  row( 62, "",  "P m n b",       "-P 2bc 2a"),
  row( 62, "",  "P b n m",       "-P 2c 2ab"),
  row( 62, "",  "P c m n",       "-P 2n 2ac"),
  row( 62, "",  "P m c n",       "-P 2n 2a"),
  row( 62, "",  "P n a m",       "-P 2c 2n"),
  row( 63, "",  "C m c m",       "-C 2c 2"),
  row( 63, "",  "C c m m",       "-C 2c 2c"),
  row( 63, "",  "A m m a",       "-A 2a 2a"),
  row( 63, "",  "A m a m",       "-A 2 2a"),
  row( 63, "",  "B b m m",       "-B 2 2b"),
  row( 63, "",  "B m m b",       "-B 2b 2"),
  row( 64, "",  "C m c a",       "-C 2ac 2"),
  row( 64, "",  "C c m b",       "-C 2ac 2ac"),
  row( 64, "",  "A b m a",       "-A 2ab 2ab"),
  row( 64, "",  "A c a m",       "-A 2 2ab"),
  row( 64, "",  "B b c m",       "-B 2 2ab"),
  row( 64, "",  "B m a b",       "-B 2ab 2"),
  row( 65, "",  "C m m m",       "-C 2 2"),
  row( 65, "",  "A m m m",       "-A 2 2"),
  row( 65, "",  "B m m m",       "-B 2 2"),
  row( 66, "",  "C c c m",       "-C 2 2c"),
  row( 66, "",  "A m a a",       "-A 2a 2"),
  row( 66, "",  "B b m b",       "-B 2b 2b"),
  row( 67, "",  "C m m a",       "-C 2a 2"),
  row( 67, "",  "C m m b",       "-C 2a 2a"),
  row( 67, "",  "A b m m",       "-A 2b 2b"),
  row( 67, "",  "A c m m",       "-A 2 2b"),
  row( 67, "",  "B m c m",       "-B 2 2a"),
  row( 67, "",  "B m a m",       "-B 2a 2"),
  row( 68, "1", "C c c a",       " C 2 2 -1ac"),
  row( 68, "2", "C c c a",       "-C 2a 2ac"),
  row( 68, "1", "C c c b",       " C 2 2 -1ac"),
  row( 68, "2", "C c c b",       "-C 2a 2c"),
  row( 68, "1", "A b a a",       " A 2 2 -1ab"),
  row( 68, "2", "A b a a",       "-A 2a 2b"),
  row( 68, "1", "A c a a",       " A 2 2 -1ab"),
  row( 68, "2", "A c a a",       "-A 2ab 2b"),
  row( 68, "1", "B b c b",       " B 2 2 -1ab"),
  row( 68, "2", "B b c b",       "-B 2ab 2b"),
  row( 68, "1", "B b a b",       " B 2 2 -1ab"),
  row( 68, "2", "B b a b",       "-B 2b 2ab"),
  row( 69, "",  "F m m m",       "-F 2 2"),
  row( 70, "1", "F d d d",       " F 2 2 -1d"),
  row( 70, "2", "F d d d",       "-F 2uv 2vw"),
  row( 71, "",  "I m m m",       "-I 2 2"),
  row( 72, "",  "I b a m",       "-I 2 2c"),
  row( 72, "",  "I m c b",       "-I 2a 2"),
  row( 72, "",  "I c m a",       "-I 2b 2b"),
  row( 73, "",  "I b c a",       "-I 2b 2c"),
  row( 73, "",  "I c a b",       "-I 2a 2b"),
  row( 74, "",  "I m m a",       "-I 2b 2"),
  row( 74, "",  "I m m b",       "-I 2a 2a"),
  row( 74, "",  "I b m m",       "-I 2c 2c"),
  row( 74, "",  "I c m m",       "-I 2 2b"),
  row( 74, "",  "I m c m",       "-I 2 2a"),
  row( 74, "",  "I m a m",       "-I 2c 2"),
  row( 75, "",  "P 4",           " P 4"),
  row( 76, "",  "P 41",          " P 4w"),
  row( 77, "",  "P 42",          " P 4c"),
  row( 78, "",  "P 43",          " P 4cw"),
  row( 79, "",  "I 4",           " I 4"),
  row( 80, "",  "I 41",          " I 4bw"),
  row( 81, "",  "P -4",          " P -4"),
  row( 82, "",  "I -4",          " I -4"),
  row( 83, "",  "P 4/m",         "-P 4"),
  row( 84, "",  "P 42/m",        "-P 4c"),
  row( 85, "1", "P 4/n",         " P 4ab -1ab"),
  row( 85, "2", "P 4/n",         "-P 4a"),
  row( 86, "1", "P 42/n",        " P 4n -1n"),
  row( 86, "2", "P 42/n",        "-P 4bc"),
  row( 87, "",  "I 4/m",         "-I 4"),
  row( 88, "1", "I 41/a",        " I 4bw -1bw"),
  row( 88, "2", "I 41/a",        "-I 4ad"),
  row( 89, "",  "P 4 2 2",       " P 4 2"),
  row( 90, "",  "P 4 21 2",      " P 4ab 2ab"),
  row( 91, "",  "P 41 2 2",      " P 4w 2c"),
  row( 92, "",  "P 41 21 2",     " P 4abw 2nw"),
  row( 93, "",  "P 42 2 2",      " P 4c 2"),
  row( 94, "",  "P 42 21 2",     " P 4n 2n"),
  row( 95, "",  "P 43 2 2",      " P 4cw 2c"),
  row( 96, "",  "P 43 21 2",     " P 4nw 2abw"),
  row( 97, "",  "I 4 2 2",       " I 4 2"),
  row( 98, "",  "I 41 2 2",      " I 4bw 2bw"),
  row( 99, "",  "P 4 m m",       " P 4 -2"),
  row(100, "",  "P 4 b m",       " P 4 -2ab"),
  row(101, "",  "P 42 c m",      " P 4c -2c"),
  row(102, "",  "P 42 n m",      " P 4n -2n"),
  row(103, "",  "P 4 c c",       " P 4 -2c"),
  row(104, "",  "P 4 n c",       " P 4 -2n"),
  row(105, "",  "P 42 m c",      " P 4c -2"),
  row(106, "",  "P 42 b c",      " P 4c -2ab"),
  row(107, "",  "I 4 m m",       " I 4 -2"),
  row(108, "",  "I 4 c m",       " I 4 -2c"),
  row(109, "",  "I 41 m d",      " I 4bw -2"),
  row(110, "",  "I 41 c d",      " I 4bw -2c"),
  row(111, "",  "P -4 2 m",      " P -4 2"),
  row(112, "",  "P -4 2 c",      " P -4 2c"),
  row(113, "",  "P -4 21 m",     " P -4 2ab"),
  row(114, "",  "P -4 21 c",     " P -4 2n"),
  row(115, "",  "P -4 m 2",      " P -4 -2"),
  row(116, "",  "P -4 c 2",      " P -4 -2c"),
  row(117, "",  "P -4 b 2",      " P -4 -2ab"),
  row(118, "",  "P -4 n 2",      " P -4 -2n"),
  row(119, "",  "I -4 m 2",      " I -4 -2"),
  row(120, "",  "I -4 c 2",      " I -4 -2c"),
  row(121, "",  "I -4 2 m",      " I -4 2"),
  row(122, "",  "I -4 2 d",      " I -4 2bw"),
  row(123, "",  "P 4/m m m",     "-P 4 2"),
  row(124, "",  "P 4/m c c",     "-P 4 2c"),
  row(125, "1", "P 4/n b m",     " P 4 2 -1ab"),
  row(125, "2", "P 4/n b m",     "-P 4a 2b"),
  row(126, "1", "P 4/n n c",     " P 4 2 -1n"),
  row(126, "2", "P 4/n n c",     "-P 4a 2bc"),
  row(127, "",  "P 4/m b m",     "-P 4 2ab"),
  row(128, "",  "P 4/m n c",     "-P 4 2n"),
  row(129, "1", "P 4/n m m",     " P 4ab 2ab -1ab"),
  row(129, "2", "P 4/n m m",     "-P 4a 2a"),
  row(130, "1", "P 4/n c c",     " P 4ab 2n -1ab"),
  row(130, "2", "P 4/n c c",     "-P 4a 2ac"),
  row(131, "",  "P 42/m m c",    "-P 4c 2"),
  row(132, "",  "P 42/m c m",    "-P 4c 2c"),
  row(133, "1", "P 42/n b c",    " P 4n 2c -1n"),
  row(133, "2", "P 42/n b c",    "-P 4ac 2b"),
  row(134, "1", "P 42/n n m",    " P 4n 2 -1n"),
  row(134, "2", "P 42/n n m",    "-P 4ac 2bc"),
  row(135, "",  "P 42/m b c",    "-P 4c 2ab"),
  row(136, "",  "P 42/m n m",    "-P 4n 2n"),
  row(137, "1", "P 42/n m c",    " P 4n 2n -1n"),
  row(137, "2", "P 42/n m c",    "-P 4ac 2a"),
  row(138, "1", "P 42/n c m",    " P 4n 2ab -1n"),
  row(138, "2", "P 42/n c m",    "-P 4ac 2ac"),
  row(139, "",  "I 4/m m m",     "-I 4 2"),
  row(140, "",  "I 4/m c m",     "-I 4 2c"),
  row(141, "1", "I 41/a m d",    " I 4bw 2bw -1bw"),
  row(141, "2", "I 41/a m d",    "-I 4bd 2"),
  row(142, "1", "I 41/a c d",    " I 4bw 2aw -1bw"),
  row(142, "2", "I 41/a c d",    "-I 4bd 2c"),
  row(143, "",  "P 3",           " P 3"),
  row(144, "",  "P 31",          " P 31"),
  row(145, "",  "P 32",          " P 32"),
  row(146, "H", "R 3",           " R 3"),
  row(146, "R", "R 3",           " P 3*"),
  row(147, "",  "P -3",          "-P 3"),
  row(148, "H", "R -3",          "-R 3"),
  row(148, "R", "R -3",          "-P 3*"),
  row(149, "",  "P 3 1 2",       " P 3 2"),
  row(150, "",  "P 3 2 1",       " P 3 2\""),
  row(151, "",  "P 31 1 2",      " P 31 2 (0 0 4)"),
  row(152, "",  "P 31 2 1",      " P 31 2\""),
  row(153, "",  "P 32 1 2",      " P 32 2 (0 0 2)"),
  row(154, "",  "P 32 2 1",      " P 32 2\""),
  row(155, "H", "R 3 2",         " R 3 2\""),
  row(155, "R", "R 3 2",         " P 3* 2"),
  row(156, "",  "P 3 m 1",       " P 3 -2\""),
  row(157, "",  "P 3 1 m",       " P 3 -2"),
  row(158, "",  "P 3 c 1",       " P 3 -2\"c"),
  row(159, "",  "P 3 1 c",       " P 3 -2c"),
  row(160, "H", "R 3 m",         " R 3 -2\""),
  row(160, "R", "R 3 m",         " P 3* -2"),
  row(161, "H", "R 3 c",         " R 3 -2\"c"),
  row(161, "R", "R 3 c",         " P 3* -2n"),
  row(162, "",  "P -3 1 m",      "-P 3 2"),
  row(163, "",  "P -3 1 c",      "-P 3 2c"),
  row(164, "",  "P -3 m 1",      "-P 3 2\""),
  row(165, "",  "P -3 c 1",      "-P 3 2\"c"),
  row(166, "H", "R -3 m",        "-R 3 2\""),
  row(166, "R", "R -3 m",        "-P 3* 2"),
  row(167, "H", "R -3 c",        "-R 3 2\"c"),
  row(167, "R", "R -3 c",        "-P 3* 2n"),
  row(168, "",  "P 6",           " P 6"),
  row(169, "",  "P 61",          " P 61"),
  row(170, "",  "P 65",          " P 65"),
  row(171, "",  "P 62",          " P 62"),
  row(172, "",  "P 64",          " P 64"),
  row(173, "",  "P 63",          " P 6c"),
  row(174, "",  "P -6",          " P -6"),
  row(175, "",  "P 6/m",         "-P 6"),
  row(176, "",  "P 63/m",        "-P 6c"),
  row(177, "",  "P 6 2 2",       " P 6 2"),
  row(178, "",  "P 61 2 2",      " P 61 2 (0 0 5)"),
  row(179, "",  "P 65 2 2",      " P 65 2 (0 0 1)"),
  row(180, "",  "P 62 2 2",      " P 62 2 (0 0 4)"),
  row(181, "",  "P 64 2 2",      " P 64 2 (0 0 2)"),
  row(182, "",  "P 63 2 2",      " P 6c 2c"),
  row(183, "",  "P 6 m m",       " P 6 -2"),
  row(184, "",  "P 6 c c",       " P 6 -2c"),
  row(185, "",  "P 63 c m",      " P 6c -2"),
  row(186, "",  "P 63 m c",      " P 6c -2c"),
  row(187, "",  "P -6 m 2",      " P -6 2"),
  row(188, "",  "P -6 c 2",      " P -6c 2"),
  row(189, "",  "P -6 2 m",      " P -6 -2"),
  row(190, "",  "P -6 2 c",      " P -6c -2c"),
  row(191, "",  "P 6/m m m",     "-P 6 2"),
  row(192, "",  "P 6/m c c",     "-P 6 2c"),
  row(193, "",  "P 63/m c m",    "-P 6c 2"),
  row(194, "",  "P 63/m m c",    "-P 6c 2c"),
  row(195, "",  "P 2 3",         " P 2 2 3"),
  row(196, "",  "F 2 3",         " F 2 2 3"),
  row(197, "",  "I 2 3",         " I 2 2 3"),
  row(198, "",  "P 21 3",        " P 2ac 2ab 3"),
  row(199, "",  "I 21 3",        " I 2b 2c 3"),
  row(200, "",  "P m -3",        "-P 2 2 3"),
  row(201, "1", "P n -3",        " P 2 2 3 -1n"),
  row(201, "2", "P n -3",        "-P 2ab 2bc 3"),
  row(202, "",  "F m -3",        "-F 2 2 3"),
  row(203, "1", "F d -3",        " F 2 2 3 -1d"),
  row(203, "2", "F d -3",        "-F 2uv 2vw 3"),
  row(204, "",  "I m -3",        "-I 2 2 3"),
  row(205, "",  "P a -3",        "-P 2ac 2ab 3"),
  row(206, "",  "I a -3",        "-I 2b 2c 3"),
  row(207, "",  "P 4 3 2",       " P 4 2 3"),
  row(208, "",  "P 42 3 2",      " P 4n 2 3"),
  row(209, "",  "F 4 3 2",       " F 4 2 3"),
  row(210, "",  "F 41 3 2",      " F 4d 2 3"),
  row(211, "",  "I 4 3 2",       " I 4 2 3"),
  row(212, "",  "P 43 3 2",      " P 4acd 2ab 3"),
  row(213, "",  "P 41 3 2",      " P 4bd 2ab 3"),
  row(214, "",  "I 41 3 2",      " I 4bd 2c 3"),
  row(215, "",  "P -4 3 m",      " P -4 2 3"),
  row(216, "",  "F -4 3 m",      " F -4 2 3"),
  row(217, "",  "I -4 3 m",      " I -4 2 3"),
  row(218, "",  "P -4 3 n",      " P -4n 2 3"),
  row(219, "",  "F -4 3 c",      " F -4a 2 3"),
  row(220, "",  "I -4 3 d",      " I -4bd 2c 3"),
  row(221, "",  "P m -3 m",      "-P 4 2 3"),
  row(222, "1", "P n -3 n",      " P 4 2 3 -1n"),
  row(222, "2", "P n -3 n",      "-P 4a 2bc 3"),
  row(223, "",  "P m -3 n",      "-P 4n 2 3"),
  row(224, "1", "P n -3 m",      " P 4n 2 3 -1n"),
  row(224, "2", "P n -3 m",      "-P 4bc 2bc 3"),
  row(225, "",  "F m -3 m",      "-F 4 2 3"),
  row(226, "",  "F m -3 c",      "-F 4a 2 3"),
  row(227, "1", "F d -3 m",      " F 4d 2 3 -1d"),
  row(227, "2", "F d -3 m",      "-F 4vw 2vw 3"),
  row(228, "1", "F d -3 c",      " F 4d 2 3 -1ad"),
  row(228, "2", "F d -3 c",      "-F 4ud 2vw 3"),
  row(229, "",  "I m -3 m",      "-I 4 2 3"),
  row(230, "",  "I a -3 d",      "-I 4bd 2c 3"),
];

// Short monoclinic Hermann-Mauguin symbols and their full symbols with
// unique axis b, without spaces (cctbx symbols.cpp,
// `vol_a_short_mono_hm_dict`; International Tables Vol. A convention).
const SHORT_MONOCLINIC: [(&str,&str); 35] = [
  ("P2",     "P121"),
  ("P21",    "P1211"),
  ("C2",     "C121"),
  ("A2",     "A121"),
  ("I2",     "I121"),
  ("Pm",     "P1m1"),
  ("Pc",     "P1c1"),
  ("Pn",     "P1n1"),
  ("Pa",     "P1a1"),
  ("Cm",     "C1m1"),
  ("Am",     "A1m1"),
  ("Im",     "I1m1"),
  ("Cc",     "C1c1"),
  ("An",     "A1n1"),
  ("Ia",     "I1a1"),
  ("Aa",     "A1a1"),
  ("Cn",     "C1n1"),
  ("Ic",     "I1c1"),
  ("P2/m",   "P12/m1"),
  ("P21/m",  "P121/m1"),
  ("C2/m",   "C12/m1"),
  ("A2/m",   "A12/m1"),
  ("I2/m",   "I12/m1"),
  ("P2/c",   "P12/c1"),
  ("P2/n",   "P12/n1"),
  ("P2/a",   "P12/a1"),
  ("P21/c",  "P121/c1"),
  ("P21/n",  "P121/n1"),
  ("P21/a",  "P121/a1"),
  ("C2/c",   "C12/c1"),
  ("A2/n",   "A12/n1"),
  ("I2/a",   "I12/a1"),
  ("A2/a",   "A12/a1"),
  ("C2/n",   "C12/n1"),
  ("I2/c",   "I12/c1"),
];

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[cfg(test)]
mod tests{
  use super::*;
  use crate::structure::cell::cell_edges_from_parameters;
  use crate::structure::raw_structure::compose_operators;

  fn s(text: &str) -> String{
    text.to_string()
  }

  fn cell(a: f64, b: f64, c: f64, alpha: f64, beta: f64, gamma: f64)
    -> Vec::<Vector3D>
  {
    cell_edges_from_parameters(a, b, c, alpha, beta, gamma)
  }
  fn cubic() -> Vec::<Vector3D>{ cell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0) }
  fn tetragonal() -> Vec::<Vector3D>{ cell(10.0, 10.0, 20.0, 90.0, 90.0, 90.0) }
  fn orthorhombic() -> Vec::<Vector3D>{
    cell(10.0, 12.0, 14.0, 90.0, 90.0, 90.0)
  }
  fn monoclinic_b() -> Vec::<Vector3D>{
    cell(10.0, 12.0, 14.0, 90.0, 105.0, 90.0)
  }
  fn hexagonal() -> Vec::<Vector3D>{
    cell(10.0, 10.0, 20.0, 90.0, 90.0, 120.0)
  }
  fn rhombohedral() -> Vec::<Vector3D>{ cell(8.0, 8.0, 8.0, 80.0, 80.0, 80.0) }

  // The order of the point group of space group `number` (International
  // Tables Vol. A, crystal classes by space group number).
  fn point_group_order(number: u16) -> usize{
    match number{
      1 => 1, 2 => 2, 3..=9 => 2, 10..=15 => 4, 16..=46 => 4, 47..=74 => 8,
      75..=82 => 4, 83..=122 => 8, 123..=142 => 16, 143..=146 => 3,
      147..=161 => 6, 162..=167 => 12, 168..=174 => 6, 175..=190 => 12,
      191..=194 => 24, 195..=199 => 12, 200..=220 => 24, 221..=230 => 48,
      _ => panic!("no space group {}", number),
    }
  }

  // This function checks that `operators` and the operators `expected`
  // ("x,y,z" form) are the same set, up to lattice translations.
  fn assert_same_operators(operators: &[SymmetryOperation], expected: &[&str],
      label: &str)
  {
    let expected = expected.iter()
      .map(|text| SymmetryOperation::parse(text).unwrap())
      .collect::<Vec::<SymmetryOperation>>();
    assert_eq!(operators.len(), expected.len(), "{}", label);
    for op in expected.iter(){
      assert!(operators.iter().any(|o| o.equals_up_to_lattice(op)),
          "{}: {:?} is missing", label, op);
    }
  }

  // This function returns `representatives` with each of the centring
  // translations `centring` added, as "x,y,z" text.
  fn with_centring(representatives: &[&str], centring: &[&str])
    -> Vec::<String>
  {
    let mut out = Vec::<String>::new();
    for t in centring.iter(){
      for rep in representatives.iter(){
        let parts = rep.split(',').zip(t.split(','))
          .map(|(p, t)| format!("{}+{}", p, t)).collect::<Vec::<String>>();
        out.push(parts.join(","));
      }
    }
    out
  }

  //----------------------------------------------------------------------------
  // Test 1 of plan_pdb_symmetry.md: every setting gives a group with the
  // identity first, no repeated operators, closed under composition, with
  // the order of its point group times the number of centring translations.
  #[test]
  fn test_every_setting_is_a_space_group(){
    assert_eq!(SETTINGS.len(), 530);
    for setting in SETTINGS.iter(){
      let label = setting.label();
      let operators = operators_of_hall(setting.hall)
        .unwrap_or_else(|e| panic!("{}: {}", label, e))
        .iter().map(|op| op.to_operation())
        .collect::<Vec::<SymmetryOperation>>();

      assert!(operators[0].is_identity()
          && operators[0].translation == [0.0;3], "{}", label);
      for (ii, op_i) in operators.iter().enumerate(){
        for op_j in operators[ii + 1..].iter(){
          assert!(!op_i.equals_up_to_lattice(op_j), "{}: repeated", label);
        }
      }
      compose_operators(&operators, &label)
        .unwrap_or_else(|e| panic!("{}: {}", label, e));

      let n_centring = match (setting.hermann_mauguin.chars().next(),
          setting.extension)
      {
        (Some('P'), _) | (Some('R'), 'R') => 1,
        (Some('A' | 'B' | 'C' | 'I'), _) => 2,
        (Some('R'), _) => 3,
        (Some('F'), _) => 4,
        _ => panic!("{}: unknown lattice", label),
      };
      assert_eq!(operators.len(), point_group_order(setting.number)*n_centring,
          "{}", label);
    }
  }
  //----------------------------------------------------------------------------
  // The table lists each space group number, and each symbol once; every
  // symbol is found with and without spaces.
  #[test]
  fn test_table_symbols(){
    for number in 1..=230{
      assert!(SETTINGS.iter().any(|s| s.number == number), "{}", number);
    }
    for (ii, setting) in SETTINGS.iter().enumerate(){
      let n_same = SETTINGS.iter()
        .filter(|s| s.hermann_mauguin == setting.hermann_mauguin).count();
      assert!(n_same == 1 || (n_same == 2 && setting.extension != ' '),
          "{}", setting.hermann_mauguin);
      assert!(SETTINGS[ii + 1..].iter().all(|s| s.label() != setting.label()));
      assert_eq!(find_hermann_mauguin(setting.hermann_mauguin),
          Some(setting.hermann_mauguin));
      assert_eq!(find_hermann_mauguin(&without_spaces(setting.hermann_mauguin)),
          Some(setting.hermann_mauguin));
    }
    // 24 groups have two origin choices (33 symbols, with the cell choices
    // of orthorhombic groups), 7 have hexagonal and rhombohedral axes.
    let count = |e: char| SETTINGS.iter().filter(|s| s.extension == e).count();
    assert_eq!([count('1'), count('2'), count('H'), count('R')],
        [33, 33, 7, 7]);
    let mut numbers = SETTINGS.iter().filter(|s| s.extension == '1')
      .map(|s| s.number).collect::<Vec::<u16>>();
    numbers.dedup();
    assert_eq!(numbers, vec![48, 50, 59, 68, 70, 85, 86, 88, 125, 126, 129,
        130, 133, 134, 137, 138, 141, 142, 201, 203, 222, 224, 227, 228]);
    for (_, full) in SHORT_MONOCLINIC.iter(){
      assert!(SETTINGS.iter()
          .any(|s| without_spaces(s.hermann_mauguin) == *full), "{}", full);
    }
  }
  //----------------------------------------------------------------------------
  // Test 2 of plan_pdb_symmetry.md: operator lists of some settings.
  // Every setting is compared with the operators that spglib lists for its
  // Hall symbol (assets/spglib_space_group_operators.txt), which spglib
  // computes independently of the Hall symbol parser here; the space group
  // number and the setting (origin choice, hexagonal or rhombohedral axes)
  // must agree too. This checks translations and origins, which
  // `test_every_setting_is_a_space_group` cannot.
  #[test]
  fn test_every_setting_against_spglib(){
    let text = std::fs::read_to_string(
        "assets/spglib_space_group_operators.txt").unwrap();
    let normalized = |hall: &str|
      hall.split_whitespace().collect::<Vec::<&str>>().join(" ");
    let mut n_compared = 0;
    let mut found_settings = vec![false; SETTINGS.len()];
    for line in text.lines().filter(|l| !l.starts_with('#')){
      let fields = line.split('|').collect::<Vec::<&str>>();
      let [_, number, choice, hall, operators] = fields[..] else{
        panic!("cannot read \"{}\"", line);
      };
      // Three Hall symbols name two settings each, which have the same
      // operators: " C 2 2 -1ac" (C c c a :1, C c c b :1), " A 2 2 -1ab",
      // and " B 2 2 -1ab"; spglib lists them twice too.
      let Some(idx) = (0..SETTINGS.len()).find(|&ii| !found_settings[ii]
          && normalized(SETTINGS[ii].hall) == normalized(hall))
      else{
        panic!("spglib Hall symbol \"{}\" is not in SETTINGS", hall);
      };
      let setting = &SETTINGS[idx];
      found_settings[idx] = true;

      assert_eq!(setting.number.to_string(), number, "{}", hall);
      // spglib writes the origin choice or axes first, followed by the
      // cell choice ("1cab"); cell choices alone ("b1", "cab") have no
      // setting here.
      let extension = choice.chars().next()
        .filter(|c| "12HR".contains(*c)).unwrap_or(' ');
      assert_eq!(setting.extension, extension, "{}", hall);

      let found = operators_of_hall(setting.hall).unwrap().iter()
        .map(|op| op.to_operation()).collect::<Vec::<SymmetryOperation>>();
      assert_same_operators(&found, &operators.split(';')
          .collect::<Vec::<&str>>(), hall);
      n_compared += 1;
    }
    assert_eq!(n_compared, 530);
    assert!(found_settings.iter().all(|&found| found));
  }
  //----------------------------------------------------------------------------
  // "P 4" is compared with the operators of assets/VO(TCPP-Zn2-bpy).cif;
  // the others with the operators that spglib lists for the same Hall
  // symbol (spglib src/spg_database.c, `symmetry_operations`, Hall numbers
  // 81, 90, 115, 436, 437, 472, 364, 365, 525, 526), an implementation
  // independent of the Hall symbol parser here.
  #[test]
  fn test_operator_lists(){
    let check = |symbol: &str, cell: Vec::<Vector3D>, expected: &[&str]|{
      let found = operators_from_symbol(symbol, &cell, "test.pdb").unwrap();
      assert_same_operators(&found.operators, expected, symbol);
    };

    check("P4", cell(16.644, 16.644, 13.854, 90.0, 90.0, 90.0),
        &["x, y, z", "-x, -y, z", "-y, x, z", "y, -x, z"]);
    check("P 1 21/c 1", monoclinic_b(), &["x,y,z", "-x,-y,-z",
        "-x,y+1/2,-z+1/2", "x,-y+1/2,z+1/2"]);
    check("C 1 2/c 1", monoclinic_b(), &with_centring(&["x,y,z", "-x,-y,-z",
        "-x,y,-z+1/2", "x,-y,z+1/2"], &["0,0,0", "1/2,1/2,0"]).iter()
        .map(|s| s.as_str()).collect::<Vec::<&str>>());
    check("P 21 21 21", orthorhombic(), &["x,y,z", "-x+1/2,-y,z+1/2",
        "x+1/2,-y+1/2,-z", "-x,y+1/2,-z+1/2"]);
    let r_3_h = with_centring(&["x,y,z", "-x,-y,-z", "-y,x-y,z", "y,-x+y,-z",
        "-x+y,-x,z", "x-y,x,-z"], &["0,0,0", "2/3,1/3,1/3", "1/3,2/3,2/3"]);
    let r_3_h = r_3_h.iter().map(|s| s.as_str()).collect::<Vec::<&str>>();
    check("R -3 :H", hexagonal(), &r_3_h);
    check("R -3", hexagonal(), &r_3_h);
    let r_3_r = ["x,y,z", "-x,-y,-z", "z,x,y", "-z,-x,-y", "y,z,x", "-y,-z,-x"];
    check("R -3 :R", rhombohedral(), &r_3_r);
    check("R -3", rhombohedral(), &r_3_r);
    check("P 61 2 2", hexagonal(), &["x,y,z", "x-y,x,z+1/6", "-y,x-y,z+1/3",
        "-x,-y,z+1/2", "-x+y,-x,z+2/3", "y,-x+y,z+5/6", "-y,-x,-z+5/6",
        "-x,-x+y,-z+2/3", "-x+y,y,-z+1/2", "y,x,-z+1/3", "x,x-y,-z+1/6",
        "x-y,-y,-z"]);
    let i = ["0,0,0", "1/2,1/2,1/2"];
    check("I 41/a :1", tetragonal(), &with_centring(&["x,y,z",
        "-y,x+1/2,z+1/4", "-x+1/2,-y+1/2,z+1/2", "y+1/2,-x,z+3/4",
        "-x,-y+1/2,-z+1/4", "y,-x,-z", "x+1/2,y,-z+3/4", "-y+1/2,x+1/2,-z+1/2"],
        &i).iter().map(|s| s.as_str()).collect::<Vec::<&str>>());
    check("I 41/a :2", tetragonal(), &with_centring(&["x,y,z", "-x,-y,-z",
        "-y+3/4,x+1/4,z+1/4", "y+3/4,-x+1/4,-z+1/4", "-x+1/2,-y,z+1/2",
        "x+1/2,y,-z+1/2", "y+3/4,-x+3/4,z+3/4", "-y+3/4,x+3/4,-z+3/4"],
        &i).iter().map(|s| s.as_str()).collect::<Vec::<&str>>());

    let f = ["0,0,0", "0,1/2,1/2", "1/2,0,1/2", "1/2,1/2,0"];
    check("F d -3 m :1", cubic(), &with_centring(&["x,y,z",
        "-y+1/4,x+1/4,z+1/4", "-x,-y+1/2,z+1/2", "y+3/4,-x+1/4,z+3/4",
        "x,-y,-z", "-y+1/4,-x+3/4,-z+3/4", "-x,y+1/2,-z+1/2",
        "y+3/4,x+3/4,-z+1/4", "z,x,y", "z+1/4,-y+1/4,x+1/4", "z+1/2,-x,-y+1/2",
        "z+3/4,y+3/4,-x+1/4", "-z,x,-y", "-z+3/4,-y+1/4,-x+3/4",
        "-z+1/2,-x,y+1/2", "-z+1/4,y+3/4,x+3/4", "y,z,x", "x+1/4,z+1/4,-y+1/4",
        "-y+1/2,z+1/2,-x", "-x+1/4,z+3/4,y+3/4", "-y,-z,x",
        "-x+3/4,-z+3/4,-y+1/4", "y+1/2,-z+1/2,-x", "x+3/4,-z+1/4,y+3/4",
        "-x+1/4,-y+1/4,-z+1/4", "y,-x,-z", "x+1/4,y+3/4,-z+3/4",
        "-y+1/2,x,-z+1/2", "-x+1/4,y+1/4,z+1/4", "y,x+1/2,z+1/2",
        "x+1/4,-y+3/4,z+3/4", "-y+1/2,-x+1/2,z", "-z+1/4,-x+1/4,-y+1/4",
        "-z,y,-x", "-z+3/4,x+1/4,y+3/4", "-z+1/2,-y+1/2,x",
        "z+1/4,-x+1/4,y+1/4", "z+1/2,y,x+1/2", "z+3/4,x+1/4,-y+3/4",
        "z,-y+1/2,-x+1/2", "-y+1/4,-z+1/4,-x+1/4", "-x,-z,y",
        "y+3/4,-z+3/4,x+1/4", "x,-z+1/2,-y+1/2", "y+1/4,z+1/4,-x+1/4",
        "x+1/2,z+1/2,y", "-y+3/4,z+3/4,x+1/4", "-x+1/2,z,-y+1/2"], &f).iter()
        .map(|s| s.as_str()).collect::<Vec::<&str>>());
    check("F d -3 m :2", cubic(), &with_centring(&["x,y,z", "-x,-y,-z",
        "-y,x+1/4,z+1/4", "y,-x+1/4,-z+1/4", "-x+3/4,-y+1/4,z+1/2",
        "x+3/4,y+1/4,-z+1/2", "y+3/4,-x,z+3/4", "-y+3/4,x,-z+3/4",
        "x,-y+1/4,-z+1/4", "-x,y+1/4,z+1/4", "-y,-x,-z", "y,x,z",
        "-x+3/4,y,-z+3/4", "x+3/4,-y,z+3/4", "y+3/4,x+1/4,-z+1/2",
        "-y+3/4,-x+1/4,z+1/2", "z,x,y", "-z,-x,-y", "z+1/4,-y,x+1/4",
        "-z+1/4,y,-x+1/4", "z+1/2,-x+3/4,-y+1/4", "-z+1/2,x+3/4,y+1/4",
        "z+3/4,y+3/4,-x", "-z+3/4,-y+3/4,x", "-z+1/4,x,-y+1/4",
        "z+1/4,-x,y+1/4", "-z,-y,-x", "z,y,x", "-z+3/4,-x+3/4,y",
        "z+3/4,x+3/4,-y", "-z+1/2,y+3/4,x+1/4", "z+1/2,-y+3/4,-x+1/4",
        "y,z,x", "-y,-z,-x", "x+1/4,z+1/4,-y", "-x+1/4,-z+1/4,y",
        "-y+1/4,z+1/2,-x+3/4", "y+1/4,-z+1/2,x+3/4", "-x,z+3/4,y+3/4",
        "x,-z+3/4,-y+3/4", "-y+1/4,-z+1/4,x", "y+1/4,z+1/4,-x", "-x,-z,-y",
        "x,z,y", "y,-z+3/4,-x+3/4", "-y,z+3/4,x+3/4", "x+1/4,-z+1/2,y+3/4",
        "-x+1/4,z+1/2,-y+3/4"], &f).iter()
        .map(|s| s.as_str()).collect::<Vec::<&str>>());
  }
  //----------------------------------------------------------------------------
  // Test 3 of plan_pdb_symmetry.md: the forms of symbols that files use.
  #[test]
  fn test_symbol_forms(){
    let found = |symbol: &str, cell: Vec::<Vector3D>|{
      let m = operators_from_symbol(symbol, &cell, "a.pdb")
        .unwrap_or_else(|e| panic!("{}: {}", symbol, e));
      (m.number.unwrap(), m.hermann_mauguin.unwrap())
    };
    for symbol in ["P 21 21 21", "P212121", "p 21 21 21", " P  21 21 21 ",
        "P2_12_12_1", "P2(1)2(1)2(1)"]
    {
      assert_eq!(found(symbol, orthorhombic()), (19, s("P 21 21 21")),
          "{}", symbol);
    }
    for symbol in ["P 1 21 1", "P 21", "P21", "P1211"]{
      assert_eq!(found(symbol, monoclinic_b()), (4, s("P 1 21 1")),
          "{}", symbol);
    }
    for symbol in ["P21/c", "P 21/c", "P2_1/c", "P2(1)/c", "P 1 21/c 1"]{
      assert_eq!(found(symbol, monoclinic_b()), (14, s("P 1 21/c 1")),
          "{}", symbol);
    }
    assert_eq!(found("P 21/n", monoclinic_b()), (14, s("P 1 21/n 1")));
    assert_eq!(found("C 2/c", monoclinic_b()), (15, s("C 1 2/c 1")));
    assert_eq!(found("Pbca", orthorhombic()), (61, s("P b c a")));
    assert_eq!(found("P -1", monoclinic_b()), (2, s("P -1")));
    assert_eq!(found("P 1", monoclinic_b()), (1, s("P 1")));
    assert_eq!(found("P 1 1 21", cell(10.0, 12.0, 14.0, 90.0, 90.0, 105.0)),
        (4, s("P 1 1 21")));
    assert_eq!(found("H 3", hexagonal()), (146, s("R 3 :H")));
    assert_eq!(found("H 3 2", hexagonal()), (155, s("R 3 2 :H")));
    assert_eq!(found("h 3 :h", hexagonal()), (146, s("R 3 :H")));
    assert_eq!(found("R 3", hexagonal()), (146, s("R 3 :H")));
    assert_eq!(found("R 3", rhombohedral()), (146, s("R 3 :R")));
    assert_eq!(found("R3:R", rhombohedral()), (146, s("R 3 :R")));
    assert_eq!(found("F d -3 m:2", cubic()), (227, s("F d -3 m :2")));
    assert_eq!(found("Fd-3m :1", cubic()), (227, s("F d -3 m :1")));

    let error = |symbol: &str, cell: Vec::<Vector3D>|
      operators_from_symbol(symbol, &cell, "a.pdb").unwrap_err();
    for symbol in ["P 7", "X 1", "", " ", ":1", "P 21 21 21 :1", "P 2 :Q",
        "R 3 :1", "H 3 :R", "H 21 21 21", "P 4 3 2 1"]
    {
      assert_eq!(error(symbol, cubic()),
          CluEError::UnknownSpaceGroupSymbol(s("a.pdb"), s(symbol)));
    }
    assert_eq!(error("F d -3 m", cubic()),
        CluEError::AmbiguousSpaceGroupSymbol(s("a.pdb"), s("F d -3 m"),
          s("\"F d -3 m :1\" and \"F d -3 m :2\"")));
    assert_eq!(error("Pnnn", orthorhombic()),
        CluEError::AmbiguousSpaceGroupSymbol(s("a.pdb"), s("Pnnn"),
          s("\"P n n n :1\" and \"P n n n :2\"")));
  }
  //----------------------------------------------------------------------------
  // Test 4 of plan_pdb_symmetry.md: symbols whose operators do not fit the
  // cell are errors; deviations of the size of CRYST1 rounding are not.
  #[test]
  fn test_metric_check(){
    let incompatible = |symbol: &str, cell: Vec::<Vector3D>|{
      let result = operators_from_symbol(symbol, &cell, "a.pdb");
      assert!(matches!(result, Err(CluEError::SpaceGroupIncompatibleCell(
              ref file, ref sym, _)) if file == "a.pdb" && sym == symbol),
          "{}: {:?}", symbol, result);
    };
    incompatible("P 4", cell(10.0, 10.1, 12.0, 90.0, 90.0, 90.0));
    incompatible("P 4", cell(10.0, 10.0, 12.0, 90.0, 90.0, 90.5));
    incompatible("P 1 21 1", cell(10.0, 12.0, 14.0, 90.0, 90.0, 105.0));
    incompatible("H 3", cell(10.0, 10.0, 20.0, 90.0, 90.0, 90.0));
    incompatible("R 3", cell(10.0, 11.0, 12.0, 90.0, 90.0, 90.0));
    incompatible("R 3 :R", hexagonal());
    incompatible("P 21 21 21", monoclinic_b());
    // A long third edge does not hide a mismatch of the other two
    // (report_audit.md, F1).
    incompatible("P 4", cell(10.0, 10.3, 150.0, 90.0, 90.0, 90.0));
    incompatible("P 4", cell(10.0, 10.0, 150.0, 90.0, 90.0, 91.0));
    incompatible("P 4", cell(30.0, 30.1, 400.0, 90.0, 90.0, 90.0));

    // (10.1^2 - 10^2)/10^2 = 2.0e-2 and 2 cos(90.5°) = -1.7e-2, checked
    // by hand.
    let result = operators_from_symbol("P 4",
        &cell(10.0, 10.0, 12.0, 90.0, 90.0, 90.5), "a.pdb");
    assert_eq!(result, Err(CluEError::SpaceGroupIncompatibleCell(s("a.pdb"),
          s("P 4"), s("the operator -y,x,z does not map the lattice of the \
cell (a = 10.000 Å, b = 10.000 Å, c = 12.000 Å, alpha = 90.00°, beta = 90.00°, \
gamma = 90.50°) onto itself (max_ij |(R^T G R - G)_ij|/(|a_i||a_j|) = 1.7e-2, \
above 1e-3)"))));
    let result = operators_from_symbol("P 4",
        &cell(10.0, 10.1, 12.0, 90.0, 90.0, 90.0), "a.pdb");
    assert!(matches!(result, Err(CluEError::SpaceGroupIncompatibleCell(_, _,
              ref reason)) if reason.ends_with("= 2.0e-2, above 1e-3)")),
        "{:?}", result);

    // CRYST1 rounding: one unit of the last digit of a 3 angstrom edge or of
    // an angle.
    for cell in [cell(10.0, 10.001, 12.0, 90.0, 90.0, 90.0),
        cell(3.0, 3.001, 3.0, 90.0, 90.0, 90.0),
        cell(10.0, 10.0, 12.0, 90.0, 90.0, 90.01),
        cell(10.0, 10.0, 300.0, 90.0, 90.0, 90.01),
        cell(81.234, 81.234, 120.987, 90.0, 90.0, 90.0)]
    {
      operators_from_symbol("P 4", &cell, "a.pdb").unwrap();
    }
    operators_from_symbol("H 3", &cell(81.234, 81.234, 120.987, 90.0, 90.0,
          120.0), "a.pdb").unwrap();

    for cell in [Vec::<Vector3D>::new(), cell(1.0, 1.0, 1.0, 90.0, 90.0, 90.0),
        cell(10.0, 10.0, 12.0, 90.0, 90.0, 180.0)]
    {
      assert_eq!(operators_from_symbol("P 4", &cell, "a.pdb"),
          Err(CluEError::SymmetryWithoutCell(s("a.pdb"))));
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_operators_from_number(){
    let number = |n: u32, cell: Vec::<Vector3D>|
      operators_from_number(n, &cell, "a.cif").map(|m| m.hermann_mauguin);
    assert_eq!(number(19, orthorhombic()), Ok(Some(s("P 21 21 21"))));
    assert_eq!(number(14, monoclinic_b()), Ok(Some(s("P 1 21/c 1"))));
    assert_eq!(number(148, hexagonal()), Ok(Some(s("R -3 :H"))));
    assert_eq!(number(148, rhombohedral()), Ok(Some(s("R -3 :R"))));
    assert_eq!(number(227, cubic()),
        Err(CluEError::AmbiguousSpaceGroupSymbol(s("a.cif"),
            s("F d -3 m (No. 227)"),
            s("\"F d -3 m :1\" and \"F d -3 m :2\""))));
    for n in [0, 231]{
      assert_eq!(number(n, cubic()),
          Err(CluEError::UnknownSpaceGroupNumber(s("a.cif"), n)));
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_operators_from_hall(){
    // A Hall symbol of the table gives its setting.
    let m = operators_from_hall("  -P 2ybc ", &monoclinic_b(), "a.cif")
      .unwrap();
    assert_eq!((m.number, m.hermann_mauguin, m.hall.as_str()),
        (Some(14), Some(s("P 1 21/c 1")), "-P 2ybc"));
    let m = operators_from_hall("-F 4vw 2vw 3", &cubic(), "a.cif").unwrap();
    assert_eq!(m.hermann_mauguin, Some(s("F d -3 m :2")));

    // A Hall symbol that is not in the table: P 21 21 21 with its origin
    // shifted by (1/4, 0, 0).
    let m = operators_from_hall("P 2ac 2ab (3 0 0)", &orthorhombic(), "a.cif")
      .unwrap();
    assert_eq!((m.number, m.hermann_mauguin), (None, None));
    assert_same_operators(&m.operators, &["x,y,z", "-x+1/2+1/2,-y,z+1/2",
        "x+1/2,-y+1/2,-z", "-x+1/2,y+1/2,-z+1/2"], "P 2ac 2ab (3 0 0)");

    // Synonyms of the direction codes and underscores for spaces.
    let m = operators_from_hall("P_3*_-2,", &rhombohedral(), "a.cif").unwrap();
    let reference = operators_from_hall(" P 3* -2'", &rhombohedral(), "a.cif")
      .unwrap();
    assert_eq!(m.operators, reference.operators);

    let error = |hall: &str| operators_from_hall(hall, &cubic(), "a.cif")
      .unwrap_err();
    assert_eq!(error("P 22"), CluEError::InvalidHallSymbol(s("P 22"),
          s("the screw component 2 of a 2-fold axis must be smaller than 2")));
    assert_eq!(error("P 2 (x,y,z)"), CluEError::InvalidHallSymbol(
          s("P 2 (x,y,z)"), s("\"(x,y,z)\" is not an origin shift of three \
integers in twelfths of the cell edges, such as \"(0 0 4)\"; other \
change-of-basis operators are not supported")));
    for hall in ["", "-", "Q 2", "P2", "P", "P 5", "P 2xx", "P 2\"'", "P 2k",
        "P 1x", "P 4\"", "P 21\"", "P 2 (0 0 4", "P 2 (0 0 4) x", "P 2(0 0 4)",
        "P 2 2 2 2 2 3"]
    {
      assert!(matches!(error(hall), CluEError::InvalidHallSymbol(ref h, _)
            if h == hall), "{}: {:?}", hall, error(hall));
    }
    // "P 4 3" has the default 3-fold axis along [111]: group 432.
    let m = operators_from_hall("P 4 3", &cubic(), "a.cif").unwrap();
    assert_eq!((m.number, m.operators.len()), (None, 24));
    // Generators of an infinite group stop at the largest space group order.
    let shear = Seitz::new([[1,1,0],[0,1,0],[0,0,1]], [0;3]);
    assert!(close_group(&[shear]).is_err());
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_seitz_text(){
    let op = Seitz::new([[0,-1,0],[1,-1,0],[0,0,1]], [0,0,4]);
    assert_eq!(op.text(), "-y,x-y,z+1/3");
    let op = Seitz::new([[-1,0,0],[0,0,0],[0,0,1]], [-3,6,0]);
    assert_eq!(op.text(), "-x+3/4,1/2,z");
    assert_eq!(Seitz::identity().shift_origin(&[1,2,3]), Seitz::identity());
  }
}
