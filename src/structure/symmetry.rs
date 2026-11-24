use crate::clue_errors::CluEError;
use crate::space_3d::Vector3D;
use crate::structure::reciprocal_vectors;

// This module holds crystallographic symmetry operators and symmetry codes,
// independent of the file format they are read from.
// An operator acts on fractional coordinates f as f' = R f + t, with an
// integer matrix R and a translation t, in the notation of International
// Tables for Crystallography, Vol. A; CIF files write it as "-y,x-y,z+1/3".
// A symmetry code "n_klm" names the image R_n f + t_n + (k-5, l-5, m-5) of an
// atom, where n numbers the operators from 1; "n" alone is "n_555":
// https://it.iucr.org/Ga/ch4o1v0001/Igeom_bond_site_symmetry_.html

// The tolerance for comparing translations of operators, in fractions of the
// cell edges. Translations in space groups are multiples of 1/12, so this
// tolerance separates them, and it accepts translations written as decimals
// with three or more digits, such as 0.333 for 1/3.
const TRANSLATION_TOLERANCE: f64 = 1e-3;
// The tolerance for rounding the elements of a rotation that is converted
// from Cartesian to fractional coordinates. The cell parameters of a PDB
// CRYST1 record (three decimals for lengths, two for angles) and the six
// decimals of REMARK 290 SMTRY records make the elements differ from
// integers by about 1e-4 at most.
const ROTATION_TOLERANCE: f64 = 1e-2;

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `SymmetryOperation` is a symmetry operator that acts on fractional
/// coordinates f as f' = `rotation` f + `translation`.
#[derive(Debug,Clone,PartialEq)]
pub struct SymmetryOperation{
  pub rotation: [[i32;3];3],
  pub translation: [f64;3],
}
//------------------------------------------------------------------------------
impl SymmetryOperation{
  /// This function returns the identity operator "x,y,z".
  pub fn identity() -> Self{
    SymmetryOperation{
      rotation: [[1,0,0],[0,1,0],[0,0,1]],
      translation: [0.0; 3],
    }
  }
  //----------------------------------------------------------------------------
  /// This function reads an operator written as three comma separated
  /// expressions in x, y, and z, such as "x,y,z", "-x+1/2,y,-z", "1/2+x", or
  /// "x-y,-y,1/3-z".
  /// Letters may be upper or lower case, and spaces are ignored.
  /// Each expression is a sum of terms with signs: x, y, or z, each at most
  /// once, and numbers such as "1/2", "0.5", or "1".
  /// The rotation must have determinant 1 or -1.
  pub fn parse(text: &str) -> Result<Self,CluEError>{
    let error = |reason: &str| CluEError::InvalidSymmetryOperation(
        text.to_string(), reason.to_string());

    let compact = text.chars().filter(|c| !c.is_whitespace())
      .flat_map(|c| c.to_lowercase()).collect::<String>();
    let parts = compact.split(',').collect::<Vec::<&str>>();
    if parts.len() != 3{
      return Err(error("it must have three comma separated parts"));
    }

    let mut rotation = [[0;3];3];
    let mut translation = [0.0;3];
    for (row, part) in parts.iter().enumerate(){
      (rotation[row], translation[row]) = parse_expression(part)
        .map_err(|reason| error(&reason))?;
    }

    let det = determinant(&rotation);
    if det != 1 && det != -1{
      return Err(error(&format!(
              "its rotation has determinant {}, but it must be 1 or -1", det)));
    }

    Ok(SymmetryOperation{rotation, translation})
  }
  //----------------------------------------------------------------------------
  /// This function returns `true` if the operator is the identity, up to a
  /// lattice translation.
  pub fn is_identity(&self) -> bool{
    self.equals_up_to_lattice(&SymmetryOperation::identity())
  }
  //----------------------------------------------------------------------------
  /// This function returns `true` if the operator and `other` have the same
  /// rotation and translations that differ by a lattice translation.
  pub fn equals_up_to_lattice(&self, other: &SymmetryOperation) -> bool{
    self.rotation == other.rotation
      && self.translation.iter().zip(other.translation.iter())
      .all(|(t0,t1)| {
        let d = t0 - t1;
        (d - d.round()).abs() < TRANSLATION_TOLERANCE
      })
  }
  //----------------------------------------------------------------------------
  /// This function returns the operator that applies `first` and then
  /// `self`: f' = R (R_1 f + t_1) + t = (R R_1) f + (R t_1 + t).
  pub fn after(&self, first: &SymmetryOperation) -> SymmetryOperation{
    let mut rotation = [[0;3];3];
    let mut translation = self.translation;
    for row in 0..3{
      for col in 0..3{
        rotation[row][col] = (0..3)
          .map(|ii| self.rotation[row][ii]*first.rotation[ii][col]).sum();
        translation[row] += self.rotation[row][col] as f64
          *first.translation[col];
      }
    }
    SymmetryOperation{rotation, translation}
  }
  //----------------------------------------------------------------------------
  /// This function returns the fractional coordinates R f + t.
  pub fn apply(&self, f: &[f64;3]) -> [f64;3]{
    let mut out = self.translation;
    for (row, out_row) in out.iter_mut().enumerate(){
      for (col, f_col) in f.iter().enumerate(){
        *out_row += self.rotation[row][col] as f64 * f_col;
      }
    }
    out
  }
  //----------------------------------------------------------------------------
  /// This function returns the operator that acts on Cartesian coordinates
  /// r (meters) as r' = `rotation` r + `translation` (`translation` in
  /// meters), as an operator on the fractional coordinates of the cell with
  /// edges `cell_edges`.
  /// With A the matrix whose columns are the cell edges, r = A f, so
  /// f' = (A^-1 R A) f + A^-1 t; the rows of A^-1 are the reciprocal vectors
  /// of the cell.
  /// The fractional rotation of a symmetry operator of the lattice is an
  /// integer matrix; elements within `ROTATION_TOLERANCE` of an integer are
  /// rounded to it. The translation is not rounded.
  /// `text` names the operator in error messages.
  /// It errs if the cell has no volume, or if the fractional rotation is not
  /// an integer matrix with determinant 1 or -1, which is the case if the
  /// operator is given in another Cartesian frame than the cell.
  pub fn from_cartesian(text: &str, rotation: &[[f64;3];3],
      translation: &[f64;3], cell_edges: &[Vector3D])
    -> Result<Self,CluEError>
  {
    let error = |reason: String| CluEError::InvalidSymmetryOperation(
        text.to_string(), reason);
    let Some(reciprocal) = reciprocal_vectors(cell_edges) else{
      return Err(error("the unit cell has no volume, so the operator cannot \
be converted to fractional coordinates".to_string()));
    };

    let mut fractional_rotation = [[0;3];3];
    let mut fractional_translation = [0.0;3];
    for (ii, g) in reciprocal.iter().enumerate(){
      for (jj, edge) in cell_edges.iter().enumerate(){
        // (A^-1 R A)_ij = g_i . (R a_j)
        let rotated = Vector3D::from([0,1,2].map(|row| (0..3)
              .map(|col| rotation[row][col]*edge.elements[col]).sum::<f64>()));
        let element = g.dot(&rotated);
        let rounded = element.round();
        if (element - rounded).abs() > ROTATION_TOLERANCE{
          return Err(error(format!("its rotation in the fractional \
coordinates of the unit cell has the element {} in row {}, column {}, which \
is not an integer; the operator may be in another Cartesian frame than the \
unit cell", element, ii + 1, jj + 1)));
        }
        fractional_rotation[ii][jj] = rounded as i32;
      }
      fractional_translation[ii] = g.dot(&Vector3D::from(*translation));
    }

    let det = determinant(&fractional_rotation);
    if det != 1 && det != -1{
      return Err(error(format!(
              "its rotation has determinant {}, but it must be 1 or -1", det)));
    }
    Ok(SymmetryOperation{rotation: fractional_rotation,
      translation: fractional_translation})
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
// This function reads one expression of an operator, such as "-x+1/2" or
// "x-y", and returns its row of the rotation and its translation, or the
// reason it cannot.
// `text` is lower case and has no spaces.
fn parse_expression(text: &str) -> Result<([i32;3],f64),String>{
  if text.is_empty(){
    return Err("one of its parts is empty".to_string());
  }

  let bytes = text.as_bytes();
  let mut row = [0;3];
  let mut translation = 0.0;
  let mut idx = 0;
  while idx < bytes.len(){
    // Every term but the first has a sign.
    let sign = match bytes[idx]{
      b'+' => { idx += 1; 1 },
      b'-' => { idx += 1; -1 },
      _ if idx == 0 => 1,
      _ => return Err(format!("\"{}\" has a term without a sign", text)),
    };
    let Some(&first) = bytes.get(idx) else{
      return Err(format!("\"{}\" ends with a sign", text));
    };

    match first{
      b'x' | b'y' | b'z' => {
        let col = (first - b'x') as usize;
        if row[col] != 0{
          return Err(format!("\"{}\" has {} more than once", text,
                first as char));
        }
        row[col] = sign;
        idx += 1;
      },
      b'0'..=b'9' | b'.' => {
        let start = idx;
        while idx < bytes.len()
          && matches!(bytes[idx], b'0'..=b'9' | b'.' | b'/')
        {
          idx += 1;
        }
        let number = &text[start..idx];
        let value = parse_number(number).ok_or_else(||
            format!("\"{}\" is not a number", number))?;
        // A number must not multiply a variable, as in "2x".
        if idx < bytes.len() && !matches!(bytes[idx], b'+' | b'-'){
          return Err(format!("\"{}\" has a factor on a variable; only x, y, \
and z with signs are allowed", text));
        }
        translation += sign as f64 * value;
      },
      _ => return Err(format!("\"{}\" has the character \"{}\"", text,
            first as char)),
    }
  }

  Ok((row, translation))
}
//------------------------------------------------------------------------------
// This function reads a number such as "1", "0.5", or "1/2",
// or returns `None`.
fn parse_number(text: &str) -> Option<f64>{
  let value = match text.split_once('/'){
    Some((numerator, denominator)) => {
      if numerator.contains('.') || denominator.contains(['.','/']){
        return None;
      }
      let numerator = numerator.parse::<u32>().ok()?;
      let denominator = denominator.parse::<u32>().ok()?;
      if denominator == 0{
        return None;
      }
      numerator as f64/denominator as f64
    },
    None => text.parse::<f64>().ok()?,
  };
  value.is_finite().then_some(value)
}
//------------------------------------------------------------------------------
// This function returns the determinant of `m`.
fn determinant(m: &[[i32;3];3]) -> i32{
  m[0][0]*(m[1][1]*m[2][2] - m[1][2]*m[2][1])
    - m[0][1]*(m[1][0]*m[2][2] - m[1][2]*m[2][0])
    + m[0][2]*(m[1][0]*m[2][1] - m[1][1]*m[2][0])
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `SymmetryCode` names a symmetry image of an atom: the operator with index
/// `operator` in a list of operators, followed by the lattice translation
/// `translation` in units of the cell edges.
#[derive(Debug,Clone,Copy,PartialEq,Eq)]
pub struct SymmetryCode{
  pub operator: usize,
  pub translation: [i32;3],
}
//------------------------------------------------------------------------------
impl SymmetryCode{
  /// This function returns the code "1_555": the first operator, which is
  /// usually the identity, without translation.
  pub fn first_operator() -> Self{
    SymmetryCode{operator: 0, translation: [0;3]}
  }
  //----------------------------------------------------------------------------
  /// This function reads a symmetry code "n_klm" or "n", where n >= 1
  /// numbers the operators from 1 and k, l, and m are single digits;
  /// the translation is (k-5, l-5, m-5), and "n" is "n_555".
  /// `operator` is n - 1. If the file numbers its operators with IDs other
  /// than 1, 2, ..., the reader maps n to the index of the operator.
  /// Surrounding spaces are ignored.
  pub fn parse(text: &str) -> Result<Self,CluEError>{
    let error = || CluEError::InvalidSymmetryCode(text.to_string());
    let trimmed = text.trim();
    let (number, klm) = match trimmed.split_once('_'){
      Some((number, klm)) => (number, Some(klm)),
      None => (trimmed, None),
    };

    if number.is_empty() || !number.bytes().all(|c| c.is_ascii_digit()){
      return Err(error());
    }
    let number = number.parse::<usize>().map_err(|_| error())?;
    if number == 0{
      return Err(error());
    }

    let mut translation = [0;3];
    if let Some(klm) = klm{
      let digits = klm.as_bytes();
      if digits.len() != 3 || !digits.iter().all(|c| c.is_ascii_digit()){
        return Err(error());
      }
      for (t, digit) in translation.iter_mut().zip(digits.iter()){
        *t = (digit - b'0') as i32 - 5;
      }
    }

    Ok(SymmetryCode{operator: number - 1, translation})
  }
  //----------------------------------------------------------------------------
  /// This function returns the fractional coordinates of the image of `f`
  /// under the code, R f + t + translation, where R and t are those of
  /// `operators[self.operator]`.
  /// It returns `None` if there is no such operator.
  pub fn apply(&self, operators: &[SymmetryOperation], f: &[f64;3])
    -> Option<[f64;3]>
  {
    let mut out = operators.get(self.operator)?.apply(f);
    for (out_i, t) in out.iter_mut().zip(self.translation.iter()){
      *out_i += *t as f64;
    }
    Some(out)
  }
  //----------------------------------------------------------------------------
}
//------------------------------------------------------------------------------
impl std::fmt::Display for SymmetryCode{
  // Codes with translations of -5 to 4 are written as "n_klm", others with
  // the translation in parentheses.
  fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result{
    if self.translation.iter().all(|t| (-5..=4).contains(t)){
      write!(f, "{}_{}{}{}", self.operator + 1, self.translation[0] + 5,
          self.translation[1] + 5, self.translation[2] + 5)
    }else{
      write!(f, "{} ({},{},{})", self.operator + 1, self.translation[0],
          self.translation[1], self.translation[2])
    }
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[cfg(test)]
mod tests{
  use super::*;
  //----------------------------------------------------------------------------
  // This function returns the operator with `rotation` and `translation`.
  fn op(rotation: [[i32;3];3], translation: [f64;3]) -> SymmetryOperation{
    SymmetryOperation{rotation, translation}
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_symmetry_operation(){
    assert_eq!(SymmetryOperation::parse("x,y,z").unwrap(),
        SymmetryOperation::identity());
    assert_eq!(SymmetryOperation::parse("-x+1/2,y,-z").unwrap(),
        op([[-1,0,0],[0,1,0],[0,0,-1]], [0.5,0.0,0.0]));
    assert_eq!(SymmetryOperation::parse("1/2+x, Y ,+Z").unwrap(),
        op([[1,0,0],[0,1,0],[0,0,1]], [0.5,0.0,0.0]));
    // Hexagonal operator, from the file text with quotes removed.
    assert_eq!(SymmetryOperation::parse(" x-y, -y, 1/3-z ").unwrap(),
        op([[1,-1,0],[0,-1,0],[0,0,-1]], [0.0,0.0,1.0/3.0]));
    assert_eq!(SymmetryOperation::parse("-y,x,z+0.25").unwrap(),
        op([[0,-1,0],[1,0,0],[0,0,1]], [0.0,0.0,0.25]));
    assert_eq!(SymmetryOperation::parse("x+1/2+1/2,y,z").unwrap(),
        op([[1,0,0],[0,1,0],[0,0,1]], [1.0,0.0,0.0]));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_symmetry_operation_errors(){
    for text in ["x,y", "x,y,z,x", "x,y,w", "2x,y,z", "2*x,y,z", "x/0,y,z",
        "x,y,1/0", "x,,z", "x+x,y,z", "xy,y,z", "x,y,z+", "x,y,1/2",
        "x,x,z", "1.5.2+x,y,z", "x,y,+-z"]
    {
      let result = SymmetryOperation::parse(text);
      assert!(matches!(result, Err(CluEError::InvalidSymmetryOperation(..))),
          "{}: {:?}", text, result);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_symmetry_operation_apply_and_after(){
    // 4-fold rotation of P4, "-y,x,z".
    let four = SymmetryOperation::parse("-y,x,z").unwrap();
    assert_eq!(four.apply(&[0.3,0.1,0.2]), [-0.1,0.3,0.2]);

    // Applying it twice gives the 2-fold rotation "-x,-y,z".
    let two = SymmetryOperation::parse("-x,-y,z").unwrap();
    assert!(four.after(&four).equals_up_to_lattice(&two));

    // R (R_1 f + t_1) + t for operators with translations.
    let a = SymmetryOperation::parse("-x+1/2,y,-z").unwrap();
    let b = SymmetryOperation::parse("y,x+1/4,z+1/2").unwrap();
    let f = [0.1,0.2,0.3];
    let ab = a.after(&b).apply(&f);
    let expected = a.apply(&b.apply(&f));
    for ii in 0..3{
      assert!((ab[ii] - expected[ii]).abs() < 1e-15);
    }

    // Identity up to lattice translations.
    assert!(SymmetryOperation::parse("x+1,y,z-1").unwrap().is_identity());
    assert!(SymmetryOperation::parse("x,y,z+0.0001").unwrap().is_identity());
    assert!(!SymmetryOperation::parse("x+1/2,y,z").unwrap().is_identity());
    assert!(!two.is_identity());
    assert!(SymmetryOperation::parse("x,y,z+0.333").unwrap()
        .equals_up_to_lattice(&SymmetryOperation::parse("x,y,z-2/3").unwrap()));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_parse_symmetry_code(){
    assert_eq!(SymmetryCode::parse("4_565").unwrap(),
        SymmetryCode{operator: 3, translation: [0,1,0]});
    assert_eq!(SymmetryCode::parse("3").unwrap(),
        SymmetryCode{operator: 2, translation: [0,0,0]});
    assert_eq!(SymmetryCode::parse(" 1_556 ").unwrap(),
        SymmetryCode{operator: 0, translation: [0,0,1]});
    assert_eq!(SymmetryCode::parse("12_091").unwrap(),
        SymmetryCode{operator: 11, translation: [-5,4,-4]});
    assert_eq!(SymmetryCode::parse("1_555").unwrap(),
        SymmetryCode::first_operator());

    for text in ["0_555", "4_56", "4_5655", "x", "", "_555", "4_", "4_a55",
        "-1_555", "4 _565", "4_5 6"]
    {
      assert_eq!(SymmetryCode::parse(text),
          Err(CluEError::InvalidSymmetryCode(text.to_string())), "{}", text);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_symmetry_code_apply_and_display(){
    let operators = ["x,y,z", "-x,-y,z", "-y,x,z", "y,-x,z"].iter()
      .map(|s| SymmetryOperation::parse(s).unwrap())
      .collect::<Vec::<SymmetryOperation>>();

    // C5 of assets/VO(TCPP-Zn2-bpy).cif under 4_565 is at (y, 1-x, z).
    let code = SymmetryCode::parse("4_565").unwrap();
    let f = code.apply(&operators, &[0.3544,0.3544,0.2530]).unwrap();
    let expected = [0.3544,0.6456,0.2530];
    for ii in 0..3{
      assert!((f[ii] - expected[ii]).abs() < 1e-12);
    }
    assert_eq!(code.to_string(), "4_565");

    // Code 5_555 names no operator of P4.
    let code = SymmetryCode::parse("5_555").unwrap();
    assert_eq!(code.apply(&operators, &f), None);

    let code = SymmetryCode{operator: 0, translation: [5,0,-6]};
    assert_eq!(code.to_string(), "1 (5,0,-6)");
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_symmetry_operation_from_cartesian(){
    use crate::physical_constants::ANGSTROM;
    use crate::structure::cell::cell_edges_from_parameters;
    let identity = [[1.0,0.0,0.0],[0.0,1.0,0.0],[0.0,0.0,1.0]];
    let close = |op: &SymmetryOperation, expected: &SymmetryOperation|{
      assert_eq!(op.rotation, expected.rotation);
      for ii in 0..3{
        assert!((op.translation[ii] - expected.translation[ii]).abs() < 1e-9,
            "{:?} {:?}", op, expected);
      }
    };

    // P 1 21 1 in a monoclinic cell: the screw axis along b, with half of
    // b = 20 A as the Cartesian translation (REMARK 290 SMTRY, operator 2).
    let edges = cell_edges_from_parameters(10.0, 20.0, 30.0, 90.0, 100.0,
        90.0);
    let op = SymmetryOperation::from_cartesian("2",
        &[[-1.0,0.0,0.0],[0.0,1.0,0.0],[0.0,0.0,-1.0]],
        &[0.0, 10.0*ANGSTROM, 0.0], &edges).unwrap();
    close(&op, &SymmetryOperation::parse("-x,y+1/2,-z").unwrap());
    let op = SymmetryOperation::from_cartesian("1", &identity, &[0.0;3],
        &edges).unwrap();
    assert!(op.is_identity());

    // A threefold axis along c in a hexagonal cell, with the six decimals
    // of SMTRY records: a goes to b and b to -a-b, so "-y,x-y,z+1/3".
    let edges = cell_edges_from_parameters(10.0, 10.0, 15.0, 90.0, 90.0,
        120.0);
    let threefold = [[-0.5,-0.866025,0.0],[0.866025,-0.5,0.0],[0.0,0.0,1.0]];
    let op = SymmetryOperation::from_cartesian("2", &threefold,
        &[0.0, 0.0, 5.0*ANGSTROM], &edges).unwrap();
    close(&op, &SymmetryOperation::parse("-y,x-y,z+1/3").unwrap());

    // A fourfold axis does not map the hexagonal lattice onto itself.
    let fourfold = [[0.0,-1.0,0.0],[1.0,0.0,0.0],[0.0,0.0,1.0]];
    match SymmetryOperation::from_cartesian("3", &fourfold, &[0.0;3], &edges){
      Err(CluEError::InvalidSymmetryOperation(text, reason)) => {
        assert_eq!(text, "3");
        assert!(reason.contains("not an integer"), "{}", reason);
      },
      other => panic!("{:?}", other),
    }
    // An integer matrix with determinant 0.
    let edges = cell_edges_from_parameters(10.0, 10.0, 10.0, 90.0, 90.0,
        90.0);
    let singular = [[1.0,0.0,0.0],[1.0,0.0,0.0],[0.0,0.0,1.0]];
    assert!(matches!(SymmetryOperation::from_cartesian("4", &singular,
          &[0.0;3], &edges),
        Err(CluEError::InvalidSymmetryOperation(_, reason))
          if reason.contains("determinant 0")));
    // No unit cell.
    assert!(matches!(SymmetryOperation::from_cartesian("1", &identity,
          &[0.0;3], &[]),
        Err(CluEError::InvalidSymmetryOperation(_, reason))
          if reason.contains("no volume")));
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
