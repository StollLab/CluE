use crate::clue_errors::CluEError;
use crate::config::toml_keys::*;
use crate::physical_constants::ANGSTROM;

use std::fmt;

// This module holds the settings of `structure.infer_bonds`, which adds
// bonds from interatomic distances to the bonds of the structure file
// (`Structure::infer_bonds()`).

const PATH_INFER_BONDS: &str = "structure.infer_bonds";

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `InferBondsSetting` is the value of `structure.infer_bonds`: `false`
/// (`Off`, bonds of the structure file only), or `true` or a table (`On`).
#[derive(Debug,Clone,PartialEq)]
pub enum InferBondsSetting{
  Off,
  On(InferBonds),
}

impl InferBondsSetting{
  //----------------------------------------------------------------------------
  /// This function reads the value of `structure.infer_bonds`, where
  /// `unit_of_distance` is the unit of `tolerance` and `min_distance`
  /// in meters.
  pub fn from_toml_value(value: toml::Value, unit_of_distance: f64)
    -> Result<Self,CluEError>
  {
    match value{
      toml::Value::Boolean(false) => Ok(Self::Off),
      toml::Value::Boolean(true) => Ok(Self::On(InferBonds::default())),
      toml::Value::Table(table)
        => Ok(Self::On(InferBonds::from_toml_table(table, unit_of_distance)?)),
      other => Err(CluEError::InvalidTOMLValue(PATH_INFER_BONDS.to_string(),
            "true, false, or a table".to_string(), other.to_string())),
    }
  }
  //----------------------------------------------------------------------------
  /// This function returns the settings with every unset key at its
  /// default (`InferBonds::set_defaults()`), or `None` for `Off`.
  /// An unset `structure.infer_bonds` (`None`) is the default table.
  pub fn resolve(setting: &Option<Self>) -> Option<InferBonds>{
    let mut settings = match setting{
      Some(Self::Off) => return None,
      Some(Self::On(settings)) => settings.clone(),
      None => InferBonds::default(),
    };
    settings.set_defaults();
    Some(settings)
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `InferBonds` holds the keys of the `structure.infer_bonds` table;
/// distances are in meters. Atoms i and j are bonded if
/// `min_distance <= d_ij < fudge_factor*(r_i + r_j) + tolerance`.
/// `selection` is the key `where`: which inferred bonds are used.
/// `metal_radii` selects the covalent radii of Mn, Fe, and Co;
/// `set_defaults()` leaves it unset with van der Waals radii.
#[derive(Debug,Clone,Default,PartialEq)]
pub struct InferBonds{
  pub selection: Option<BondSelection>,
  pub radii: Option<RadiusTable>,
  pub fudge_factor: Option<f64>,
  pub tolerance: Option<f64>,
  pub min_distance: Option<f64>,
  pub metal_radii: Option<MetalRadii>,
}

impl InferBonds{
  //----------------------------------------------------------------------------
  // This function reads the `structure.infer_bonds` table. Unknown keys
  // are reported by the key check (`check_toml_keys()`).
  fn from_toml_table(table: toml::Table, unit_of_distance: f64)
    -> Result<Self,CluEError>
  {
    let mut settings = InferBonds::default();
    for (key, value) in table.into_iter(){
      let path = format!("{}.{}", PATH_INFER_BONDS, key);
      match key.as_str(){
        KEY_INFER_WHERE => settings.selection = Some(
            BondSelection::from_toml_value(&value, &path)?),
        KEY_INFER_RADII => settings.radii = Some(
            RadiusTable::from_toml_value(&value, &path)?),
        KEY_INFER_FUDGE_FACTOR => settings.fudge_factor = Some(
            number_from_toml(&value, &path)?),
        KEY_INFER_TOLERANCE => settings.tolerance = Some(
            number_from_toml(&value, &path)?*unit_of_distance),
        KEY_INFER_MIN_DISTANCE => settings.min_distance = Some(
            number_from_toml(&value, &path)?*unit_of_distance),
        KEY_INFER_METAL_RADII => settings.metal_radii = Some(
            MetalRadii::from_toml_value(&value, &path)?),
        _ => (),
      }
    }
    Ok(settings)
  }
  //----------------------------------------------------------------------------
  /// This function sets every unset key to its default: `where = "missing"`,
  /// covalent radii, `fudge_factor` 1.0 and `tolerance` 0.45 Å with
  /// covalent radii or 0.55 and 0 with van der Waals radii, `min_distance`
  /// 0.4 Å, and, with covalent radii only, `metal_radii = "low-spin"`.
  /// The defaults with covalent radii are the connect-the-dots rule of 
  /// RDKit and Open Babel (`ConnectTheDots`: r1 + r2 + 0.45 Å, 0.4 Å); 
  /// those of the factor and tolerance with van der Waals radii are those 
  /// of MDAnalysis (`guess_bonds`, `fudge_factor = 0.55`).
  /// Covalent radii are the default because the van der Waals rule misses
  /// S-S bonds longer than 0.55*(1.80 + 1.80) Å = 1.98 Å, such as the
  /// 1.999 Å S-S bond of the spin label R1 in 
  /// assets/1omp_K26R1_0.003228966616048703.pdb.
  pub fn set_defaults(&mut self){
    if self.selection.is_none(){
      self.selection = Some(BondSelection::Missing);
    }
    let radii = *self.radii.get_or_insert(RadiusTable::Covalent);
    let (fudge_factor, tolerance) = match radii{
      RadiusTable::VanDerWaals => (0.55, 0.0),
      RadiusTable::Covalent => (1.0, 0.45*ANGSTROM),
    };
    if self.fudge_factor.is_none(){
      self.fudge_factor = Some(fudge_factor);
    }
    if self.tolerance.is_none(){
      self.tolerance = Some(tolerance);
    }
    if self.min_distance.is_none(){
      self.min_distance = Some(0.4*ANGSTROM);
    }
    if radii == RadiusTable::Covalent && self.metal_radii.is_none(){
      self.metal_radii = Some(MetalRadii::LowSpin);
    }
  }
  //----------------------------------------------------------------------------
  /// This function returns the problems of the settings, for
  /// `Config::check_completeness()`: a `fudge_factor` that is not a
  /// positive number, a `tolerance` or `min_distance` that is negative or
  /// not finite, and `metal_radii` with `radii = "van-der-waals"`: van der
  /// Waals radii have no spin state.
  pub fn problems(&self) -> Vec::<String>{
    let mut problems = Vec::<String>::new();
    if let Some(f) = self.fudge_factor{
      if !(f.is_finite() && f > 0.0){
        problems.push(format!("{}.{} must be a positive number, but it is {}",
              PATH_INFER_BONDS, KEY_INFER_FUDGE_FACTOR, f));
      }
    }
    for (key, value) in [(KEY_INFER_TOLERANCE, self.tolerance),
      (KEY_INFER_MIN_DISTANCE, self.min_distance)]
    {
      if let Some(d) = value{
        if !(d.is_finite() && d >= 0.0){
          problems.push(format!("{}.{} must be a number >= 0, but it is {} \
angstroms", PATH_INFER_BONDS, key, d/ANGSTROM));
        }
      }
    }
    let radii = self.radii.unwrap_or(RadiusTable::Covalent);
    if radii == RadiusTable::VanDerWaals{
      if let Some(metal_radii) = self.metal_radii{
        problems.push(format!("{}.{} = \"{}\" requires {}.{} = \"{}\": \
van der Waals radii have no spin state", PATH_INFER_BONDS,
              KEY_INFER_METAL_RADII, metal_radii, PATH_INFER_BONDS,
              KEY_INFER_RADII, RadiusTable::Covalent));
      }
    }
    problems
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `BondSelection` is `structure.infer_bonds.where`: which inferred bonds
/// are used.
/// `Missing`: a bond only if at least one of the two atoms has no bond
/// from the file. `Add`: every inferred bond, together with the bonds of
/// the file. `Replace`: inferred bonds only.
#[derive(Debug,Clone,Copy,PartialEq)]
pub enum BondSelection{
  Missing,
  Add,
  Replace,
}

impl BondSelection{
  //----------------------------------------------------------------------------
  fn from_toml_value(value: &toml::Value, path: &str)
    -> Result<Self,CluEError>
  {
    match value.as_str(){
      Some(KEY_INFER_WHERE_MISSING) => Ok(Self::Missing),
      Some(KEY_INFER_WHERE_ADD) => Ok(Self::Add),
      Some(KEY_INFER_WHERE_REPLACE) => Ok(Self::Replace),
      _ => Err(CluEError::InvalidTOMLValue(path.to_string(),
            format!("\"{}\", \"{}\", or \"{}\"", KEY_INFER_WHERE_MISSING,
              KEY_INFER_WHERE_ADD, KEY_INFER_WHERE_REPLACE),
            value.to_string())),
    }
  }
  //----------------------------------------------------------------------------
}

impl fmt::Display for BondSelection{
  fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result{
    let key = match self{
      Self::Missing => KEY_INFER_WHERE_MISSING,
      Self::Add => KEY_INFER_WHERE_ADD,
      Self::Replace => KEY_INFER_WHERE_REPLACE,
    };
    write!(f, "{}", key)
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `RadiusTable` is `structure.infer_bonds.radii`: the atomic radii
/// (`structure::atomic_radii`).
#[derive(Debug,Clone,Copy,PartialEq)]
pub enum RadiusTable{
  VanDerWaals,
  Covalent,
}

impl RadiusTable{
  //----------------------------------------------------------------------------
  fn from_toml_value(value: &toml::Value, path: &str)
    -> Result<Self,CluEError>
  {
    match value.as_str(){
      Some(KEY_INFER_RADII_VDW) => Ok(Self::VanDerWaals),
      Some(KEY_INFER_RADII_COVALENT) => Ok(Self::Covalent),
      _ => Err(CluEError::InvalidTOMLValue(path.to_string(),
            format!("\"{}\" or \"{}\"", KEY_INFER_RADII_VDW,
              KEY_INFER_RADII_COVALENT), value.to_string())),
    }
  }
  //----------------------------------------------------------------------------
}

impl fmt::Display for RadiusTable{
  fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result{
    let key = match self{
      Self::VanDerWaals => KEY_INFER_RADII_VDW,
      Self::Covalent => KEY_INFER_RADII_COVALENT,
    };
    write!(f, "{}", key)
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `MetalRadii` is `structure.infer_bonds.metal_radii`: the low-spin or
/// high-spin covalent radius of Mn, Fe, and Co (Cordero et al. 2008).
#[derive(Debug,Clone,Copy,PartialEq)]
pub enum MetalRadii{
  LowSpin,
  HighSpin,
}

impl MetalRadii{
  //----------------------------------------------------------------------------
  fn from_toml_value(value: &toml::Value, path: &str)
    -> Result<Self,CluEError>
  {
    match value.as_str(){
      Some(KEY_INFER_METAL_LOW_SPIN) => Ok(Self::LowSpin),
      Some(KEY_INFER_METAL_HIGH_SPIN) => Ok(Self::HighSpin),
      _ => Err(CluEError::InvalidTOMLValue(path.to_string(),
            format!("\"{}\" or \"{}\"", KEY_INFER_METAL_LOW_SPIN,
              KEY_INFER_METAL_HIGH_SPIN), value.to_string())),
    }
  }
  //----------------------------------------------------------------------------
}

impl fmt::Display for MetalRadii{
  fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result{
    let key = match self{
      Self::LowSpin => KEY_INFER_METAL_LOW_SPIN,
      Self::HighSpin => KEY_INFER_METAL_HIGH_SPIN,
    };
    write!(f, "{}", key)
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//------------------------------------------------------------------------------
// This function returns the number `value` (an integer or a float).
pub(super) fn number_from_toml(value: &toml::Value, path: &str) 
  -> Result<f64,CluEError>
{
  match value{
    toml::Value::Float(x) => Ok(*x),
    toml::Value::Integer(n) => Ok(*n as f64),
    other => Err(CluEError::InvalidTOMLValue(path.to_string(),
          "a number".to_string(), other.to_string())),
  }
}
//------------------------------------------------------------------------------

#[cfg(test)]
mod tests{
  use super::*;
  use crate::config::Config;
  use crate::io::FromTOMLString;

  //----------------------------------------------------------------------------
  // This function returns the config of a [structure] table with `lines`.
  fn config_with(lines: &str) -> Result<Config,CluEError>{
    Config::from_toml_string(&format!("[structure]\n{}\n", lines))
  }
  //----------------------------------------------------------------------------
  // The default, true, false, the three forms of the table, the values of
  // each key, the radius-dependent defaults, and units.
  #[test]
  fn test_infer_bonds_settings(){
    let default = InferBonds{
      selection: Some(BondSelection::Missing),
      radii: Some(RadiusTable::Covalent),
      fudge_factor: Some(1.0),
      tolerance: Some(0.45*ANGSTROM),
      min_distance: Some(0.4*ANGSTROM),
      metal_radii: Some(MetalRadii::LowSpin),
    };
    // No key and true give the default table; false is off.
    let config = config_with("").unwrap();
    assert_eq!(config.infer_bonds, Some(InferBondsSetting::On(default.clone())));
    let config = config_with("infer_bonds = true").unwrap();
    assert_eq!(config.infer_bonds, Some(InferBondsSetting::On(default.clone())));
    let config = config_with("infer_bonds = false").unwrap();
    assert_eq!(config.infer_bonds, Some(InferBondsSetting::Off));
    assert_eq!(InferBondsSetting::resolve(&config.infer_bonds), None);
    assert_eq!(InferBondsSetting::resolve(&None), Some(default.clone()));

    // A number and a string are errors.
    for value in ["1", "\"yes\""]{
      assert!(matches!(config_with(&format!("infer_bonds = {}", value)),
            Err(CluEError::InvalidTOMLValue(..))), "{}", value);
    }

    // The three forms of a table.
    // With van der Waals radii, the defaults of fudge_factor and tolerance
    // are those of van der Waals radii, and metal_radii stays unset.
    let forms = [
      "infer_bonds.where = \"add\"\ninfer_bonds.radii = \"van-der-waals\"",
      "infer_bonds = {where = \"add\", radii = \"van-der-waals\"}",
      "[structure.infer_bonds]\nwhere = \"add\"\nradii = \"van-der-waals\"",
    ];
    let van_der_waals = InferBonds{
      selection: Some(BondSelection::Add),
      radii: Some(RadiusTable::VanDerWaals),
      fudge_factor: Some(0.55),
      tolerance: Some(0.0),
      min_distance: Some(0.4*ANGSTROM),
      metal_radii: None,
    };
    for form in forms.iter(){
      let config = config_with(form).unwrap();
      assert_eq!(config.infer_bonds,
          Some(InferBondsSetting::On(van_der_waals.clone())), "{}", form);
    }

    // Each value of where, radii, and metal_radii.
    for (value, expected) in [("missing", BondSelection::Missing),
      ("add", BondSelection::Add), ("replace", BondSelection::Replace)]
    {
      let config = config_with(&format!("infer_bonds.where = \"{}\"", value))
        .unwrap();
      let settings = InferBondsSetting::resolve(&config.infer_bonds).unwrap();
      assert_eq!(settings.selection, Some(expected));
    }
    for (value, expected) in [("low-spin", MetalRadii::LowSpin),
      ("high-spin", MetalRadii::HighSpin)]
    {
      let config = config_with(&format!("infer_bonds.radii = \"covalent\"
          infer_bonds.metal_radii = \"{}\"", value)).unwrap();
      let settings = InferBondsSetting::resolve(&config.infer_bonds).unwrap();
      assert_eq!(settings.metal_radii, Some(expected));
      assert!(settings.problems().is_empty());
    }
    for key in ["where", "radii", "metal_radii"]{
      assert!(matches!(config_with(&format!("infer_bonds.{} = \"x\"", key)),
            Err(CluEError::InvalidTOMLValue(..))), "{}", key);
    }

    // Values set by the user are kept with either table; units.
    for radii in ["van-der-waals", "covalent"]{
      let config = config_with(&format!("infer_bonds.radii = \"{}\"
          infer_bonds.fudge_factor = 0.7
          infer_bonds.tolerance = 0.1
          infer_bonds.min_distance = 0", radii)).unwrap();
      let settings = InferBondsSetting::resolve(&config.infer_bonds).unwrap();
      assert_eq!(settings.fudge_factor, Some(0.7));
      assert!((settings.tolerance.unwrap() - 0.1*ANGSTROM).abs() < 1e-24);
      assert_eq!(settings.min_distance, Some(0.0));
    }
    let config = Config::from_toml_string("units.distance = \"nm\"
        structure.infer_bonds.tolerance = 0.01").unwrap();
    let settings = InferBondsSetting::resolve(&config.infer_bonds).unwrap();
    assert!((settings.tolerance.unwrap() - 0.1*ANGSTROM).abs() < 1e-24);
  }
  //----------------------------------------------------------------------------
  // Values out of range and metal_radii with van der Waals radii are
  // problems; keys out of place are rejected by the key check.
  #[test]
  fn test_infer_bonds_problems(){
    let problems = |lines: &str| {
      let config = config_with(lines).unwrap();
      InferBondsSetting::resolve(&config.infer_bonds).unwrap().problems()
    };
    assert!(problems("").is_empty());
    assert_eq!(problems("infer_bonds.fudge_factor = 0").len(), 1);
    assert_eq!(problems("infer_bonds.fudge_factor = -1.0").len(), 1);
    assert_eq!(problems("infer_bonds.fudge_factor = nan").len(), 1);
    assert_eq!(problems("infer_bonds.tolerance = -0.1").len(), 1);
    assert_eq!(problems("infer_bonds.min_distance = -0.1").len(), 1);
    assert_eq!(problems("infer_bonds.min_distance = inf").len(), 1);
    // metal_radii with the default (covalent) radii is valid.
    assert!(problems("infer_bonds.metal_radii = \"high-spin\"").is_empty());
    assert_eq!(problems("infer_bonds.metal_radii = \"low-spin\"
        infer_bonds.radii = \"van-der-waals\"").len(), 1);
    assert_eq!(problems("infer_bonds.metal_radii = \"high-spin\"
        infer_bonds.radii = \"van-der-waals\"").len(), 1);

    // An unknown key of the table, and a key of the table in [structure].
    assert!(matches!(config_with("infer_bonds.wher = \"add\""),
          Err(CluEError::InvalidTOMLKeys(..))));
    assert!(matches!(config_with("radii = \"covalent\""),
          Err(CluEError::InvalidTOMLKeys(..))));
  }
  //----------------------------------------------------------------------------
  // The settings enter the physics fingerprint.
  #[test]
  fn test_infer_bonds_fingerprint(){
    let fingerprint = |lines: &str| config_with(lines).unwrap()
      .physics_fingerprint();
    let default = fingerprint("");
    assert_eq!(fingerprint("infer_bonds = true"), default);
    assert_ne!(fingerprint("infer_bonds = false"), default);
    assert_ne!(fingerprint("infer_bonds.where = \"add\""), default);
    assert_ne!(fingerprint("infer_bonds.tolerance = 0.1"), default);
  }
  //----------------------------------------------------------------------------
}
