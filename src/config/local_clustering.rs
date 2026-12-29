use crate::clue_errors::CluEError;
use crate::config::infer_bonds::number_from_toml;
use crate::config::toml_keys::*;

use std::fmt;

// This module holds the settings of `cluster_expansion.clustering.local`,
// which selects the clusters of local CCE
// (`cluster::find_local_clusters::find_local_cluster_set()`).

const PATH_LOCAL: &str = "cluster_expansion.clustering.local";

/// The default of `cluster_expansion.clustering.local.tolerance`, a relative
/// tolerance: it finds costs that are equal up to rounding.
pub const DEFAULT_LOCAL_TOLERANCE: f64 = 1e-12;

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `LocalClusteringSetting` is the value of
/// `cluster_expansion.clustering.local`: `false` (`Off`, all connected
/// clusters), or `true` or a table (`On`, local CCE).
#[derive(Debug,Clone,PartialEq)]
pub enum LocalClusteringSetting{
  Off,
  On(LocalClustering),
}

impl LocalClusteringSetting{
  //----------------------------------------------------------------------------
  /// This function reads the value of `cluster_expansion.clustering.local`.
  pub fn from_toml_value(value: toml::Value) -> Result<Self,CluEError>{
    match value{
      toml::Value::Boolean(false) => Ok(Self::Off),
      toml::Value::Boolean(true) => Ok(Self::On(LocalClustering::default())),
      toml::Value::Table(table)
        => Ok(Self::On(LocalClustering::from_toml_table(table)?)),
      other => Err(CluEError::InvalidTOMLValue(PATH_LOCAL.to_string(),
            "true, false, or a table".to_string(), other.to_string())),
    }
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `LocalClustering` holds the keys of the
/// `cluster_expansion.clustering.local` table.
/// `localizer` is the cost of a pair of spins, `number` how many of the
/// lowest unique cluster costs are used for each block, and `tolerance` the
/// relative difference up to which two cluster costs are equal.
#[derive(Debug,Clone,PartialEq)]
pub struct LocalClustering{
  pub localizer: Localizer,
  pub number: usize,
  pub tolerance: f64,
}

impl Default for LocalClustering{
  fn default() -> Self{
    LocalClustering{
      localizer: Localizer::Distance,
      number: 1,
      tolerance: DEFAULT_LOCAL_TOLERANCE,
    }
  }
}

impl LocalClustering{
  //----------------------------------------------------------------------------
  // This function reads the `cluster_expansion.clustering.local` table; keys
  // that are not set keep their defaults. Unknown keys are reported by the
  // key check (`check_toml_keys()`).
  fn from_toml_table(table: toml::Table) -> Result<Self,CluEError>{
    let mut settings = LocalClustering::default();
    for (key, value) in table.iter(){
      let path = format!("{}.{}", PATH_LOCAL, key);
      match key.as_str(){
        KEY_LOCAL_LOCALIZER => settings.localizer
          = Localizer::from_toml_value(value, &path)?,
        KEY_LOCAL_NUMBER => settings.number
          = match value.as_integer().and_then(|n| usize::try_from(n).ok()){
            Some(number) => number,
            None => return Err(CluEError::InvalidTOMLValue(path,
                  "a positive integer".to_string(), value.to_string())),
          },
        KEY_LOCAL_TOLERANCE => settings.tolerance
          = number_from_toml(value, &path)?,
        _ => (),
      }
    }
    Ok(settings)
  }
  //----------------------------------------------------------------------------
  /// This function returns the problems of the settings, for
  /// `Config::check_completeness()`: `number = 0`, and a `tolerance` that is
  /// negative or not finite.
  pub fn problems(&self) -> Vec::<String>{
    let mut problems = Vec::<String>::new();
    if self.number == 0{
      problems.push(format!("{}.{} must be at least 1, but it is 0",
            PATH_LOCAL, KEY_LOCAL_NUMBER));
    }
    if !(self.tolerance.is_finite() && self.tolerance >= 0.0){
      problems.push(format!("{}.{} must be a finite number >= 0, but it is {}",
            PATH_LOCAL, KEY_LOCAL_TOLERANCE, self.tolerance));
    }
    problems
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `Localizer` is `cluster_expansion.clustering.local.localizer`: the cost
/// of a pair of bath spins.
/// `Distance`: the distance between the spins.
/// `CouplingXXYY`: 1/b with b = |D_xx + D_yy|, where D is the coupling
/// tensor of the two spins.
#[derive(Debug,Clone,Copy,PartialEq)]
pub enum Localizer{
  Distance,
  CouplingXXYY,
}

impl Localizer{
  //----------------------------------------------------------------------------
  fn from_toml_value(value: &toml::Value, path: &str)
    -> Result<Self,CluEError>
  {
    match value.as_str(){
      Some(KEY_CUTOFF_DISTANCE) => Ok(Self::Distance),
      Some(KEY_CUTOFF_COUPLING) => Ok(Self::CouplingXXYY),
      _ => Err(CluEError::InvalidTOMLValue(path.to_string(),
            format!("\"{}\" or \"{}\"", KEY_CUTOFF_DISTANCE,
              KEY_CUTOFF_COUPLING), value.to_string())),
    }
  }
  //----------------------------------------------------------------------------
}

impl fmt::Display for Localizer{
  fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result{
    let key = match self{
      Self::Distance => KEY_CUTOFF_DISTANCE,
      Self::CouplingXXYY => KEY_CUTOFF_COUPLING,
    };
    write!(f, "{}", key)
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


#[cfg(test)]
mod tests{
  use super::*;
  use crate::config::Config;
  use crate::io::FromTOMLString;

  //----------------------------------------------------------------------------
  // This function returns `Config::local_clustering` for the input `toml`.
  fn setting_of(toml: &str) -> Result<LocalClusteringSetting,CluEError>{
    let config = Config::from_toml_string(toml)?;
    Ok(config.local_clustering.unwrap())
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_local_clustering_values(){
    assert_eq!(setting_of("").unwrap(), LocalClusteringSetting::Off);
    assert_eq!(setting_of("cluster_expansion.clustering.local = false")
        .unwrap(), LocalClusteringSetting::Off);

    let defaults = LocalClusteringSetting::On(LocalClustering{
      localizer: Localizer::Distance, number: 1, tolerance: 1e-12});
    for toml in ["cluster_expansion.clustering.local = true",
      "[cluster_expansion.clustering.local]"]
    {
      assert_eq!(setting_of(toml).unwrap(), defaults, "{}", toml);
    }

    assert_eq!(setting_of(r##"
        [cluster_expansion.clustering.local]
        localizer = "coupling_xx_yy"
        number = 3
        tolerance = 1e-3
        "##).unwrap(), LocalClusteringSetting::On(LocalClustering{
      localizer: Localizer::CouplingXXYY, number: 3, tolerance: 1e-3}));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_local_clustering_errors_name_the_key(){
    for (value, message) in [
      ("local = 2", "cluster_expansion.clustering.local must be true, false, \
or a table, but got 2"),
      ("local.localizer = \"angle\"",
       "cluster_expansion.clustering.local.localizer must be \"distance\" or \
\"coupling_xx_yy\", but got \"angle\""),
      ("local.number = -1", "cluster_expansion.clustering.local.number must \
be a positive integer, but got -1"),
      ("local.number = 1.5", "cluster_expansion.clustering.local.number must \
be a positive integer, but got 1.5"),
      ("local.tolerance = \"small\"",
       "cluster_expansion.clustering.local.tolerance must be a number, but \
got \"small\""),
    ]{
      let err = setting_of(&format!("[cluster_expansion.clustering]\n{}",
            value)).unwrap_err();
      assert_eq!(err.to_string(), message);
    }
    // An unknown key is found by the key check.
    let err = setting_of("cluster_expansion.clustering.local.radius_ = 1")
      .unwrap_err();
    assert_eq!(err, CluEError::InvalidTOMLKeys(vec![
          "cluster_expansion.clustering.local.radius_: unknown key"
          .to_string()]));
  }
  //----------------------------------------------------------------------------
}
