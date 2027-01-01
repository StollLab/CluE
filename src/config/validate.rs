//! Checks of the input before a run: the key check of the parsed TOML
//! (`check_toml_keys`), and the completeness check of a `Config`
//! (`Config::check_completeness`).
use crate::clue_errors::CluEError;
use crate::config::{
  CentralSpinFrame, ClusterMethod, ClusterSource, Config, InferBondsSetting,
  LocalClusteringSetting, OrientationAveraging,
  CentralSpinPopulation, DetectionOp, PartitionTableConfig,
};
use crate::cluster::partition::PartitioningMethod;
use crate::config::particle_config::TensorSpecifier;
use crate::config::pulse_sequence::PulseSequence;
use crate::config::toml_keys::*;
use crate::isotopes::Isotope;
use crate::ndarray_linalg_eigh_workaround::eigh_hermitian;
use crate::physical_constants::ONE;

use ndarray::array;
use ndarray_linalg::UPLO;
use std::path::Path;

// A ratio of the largest to the smallest absolute principal value of
// central_spin.g_matrix above this counts as strongly anisotropic
// (`Config::zeeman_frame_warning()`). Below it, averages of the zero-delay
// amplitude change by less than about 6e-4 with the arbitrary choices named 
// there (plan_norm.md, Q18).
const STRONG_G_ANISOTROPY: f64 = 1.1;

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
// Keys of the tables of the input file.
// The key names are the ones read by `ConfigTOML` and the structs of its
// tables (src/config/config_toml.rs), `ParticleConfig`, 
// `ParticleProperties`, `IsotopeProperties`, `EigSpecifier`
// (src/config/particle_config.rs), and `ParticleFilter` and
// `VectorSpecifier` (src/structure/particle_filter.rs).

// The top level holds only tables.
const TOP_LEVEL_KEYS: [&str; 10] = [
  "units",
  "structure",
  "central_spin",
  "groups",
  "conditions",
  "orientations",
  "pulse_sequence",
  "cluster_expansion",
  "run",
  "output",
];

const UNITS_KEYS: [&str; 4] = [
  "distance",
  "energy",
  "magnetic_field",
  "time",
];

const STRUCTURE_KEYS: [&str; 9] = [
  "file",
  "pdb_model_index",
  KEY_RESIDUE_NUMBERS,
  KEY_STRUCTURE_SERIALS,
  "radius",
  "replicate_unit_cell",
  "clash_distance",
  "clash_distance_pbc",
  KEY_INFER_BONDS,
];

// The table of structure.infer_bonds.
const INFER_BONDS_KEYS: [&str; 6] = [
  KEY_INFER_WHERE,
  KEY_INFER_RADII,
  KEY_INFER_FUDGE_FACTOR,
  KEY_INFER_TOLERANCE,
  KEY_INFER_MIN_DISTANCE,
  KEY_INFER_METAL_RADII,
];

// An entry of a structure.file array given as a table.
const STRUCTURE_FILE_KEYS: [&str; 2] = [
  "file",
  "weight",
];

const CENTRAL_SPIN_KEYS: [&str; 13] = [
  "coherence_transfer_pathways",
  "density_matrix",
  "detection_operator",
  "drop_unpolarized_density_matrix",
  "frame",
  "g_matrix",
  "identity",
  "max_spherical_tensor_rank",
  "multiplicity",
  "position",
  "transition",
  "weight_tolerance",
  "zerofield",
];

const CONDITIONS_KEYS: [&str; 3] = [
  "magnetic_field",
  "rotating_frame_frequency",
  "temperature",
];

const ORIENTATIONS_KEYS: [&str; 6] = [
  "file",
  "grid",
  "number",
  "vector",
  "vector_grid",
  "weight_tolerance",
];

const PULSE_SEQUENCE_KEYS: [&str; 5] = [
  "sequence",
  "number_timepoints",
  "tau_increments",
  "number_timepoints2",
  "tau2_increments",
];

const CLUSTER_EXPANSION_KEYS: [&str; 5] = [
  "method",
  "max_cluster_size",
  "ensemble",
  "mean_fields",
  "clustering",
];

const CLUSTERING_KEYS: [&str; 9] = [
  "file",
  "max_spins",
  "partitioning",
  "kmeans_size",
  "kmeans_iter_cap",
  "partition_table",
  "connect_rotors",
  KEY_LOCAL_CLUSTERING,
  "pair_cutoffs",
];

// The table of cluster_expansion.clustering.local.
const LOCAL_CLUSTERING_KEYS: [&str; 3] = [
  KEY_LOCAL_LOCALIZER,
  KEY_LOCAL_NUMBER,
  KEY_LOCAL_TOLERANCE,
];

const PAIR_CUTOFFS_KEYS: [&str; 7] = [
  KEY_CUTOFF_COUPLING,
  KEY_CUTOFF_DELTA_HF,
  KEY_CUTOFF_DIPOLE_PERP,
  KEY_CUTOFF_DISTANCE,
  KEY_CUTOFF_HAHN_MOD_DEPTH,
  KEY_CUTOFF_HAHN_TAYLOR_4,
  KEY_CUTOFF_DELTA_ZEEMAN,
];

const RUN_KEYS: [&str; 4] = [
  "rng_seed",
  "number_runs",
  "parallel",
  "cluster_batch_size",
];

const OUTPUT_KEYS: [&str; 15] = [
  "directory",
  KEY_OUT_AUX_SIGS,
  KEY_OUT_BATH,
  KEY_OUT_BATH_SPINS,
  KEY_OUT_CLU_SIGS,
  KEY_OUT_CLUSTERS,
  KEY_OUT_CENTRAL_SPIN,
  KEY_OUT_ROTORS,
  KEY_OUT_METHYL_PARTITIONS,
  KEY_OUT_ORI_GRID,
  KEY_OUT_ORI_SIGS,
  KEY_OUT_PART_TAB,
  KEY_OUT_PRIMARY_CELL,
  KEY_OUT_SANS_SPIN_SIGS,
  KEY_OUT_TENSORS,
];

// The isotope tables of a group are checked by `is_isotope_key()`.
const GROUP_KEYS: [&str; 8] = [
  KEY_NAME,
  KEY_ABUNDANCE_TOL,
  KEY_ISOTOPES,
  KEY_DROP_PROB,
  KEY_ISO_COSUBSTITUTE,
  KEY_CELLS,
  KEY_REQUIRE,
  KEY_FORBID,
];

const REQUIRE_KEYS: [&str; 9] = [
  KEY_SELE_CHAIN_IDS,
  KEY_SELE_ELEMENTS,
  KEY_SELE_INDICES,
  KEY_SELE_NAMES,
  KEY_SELE_RESIDUES,
  KEY_SELE_RES_NUMS,
  KEY_SELE_SERIALS,
  KEY_SELE_DISTANCE,
  KEY_BONDED_TO,
];

const FORBID_KEYS: [&str; 8] = [
  KEY_SELE_CHAIN_IDS,
  KEY_SELE_ELEMENTS,
  KEY_SELE_INDICES,
  KEY_SELE_NAMES,
  KEY_SELE_RESIDUES,
  KEY_SELE_RES_NUMS,
  KEY_SELE_SERIALS,
  KEY_BONDED_TO,
];

// The seven atom attributes.
const BONDED_TO_KEYS: [&str; 7] = [
  KEY_SELE_CHAIN_IDS,
  KEY_SELE_ELEMENTS,
  KEY_SELE_INDICES,
  KEY_SELE_NAMES,
  KEY_SELE_RESIDUES,
  KEY_SELE_RES_NUMS,
  KEY_SELE_SERIALS,
];

const ISOTOPE_KEYS: [&str; 7] = [
  KEY_ISO_ACTIVE,
  KEY_ISO_C3_TUNNEL_SPLITTING,
  KEY_ISO_ELEC_QUADRUPOLE,
  KEY_ISO_EXCHANGE_COUPLING,
  KEY_ISO_G_MATRIX,
  KEY_ISO_HYPERFINE,
  KEY_ISO_ZEROFIELD,
];

const TENSOR_KEYS: [&str; 4] = [
  KEY_EIG_VALUES,
  KEY_EIG_AXES,
  KEY_IST_COEF,
  KEY_STEVENS_COEF,
];

const AXES_KEYS: [&str; 3] = [KEY_EIG_X_AXIS, KEY_EIG_Y_AXIS, KEY_EIG_Z_AXIS];

const AXIS_KEYS: [&str; 6] = [
  KEY_VEC_SPECIFIER_FROM,
  KEY_VEC_SPECIFIER_FROM_BONDED_TO,
  KEY_VEC_SPECIFIER_FROM_SAME_MOLECULE_AS,
  KEY_VEC_SPECIFIER_TO,
  KEY_VEC_SPECIFIER_TO_BONDED_TO,
  KEY_VEC_SPECIFIER_TO_SAME_MOLECULE_AS,
];
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
// Keys of the input format before 1.0.0, which are rejected with a hint to
// what replaced them.

// The top-level keys and tables of the old format, and where they moved.
const MOVED_TOP_LEVEL_KEYS: [(&str,&str); 35] = [
  ("clash_distance", "structure.clash_distance"),
  ("clash_distance_pbc", "structure.clash_distance_pbc"),
  ("cluster_batch_size", "run.cluster_batch_size"),
  ("cluster_method", "cluster_expansion.method"),
  ("cluster_source", "cluster_expansion.clustering.file"),
  ("detected_spin", "central_spin"),
  ("connect_exchange_groups", 
   "cluster_expansion.clustering.connect_rotors"),
  ("ensemble_cce", "cluster_expansion.ensemble"),
  ("input_structure_file", "structure.file"),
  ("kmeans_iter_cap", "cluster_expansion.clustering.kmeans_iter_cap"),
  ("kmeans_size", "cluster_expansion.clustering.kmeans_size"),
  ("magnetic_field", "conditions.magnetic_field"),
  ("max_cluster_size", "cluster_expansion.max_cluster_size"),
  ("max_spherical_tensor_rank", "central_spin.max_spherical_tensor_rank"),
  ("max_spins", "cluster_expansion.clustering.max_spins"),
  ("mean_fields", "cluster_expansion.mean_fields"),
  ("number_runs", "run.number_runs"),
  ("number_timepoints", "pulse_sequence.number_timepoints"),
  ("number_timepoints2", "pulse_sequence.number_timepoints2"),
  ("output_directory", "output.directory"),
  ("partition_table", "cluster_expansion.clustering.partition_table"),
  ("partitioning", "cluster_expansion.clustering.partitioning"),
  ("pdb_model_index", "structure.pdb_model_index"),
  ("radius", "structure.radius"),
  ("replicate_unit_cell", "structure.replicate_unit_cell"),
  ("rng_seed", "run.rng_seed"),
  ("run_in_parallel", "run.parallel"),
  ("tau_increments", "pulse_sequence.tau_increments"),
  ("tau2_increments", "pulse_sequence.tau2_increments"),
  ("temperature", "conditions.temperature"),
  ("unit_of_distance", "units.distance"),
  ("unit_of_energy", "units.energy"),
  ("unit_of_magnetic_field", "units.magnetic_field"),
  ("unit_of_time", "units.time"),
  ("pair_cutoffs", "cluster_expansion.clustering.pair_cutoffs"),
];

// The old key pulse_sequence is now the table [pulse_sequence]; 
// an old value, which is not a table, moved to pulse_sequence.sequence.
const OLD_KEY_PULSE_SEQUENCE: &str = "pulse_sequence";

// The keys that were removed, because the code did not use them or because
// their setting is now fixed by other settings, by the table they were in, 
// with the reason.
const REMOVED_KEYS: [(Schema,&str,&str); 20] = [
  (Schema::TopLevel, "min_cell_size", "it was read but never used"),
  (Schema::TopLevel, "max_cell_size", "it was read but never used"),
  (Schema::TopLevel, "pulses", "[[pulses]] was read but never used; the \
pulses are built from central_spin.transition"),
  (Schema::CentralSpin, "electric_quadrupole", "it was read but never \
used; the isotope key electric_quadrupole of [[groups]] is unchanged"),
  (Schema::PairCutoffs, "coupling", "it was never read; the coupling cutoff \
is coupling_xx_yy"),
  (Schema::Output, "structure_pdb", "renamed to bath_spins, which is off \
by default"),
  (Schema::Output, "config", "it was read but never used"),
  (Schema::Output, "info", "each [output] switch has its own default; set \
the switches instead"),
  (Schema::TopLevel, "run_name", REMOVED_RUN_NAME),
  (Schema::Output, "run_name", REMOVED_RUN_NAME),
  (Schema::Group, "include", "renamed to require"),
  (Schema::Group, "exclude", "renamed to forbid"),
  (Schema::TopLevel, "populations", REMOVED_POPULATIONS),
  (Schema::ClusterExpansion, "populations", REMOVED_POPULATIONS),
  (Schema::TopLevel, "thermalize_cluster_populations", 
   REMOVED_THERMALIZE_CLUSTER_POPULATIONS),
  (Schema::ClusterExpansion, "thermalize_cluster_populations",
   REMOVED_THERMALIZE_CLUSTER_POPULATIONS),
  (Schema::Output, "detected_spin", "renamed to central_spin"),
  (Schema::Clustering, "connect_exchange_groups", "renamed to connect_rotors"),
  (Schema::Output, "exchange_groups", "renamed to rotors"),
  (Schema::Isotope, "abundance", "moved to the group key isotopes, for \
example isotopes = {1H = 0.9, 2H = 0.1}"),
];

// Why populations was removed.
const REMOVED_POPULATIONS: &str = "the bath state is set by \
cluster_expansion.method, cluster_expansion.ensemble and \
conditions.temperature (see the change log of 1.0.0-dev)";

// Why thermalize_cluster_populations was removed.
const REMOVED_THERMALIZE_CLUSTER_POPULATIONS: &str = "ensemble gCCE uses \
the thermal state of the central spin and cluster when \
central_spin.density_matrix is not given, and otherwise the central-spin \
state times the bath thermal state (see the change log of 1.0.0-dev)";

// Why run_name was removed.
const REMOVED_RUN_NAME: &str = "output directories are now named \
automatically: each structure gets its own directory structure_<n>/ in the \
output directory, with one run_<k>/ directory per instance (see the change \
log of 1.0.0-dev)";

// The old group table that the require and forbid tables and the group
// key cells replace.
const OLD_KEY_SELECTION: &str = "selection";

// The keys of the old selection table that the group key cells replaces.
const OLD_CELL_KEYS: [&str; 2] = ["cell_type", "primary_cell"];

// The atom attributes of the old selection table, and their new names.
const OLD_SELECTION_ATTRIBUTES: [(&str,&str); 7] = [
  ("chain_ids", KEY_SELE_CHAIN_IDS),
  ("elements", KEY_SELE_ELEMENTS),
  ("indices", KEY_SELE_INDICES),
  ("names", KEY_SELE_NAMES),
  ("residues", KEY_SELE_RESIDUES),
  ("residue_sequence_numbers", KEY_SELE_RES_NUMS),
  ("serials", KEY_SELE_SERIALS),
];
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `Schema` lists the kinds of tables in the input file.
#[derive(Debug,Clone,Copy,PartialEq)]
enum Schema{
  TopLevel,
  Units,
  Structure,
  StructureFile,
  InferBonds,
  CentralSpin,
  Group,
  Require,
  Forbid,
  BondedTo,
  Isotope,
  Isotopes,
  Tensor,
  Axes,
  Axis,
  Conditions,
  Orientations,
  PulseSequence,
  ClusterExpansion,
  Clustering,
  LocalClustering,
  PairCutoffs,
  Run,
  Output,
}

const ALL_SCHEMAS: [Schema; 24] = [
  Schema::TopLevel,
  Schema::Units,
  Schema::Structure,
  Schema::StructureFile,
  Schema::InferBonds,
  Schema::CentralSpin,
  Schema::Group,
  Schema::Require,
  Schema::Forbid,
  Schema::BondedTo,
  Schema::Isotope,
  Schema::Isotopes,
  Schema::Tensor,
  Schema::Axes,
  Schema::Axis,
  Schema::Conditions,
  Schema::Orientations,
  Schema::PulseSequence,
  Schema::ClusterExpansion,
  Schema::Clustering,
  Schema::LocalClustering,
  Schema::PairCutoffs,
  Schema::Run,
  Schema::Output,
];

impl Schema{
  //----------------------------------------------------------------------------
  // This function returns the fixed keys of the table.
  fn keys(&self) -> &'static [&'static str]{
    match self{
      Schema::TopLevel => &TOP_LEVEL_KEYS,
      Schema::Units => &UNITS_KEYS,
      Schema::Structure => &STRUCTURE_KEYS,
      Schema::StructureFile => &STRUCTURE_FILE_KEYS,
      Schema::InferBonds => &INFER_BONDS_KEYS,
      Schema::CentralSpin => &CENTRAL_SPIN_KEYS,
      Schema::Group => &GROUP_KEYS,
      Schema::Require => &REQUIRE_KEYS,
      Schema::Forbid => &FORBID_KEYS,
      Schema::BondedTo => &BONDED_TO_KEYS,
      Schema::Isotope => &ISOTOPE_KEYS,
      // The keys of the isotopes table are checked by `is_isotope_key()`.
      Schema::Isotopes => &[],
      Schema::Tensor => &TENSOR_KEYS,
      Schema::Axes => &AXES_KEYS,
      Schema::Axis => &AXIS_KEYS,
      Schema::Conditions => &CONDITIONS_KEYS,
      Schema::Orientations => &ORIENTATIONS_KEYS,
      Schema::PulseSequence => &PULSE_SEQUENCE_KEYS,
      Schema::ClusterExpansion => &CLUSTER_EXPANSION_KEYS,
      Schema::Clustering => &CLUSTERING_KEYS,
      Schema::LocalClustering => &LOCAL_CLUSTERING_KEYS,
      Schema::PairCutoffs => &PAIR_CUTOFFS_KEYS,
      Schema::Run => &RUN_KEYS,
      Schema::Output => &OUTPUT_KEYS,
    }
  }
  //----------------------------------------------------------------------------
  // This function returns `true` if `key` is allowed in the table.
  fn allows(&self, key: &str) -> bool{
    self.keys().contains(&key)
      || ((*self == Schema::Group || *self == Schema::Isotopes)
          && is_isotope_key(key))
  }
  //----------------------------------------------------------------------------
  // This function returns the kind of table that the value of `key` is,
  // if the value is a table (`false`) or an array of tables (`true`).
  // Keys whose values are not tables give `None`.
  // Keys whose values may be a table or an array, such as tensors and
  // axes, are tables only when given as tables.
  fn child(&self, key: &str) -> Option<(Schema,bool)>{
    match self{
      Schema::TopLevel => match key{
        "units" => Some((Schema::Units,false)),
        "structure" => Some((Schema::Structure,false)),
        "central_spin" => Some((Schema::CentralSpin,false)),
        "groups" => Some((Schema::Group,true)),
        "conditions" => Some((Schema::Conditions,false)),
        "orientations" => Some((Schema::Orientations,false)),
        "pulse_sequence" => Some((Schema::PulseSequence,false)),
        "cluster_expansion" => Some((Schema::ClusterExpansion,false)),
        "run" => Some((Schema::Run,false)),
        "output" => Some((Schema::Output,false)),
        _ => None,
      },
      Schema::CentralSpin => match key{
        "g_matrix" | "zerofield" => Some((Schema::Tensor,false)),
        _ => None,
      },
      Schema::Group => {
        if key == KEY_REQUIRE{
          Some((Schema::Require,false))
        }else if key == KEY_FORBID{
          Some((Schema::Forbid,false))
        }else if key == KEY_ISOTOPES{
          Some((Schema::Isotopes,false))
        }else if is_isotope_key(key){
          Some((Schema::Isotope,false))
        }else{
          None
        }
      },
      Schema::Require | Schema::Forbid => match key{
        KEY_BONDED_TO => Some((Schema::BondedTo,false)),
        _ => None,
      },
      Schema::Isotope => match key{
        KEY_ISO_G_MATRIX | KEY_ISO_HYPERFINE | KEY_ISO_ELEC_QUADRUPOLE
          | KEY_ISO_ZEROFIELD => Some((Schema::Tensor,false)),
        _ => None,
      },
      Schema::Tensor => match key{
        KEY_EIG_AXES => Some((Schema::Axes,false)),
        _ => None,
      },
      Schema::Axes => Some((Schema::Axis,false)),
      // structure.file is a string or an array of strings and tables.
      Schema::Structure => match key{
        "file" => Some((Schema::StructureFile,true)),
        // structure.infer_bonds is a boolean or a table.
        KEY_INFER_BONDS => Some((Schema::InferBonds,false)),
        _ => None,
      },
      Schema::ClusterExpansion => match key{
        "clustering" => Some((Schema::Clustering,false)),
        _ => None,
      },
      Schema::Clustering => match key{
        "pair_cutoffs" => Some((Schema::PairCutoffs,false)),
        // cluster_expansion.clustering.local is a boolean or a table.
        KEY_LOCAL_CLUSTERING => Some((Schema::LocalClustering,false)),
        _ => None,
      },
      Schema::Units | Schema::StructureFile | Schema::InferBonds
        | Schema::BondedTo | Schema::Isotopes | Schema::Axis
        | Schema::Conditions | Schema::Orientations | Schema::PulseSequence
        | Schema::LocalClustering | Schema::PairCutoffs | Schema::Run 
        | Schema::Output => None,
    }
  }
  //----------------------------------------------------------------------------
  // This function names the table in messages.
  fn description(&self) -> &'static str{
    match self{
      Schema::TopLevel => "the top level",
      Schema::Units => "[units]",
      Schema::Structure => "[structure]",
      Schema::StructureFile => "a table of the structure.file array \
(file, weight)",
      Schema::InferBonds => "[structure.infer_bonds]",
      Schema::CentralSpin => "[central_spin]",
      Schema::Group => "[[groups]]",
      Schema::Require => "the require table of [[groups]]",
      Schema::Forbid => "the forbid table of [[groups]]",
      Schema::BondedTo => "a bonded_to table of [[groups]] \
(require.bonded_to, forbid.bonded_to)",
      Schema::Isotope => "an isotope table of [[groups]]",
      Schema::Isotopes => "the isotopes table of [[groups]]",
      Schema::Tensor => "a tensor table (values, axes, \
spherical_coefficients, stevens_coefficients)",
      Schema::Axes => "the axes table of a tensor (x, y, z)",
      Schema::Axis => "an axis table of a tensor (from, from_bonded_to, \
from_same_molecule_as, to, to_bonded_to, to_same_molecule_as)",
      Schema::Conditions => "[conditions]",
      Schema::Orientations => "[orientations]",
      Schema::PulseSequence => "[pulse_sequence]",
      Schema::ClusterExpansion => "[cluster_expansion]",
      Schema::Clustering => "[cluster_expansion.clustering]",
      Schema::LocalClustering => "[cluster_expansion.clustering.local]",
      Schema::PairCutoffs => "[cluster_expansion.clustering.pair_cutoffs]",
      Schema::Run => "[run]",
      Schema::Output => "[output]",
    }
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//------------------------------------------------------------------------------
// This function returns `true` if `key` names an isotope table of a group
// or an isotope of the group key isotopes.
// The groups read their isotope tables and abundances by
// `Isotope::to_string()` (`ParticleProperties::set_from_toml_table()`), so a
// key is accepted only if it is the string of the isotope it parses to.
fn is_isotope_key(key: &str) -> bool{
  match Isotope::from(key){
    Ok(isotope) => isotope.to_string() == key,
    Err(_) => false,
  }
}
//------------------------------------------------------------------------------
/// This function checks that every key of the parsed input `table` is
/// allowed in the table that contains it.
/// All keys that are not allowed are reported together, each with its full
/// path, for example `groups[2].require.elemnts`;
/// `groups[i]` counts the [[groups]] entries from 0.
/// Keys of the input format before 1.0.0 are reported with what replaced 
/// them, for example `radius: moved to structure.radius`.
/// Types and values are not checked here.
pub fn check_toml_keys(table: &toml::Table) -> Result<(),CluEError>{
  let mut errors = Vec::<String>::new();
  check_table(table, Schema::TopLevel, "", None, &mut errors);
  if errors.is_empty(){
    Ok(())
  }else{
    Err(CluEError::InvalidTOMLKeys(errors))
  }
}
//------------------------------------------------------------------------------
// This function checks the keys of `table`, which is of kind `schema` and
// at `path`, and of its subtables, and adds a message to `errors` for every
// key that is not allowed.
// `group` is the name of the group that contains the table, if any.
fn check_table(table: &toml::Table, schema: Schema, path: &str,
    group: Option<&str>, errors: &mut Vec::<String>)
{
  for (key, value) in table.iter(){
    let key_path = join_path(path, key);

    if !schema.allows(key){
      // Each key of an old selection table gets its own hint.
      if let (Schema::Group, OLD_KEY_SELECTION, Some(selection)) 
        = (schema, key.as_str(), value.as_table())
      {
        if !selection.is_empty(){
          // Without other keys, the old selection selected every atom of
          // its cells.
          let only_cells = selection.keys()
            .all(|k| OLD_CELL_KEYS.contains(&k.as_str()));
          for old_key in selection.keys(){
            errors.push(with_group(
                  &format!("{}.{}", key_path, old_key), group,
                  &old_selection_key_hint(path, old_key, only_cells)));
          }
          continue;
        }
      }
      errors.push(not_allowed_message(path, key, schema, group));
      continue;
    }

    if schema == Schema::TopLevel && key == OLD_KEY_PULSE_SEQUENCE
      && !value.is_table()
    {
      errors.push(with_group(&key_path, group, &format!("moved to {}.{}",
              OLD_KEY_PULSE_SEQUENCE, "sequence")));
      continue;
    }

    let Some((child, is_array)) = schema.child(key) else{
      continue;
    };

    // Values of the wrong type are reported by the parser.
    match (value, is_array){
      (toml::Value::Table(subtable), false)
        => check_table(subtable, child, &key_path, group, errors),
      (toml::Value::Array(array), true) => {
        for (ii, element) in array.iter().enumerate(){
          let toml::Value::Table(subtable) = element else{
            continue;
          };
          let element_group = if child == Schema::Group{
            subtable.get(KEY_NAME).and_then(|v| v.as_str())
          }else{
            group
          };
          check_table(subtable, child, &format!("{}[{}]", key_path, ii),
              element_group, errors);
        }
      },
      _ => (),
    }
  }
}
//------------------------------------------------------------------------------
// This function returns `key` at `path`.
fn join_path(path: &str, key: &str) -> String{
  if path.is_empty(){
    key.to_string()
  }else{
    format!("{}.{}", path, key)
  }
}
//------------------------------------------------------------------------------
// This function writes the message `problem` for the key at `key_path`,
// in the group named `group`, if any.
fn with_group(key_path: &str, group: Option<&str>, problem: &str) -> String{
  match group{
    Some(name) => format!("{} (group \"{}\"): {}", key_path, name, problem),
    None => format!("{}: {}", key_path, problem),
  }
}
//------------------------------------------------------------------------------
// This function writes the message for `key` in the table at `path`, 
// which is of kind `schema`, where `key` is not allowed.
// A key of the old input format names what replaced it; a key that is 
// allowed in other tables names them.
fn not_allowed_message(path: &str, key: &str, schema: Schema,
    group: Option<&str>) -> String
{
  let key_path = join_path(path, key);

  if schema == Schema::TopLevel{
    if let Some((_, new_path)) = MOVED_TOP_LEVEL_KEYS.iter()
      .find(|(old, _)| *old == key)
    {
      return with_group(&key_path, group, &format!("moved to {}", new_path));
    }
  }

  if let Some((_, _, reason)) = REMOVED_KEYS.iter()
    .find(|(s, old, _)| *s == schema && *old == key)
  {
    return with_group(&key_path, group, &format!("removed; {}", reason));
  }

  if schema == Schema::Group && key == OLD_KEY_SELECTION{
    return with_group(&key_path, group, &format!("replaced by {}, {}, and \
{}", join_path(path, KEY_REQUIRE), join_path(path, KEY_FORBID), 
          join_path(path, KEY_CELLS)));
  }

  let places = ALL_SCHEMAS.iter()
    .filter(|s| s.allows(key))
    .map(|s| s.description())
    .collect::<Vec::<&str>>();

  if places.is_empty(){
    with_group(&key_path, group, "unknown key")
  }else{
    with_group(&key_path, group, &format!("not allowed in {}; this key \
belongs in {}", schema.description(), places.join(" or ")))
  }
}
//------------------------------------------------------------------------------
// This function returns what replaced the key `old_key` of the old
// selection table of the group at `group_path`.
// `only_cells` is `true` if the selection table had no keys other than 
// `OLD_CELL_KEYS`, so that it selected every atom of its cells; 
// the group then also needs `require = {}`.
fn old_selection_key_hint(group_path: &str, old_key: &str, only_cells: bool)
  -> String
{
  let at = |key: &str| join_path(group_path, key);
  let include_all = if only_cells{
    format!(", together with {} = {{}} to select all atoms as before", 
        at(KEY_REQUIRE))
  }else{
    String::new()
  };

  match old_key{
    "cell_type" => return format!("replaced by {} = \"all\", \"primary\", \
or \"extra\" (was \"all_cells\", \"primary_cell\", \"extracells\"), or \
\"asymmetric\"{}", 
        at(KEY_CELLS), include_all),
    "primary_cell" => return format!("replaced by {} = \"primary\" (true) \
or \"extra\" (false){}", at(KEY_CELLS), include_all),
    "cell_ids" | "not_cell_ids" => return "removed; selection by unit-cell \
index is no longer supported".to_string(),
    "within_distance" => return format!("replaced by {} = [0.0, max]",
        at("require.distance")),
    "not_within_distance" => return format!("replaced by {} = [min, inf]",
        at("require.distance")),
    _ => (),
  }

  // X, not_X, bonded_X, and not_bonded_X.
  let (table, attribute) = if let Some(a) 
    = old_key.strip_prefix("not_bonded_")
  {
    ("forbid.bonded_to", a)
  }else if let Some(a) = old_key.strip_prefix("bonded_"){
    ("require.bonded_to", a)
  }else if let Some(a) = old_key.strip_prefix("not_"){
    ("forbid", a)
  }else{
    ("require", old_key)
  };

  match OLD_SELECTION_ATTRIBUTES.iter().find(|(old, _)| *old == attribute){
    Some((_, new)) => format!("moved to {}.{}", at(table), new),
    None => format!("unknown key; the selection table is replaced by {}, \
{}, and {}", at(KEY_REQUIRE), at(KEY_FORBID), at(KEY_CELLS)),
  }
}
//------------------------------------------------------------------------------


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
impl Config{
  //----------------------------------------------------------------------------
  /// This function checks that the settings a run needs are set,
  /// that settings required by other settings are set, and that
  /// referenced files and directories exist.
  /// All problems are reported together, named by their TOML key.
  /// Relative paths are resolved against the current directory,
  /// as in a run.
  /// Settings that are read when the input is parsed
  /// (`cluster_expansion.clustering.partitioning` with its `kmeans_size`, 
  /// `orientations.file`, and a csv `central_spin.position`) are checked
  /// by the parser.
  /// The structure files are expanded (`expand_structure_files()`: globs,
  /// weights csv files, weights, duplicates), but not read.
  /// Settings that refer to the atoms or bath of one structure (a cluster
  /// file, a directory of orientation directories, a partition-table csv 
  /// file) conflict with several structure files.
  /// Errors that depend on the structure (group names, overlapping groups,
  /// empty selections) are found only by a run.
  pub fn check_completeness(&self) -> Result<(),CluEError>{
    let mut problems = Vec::<String>::new();

    // Settings without a default.
    let required = [
      (self.structure_files.is_some(), "structure.file"),
      (self.radius.is_some(), "structure.radius"),
      (self.magnetic_field.is_some(), "conditions.magnetic_field"),
      (self.central_spin_position.is_some(), "central_spin.position"),
      (self.pulse_sequence.is_some(), "pulse_sequence.sequence"),
      (!self.number_timepoints.is_empty(), 
       "pulse_sequence.number_timepoints"),
      (!self.tau_increments.is_empty(), "pulse_sequence.tau_increments"),
      (self.cluster_method.is_some(), "cluster_expansion.method"),
      (self.max_cluster_size.is_some(), "cluster_expansion.max_cluster_size"),
      // Set from units.time or its default when the input is parsed;
      // it can be unset only in a `Config` built in code.
      (self.unit_of_time_to_seconds.is_some(), "units.time"),
    ];
    for (is_set, key) in required.iter(){
      if !is_set{
        problems.push(format!("{} is not set", key));
      }
    }

    // structure.infer_bonds: values out of range, and metal_radii with van
    // der Waals radii. Its type and strings are checked by the parser.
    if let Some(settings) = InferBondsSetting::resolve(&self.infer_bonds){
      problems.append(&mut settings.problems());
    }

    // Local CCE: values out of range, and a cluster file, which bypasses
    // the building of clusters.
    if let Some(LocalClusteringSetting::On(settings)) = &self.local_clustering{
      problems.append(&mut settings.problems());
      if let Some(ClusterSource::File(_)) 
        | Some(ClusterSource::OrientationsDir(_)) = &self.cluster_source
      {
        problems.push("cluster_expansion.clustering.local cannot be used with \
cluster_expansion.clustering.file: the clusters are read from the file, not \
built".to_string());
      }
    }

    // Settings required by other settings.
    let has_temperature = self.temperature.is_some();

    // β = 1/(k_B T) must be finite and positive. An infinite temperature is
    // an unset one.
    if let Some(temperature) = self.temperature{
      if !(temperature.is_finite() && temperature > 0.0){
        problems.push(format!("conditions.temperature must be a finite \
positive number, but it is {} K (without it, the temperature is infinite)", 
              temperature));
      }
    }

    // The sign of the rotation follows from central_spin.transition.
    if let Some(frequency) = self.rotating_frame_frequency{
      if !(frequency.is_finite() && frequency >= 0.0){
        problems.push(format!("conditions.rotating_frame_frequency must be a \
finite number that is not negative, but it is {} Hz", frequency));
      }
    }

    // Mean-field couplings are not implemented for ensemble CCE, for any
    // cluster method (`calculate_signal_at_orientation()`).
    if self.mean_fields == Some(true) && self.ensemble_cce == Some(true){
      problems.push(CluEError::MeanFieldECCENotImplemented.to_string());
    }

    // APPA and LCE (`appa_hahn()`, `lce_hahn_2spin_2order()`) give
    // signals for the empty cluster, single spins and spin pairs only, so
    // the clusters must have at most two units, and each unit must be one
    // spin. (Blocks of a partition table, and clusters of a cluster file,
    // can still hold several spins; that is found only by a run, as are
    // pairs that are not spin-1/2 or have different Zeeman frequencies,
    // `check_analytic_cce_pair()`.)
    // Their pair formulas are those of an S = 1/2 central spin 
    // (m_S = ±1/2) and of the infinite-temperature bath state, so
    // central_spin.multiplicity must be 2 and conditions.temperature must
    // not be set. (cluster_expansion.ensemble = false is only reported by
    // `Config::warnings()`.)
    let pair_method = self.analytic_pair_method();
    if let Some(method) = pair_method{
      if let Some(m) = self.central_spin_multiplicity{
        // Multiplicities below 2 are reported below for every method.
        if m > 2{
          problems.push(format!("cluster_expansion.method = \"{}\" \
requires central_spin.multiplicity = 2 (S = 1/2), but it is {}", method, m));
        }
      }
      if let Some(temperature) = self.temperature{
        problems.push(format!("cluster_expansion.method = \"{}\" uses the \
infinite-temperature bath state and cannot use conditions.temperature \
(= {} K); remove it, or use cluster_expansion.method = \"cce\"", 
              method, temperature));
      }
      if let Some(size) = self.max_cluster_size{
        if size > 2{
          problems.push(format!("cluster_expansion.max_cluster_size = {} \
is not supported by cluster_expansion.method = \"{}\", which treats \
clusters of at most 2 spins", size, method));
        }
      }
      match self.partitioning{
        None | Some(PartitioningMethod::Particles) => (),
        Some(_) => problems.push(format!("cluster_expansion.method = \"{}\" \
requires cluster_expansion.clustering.partitioning = \"{}\", since its \
clusters must be single spins and spin pairs", method, KEY_PARTITION_PARTICLE)),
      }
    }

    // The pulse sequences of each cluster method. The methods report others 
    // too, but CCE only for a cluster with bath spins, and only during a run
    // (`propagate_pulse_sequence_block_diag()`, `appa()`, `lce()`).
    let is_cce = self.cluster_method == Some(ClusterMethod::CCE);
    match &self.pulse_sequence{
      Some(PulseSequence::FreeEvolution) if is_cce => problems.push(
          "cluster_expansion.method = \"cce\" does not support \
pulse_sequence.sequence = \"free_evolution\"; use \
cluster_expansion.method = \"gcce\"".to_string()),
      // The coherence transfer pathways need their relative weights 
      // (plan_norm.md, Q35).
      Some(PulseSequence::Custom(_)) if is_cce => if !has_temperature{
        problems.push("conditions.temperature is required for \
cluster_expansion.method = \"cce\" with a custom pulse sequence \
(pulse_sequence.sequence is an array of steps): the polarization of the central \
spin gives the weights of the coherence transfer pathways".to_string())
      },
      Some(PulseSequence::CarrPurcell(1)) | None => (),
      Some(_) => if let Some(method) = pair_method{
        problems.push(CluEError::PulseSequenceNotSupported(
              method.to_string(), "hahn".to_string()).to_string());
      },
    }

    // The central spin needs at least two levels to have a coherence
    // that a pulse sequence can create and detect.
    // A multiplicity of 1 also follows from a spin-0 central_spin.identity.
    let multiplicity = self.central_spin_multiplicity;
    if let Some(m) = multiplicity{
      if m < 2{
        problems.push(format!("central_spin.multiplicity must be at least \
2, but is {}", m));
      }
    }
    let valid_multiplicity = multiplicity.filter(|&m| m >= 2);

    // CCE (`build_block_diag_hamiltonian()`) and gCCE (the pulses of
    // `build_detection_operators()`) act on the transition between the two
    // levels of central_spin.transition. It has a default only for
    // multiplicity 2 (`Config::set_central_spin()`); for S > 1/2 the user
    // must choose the transition. APPA and LCE do not use it.
    let is_gcce = self.cluster_method == Some(ClusterMethod::GCCE);
    if let (true, Some(m)) = (is_cce || is_gcce, valid_multiplicity){
      match self.central_spin_transition{
        None => problems.push(format!("central_spin.transition is required \
for central_spin.multiplicity = {}", m)),
        Some([level_0, level_1]) => {
          if level_0 == level_1 || level_0 >= m || level_1 >= m{
            problems.push(format!("central_spin.transition = [{}, {}] must \
name two different levels from 0 to {}", level_0, level_1, m - 1));
          }
        },
      }
    }

    // The central spin operators are built only for gCCE, and only if
    // the central spin has more than one state
    // (`build_detection_operators()`).
    if let (true, Some(m)) = (is_gcce, valid_multiplicity){
      match self.detection_operator{
        None => problems.push("central_spin.detection_operator is required \
for cluster_expansion.method = \"gcce\"".to_string()),
        // [i, i] is the projector |i><i|, a valid observable, so only the
        // range is checked.
        Some(DetectionOp::Transition(level_0, level_1)) => {
          if level_0 >= m || level_1 >= m{
            problems.push(format!("central_spin.detection_operator = \
[{}, {}] must name levels from 0 to {}", level_0, level_1, m - 1));
          }
        },
        Some(_) => (),
      }
      // The cluster initial state of gCCE (`gcce()`): without ensemble,
      // ρ_S ⊗ (sampled bath eigenstates); with ensemble, 
      // ρ_S ⊗ (bath thermal state) if ρ_S is given, or else the thermal
      // state of the central spin and cluster.
      let is_ensemble = self.ensemble_cce == Some(true);
      match (&self.central_spin_population, is_ensemble){
        (None, false) => problems.push("central_spin.density_matrix is \
required for cluster_expansion.method = \"gcce\" with \
cluster_expansion.ensemble = false".to_string()),
        (None, true) if !has_temperature => problems.push("conditions.\
temperature is required for cluster_expansion.method = \"gcce\" with \
cluster_expansion.ensemble = true and no central_spin.density_matrix: the \
thermal state of the central spin and cluster is used".to_string()),
        (Some(CentralSpinPopulation::Thermal), _) if !has_temperature =>
          problems.push(format!("conditions.temperature is required for \
central_spin.density_matrix = \"{}\"", KEY_DENSITY_MATRIX_THERMAL)),
        _ => (),
      }
    }

    problems.append(&mut self.pathway_selection_problems());

    // Files and directories.
    let mut number_structure_files = 0;
    if self.structure_files.is_some(){
      match self.expand_structure_files(){
        Ok(sources) => number_structure_files = sources.len(),
        Err(err) => problems.push(format!("structure.file: {}", err)),
      }
    }
    if number_structure_files > 1{
      let conflict = |key: &str| format!("{} cannot be used with several \
structure files (structure.file gives {} files), since it refers to the atoms of \
one structure", key, number_structure_files);
      match &self.cluster_source{
        Some(ClusterSource::File(_)) | Some(ClusterSource::OrientationsDir(_))
          => problems.push(conflict("cluster_expansion.clustering.file")),
        Some(ClusterSource::Structure) | None => {
          if let Some(PartitionTableConfig::CSV(_)) = &self.partition_table{
            problems.push(conflict(
                  "cluster_expansion.clustering.partition_table"));
          }
        },
      }
    }

    match &self.cluster_source{
      Some(ClusterSource::File(filename)) => {
        if let Some(problem) = check_path(filename, false){
          problems.push(format!("cluster_expansion.clustering.file: {}", 
                problem));
        }
      },
      Some(ClusterSource::OrientationsDir(dirname)) => {
        if let Some(problem) = check_path(dirname, true){
          problems.push(format!("cluster_expansion.clustering.file: {}", 
                problem));
        }
      },
      // The partition table is read only when clusters are built from
      // the structure.
      Some(ClusterSource::Structure) | None => {
        if let Some(PartitionTableConfig::CSV(filename))
          = &self.partition_table
        {
          if let Some(problem) = check_path(filename, false){
            problems.push(format!(
                  "cluster_expansion.clustering.partition_table: {}", 
                  problem));
          }
        }
      },
    }

    if problems.is_empty(){
      Ok(())
    }else{
      Err(CluEError::IncompleteConfig(problems))
    }
  }
  //----------------------------------------------------------------------------
  /// This function returns the name of the cluster method if it is one of
  /// the analytic pair methods, "appa" or "lce", and `None` otherwise.
  fn analytic_pair_method(&self) -> Option<&'static str>{
    match self.cluster_method{
      Some(ClusterMethod::APPA) => Some("appa"),
      Some(ClusterMethod::LCE) => Some("lce"),
      _ => None,
    }
  }
  //----------------------------------------------------------------------------
  /// This function returns warnings about settings that a run accepts but
  /// that may not give what the user expects. `clue_oxide::run` prints
  /// them; they do not stop the run.
  pub fn warnings(&self) -> Vec::<String>{
    let mut warnings = Vec::<String>::new();

    // APPA and LCE give the ensemble average over the infinite-temperature 
    // bath state; they do not use the sampled bath states of 
    // cluster_expansion.ensemble = false.
    if let Some(method) = self.analytic_pair_method(){
      if self.ensemble_cce != Some(true){
        warnings.push(format!("cluster_expansion.method = \"{}\" gives \
the ensemble average over the infinite-temperature bath state; \
cluster_expansion.ensemble is not true, but the sampled bath states are not \
used", method));
      }
      // At most pairs, and local CCE includes every connected pair.
      if let Some(LocalClusteringSetting::On(_)) = &self.local_clustering{
        warnings.push(format!("cluster_expansion.clustering.local does not \
change the signal of cluster_expansion.method = \"{}\", which uses at most \
pairs of spins; local CCE includes the same pairs", method));
      }
    }

    // The frame changes only the signals of the FID, the free evolution, and
    // custom sequences.
    if let (Some(_), Some(pulse_sequence)) 
      = (self.rotating_frame_frequency, &self.pulse_sequence)
    {
      if !pulse_sequence.uses_rotating_frame(){
        warnings.push("conditions.rotating_frame_frequency has no effect: \
the pulse sequence is an echo, which refocuses the phase of the central \
spin".to_string());
      }
    }

    // Only gCCE has operators of the central spin. CCE gives the coherence of
    // the transition, for the thermal state (`signal::zero_delay`), and APPA 
    // and LCE that of a spin-1/2 without a temperature.
    let method = match self.cluster_method{
      Some(ClusterMethod::CCE) => Some("cce"),
      _ => self.analytic_pair_method(),
    };
    if let Some(method) = method{
      let mut ignored = Vec::<&str>::with_capacity(3);
      if self.detection_operator.is_some(){
        ignored.push("central_spin.detection_operator");
      }
      if self.central_spin_population.is_some(){
        ignored.push("central_spin.density_matrix");
      }
      // `true` is the default, so it cannot be told from an unset key. CCE uses 
      // the key for the pathways of a custom sequence (plan_norm.md, Q36). 
      let has_pathways = method == "cce" 
        && matches!(self.pulse_sequence, Some(PulseSequence::Custom(_)));
      if self.drop_unpolarized_density_matrix == Some(false) && !has_pathways{
        ignored.push("central_spin.drop_unpolarized_density_matrix");
      }
      if !ignored.is_empty(){
        let signal = match (method, self.temperature){
          ("cce", Some(_)) => "is the coherence of central_spin.transition, \
for the thermal state of the central spin",
          ("cce", None) => "is the coherence of central_spin.transition, and \
starts at 1 without conditions.temperature",
          _ => "is the coherence of a spin-1/2, and starts at 1",
        };
        warnings.push(format!("cluster_expansion.method = \"{}\" does not \
use {}; the signal {}", method, ignored.join(" and "), signal));
      }
    }

    if let Some(warning) = self.zeeman_frame_warning(){
      warnings.push(warning);
    }
    warnings
  }
  //----------------------------------------------------------------------------
  // This function returns a warning if the average of the gCCE signals over
  // the orientations depends on arbitrary choices of the code, and `None` 
  // otherwise (report_audit_norm_1_2.md, F1).
  // Matrices and operator names in the Zeeman frame are fixed in the lab, 
  // while the ideal pulses follow the eigenvectors of the central spin. If 
  // the levels are not Zeeman states, the average depends on the rotation 
  // about B0, which a field direction does not set, and for matrix elements
  // with a level that is not in `transition` also on the phases of the 
  // eigenvectors (`fix_eigenvector_phases()`). Operators built from the 
  // eigenvectors (level indices, "thermal") are not affected, and neither are
  // the detection operators "S+", "S-", "Sx" and "Sy", which keep only their
  // resonant part (`cluster_operators::resonant_detection_operator()`).
  fn zeeman_frame_warning(&self) -> Option<String>{
    if self.cluster_method != Some(ClusterMethod::GCCE)
      || self.central_spin_frame != Some(CentralSpinFrame::Zeeman)
      || !self.has_several_orientations()
    {
      return None;
    }

    let mut lab_operators = Vec::<&str>::with_capacity(2);
    match &self.detection_operator{
      Some(DetectionOp::S(sop)) if sop.is_transverse() => (),
      Some(DetectionOp::Matrix(_)) | Some(DetectionOp::S(_)) 
        => lab_operators.push("central_spin.detection_operator"),
      Some(DetectionOp::Transition(..)) | None => (),
    }
    if let Some(CentralSpinPopulation::Matrix(_)) 
      | Some(CentralSpinPopulation::S(_)) = &self.central_spin_population
    {
      lab_operators.push("central_spin.density_matrix");
    }
    if lab_operators.is_empty(){
      return None;
    }

    let mixed_levels = if self.central_spin_multiplicity > Some(2){
      "a central spin with S > 1/2"
    }else if self.g_anisotropy()? > STRONG_G_ANISOTROPY{
      "a strongly anisotropic central_spin.g_matrix"
    }else{
      return None;
    };

    let detect = match self.central_spin_transition{
      Some([i, j]) => format!("central_spin.detection_operator = [{}, {}] for \
central_spin.transition = [{}, {}]", j, i, i, j),
      None => "central_spin.detection_operator = [j, i] for \
central_spin.transition = [i, j]".to_string(),
    };
    Some(format!("the average over the orientations depends on arbitrary \
choices of the code, the rotation angle about the magnetic field and the \
phases of the central-spin eigenvectors, and can be wrong by as much as the \
signal: {} given as a matrix or an operator name with central_spin.frame = \
\"{}\", and {}. Level indices, \"{}\", and the detection operators \"S+\", \
\"S-\", \"Sx\" and \"Sy\" are not affected: use {} or one of these names, and \
central_spin.density_matrix = \"{}\"", 
          lab_operators.join(" and "), KEY_CENTRAL_SPIN_FRAME_ZEEMAN, 
          mixed_levels, KEY_DENSITY_MATRIX_THERMAL, detect, 
          KEY_DENSITY_MATRIX_THERMAL))
  }
  //----------------------------------------------------------------------------
  // This function returns `true` if the signal is an average over more than 
  // one orientation. Every Lebedev grid has several.
  fn has_several_orientations(&self) -> bool{
    match &self.orientation_grid{
      Some(OrientationAveraging::Grid(grid)) => grid.len() > 1,
      Some(OrientationAveraging::Lebedev(_)) => true,
      Some(OrientationAveraging::Random(n)) => *n > 1,
      None => false,
    }
  }
  //----------------------------------------------------------------------------
  /// This function returns `true` if the central spin precesses in the same 
  /// sense as a free electron in a field along +z, so that the upper of two 
  /// Zeeman levels has the larger m_S. The sign is that of the Zeeman energy
  /// averaged over all directions of the field, tr(g)/3 μ B_z, so it does not
  /// depend on the orientation. If it is zero, the electron is assumed.
  pub(crate) fn central_spin_precesses_like_an_electron(&self) -> bool{
    let trace_g = match &self.central_spin_g_matrix{
      Some(TensorSpecifier::Eig(specifier)) => match specifier.values{
        Some(values) => values.iter().sum::<f64>(),
        None => 1.0,
      },
      Some(TensorSpecifier::SymmetricTensor3D(g)) => g.trace(),
      Some(TensorSpecifier::Unspecified) | None => 1.0,
    };
    let is_electron = matches!(self.central_spin_identity, 
        Some(Isotope::Electron) | None);
    let mu = if is_electron {1.0} else {-1.0};
    let b_z = self.magnetic_field.as_ref().map_or(1.0, |b| b.z());
    mu*trace_g*b_z >= 0.0
  }
  //----------------------------------------------------------------------------
  // This function returns the ratio of the largest to the smallest absolute 
  // principal value of central_spin.g_matrix, or `None` if they are not 
  // known.
  fn g_anisotropy(&self) -> Option<f64>{
    let values = match self.central_spin_g_matrix.as_ref()?{
      TensorSpecifier::Eig(specifier) => specifier.values?.to_vec(),
      TensorSpecifier::SymmetricTensor3D(g) => {
        let mat = array![
          [ONE*g.xx(), ONE*g.xy(), ONE*g.xz()],
          [ONE*g.yx(), ONE*g.yy(), ONE*g.yz()],
          [ONE*g.zx(), ONE*g.zy(), ONE*g.zz()],
        ];
        eigh_hermitian(&mat, UPLO::Lower).ok()?.0.to_vec()
      },
      TensorSpecifier::Unspecified => return None,
    };
    let abs_values = values.iter().map(|g| g.abs());
    let max = abs_values.clone().fold(0.0, f64::max);
    Some(max/abs_values.fold(f64::INFINITY, f64::min))
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//------------------------------------------------------------------------------
// This function returns a description of the problem if `path` is not an
// existing file (`is_dir == false`) or directory (`is_dir == true`).
pub(crate) fn check_path(path: &str, is_dir: bool) -> Option<String>{
  let p = Path::new(path);
  if !p.exists(){
    return Some(format!("\"{}\" does not exist", path));
  }
  if is_dir && !p.is_dir(){
    return Some(format!("\"{}\" is not a directory", path));
  }
  if !is_dir && !p.is_file(){
    return Some(format!("\"{}\" is not a file", path));
  }
  None
}
//------------------------------------------------------------------------------


//==============================================================================
#[cfg(test)]
mod tests{
  use super::*;
  use crate::io::FromTOMLString;
  use crate::config::config_toml::ConfigTOML;
  use strum::IntoEnumIterator;
  use crate::config::{LocalClustering,StructureFileSpec};

  //----------------------------------------------------------------------------
  // This function returns the messages of the key check of `toml_str`.
  fn key_errors(toml_str: &str) -> Vec::<String>{
    let table: toml::Table = toml::from_str(toml_str).unwrap();
    match check_toml_keys(&table){
      Ok(()) => Vec::<String>::new(),
      Err(CluEError::InvalidTOMLKeys(errors)) => errors,
      Err(err) => panic!("expected InvalidTOMLKeys, got {:?}", err),
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_assets_pass_key_check(){
    for filename in ["assets/1omp_K26R1_0.003228966616048703.toml",
        "assets/1omp_K26R1_0.003228966616048703_gcce.toml",
        "assets/solvent_box.toml"]
    {
      let toml_str = std::fs::read_to_string(filename).unwrap();
      assert_eq!(key_errors(&toml_str), Vec::<String>::new(), "{}", filename);
      assert!(ConfigTOML::from_toml_string(&toml_str).is_ok(), "{}", filename);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_all_table_forms_pass_key_check(){
    // Every table kind, with tensors and axes given as tables.
    let errors = key_errors(r##"
        [units]
        distance = "Å"
        energy = "MHz"
        magnetic_field = "T"
        time = "μs"
        [structure]
        file = "a.pdb"
        pdb_model_index = 0
        radius = 10
        replicate_unit_cell = false
        clash_distance = 0.01
        clash_distance_pbc = 0.001
        [central_spin]
        position = [0.0, 0.0, 0.0]
        max_spherical_tensor_rank = 2
        g_matrix.values = [2.0, 2.0, 2.0]
        g_matrix.axes.x = {from = "a", to_bonded_to = "b"}
        g_matrix.axes.y = "random"
        zerofield.values = [1.0, 1.0, -2.0]
        zerofield.axes.x = [1.0, 0.0, 0.0]
        zerofield.axes.z.from_same_molecule_as = "a"
        zerofield.axes.z.to_same_molecule_as = "b"
        zerofield.spherical_coefficients = [[0.0, 0.0, 0.0, 0.0, 0.0]]
        [conditions]
        magnetic_field = 1.2
        temperature = 50
        [orientations]
        grid = "lebedev"
        number = 170
        [pulse_sequence]
        sequence = "hahn"
        number_timepoints = [10]
        tau_increments = [0.1]
        number_timepoints2 = [1]
        tau2_increments = [0.0]
        [cluster_expansion]
        method = "cce"
        max_cluster_size = 2
        ensemble = false
        mean_fields = false
        [cluster_expansion.clustering]
        file = "clusters.toml"
        max_spins = 4
        partitioning = "kmeans"
        kmeans_size = 3
        kmeans_iter_cap = 10
        partition_table = [1, 1]
        connect_rotors = false
        [cluster_expansion.clustering.pair_cutoffs]
        distance = 10
        coupling_xx_yy = 1.0
        [run]
        rng_seed = 0
        number_runs = 1
        parallel = true
        cluster_batch_size = 10
        [output]
        directory = "out"
        bath = true
        partition_table = true
        central_spin = true
        [[groups]]
        name = "h"
        drop_probability = 0.1
        cells = "all"
        require = {distance = [0, 5], bonded_to = {residues = "SOL"}}
        forbid.residue_numbers = 3
        forbid.bonded_to.names = ["O1"]
        isotopes = {1H = 1.0}
        1H.hyperfine.values = [1.0, 1.0, -2.0]
        1H.hyperfine.axes.x = {from_bonded_to = "a", to = "b"}
        1H.hyperfine.stevens_coefficients = [[0.0, 0.0, 0.0, 0.0, 0.0]]
        e.g_matrix = [2.0]
        [[groups]]
        name = "o"
        forbid.bonded_to.residues = ["SOL"]
        "##);
    assert_eq!(errors, Vec::<String>::new());
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_unknown_keys_are_reported_together(){
    let errors = key_errors(r##"
        lebedev = 1
        [structure]
        radius = 10
        radiuss = 10
        [central_spin]
        positon = [0.0, 0.0, 0.0]
        g_matrix.valeus = [2.0, 2.0, 2.0]
        g_matrix.axes.w = [1.0, 0.0, 0.0]
        g_matrix.axes.x = {form = "a"}
        [[groups]]
        name = "a"
        require.elements = ["H"]
        [[groups]]
        name = "b"
        forbid.elemnts = ["H"]
        require.bonded_to.distance = [0, 1]
        1H.abundanse = 1.0
        1H.hyperfine.axes.q = [1.0, 0.0, 0.0]
        1h.active = true
        isotopes = {1h = 1.0}
        "##);
    assert_eq!(errors, vec![
        "central_spin.g_matrix.axes.w: unknown key".to_string(),
        "central_spin.g_matrix.axes.x.form: unknown key".to_string(),
        "central_spin.g_matrix.valeus: unknown key".to_string(),
        "central_spin.positon: unknown key".to_string(),
        "groups[1].1H.abundanse (group \"b\"): unknown key".to_string(),
        "groups[1].1H.hyperfine.axes.q (group \"b\"): unknown key".to_string(),
        "groups[1].1h (group \"b\"): unknown key".to_string(),
        "groups[1].forbid.elemnts (group \"b\"): unknown key".to_string(),
        "groups[1].isotopes.1h (group \"b\"): unknown key".to_string(),
        "groups[1].require.bonded_to.distance (group \"b\"): not allowed in \
a bonded_to table of [[groups]] (require.bonded_to, forbid.bonded_to); this \
key belongs in [units] or the require table of [[groups]] or \
[cluster_expansion.clustering.pair_cutoffs]".to_string(),
        "lebedev: unknown key".to_string(),
        "structure.radiuss: unknown key".to_string(),
    ]);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_misplaced_keys_name_their_table(){
    let errors = key_errors(r##"
        1H.active = true
        [orientations]
        temperature = 50
        [central_spin]
        radius = 10
        [output]
        number_runs = 2
        [[groups]]
        name = "a"
        elements = ["H"]
        forbid.distance = [0, 4]
        "##);
    assert_eq!(errors, vec![
        "1H: not allowed in the top level; this key belongs in [[groups]] or \
the isotopes table of [[groups]]".to_string(),
        "central_spin.radius: not allowed in [central_spin]; this key \
belongs in [structure]".to_string(),
        "groups[0].elements (group \"a\"): not allowed in [[groups]]; this \
key belongs in the require table of [[groups]] or the forbid table of \
[[groups]] or a bonded_to table of [[groups]] (require.bonded_to, \
forbid.bonded_to)".to_string(),
        "groups[0].forbid.distance (group \"a\"): not allowed in the \
forbid table of [[groups]]; this key belongs in [units] or the require \
table of [[groups]] or [cluster_expansion.clustering.pair_cutoffs]".to_string(),
        "orientations.temperature: not allowed in [orientations]; this key \
belongs in [conditions]".to_string(),
        "output.number_runs: not allowed in [output]; this key belongs in \
[run]".to_string(),
    ]);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_old_keys_get_migration_hints(){
    // The top level of assets/1omp_K26R1_0.003228966616048703.toml before 
    // the input redesign, with the removed keys. The old table detected_spin
    // is written central_spin here, so that the removed key 
    // electric_quadrupole is checked in it (detected_spin itself: 
    // test_renamed_keys_get_hints).
    let errors = key_errors(r##"
        input_structure_file = "a.pdb"
        populations = "thermal"
        cluster_method = "cce"
        ensemble_cce = true
        magnetic_field = 1.2
        max_cluster_size = 2
        partitioning = "exchange_groups"
        pulse_sequence = "hahn"
        run_name = "system"
        unit_of_time = "ns"
        min_cell_size = 1
        [pair_cutoffs]
        hahn_mod_depth = 2e-7
        [central_spin]
        electric_quadrupole = [1.0, 1.0, -2.0]
        [output]
        config = true
        info = true
        run_name = "system"
        structure_pdb = true
        [[pulses]]
        name = "pi"
        [cluster_expansion.clustering.pair_cutoffs]
        coupling = 1.0
        "##);
    assert_eq!(errors, vec![
        "central_spin.electric_quadrupole: removed; it was read but never \
used; the isotope key electric_quadrupole of [[groups]] is unchanged"
          .to_string(),
        "cluster_expansion.clustering.pair_cutoffs.coupling: removed; it was \
never read; the coupling cutoff is coupling_xx_yy".to_string(),
        "cluster_method: moved to cluster_expansion.method".to_string(),
        "ensemble_cce: moved to cluster_expansion.ensemble".to_string(),
        "input_structure_file: moved to structure.file".to_string(),
        "magnetic_field: moved to conditions.magnetic_field".to_string(),
        "max_cluster_size: moved to cluster_expansion.max_cluster_size"
          .to_string(),
        "min_cell_size: removed; it was read but never used".to_string(),
        "output.config: removed; it was read but never used".to_string(),
        "output.info: removed; each [output] switch has its own default; \
set the switches instead".to_string(),
        format!("output.run_name: removed; {}", REMOVED_RUN_NAME),
        "output.structure_pdb: removed; renamed to bath_spins, which is off \
by default".to_string(),
        "pair_cutoffs: moved to cluster_expansion.clustering.pair_cutoffs"
          .to_string(),
        "partitioning: moved to cluster_expansion.clustering.partitioning"
          .to_string(),
        format!("populations: removed; {}", REMOVED_POPULATIONS),
        "pulse_sequence: moved to pulse_sequence.sequence".to_string(),
        "pulses: removed; [[pulses]] was read but never used; the pulses are \
built from central_spin.transition".to_string(),
        format!("run_name: removed; {}", REMOVED_RUN_NAME),
        "unit_of_time: moved to units.time".to_string(),
    ]);

    // Every moved key names a key that the new layout accepts.
    for (old, new) in MOVED_TOP_LEVEL_KEYS.iter(){
      let mut schema = Schema::TopLevel;
      let parts = new.split('.').collect::<Vec::<&str>>();
      for (ii, part) in parts.iter().enumerate(){
        assert!(schema.allows(part), "{} -> {}", old, new);
        if ii + 1 < parts.len(){
          schema = schema.child(part).unwrap().0;
        }
      }
      // The old key is not a key of the new top level.
      assert!(!Schema::TopLevel.allows(old), "{}", old);
    }
    // Removed keys are not accepted where they were.
    for (schema, key, _) in REMOVED_KEYS.iter(){
      assert!(!schema.allows(key), "{:?}: {}", schema, key);
    }
  }
  //----------------------------------------------------------------------------
  // populations and thermalize_cluster_populations were removed: the bath
  // state follows from the method, the ensemble setting and the
  // temperature (plan_populations.md, Stage 1).
  #[test]
  fn test_populations_keys_are_removed(){
    let mut errors = key_errors(r##"
        populations = "thermal"
        thermalize_cluster_populations = true
        [cluster_expansion]
        populations = "random"
        thermalize_cluster_populations = false
        "##);
    errors.sort();
    let mut expected = vec![
        format!("cluster_expansion.populations: removed; {}", 
            REMOVED_POPULATIONS),
        format!("cluster_expansion.thermalize_cluster_populations: removed; \
{}", REMOVED_THERMALIZE_CLUSTER_POPULATIONS),
        format!("populations: removed; {}", REMOVED_POPULATIONS),
        format!("thermalize_cluster_populations: removed; {}", 
            REMOVED_THERMALIZE_CLUSTER_POPULATIONS),
    ];
    expected.sort();
    assert_eq!(errors, expected);

    // An input with the old key does not parse.
    let config = Config::from_toml_string(r##"
        [cluster_expansion]
        populations = "thermal"
        "##);
    assert!(config.is_err());
  }
  //----------------------------------------------------------------------------
  // The group tables include and exclude were renamed to require and forbid.
  #[test]
  fn test_include_and_exclude_are_renamed(){
    let errors = key_errors(r##"
        [[groups]]
        name = "a"
        include.elements = ["H"]
        exclude = {residues = ["SOL"]}
        "##);
    assert_eq!(errors, vec![
        "groups[0].exclude (group \"a\"): removed; renamed to forbid"
          .to_string(),
        "groups[0].include (group \"a\"): removed; renamed to require"
          .to_string(),
    ]);
    let errors = key_errors(r##"
        [[groups]]
        name = "a"
        require.elements = ["H"]
        forbid = {residues = ["SOL"]}
        "##);
    assert_eq!(errors, Vec::<String>::new());
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_old_selection_keys_get_migration_hints(){
    let errors = key_errors(r##"
        [[groups]]
        name = "pro_ex"
        selection.not_residues = ["R1C"]
        selection.elements = ["H"]
        selection.bonded_elements = ["O","N"]
        selection.not_bonded_elements = ["C"]
        selection.residue_sequence_numbers = [1]
        selection.within_distance = 4.0
        selection.not_within_distance = 1.0
        selection.cell_type = "primary_cell"
        selection.primary_cell = true
        selection.cell_ids = [0]
        selection.not_cell_ids = [1]
        selection.elemnts = ["H"]
        [[groups]]
        name = "empty"
        selection = {}
        [[groups]]
        name = "primary_only"
        selection.cell_type = "primary_cell"
        [[groups]]
        name = "extra_only"
        selection.primary_cell = false
        "##);
    let g = "groups[0].selection";
    let n = "(group \"pro_ex\")";
    assert_eq!(errors, vec![
        format!("{}.bonded_elements {}: moved to \
groups[0].require.bonded_to.elements", g, n),
        format!("{}.cell_ids {}: removed; selection by unit-cell index is no \
longer supported", g, n),
        format!("{}.cell_type {}: replaced by groups[0].cells = \"all\", \
\"primary\", or \"extra\" (was \"all_cells\", \"primary_cell\", \
\"extracells\"), or \"asymmetric\"", g, n),
        format!("{}.elements {}: moved to groups[0].require.elements", g, n),
        format!("{}.elemnts {}: unknown key; the selection table is replaced \
by groups[0].require, groups[0].forbid, and groups[0].cells", g, n),
        format!("{}.not_bonded_elements {}: moved to \
groups[0].forbid.bonded_to.elements", g, n),
        format!("{}.not_cell_ids {}: removed; selection by unit-cell index is \
no longer supported", g, n),
        format!("{}.not_residues {}: moved to groups[0].forbid.residues", 
            g, n),
        format!("{}.not_within_distance {}: replaced by \
groups[0].require.distance = [min, inf]", g, n),
        format!("{}.primary_cell {}: replaced by groups[0].cells = \
\"primary\" (true) or \"extra\" (false)", g, n),
        format!("{}.residue_sequence_numbers {}: moved to \
groups[0].require.residue_numbers", g, n),
        format!("{}.within_distance {}: replaced by \
groups[0].require.distance = [0.0, max]", g, n),
        "groups[1].selection (group \"empty\"): replaced by \
groups[1].require, groups[1].forbid, and groups[1].cells".to_string(),
        // A selection with only cell keys selected every atom of its cells.
        "groups[2].selection.cell_type (group \"primary_only\"): replaced by \
groups[2].cells = \"all\", \"primary\", or \"extra\" (was \"all_cells\", \
\"primary_cell\", \"extracells\"), or \"asymmetric\", together with \
groups[2].require = {} to select all atoms as before".to_string(),
        "groups[3].selection.primary_cell (group \"extra_only\"): replaced \
by groups[3].cells = \"primary\" (true) or \"extra\" (false), together \
with groups[3].require = {} to select all atoms as before".to_string(),
    ]);

    // Every attribute key of the old selection table, in its four forms, 
    // moves to a key that the new tables accept.
    for (old, new) in OLD_SELECTION_ATTRIBUTES.iter(){
      for (prefix, table, schema) in [("", "require", Schema::Require),
          ("not_", "forbid", Schema::Forbid),
          ("bonded_", "require.bonded_to", Schema::BondedTo),
          ("not_bonded_", "forbid.bonded_to", Schema::BondedTo)]
      {
        assert!(schema.allows(new), "{}", new);
        assert_eq!(old_selection_key_hint("groups[0]", 
              &format!("{}{}", prefix, old), false),
            format!("moved to groups[0].{}.{}", table, new));
      }
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_key_check_runs_when_toml_is_parsed(){
    let result = Config::from_toml_string(r##"
        [orientations]
        grid = "lebedev"
        numbr = 170
        "##);
    assert_eq!(result.err(), Some(CluEError::InvalidTOMLKeys(vec![
          "orientations.numbr: unknown key".to_string()])));

    // A TOML syntax error is reported before the key check.
    let result = Config::from_toml_string("structure.radius = ");
    assert!(matches!(result, Err(CluEError::CannotReadTOMLFile(_))));

    // The message lists every key on its own line.
    let error = CluEError::InvalidTOMLKeys(vec!["a: unknown key".to_string(),
        "b: unknown key".to_string()]);
    assert_eq!(error.to_string(), "the input contains keys that are not \
allowed where they appear:\n  a: unknown key\n  b: unknown key");
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_values_of_other_types_are_not_descended(){
    // Tensors and axes as arrays or strings, and tables of the wrong type,
    // are left to the parser.
    let errors = key_errors(r##"
        groups = {name = "a"}
        central_spin = 1
        [orientations]
        vector = [0.0, 0.0, 1.0]
        "##);
    assert_eq!(errors, Vec::<String>::new());
    let errors = key_errors(r##"
        [[groups]]
        name = "b"
        require = 1
        forbid.bonded_to = "C"
        "##);
    assert_eq!(errors, Vec::<String>::new());
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_is_isotope_key(){
    // Every isotope that a group reads is accepted.
    for isotope in Isotope::iter(){
      assert!(is_isotope_key(&isotope.to_string()), "{}", isotope);
    }
    assert!(is_isotope_key("e"));
    for key in ["1h", "H", "H1", "", "require", "lebedev"]{
      assert!(!is_isotope_key(key), "{}", key);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_schema_keys_are_unique(){
    for schema in ALL_SCHEMAS.iter(){
      let keys = schema.keys();
      for (ii, key) in keys.iter().enumerate(){
        assert!(!keys[ii+1..].contains(key), "{:?}: {}", schema, key);
        // Fixed keys are never isotope names.
        assert!(!is_isotope_key(key), "{:?}: {}", schema, key);
      }
    }
  }
  //----------------------------------------------------------------------------
  // detected_spin was renamed central_spin, and the user-facing names
  // exchange_groups were renamed rotors.
  #[test]
  fn test_renamed_keys_get_hints(){
    let errors = key_errors(r##"
        [detected_spin]
        position = [0.0, 0.0, 0.0]
        [cluster_expansion.clustering]
        connect_exchange_groups = true
        [output]
        detected_spin = true
        exchange_groups = true
        "##);
    assert_eq!(errors, vec![
        "cluster_expansion.clustering.connect_exchange_groups: removed; \
renamed to connect_rotors".to_string(),
        "detected_spin: moved to central_spin".to_string(),
        "output.detected_spin: removed; renamed to central_spin".to_string(),
        "output.exchange_groups: removed; renamed to rotors".to_string(),
    ]);
    let errors = key_errors(r##"
        [central_spin]
        position = [0.0, 0.0, 0.0]
        [cluster_expansion.clustering]
        connect_rotors = true
        [output]
        central_spin = true
        rotors = true
        "##);
    assert_eq!(errors, Vec::<String>::new());
  }
  //----------------------------------------------------------------------------
  // The abundances moved from the isotope tables to the group key isotopes.
  #[test]
  fn test_abundance_moved_to_isotopes(){
    let errors = key_errors(r##"
        [[groups]]
        name = "a"
        require.elements = ["H"]
        1H.abundance = 0.9
        2H.abundance = 0.1
        2H.active = false
        "##);
    let hint = "removed; moved to the group key isotopes, for example \
isotopes = {1H = 0.9, 2H = 0.1}";
    assert_eq!(errors, vec![
        format!("groups[0].1H.abundance (group \"a\"): {}", hint),
        format!("groups[0].2H.abundance (group \"a\"): {}", hint),
    ]);
    let errors = key_errors(r##"
        [[groups]]
        name = "a"
        require.elements = ["H"]
        isotopes = {1H = 0.9, 2H = 0.1}
        2H.active = false
        "##);
    assert_eq!(errors, Vec::<String>::new());
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_every_schema_is_reachable(){
    // Every table kind in ALL_SCHEMAS is the child of an allowed key, so 
    // that its keys are checked; this also catches a missing entry in 
    // ALL_SCHEMAS, since a child that is not in it fails here.
    let mut reached = vec![Schema::TopLevel];
    let mut ii = 0;
    while ii < reached.len(){
      let schema = reached[ii];
      let keys = schema.keys().iter().map(|k| k.to_string())
        .chain(std::iter::once("1H".to_string()))
        .collect::<Vec::<String>>();
      for key in keys.iter(){
        if !schema.allows(key){
          continue;
        }
        if let Some((child, _)) = schema.child(key){
          assert!(ALL_SCHEMAS.contains(&child), "{:?}", child);
          if !reached.contains(&child){
            reached.push(child);
          }
        }
      }
      ii += 1;
    }
    for schema in ALL_SCHEMAS.iter(){
      assert!(reached.contains(schema), "{:?} is not reachable", schema);
    }
  }
  //----------------------------------------------------------------------------
  // This function returns the problems that the completeness check reports
  // for `config`.
  fn problems_of(config: &Config) -> Vec::<String>{
    match config.check_completeness(){
      Ok(()) => Vec::<String>::new(),
      Err(CluEError::IncompleteConfig(problems)) => problems,
      Err(err) => panic!("expected IncompleteConfig, got {:?}", err),
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_assets_are_complete(){
    for filename in ["assets/1omp_K26R1_0.003228966616048703.toml",
        "assets/1omp_K26R1_0.003228966616048703_gcce.toml"]
    {
      let config = Config::from_toml_file(filename).unwrap();
      assert_eq!(problems_of(&config), Vec::<String>::new(), "{}", filename);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_missing_settings_are_reported_together(){
    let config = Config::from_toml_string("").unwrap();
    assert_eq!(problems_of(&config), vec![
        "structure.file is not set".to_string(),
        "structure.radius is not set".to_string(),
        "conditions.magnetic_field is not set".to_string(),
        "central_spin.position is not set".to_string(),
        "pulse_sequence.sequence is not set".to_string(),
        "pulse_sequence.number_timepoints is not set".to_string(),
        "pulse_sequence.tau_increments is not set".to_string(),
        "cluster_expansion.method is not set".to_string(),
        "cluster_expansion.max_cluster_size is not set".to_string(),
    ]);

    // units.time is set when the input is parsed; 
    // a Config built in code can lack it.
    let mut config = Config::from_toml_file(
        "assets/1omp_K26R1_0.003228966616048703.toml").unwrap();
    config.unit_of_time_to_seconds = None;
    assert_eq!(problems_of(&config), vec![
        "units.time is not set".to_string()]);

    let message = CluEError::IncompleteConfig(vec!["a is not set".to_string(),
        "b is not set".to_string()]).to_string();
    assert_eq!(message, 
        "the input is incomplete:\n  a is not set\n  b is not set");
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_conditionally_required_settings(){
    let cce_file = "assets/1omp_K26R1_0.003228966616048703.toml";
    let gcce_file = "assets/1omp_K26R1_0.003228966616048703_gcce.toml";

    // Ensemble CCE without a temperature uses T = ∞ (1/d).
    let mut config = Config::from_toml_file(cce_file).unwrap();
    config.temperature = None;
    assert_eq!(problems_of(&config), Vec::<String>::new());
    // So does non-ensemble CCE (the sampled eigenstates are uniform).
    config.ensemble_cce = Some(false);
    assert_eq!(problems_of(&config), Vec::<String>::new());

    // A field set after parsing: gCCE needs the detection operator. With
    // ensemble = true and a temperature, the central-spin density matrix
    // is optional (the joint thermal state is used without it).
    let mut config = Config::from_toml_file(cce_file).unwrap();
    config.cluster_method = Some(ClusterMethod::GCCE);
    assert_eq!(problems_of(&config), vec![
        "central_spin.detection_operator is required for \
cluster_expansion.method = \"gcce\"".to_string(),
    ]);
    // Without ensemble, it is required.
    config.ensemble_cce = Some(false);
    assert_eq!(problems_of(&config), vec![
        "central_spin.detection_operator is required for \
cluster_expansion.method = \"gcce\"".to_string(),
        "central_spin.density_matrix is required for \
cluster_expansion.method = \"gcce\" with cluster_expansion.ensemble = false"
          .to_string(),
    ]);
    // A central spin with one state has no coherence; gCCE would panic
    // on the missing central spin operators.
    config.central_spin_multiplicity = Some(1);
    assert_eq!(problems_of(&config), vec![
        "central_spin.multiplicity must be at least 2, but is 1".to_string()]);

    // The gCCE asset uses ensemble = true without a central-spin density
    // matrix: the joint thermal state needs a temperature.
    let mut config = Config::from_toml_file(gcce_file).unwrap();
    assert_eq!(problems_of(&config), Vec::<String>::new());
    config.temperature = None;
    let joint_needs_t = "conditions.temperature is required for \
cluster_expansion.method = \"gcce\" with cluster_expansion.ensemble = true \
and no central_spin.density_matrix: the thermal state of the central spin \
and cluster is used".to_string();
    assert_eq!(problems_of(&config), vec![joint_needs_t.clone()]);

    // With a central-spin matrix, ensemble gCCE runs without a temperature
    // (bath 1/d); "thermal" needs one.
    config.central_spin_population = Some(CentralSpinPopulation::Matrix(
        ndarray::Array2::<num_complex::Complex64>::eye(2)/2.0));
    assert_eq!(problems_of(&config), Vec::<String>::new());
    config.central_spin_population = Some(CentralSpinPopulation::Thermal);
    assert_eq!(problems_of(&config), vec![
        "conditions.temperature is required for central_spin.density_matrix \
= \"thermal\"".to_string()]);
    config.ensemble_cce = Some(false);
    assert_eq!(problems_of(&config), vec![
        "conditions.temperature is required for central_spin.density_matrix \
= \"thermal\"".to_string()]);
    config.central_spin_population = None;
    assert_eq!(problems_of(&config), vec![
        "central_spin.density_matrix is required for \
cluster_expansion.method = \"gcce\" with cluster_expansion.ensemble = false"
          .to_string()]);

    // These settings are used only by gCCE.
    config.cluster_method = Some(ClusterMethod::CCE);
    assert_eq!(problems_of(&config), Vec::<String>::new());
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_pair_methods_need_pairs_of_single_spins(){
    let mut config = Config::from_toml_file(
        "assets/1omp_K26R1_0.003228966616048703.toml").unwrap();
    // APPA and LCE reject a temperature
    // (test_pair_methods_spin_half_and_infinite_temperature); the 1omp 
    // input sets one.
    config.temperature = None;

    for (method, name) in [(ClusterMethod::APPA, "appa"),
        (ClusterMethod::LCE, "lce")]
    {
      config.cluster_method = Some(method);
      config.partitioning = Some(PartitioningMethod::Particles);
      for size in [1,2]{
        config.max_cluster_size = Some(size);
        assert_eq!(problems_of(&config), Vec::<String>::new(), "{}", size);
      }

      config.max_cluster_size = Some(3);
      assert_eq!(problems_of(&config), vec![format!(
            "cluster_expansion.max_cluster_size = 3 is not supported by \
cluster_expansion.method = \"{}\", which treats clusters of at most 2 spins",
            name)]);

      config.max_cluster_size = Some(2);
      for partitioning in [PartitioningMethod::ExchangeGroupsAndParticles,
          PartitioningMethod::KMeans(2), 
          PartitioningMethod::RestrictedKMeans(2)]
      {
        config.partitioning = Some(partitioning);
        assert_eq!(problems_of(&config), vec![format!(
              "cluster_expansion.method = \"{}\" requires \
cluster_expansion.clustering.partitioning = \"singles\", since its clusters \
must be single spins and spin pairs", name)]);
      }
    }

    // CCE and gCCE handle clusters of any size.
    config.cluster_method = Some(ClusterMethod::CCE);
    config.max_cluster_size = Some(3);
    assert_eq!(problems_of(&config), Vec::<String>::new());
  }
  //----------------------------------------------------------------------------
  // cluster_expansion.clustering.local: values out of range, and a cluster
  // file, are errors; the pair methods, which it does not change, warn.
  #[test]
  fn test_local_clustering_is_checked(){
    let mut config = Config::from_toml_file(
        "assets/1omp_K26R1_0.003228966616048703.toml").unwrap();
    let local = |number, tolerance| Some(LocalClusteringSetting::On(
          LocalClustering{number, tolerance, ..LocalClustering::default()}));
    config.local_clustering = local(2,0.0);
    assert_eq!(problems_of(&config), Vec::<String>::new());
    assert_eq!(config.warnings(), Vec::<String>::new());

    config.local_clustering = local(0,-1.0);
    assert_eq!(problems_of(&config), vec![
        "cluster_expansion.clustering.local.number must be at least 1, but it \
is 0".to_string(),
        "cluster_expansion.clustering.local.tolerance must be a finite number \
>= 0, but it is -1".to_string(),
    ]);
    for tolerance in [f64::NAN, f64::INFINITY]{
      config.local_clustering = local(1,tolerance);
      assert_eq!(problems_of(&config).len(), 1);
    }

    // An existing file and directory, so that only the conflict is reported.
    for source in [ClusterSource::File("assets/TEMPO.pdb".to_string()),
      ClusterSource::OrientationsDir("assets".to_string())]
    {
      config.cluster_source = Some(source);
      config.local_clustering = local(1,1e-12);
      assert_eq!(problems_of(&config), vec![
          "cluster_expansion.clustering.local cannot be used with \
cluster_expansion.clustering.file: the clusters are read from the file, not \
built".to_string()]);
      config.local_clustering = Some(LocalClusteringSetting::Off);
      assert_eq!(problems_of(&config), Vec::<String>::new());
    }

    config.cluster_source = Some(ClusterSource::Structure);
    config.cluster_method = Some(ClusterMethod::APPA);
    config.partitioning = Some(PartitioningMethod::Particles);
    config.temperature = None;
    assert_eq!(config.warnings(), Vec::<String>::new());
    config.local_clustering = local(1,1e-12);
    assert_eq!(problems_of(&config), Vec::<String>::new());
    assert_eq!(config.warnings(), vec!["cluster_expansion.clustering.local \
does not change the signal of cluster_expansion.method = \"appa\", which uses \
at most pairs of spins; local CCE includes the same pairs".to_string()]);
  }
  //----------------------------------------------------------------------------
  // APPA and LCE need an S = 1/2 central spin and the infinite-temperature
  // bath; cluster_expansion.ensemble = false only gives a warning.
  #[test]
  fn test_pair_methods_spin_half_and_infinite_temperature(){
    let mut config = Config::from_toml_file(
        "assets/1omp_K26R1_0.003228966616048703.toml").unwrap();
    config.partitioning = Some(PartitioningMethod::Particles);
    assert_eq!(config.central_spin_multiplicity, Some(2));
    assert_eq!(config.temperature, Some(50.0));
    assert_eq!(config.ensemble_cce, Some(true));

    // CCE uses the temperature.
    assert_eq!(problems_of(&config), Vec::<String>::new());
    assert_eq!(config.warnings(), Vec::<String>::new());

    for name in ["appa", "lce"]{
      config.cluster_method = Some(ClusterMethod::from(name).unwrap());
      config.temperature = Some(50.0);
      config.central_spin_multiplicity = Some(2);
      config.ensemble_cce = Some(true);
      assert_eq!(problems_of(&config), vec![format!(
            "cluster_expansion.method = \"{}\" uses the \
infinite-temperature bath state and cannot use conditions.temperature \
(= 50 K); remove it, or use cluster_expansion.method = \"cce\"", name)]);

      config.temperature = None;
      assert_eq!(problems_of(&config), Vec::<String>::new());
      assert_eq!(config.warnings(), Vec::<String>::new());

      for m in [3,4]{
        config.central_spin_multiplicity = Some(m);
        config.central_spin_transition = Some([0,1]);
        assert_eq!(problems_of(&config), vec![format!(
              "cluster_expansion.method = \"{}\" requires \
central_spin.multiplicity = 2 (S = 1/2), but it is {}", name, m)]);
      }
      config.central_spin_multiplicity = Some(2);
      config.central_spin_transition = None;

      for ensemble in [None, Some(false)]{
        config.ensemble_cce = ensemble;
        assert_eq!(problems_of(&config), Vec::<String>::new());
        assert_eq!(config.warnings(), vec![format!(
              "cluster_expansion.method = \"{}\" gives the ensemble \
average over the infinite-temperature bath state; \
cluster_expansion.ensemble is not true, but the sampled bath states are not \
used", name)]);
      }
    }
  }
  //----------------------------------------------------------------------------
  // Which cluster method supports which pulse sequence, as in the table 
  // "Named sequences" of config.md (report_issues.md FR2).
  #[test]
  fn test_pulse_sequences_of_the_cluster_methods(){
    let sequence = |toml: &str| PulseSequence::from_toml_value(
        &toml::from_str::<toml::Table>(&format!("s = {}", toml)).unwrap()["s"])
      .unwrap();
    // Sequence, and whether cce, gcce, and appa and lce support it.
    let table = [
      ("\"hahn\"", true, true, true),
      ("\"cp-1\"", true, true, true),
      ("\"fid\"", true, true, false),
      ("\"cp-0\"", true, true, false),
      ("\"cp-2\"", true, true, false),
      ("\"refocused_hahn_echo\"", true, true, false),
      ("\"free_evolution\"", false, true, false),
      (r##"[["pulse","pi/2"], ["delay","tau"], ["detect"]]"##, 
       true, true, false),
    ];

    let cce = Config::from_toml_file(
        "assets/1omp_K26R1_0.003228966616048703.toml").unwrap();
    let gcce = Config::from_toml_file(
        "assets/1omp_K26R1_0.003228966616048703_gcce.toml").unwrap();
    let mut appa = cce.clone();
    appa.partitioning = Some(PartitioningMethod::Particles);
    appa.temperature = None;
    appa.cluster_method = Some(ClusterMethod::APPA);
    let mut lce = appa.clone();
    lce.cluster_method = Some(ClusterMethod::LCE);

    for (toml, by_cce, by_gcce, by_pair_methods) in table{
      for (name, config, supported) in [("cce", &cce, by_cce), 
        ("gcce", &gcce, by_gcce), ("appa", &appa, by_pair_methods), 
        ("lce", &lce, by_pair_methods)]
      {
        let mut config = config.clone();
        config.pulse_sequence = Some(sequence(toml));
        let problems = problems_of(&config);
        if supported{
          assert_eq!(problems, Vec::<String>::new(), "{} {}", name, toml);
        }else{
          assert_eq!(problems.len(), 1, "{} {}: {:?}", name, toml, problems);
          assert!(problems[0].contains(&format!("\"{}\"", name))
              && problems[0].contains("sequence"), "{}", problems[0]);
        }
      }
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_rotating_frame_frequency(){
    let toml = std::fs::read_to_string(
        "assets/1omp_K26R1_0.003228966616048703.toml").unwrap();
    let config_with = |value: &str, sequence: &str| Config::from_toml_string(
        &toml.replace("magnetic_field = 1.2", &format!(
            "magnetic_field = 1.2\n  rotating_frame_frequency = {}", value))
        .replace("sequence = \"hahn\"", &format!("sequence = \"{}\"", sequence)))
      .unwrap();

    // The default unit is MHz.
    let config = config_with("33.6e3", "fid");
    assert!((config.rotating_frame_frequency.unwrap() - 33.6e9).abs() < 1e-3);
    assert_eq!(problems_of(&config), Vec::<String>::new());
    assert_eq!(config.warnings(), Vec::<String>::new());

    assert_eq!(config_with("0.0", "fid").rotating_frame_frequency, Some(0.0));

    for value in ["-1.0", "nan", "inf"]{
      let problems = problems_of(&config_with(value, "fid"));
      assert_eq!(problems.len(), 1, "{}", value);
      assert!(problems[0].starts_with("conditions.rotating_frame_frequency \
must be a finite number"), "{}", problems[0]);
    }

    for sequence in ["hahn", "cp-2", "refocused_hahn_echo"]{
      let warnings = config_with("33.6e3", sequence).warnings();
      assert_eq!(warnings.len(), 1, "{}", sequence);
      assert!(warnings[0].starts_with(
            "conditions.rotating_frame_frequency has no effect"));
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_central_spin_levels(){
    let cce_str = std::fs::read_to_string(
        "assets/1omp_K26R1_0.003228966616048703.toml").unwrap();
    let gcce_file = "assets/1omp_K26R1_0.003228966616048703_gcce.toml";

    // Without a transition, S = 1 has no default transition, since it is 
    // not clear which pair of levels the pulses drive.
    let triplet = cce_str.replace("[central_spin]",
        "[central_spin]\n  multiplicity = 3");
    let mut config = Config::from_toml_string(&triplet).unwrap();
    assert_eq!(config.central_spin_transition, None);
    assert_eq!(problems_of(&config), vec![
        "central_spin.transition is required for \
central_spin.multiplicity = 3".to_string()]);

    // gCCE also builds its pulses from the transition.
    config.cluster_method = Some(ClusterMethod::GCCE);
    config.detection_operator = Some(DetectionOp::Transition(0,1));
    config.central_spin_population = Some(CentralSpinPopulation::Thermal);
    assert_eq!(problems_of(&config), vec![
        "central_spin.transition is required for \
central_spin.multiplicity = 3".to_string()]);

    // APPA and LCE do not use the transition, but they need an S = 1/2 
    // central spin. They also need clusters of single spins and no 
    // temperature (test_pair_methods_need_pairs_of_single_spins, 
    // test_pair_methods_spin_half_and_infinite_temperature), while the 1omp
    // input uses exchange groups and a temperature.
    config.partitioning = Some(PartitioningMethod::Particles);
    let temperature = config.temperature.take();
    for (method, name) in [(ClusterMethod::APPA, "appa"), 
        (ClusterMethod::LCE, "lce")]
    {
      config.cluster_method = Some(method);
      assert_eq!(problems_of(&config), vec![format!(
            "cluster_expansion.method = \"{}\" requires \
central_spin.multiplicity = 2 (S = 1/2), but it is 3", name)]);
    }

    // A transition between two different levels 0..=2.
    config.cluster_method = Some(ClusterMethod::CCE);
    for levels in [[0,1], [1,2], [2,0]]{
      config.central_spin_transition = Some(levels);
      assert_eq!(problems_of(&config), Vec::<String>::new(), "{:?}", levels);
    }
    for levels in [[1,1], [0,3], [3,0]]{
      config.central_spin_transition = Some(levels);
      assert_eq!(problems_of(&config), vec![format!(
            "central_spin.transition = [{}, {}] must name two different \
levels from 0 to 2", levels[0], levels[1])], "{:?}", levels);
    }

    // A central spin with one level has no coherence, for every method;
    // the transition is then not checked. (The temperature is still unset
    // for APPA and LCE.)
    for method in [ClusterMethod::CCE, ClusterMethod::GCCE, 
        ClusterMethod::APPA, ClusterMethod::LCE]
    {
      config.cluster_method = Some(method);
      config.central_spin_multiplicity = Some(1);
      assert_eq!(problems_of(&config), vec![
          "central_spin.multiplicity must be at least 2, but is 1"
            .to_string()]);
    }
    config.temperature = temperature;

    // A spin-0 identity gives multiplicity 1 by default.
    let spin_0 = cce_str.replace("[central_spin]",
        "[central_spin]\n  identity = \"12C\"");
    let config = Config::from_toml_string(&spin_0).unwrap();
    assert_eq!(config.central_spin_multiplicity, Some(1));
    assert_eq!(problems_of(&config), vec![
        "central_spin.multiplicity must be at least 2, but is 1".to_string()]);

    // The levels of a detection operator [i, j] must exist; [i, i] is the
    // projector onto level i and is allowed.
    let mut config = Config::from_toml_file(gcce_file).unwrap();
    config.detection_operator = Some(DetectionOp::Transition(1,1));
    assert_eq!(problems_of(&config), Vec::<String>::new());
    config.detection_operator = Some(DetectionOp::Transition(0,2));
    assert_eq!(problems_of(&config), vec![
        "central_spin.detection_operator = [0, 2] must name levels from 0 \
to 1".to_string()]);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_mean_fields_with_ensemble_cce(){
    // The asset uses cluster_expansion.ensemble = true and mean_fields = false.
    let mut config = Config::from_toml_file(
        "assets/1omp_K26R1_0.003228966616048703.toml").unwrap();
    config.mean_fields = Some(true);
    assert_eq!(problems_of(&config), vec![
        "mean field averaging is not implemented for ensemble CCE \
(cluster_expansion.mean_fields = true with cluster_expansion.ensemble = true)"
          .to_string()]);
    config.ensemble_cce = Some(false);
    assert_eq!(problems_of(&config), Vec::<String>::new());
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_missing_files_are_reported(){
    let mut config = Config::from_toml_file(
        "assets/1omp_K26R1_0.003228966616048703.toml").unwrap();
    config.set_structure_file("assets/no_such_file.pdb");
    config.partition_table = Some(PartitionTableConfig::CSV(
          "assets".to_string()));
    assert_eq!(problems_of(&config), vec![
        "structure.file: \"assets/no_such_file.pdb\" does not exist"
          .to_string(),
        "cluster_expansion.clustering.partition_table: \"assets\" is not a \
file".to_string(),
    ]);

    // The partition table is not read for clusters from a file.
    config.set_structure_file("assets/1omp_K26R1_0.003228966616048703.pdb");
    config.cluster_source = Some(ClusterSource::File(
          "assets/no_clusters.toml".to_string()));
    assert_eq!(problems_of(&config), vec![
        "cluster_expansion.clustering.file: \"assets/no_clusters.toml\" does \
not exist".to_string()]);

    config.cluster_source = Some(ClusterSource::OrientationsDir(
          "assets/TEMPO.pdb".to_string()));
    assert_eq!(problems_of(&config), vec![
        "cluster_expansion.clustering.file: \"assets/TEMPO.pdb\" is not a \
directory".to_string()]);

    config.cluster_source = Some(ClusterSource::OrientationsDir(
          "assets".to_string()));
    assert_eq!(problems_of(&config), Vec::<String>::new());
  }
  //----------------------------------------------------------------------------
  // Settings that refer to the atoms of one structure conflict with several
  // structure files; structure.file errors are reported without a run.
  #[test]
  fn test_several_structure_files(){
    let mut config = Config::from_toml_file(
        "assets/1omp_K26R1_0.003228966616048703.toml").unwrap();
    let two_files = Some(vec![
      StructureFileSpec{pattern: "assets/1omp_K26R1_0.003228966616048703.pdb"
        .to_string(), weight: None},
      StructureFileSpec{pattern: "assets/TEMPO.pdb".to_string(), 
        weight: Some(3.0)}]);
    config.structure_files = two_files.clone();
    config.cluster_source = Some(ClusterSource::Structure);
    config.partition_table = None;
    assert_eq!(problems_of(&config), Vec::<String>::new());

    let conflict = |key: &str| format!("{} cannot be used with several \
structure files (structure.file gives 2 files), since it refers to the atoms \
of one structure", key);
    config.partition_table = Some(PartitionTableConfig::CSV(
          "assets/no_partitions.csv".to_string()));
    assert_eq!(problems_of(&config), vec![
        conflict("cluster_expansion.clustering.partition_table"),
        "cluster_expansion.clustering.partition_table: \
\"assets/no_partitions.csv\" does not exist".to_string()]);

    // The partition table is not read for clusters from a file.
    config.cluster_source = Some(ClusterSource::OrientationsDir(
          "assets".to_string()));
    assert_eq!(problems_of(&config), 
        vec![conflict("cluster_expansion.clustering.file")]);
    config.cluster_source = Some(ClusterSource::File(
          "assets/TEMPO.pdb".to_string()));
    assert_eq!(problems_of(&config), 
        vec![conflict("cluster_expansion.clustering.file")]);

    // One file has no conflict.
    config.set_structure_file("assets/TEMPO.pdb");
    assert_eq!(problems_of(&config), Vec::<String>::new());

    // Errors of the expansion name the key.
    config.structure_files = Some(vec![
      StructureFileSpec{pattern: "assets/TEMPO.pdb".to_string(), 
        weight: Some(0.0)}]);
    assert_eq!(problems_of(&config), vec![format!("structure.file: {}",
          CluEError::InvalidStructureWeight("assets/TEMPO.pdb".to_string(),
            "0".to_string()))]);
    config.structure_files = None;
    assert_eq!(problems_of(&config), 
        vec!["structure.file is not set".to_string()]);
    config.structure_files = two_files;
    config.cluster_source = Some(ClusterSource::Structure);
    config.partition_table = None;
    assert_eq!(problems_of(&config), Vec::<String>::new());
  }
  //----------------------------------------------------------------------------
  // β = 1/(k_B T) must be finite and positive, for every method. APPA and LCE
  // also reject a valid temperature.
  #[test]
  fn test_invalid_temperatures(){
    let mut config = Config::from_toml_file(
        "assets/1omp_K26R1_0.003228966616048703_gcce.toml").unwrap();
    config.partitioning = Some(PartitioningMethod::Particles);
    for method in [ClusterMethod::CCE, ClusterMethod::GCCE, 
      ClusterMethod::APPA, ClusterMethod::LCE]
    {
      config.cluster_method = Some(method);
      let number_errors = |config: &Config| problems_of(config).iter()
        .filter(|p| p.starts_with("conditions.temperature must be a finite \
positive number")).count();
      for ensemble in [true, false]{
        config.ensemble_cce = Some(ensemble);
        for temperature in [0.0, -1.0, f64::NAN, f64::INFINITY]{
          config.temperature = Some(temperature);
          assert_eq!(number_errors(&config), 1, "{:?} {}", 
              config.cluster_method, temperature);
        }
        for temperature in [Some(50.0), None]{
          config.temperature = temperature;
          assert_eq!(number_errors(&config), 0, "{:?} {:?}", 
              config.cluster_method, temperature);
        }
      }
    }
  }
  //----------------------------------------------------------------------------
  // The average over orientations is ambiguous only for operators fixed in
  // the lab, levels that are not Zeeman states, and more than one orientation
  // (report_audit_norm_1_2.md, F1). Changing any one of the conditions removes
  // the warning.
  #[test]
  fn test_zeeman_frame_averages_are_reported(){
    let asset = std::fs::read_to_string(
        "assets/1omp_K26R1_0.003228966616048703_gcce.toml").unwrap();
    // The number of these warnings for the central spin `spin`, the
    // orientation table `orientations`, the frame, and the method.
    let number_warnings = |spin: &str, orientations: &str, frame: &str, 
        method: &str|
    {
      let mut table: toml::Table = asset.parse().unwrap();
      let parse = |text: &str| text.parse::<toml::Table>().unwrap();
      let central_spin = table["central_spin"].as_table_mut().unwrap();
      for key in ["detection_operator", "g_matrix"]{
        central_spin.remove(key);
      }
      central_spin.extend(parse(spin));
      central_spin.extend(parse(frame));
      table.insert("orientations".into(), parse(orientations).into());
      table["cluster_expansion"].as_table_mut().unwrap()
        .insert("method".into(), method.into());
      let config = Config::from_toml_string(&table.to_string()).unwrap();
      assert_eq!(problems_of(&config), Vec::<String>::new());
      config.warnings().iter().filter(|w| w.starts_with("the average over \
the orientations depends on arbitrary choices")).count()
    };

    let lebedev = "grid = \"lebedev\"\nnumber = 6";
    let zeeman = "frame = \"zeeman\"";
    let axes = "g_matrix.axes = {x = [1.0,0.0,0.0], y = [0.0,1.0,0.0]}";
    let g = |values: &str| format!("g_matrix.values = {}\n{}", values, axes);
    // A lab operator other than S+, S-, Sx, and Sy.
    let s_z = "detection_operator = \"Sz\"";
    let triplet = "multiplicity = 3\ntransition = [0, 1]";
    let s1 = format!("{}\n{}", triplet, s_z);

    // Inputs that warn.
    let s_half = |g: &str| format!("{}\n{}", s_z, g);
    let rho = "density_matrix = [[0.0,0.0],[0.0,1.0]]";
    for spin in [s1.clone(), 
      s_half(&g("[1.0, 1.0, 6.0]")), s_half(&g("[-2.0, 2.0, 2.3]")),
      // Principal values 1.8 and 2.2 of a tensor with equal diagonal elements.
      s_half("g_matrix = [2.0, 0.2, 0.0, 2.0, 0.0, 2.0]"),
      format!("detection_operator = [[0.0,1.0],[0.0,0.0]]\n{}", 
          g("[1.0, 1.0, 6.0]")),
      format!("detection_operator = [1, 0]\n{}\n{}", rho, 
          g("[1.0, 1.0, 6.0]"))]
    {
      assert_eq!(number_warnings(&spin, lebedev, zeeman, "gcce"), 1, "{}", 
          spin);
    }
    for orientations in ["grid = \"random\"\nnumber = 2", "grid = \
\"vector_grid\"\nvector_grid = [[0.0,0.0,1.0,0.5],[1.0,0.0,0.0,0.5]]"]
    {
      assert_eq!(number_warnings(&s1, orientations, zeeman, "gcce"), 1);
    }

    // One condition changed.
    assert_eq!(number_warnings(&s1, lebedev, zeeman, "cce"), 0);
    assert_eq!(number_warnings(&s1, lebedev, "", "gcce"), 0);
    assert_eq!(number_warnings(&s1, lebedev, "frame = \"eigen\"", "gcce"), 0);
    for orientations in ["grid = \"random\"\nnumber = 1",
      "grid = \"vector\"\nvector = [1.0, 0.0, 0.0]"]
    {
      assert_eq!(number_warnings(&s1, orientations, zeeman, "gcce"), 0);
    }
    for spin in [format!("{}\ndetection_operator = [1, 0]", triplet),
      format!("{}\ndetection_operator = [1, 0]\ndensity_matrix = \
\"thermal\"", triplet),
      s_z.to_string(), s_half(&g("[-2.0, 2.0, 2.1]")),
      s_half("g_matrix = [2.0, 0.05, 0.0, 2.0, 0.0, 2.0]")]
    {
      assert_eq!(number_warnings(&spin, lebedev, zeeman, "gcce"), 0, "{}", 
          spin);
    }
    // The resonant part of S+, S-, Sx, and Sy does not depend on the choices, 
    // but a density matrix that is given in the lab does.
    for name in ["S+", "S-", "Sx", "Sy"]{
      let detect = format!("detection_operator = \"{}\"\n{}", name, 
          g("[1.0, 1.0, 6.0]"));
      for (spin, expected) in [(detect.clone(), 0),
        (format!("{}\ndetection_operator = \"{}\"", triplet, name), 0),
        (format!("{}\n{}", detect, rho), 1)]
      {
        assert_eq!(number_warnings(&spin, lebedev, zeeman, "gcce"), expected, 
            "{}", spin);
      }
    }
  }
  //----------------------------------------------------------------------------
  // A custom sequence in CCE needs a temperature, and uses the key for the 
  // unpolarized part (plan_norm.md, Q35 and Q36).
  #[test]
  fn test_custom_sequence_of_cce(){
    use crate::config::pulse_sequence::PulseStepSpecifier;
    let mut config = Config::from_toml_file(
        "assets/1omp_K26R1_0.003228966616048703.toml").unwrap();
    config.pulse_sequence = Some(PulseSequence::Custom(vec![
          PulseStepSpecifier::Pulse("pi/2".to_string()), 
          PulseStepSpecifier::TauDelay, PulseStepSpecifier::Detect]));
    config.drop_unpolarized_density_matrix = Some(false);
    assert_eq!(problems_of(&config), Vec::<String>::new());
    assert_eq!(config.warnings(), Vec::<String>::new());

    config.temperature = None;
    let problems = problems_of(&config);
    assert_eq!(problems.len(), 1, "{:?}", problems);
    assert!(problems[0].starts_with("conditions.temperature is required for \
cluster_expansion.method = \"cce\" with a custom pulse sequence"), "{}", 
        problems[0]);
  }
  //----------------------------------------------------------------------------
  // Only gCCE uses the detection operator, the density matrix, and, for named 
  // pulse sequences, the key for its unpolarized part. The default `true` of the
  // key is not reported.
  #[test]
  fn test_ignored_central_spin_keys_are_reported(){
    let mut config = Config::from_toml_file(
        "assets/1omp_K26R1_0.003228966616048703.toml").unwrap();
    // APPA and LCE otherwise warn about sampled bath states.
    assert_eq!(config.ensemble_cce, Some(true));
    let coherence = "is the coherence of central_spin.transition";
    let methods = [
      (ClusterMethod::CCE, "cce", Some(50.0), 
       format!("{}, for the thermal state of the central spin", coherence)),
      (ClusterMethod::CCE, "cce", None, 
       format!("{}, and starts at 1 without conditions.temperature", 
         coherence)),
      (ClusterMethod::APPA, "appa", None, 
       "is the coherence of a spin-1/2, and starts at 1".to_string()),
      (ClusterMethod::LCE, "lce", None, 
       "is the coherence of a spin-1/2, and starts at 1".to_string()),
    ];
    for has_detection in [false, true]{
      for has_state in [false, true]{
        for drop_unpolarized in [true, false]{
          config.detection_operator = has_detection.then_some(
              DetectionOp::Transition(1,0));
          config.central_spin_population = has_state.then_some(
              CentralSpinPopulation::Thermal);
          config.drop_unpolarized_density_matrix = Some(drop_unpolarized);
          let names = [(has_detection, "central_spin.detection_operator"),
            (has_state, "central_spin.density_matrix"), 
            (!drop_unpolarized, 
             "central_spin.drop_unpolarized_density_matrix")].iter()
            .filter(|(is_set, _)| *is_set).map(|(_, name)| *name)
            .collect::<Vec::<&str>>();
          for (method, name, temperature, signal) in methods.iter(){
            config.cluster_method = Some(method.clone());
            config.temperature = *temperature;
            let expected = if names.is_empty(){
              Vec::<String>::new()
            }else{
              vec![format!("cluster_expansion.method = \"{}\" does not use \
{}; the signal {}", name, names.join(" and "), signal)]
            };
            assert_eq!(config.warnings(), expected);
          }
          config.cluster_method = Some(ClusterMethod::GCCE);
          assert_eq!(config.warnings(), Vec::<String>::new());
        }
      }
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_run_checks_completeness_first(){
    let mut config = Config::from_toml_file(
        "assets/1omp_K26R1_0.003228966616048703.toml").unwrap();
    config.radius = None;
    // No output directory is created for an incomplete config.
    config.output_directory = Some(
        "CluE-test_run_checks_completeness_first".to_string());
    assert_eq!(crate::run(config).err(), Some(CluEError::IncompleteConfig(
            vec!["structure.radius is not set".to_string()])));
    assert!(!Path::new("CluE-test_run_checks_completeness_first").exists());
  }
  //----------------------------------------------------------------------------
}
