use crate::clue_println;
use crate::clue_errors::*;

use crate::cluster::{
  partition::PartitioningMethod,
};
use crate::config::config_toml::*;
use crate::config::particle_config::set_particle_configs_from_toml_table;
use crate::config::command_line_input::CommandLineInput;
use crate::config::particle_config::{
  CellType, ParticleConfig,EigSpecifier,TensorSpecifier,
  IsotopeAbundance, DEFAULT_ABUNDANCE_TOLERANCE
};
use crate::config::pathway_selection::{
  PathwayEntry,
  pathway_rows_from_toml_value,
};
use crate::config::pulse_sequence::*;
use crate::isotopes::Isotope;
use crate::physical_constants::*;
use crate::space_3d::Vector3D;
use crate::structure::particle_filter::VectorSpecifier;
use crate::integration_grid::IntegrationGrid;

use crate::quantum::cluster_operators::SpinOp;

use crate::misc::{
  are_all_same_type,
  cxmat_from_toml_array,  
  vec_usize_from_toml_array,
};


use crate::io::{FromTOMLString,read_csv};



use toml::Value;
use serde::{Serialize,Deserialize};

use std::collections::HashMap;
use std::fmt;
use std::fs;
use std::mem;
use std::str::FromStr;

use num_complex::Complex64;
use ndarray::Array2;

type CxMat = Array2::<Complex64>;

pub mod command_line_input;
pub mod config_toml;
pub mod particle_config;
pub mod pathway_selection;
pub mod toml_keys;
pub mod pulse_sequence;
pub mod structure_files;
pub mod validate;
pub mod infer_bonds;
pub mod local_clustering;

pub use structure_files::{StructureFileSpec,StructureSource};
pub use infer_bonds::{BondSelection,InferBonds,InferBondsSetting,MetalRadii,
  RadiusTable};
pub use local_clustering::{LocalClustering,LocalClusteringSetting,Localizer};


// The lines of the physics fingerprint that name the scale of the signals:
// of gCCE, and of CCE with a temperature.
const RAW_SIGNAL_MARKER: &str 
  = "signal_convention: raw (not divided by the first point)";
const SCALED_SIGNAL_MARKER: &str 
  = "signal_convention: multiplied by the zero-delay amplitude";

// Define the directory and file names used to save outputs.
pub const SAVE_DIR_AUXILIARY_SIGNALS: &str = "auxiliary_signals";
pub const SAVE_DIR_CLUSTER_SIGNALS: &str = "cluster_signals";
pub const SAVE_FILE_BATH: &str = "bath";
pub const SAVE_FILE_CLUSTERS: &str = "clusters";
pub const SAVE_FILE_CENTRAL_SPIN_COOR: &str = "central_spin";
pub const SAVE_FILE_ROTORS: &str = "rotors";
pub const SAVE_FILE_METHYL_PARTITIONS: &str = "methyl_partitions";
/// The prefix of the orientation directories of an instance,
/// `ori_theta_<θ>deg_phi_<φ>deg`.
pub const SAVE_DIR_ORIENTATION_PREFIX: &str = "ori_";
pub const SAVE_DIR_ELEMENT_PREFIX: &str = "element_";
pub const SAVE_DIR_DETECT_PREFIX: &str = "detect_";
pub const SAVE_DIR_PATHWAY_PREFIX: &str = "pathway_";
pub const SAVE_FILE_ORIENTATIONS: &str = "orientation_grid";
pub const SAVE_FILE_PARTITION_TABLE: &str = "partition_table";
/// The primary cell of a structure, written once per structure in
/// `structure_<n>/`.
pub const SAVE_FILE_PRIMARY_CELL_PDB: &str = "primary_cell";
pub const SAVE_FILE_SANS_SPIN_SIGNALS: &str = "sans_spin_signals";
pub const SAVE_FILE_BATH_SPINS_PDB: &str = "bath_spins";
pub const SAVE_FILE_TENSORS: &str = "tensors";

// The paths of input keys that are named in error messages.
const PATH_PARTITION_TABLE: &str 
  = "cluster_expansion.clustering.partition_table";
const PATH_REPLICATE_UNIT_CELL: &str = "structure.replicate_unit_cell";
const PATH_RESIDUE_NUMBERS: &str = "structure.residue_numbers";
const PATH_SERIALS: &str = "structure.serials";

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// Config contains all the setting for CluE.
#[derive(Debug,Clone,Default)]
pub struct Config{

  // Central Spin
  pub central_spin_population: Option<CentralSpinPopulation>,
  pub central_spin_frame: Option<CentralSpinFrame>,
  pub central_spin_g_matrix: Option<TensorSpecifier>,
  pub central_spin_identity: Option<Isotope>,
  pub central_spin_multiplicity: Option<usize>,
  pub central_spin_position: Option<CentralSpinCoordinates>,
  pub central_spin_weight_tolerance: Option<f64>,
  pub central_spin_transition: Option<[usize;2]>,
  pub detection_operator: Option<DetectionOp>,
  /// `central_spin.drop_unpolarized_density_matrix`: subtract the part of
  /// the gCCE initial states that is proportional to the identity of the
  /// central spin 
  /// (`general_spin_hamiltonian::remove_unpolarized_central_spin()`). CCE uses
  /// it for the weights of the pathways of a custom pulse sequence.
  pub drop_unpolarized_density_matrix: Option<bool>,
  /// `central_spin.coherence_transfer_pathways`: the coherence transfer 
  /// pathways of a custom pulse sequence to use (`config::pathway_selection`); 
  /// `None` stands for all. 
  pub coherence_transfer_pathways: Option<Vec::<Vec::<PathwayEntry>>>,
  pub central_spin_zerofield_coupling: Option<TensorSpecifier>,
  pub mean_fields: Option<bool>,
  pub pulses: HashMap::<String,CxMat>,

  // Structure
  pub clash_distance: Option<f64>, 
  /// `structure.clash_distance_pbc` (meters) has two uses.
  /// With `replicate_unit_cell`, active particles in other unit cells that
  /// are closer than it to an active particle are made inactive
  /// (`trim_pbc_clashes`).
  /// When a structure file is expanded to P 1 (with the symmetry operators
  /// it lists or those of its space group symbol), symmetry images of
  /// one atom closer than it are one site; if it is unset, not finite, or
  /// not positive, that distance is 0.01 angstroms
  /// (`raw_structure::site_tolerance()`).
  pub clash_distance_pbc: Option<f64>,
  /// `structure.infer_bonds`: `None` until `set_defaults()`, which sets an
  /// unset key to the default table; `InferBondsSetting::resolve()` gives
  /// the settings with their defaults.
  pub infer_bonds: Option<InferBondsSetting>,
  pub extracell_particles: Vec::<ParticleConfig>,
  /// The entries of structure.file (`expand_structure_files()`).
  pub structure_files: Option<Vec::<StructureFileSpec>>,
  /// The input structures, once `resolve_structures()` has read them.
  pub resolved_structures: Option<Vec::<StructureInput>>,
  pub max_spherical_tensor_rank: Option<usize>,
  pub particles: Vec::<ParticleConfig>,
  /// `structure.pdb_model_index` selects the model (0 for the first): the
  /// MODEL/ENDMDL blocks of a PDB file, or the distinct values of
  /// `_atom_site.pdbx_PDB_model_num` of a PDBx/mmCIF file in the order of
  /// first appearance; a core CIF file has one model.
  pub pdb_model_index: Option<usize>,
  /// `structure.residue_numbers`: where the residue sequence numbers of the
  /// particles come from (see `ResidueNumbering`).
  pub residue_numbering: Option<ResidueNumbering>,
  /// `structure.serials`: where the serial numbers of the particles come
  /// from (see `SerialNumbering`).
  pub serial_numbering: Option<SerialNumbering>,
  pub replicate_unit_cell: Option<ReplicateUnitCell>,
  pub radius: Option<f64>,
  pub temperature: Option<f64>,
  
  // Pair Cutoffs
  pub neighbor_cutoff_coupling_xx_yy: Option<f64>,
  pub neighbor_cutoff_delta_hyperfine_zz: Option<f64>,
  pub neighbor_cutoff_point_dipole_perpendicular: Option<f64>,
  pub neighbor_cutoff_distance: Option<f64>,
  pub neighbor_cutoff_3_spin_hahn_mod_depth: Option<f64>,
  pub neighbor_cutoff_3_spin_hahn_taylor_4: Option<f64>,
  pub neighbor_cutoff_delta_zeeman: Option<f64>,
  pub neighbor_cutoff_average_zeeman: Option<f64>,

  // CCE
  pub cluster_batch_size: Option<usize>, 
  pub cluster_source: Option<ClusterSource>,
  pub cluster_method: Option<ClusterMethod>,
  pub ensemble_cce: Option<bool>,
  pub connect_exchange_groups: Option<bool>,
  /// `cluster_expansion.clustering.local`: the cluster selection of local
  /// CCE (see `LocalClusteringSetting`).
  pub local_clustering: Option<LocalClusteringSetting>,
  pub max_cluster_size: Option<usize>,
  pub max_spins: Option<usize>,
  pub kmeans_iter_cap: Option<usize>,
  pub partitioning: Option<PartitioningMethod>,
  pub partition_table: Option<PartitionTableConfig>,
  pub rng_seed: Option<u64>,
  pub run_in_parallel: Option<bool>,

  // Experimental Details
  pub magnetic_field: Option<Vector3D>,
  pub orientation_grid: Option<OrientationAveraging>,
  pub orientation_weight_tolerance: Option<f64>,
  pub pulse_sequence: Option<PulseSequence>,
  /// `conditions.rotating_frame_frequency` (Hz): the frequency of the frame
  /// of the FID; 0 is the lab frame. If it is `None`, a run uses the mean 
  /// resonance frequency of the central spin over the orientations
  /// (`rotating_frame::mean_resonance_frequency()`), which it records in the
  /// output record (`Manifest`), not here.
  pub rotating_frame_frequency: Option<f64>,
  tau_axis: Vec::<f64>,
  tau2_axis: Vec::<f64>,
  total_number_timepoints: usize,
  pub tau_increments: Vec::<f64>,
  pub tau2_increments: Vec::<f64>,
  pub number_runs: Option<usize>, 
  pub number_timepoints: Vec::<usize>,
  pub number_timepoints2: Vec::<usize>,

  // Output
  pub output_directory: Option<String>,
  pub write_auxiliary_signals: Option<bool>, 
  pub write_bath: Option<bool>,
  pub write_bath_spins_pdb: Option<bool>,
  pub write_cluster_signals: Option<bool>,
  pub write_clusters: Option<bool>,
  pub write_central_spin: Option<bool>,
  pub write_exchange_groups: Option<bool>,
  pub write_methyl_partitions: Option<bool>,
  pub write_orientation_grid: Option<bool>,
  pub write_orientation_signals: Option<bool>,
  pub write_partition_table: Option::<bool>,
  pub write_primary_cell_pdb: Option<bool>,
  pub write_sans_spin_signals: Option<bool>,
  pub write_tensors: Option<bool>,

  // Units
  pub unit_of_time_to_seconds: Option<f64>,
}


/// The default allowed difference between one and the sum of the weights of 
/// a central spin probability grid.
pub const DEFAULT_SPIN_GRID_WEIGHT_TOLERANCE: f64 = 1e-9;

/// The default allowed difference between one and the sum of the weights of 
/// an orientation grid.
pub const DEFAULT_ORIENTATION_GRID_WEIGHT_TOLERANCE: f64 = 1e-9;

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `StructureInput` is one input structure of a run: the structure files
/// with identical contents (`sources`, in input order), `content_hash` the
/// FNV-1a hash of their contents, `file` the first source, from which the
/// structure is built, and `weight` the sum of the source weights, the 
/// weight of the structure in the average over structures.
/// A structure is identified by its content hash, not by the file name or
/// by its position in a list of structures. The name of its output
/// directory, `structure_<n>`, is assigned by the record of the output 
/// directory (`output_manifest`).
#[derive(Debug,Clone,PartialEq)]
pub struct StructureInput{
  pub file: String,
  pub content_hash: u64,
  pub weight: f64,
  pub sources: Vec::<StructureSource>,
}

impl StructureInput{
  //----------------------------------------------------------------------------
  /// This function reads `file` and returns its `StructureInput`, with 
  /// `file` as the only source.
  pub fn from_file(file: &str, weight: f64) -> Result<Self,CluEError>{
    let contents = match fs::read(file){
      Ok(contents) => contents,
      Err(err) => return Err(CluEError::CannotOpenFile(file.to_string(),
            err.to_string())),
    };
    let content_hash = crate::math::fnv1a_64(&contents);
    Ok(StructureInput{
      file: file.to_string(),
      content_hash,
      weight,
      sources: vec![StructureSource{file: file.to_string(), weight}],
    })
  }
  //----------------------------------------------------------------------------
  /// This function returns the content hash as 16 hexadecimal digits.
  pub fn content_hash_hex(&self) -> String{
    format!("{:016x}", self.content_hash)
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

impl FromTOMLString for Config{
  fn from_toml_string(toml_str: &str) -> Result<Self,CluEError>{

    let mut config = Config::new();

    let config_toml = ConfigTOML::from_toml_string(toml_str)?;
    config.set_from_config_toml(config_toml)?;

    config.set_extracell_particles();

    config.set_defaults()?;


    Ok(config)
  }
}

impl Config{
  //----------------------------------------------------------------------------
  /// This function generates a empty `Config`.
  pub fn new() -> Self{
    Default::default()
  }
  //----------------------------------------------------------------------------
  pub fn from_toml_file(filename: &str) -> Result<Self,CluEError>
  {
  
    let toml_str: String = match fs::read_to_string(filename){
      Ok(lines) => lines,
      Err(err) => return Err(CluEError::CannotOpenFile(
        filename.to_string(), err.to_string())),
    };

    let mut config = Self::from_toml_string(&toml_str)?;

    match config.set_tau_axis(){
      Ok(_) => (),
      Err(err) => return Err(err),
    }

    Ok(config)
  }
  //----------------------------------------------------------------------------
  /// This function sets config setting that are necessary to be `Some`,
  /// but will likely be the same for most simulations.  
  /// Any field that is already `Some` will be left alone.
  pub fn set_defaults(&mut self) -> Result<(),CluEError> {

    if self.replicate_unit_cell.is_none(){
      self.replicate_unit_cell = Some(ReplicateUnitCell::Auto);
    }
    if self.clash_distance.is_none(){
      self.clash_distance = Some(1e-12);
    }
    if let InferBondsSetting::On(settings) = self.infer_bonds
      .get_or_insert_with(|| InferBondsSetting::On(InferBonds::default()))
    {
      settings.set_defaults();
    }
    /*
    // Slow for large systems.   
    if self.clash_distance_pbc.is_none(){
      self.clash_distance_pbc = Some(1e-11);
    }
    */


    if self.cluster_batch_size.is_none(){
      self.cluster_batch_size = Some(1000);
    }

    if self.cluster_source.is_none(){
      self.cluster_source = Some(ClusterSource::Structure);
    }

    if self.ensemble_cce.is_none(){
      self.ensemble_cce = Some(false);
    }

    if self.max_spherical_tensor_rank.is_none(){
      self.max_spherical_tensor_rank = Some(0);
    }

    if self.mean_fields.is_none(){
      self.mean_fields = Some(false);
    }

    if self.local_clustering.is_none(){
      self.local_clustering = Some(LocalClusteringSetting::Off);
    }

    if self.partitioning.is_none(){
      self.partitioning = Some(PartitioningMethod::Particles);
    }

    if self.pdb_model_index.is_none(){
      self.pdb_model_index = Some(0);
    }
    if self.residue_numbering.is_none(){
      self.residue_numbering = Some(ResidueNumbering::File);
    }
    if self.serial_numbering.is_none(){
      self.serial_numbering = Some(SerialNumbering::File);
    }
    if self.run_in_parallel.is_none(){
      self.run_in_parallel = Some(true);
    }

    if self.central_spin_frame.is_none(){
      self.central_spin_frame = Some(CentralSpinFrame::Eigen);
    }

    if self.drop_unpolarized_density_matrix.is_none(){
      self.drop_unpolarized_density_matrix = Some(true);
    }

    if self.neighbor_cutoff_delta_zeeman.is_none(){
      self.neighbor_cutoff_delta_zeeman = Some(1e-12);
    }

    if self.neighbor_cutoff_average_zeeman.is_none(){
      self.neighbor_cutoff_average_zeeman = Some(0.0);
    }

    if self.number_runs.is_none(){
      self.number_runs = Some(1);
    }

    if self.kmeans_iter_cap.is_none(){
      self.kmeans_iter_cap = Some(1000);
    }

    if self.number_timepoints2.is_empty(){
      self.number_timepoints2 = vec![1];
    }
    if self.tau2_increments.is_empty(){
      self.tau2_increments = vec![0.0];
    }

    // An output switch that is not set takes its default.
    for (switch, default) in [
      (&mut self.write_auxiliary_signals, false),
      (&mut self.write_bath, true),
      (&mut self.write_bath_spins_pdb, false),
      (&mut self.write_cluster_signals, false),
      (&mut self.write_clusters, false),
      (&mut self.write_central_spin, true),
      (&mut self.write_exchange_groups, true),
      (&mut self.write_methyl_partitions, false),
      (&mut self.write_orientation_grid, true),
      (&mut self.write_orientation_signals, true),
      (&mut self.write_partition_table, false),
      (&mut self.write_primary_cell_pdb, true),
      (&mut self.write_sans_spin_signals, false),
      (&mut self.write_tensors, false),
    ]{
      if switch.is_none(){
        *switch = Some(default);
      }
    }


    self.set_central_spin()
  }
  //----------------------------------------------------------------------------
  // This function sets the central spin.
  fn set_central_spin(&mut self) -> Result<(),CluEError>{

    if self.central_spin_identity.is_none(){
      self.central_spin_identity = Some(Isotope::Electron);
    }
    if self.central_spin_multiplicity.is_none(){
      let Some(spin) = self.central_spin_identity else{
        return Err(CluEError::NoCentralSpinIdentity);
      };
      self.central_spin_multiplicity = Some(spin.spin_multiplicity());
    }

    // Set g-matrix
    if self.central_spin_g_matrix.is_none(){
      self.central_spin_g_matrix = Some(TensorSpecifier::Eig(EigSpecifier{
        values: Some([ELECTRON_G,ELECTRON_G,ELECTRON_G]),
        x_axis: Some(VectorSpecifier::Vector(Vector3D::from([1.0, 0.0, 0.0]))),
        y_axis: Some(VectorSpecifier::Vector(Vector3D::from([0.0, 1.0, 0.0]))),
        z_axis: None,
        spherical_tensor_coefficients: Vec::<CxMat>::new(),
        stevens: false,
      }));
    }
    if self.central_spin_multiplicity.is_none() {
      self.central_spin_multiplicity = match self.central_spin_identity{
        Some(isotope) => Some(isotope.spin_multiplicity()),
        None => return Err(CluEError::NoCentralSpinIdentity),
      };
    };

    if self.central_spin_transition.is_none(){
      let Some(s) = self.central_spin_multiplicity else{
        return Err(CluEError::NoCentralSpinMultiplicity);
      };

      if s == 2{
        self.central_spin_transition = Some([s/2 - 1,s/2]);
      }
    }

    self.check_particle_configs()?;

    self.check_central_spin_grid()?;

    self.check_orientation_grid()?;

    Ok(())
  }
  //----------------------------------------------------------------------------
  // This function checks that the weights of a central spin distribution
  // (a probability grid or weighted group centroids) sum to one within
  // central_spin.weight_tolerance, and normalizes them.
  fn check_central_spin_grid(&mut self) -> Result<(),CluEError>{
    let tolerance = self.central_spin_weight_tolerance
      .unwrap_or(DEFAULT_SPIN_GRID_WEIGHT_TOLERANCE);
    match &mut self.central_spin_position{
      Some(CentralSpinCoordinates::ProbabilityDistribution(grid)) =>
        normalize_central_spin_weights(&mut grid.weights, tolerance),
      Some(CentralSpinCoordinates::WeightedGroupCentroids(sites)) => {
        let mut weights = sites.iter().map(|site| site.weight)
          .collect::<Vec::<f64>>();
        normalize_central_spin_weights(&mut weights, tolerance)?;
        for (site, weight) in sites.iter_mut().zip(weights){
          site.weight = weight;
        }
        Ok(())
      },
      _ => Ok(()),
    }
  }
  //----------------------------------------------------------------------------
  // This function checks that the weights of an orientation grid sum to one
  // within orientations.weight_tolerance, and normalizes them.
  // The signal is the weighted sum of the orientation signals and is not 
  // normalized afterwards, so weights that do not sum to one scale it.
  // A message is printed when normalizing changes the weights by more 
  // than floating point rounding.
  // `!(... <= tolerance)` is intended: a NaN sum is rejected.
  #[allow(clippy::neg_cmp_op_on_partial_ord)]
  fn check_orientation_grid(&mut self) -> Result<(),CluEError>{
    let Some(OrientationAveraging::Grid(grid)) 
      = &mut self.orientation_grid else{
      return Ok(());
    };

    let tolerance = self.orientation_weight_tolerance
      .unwrap_or(DEFAULT_ORIENTATION_GRID_WEIGHT_TOLERANCE);
    if !(0.0..1.0).contains(&tolerance){
      return Err(CluEError::InvalidOrientationGridWeightTolerance(tolerance));
    }

    let sum = grid.weights.iter().fold(0.0, |sum, w| sum + w);
    if !((sum - 1.0).abs() <= tolerance){
      return Err(CluEError::OrientationGridWeightsDoNotSumToOne(sum, 
            tolerance));
    }

    if sum == 1.0{ return Ok(()); }
    for weight in grid.weights.iter_mut(){
      *weight /= sum;
    }

    // Differences up to this size are floating point rounding.
    const ROUNDING: f64 = 1e-12;
    if (sum - 1.0).abs() > ROUNDING{
      clue_println!("The weights of the orientation grid sum to {}; \
they were normalized to sum to one.", sum);
    }
    Ok(())
  }
  //----------------------------------------------------------------------------
  // This function checks the isotope abundances and drop probabilities of 
  // the groups, and normalizes isotope abundances that sum to one within
  // the group's abundance_tolerance.
  // A message is printed when normalizing changes the abundances by more 
  // than floating point rounding.
  fn check_particle_configs(&mut self) -> Result<(),CluEError>{
    // Groups that apply to all unit cells are in both lists, 
    // so messages are printed once per group.
    let mut reported = std::collections::HashSet::<String>::new();

    for particle_config in self.particles.iter_mut()
      .chain(self.extracell_particles.iter_mut())
    {
      let label = particle_config.label.clone();
      let Some(properties) = &mut particle_config.properties else{ continue; };
      let distribution = &mut properties.isotopic_distribution;

      if let Some(p) = distribution.void_probability{
        if !(0.0..=1.0).contains(&p){
          return Err(CluEError::InvalidDropProbability(label, p));
        }
      }

      let abundances = &mut distribution.isotope_abundances;
      if abundances.is_empty(){ continue; }

      let tolerance = distribution.abundance_tolerance
        .unwrap_or(DEFAULT_ABUNDANCE_TOLERANCE);
      if !(0.0..1.0).contains(&tolerance){
        return Err(CluEError::InvalidAbundanceTolerance(label, tolerance));
      }

      for isotope_abundance in abundances.iter(){
        let abundance = isotope_abundance.abundance;
        if !abundance.is_finite() || abundance < 0.0{
          return Err(CluEError::InvalidIsotopeAbundance(label,
                isotope_abundance.isotope.to_string(), abundance));
        }
      }

      let list = |abundances: &[IsotopeAbundance]| abundances.iter()
        .map(|a| format!("{} {}", a.isotope, a.abundance))
        .collect::<Vec::<String>>().join(", ");

      let sum = abundances.iter().map(|a| a.abundance).sum::<f64>();
      if (sum - 1.0).abs() > tolerance{
        return Err(CluEError::IsotopeAbundancesDoNotSumToOne(label,
              list(abundances), sum, tolerance));
      }

      if sum == 1.0{ continue; }
      let original = list(abundances);
      for isotope_abundance in abundances.iter_mut(){
        isotope_abundance.abundance /= sum;
      }

      // Differences up to this size are floating point rounding.
      const ROUNDING: f64 = 1e-12;
      if (sum - 1.0).abs() > ROUNDING && reported.insert(label.clone()){
        clue_println!("Group \"{}\": the isotope abundances ({}) sum to {}; \
they were normalized to ({}).", label, original, sum, list(abundances));
      }
    }
    Ok(())
  }
  //----------------------------------------------------------------------------
  /// This function gets the simulated experiment's time axis.
  pub fn get_tau_axis_as_ref(&self) -> Result<&Vec::<f64>,CluEError>
  {
    if self.tau_axis.is_empty() {
      return Err(CluEError::NoTimeAxis);
    };
    Ok(&self.tau_axis)
  }
  //----------------------------------------------------------------------------
  /// This function gets the simulated experiment's time axis.
  pub fn get_tau2_axis_as_ref(&self) -> Result<&Vec::<f64>,CluEError>
  {
    if self.tau2_axis.is_empty() {
      return Err(CluEError::NoTimeAxis);
    };
    Ok(&self.tau2_axis)
  }
  //----------------------------------------------------------------------------
  /// This function gets the simulated experiment's time axis.
  pub fn get_tau_axis(&self) -> Result<Vec::<f64>,CluEError>
  {
    if self.tau_axis.is_empty() {
      return Err(CluEError::NoTimeAxis);
    };
    Ok(self.tau_axis.clone())
  }
  //----------------------------------------------------------------------------
  /// This function gets the simulated experiment's time axis.
  pub fn get_tau2_axis(&self) -> Result<Vec::<f64>,CluEError>
  {
    if self.tau2_axis.is_empty() {
      return Err(CluEError::NoTimeAxis);
    };
    Ok(self.tau2_axis.clone())
  }
  //----------------------------------------------------------------------------
  pub fn set_tau_axis(&mut self) -> Result<(),CluEError>
  {
    let (result, n1) = Self::construct_tau_axis(
        &self.number_timepoints, &self.tau_increments, "");

    self.tau_axis = result?;

    let (result, n2) = Self::construct_tau_axis(
        &self.number_timepoints2, &self.tau2_increments, "2");

    self.tau2_axis = result?;

    self.total_number_timepoints = n1*n2;

    Ok(())
  }
  //----------------------------------------------------------------------------
  /// `suffix` is "" for number_timepoints and tau_increments, and "2" for
  /// number_timepoints2 and tau2_increments; it is used in error messages.
  pub fn construct_tau_axis(
    number_timepoints: &[usize], 
    tau_increments: &[f64],
    suffix: &str,
      ) -> (Result<Vec::<f64>,CluEError>,usize)
  {
    if tau_increments.len() != number_timepoints.len(){
      return (Err(CluEError::LengthMismatchTimepointsIncrements(
            suffix.to_string(),
            number_timepoints.len(),tau_increments.len())), 0);
    }
  
    let n_tot = number_timepoints.iter().sum::<usize>();
    
    let mut tau_axis = Vec::<f64>::with_capacity(n_tot);
    
    let mut t = 0.0;

    for (idx, &n_dt) in number_timepoints.iter().enumerate(){
      let dt = tau_increments[idx];
      for _ii in 0..n_dt{
        tau_axis.push(t);
        t += dt;
      }
    }

    (Ok(tau_axis), n_tot)
  }
  //----------------------------------------------------------------------------
  pub fn get_total_number_timesteps(&self) -> usize{
    self.total_number_timepoints
  }
  //----------------------------------------------------------------------------
  /// This function returns the fingerprint of the simulation that the
  /// config describes: the pretty-printed `Debug` text of the config,
  /// with the fields cleared that do not change the computed signals or
  /// that the record of an output directory (`clue_manifest.toml`) keeps
  /// separately. These are the [output] settings, run.parallel,
  /// run.cluster_batch_size, run.number_runs, run.rng_seed, and
  /// structure.file (the structure files and their weights).
  /// Files that are read during a run (cluster files and partition-table
  /// csv files) enter only by name; their contents are recorded separately.
  /// For gCCE, the line `RAW_SIGNAL_MARKER` follows, and for CCE with a 
  /// temperature the line `SCALED_SIGNAL_MARKER`, so that outputs of earlier
  /// versions, with signals that start at 1, are not resumed.
  pub fn physics_fingerprint(&self) -> String{
    let mut config = self.clone();

    config.output_directory = None;
    for switch in [&mut config.write_auxiliary_signals,
      &mut config.write_bath, &mut config.write_bath_spins_pdb,
      &mut config.write_cluster_signals, &mut config.write_clusters,
      &mut config.write_central_spin,
      &mut config.write_exchange_groups, &mut config.write_methyl_partitions,
      &mut config.write_orientation_grid,
      &mut config.write_orientation_signals,
      &mut config.write_partition_table, &mut config.write_primary_cell_pdb,
      &mut config.write_sans_spin_signals, &mut config.write_tensors]
    {
      *switch = None;
    }

    config.run_in_parallel = None;
    config.cluster_batch_size = None;
    config.number_runs = None;
    config.rng_seed = None;
    config.structure_files = None;
    config.resolved_structures = None;

    let fingerprint = format!("{:#?}", config);
    match config.cluster_method{
      Some(ClusterMethod::GCCE) => format!("{}\n{}", fingerprint, 
          RAW_SIGNAL_MARKER),
      Some(ClusterMethod::CCE) if config.temperature.is_some() 
        => format!("{}\n{}", fingerprint, SCALED_SIGNAL_MARKER),
      _ => fingerprint,
    }
  }
  //----------------------------------------------------------------------------
  /// This function returns the input structures of the run, each with the
  /// hash of its file contents and its weight in the average over
  /// structures: the files of `expand_structure_files()`, grouped by 
  /// content hash in the order of first appearance. Files with identical
  /// contents are one structure, whose weight is the sum of their weights.
  /// It returns the structures read by `resolve_structures()`, if it was
  /// called; otherwise it reads and hashes every structure file.
  pub fn structure_inputs(&self) -> Result<Vec::<StructureInput>,CluEError>{
    if let Some(structures) = &self.resolved_structures{
      return Ok(structures.clone());
    }
    self.read_structure_inputs()
  }
  //----------------------------------------------------------------------------
  /// This function reads and hashes the structure files once, so that 
  /// later calls of `structure_inputs()` return them without reading the
  /// files again. 
  /// It is called by `clue_oxide::run` and `clue_oxide::check` after
  /// `check_completeness()`; changes of structure.file made after the call
  /// need another call.
  pub fn resolve_structures(&mut self) -> Result<(),CluEError>{
    self.resolved_structures = None;
    self.resolved_structures = Some(self.read_structure_inputs()?);
    Ok(())
  }
  //----------------------------------------------------------------------------
  // This function expands, reads, hashes, and groups the structure files 
  // (`structure_inputs()`).
  fn read_structure_inputs(&self) -> Result<Vec::<StructureInput>,CluEError>{
    let mut structures = Vec::<StructureInput>::new();
    for source in self.expand_structure_files()?{
      let structure = StructureInput::from_file(&source.file, source.weight)?;
      match structures.iter_mut()
        .find(|s| s.content_hash == structure.content_hash)
      {
        Some(group) => {
          group.weight += source.weight;
          group.sources.push(source);
        },
        None => structures.push(structure),
      }
    }
    Ok(structures)
  }
  //----------------------------------------------------------------------------
  /*
  /// This function constructs the simulated experiment's time axis.
  pub fn construct_time_axis(&self) -> Result<Vec::<f64>,CluEError>
  {
    let dts = &self.tau_increments;
    if dts.is_empty(){
      return Err(CluEError::NoTimeIncrements);
    }

    let n_dts = &self.number_timepoints;
    if n_dts.is_empty(){
      return Err(CluEError::NoTimepoints);
    }

    if dts.len() != n_dts.len(){
      return Err(CluEError::LengthMismatchTimepointsIncrements(
            n_dts.len(),dts.len()));
    }

    let Some(pulse_sequence) = &self.pulse_sequence else{
      return Err(CluEError::NoPulseSequence);
    };

    let n_tot = n_dts.iter().sum::<usize>();
    let mut time_axis = Vec::<f64>::with_capacity(n_tot);
    match pulse_sequence{
      PulseSequence::FreeEvolution =>{
        let mut t = 0.0;
        for (idx, &n_dt) in n_dts.iter().enumerate(){
          let dt = dts[idx];
          for _ii in 0..n_dt{
            time_axis.push(t);
            t += dt;
          }
        }
      }
      PulseSequence::CarrPurcell(n_pi_pulses) => {
        let mut t = 0.0;
        for (idx, &n_dt) in n_dts.iter().enumerate(){
          let dt = (*n_pi_pulses as f64 + 1.0)*dts[idx];
          for _ii in 0..n_dt{
            time_axis.push(t);
            t += dt;
          }
        }
      }
      PulseSequence::RefocusedHahnEcho => panic!("TODO"),
      PulseSequence::Custom(_) => panic!("TODO"),
    }

    Ok(time_axis)
  }
  */
  //----------------------------------------------------------------------------
  /// This function tries to build a `Vec::<(usize,usize)>`, where
  /// the first `usize` is the PDB serial number and the second `usize` 
  /// is the partinioning block id.  
  /// Block 0 is reserved for the central spin.
  pub fn get_partition_table(&self) 
      -> Result<Vec::<(usize,usize)>,CluEError>
  {
    Ok(match &self.partition_table{
      Some(PartitionTableConfig::CSV(file_name)) => {
        let data: HashMap::<String, Vec::<usize>> = read_csv(file_name)?;
        
        let Some(indices) = data.get("index") else{
          return Err(CluEError::MissingFieldInCSVFile(
                "index".to_string(),file_name.to_string()));
        };

        let Some(blocks) = data.get("block") else{
          return Err(CluEError::MissingFieldInCSVFile(
                "block".to_string(),file_name.to_string()));
        };

        let mut p_table = Vec::<(usize,usize)>::with_capacity(indices.len());

        for (ii,idx) in indices.iter().enumerate(){
          p_table.push((*idx,blocks[ii]));
        }

        p_table
      },
      Some(PartitionTableConfig::IndexBlockList(p_table)) => p_table.clone(),
      None => Vec::<(usize,usize)>::new(),
    })

  }
  //----------------------------------------------------------------------------
  /// This function finds the `ParticleConfig` that has `label` if it exists.
  pub fn find_particle_config(&self, label: &str) 
    -> Option<(usize,&ParticleConfig)>
  {
    for (idx, p_cfg) in self.particles.iter().enumerate(){
      if *label == p_cfg.label{
        return Some((idx,p_cfg));
      }
    }
    None
  }
  //----------------------------------------------------------------------------

}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[derive(Debug,Clone,PartialEq)]
pub enum DetectionOp{
  Matrix(CxMat),
  S(SpinOp),
  Transition(usize,usize),  
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[derive(Debug,Clone,PartialEq)]
pub enum CentralSpinPopulation{
  Matrix(CxMat),
  S(SpinOp),
  Thermal,  
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


// This function checks that the weights of the central spin distribution
// sum to one within `tolerance` (central_spin.weight_tolerance), and
// normalizes them.
// Individual weights may be negative (spin polarization); only the sum is
// checked.
// A message is printed when normalizing changes the weights by more 
// than floating point rounding.
// `!(... <= tolerance)` is intended: a NaN sum is rejected.
#[allow(clippy::neg_cmp_op_on_partial_ord)]
fn normalize_central_spin_weights(weights: &mut [f64], tolerance: f64)
  -> Result<(),CluEError>
{
  if !(0.0..1.0).contains(&tolerance){
    return Err(CluEError::InvalidSpinGridWeightTolerance(tolerance));
  }

  let sum = weights.iter().fold(0.0, |sum, w| sum + w);
  if !((sum - 1.0).abs() <= tolerance){
    return Err(CluEError::SpinGridWeightsDoNotSumToOne(sum, tolerance));
  }

  if sum == 1.0{ return Ok(()); }
  for weight in weights.iter_mut(){
    *weight /= sum;
  }

  // Differences up to this size are floating point rounding.
  const ROUNDING: f64 = 1e-12;
  if (sum - 1.0).abs() > ROUNDING{
    clue_println!("The weights of central_spin.position sum to {}; \
they were normalized to sum to one.", sum);
  }
  Ok(())
}
//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `ClusterSource` specifies where to search for clusters
#[derive(Debug,Clone,PartialEq)]
pub enum ClusterSource{
  Structure,
  File(String),
  OrientationsDir(String)
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `GroupCentroidSite` is one site of a central spin distributed over
/// group centroids: the centroid of the atoms selected by the groups
/// `labels` carries spin density `weight`.
#[derive(Debug,Clone,PartialEq)]
pub struct GroupCentroidSite{
  pub labels: Vec::<String>,
  pub weight: f64,
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `CentralSpinCoordinates` lists options for indicating the coordinates
/// of the central spin (`central_spin.position`):
/// `CentroidOverGroup` is the centroid of the atoms of the named groups,
/// `CentroidOverSerials` the centroid of the atoms with these serials,
/// `XYZ` a point in the frame of the structure file,
/// `ProbabilityDistribution` a weighted set of points, and
/// `WeightedGroupCentroids` a weighted set of group centroids (sites).
#[derive(Debug,Clone,PartialEq)]
pub enum CentralSpinCoordinates{
  CentroidOverGroup(Vec::<String>),
  CentroidOverSerials(Vec::<u32>),
  XYZ(Vector3D),
  ProbabilityDistribution(IntegrationGrid),
  WeightedGroupCentroids(Vec::<GroupCentroidSite>),
}
impl CentralSpinCoordinates{
  pub fn from_toml_value(value: toml::Value, unit_of_distance: f64) 
      -> Result<Self,CluEError> 
  {
    match value{
      Value::Array(array) => Self::from_toml_array(array,unit_of_distance),
      Value::String(filename) => { 
        let mut int_grid = IntegrationGrid::read_from_csv(&filename)?;
        int_grid.scale_mut(unit_of_distance);
        Ok(Self::ProbabilityDistribution(int_grid))
      },
      other => Err(CluEError::InvalidTOMLValue(
            "central_spin.position".to_string(),
            "an array or a csv file name".to_string(),
            other.type_str().to_string())),
    }
  }
  //----------------------------------------------------------------------------
  pub fn from_toml_array(array: Vec::<toml::Value>, unit_of_distance: f64) 
      -> Result<Self,CluEError>
  {

    if array.is_empty(){
      return Err(CluEError::InvalidTOMLValue("central_spin.position".to_string(),
            "a non-empty array".to_string(), "an empty array".to_string()));
    }
    if !are_all_same_type(&array){
      return Err(CluEError::InvalidTOMLValue("central_spin.position".to_string(),
            "an array whose elements have the same type".to_string(),
            "an array of mixed types".to_string()));
    }
    match array[0]{
      // Rows of group names and a weight.
      Value::Array(ref row) if matches!(row.first(), Some(Value::String(_)))
        => Self::group_centroid_sites_from_toml_rows(&array),
      Value::Array(_) => {
        let n = array.len();
        let mut points = Vec::<f64>::with_capacity(3*n);
        let mut weights = Vec::<f64>::with_capacity(n);
        for value in array.iter(){
          let toml::Value::Array(a) = value else{
            return Err(CluEError::InvalidTOMLValue(
                  "central_spin.position".to_string(),
                  "a row [x, y, z, weight] of four floats".to_string(),
                  value.to_string()));
          };
          if a.len() != 4{
            return Err(CluEError::InvalidTOMLValue(
                  "central_spin.position".to_string(),
                  "a row [x, y, z, weight] of four floats".to_string(),
                  value.to_string()));
          }
          if !are_all_same_type(a){
            return Err(CluEError::InvalidTOMLValue(
                  "central_spin.position".to_string(),
                  "a row [x, y, z, weight] of four floats".to_string(),
                  value.to_string()));
          }
          let (Some(x),Some(y),Some(z),Some(w)) 
              = (a[0].as_float(), a[1].as_float(),a[2].as_float()
              ,a[3].as_float()) else{
            return Err(CluEError::InvalidTOMLValue(
                  "central_spin.position".to_string(),
                  "a row [x, y, z, weight] of four floats".to_string(),
                  value.to_string()));
          };
          points.push(x*unit_of_distance);
          points.push(y*unit_of_distance);
          points.push(z*unit_of_distance);
          weights.push(w);
        }
        Ok(Self::ProbabilityDistribution(
              IntegrationGrid{dim: 3, points,weights}))
      }
      Value::Float(_) => {
        let vec: Vec::<f64> = array.iter()
          .filter_map(|v| v.as_float()).collect();

        let vec3d = Vector3D::from_vec(vec)?.scale(unit_of_distance);

        Ok(Self::XYZ(vec3d))

      },
      Value::Integer(_) => {
        // Serial numbers are u32 (`Structure::map_serial_id_to_bath_index`).
        let mut vec = Vec::<u32>::with_capacity(array.len());
        for (ii,v) in array.iter().enumerate(){
          let Some(n) = v.as_integer().and_then(|n| u32::try_from(n).ok())
          else{
            return Err(CluEError::InvalidTOMLValue(
                  format!("central_spin.position[{}]",ii),
                  "a serial number 0 <= n <= 4294967295".to_string(),
                  v.to_string()));
          };
          vec.push(n);
        }

        // Three integers may have been meant as coordinates.
        if let Some(message) = serial_position_message(&vec){
          clue_println!("{}", message);
        }

        Ok(Self::CentroidOverSerials(vec))
      },
      Value::String(_) => {
        let vec: Vec::<String> = array.iter()
          .filter_map(|v| v.as_str()).map(|s| s.to_string()).collect();

        Ok(Self::CentroidOverGroup(vec))
      },
      _ => Err(CluEError::InvalidTOMLValue(
            "central_spin.position".to_string(),
            "an array of floats [x, y, z], of serial numbers, of group names, \
of rows [x, y, z, weight], or of rows [\"group\", ..., weight]".to_string(),
            format!("an array of {}", array[0].type_str()))),
    }
  }
  //----------------------------------------------------------------------------
  // This function reads rows ["group", ..., weight] of
  // central_spin.position: each row is a site at the centroid of the atoms
  // of its groups with spin density weight (a float).
  fn group_centroid_sites_from_toml_rows(array: &[toml::Value])
    -> Result<Self,CluEError>
  {
    let mut sites = Vec::<GroupCentroidSite>::with_capacity(array.len());
    for (ii,value) in array.iter().enumerate(){
      let invalid = || CluEError::InvalidTOMLValue(
          format!("central_spin.position[{}]",ii),
          "a row [\"group\", ..., weight] of group names and a float weight \
(e.g. 1.0)".to_string(),
          value.to_string());

      let Some(row) = value.as_array() else{
        return Err(invalid());
      };
      let Some((weight, labels)) = row.split_last() else{
        return Err(invalid());
      };
      let Some(weight) = weight.as_float() else{
        return Err(invalid());
      };
      let labels = labels.iter().map(|v| v.as_str().map(|s| s.to_string()))
        .collect::<Option<Vec::<String>>>();
      let Some(labels) = labels else{
        return Err(invalid());
      };
      if labels.is_empty(){
        return Err(invalid());
      }
      sites.push(GroupCentroidSite{labels, weight});
    }
    Ok(Self::WeightedGroupCentroids(sites))
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//------------------------------------------------------------------------------
// This function returns a message for a central spin position given as 
// three integers, which are read as serial numbers, but may have been meant
// as coordinates.
fn serial_position_message(serials: &[u32]) -> Option<String>{
  let [a, b, c] = serials else{
    return None;
  };
  Some(format!("central_spin.position = [{a}, {b}, {c}] contains integers, \
so it is read as the centroid of the atoms with serial numbers {a}, {b}, and \
{c}; to give coordinates, write them with decimal points, for example \
[{a}.0, {b}.0, {c}.0]."))
}
//------------------------------------------------------------------------------

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `CentralSpinFrame` is the basis in which `central_spin` matrices and
/// operator names (`density_matrix`, `detection_operator`, and `pulses`) are
/// read.
/// - `Zeeman`: index i is |m_S = S - i⟩, so index 0 is m_S = +S.
/// - `Eigen` (the default): the eigenbasis of the non-interacting 
///   central-spin Hamiltonian at each orientation, in descending energy 
///   order: index i is level m-1-i, so the ground state is the bottom-right
///   element. For an electron whose eigenstates are its Zeeman states, the
///   two frames are identical. With degenerate levels the eigen frame is
///   not well defined.
///
/// Level indices (`transition`, `detection_operator = [i, j]`) name energy
/// levels (0 = ground state) in both frames, and the thermal density 
/// matrix does not depend on the frame.
#[derive(Debug,Clone,PartialEq)]
pub enum CentralSpinFrame{
  Eigen,
  Zeeman,  
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `ResidueNumbering` is the value of `structure.residue_numbers`: where the
/// residue sequence numbers of the particles come from.
/// - `File`: the numbers of the structure file (PDB columns 23-26; mmCIF
///   `auth_seq_id`, else `label_seq_id`). A PDB chain with more than 9999
///   residues is an error.
/// - `Sequential`: residues are numbered from 1 in the order of the file,
///   through the whole model; the 9999-residue limit of PDB files does not
///   apply (see `pdb::read_pdb()` and `mmcif::read_mmcif()`).
#[derive(Debug,Clone,Copy,PartialEq)]
pub enum ResidueNumbering{
  File,
  Sequential,
}

impl ResidueNumbering{
  /// This function reads a `ResidueNumbering` from the value of 
  /// `structure.residue_numbers`: "file" or "sequential".
  pub fn from_toml_str(value: &str) -> Result<Self,CluEError>{
    match value{
      KEY_RESIDUE_NUMBERS_FILE => Ok(Self::File),
      KEY_RESIDUE_NUMBERS_SEQUENTIAL => Ok(Self::Sequential),
      other => Err(CluEError::InvalidTOMLValue(
            PATH_RESIDUE_NUMBERS.to_string(),
            format!("\"{}\" or \"{}\"", KEY_RESIDUE_NUMBERS_FILE,
              KEY_RESIDUE_NUMBERS_SEQUENTIAL),
            format!("\"{}\"", other))),
    }
  }
}

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `SerialNumbering` is the value of `structure.serials`: where the serial
/// numbers of the particles come from, which `serials` selections,
/// `central_spin.position`, and `partition_table` name.
/// - `File`: the serials of the structure file (PDB columns 7-11, mmCIF
///   `_atom_site.id`); a serial that occurs twice is an error, as is a PDB
///   model with more than 100 000 ATOM/HETATM records or a PDB serial that
///   is not a decimal number.
/// - `Sequential`: the ATOM/HETATM records of a PDB file, or the
///   `_atom_site` rows of an mmCIF file, are numbered from 1 in file order
///   through the model; serials of the file may repeat, and PDB files have
///   no limit on the number of atoms. PDB CONECT records still name atoms by
///   the serials of the file (see `pdb::read_pdb()`).
///
/// Core CIF files number their atoms in file order with either value.
#[derive(Debug,Clone,Copy,PartialEq)]
pub enum SerialNumbering{
  File,
  Sequential,
}

impl SerialNumbering{
  /// This function reads a `SerialNumbering` from the value of 
  /// `structure.serials`: "file" or "sequential".
  pub fn from_toml_str(value: &str) -> Result<Self,CluEError>{
    match value{
      KEY_SERIALS_FILE => Ok(Self::File),
      KEY_SERIALS_SEQUENTIAL => Ok(Self::Sequential),
      other => Err(CluEError::InvalidTOMLValue(
            PATH_SERIALS.to_string(),
            format!("\"{}\" or \"{}\"", KEY_SERIALS_FILE,
              KEY_SERIALS_SEQUENTIAL),
            format!("\"{}\"", other))),
    }
  }
}

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[derive(Debug,Clone,PartialEq)]
pub enum ReplicateUnitCell{
  No,
  Auto,
  Specified([usize;3]),
}

impl ReplicateUnitCell{
  pub fn from_toml_value(value: toml::Value) -> Result<Self,CluEError> 
  {
    match value{
      Value::Array(array) => Self::from_toml_array(array),
      Value::Boolean(b) => {
        if b { Ok(Self::Auto)}
        else { Ok(Self::No)  }
      },
      other => Err(CluEError::InvalidTOMLValue(
            PATH_REPLICATE_UNIT_CELL.to_string(),
            "true, false, or [n1, n2, n3]".to_string(),
            other.to_string())),
    }
  }
  //----------------------------------------------------------------------------
  pub fn from_toml_array(array: Vec::<toml::Value>) -> Result<Self,CluEError>
  {

    if array.is_empty(){
      return Err(CluEError::InvalidTOMLValue(
            PATH_REPLICATE_UNIT_CELL.to_string(),
            "a non-empty array".to_string(), "an empty array".to_string()));
    }
    if !are_all_same_type(&array){
      return Err(CluEError::InvalidTOMLValue(
            PATH_REPLICATE_UNIT_CELL.to_string(),
            "an array whose elements have the same type".to_string(),
            "an array of mixed types".to_string()));
    }
    match array[0]{
      Value::Integer(_) => {
        // The number of extra cells per dimension is used as an i32 when
        // the cell offsets are built (`build_cell_shifts()`), so it must be
        // in 0..=i32::MAX.
        let expected = "true, false, or [n1, n2, n3] with integers \
0 <= n <= 2147483647";
        if array.len() != 3{
          return Err(CluEError::InvalidTOMLValue(
                PATH_REPLICATE_UNIT_CELL.to_string(), expected.to_string(),
                format!("an array of length {}", array.len())));
        }
        let mut nc = [0_usize;3];
        for (ii,v) in array.iter().enumerate(){
          let Some(n) = v.as_integer()
            .and_then(|n| i32::try_from(n).ok())
            .and_then(|n| usize::try_from(n).ok())
          else{
            return Err(CluEError::InvalidTOMLValue(
                  format!("{}[{}]",PATH_REPLICATE_UNIT_CELL,ii),
                  "an integer 0 <= n <= 2147483647".to_string(),
                  v.to_string()));
          };
          nc[ii] = n;
        }

        Ok(Self::Specified(nc))
      },
      _ => Err(CluEError::InvalidTOMLValue(
            PATH_REPLICATE_UNIT_CELL.to_string(),
            "true, false, or [n1, n2, n3]".to_string(),
            format!("an array of {}", array[0].type_str()))),
    }
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `ClusterMethod` list different cluster simulation methods.
#[derive(Debug,Clone,PartialEq)]
pub enum ClusterMethod{
  //AnalyticRestricted2CCE,
  CCE,
  GCCE,
  APPA,
  LCE,
}
impl ClusterMethod{
  pub fn from(method_str: &str) -> Result<Self,CluEError>{
    match method_str.to_lowercase().as_str(){
      //"r2cce" => Ok(Self::AnalyticRestricted2CCE),
      "cce" => Ok(Self::CCE),
      "gcce" => Ok(Self::GCCE),
      "appa" => Ok(Self::APPA),
      "lce" => Ok(Self::LCE),
      _ => Err(CluEError::CannotParseClusterMethod(method_str.to_string())),
    }
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[derive(Debug,Clone,PartialEq)]
pub enum PartitionTableConfig{
  CSV(String),
  IndexBlockList(Vec::<(usize,usize)>),
}
impl PartitionTableConfig{
  pub fn from_toml_value(value: toml::Value) -> Result<Self,CluEError> 
  {
    match value{
      Value::Array(array) => Self::from_toml_array(array),
      Value::String(s) => Ok(Self::CSV(s.to_string())),
      other => Err(CluEError::InvalidTOMLValue(PATH_PARTITION_TABLE.to_string(),
            "a csv file name or an array [index0, block0, index1, block1, ...] \
of integers".to_string(), other.type_str().to_string())),
    }
  }
  //----------------------------------------------------------------------------
  pub fn from_toml_array(array: Vec::<toml::Value>) -> Result<Self,CluEError>
  {

    if array.is_empty(){
      return Err(CluEError::InvalidTOMLValue(PATH_PARTITION_TABLE.to_string(),
            "a non-empty array".to_string(), "an empty array".to_string()));
    }
    if !are_all_same_type(&array){
      return Err(CluEError::InvalidTOMLValue(PATH_PARTITION_TABLE.to_string(),
            "an array whose elements have the same type".to_string(),
            "an array of mixed types".to_string()));
    }
    match array[0]{
      Value::Integer(_) => {
        if !array.len().is_multiple_of(2){
          return Err(CluEError::InvalidTOMLValue(
                PATH_PARTITION_TABLE.to_string(),
                "a csv file name or an array [index0, block0, index1, block1, ...] \
of integers".to_string(),
                format!("an array of length {}", array.len())));
        }
        let mut p_table = Vec::<(usize,usize)>::with_capacity(array.len()/2);
        for ii in 0..array.len()/2{
          let (Some(idx),Some(blk)) = (array[2*ii].as_integer(),
              array[2*ii + 1].as_integer()) else{
            return Err(CluEError::InvalidTOMLValue(
                  PATH_PARTITION_TABLE.to_string(),
                  "a csv file name or an array [index0, block0, index1, block1, ...] \
of integers".to_string(),
                  format!("the pair [{}, {}]", array[2*ii], array[2*ii + 1])));
          };
          // Serial numbers and blocks are checked further in
          // `get_partition_pretable()`, which also reads the csv form.
          let (Ok(idx),Ok(blk)) = (usize::try_from(idx),usize::try_from(blk))
          else{
            return Err(CluEError::InvalidTOMLValue(
                  format!("{}[{}..={}]", PATH_PARTITION_TABLE, 2*ii, 
                    2*ii + 1),
                  "a pair [index, block] of non-negative integers".to_string(),
                  format!("[{}, {}]", idx, blk)));
          };
          p_table.push((idx,blk));
        }

        Ok(Self::IndexBlockList(p_table))
      },
      _ => Err(CluEError::InvalidTOMLValue(PATH_PARTITION_TABLE.to_string(),
            "a csv file name or an array [index0, block0, index1, block1, ...] \
of integers".to_string(),
            format!("an array of {}", array[0].type_str()))),
    }
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>



//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `OrientationAveraging` lists the different orientation averaging options.
#[derive(Debug,Clone,PartialEq,Serialize,Deserialize)]
pub enum OrientationAveraging{
  Grid(IntegrationGrid),
  Lebedev(usize),
  Random(usize),
  // TODO: Direction(VectorSpecifier),
}
impl FromTOMLString for OrientationAveraging{
  fn from_toml_string(toml_str: &str) -> Result<Self,CluEError>{
    let decoded: Result<OrientationAveraging,_> = toml::from_str(toml_str);
    match decoded {
      Ok(out) => Ok(out),
      Err(err) => Err(CluEError::CannotReadTOML( format!("{}",err) )),
    }   
  }
}
impl fmt::Display for OrientationAveraging{
   fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
     let toml = toml::to_string(self).unwrap();
     write!(f,"{}",toml)
   }
}
impl OrientationAveraging{
  pub fn from_orientations_toml(ori_toml: OrientationsTOML) 
    -> Result<Self,CluEError>
  {
    let Some(grid) = ori_toml.grid else{
      return Err(CluEError::NoOrientationGrid);
    };

    if grid == KEY_ORI_LEBEDEV{

      let Some(n_ori) = ori_toml.number else{
        return Err(CluEError::MissingTOMLKey(
              "orientations.number".to_string(),
              format!("orientations.grid = \"{}\"", grid)));
      };
      Ok(OrientationAveraging::Lebedev(n_ori))

    } else if grid == KEY_ORI_RANDOM{

      let Some(n_ori) = ori_toml.number else{
        return Err(CluEError::MissingTOMLKey(
              "orientations.number".to_string(),
              format!("orientations.grid = \"{}\"", grid)));
      };
      Ok(OrientationAveraging::Random(n_ori))

    } else if grid == KEY_ORI_FILE{
      
      let Some(filename) = &ori_toml.file else{
        return Err(CluEError::MissingTOMLKey(
              "orientations.file".to_string(),
              format!("orientations.grid = \"{}\"", grid)));
      };
      let int_grid = IntegrationGrid::read_from_csv(filename)?;
      Ok(OrientationAveraging::Grid(int_grid))

    } else if grid == KEY_ORI_VECTOR{
      let Some(v) = ori_toml.vector else{
        return Err(CluEError::MissingTOMLKey(
              "orientations.vector".to_string(),
              format!("orientations.grid = \"{}\"", grid)));
      };
      if v.len() != 3{
        return Err(CluEError::InvalidTOMLValue(
              "orientations.vector".to_string(),
              "an array [x, y, z] of three floats".to_string(),
              format!("an array of length {}", v.len())));
      }
      Ok(OrientationAveraging::Grid(IntegrationGrid{
          dim: 3,
          points: v,
          weights: vec![1.0],
      }))


    } else if grid == KEY_ORI_CIRCLE{
      let Some(v) = ori_toml.vector else{
        return Err(CluEError::MissingTOMLKey(
              "orientations.vector".to_string(),
              format!("orientations.grid = \"{}\"", grid)));
      };
      if v.len() != 3{
        return Err(CluEError::InvalidTOMLValue(
              "orientations.vector".to_string(),
              "an array [x, y, z] of three floats".to_string(),
              format!("an array of length {}", v.len())));
      }
      let Some(n_ori) = ori_toml.number else{
        return Err(CluEError::MissingTOMLKey(
              "orientations.number".to_string(),
              format!("orientations.grid = \"{}\"", grid)));
      };
      Ok(OrientationAveraging::Grid(
          IntegrationGrid::circle_3d(&Vector3D::from([v[0],v[1],v[2]]), n_ori)
      ))
    } else if grid == KEY_ORI_VECTORGRID{
      let Some(v_grid) = ori_toml.vector_grid else{
        return Err(CluEError::MissingTOMLKey(
              "orientations.vector_grid".to_string(),
              format!("orientations.grid = \"{}\"", grid)));
      };
      let mut points = Vec::<f64>::with_capacity(3*v_grid.len());
      let mut weights = Vec::<f64>::with_capacity(v_grid.len());
      for v in v_grid.iter(){
        if v.len() != 4{
          return Err(CluEError::InvalidTOMLValue(
                "orientations.vector_grid".to_string(),
                "rows [x, y, z, weight] of four floats".to_string(),
                format!("a row of length {}", v.len())));
        }
        points.push(v[0]);
        points.push(v[1]);
        points.push(v[2]);
        weights.push(v[3]);
      }

      Ok(OrientationAveraging::Grid(IntegrationGrid{
          dim: 3,
          points,
          weights,
      }))

    } else{
      Err(CluEError::CannotParseOrientations(grid.to_string()))
    }
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
impl Config{
  //----------------------------------------------------------------------------
  /// This method modifies a `Config` from a `ConfigTOML`.
  /// For field that is `Some` in the `ConfigTOML`, 
  /// the corresponding field in the `Config` will be overwriten,
  /// but the `None`-valued fields in the `ConfigTOML` will not alter the
  /// `Config`.
  pub fn set_from_config_toml(&mut self, config_toml: ConfigTOML) 
    -> Result<(),CluEError>
  {
    // Get units. 
    let units = config_toml.units.unwrap_or_default();
    let unit_of_distance = match &units.distance{
      Some(u) => distance_unit_to_meters(u)?,
      None => return Err(CluEError::NoUnitOfDistance),
    }; 
    let unit_of_energy = match &units.energy {
      Some(u) => energy_unit_to_hertz(u)?,
      None => return Err(CluEError::NoUnitOfEnergy),
    }; 
    let unit_of_magnetic_field = match &units.magnetic_field{
      Some(u) => magnetic_field_unit_to_tesla(u)?,
      None => return Err(CluEError::NoUnitOfMagneticField),
    }; 
    let unit_of_time = match &units.time {
      Some(u) => time_unit_to_seconds(u)?,
      None => return Err(CluEError::NoUnitOfTime),
    };
    self.unit_of_time_to_seconds = Some(unit_of_time);

    // [structure]
    if let Some(structure) = config_toml.structure{
      self.set_from_structure_toml(structure, unit_of_distance)?;
    }

    // [central_spin]
    if let Some(central_spin) = config_toml.central_spin{
      self.set_from_central_spin_toml(central_spin, unit_of_distance,
          unit_of_energy)?;
    }

    // [[groups]]
    if let Some(groups) = config_toml.groups{
      for value in groups.iter(){
        let Some(group) = value.as_table() else{
          return Err(CluEError::InvalidTOMLValue("groups".to_string(),
                "an array of tables ([[groups]])".to_string(),
                format!("an array containing a {}", value.type_str())));
        };
        set_particle_configs_from_toml_table(&mut self.particles,
            group.clone(),unit_of_distance,unit_of_energy)?;
      }
      // A group without require or forbid selects no atoms, so its
      // settings would be ignored without notice.
      for particle_config in self.particles.iter(){
        if particle_config.filter.is_none(){
          return Err(CluEError::GroupHasNoSelection(
                particle_config.label.to_string()));
        }
      }
    }

    // [conditions]
    if let Some(conditions) = config_toml.conditions{
      if let Some(bz) = conditions.magnetic_field{
        let mag_field = Vector3D::from([0.0,0.0,bz*unit_of_magnetic_field]);
        self.magnetic_field = Some(mag_field);
      }
      if let Some(frequency) = conditions.rotating_frame_frequency{
        self.rotating_frame_frequency = Some(frequency*unit_of_energy);
      }
      if conditions.temperature.is_some(){
        self.temperature = conditions.temperature;
      }
    }

    // [orientations]
    if let Some(ori_toml) = config_toml.orientations{
      if ori_toml.weight_tolerance.is_some(){
        self.orientation_weight_tolerance = ori_toml.weight_tolerance;
      }
      self.orientation_grid 
          = Some(OrientationAveraging::from_orientations_toml(ori_toml)?); 
    }

    // [pulse_sequence]
    if let Some(pulse_sequence) = config_toml.pulse_sequence{
      self.set_from_pulse_sequence_toml(pulse_sequence, unit_of_time)?;
    }

    // [cluster_expansion]
    if let Some(cluster_expansion) = config_toml.cluster_expansion{
      self.set_from_cluster_expansion_toml(cluster_expansion, 
          unit_of_distance, unit_of_energy)?;
    }

    // [run]
    if let Some(run) = config_toml.run{
      if run.rng_seed.is_some(){
        self.rng_seed = run.rng_seed;
      }
      if run.number_runs.is_some(){
        self.number_runs = run.number_runs;
      }
      if let Some(b) = run.parallel{
        self.run_in_parallel = Some(b);
      }
      if run.cluster_batch_size.is_some(){
        self.cluster_batch_size = run.cluster_batch_size;
      }
    }

    // [output]
    if let Some(output) = config_toml.output{
      self.set_from_output_toml(output);
    }

    Ok(())
  }
  //----------------------------------------------------------------------------
  // This function sets the fields read from the [structure] table.
  fn set_from_structure_toml(&mut self, structure: StructureTOML,
      unit_of_distance: f64) -> Result<(),CluEError>
  {
    if let Some(file) = structure.file{
      self.structure_files = Some(StructureFileSpec::from_toml(file)?);
    }

    if structure.pdb_model_index.is_some(){
      self.pdb_model_index = structure.pdb_model_index;
    }

    if let Some(residue_numbers) = structure.residue_numbers{
      self.residue_numbering 
        = Some(ResidueNumbering::from_toml_str(&residue_numbers)?);
    }

    if let Some(serials) = structure.serials{
      self.serial_numbering = Some(SerialNumbering::from_toml_str(&serials)?);
    }

    if let Some(radius) = structure.radius{
      self.radius = Some(radius*unit_of_distance);
    }

    if let Some(pbc) = structure.replicate_unit_cell{
      self.replicate_unit_cell = Some(ReplicateUnitCell::from_toml_value(pbc)?);
    }

    if let Some(clash_distance) = structure.clash_distance{
      self.clash_distance = Some(clash_distance*unit_of_distance);
    }

    if let Some(clash_distance_pbc) = structure.clash_distance_pbc{
      self.clash_distance_pbc = Some(clash_distance_pbc*unit_of_distance);
    }

    if let Some(infer_bonds) = structure.infer_bonds{
      self.infer_bonds = Some(InferBondsSetting::from_toml_value(infer_bonds,
            unit_of_distance)?);
    }

    Ok(())
  }
  //----------------------------------------------------------------------------
  // This function sets the fields read from the [central_spin] table.
  fn set_from_central_spin_toml(&mut self, 
      mut central_spin: CentralSpinTOML,
      unit_of_distance: f64, unit_of_energy: f64) -> Result<(),CluEError>
  {
    if let Some(frame) = central_spin.frame{
      match frame.as_str(){
        KEY_CENTRAL_SPIN_FRAME_EIGEN 
            => self.central_spin_frame = Some(CentralSpinFrame::Eigen),
        KEY_CENTRAL_SPIN_FRAME_ZEEMAN 
            => self.central_spin_frame = Some(CentralSpinFrame::Zeeman),
        _ => return Err(CluEError::InvalidDetectionFrame(frame.to_string())),
      }
    }
    if let Some(toml_value) = central_spin.g_matrix{
      self.central_spin_g_matrix 
        = Some(TensorSpecifier::from_toml_value(toml_value,1.0,
              "central_spin.g_matrix")?);
    }
    
    if let Some(toml_value) = central_spin.zerofield{
      self.central_spin_zerofield_coupling 
        = Some(TensorSpecifier::from_toml_value(toml_value,unit_of_energy,
              "central_spin.zerofield")?);
    }
    
    if let Some(spin_id) = &central_spin.identity{                          
      self.central_spin_identity =  Some(Isotope::from(spin_id)?);
    }
    if let Some(spin_mult) = central_spin.multiplicity{
      self.central_spin_multiplicity = Some(spin_mult);
    }

    if let Some(toml_value) = central_spin.position{
      self.central_spin_position 
        = Some(CentralSpinCoordinates::from_toml_value(
              toml_value,unit_of_distance)? );
    }

    if central_spin.weight_tolerance.is_some(){
      self.central_spin_weight_tolerance = central_spin.weight_tolerance;
    }

    if central_spin.transition.is_some(){
      mem::swap(
          &mut self.central_spin_transition, 
          &mut central_spin.transition);
    }
    if let Some(det_op) = central_spin.detection_operator{
      match det_op{
        toml::Value::Array(array) => {

          if let toml::Value::Integer(_) = array[0]{
            if array.len() != 2{
              return Err(CluEError::InvalidTOMLValue(
                    "central_spin.detection_operator".to_string(),
                    "a transition [i, j] of two integers".to_string(),
                    format!("an array of length {}", array.len())));
            }
            let transition = vec_usize_from_toml_array(array)?;
            self.detection_operator = Some(
                DetectionOp::Transition(transition[0],transition[1]));
          }
          else{    
            let op = cxmat_from_toml_array(array.clone())?;
            self.detection_operator = Some(DetectionOp::Matrix(op));
          }
        },
        toml::Value::String(s) => {
          let sop = SpinOp::from_str(&s)?;
          self.detection_operator = Some(DetectionOp::S(sop));
        },
        other => return Err(CluEError::InvalidTOMLValue(
              "central_spin.detection_operator".to_string(),
              "a transition [i, j], a matrix, or a spin operator name"
              .to_string(), other.type_str().to_string())),
      }
    }
    if let Some(rho) = central_spin.density_matrix{
      match rho{
        toml::Value::Array(array) => {
          let op = cxmat_from_toml_array(array.clone())?;
          self.central_spin_population
            = Some(CentralSpinPopulation::Matrix(op));
        },
        toml::Value::String(s) => {
          if s == KEY_DENSITY_MATRIX_THERMAL{
             self.central_spin_population
               = Some(CentralSpinPopulation::Thermal);
          }else{
            let sop = SpinOp::from_str(&s)?;
            self.central_spin_population = Some(CentralSpinPopulation::S(sop));
          }
        },
        other => return Err(CluEError::InvalidTOMLValue(
              "central_spin.density_matrix".to_string(),
              format!("a matrix, \"{}\", or a spin operator name",
                KEY_DENSITY_MATRIX_THERMAL), other.type_str().to_string())),
      }
    }

    if let Some(rows) = &central_spin.coherence_transfer_pathways{
      self.coherence_transfer_pathways 
        = Some(pathway_rows_from_toml_value(rows)?);
    }

    if central_spin.drop_unpolarized_density_matrix.is_some(){
      self.drop_unpolarized_density_matrix 
        = central_spin.drop_unpolarized_density_matrix;
    }

    // The rank limit also applies to the bath spins
    // (`build_spin_hamiltonian()`, `ClusterSpinOperators::new()`).
    if central_spin.max_spherical_tensor_rank.is_some(){
      self.max_spherical_tensor_rank = central_spin.max_spherical_tensor_rank;
    }

    Ok(())
  }
  //----------------------------------------------------------------------------
  // This function sets the fields read from the [pulse_sequence] table.
  // `unit_of_time` converts the input time unit to seconds.
  fn set_from_pulse_sequence_toml(&mut self, 
      mut pulse_sequence: PulseSequenceTOML, unit_of_time: f64) 
    -> Result<(),CluEError>
  {
    if let Some(pulse_seq) = &pulse_sequence.sequence{
      self.pulse_sequence = Some(PulseSequence::from_toml_value(pulse_seq)?);
    }

    if let Some(number_timepoints) = &mut pulse_sequence.number_timepoints{
      mem::swap(&mut self.number_timepoints, number_timepoints);
    }
    if let Some(number_timepoints2) = &mut pulse_sequence.number_timepoints2{
      mem::swap(&mut self.number_timepoints2, number_timepoints2);
    }

    if let Some(tau_increments) = &mut pulse_sequence.tau_increments{ 
      for t in tau_increments.iter_mut(){
        *t *= unit_of_time;
      }
      mem::swap(&mut self.tau_increments, tau_increments);
    }
    if let Some(tau2_increments) = &mut pulse_sequence.tau2_increments{ 
      for t in tau2_increments.iter_mut(){
        *t *= unit_of_time;
      }
      mem::swap(&mut self.tau2_increments, tau2_increments);
    }

    Ok(())
  }
  //----------------------------------------------------------------------------
  // This function sets the fields read from the [cluster_expansion] table
  // and its subtables.
  fn set_from_cluster_expansion_toml(&mut self, 
      cluster_expansion: ClusterExpansionTOML,
      unit_of_distance: f64, unit_of_energy: f64) -> Result<(),CluEError>
  {
    if let Some(method_str) = &cluster_expansion.method{
      let cluster_method = ClusterMethod::from(method_str)?;
      self.cluster_method = Some(cluster_method);
    }

    if cluster_expansion.max_cluster_size.is_some(){
      self.max_cluster_size = cluster_expansion.max_cluster_size;
    }

    if cluster_expansion.ensemble.is_some(){
      self.ensemble_cce = cluster_expansion.ensemble;
    }

    if cluster_expansion.mean_fields.is_some(){
      self.mean_fields = cluster_expansion.mean_fields;
    }

    if let Some(clustering) = cluster_expansion.clustering{
      self.set_from_clustering_toml(clustering, unit_of_distance, 
          unit_of_energy)?;
    }

    Ok(())
  }
  //----------------------------------------------------------------------------
  // This function sets the fields read from the 
  // [cluster_expansion.clustering] table and its pair_cutoffs table.
  fn set_from_clustering_toml(&mut self, clustering: ClusteringTOML,
      unit_of_distance: f64, unit_of_energy: f64) -> Result<(),CluEError>
  {
    // A path ending in .toml or .txt is a cluster file; anything else is a
    // directory with one cluster file per orientation.
    if let Some(clu_src) = clustering.file{
      if clu_src.ends_with(".toml") || clu_src.ends_with(".txt"){
        self.cluster_source = Some(ClusterSource::File(clu_src.to_string()));
      }else {
        self.cluster_source 
          = Some(ClusterSource::OrientationsDir(clu_src.to_string()));
      }
    }

    if clustering.max_spins.is_some(){
      self.max_spins = clustering.max_spins;
    }

    if clustering.partitioning 
        == Some(KEY_PARTITION_PARTICLE.to_string())
    {
      self.partitioning = Some(PartitioningMethod::Particles);

    }
    else if clustering.partitioning 
        == Some(KEY_PARTITION_ROTORS.to_string())
    {
      self.partitioning 
          = Some(PartitioningMethod::ExchangeGroupsAndParticles);

    }
    else if clustering.partitioning
        == Some(OLD_PARTITION_EX_GROUPS.to_string())
    {
      return Err(CluEError::RenamedPartitioningMethod(
            OLD_PARTITION_EX_GROUPS.to_string(),
            KEY_PARTITION_ROTORS.to_string()));
    }
    else if clustering.partitioning
        == Some(KEY_PARTITION_KMEANS.to_string())
    { 
      let Some(kmeans_size) = clustering.kmeans_size else{
        return Err(CluEError::NoKMeansSize);
      };
      if kmeans_size < 1{
        return Err(CluEError::InvalidKMeansSize);
      }    
      self.partitioning 
          = Some(PartitioningMethod::KMeans(kmeans_size));
    
    }
    else if clustering.partitioning 
        == Some(KEY_PARTITION_RESTRICTED_KMEANS.to_string())
    {
      let Some(kmeans_size) = clustering.kmeans_size else{
        return Err(CluEError::NoKMeansSize);
      };
      if kmeans_size < 1{
        return Err(CluEError::InvalidKMeansSize);
      }    
      self.partitioning 
          = Some(PartitioningMethod::RestrictedKMeans(kmeans_size));
    }
    else if let Some(s) = clustering.partitioning
    {
      return Err(CluEError::CannotParsePartitioningMethod(s.to_string()));
    }

    if let Some(kmeans_iter_cap) = clustering.kmeans_iter_cap{
      if kmeans_iter_cap < 1{
        return Err(CluEError::InvalidKMeansIterCap);
      }
      self.kmeans_iter_cap = Some(kmeans_iter_cap);
    }

    if let Some(p_table) = clustering.partition_table{
      self.partition_table 
          = Some(PartitionTableConfig::from_toml_value(p_table)?); 
    }

    if clustering.connect_rotors.is_some(){
      self.connect_exchange_groups = clustering.connect_rotors;
    }

    if let Some(local) = clustering.local{
      self.local_clustering 
          = Some(LocalClusteringSetting::from_toml_value(local)?);
    }

    if let Some(pair_cutoffs) = &clustering.pair_cutoffs{
      if let Some(&cutoff) = pair_cutoffs.get(KEY_CUTOFF_COUPLING){ 
        self.neighbor_cutoff_coupling_xx_yy = Some(cutoff*unit_of_energy);
      }
      if let Some(&cutoff) = pair_cutoffs.get(KEY_CUTOFF_DELTA_HF){ 
        self.neighbor_cutoff_delta_hyperfine_zz = Some(cutoff*unit_of_energy);
      }
      if let Some(&cutoff) = pair_cutoffs.get(KEY_CUTOFF_DIPOLE_PERP){ 
        self.neighbor_cutoff_point_dipole_perpendicular 
            = Some(cutoff*unit_of_energy);
      }
      if let Some(&cutoff) = pair_cutoffs.get(KEY_CUTOFF_DISTANCE){ 
        self.neighbor_cutoff_distance = Some(cutoff*unit_of_distance);
      }
      if let Some(&cutoff) = pair_cutoffs.get(KEY_CUTOFF_HAHN_MOD_DEPTH){ 
        self.neighbor_cutoff_3_spin_hahn_mod_depth = Some(cutoff)
      }
      if let Some(&cutoff) = pair_cutoffs.get(KEY_CUTOFF_HAHN_TAYLOR_4){ 
        // The expected unit of neighbor_cutoff_3_spin_hahn_taylor_4 is
        // (rad/s)^4, while the input unit is in unit_of_energy^4.

        // Define the converion unit_of_energy -> (rad/s).
        let u = unit_of_energy*HZ_TO_RAD_PER_S;

        // Define the converion unit_of_energy^4 -> (rad/s)^4.
        let u4 = u*u*u*u;

        self.neighbor_cutoff_3_spin_hahn_taylor_4 = Some(cutoff*u4)
      }
      if let Some(&cutoff) = pair_cutoffs.get(KEY_CUTOFF_DELTA_ZEEMAN){ 
        self.neighbor_cutoff_delta_zeeman = Some(cutoff)
      }
    }

    Ok(())
  }
  //----------------------------------------------------------------------------
  // This function sets the fields read from the [output] table.
  fn set_from_output_toml(&mut self, mut output: OutputTOML){
    if output.directory.is_some(){
      mem::swap(&mut self.output_directory, &mut output.directory);
    }

    let switches = [
      (output.auxiliary_signals, &mut self.write_auxiliary_signals),
      (output.bath, &mut self.write_bath),
      (output.bath_spins, &mut self.write_bath_spins_pdb),
      (output.cluster_signals, &mut self.write_cluster_signals),
      (output.clusters, &mut self.write_clusters),
      (output.central_spin, &mut self.write_central_spin),
      (output.rotors, &mut self.write_exchange_groups),
      (output.methyl_partitions, &mut self.write_methyl_partitions),
      (output.orientation_grid, &mut self.write_orientation_grid),
      (output.orientation_signals, &mut self.write_orientation_signals),
      (output.partition_table, &mut self.write_partition_table),
      (output.primary_cell, &mut self.write_primary_cell_pdb),
      (output.sans_spin_signals, &mut self.write_sans_spin_signals),
      (output.tensors, &mut self.write_tensors),
    ];
    for (value, field) in switches{
      if value.is_some(){
        *field = value;
      }
    }
  }
  //----------------------------------------------------------------------------

  /// This function takes the parsed command line input and develops the main
  /// configuration data structure.
  pub fn read_input(input: CommandLineInput) -> Result<Self,CluEError>{
    let Some(filename) = &input.config_file else{
      return Err(CluEError::NoInputFile);
    };

    Self::from_toml_file(filename)
  }
  //----------------------------------------------------------------------------
  // This functions sets properties for particles outside the primary cell.
  fn set_extracell_particles(&mut self){
    
    let mut n_extra = 0; 
    let mut n_primary = 0; 
    for particle_config in self.particles.iter(){
      match particle_config.cell_type{
      CellType::AllCells => {
        n_extra += 1;
        n_primary += 1;
      },
      CellType::PrimaryCell | CellType::Asymmetric => n_primary += 1,
      CellType::Extracells => n_extra += 1,
      }
    }

    let mut particles = Vec::<ParticleConfig>::with_capacity(n_primary);
    self.extracell_particles = Vec::<ParticleConfig>::with_capacity(n_extra);

    for particle_config in self.particles.iter(){
      match particle_config.cell_type{
      CellType::AllCells => {
        self.extracell_particles.push(particle_config.clone());
        particles.push(particle_config.clone());
      },
      CellType::PrimaryCell | CellType::Asymmetric 
        => particles.push(particle_config.clone()),
      CellType::Extracells 
        => self.extracell_particles.push(particle_config.clone()),
      }
    }

    self.particles = particles;

  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

#[cfg(test)]
mod tests{
  use super::*;
  use crate::elements::Element;
  use crate::structure::particle_filter::SecondaryParticleFilter;
  use crate::config::particle_config::ParticleProperties;

  //----------------------------------------------------------------------------
  // Outputs with another scale of the signals, or another initial state, are
  // not resumed: the fingerprint names the scale of gCCE signals, and of CCE
  // signals with a temperature, and contains the state.
  #[test]
  fn test_fingerprint_of_the_signal_convention(){
    let fingerprint = |lines: &str|{
      let mut config = Config::from_toml_string(lines).unwrap();
      config.set_defaults().unwrap();
      config.physics_fingerprint()
    };
    for (method, temperature, marker) in [
      ("cce", "conditions.temperature = 50", 
       Some("multiplied by the zero-delay amplitude")),
      ("cce", "", None), ("appa", "", None), ("lce", "", None), 
      ("gcce", "", Some("raw (not divided by the first point)"))]
    {
      let text = fingerprint(&format!("cluster_expansion.method = \"{}\"\n{}",
            method, temperature));
      let found = text.lines().filter_map(
          |line| line.strip_prefix("signal_convention: "))
        .collect::<Vec::<&str>>();
      assert_eq!(found, marker.into_iter().collect::<Vec::<&str>>());
    }

    let drop_unpolarized = |value: &str| fingerprint(&format!(
          "central_spin.drop_unpolarized_density_matrix = {}", value));
    assert_eq!(fingerprint(""), drop_unpolarized("true"));
    assert_ne!(fingerprint(""), drop_unpolarized("false"));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_config_from_toml(){
  
    let config = Config::from_toml_string(r##"
      structure.clash_distance = 0.1
      structure.clash_distance_pbc = 0.1
      run.cluster_batch_size = 20000
      cluster_expansion.clustering.connect_rotors = true
      cluster_expansion.method = "cce"
      cluster_expansion.clustering.file = "clusters_file.toml"
      structure.file = "../../assets/TEMPO_wat_gly_70A.pdb"
      conditions.magnetic_field = 1.2 # T
      cluster_expansion.max_cluster_size = 4
      cluster_expansion.clustering.max_spins = 8
      run.number_runs = 2
      structure.replicate_unit_cell = false    
      cluster_expansion.clustering.partitioning = "rotors"
      cluster_expansion.clustering.partition_table = [
        1,1,
        2,1,
        3,2,
        4,2,
      ]
      structure.radius = 80 # Å
      run.rng_seed = 42
      conditions.temperature = 20

      pulse_sequence.sequence = "cp-1"
      pulse_sequence.tau_increments = [1e-3,5e-1] # μs
      pulse_sequence.number_timepoints = [40,60]


      [cluster_expansion.clustering.pair_cutoffs]
        coupling_xx_yy = 1e-3 # MHz
        delta_hyperfine_zz = 1e-2 # MHz
        point_dipole_perpendicular = 1e-4 # MHz
        distance = 10 # Å
        hahn_mod_depth = 1e-10 # unitless
        hahn_taylor_4 = 6.416238909177711e-37 # MHz^4

      [orientations]
        grid = "lebedev"
        number = 170

      [central_spin]
      #position = [28,29] # centroid over serials
      position = [1.0, 2.0, 3.0]
      g_matrix.values = [2.0097, 2.0064, 2.0025]
      g_matrix.axes.x = {from = "tempo_c1", to = "tempo_c19"}
      g_matrix.axes.y = [-1.1500, -0.4700, 0.7100]

      [output]
      directory = "save_directory"
      auxiliary_signals = true
      bath = true
      bath_spins = true
      cluster_signals = true
      clusters = true
      rotors = true
      methyl_partitions = true
      orientation_signals = true
      sans_spin_signals = true
      tensors = false

      [[groups]]
      name = "tempo_c1"
      require = {elements = ["C"], serials = [1]}

      [[groups]]
      name = "tempo_c19"
      require = {elements = ["C"], serials = [19]}

      [[groups]]
      name = "tempo_n"
      require = {elements = ["N"]}

      [groups.14N]
      hyperfine.values = [20.0,20.0,100.0] # MHz
      hyperfine.axes.x = {to_bonded_to = "tempo_o" }
      hyperfine.axes.y = { from_bonded_to="tempo_c1", to_bonded_to="tempo_c19"}

      electric_quadrupole.values = [-0.28, -1.47, 1.75] # MHz
      electric_quadrupole.axes.x = {to_bonded_to = "tempo_o" }
      electric_quadrupole.axes.y = {from_bonded_to="tempo_c1", to_bonded_to="tempo_c19"}

      [[groups]]
        name = "tempo_o"
        require = {elements = ["O"]}

      [[groups]]
        name = "tempo_h"
        require = {elements = ["H"]}
        1H.c3_tunnel_splitting = 0.120 # MHz

      [[groups]]
        name = "glycerol_oh"
        drop_probability = 0.5
        [groups.require]
          elements = ["H"]
          residues = ["GLY"]
          bonded_to.elements = ["O"]

      [[groups]]
        name = "glycerol_ch"
        
        cosubstitute = "same_molecule"

        isotopes = {1H = 0.5, 2H = 0.5}

        [groups.require]
          elements = ["H"]
          residues = ["GLY"]
          bonded_to.elements = ["C"]

    "##).unwrap();

    assert_eq!(config.replicate_unit_cell, Some(ReplicateUnitCell::No));
    let clash_distance = config.clash_distance.unwrap();
    assert!( (clash_distance - 0.1e-10).abs()/(0.1e-10) < 1e-12 );
    let clash_distance_pbc = config.clash_distance_pbc.unwrap();
    assert!( (clash_distance_pbc - 0.1e-10).abs()/(0.1e-10) < 1e-12 );
    assert_eq!(config.cluster_batch_size,Some(20000));
    assert_eq!(config.cluster_method,Some(ClusterMethod::CCE));

    let g_matrix = match config.central_spin_g_matrix.unwrap(){
      TensorSpecifier::Eig(eig_specifier) => eig_specifier.clone(),
      _ => panic!("Expected TensorSpecifier::Eig(eig_specifier)."),
    };

    assert_eq!(g_matrix.values,
        Some([2.0097, 2.0064, 2.0025] ) );
    assert_eq!(g_matrix.z_axis, None);
    assert_eq!(g_matrix.y_axis,
        Some(VectorSpecifier::Vector(
            Vector3D::from([-1.1500, -0.4700, 0.7100]) ) ) );
    assert_eq!(g_matrix.x_axis,
        Some(VectorSpecifier::Diff(
            SecondaryParticleFilter::Filter, "tempo_c1".to_string(),
            SecondaryParticleFilter::Filter, "tempo_c19".to_string(),
            )));

    assert_eq!(config.central_spin_identity, Some(Isotope::Electron));
    assert_eq!(config.central_spin_multiplicity, Some(2));
    //assert_eq!(config.central_spin_position,
    //    Some(CentralSpinCoordinates::CentroidOverSerials(vec![28,29])));
    assert_eq!(config.central_spin_position,
        Some(CentralSpinCoordinates::XYZ(Vector3D { 
            elements: [1.0*ANGSTROM, 2.0*ANGSTROM, 3.0*ANGSTROM] }))
    );
    assert_eq!(config.structure_files, Some(vec![StructureFileSpec{
          pattern: "../../assets/TEMPO_wat_gly_70A.pdb".to_string(), 
          weight: None}]));
    assert_eq!(config.cluster_source,
         Some(ClusterSource::File("clusters_file.toml".to_string())));
    assert_eq!(config.connect_exchange_groups,Some(true));

    assert_eq!(config.magnetic_field, Some(Vector3D::from([0.0,0.0,1.2])));
    assert_eq!(config.max_cluster_size, Some(4));
    assert_eq!(config.max_spins, Some(8));
    assert_eq!(config.neighbor_cutoff_delta_hyperfine_zz, Some(1e4));
    assert_eq!(config.neighbor_cutoff_coupling_xx_yy, Some(1e3));
    assert_eq!(config.neighbor_cutoff_point_dipole_perpendicular, Some(1e2));
    assert_eq!(config.neighbor_cutoff_3_spin_hahn_mod_depth, Some(1e-10));
    assert_eq!(config.neighbor_cutoff_3_spin_hahn_taylor_4, Some(1e-9));
    assert_eq!(config.number_runs, Some(2));
    assert_eq!(config.number_timepoints, vec![40,60]);
    assert_eq!(config.partitioning, 
        Some(PartitioningMethod::ExchangeGroupsAndParticles));
    assert_eq!(config.partition_table, 
        Some(PartitionTableConfig::IndexBlockList(vec![
        (1,1),(2,1),(3,2),(4,2)])));
    assert_eq!(config.pulse_sequence, Some(PulseSequence::CarrPurcell(1)));
    assert_eq!(config.radius, Some(80.0e-10));
    assert_eq!(config.rng_seed, Some(42));
    assert_eq!(config.output_directory, Some(String::from("save_directory")));
    assert_eq!(config.tau_increments, vec![1e-9,5e-7]);
    assert_eq!(config.write_auxiliary_signals, Some(true));
    assert_eq!(config.write_bath, Some(true));
    assert_eq!(config.write_bath_spins_pdb, Some(true));
    assert_eq!(config.write_cluster_signals, Some(true));
    assert_eq!(config.write_clusters, Some(true));
    assert_eq!(config.write_exchange_groups, Some(true));
    assert_eq!(config.write_methyl_partitions, Some(true));
    assert_eq!(config.write_orientation_signals, Some(true));
    assert_eq!(config.write_sans_spin_signals, Some(true));
    assert_eq!(config.write_tensors, Some(false));
    // The switches that are not set take their defaults.
    assert_eq!(config.write_central_spin, Some(true));
    assert_eq!(config.write_orientation_grid, Some(true));
    assert_eq!(config.write_partition_table, Some(false));
    assert_eq!(config.write_primary_cell_pdb, Some(true));


    let groups = config.particles;
    assert_eq!(groups.len(),7);
    assert_eq!(groups[0].label, "tempo_c1".to_string());
    let filter = groups[0].filter.clone().unwrap();
    assert_eq!(filter.elements, vec![Element::Carbon]);
    assert_eq!(filter.serials, vec![1]);

    assert_eq!(groups[1].label, "tempo_c19".to_string());
    let filter = groups[1].filter.clone().unwrap();
    assert_eq!(filter.elements, vec![Element::Carbon]);
    assert_eq!(filter.serials, vec![19]);

    assert_eq!(groups[2].label, "tempo_n".to_string());
    let filter = groups[2].filter.clone().unwrap();
    assert_eq!(filter.elements, vec![Element::Nitrogen]);
    assert!(filter.serials.is_empty());
    let properties = groups[2].properties.clone().unwrap();
    let nitrogen = &properties
        .isotope_properties[&Isotope::Nitrogen14.to_string()];

    let x = VectorSpecifier::Diff(
        SecondaryParticleFilter::Particle, "self".to_string(),
        SecondaryParticleFilter::Bonded, "tempo_o".to_string());
    let y = VectorSpecifier::Diff(
        SecondaryParticleFilter::Bonded, "tempo_c1".to_string(),
        SecondaryParticleFilter::Bonded, "tempo_c19".to_string());

    assert_eq!(nitrogen.hyperfine_coupling,
        Some(TensorSpecifier::Eig(EigSpecifier{
          values: Some([20.0e6, 20.0e6, 100.0e6]),
          x_axis: Some(x.clone()),    
          y_axis: Some(y.clone()),    
          z_axis: None,    
          spherical_tensor_coefficients: Vec::<CxMat>::new(),
          stevens: false,
        })));

    assert_eq!(nitrogen.electric_quadrupole_coupling,
        Some(TensorSpecifier::Eig(EigSpecifier{
          values: Some([-0.28e6, -1.47e6, 1.75e6]),
          x_axis: Some(x.clone()),    
          y_axis: Some(y.clone()),    
          z_axis: None,    
          spherical_tensor_coefficients: Vec::<CxMat>::new(),
          stevens: false,
        })));

    assert_eq!(groups[3].label, "tempo_o".to_string());
    let filter = groups[3].filter.clone().unwrap();
    assert_eq!(filter.elements, vec![Element::Oxygen]);
    assert!(filter.serials.is_empty());

    assert_eq!(groups[4].label, "tempo_h".to_string());
    let filter = groups[4].filter.clone().unwrap();
    assert_eq!(filter.elements, vec![Element::Hydrogen]);
    assert!(filter.serials.is_empty());
    let properties = groups[4].properties.clone().unwrap();
    let hydrogen = &properties
        .isotope_properties[&Isotope::Hydrogen1.to_string()];
    let ex1 = hydrogen.exchange_coupling.unwrap();
    let ex0 = -80.0e3;
    assert!(2.0*(ex0-ex1).abs()/(ex0+ex1).abs() < 1e-12);

    assert_eq!(groups[5].label, "glycerol_oh".to_string());
    let filter = groups[5].filter.clone().unwrap();
    assert_eq!(filter.elements, vec![Element::Hydrogen]);
    assert_eq!(filter.residues, vec!["GLY".to_string()]);
    assert_eq!(filter.bonded_elements, vec![Element::Oxygen]);
    let properties = groups[5].properties.clone().unwrap();
    assert_eq!(properties.isotopic_distribution.void_probability,
        Some(0.5));

    assert_eq!(groups[6].label, "glycerol_ch".to_string());
    let filter = groups[6].filter.clone().unwrap();
    assert_eq!(filter.elements, vec![Element::Hydrogen]);
    assert_eq!(filter.residues, vec!["GLY".to_string()]);
    assert_eq!(filter.bonded_elements, vec![Element::Carbon]);
    let properties = groups[6].properties.clone().unwrap();
    assert_eq!(properties.cosubstitute,
        Some(crate::config::particle_config::Cosubstitute::SameMolecule));


  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_config_tables_set_their_fields(){
    // Every key of the tables added by the input redesign sets its field,
    // in the units of [units].
    let config = Config::from_toml_string(r##"
        [units]
        distance = "nm"
        energy = "kHz"
        magnetic_field = "mT"
        time = "ns"

        [structure]
        file = "a.pdb"
        pdb_model_index = 2
        radius = 3
        replicate_unit_cell = [1, 2, 1]
        clash_distance = 0.5
        clash_distance_pbc = 0.25

        [central_spin]
        position = [0.0, 0.0, 0.0]
        max_spherical_tensor_rank = 4

        [conditions]
        magnetic_field = 350
        temperature = 80

        [pulse_sequence]
        sequence = "hahn"
        number_timepoints = [10, 20]
        tau_increments = [2, 4]
        number_timepoints2 = [3]
        tau2_increments = [8]

        [cluster_expansion]
        method = "gcce"
        max_cluster_size = 3
        ensemble = true
        mean_fields = false

        [cluster_expansion.clustering]
        file = "previous_run/structure_1/run_1"
        max_spins = 6
        partitioning = "kmeans"
        kmeans_size = 4
        kmeans_iter_cap = 50
        partition_table = [1, 1, 2, 1]
        connect_rotors = true

        [cluster_expansion.clustering.pair_cutoffs]
        distance = 1
        coupling_xx_yy = 5
        delta_zeeman = 1e-3

        [run]
        rng_seed = 7
        number_runs = 3
        parallel = false
        cluster_batch_size = 12

        [output]
        directory = "out"
        auxiliary_signals = true
        bath = false
        bath_spins = false
        cluster_signals = true
        clusters = true
        central_spin = false
        rotors = false
        methyl_partitions = true
        orientation_grid = false
        orientation_signals = false
        partition_table = true
        primary_cell = true
        sans_spin_signals = true
        tensors = true
        "##).unwrap();

    let close = |a: f64, b: f64| (a - b).abs() <= 1e-12*b.abs();

    // [units] and [structure]
    assert_eq!(config.unit_of_time_to_seconds, Some(1e-9));
    assert_eq!(config.structure_files, Some(vec![StructureFileSpec{
          pattern: "a.pdb".to_string(), weight: None}]));
    assert_eq!(config.pdb_model_index, Some(2));
    assert!(close(config.radius.unwrap(), 3e-9));
    assert_eq!(config.replicate_unit_cell, 
        Some(ReplicateUnitCell::Specified([1,2,1])));
    assert!(close(config.clash_distance.unwrap(), 0.5e-9));
    assert!(close(config.clash_distance_pbc.unwrap(), 0.25e-9));

    // [central_spin] and [conditions]
    assert_eq!(config.max_spherical_tensor_rank, Some(4));
    assert!(close(config.magnetic_field.as_ref().unwrap().z(), 0.35));
    assert_eq!(config.temperature, Some(80.0));

    // [pulse_sequence]
    assert_eq!(config.pulse_sequence, Some(PulseSequence::CarrPurcell(1)));
    assert_eq!(config.number_timepoints, vec![10,20]);
    assert!(close(config.tau_increments[1], 4e-9));
    assert_eq!(config.number_timepoints2, vec![3]);
    assert!(close(config.tau2_increments[0], 8e-9));

    // [cluster_expansion]
    assert_eq!(config.cluster_method, Some(ClusterMethod::GCCE));
    assert_eq!(config.max_cluster_size, Some(3));
    assert_eq!(config.ensemble_cce, Some(true));
    assert_eq!(config.mean_fields, Some(false));

    // [cluster_expansion.clustering] and its pair_cutoffs
    assert_eq!(config.cluster_source, Some(ClusterSource::OrientationsDir(
            "previous_run/structure_1/run_1".to_string())));
    assert_eq!(config.max_spins, Some(6));
    assert_eq!(config.partitioning, Some(PartitioningMethod::KMeans(4)));
    assert_eq!(config.kmeans_iter_cap, Some(50));
    assert_eq!(config.partition_table, 
        Some(PartitionTableConfig::IndexBlockList(vec![(1,1),(2,1)])));
    assert_eq!(config.connect_exchange_groups, Some(true));
    assert!(close(config.neighbor_cutoff_distance.unwrap(), 1e-9));
    assert!(close(config.neighbor_cutoff_coupling_xx_yy.unwrap(), 5e3));
    // delta_zeeman is in Hz and not converted.
    assert_eq!(config.neighbor_cutoff_delta_zeeman, Some(1e-3));

    // [run]
    assert_eq!(config.rng_seed, Some(7));
    assert_eq!(config.number_runs, Some(3));
    assert_eq!(config.run_in_parallel, Some(false));
    assert_eq!(config.cluster_batch_size, Some(12));

    // [output]
    assert_eq!(config.output_directory, Some("out".to_string()));
    assert_eq!([config.write_auxiliary_signals, config.write_bath,
        config.write_bath_spins_pdb, config.write_cluster_signals,
        config.write_clusters, config.write_central_spin, 
        config.write_exchange_groups,
        config.write_methyl_partitions, config.write_orientation_grid,
        config.write_orientation_signals, config.write_partition_table,
        config.write_primary_cell_pdb, config.write_sans_spin_signals,
        config.write_tensors], 
      [Some(true), Some(false), Some(false), Some(true), Some(true), 
        Some(false), Some(false), Some(true), Some(false), Some(false), 
        Some(true), Some(true), Some(true), Some(true)]);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_group_cells(){
    // cells puts a group in the primary cell list, the extracell list, 
    // or both (`set_extracell_particles()`).
    let config = Config::from_toml_string(r##"
        [[groups]]
        name = "a"
        require.elements = "H"
        [[groups]]
        name = "p"
        require.elements = "C"
        cells = "primary"
        [[groups]]
        name = "x"
        require.elements = "C"
        cells = "extra"
        [[groups]]
        name = "b"
        require.elements = "N"
        cells = "all"
        "##).unwrap();
    let labels = |p_cfgs: &[ParticleConfig]| p_cfgs.iter()
      .map(|p| p.label.clone()).collect::<Vec::<String>>();
    assert_eq!(labels(&config.particles), vec!["a", "p", "b"]);
    assert_eq!(labels(&config.extracell_particles), vec!["a", "x", "b"]);

    let s = |x: &str| x.to_string();
    let cases = [
      ("cells = \"primary_cell\"", 
       CluEError::CannotParseCellType(s("primary_cell"))),
      ("cells = true", CluEError::InvalidTOMLValue(s("group \"g\": cells"),
          s("a string"), s("boolean"))),
      ("require = 1", CluEError::InvalidTOMLValue(s("group \"g\": require"),
          s("a table"), s("integer"))),
      ("forbid = [\"H\"]", CluEError::InvalidTOMLValue(
          s("group \"g\": forbid"), s("a table"), s("array"))),
    ];
    for (settings, expected) in cases{
      let result = Config::from_toml_string(&format!(
            "[[groups]]\nname = \"g\"\n{}", settings));
      assert_eq!(result.err(), Some(expected), "{}", settings);
    }

    // A group without require or forbid would select no atoms, so it is
    // rejected, also when it has cells; require = {} selects all atoms.
    for settings in ["cells = \"primary\"", "cells = \"extra\"",
        "1H.active = false"]
    {
      let result = Config::from_toml_string(&format!(
            "[[groups]]\nname = \"g\"\n{}", settings));
      assert_eq!(result.err(), Some(CluEError::GroupHasNoSelection(s("g"))),
          "{}", settings);
    }
    let config = Config::from_toml_string(
        "[[groups]]\nname = \"g\"\ncells = \"primary\"\nrequire = {}")
      .unwrap();
    assert_eq!(config.particles[0].filter, Some(
        crate::structure::particle_filter::ParticleFilter::new()));

    // cells = "asymmetric": a primary cell group whose filter is restricted
    // to the asymmetric unit, whether cells comes before or after require.
    let mut expected =
      crate::structure::particle_filter::ParticleFilter::new();
    expected.elements = vec![Element::Hydrogen];
    expected.asymmetric_unit = true;
    for groups in [
      "cells = \"asymmetric\"\nrequire.elements = \"H\"",
      "require.elements = \"H\"\ncells = \"asymmetric\"",
    ]{
      let config = Config::from_toml_string(&format!(
            "[[groups]]\nname = \"g\"\n{}", groups)).unwrap();
      assert_eq!(labels(&config.particles), vec!["g"], "{}", groups);
      assert!(config.extracell_particles.is_empty(), "{}", groups);
      assert_eq!(config.particles[0].cell_type,
          crate::config::particle_config::CellType::Asymmetric, "{}", groups);
      assert_eq!(config.particles[0].filter.as_ref(), Some(&expected),
          "{}", groups);
    }
    // Group names must be unique: entries with the same name are an error,
    // whichever keys each entry has.
    for (first, second) in [
      ("cells = \"primary\"", "require.elements = \"H\""),
      ("require.elements = \"H\"", "cells = \"primary\""),
      ("require.elements = \"H\"", "forbid.residues = \"SOL\""),
    ]{
      let result = Config::from_toml_string(&format!(
            "[[groups]]\nname = \"g\"\n{}\n[[groups]]\nname = \"h\"\n\
require = {{}}\n[[groups]]\nname = \"g\"\n{}", first, second));
      assert_eq!(result.err(), Some(CluEError::DuplicateGroupName(s("g"))),
          "{} / {}", first, second);
    }
  }
  //----------------------------------------------------------------------------
  // This function reads a config with one group "g" with the settings 
  // `settings`.
  fn config_with_group(settings: &str) -> Result<Config,CluEError>{
    Config::from_toml_string(&format!(r##"
        [[groups]]
        name = "g"
        require.elements = ["C"]
        {}
        "##, settings))
  }
  // This function returns the isotope abundances of the group "g".
  fn abundances_of_group(config: &Config) -> Vec::<(Isotope,f64)>{
    config.particles[0].properties.as_ref().unwrap().isotopic_distribution
      .isotope_abundances.iter().map(|a| (a.isotope, a.abundance)).collect()
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_isotope_abundances_sum_to_one(){
    // Abundances within the tolerance of one are normalized.
    let config = config_with_group(
        "isotopes = {1H = 0.1, 2H = 0.2, 3H = 0.7}")
      .unwrap();
    let abundances = abundances_of_group(&config);
    let sum = 0.1 + 0.2 + 0.7;
    for ((_, a), expected) in abundances.iter().zip([0.1, 0.2, 0.7]){
      assert!((a - expected/sum).abs() < 1e-15);
    }

    // Rounded table values need a larger tolerance.
    let settings = "isotopes = {12C = 0.9893, 13C = 0.0106}";
    assert!(matches!(config_with_group(settings),
          Err(CluEError::IsotopeAbundancesDoNotSumToOne(group,_,_,tol))
          if group == "g" && tol == 1e-9));
    let config = config_with_group(&format!(
          "{}\nabundance_tolerance = 1e-4", settings)).unwrap();
    let abundances = abundances_of_group(&config);
    assert_eq!(abundances[0].0, Isotope::Carbon12);
    assert!((abundances[0].1 - 0.9893/0.9999).abs() < 1e-12);
    assert!((abundances[1].1 - 0.0106/0.9999).abs() < 1e-12);
    assert!((abundances[0].1 + abundances[1].1 - 1.0).abs() < 1e-15);

    // Abundances that do not sum to one are errors.
    for settings in ["isotopes = {13C = 0.3}", 
        "isotopes = {13C = 0.8, 12C = 0.8}"]
    {
      assert!(matches!(config_with_group(settings),
            Err(CluEError::IsotopeAbundancesDoNotSumToOne(group,_,_,_))
            if group == "g"), "{}", settings);
    }

    // Configs built in code are checked by set_defaults().
    let mut config = Config::new();
    let mut particle_config = ParticleConfig::new("g".to_string());
    let mut properties = ParticleProperties::new();
    properties.isotopic_distribution.isotope_abundances.push(
        IsotopeAbundance{isotope: Isotope::Hydrogen2, abundance: 0.5});
    particle_config.properties = Some(properties);
    config.particles.push(particle_config);
    assert!(matches!(config.set_defaults(),
          Err(CluEError::IsotopeAbundancesDoNotSumToOne(..))));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_invalid_isotope_abundances(){
    assert_eq!(config_with_group(
          "isotopes = {12C = 1.2, 13C = -0.2}").err(),
        Some(CluEError::InvalidIsotopeAbundance("g".to_string(),
            "13C".to_string(), -0.2)));
    assert!(matches!(config_with_group(
          "isotopes = {12C = nan, 13C = 0.5}"),
          Err(CluEError::InvalidIsotopeAbundance(..))));

    for tolerance in ["-1.0", "1.0", "1.5", "nan"]{
      assert!(matches!(config_with_group(&format!(
            "isotopes = {{12C = 1.0}}\nabundance_tolerance = {}", tolerance)),
            Err(CluEError::InvalidAbundanceTolerance(..))), "{}", tolerance);
    }

    // A tolerance without abundances is ignored, and the group keeps the 
    // isotopes of the structure file.
    let config = config_with_group("abundance_tolerance = 1.5").unwrap();
    assert!(abundances_of_group(&config).is_empty());
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_isotopes_table(){
    // The abundances are in Isotope::iter() order, whatever the order in
    // the table, since the isotopes are sampled in this order.
    let config = config_with_group("isotopes = {2H = 0.3, 1H = 0.7}")
      .unwrap();
    assert_eq!(abundances_of_group(&config),
        vec![(Isotope::Hydrogen1, 0.7), (Isotope::Hydrogen2, 0.3)]);

    // Integers are read as floats.
    let config = config_with_group("isotopes = {13C = 1}").unwrap();
    assert_eq!(abundances_of_group(&config), vec![(Isotope::Carbon13, 1.0)]);
    let config = config_with_group("isotopes = {12C = 0, 13C = 1}").unwrap();
    assert_eq!(abundances_of_group(&config),
        vec![(Isotope::Carbon12, 0.0), (Isotope::Carbon13, 1.0)]);

    // An isotope table without an abundance does not add one.
    let config = config_with_group("isotopes = {1H = 1.0}
2H.active = false")
      .unwrap();
    assert_eq!(abundances_of_group(&config), vec![(Isotope::Hydrogen1, 1.0)]);

    let s = |x: &str| x.to_string();
    assert_eq!(config_with_group("isotopes = {2H = \"0.5\"}").err(),
        Some(CluEError::InvalidTOMLValue(s("group \"g\": isotopes.2H"),
            s("a number"), s("string"))));
    assert_eq!(config_with_group("isotopes = 1.0").err(),
        Some(CluEError::InvalidTOMLValue(s("group \"g\": isotopes"),
            s("a table of isotope abundances"), s("float"))));
  }
  //----------------------------------------------------------------------------
  // Tests 1 to 3 of plan_epos.md: central_spin.position as rows
  // ["group", ..., weight] of group centroids with spin densities.
  #[test]
  fn test_weighted_group_centroids(){
    let config_with = |position: &str, tolerance: &str|{
      Config::from_toml_string(&format!(r##"
          [central_spin]
          position = {}
          {}
          "##, position, tolerance))
    };
    let sites_of = |config: &Config| -> Vec::<GroupCentroidSite>{
      let Some(CentralSpinCoordinates::WeightedGroupCentroids(sites))
        = &config.central_spin_position else{ panic!("no sites"); };
      sites.clone()
    };
    let site = |labels: &[&str], weight: f64| GroupCentroidSite{
      labels: labels.iter().map(|l| l.to_string()).collect(), weight};

    // Rows mix strings and a float.
    let config = config_with(r#"[["a", "b", 0.25], ["c", 0.75]]"#,"").unwrap();
    assert_eq!(sites_of(&config),
        vec![site(&["a","b"], 0.25), site(&["c"], 0.75)]);

    // Malformed rows name the row: no weight, an integer weight, a weight
    // that is not last, a row of the [x, y, z, w] form, and a row
    // without a group.
    for (position, row) in [
      (r#"[["a"]]"#, 0),
      (r#"[["a", 1]]"#, 0),
      (r#"[["a", 0.5, "b"]]"#, 0),
      (r#"[["a", 0.5], [0.0, 0.0, 0.0, 0.5]]"#, 1),
      (r#"[["a", 0.5], [0.5]]"#, 1),
    ]{
      let result = config_with(position,"");
      assert!(matches!(result, Err(CluEError::InvalidTOMLValue(ref key,_,_))
            if *key == format!("central_spin.position[{}]",row)),
          "{}: {:?}", position, result);
    }
    // An outer array of mixed types fails before the rows are read.
    assert!(matches!(config_with(r#"[["a", 1.0], "b"]"#,""),
          Err(CluEError::InvalidTOMLValue(ref key,_,_))
          if key == "central_spin.position"));

    // Weights: a sum within the tolerance is normalized, a sum outside of it
    // is an error, and negative weights are accepted.
    let config = config_with(r#"[["a", 0.45], ["b", 0.45]]"#,
        "weight_tolerance = 0.2").unwrap();
    for s in sites_of(&config){
      assert!((s.weight - 0.5).abs() < 1e-15);
    }
    assert_eq!(config_with(r#"[["a", 0.45], ["b", 0.45]]"#,"").err(),
        Some(CluEError::SpinGridWeightsDoNotSumToOne(0.9, 1e-9)));
    let config = config_with(r#"[["a", 1.2], ["b", -0.2]]"#,"").unwrap();
    assert_eq!(sites_of(&config),
        vec![site(&["a"], 1.2), site(&["b"], -0.2)]);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_central_spin_grid_weights(){
    let config_with_grid = |weights: [&str;2], tolerance: &str|{
      Config::from_toml_string(&format!(r##"
          [central_spin]
          position = [[0.0, 0.0, 0.0, {}], [1.0, 0.0, 0.0, {}]]
          {}
          "##, weights[0], weights[1], tolerance))
    };
    let weights_of = |config: &Config| -> Vec::<f64>{
      let Some(CentralSpinCoordinates::ProbabilityDistribution(grid))
        = &config.central_spin_position else{ panic!("no grid"); };
      grid.weights.clone()
    };

    // Weights that sum to one, including negative weights, are accepted.
    let config = config_with_grid(["0.5","0.5"],"").unwrap();
    assert_eq!(weights_of(&config), vec![0.5, 0.5]);
    let config = config_with_grid(["1.2","-0.2"],"").unwrap();
    assert_eq!(weights_of(&config), vec![1.2, -0.2]);

    // Weights that do not sum to one are errors, 
    // unless they are within the tolerance, which normalizes them.
    assert_eq!(config_with_grid(["0.45","0.45"],"").err(),
        Some(CluEError::SpinGridWeightsDoNotSumToOne(0.9, 1e-9)));
    let config = config_with_grid(["0.45","0.45"],"weight_tolerance = 0.2")
      .unwrap();
    for w in weights_of(&config){
      assert!((w - 0.5).abs() < 1e-15);
    }
    assert_eq!(config.central_spin_weight_tolerance, Some(0.2));

    for tolerance in ["-1.0", "1.0", "nan"]{
      assert!(matches!(config_with_grid(["0.5","0.5"],
            &format!("weight_tolerance = {}",tolerance)),
            Err(CluEError::InvalidSpinGridWeightTolerance(_))), "{}",
          tolerance);
    }

    // Positions that are not grids ignore the tolerance.
    let config = Config::from_toml_string(r##"
        [central_spin]
        position = [1.0, 2.0, 3.0]
        weight_tolerance = 1.5
        "##).unwrap();
    assert!(matches!(config.central_spin_position,
          Some(CentralSpinCoordinates::XYZ(_))));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_orientation_grid_weights(){
    let config_with_grid = |weights: [&str;2], tolerance: &str|{
      Config::from_toml_string(&format!(r##"
          [orientations]
          grid = "vector_grid"
          vector_grid = [[0.0, 0.0, 1.0, {}], [1.0, 0.0, 0.0, {}]]
          {}
          "##, weights[0], weights[1], tolerance))
    };
    let weights_of = |config: &Config| -> Vec::<f64>{
      let Some(OrientationAveraging::Grid(grid))
        = &config.orientation_grid else{ panic!("no grid"); };
      grid.weights.clone()
    };

    // Weights that sum to one are accepted unchanged.
    let config = config_with_grid(["0.25","0.75"],"").unwrap();
    assert_eq!(weights_of(&config), vec![0.25, 0.75]);

    // Weights that do not sum to one are errors, 
    // unless they are within the tolerance, which normalizes them.
    assert_eq!(config_with_grid(["0.45","0.45"],"").err(),
        Some(CluEError::OrientationGridWeightsDoNotSumToOne(0.9, 1e-9)));
    let config = config_with_grid(["0.45","0.45"],"weight_tolerance = 0.2")
      .unwrap();
    for w in weights_of(&config){
      assert!((w - 0.5).abs() < 1e-15);
    }
    assert_eq!(config.orientation_weight_tolerance, Some(0.2));

    for tolerance in ["-1.0", "1.0", "nan"]{
      assert!(matches!(config_with_grid(["0.5","0.5"],
            &format!("weight_tolerance = {}",tolerance)),
            Err(CluEError::InvalidOrientationGridWeightTolerance(_))), "{}",
          tolerance);
    }

    // Built-in grids pass the check.
    for grid in [r#"grid = "vector"
        vector = [0.0, 0.0, 1.0]"#, r#"grid = "circle"
        vector = [0.0, 0.0, 1.0]
        number = 7"#]
    {
      let config = Config::from_toml_string(&format!(
            "[orientations]\n{}", grid)).unwrap();
      let sum: f64 = weights_of(&config).iter().sum();
      assert!((sum - 1.0).abs() < 1e-15, "{}", grid);
    }

    // Grids that are made later ignore the tolerance.
    let config = Config::from_toml_string(r##"
        [orientations]
        grid = "lebedev"
        number = 6
        weight_tolerance = 1.5
        "##).unwrap();
    assert_eq!(config.orientation_grid, Some(OrientationAveraging::Lebedev(6)));

    // A grid file without a header keeps all of its points, so its weights
    // sum to one.
    let filename = std::env::temp_dir().join(format!(
          "clue_oxide_test_orientations_{}.csv", std::process::id()));
    std::fs::write(&filename, "0,0,1,0.25\n1,0,0,0.75\n").unwrap();
    let config = Config::from_toml_string(&format!(r##"
        [orientations]
        grid = "file"
        file = "{}"
        "##, filename.to_str().unwrap()));
    std::fs::remove_file(&filename).unwrap();
    assert_eq!(weights_of(&config.unwrap()), vec![0.25, 0.75]);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_central_spin_position_unit_of_distance(){
    // Coordinates are in unit_of_distance, as grid points are.
    let config = Config::from_toml_string(r##"
        units.distance = "nm"
        central_spin.position = [1.0, 2.0, 3.0]
        "##).unwrap();
    assert_eq!(config.central_spin_position,
        Some(CentralSpinCoordinates::XYZ(
            Vector3D::from([10.0, 20.0, 30.0]).scale(ANGSTROM))));

    let config = Config::from_toml_string(r##"
        units.distance = "nm"
        central_spin.position = [[1.0, 2.0, 3.0, 1.0]]
        "##).unwrap();
    let Some(CentralSpinCoordinates::ProbabilityDistribution(grid))
      = config.central_spin_position else{ panic!("no grid"); };
    assert_eq!(grid.xyz(0).unwrap(),
        Vector3D::from([10.0, 20.0, 30.0]).scale(ANGSTROM));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_serial_position_message(){
    // Three integers are read as serial numbers, with a message.
    let message = serial_position_message(&[25, 25, 25]).unwrap();
    assert!(message.contains("serial numbers 25, 25, and 25"));
    assert!(message.contains("[25.0, 25.0, 25.0]"));
    let config = Config::from_toml_string(
        "central_spin.position = [25, 25, 25]").unwrap();
    assert_eq!(config.central_spin_position,
        Some(CentralSpinCoordinates::CentroidOverSerials(vec![25,25,25])));

    // Other numbers of serials get no message.
    assert_eq!(serial_position_message(&[28, 29]), None);
    assert_eq!(serial_position_message(&[1, 2, 3, 4]), None);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_drop_probability_range(){
    for p in ["1.5", "-0.5", "nan"]{
      assert!(matches!(config_with_group(&format!("drop_probability = {}",p)),
            Err(CluEError::InvalidDropProbability(group,_)) if group == "g"),
          "{}", p);
    }
    for p in ["0.0", "1.0", "0.5"]{
      assert!(config_with_group(&format!("drop_probability = {}",p)).is_ok());
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_kmeans_iter_cap(){
    // Default.
    let config = Config::from_toml_string("").unwrap();
    assert_eq!(config.kmeans_iter_cap, Some(1000));

    // Set from TOML.
    let config = Config::from_toml_string(r##"
        cluster_expansion.clustering.partitioning = "restricted_kmeans"
        cluster_expansion.clustering.kmeans_size = 3
        cluster_expansion.clustering.kmeans_iter_cap = 25
        "##).unwrap();
    assert_eq!(config.kmeans_iter_cap, Some(25));
    assert_eq!(config.partitioning, 
        Some(PartitioningMethod::RestrictedKMeans(3)));

    // Zero is rejected.
    assert_eq!(Config::from_toml_string(
          "cluster_expansion.clustering.kmeans_iter_cap = 0").err(),
        Some(CluEError::InvalidKMeansIterCap));
    assert_eq!(CluEError::InvalidKMeansIterCap.to_string(),
        "cluster_expansion.clustering.kmeans_iter_cap must be at least 1");
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_cosubstitute(){
    use crate::config::particle_config::Cosubstitute;
    for (value, expected) in [("group", Cosubstitute::Group),
        ("filter", Cosubstitute::Group), ("particle", Cosubstitute::Particle),
        ("same_molecule", Cosubstitute::SameMolecule)]
    {
      assert_eq!(Cosubstitute::from(value,"methyl"), Ok(expected.clone()));
      let config = Config::from_toml_string(&format!(r##"
          [[groups]]
          name = "methyl"
          require.elements = ["H"]
          cosubstitute = "{}"
          "##, value)).unwrap();
      assert_eq!(config.particles[0].properties.as_ref().unwrap().cosubstitute,
          Some(expected));
    }

    // "bonded" is not supported for cosubstitution, 
    // and the error names the group.
    for value in ["bonded", "nonsense"]{
      let result = Config::from_toml_string(&format!(r##"
          [[groups]]
          name = "methyl"
          require.elements = ["H"]
          cosubstitute = "{}"
          "##, value));
      assert_eq!(result.err(), Some(CluEError::CannotParseCosubstitute(
              "methyl".to_string(), value.to_string())));
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_isotope_selections_are_rejected(){
    // Groups are selected before isotopes are drawn, so selections by
    // isotope were removed; the keys are invalid. The message names the
    // group key isotopes, which sets the abundances.
    for (table, value) in [("require", "2H"), ("forbid", "1H")]{
      let result = Config::from_toml_string(&format!(r##"
          [[groups]]
          name = "deuterons"
          {}.isotopes = ["{}"]
          "##, table, value));
      assert_eq!(result.err(), Some(CluEError::InvalidTOMLKeys(vec![
              format!("groups[0].{}.isotopes (group \"deuterons\"): \
not allowed in the {} table of [[groups]]; this key belongs in [[groups]]",
                table, table)])));
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_set_tau_axis(){
    let mut config = Config::new();
    config.pulse_sequence = Some(PulseSequence::CarrPurcell(1));
    config.number_timepoints = vec![100,91];
    config.tau_increments = vec![1.0e-8, 1e-7];
    config.set_tau_axis().unwrap();
    let tau_axis = config.get_tau_axis().unwrap();
    assert_eq!(tau_axis.len(),191);
    assert_eq!(tau_axis[0],0.0);
    let t = 1e-8;
    assert!((tau_axis[1]-t).abs()/t<1e-12);
    let t = 1e-6;
    assert!((tau_axis[100]-t).abs()/t<1e-12);
    let t = 1.1e-6;
    assert!((tau_axis[101]-t).abs()/t<1e-12);
    let t = 10e-6;
    assert!((tau_axis[190]-t).abs()/t<1e-12);
    
  }
  //----------------------------------------------------------------------------
  // Errors for invalid config values name the key (and group), and parse 
  // errors list the valid options.
  #[test]
  fn test_config_errors_name_the_key(){
    let s = |x: &str| x.to_string();
    let cases = vec![
      ("structure.replicate_unit_cell = \"auto\"",
       CluEError::InvalidTOMLValue(s("structure.replicate_unit_cell"),
         s("true, false, or [n1, n2, n3]"), s("\"auto\""))),
      ("orientations.grid = \"lebedev\"",
       CluEError::MissingTOMLKey(s("orientations.number"),
         s("orientations.grid = \"lebedev\""))),
      ("orientations.grid = \"vector\"\norientations.vector = [1.0, 0.0]",
       CluEError::InvalidTOMLValue(s("orientations.vector"),
         s("an array [x, y, z] of three floats"), s("an array of length 2"))),
      ("orientations.grid = \"spiral\"",
       CluEError::CannotParseOrientations(s("spiral"))),
      ("central_spin.frame = \"lab\"",
       CluEError::InvalidDetectionFrame(s("lab"))),
      ("central_spin.detection_operator = true",
       CluEError::InvalidTOMLValue(s("central_spin.detection_operator"),
         s("a transition [i, j], a matrix, or a spin operator name"),
         s("boolean"))),
      ("cluster_expansion.clustering.partitioning = \"pairs\"",
       CluEError::CannotParsePartitioningMethod(s("pairs"))),
      ("cluster_expansion.clustering.partitioning = \"exchange_groups\"",
       CluEError::RenamedPartitioningMethod(s("exchange_groups"), s("rotors"))),
      ("cluster_expansion.clustering.partition_table = [1, 2, 3]",
       CluEError::InvalidTOMLValue(
         s("cluster_expansion.clustering.partition_table"),
         s("a csv file name or an array [index0, block0, index1, block1, ...] \
of integers"), s("an array of length 3"))),
      ("pulse_sequence.sequence = [[\"pulse\", \"pi/2\"], \
[\"delay2\", \"tau\"]]",
       CluEError::InvalidPulseStep(1,
         Box::new(CluEError::WrongTauDimension(2,1)))),
      ("[[groups]]\nname = \"g\"\ndrop_probability = \"high\"",
       CluEError::InvalidTOMLValue(s("group \"g\": drop_probability"),
         s("a float"), s("string"))),
      ("[[groups]]\nname = \"g\"\n1H.active = 1",
       CluEError::InvalidTOMLValue(s("group \"g\": 1H.active"),
         s("a bool"), s("integer"))),
      ("[[groups]]\nname = \"g\"\n1H.hyperfine.axes.x = [1.0, 0.0, 0.0]",
       CluEError::MissingTOMLKey(s("group \"g\": 1H.hyperfine.values"),
         s("group \"g\": 1H.hyperfine given as a table"))),
    ];
    for (toml_str, expected) in cases{
      let result = Config::from_toml_string(toml_str);
      assert_eq!(result.err(), Some(expected), "{}", toml_str);
    }

    // Messages.
    let err = Config::from_toml_string("[[groups]]\nname = \"g\"\n\
        drop_probability = \"high\"").unwrap_err();
    assert_eq!(err.to_string(),
        "group \"g\": drop_probability must be a float, but got string");
    let err = Config::from_toml_string(
        "pulse_sequence.sequence = [[\"delay2\", \"tau\"]]").unwrap_err();
    assert_eq!(err.to_string(), "pulse_sequence.sequence[0]: \"delay2\" \
cannot be used \
with \"tau\"; use \"delay\" with \"tau\" or \"-tau\", and \"delay2\" with \
\"tau2\" or \"-tau2\"");
    let err = Config::from_toml_string("cluster_expansion.method = \"dmrg\"")
      .unwrap_err();
    assert_eq!(err.to_string(), "cannot parse \"dmrg\" as a cluster method; \
the options are \"cce\", \"gcce\", \"appa\", and \"lce\"");

    // The second time axis names its own keys.
    let (result, _) = Config::construct_tau_axis(&[10, 10], &[1e-8], "2");
    assert_eq!(result, Err(CluEError::LengthMismatchTimepointsIncrements(
            s("2"), 2, 1)));
    assert_eq!(result.unwrap_err().to_string(), 
        "pulse_sequence.number_timepoints2 has 2 entries, but \
pulse_sequence.tau2_increments has 1; they must have the same length");
  }
  //----------------------------------------------------------------------------
  // Integer arrays in replicate_unit_cell, central_spin.position, and
  // partition_table are range checked instead of being cast with `as`.
  #[test]
  fn test_config_integer_arrays_are_checked(){
    let s = |x: &str| x.to_string();
    let rep = "true, false, or [n1, n2, n3] with integers 0 <= n <= 2147483647";
    let rep_el = "an integer 0 <= n <= 2147483647";
    let cases = vec![
      // Wrong lengths (index out of bounds, or entries ignored).
      ("structure.replicate_unit_cell = [2, 2]",
       CluEError::InvalidTOMLValue(s("structure.replicate_unit_cell"), s(rep),
         s("an array of length 2"))),
      ("structure.replicate_unit_cell = [1, 1, 1, 7]",
       CluEError::InvalidTOMLValue(s("structure.replicate_unit_cell"), s(rep),
         s("an array of length 4"))),
      // Negative and too large (wrapped around).
      ("structure.replicate_unit_cell = [1, -1, 1]",
       CluEError::InvalidTOMLValue(s("structure.replicate_unit_cell[1]"), 
         s(rep_el),
         s("-1"))),
      ("structure.replicate_unit_cell = [0, 0, 2147483648]",
       CluEError::InvalidTOMLValue(s("structure.replicate_unit_cell[2]"), 
         s(rep_el),
         s("2147483648"))),
      ("central_spin.position = [12, -5]",
       CluEError::InvalidTOMLValue(s("central_spin.position[1]"),
         s("a serial number 0 <= n <= 4294967295"), s("-5"))),
      ("central_spin.position = [4294967296]",
       CluEError::InvalidTOMLValue(s("central_spin.position[0]"),
         s("a serial number 0 <= n <= 4294967295"), s("4294967296"))),
      ("cluster_expansion.clustering.partition_table = [10, 1, -1, 5]",
       CluEError::InvalidTOMLValue(
         s("cluster_expansion.clustering.partition_table[2..=3]"),
         s("a pair [index, block] of non-negative integers"), s("[-1, 5]"))),
      ("cluster_expansion.clustering.partition_table = [10, -1]",
       CluEError::InvalidTOMLValue(
         s("cluster_expansion.clustering.partition_table[0..=1]"),
         s("a pair [index, block] of non-negative integers"), s("[10, -1]"))),
    ];
    for (toml_str, expected) in cases{
      let result = Config::from_toml_string(toml_str);
      assert_eq!(result.err(), Some(expected), "{}", toml_str);
    }

    // Valid input, including the bounds, is read as before.
    let config = Config::from_toml_string(
        "structure.replicate_unit_cell = [0, 3, 2147483647]").unwrap();
    assert_eq!(config.replicate_unit_cell,
        Some(ReplicateUnitCell::Specified([0, 3, 2147483647])));
    let config = Config::from_toml_string(
        "central_spin.position = [0, 28, 4294967295]").unwrap();
    assert_eq!(config.central_spin_position,
        Some(CentralSpinCoordinates::CentroidOverSerials(
            vec![0, 28, 4294967295])));
    let config = Config::from_toml_string(
        "cluster_expansion.clustering.partition_table = \
[10, 1, 0, 0, 4294967296, 2]").unwrap();
    assert_eq!(config.partition_table,
        Some(PartitionTableConfig::IndexBlockList(
            vec![(10, 1), (0, 0), (4294967296, 2)])));

    let err = Config::from_toml_string(
        "structure.replicate_unit_cell = [2, 2]").unwrap_err();
    assert_eq!(err.to_string(), "structure.replicate_unit_cell must be true, \
false, \
or [n1, n2, n3] with integers 0 <= n <= 2147483647, but got an array of \
length 2");
  }
  //----------------------------------------------------------------------------
  // The [output] switches with their defaults.
  const OUTPUT_SWITCHES: [(&str, bool); 14] = [
    ("auxiliary_signals", false), ("bath", true), ("bath_spins", false),
    ("cluster_signals", false), ("clusters", false), ("central_spin", true),
    ("methyl_partitions", false),
    ("orientation_grid", true), ("orientation_signals", true), 
    ("partition_table", false), ("primary_cell", true), ("rotors", true),
    ("sans_spin_signals", false), ("tensors", false)];
  //----------------------------------------------------------------------------
  // This function returns the value of the [output] switch `key` in 
  // `config`.
  fn output_switch(config: &Config, key: &str) -> Option<bool>{
    match key{
      "auxiliary_signals" => config.write_auxiliary_signals,
      "bath" => config.write_bath,
      "bath_spins" => config.write_bath_spins_pdb,
      "cluster_signals" => config.write_cluster_signals,
      "clusters" => config.write_clusters,
      "central_spin" => config.write_central_spin,
      "rotors" => config.write_exchange_groups,
      "methyl_partitions" => config.write_methyl_partitions,
      "orientation_grid" => config.write_orientation_grid,
      "orientation_signals" => config.write_orientation_signals,
      "partition_table" => config.write_partition_table,
      "primary_cell" => config.write_primary_cell_pdb,
      "sans_spin_signals" => config.write_sans_spin_signals,
      "tensors" => config.write_tensors,
      _ => panic!("unknown output switch {}", key),
    }
  }
  //----------------------------------------------------------------------------
  // This function returns the config of a small input with the lines 
  // `output` in its [output] table.
  fn config_with_output(output: &str) -> Result<Config,CluEError>{
    Config::from_toml_string(&format!(r##"
      structure.file = "assets/TEMPO.pdb"
      structure.radius = 10
      central_spin.position = [28,29]
      pulse_sequence.number_timepoints = [11]
      pulse_sequence.tau_increments = [1e-1]
      cluster_expansion.method = "cce"
      cluster_expansion.max_cluster_size = 2
      conditions.magnetic_field = 1.2
      [output]
      {}
      "##, output))
  }
  //----------------------------------------------------------------------------
  // Every [output] switch that is not set takes its own default; a switch
  // set by the user keeps its value; the switches do not enter the physics
  // fingerprint.
  #[test]
  fn test_output_switch_defaults(){
    // No switch set: the defaults; no switch is left unset.
    let config = config_with_output("").unwrap();
    for (key, default) in OUTPUT_SWITCHES.iter(){
      assert_eq!(output_switch(&config, key), Some(*default), "{}", key);
    }
    let fingerprint = config.physics_fingerprint();

    // A switch set by the user keeps its value; the others their defaults.
    for (key, _) in OUTPUT_SWITCHES.iter(){
      for value in [true, false]{
        let config = config_with_output(&format!("{} = {}", key, value))
          .unwrap();
        for (other, default) in OUTPUT_SWITCHES.iter(){
          let expected = if other == key { value } else { *default };
          assert_eq!(output_switch(&config, other), Some(expected), 
              "{} = {}: {}", key, value, other);
        }
        assert_eq!(config.physics_fingerprint(), fingerprint);
      }
    }

    // output.info was removed.
    let err = config_with_output("info = true").unwrap_err();
    assert_eq!(err, CluEError::InvalidTOMLKeys(vec![
        "output.info: removed; each [output] switch has its own default; \
set the switches instead".to_string()]));

    // cluster_signals is a valid key again; structure_pdb was renamed.
    assert!(config_with_output("cluster_signals = true").is_ok());
    let err = config_with_output("structure_pdb = true").unwrap_err();
    assert_eq!(err, CluEError::InvalidTOMLKeys(vec![
        "output.structure_pdb: removed; renamed to bath_spins, which is off \
by default".to_string()]));
  }
  //----------------------------------------------------------------------------
  // structure.residue_numbers: "file" (the default) or "sequential"; other 
  // values are errors; the setting enters the physics fingerprint.
  #[test]
  fn test_residue_numbers(){
    let config_with = |lines: &str| Config::from_toml_string(
        &format!("[structure]\n{}\n", lines));

    let default = config_with("").unwrap();
    assert_eq!(default.residue_numbering, Some(ResidueNumbering::File));
    let file = config_with("residue_numbers = \"file\"").unwrap();
    assert_eq!(file.residue_numbering, Some(ResidueNumbering::File));
    let sequential = config_with("residue_numbers = \"sequential\"").unwrap();
    assert_eq!(sequential.residue_numbering, 
        Some(ResidueNumbering::Sequential));

    assert_eq!(file.physics_fingerprint(), default.physics_fingerprint());
    assert_ne!(sequential.physics_fingerprint(), 
        default.physics_fingerprint());

    assert_eq!(config_with("residue_numbers = \"Sequential\"").unwrap_err(),
        CluEError::InvalidTOMLValue("structure.residue_numbers".to_string(),
          "\"file\" or \"sequential\"".to_string(), 
          "\"Sequential\"".to_string()));
    assert!(config_with("residue_numbers = 1").is_err());
  }
  //----------------------------------------------------------------------------
  // structure.serials: "file" (the default) or "sequential"; other values 
  // are errors; the setting enters the physics fingerprint.
  #[test]
  fn test_serials(){
    let config_with = |lines: &str| Config::from_toml_string(
        &format!("[structure]\n{}\n", lines));

    let default = config_with("").unwrap();
    assert_eq!(default.serial_numbering, Some(SerialNumbering::File));
    let file = config_with("serials = \"file\"").unwrap();
    assert_eq!(file.serial_numbering, Some(SerialNumbering::File));
    let sequential = config_with("serials = \"sequential\"").unwrap();
    assert_eq!(sequential.serial_numbering, 
        Some(SerialNumbering::Sequential));
    // Independent of structure.residue_numbers.
    assert_eq!(sequential.residue_numbering, Some(ResidueNumbering::File));

    assert_eq!(file.physics_fingerprint(), default.physics_fingerprint());
    assert_ne!(sequential.physics_fingerprint(), 
        default.physics_fingerprint());

    assert_eq!(config_with("serials = \"unwrap\"").unwrap_err(),
        CluEError::InvalidTOMLValue("structure.serials".to_string(),
          "\"file\" or \"sequential\"".to_string(), 
          "\"unwrap\"".to_string()));
    assert!(config_with("serials = 1").is_err());
    // The selection key serials of [[groups]] is another key.
    assert!(Config::from_toml_string("serials = \"file\"\n").is_err());
  }

}
