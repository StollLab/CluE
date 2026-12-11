pub mod atomic_radii;
pub mod bins;
pub mod cell;
pub mod cif;
pub mod raw_structure;
pub mod symmetry;
pub mod space_group;
pub mod infer_bonds;
pub mod pdb;
pub mod extended_structure;
pub mod primary_structure;
pub mod exchange_groups;
pub mod particle;
pub mod particle_filter;
pub mod residue_numbering;
pub mod serial_numbering;

//use crate::config::particle_config;
use crate::config::{
  BondSelection, Config, InferBondsSetting, ResidueNumbering, SerialNumbering,
  particle_config::{ParticleConfig,ParticleProperties,IsotopeProperties,
    TensorSpecifier},
};
use crate::clue_errors::CluEError;
use crate::cluster::adjacency::AdjacencyList;
use crate::integration_grid::IntegrationGrid;
use crate::math;
use crate::space_3d::Vector3D;
use crate::structure::{
  exchange_groups::ExchangeGroupManager,
  particle::Particle,
  particle_filter::*
};
use crate::physical_constants::ANGSTROM;
use crate::isotopes::Isotope;

use crate::space_3d::SymmetricTensor3D;

use rand_chacha::ChaCha20Rng;

use num_complex::Complex64;
use ndarray::Array2;
type CxMat = Array2::<Complex64>;

use std::fs::File;
use std::io::{BufWriter, Write};
use std::collections::HashMap;

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `CentralSpin` holds the data about the central spin.
/// `gamma_matrix` holds the effective gamma matrix.
/// `isotope` identifies the species of the spin.
/// `weighted_coordinates` holds the probability amplitude grid.
/// 'spin_multiplicity' determines the spin of the particle.
/// 'transition' selects which transition is being measured. 
#[derive(Debug,Clone)]
pub struct CentralSpin{
  pub gamma_matrix: SymmetricTensor3D,
  pub isotope: Isotope,
  pub weighted_coordinates: IntegrationGrid,
  pub spin_multiplicity: usize,
  //pub transition: [usize;2],
  pub zerofield_tensor: Option<SymmetricTensor3D>,
  pub zerofield_spherical_coefficients: Vec::<CxMat>,
}
//------------------------------------------------------------------------------
impl CentralSpin{
  /// This function returns a reference to the central spin's gamma matrix.
  pub fn gyromagnetic_ratio_matrix(&self) 
    -> &SymmetricTensor3D
  {

    &self.gamma_matrix
  }
  //----------------------------------------------------------------------------
  /// This function returns the central spin's multiplicity.
  pub fn spin_multiplicity(&self) -> usize{
    self.spin_multiplicity
  }
  //----------------------------------------------------------------------------
  /// This function returns the weighted mean position of the central spin.
  pub fn get_average_spin_position(&self) -> Result<Vector3D,CluEError>{
    if self.weighted_coordinates.dim() != 3{
      return Err(CluEError::NotA3DVector(self.weighted_coordinates.dim()));
    }
    let Some(r_ave) = self.weighted_coordinates.weighted_mean() else{
      return Err(CluEError::InvalidSpinGridWeights(
            self.weighted_coordinates.weights.iter().fold(0.0, |sum, w| sum + w)));
    };

    Ok(Vector3D::from([r_ave[0], r_ave[1], r_ave[2]]))
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `Structure` contain info on the positions and identities of particles
/// within the system.
/// `detected_particl` is the particle giving rise to the detected signal.
/// `bath_particles` contains all particles that are not directly detected.
/// `bath_spins_indices` is a list of which bath_particles have spin.
/// `cell_indices` is a set of lists of all periodic copies of each particle 
/// from the primary cell; an entry is `None` if the copy is not stored,
/// because it was dropped, cannot have a spin, or cannot be within the radius.
/// `cell_offsets` is the set of displacements for periodic boundary conditions.
/// `cell_edges` are the edges of the unit cell, as given to `Structure::new`;
/// it is empty if there is no unit cell. Unlike `cell_offsets`, which
/// `set_cell_shifts()` replaces with the lattice shifts, they are kept, and
/// give the CRYST1 record of `write_primary_cell_pdb()`.
/// `cell_ids` lists the unit cell that each particle is in.
/// `connections` lists chemical bonds.
/// `molecules` is the set of molecules in the system.
/// `molecule_ids` is a list specifing which molecule each particle belongs to.
/// `cosubstitution_groups` is a collections of atoms that should be isotope 
/// substituted together
/// `exchange_groups` contains information on methyls.
/// `particle_config_ids` lists indices for which config.particle corresponds 
/// to each particle
/// `extracell_particle_config_ids` lists, for each distinct set of groups 
/// outside the primary cell (see `extracell_group_index()`), indices for which
/// `config.extracell_particle` corresponds to each primary cell particle.
/// `extracell_cosubstitution_groups` lists, for each distinct set of groups, 
/// the cosubstitution groups of primary cell indices outside the primary cell.
/// `extracell_group_indices` lists, for each unit cell, the index of its set
/// of groups in `extracell_particle_config_ids` and 
/// `extracell_cosubstitution_groups`.
/// `pdb_origin` is the origin of the pdb frame.
/// `space_group` is the space group of the unit cell, if one is specified.
/// `symmetry_expanded` is `true` if the structure file was expanded to 
/// P 1 with the symmetry operators that it lists or that its space group
/// symbol gives (`RawStructure::into_structure()`), so that molecules can
/// be split across the cell boundary.
/// `cell_frame_error` is the error to stop with if the unit cell is used
/// (molecules made whole across the cell boundary, or the cell replicated),
/// when the structure file says that its coordinates may be in another frame
/// than the one of the cell (`RawStructure::cell_frame_error`).
/// `primary_cell_indices` lists indices indicating the particle that each 
/// particle is a periodic boundary condition copy of  
/// `nth_active_to_reference_index` lists indices for display and output files.
///
#[derive(Debug,Clone)]
pub struct Structure{
  pub central_particle: Option<CentralSpin>,
  pub bath_particles: Vec::<Particle>,
  //bath_spins_indices: Vec::<usize>,
  pub cell_indices: Vec::<Vec::<Option<usize>>>,
  pub cell_offsets: Vec::<Vector3D>,
  cell_edges: Vec::<Vector3D>,
  cell_ids: Vec::<usize>,
  pub connections: AdjacencyList,
  molecules: Vec::<Vec::<usize>>,
  molecule_ids: Vec::<usize>,
  cosubstitution_groups: Vec::< Vec::<usize> >,
  pub exchange_groups: Option<ExchangeGroupManager>,
  particle_config_ids: Vec::<Option<usize>>,
  extracell_particle_config_ids: Vec::<Vec::<Option<usize>>>,
  extracell_cosubstitution_groups: Vec::<Vec::< Vec::<usize> >>,
  extracell_group_indices: Vec::<usize>,
  pub pdb_origin: Vector3D,
  pub space_group: Option<String>,
  pub symmetry_expanded: bool,
  pub cell_frame_error: Option<CluEError>,
  primary_cell_indices: Vec::<usize>,
  pub nth_active_to_reference_index: Vec::<usize>,
  pub active_indices: Vec::<usize>,
  pub bath_indices_to_active_indices: Vec::<Option<usize>>,
  pub map_serial_id_to_bath_index: HashMap::<(u32,usize),usize>,
}

impl Structure{
  /// This function builds a new `Structure` from a list of `Particle`s
  /// their connectivity and cell info.
  /// All particles are in the primary cell (cell 0), so `cell_indices`,
  /// `cell_ids`, and `primary_cell_indices` are set as in
  /// `init_primary_cell_indices()`, and particle filters can be used
  /// before the structure is built.
  pub fn new(
      bath_particles: Vec::<Particle>,
      connections: AdjacencyList,
      cell_offsets: Vec::<Vector3D>
      ) -> Self
  {
    let n_particles = bath_particles.len();
    Structure{
      central_particle: None,
      bath_particles,
      //bath_spins_indices: Vec::<usize>::new(),
      cell_indices: (0..n_particles).map(|idx| vec![Some(idx)])
        .collect::<Vec::<Vec::<Option<usize>>>>(),
      cell_edges: cell_offsets.clone(),
      cell_offsets,
      cell_ids: vec![0; n_particles],
      connections,
      extracell_particle_config_ids: Vec::<Vec::<Option<usize>>>::new(),
      extracell_cosubstitution_groups: Vec::<Vec::<Vec::<usize>>>::new(),
      extracell_group_indices: Vec::<usize>::new(),
      molecules: Vec::<Vec::<usize>>::new(),
      molecule_ids: Vec::<usize>::new(),
      cosubstitution_groups: Vec::<Vec::<usize>>::new(),
      exchange_groups: None,
      particle_config_ids: Vec::<Option<usize>>::new(),
      pdb_origin: Vector3D::zeros(),
      space_group: None,
      symmetry_expanded: false,
      cell_frame_error: None,
      primary_cell_indices: (0..n_particles).collect::<Vec::<usize>>(),
      nth_active_to_reference_index: Vec::<usize>::new(),
      active_indices: Vec::<usize>::new(),
      bath_indices_to_active_indices: Vec::<Option<usize>>::new(),
      map_serial_id_to_bath_index: HashMap::<(u32,usize),usize>::new(),
    }

  }
  //----------------------------------------------------------------------------
  /// This function builds a `Structure` from info in `Config`,
  /// from the structure file `structure.file`, which must give exactly one
  /// file (`Config::expand_structure_files()`); for several structure
  /// files, use `build_structure_from_file()` for each.
  pub fn build_structure(rng: &mut ChaCha20Rng, config: &Config)
    -> Result<Self,CluEError>
  {
    let sources = config.expand_structure_files()?;
    if sources.len() != 1{
      return Err(CluEError::MultipleStructureFiles(sources.len()));
    }

    Self::build_structure_from_file(rng, config, &sources[0].file)
  }
  //----------------------------------------------------------------------------
  /// This function builds a `Structure` from the structure file `filename`
  /// with the other info in `Config`.
  pub fn build_structure_from_file(rng: &mut ChaCha20Rng, config: &Config,
      filename: &str) -> Result<Self,CluEError>
  {
    let Some(model_idx) = config.pdb_model_index else{
      return Err(CluEError::NoModelIndex);
    };

    let site_tolerance = raw_structure::site_tolerance(
        config.clash_distance_pbc);
    let settings = ReaderSettings::from_config(config);
    let mut structure = read_structure_file(filename, model_idx,
        site_tolerance, settings)?;

    // Bonds from distances, before molecules, exchange groups, and groups
    // are built from the bonds.
    structure.infer_bonds(config, filename)?;

    structure.build_primary_structure(rng,config)?;

    structure.build_extended_structure(rng, config)?;

    structure.map_nth_active_to_reference_indices();

    structure.set_serials()?;

    Ok(structure)
  }
  //----------------------------------------------------------------------------
  /// This function returns the number of bath particles in the system.
  pub fn number(&self) -> usize{
    self.bath_particles.len()
  }
  //----------------------------------------------------------------------------
  /// This function returns the number of active bath particles in the system.
  pub fn number_active(&self) -> usize{
    let mut n_active = 0;
    for particle in self.bath_particles.iter(){
      if particle.active{ n_active += 1;}
    }
    n_active
  }
  //----------------------------------------------------------------------------
  /// This function finds the set of particles that pass `&ParticleFilter`
  /// and returns a list of references.
  pub fn find<'a>(&'a self, particle_filter: &ParticleFilter)
    -> Vec::<&'a Particle>
  {
    let indices = particle_filter.filter(self);
    let mut out = Vec::<&Particle>::with_capacity(indices.len());

    for idx in indices{
      out.push(&self.bath_particles[idx]);
    }

    out
  }
  //----------------------------------------------------------------------------
  /// This function returns a description of bath particle `idx` 
  /// for messages: its bath index, and its serial number and unit cell 
  /// when they are known.
  pub fn particle_label(&self, idx: usize) -> String{
    let mut details = Vec::<String>::new();
    if let Some(serial) = self.bath_particles.get(idx).and_then(|p| p.serial){
      details.push(format!("serial {}", serial));
    }
    if let Ok(cell_id) = self.cell_id(idx){
      details.push(format!("cell {}", cell_id));
    }
    if details.is_empty(){
      format!("bath particle {}", idx)
    }else{
      format!("bath particle {} ({})", idx, details.join(", "))
    }
  }
  //----------------------------------------------------------------------------
  /// This function identifies which pbc copy of the primary cell
  /// `particle_particle` with index `idx` resides in.
  pub fn cell_id(&self, idx: usize) -> Result<usize,CluEError>
  {
    let Some(&cell_id) = self.cell_ids.get(idx) else{
      return Err(CluEError::CannotFindCellID(idx));
    };

    Ok(cell_id)
  }
  //----------------------------------------------------------------------------
  /// This function returns the ID number of the molecule that particle `idx`
  /// is in.
  pub fn molecule_id(&self,idx: usize) -> usize{

    let idx0 = self.primary_cell_indices[idx];
   
    self.molecule_ids[idx0]

  }
  //----------------------------------------------------------------------------
  /// This function retrieves the reference index of the bath particle with
  /// index `bath_index`.
  /// The reference index of the the central spin in zero, and the first
  /// bath particle has index 1.
  pub fn get_reference_index_from_bath_index(&self, bath_index: usize) 
    -> Result<usize,CluEError>
  {
    if bath_index >= self.bath_particles.len(){
      return Err(CluEError::CannotFindRefIndexFromBathIndex(bath_index));
    }
    Ok(bath_index + 1)
  }
  //----------------------------------------------------------------------------
  /// This function retrieves the bath index of the bath particle with
  /// reference index `ref_index`.
  /// The reference index of the the central spin in zero, and the first
  /// bath particle has index 1.
  pub fn get_bath_index_from_reference_index(&self, ref_index: usize) 
    -> Result<usize,CluEError>
  {
    let bath_index = ref_index - 1;
    if bath_index >= self.bath_particles.len() {
      return Err(CluEError::CannotFindBathIndexFromRefIndex(bath_index));
    }
    Ok(bath_index)
  }
  //----------------------------------------------------------------------------
  /// This function retrieves the bath index of `n`th active particle.
  pub fn get_bath_index_of_nth_active(&self, n: usize) 
    -> Result<usize,CluEError>
  {
    if n >= self.nth_active_to_reference_index.len(){
      return Err(CluEError::CannotFindRefIndexFromNthActive(n));
    }
    Ok(self.nth_active_to_reference_index[n] - 1)
  }
  //----------------------------------------------------------------------------
  pub fn get_positions(&self,indices: &[usize]) -> Vec::<Vector3D>{
    let mut positions = Vec::<Vector3D>::with_capacity(indices.len());

    for &index in indices.iter(){
      positions.push(self.bath_particles[index].coordinates.clone());
    }

    positions
  }
  //----------------------------------------------------------------------------
  /// This function retrieves the reference index of `n`th active particle.
  /// The reference index of the the central spin in zero, and the first
  /// bath particle has index 1.
  /// The central spin is always active and corresponds to `n=0`.
  pub fn get_reference_index_of_nth_active(&self, n: usize)
    -> Result<usize,CluEError>
  {
    if n >= self.nth_active_to_reference_index.len(){
      return Err(CluEError::CannotFindRefIndexFromNthActive(n));
    }
    Ok(self.nth_active_to_reference_index[n])

  }
  //----------------------------------------------------------------------------
  pub fn set_serials(&mut self) -> Result<(),CluEError>{
  
    self.map_serial_id_to_bath_index = HashMap::<(u32,usize),usize>::with_capacity(
        self.bath_particles.len());

    for (bath_idx, particle) in self.bath_particles.iter().enumerate(){
      let cell_id = self.cell_id(bath_idx)?;
      if let Some(serial) = particle.serial{
        self.map_serial_id_to_bath_index.insert((serial,cell_id),bath_idx);
      }
    }
    Ok(())
  }
  //----------------------------------------------------------------------------
  /// This function builds `nth_active_to_reference_index`, which maps
  /// the set of active particles to the set of all system particles.
  pub fn map_nth_active_to_reference_indices(&mut self){

    let number_active = self.number_active();
    self.active_indices = Vec::<usize>::with_capacity(number_active);
    self.bath_indices_to_active_indices = (0..self.bath_particles.len())
        .map(|_| None).collect::<Vec::<Option<usize>>>();

    let mut act_to_ref = Vec::<usize>::with_capacity(number_active + 1);

    act_to_ref.push(0);

    for (bath_index,particle) in self.bath_particles.iter().enumerate(){
      if particle.active{ 
        self.bath_indices_to_active_indices[bath_index] 
            = Some(act_to_ref.len());
        self.active_indices.push(bath_index);
        act_to_ref.push(bath_index + 1);
      }
    }

    self.nth_active_to_reference_index = act_to_ref;
  }
  //----------------------------------------------------------------------------
  /// This function takes a reference index and returns either `Ok(n)`,
  /// where when counting active particles in bath_particles, particle
  /// reference_index is the nth active particle.
  pub fn get_nth_active_from_reference_index(&self, reference_index: usize) 
    -> Result<usize,CluEError>
  { 
    // Check that the particle is a bath particle.
    if reference_index == 0{
      return Err(CluEError::CentralSpinDoesNotHaveAnActiveIndex);
    }
    let bath_index = reference_index - 1;

    if bath_index >= self.bath_particles.len(){
      return Err(CluEError::CannotFindParticleForRefIndex(reference_index));
    }

    if !self.bath_particles[bath_index].active{
      return Err(CluEError::ParticleIsNotActive(reference_index));
    }

    // Count active particle upto and including the bath_index particle.
    let mut nth_active = 0;

    for (ii,particle) in self.bath_particles.iter().enumerate(){
      if particle.active{
        nth_active += 1;
      }
      if ii == bath_index{
        break;
      }
    }

    let ref_idx = self.get_reference_index_of_nth_active(nth_active)?;
    if ref_idx != reference_index {
      return Err(CluEError::CannotFindParticleForRefIndex(reference_index));
    }

    Ok(nth_active)
  }
  //----------------------------------------------------------------------------
  /// This function takes a list of PDB serial numbers an returns the 
  /// centroid position.
  pub fn centroid_over_serials(&self, serials: Vec::<u32>) 
    -> Result<Vector3D,CluEError>
  {
    let mut filter = ParticleFilter::new();
    filter.serials = serials;
    filter.indices = math::unique(self.primary_cell_indices.clone());

    self.centroid_over_groups(&[&filter])
  }
  //----------------------------------------------------------------------------
  /// This function finds the centroid over all particles that pass any of
  /// `filters`.
  /// It returns an error if no particle passes.
  pub fn centroid_over_groups(&self, filters: &[&ParticleFilter])
    -> Result<Vector3D,CluEError>
  {
    let mut r_ave = Vector3D::zeros();
    let mut count = 0.0;

    for filter in filters.iter(){
      let indices = filter.filter(self);

      for &idx in indices.iter(){
        let r = &self.bath_particles[idx].coordinates;
        r_ave = &r_ave + r;
        count += 1.0;
      }
    }
    if count == 0.0{
      return Err(CluEError::CentroidOfNoParticles);
    }
    r_ave = r_ave.scale(1.0/count);

    Ok(r_ave)
  }
  //----------------------------------------------------------------------------
  /// This function returns the exchange coupling for particle `particle_index`.
  pub fn extract_exchange_coupling(&self, particle_index: usize,
      config: &Config)
    -> f64
  {
    let Some(isotope_properties) = self.extract_isotope_properties(
        particle_index,config) 
    else{
      return 0.0;
    };

    isotope_properties.exchange_coupling.unwrap_or(0.0)
  }
  //----------------------------------------------------------------------------
  /// This function returns the electric quadrupole coupling for particle 
  /// `particle_index`.
  pub fn extract_electric_quadrupole_specifier<'a>(&self, particle_index: usize,
      config: &'a Config)
    -> Option<&'a TensorSpecifier>
  {
    let isotope_properties = self.extract_isotope_properties(
        particle_index,config)?;

    isotope_properties.electric_quadrupole_coupling.as_ref()
  }
  //----------------------------------------------------------------------------
  /// This function returns the zero-field coupling for particle 
  /// `particle_index`.
  pub fn extract_zerofield_specifier<'a>(&self, particle_index: usize,
      config: &'a Config)
    -> Option<&'a TensorSpecifier>
  {
    let isotope_properties = self.extract_isotope_properties(
        particle_index,config)?;

    isotope_properties.zerofield_coupling.as_ref()
  }
  //----------------------------------------------------------------------------
  /// This function returns the g-matrix for particle `particle_index`.
  pub fn extract_g_matrix_specifier<'a>(&self, particle_index: usize,
      config: &'a Config)
    -> Option<&'a TensorSpecifier>
  {
    let isotope_properties = self.extract_isotope_properties(
        particle_index,config)?;

    isotope_properties.g_matrix.as_ref()
  }
  //----------------------------------------------------------------------------
  /// This function returns the info to determine the hyperfine coupling for 
  /// particle `particle_index`.
  pub fn extract_hyperfine_specifier<'a>(&self, particle_index: usize,
      config: &'a Config)
    -> Option<&'a TensorSpecifier>
  {

    let isotope_properties = self.extract_isotope_properties(
        particle_index,config)?;

    isotope_properties.hyperfine_coupling.as_ref()
  }
  //----------------------------------------------------------------------------
  /// This function returns the `&IsotopeProperties` that appies to particle 
  /// `particle_index`.
  pub fn extract_isotope_properties<'a>(&self, particle_index: usize,
      config: &'a Config)
    -> Option<&'a IsotopeProperties>
  {
    let particle_config = self.particle_config_for(particle_index,config)?;

    let properties = particle_config.properties.as_ref()?;

    let key = self.bath_particles[particle_index].isotope.to_string();
    
    properties.isotope_properties.get(&key)

  }
  //----------------------------------------------------------------------------
  /// This function returns the index into `extracell_particle_config_ids` and
  /// `extracell_cosubstitution_groups` for unit cell `cell_id`.
  /// Unit cells with the same groups share an index; 
  /// when no extracell filter depends on the cell, all unit cells share 
  /// index 0.
  /// The primary cell uses `particle_config_ids` and `cosubstitution_groups`
  /// instead.
  pub fn extracell_group_index(&self, cell_id: usize) -> usize{
    self.extracell_group_indices.get(cell_id).copied().unwrap_or(0)
  }
  //----------------------------------------------------------------------------
  /// This function returns the `ParticleConfig` that applies to particle 
  /// `particle_index`, taking into account which unit cell the particle is in.
  pub fn particle_config_for<'a>(&self, particle_index: usize,
      config: &'a Config)
    -> Option<&'a ParticleConfig>
  {
    let particle_index_0 = self.primary_cell_indices[particle_index];

    let cell_id = self.cell_id(particle_index).ok()?;

    if cell_id == 0{
      let p_cfg_id = self.particle_config_ids[particle_index_0]?;
      return Some(&config.particles[p_cfg_id]);
    }

    let group_idx = self.extracell_group_index(cell_id);
    let p_cfg_id 
      = self.extracell_particle_config_ids[group_idx][particle_index_0]?;
    Some(&config.extracell_particles[p_cfg_id])
  }
  //----------------------------------------------------------------------------
  // This function returns the largest spin multiplicity that primary cell 
  // particle `particle_index0` can have, when it is paired to 
  // `particle_configs` by `config_ids`.
  // This is the largest multiplicity in the isotopic distribution of the 
  // group, if the group has one, and the multiplicity of the current isotope
  // otherwise.
  fn max_spin_multiplicity_for_particle(&self, particle_index0: usize,
      config_ids: &[Option<usize>], particle_configs: &[ParticleConfig])
    -> usize
  {
    if let Some(id) = config_ids[particle_index0]{
      if let Some(mult) = particle_configs[id].max_possible_spin_multiplicity()
      {
        return mult;
      }
    }
    self.bath_particles[particle_index0].isotope.spin_multiplicity()
  }
  //----------------------------------------------------------------------------
  // This function returns `true` if any particle in `cosubstitution_group`
  // can have a spin when paired to `particle_configs` by `config_ids`.
  fn group_can_have_spin(&self, cosubstitution_group: &[usize],
      config_ids: &[Option<usize>], particle_configs: &[ParticleConfig])
    -> bool
  {
    cosubstitution_group.iter().any(|&idx0| 
        self.max_spin_multiplicity_for_particle(idx0, config_ids,
          particle_configs) > 1)
  }
  //----------------------------------------------------------------------------
  // This function searches the user specified particle configuration (if any),
  // and determines which one each particle goes with.
  // If `cell` is `Some(cell_id)`, the pairing is for the copies of the
  // primary cell particles in cell `cell_id`.
  // This function returns a error if multiple filter cover by the same 
  // particle. 
  fn pair_particle_configs(&self, particle_configs: &[ParticleConfig],
      cell: Option<usize>) 
    -> Result< Vec::<Option<usize>>,CluEError>
  {
  
    // Initialize pairings.
    let n_particles = match cell{
      Some(_) => self.cell_indices.len(),
      None => self.bath_particles.len(),
    };

    let mut particle_config_ids = (0..n_particles).map(|_| None).
      collect::<Vec::<Option<usize>>>();

    // Pair particles with configs.
    for (id,particle_config) in particle_configs.iter().enumerate(){
      if let Some(filter) = &particle_config.filter{
        let indices = match cell{
          Some(cell_id) => filter.filter_in_cell(self,cell_id),
          None => filter.filter(self),
        };

        for idx in indices{
          if let Some(prev_id) = particle_config_ids[idx]{
            return Err(CluEError::FiltersOverlap(
              particle_configs[prev_id].label.to_string(),
              particle_config.label.to_string()
            ));
          }
          particle_config_ids[idx] = Some(id);
        }
      
      } 
    }
    
    Ok(particle_config_ids)
  }
  //----------------------------------------------------------------------------
  // This function checks that the particles span at most two unit cells 
  // along each cell edge, where `reciprocal_vectors` are the reciprocal 
  // vectors of the unit cell.
  // A periodic structure cannot be much larger than its own unit cell, 
  // so a larger span means that the unit cell does not describe 
  // the structure.
  fn check_structure_fits_cell(&self, reciprocal_vectors: &[Vector3D;3])
    -> Result<(),CluEError>
  {
    const MAX_SPAN: f64 = 2.0;
    for (axis, g) in ["a","b","c"].iter().zip(reciprocal_vectors.iter()){
      let mut f_min = f64::INFINITY;
      let mut f_max = f64::NEG_INFINITY;
      for particle in self.bath_particles.iter(){
        let f = g.dot(&particle.coordinates);
        f_min = f64::min(f_min,f);
        f_max = f64::max(f_max,f);
      }
      if f_max - f_min > MAX_SPAN{
        return Err(CluEError::StructureLargerThanCell(axis.to_string(),
              f_max - f_min));
      }
    }
    Ok(())
  }
  //----------------------------------------------------------------------------
  /// This function saves the bath particles in csv format.
  pub fn bath_to_csv(&self, filename: &str, config: &Config) 
    -> Result<(),CluEError>
  {
    let file = match File::create(filename){
      Ok(file) => file,
      Err(err) => return Err(CluEError::CannotCreateFile(
          filename.to_string(), err.to_string())),
    };

    let n_char_f64 = 16;
    let n_chars_per_line = 4*n_char_f64;
    let n_spins = self.bath_particles.len();

    let bytes_per_char = 32;

    let n_bytes = bytes_per_char*(n_spins+1)*n_chars_per_line;

    let mut stream = BufWriter::with_capacity(n_bytes,file);
    
    let line = "index,particle,x,y,z,active,cell_id,group\n";
    if let Err(err) = stream.write_all(line.as_bytes()){
      return Err(CluEError::CannotWriteFile(filename.to_string(),
            err.to_string()));
    }    

    for (ii, particle) in self.bath_particles.iter().enumerate(){

      let r = &particle.coordinates - &self.pdb_origin; 

      let idx = self.get_reference_index_from_bath_index(ii)?;

      let cell_id = self.cell_id(ii)?;

      let group_label = match self.particle_config_for(ii,config){
        Some(particle_config) => &particle_config.label,
        None => "none",
      };

      let line = format!("{},{},{},{},{},{},{},{}\n",
          idx, particle.isotope,
          r.x()/ANGSTROM, r.y()/ANGSTROM, r.z()/ANGSTROM,
          particle.active,cell_id,group_label);
    
      if let Err(err) = stream.write_all(line.as_bytes()){
        return Err(CluEError::CannotWriteFile(filename.to_string(),
              err.to_string()));
      }
    }

    // Dropping a BufWriter ignores write errors, so flush explicitly.
    if let Err(err) = stream.flush(){
      return Err(CluEError::CannotWriteFile(filename.to_string(),
            err.to_string()));
    }

    Ok(())
  }
}

//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//------------------------------------------------------------------------------
/// This function reads model `model_idx` (0 for the first) of the 
/// structure file `filename` into a `Structure`: a CIF file (PDBx/mmCIF or
/// core CIF, `cif::parse_cif()`) if its name ends in ".cif" or ".mmcif" (in
/// any case) or if its first line that is not blank or a comment starts 
/// with "data_", and a PDB file (`pdb::read_pdb()`) otherwise.
/// If the file lists symmetry operators that are not the identity (CIF
/// symmetry operators, PDB REMARK 290 SMTRY records), or, for a file with
/// a unit cell and no listed operators, if its space group symbol (PDB 
/// CRYST1, CIF Hall or Hermann-Mauguin symbol) is not P 1, the structure 
/// is expanded to space group P 1 (`RawStructure::into_structure()`).
/// Symmetry images of one atom closer than `site_tolerance` (meters) are one
/// site (`raw_structure::site_tolerance()`).
/// The residue sequence numbers and the serials follow `settings` 
/// (`structure.residue_numbers`, `structure.serials`): those of the file, 
/// or numbers in file order; core CIF files have no residue numbers and 
/// number their atoms in file order.
/// Compressed files (".gz") are not read.
pub(crate) fn read_structure_file(filename: &str, model_idx: usize,
    site_tolerance: f64, settings: ReaderSettings) 
  -> Result<Structure,CluEError>
{
  if filename.to_lowercase().ends_with(".gz"){
    return Err(CluEError::CompressedStructureFile(filename.to_string()));
  }
  if is_cif_file(filename)?{
    cif::parse_cif(filename, model_idx, site_tolerance, settings)
  }else{
    pdb::read_pdb(filename, model_idx, settings)?
      .into_structure(site_tolerance)
  }
}
//------------------------------------------------------------------------------
/// `ReaderSettings` holds the settings of the structure file readers:
/// - `residue_numbering`: `structure.residue_numbers`;
/// - `serial_numbering`: `structure.serials`;
/// - `replace_file_bonds`: whether `structure.infer_bonds` replaces the 
///   bonds of the file (`where = "replace"`), so that a PDB reader with
///   `SerialNumbering::Sequential` skips CONECT records that name a serial
///   that occurs more than once (see `pdb::read_pdb()`).
///
/// The default is the numbers of the file, with the bonds of the file kept.
#[derive(Debug,Clone,Copy,PartialEq)]
pub struct ReaderSettings{
  pub residue_numbering: ResidueNumbering,
  pub serial_numbering: SerialNumbering,
  pub replace_file_bonds: bool,
}

impl Default for ReaderSettings{
  fn default() -> Self{
    ReaderSettings{residue_numbering: ResidueNumbering::File,
      serial_numbering: SerialNumbering::File, replace_file_bonds: false}
  }
}

impl ReaderSettings{
  //----------------------------------------------------------------------------
  /// This function returns the `ReaderSettings` of `config`. 
  /// `set_defaults()` sets the residue and serial numbering; without it,
  /// the numbers are those of the file, the default.
  pub fn from_config(config: &Config) -> Self{
    let replace_file_bonds = matches!(&config.infer_bonds,
        Some(InferBondsSetting::On(infer_bonds))
        if infer_bonds.selection == Some(BondSelection::Replace));
    ReaderSettings{
      residue_numbering: config.residue_numbering
        .unwrap_or(ResidueNumbering::File),
      serial_numbering: config.serial_numbering
        .unwrap_or(SerialNumbering::File),
      replace_file_bonds,
    }
  }
}
//------------------------------------------------------------------------------
// This function returns `true` if `filename` is a CIF file, as described in
// `read_structure_file()`.
fn is_cif_file(filename: &str) -> Result<bool,CluEError>{
  let lower = filename.to_lowercase();
  if lower.ends_with(".cif") || lower.ends_with(".mmcif"){
    return Ok(true);
  }

  let file = match std::fs::File::open(filename){
    Ok(file) => file,
    Err(err) => return Err(CluEError::CannotOpenFile(
        filename.to_string(), err.to_string())),
  };
  for line in std::io::BufRead::lines(std::io::BufReader::new(file)){
    let line = match line{
      Ok(line) => line,
      // Text that is not UTF-8 is not a CIF data block header.
      Err(_) => return Ok(false),
    };
    let line = line.trim_start_matches('\u{feff}').trim();
    if line.is_empty() || line.starts_with('#'){
      continue;
    }
    return Ok(line.get(..5).is_some_and(|start| 
          start.eq_ignore_ascii_case("data_")));
  }
  Ok(false)
}
//------------------------------------------------------------------------------
// This function returns the reciprocal vectors g_i of the unit cell with 
// edges `cell_edges`, defined by g_i·a_j = δ_ij, so that g_i·r is the 
// fractional coordinate of r along a_i, and 1/|g_i| is the thickness of the
// unit cell normal to the plane of the other two edges.
// It returns `None` if the unit cell has no volume.
pub(crate) fn reciprocal_vectors(cell_edges: &[Vector3D]) 
  -> Option<[Vector3D;3]>
{
  if cell_edges.len() != 3{
    return None;
  }
  let [a,b,c] = [&cell_edges[0], &cell_edges[1], &cell_edges[2]];
  let volume = a.dot(&b.cross(c));
  if volume == 0.0 || !volume.is_finite(){
    return None;
  }
  Some([
    b.cross(c).scale(1.0/volume),
    c.cross(a).scale(1.0/volume),
    a.cross(b).scale(1.0/volume),
  ])
}
//------------------------------------------------------------------------------

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[cfg(test)]
mod tests{
  use super::*;

  //use crate::config::lexer::get_tokens_from_line;
  use rand_chacha::{rand_core::SeedableRng, ChaCha20Rng};
  use crate::io::FromTOMLString;
  //----------------------------------------------------------------------------
  #[test]
  fn test_build_structure(){
    let mut config = Config::from_toml_string(r##"
        structure.file = "assets/TEMPO.pdb"
        structure.radius = 20
        central_spin.position = [28,29]
        pulse_sequence.number_timepoints = [101]
        pulse_sequence.tau_increments = [1e-1]
        cluster_expansion.method = "cce"
        cluster_expansion.max_cluster_size = 2
        conditions.magnetic_field = 1.2
        structure.replicate_unit_cell = true

        [[groups]]
        name = "tempo_h"
        require.elements = ["H"]

        1H.c3_tunnel_splitting = 80e-3
        "##).unwrap();

    config.set_defaults().unwrap();

    let mut rng = ChaCha20Rng::from_entropy();

    let structure = Structure::build_structure(&mut rng,&config).unwrap();

    // Several structure files are built one by one.
    let mut two_files = config.clone();
    two_files.structure_files = Some(vec![
      crate::config::StructureFileSpec{pattern: "assets/TEMPO.pdb".to_string(),
        weight: None},
      crate::config::StructureFileSpec{
        pattern: "assets/1omp_K26R1_0.003228966616048703.pdb".to_string(),
        weight: None}]);
    assert_eq!(Structure::build_structure(&mut rng,&two_files).unwrap_err(),
        CluEError::MultipleStructureFiles(2));

    assert_eq!(structure.number_active(),19);
  }
  //----------------------------------------------------------------------------
  //----------------------------------------------------------------------------
  #[test]
  fn test_particle_label(){
    use crate::elements::Element;
    let mut particle = Particle::new(Element::Hydrogen, 0.0, 0.0, 0.0);
    particle.serial = Some(12);
    let without_serial = Particle::new(Element::Carbon, 1.0, 0.0, 0.0);
    let structure = Structure::new(vec![particle, without_serial],
        AdjacencyList::with_capacity(2), Vec::<Vector3D>::new());
    assert_eq!(structure.particle_label(0), 
        "bath particle 0 (serial 12, cell 0)");
    assert_eq!(structure.particle_label(1), "bath particle 1 (cell 0)");
    assert_eq!(structure.particle_label(5), "bath particle 5");
  }
  //----------------------------------------------------------------------------
  // Writing to /dev/full fails with ENOSPC (os error 28), on the first
  // write or, for buffered writers, on the flush. The error must be
  // reported with its reason.
  #[cfg(target_os = "linux")]
  #[test]
  fn test_writers_report_write_errors(){
    let mut config = Config::from_toml_string(r##"
        structure.file = "assets/TEMPO.pdb"
        structure.radius = 20
        central_spin.position = [28,29]
        pulse_sequence.number_timepoints = [101]
        pulse_sequence.tau_increments = [1e-1]
        cluster_expansion.method = "cce"
        cluster_expansion.max_cluster_size = 2
        conditions.magnetic_field = 1.2
        structure.replicate_unit_cell = false

        [[groups]]
        name = "tempo_h"
        require.elements = ["H"]

        1H.c3_tunnel_splitting = 80e-3
        "##).unwrap();
    config.set_defaults().unwrap();
    let mut rng = ChaCha20Rng::seed_from_u64(0);
    let structure = Structure::build_structure(&mut rng,&config).unwrap();
    let Some(exchange_groups) = &structure.exchange_groups else{
      panic!("TEMPO should have methyl exchange groups");
    };

    let full = "/dev/full";
    let results = [
      ("bath_to_csv", structure.bath_to_csv(full, &config)),
      ("write_pdb", structure.write_pdb(full)),
      ("exchange_groups", exchange_groups.to_csv(full, &structure)),
    ];
    for (name, result) in results{
      let Err(CluEError::CannotWriteFile(file, reason)) = result else{
        panic!("{}: expected CannotWriteFile, got {:?}", name, result);
      };
      assert_eq!(file, full, "{}", name);
      assert!(reason.contains("os error 28"), "{}: {}", name, reason);
    }

    // The same writers succeed on a regular file.
    let path = std::env::temp_dir().join(format!(
          "clue_oxide_test_writers_{}.txt", std::process::id()));
    let path = path.to_str().unwrap();
    assert_eq!(structure.bath_to_csv(path, &config), Ok(()));
    assert_eq!(structure.write_pdb(path), Ok(()));
    assert_eq!(exchange_groups.to_csv(path, &structure), Ok(()));
    std::fs::remove_file(path).unwrap();
  }
  //----------------------------------------------------------------------------
  // The reader settings follow structure.residue_numbers, 
  // structure.serials, and structure.infer_bonds.where = "replace".
  #[test]
  fn test_reader_settings_from_config(){
    let settings = |lines: &str| {
      let mut config = Config::from_toml_string(
          &format!("[structure]\n{}\n", lines)).unwrap();
      config.set_defaults().unwrap();
      ReaderSettings::from_config(&config)
    };
    assert_eq!(settings(""), ReaderSettings::default());
    assert_eq!(ReaderSettings::from_config(&Config::default()), 
        ReaderSettings::default());
    assert_eq!(settings("residue_numbers = \"sequential\"\n\
serials = \"sequential\"\ninfer_bonds = {where = \"replace\"}"),
      ReaderSettings{residue_numbering: ResidueNumbering::Sequential,
        serial_numbering: SerialNumbering::Sequential,
        replace_file_bonds: true});
    for infer_bonds in ["false", "true", "{where = \"add\"}", 
      "{where = \"missing\"}"]
    {
      assert!(!settings(&format!("infer_bonds = {}", infer_bonds))
          .replace_file_bonds, "{}", infer_bonds);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_read_structure_file_detects_the_format(){
    let dir = std::env::temp_dir().join(format!(
          "clue_oxide_test_read_structure_file_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = |name: &str| dir.join(name).to_str().unwrap().to_string();
    let tolerance = raw_structure::site_tolerance(None);

    // A CIF file found by its first line, with a name that is not .cif,
    // and by an upper case extension; a PDB file with any other name.
    let cif_text = std::fs::read_to_string("assets/TEMPO.cif").unwrap();
    let pdb_text = std::fs::read_to_string("assets/TEMPO.pdb").unwrap();
    std::fs::write(path("tempo.structure"), 
        format!("# comment\n\n{}", cif_text)).unwrap();
    std::fs::write(path("TEMPO.CIF"), &cif_text).unwrap();
    std::fs::write(path("tempo.ent"), &pdb_text).unwrap();
    for name in ["tempo.structure", "TEMPO.CIF", "tempo.ent"]{
      assert!(is_cif_file(&path(name)).unwrap() == (name != "tempo.ent"),
          "{}", name);
      let structure = read_structure_file(&path(name), 0, tolerance,
          ReaderSettings::default()).unwrap();
      assert_eq!(structure.bath_particles.len(), 29);
    }
    assert!(is_cif_file("assets/TEMPO.pdb").map(|b| !b).unwrap());

    // Compressed files are not read.
    for name in ["tempo.cif.gz", "tempo.pdb.GZ"]{
      assert_eq!(read_structure_file(&path(name), 0, tolerance,
          ReaderSettings::default()).unwrap_err(),
          CluEError::CompressedStructureFile(path(name)));
    }
    std::fs::remove_dir_all(&dir).unwrap();
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_read_structure_file_expands_pdb_symmetry(){
    // P 1 2 1 with a carbon 0.005 angstroms from the twofold axis: its two
    // images are 0.01 angstroms apart, so they are one site with a site 
    // tolerance of 0.02 angstroms and two with 0.001 angstroms.
    let filename = std::env::temp_dir().join(format!(
          "clue_oxide_test_pdb_symmetry_{}.pdb", std::process::id()));
    let filename = filename.to_str().unwrap();
    let smtry = |row: usize, number: usize, r: [f64;3]| format!(
        "REMARK 290   SMTRY{}{:>4}{:>10.6}{:>10.6}{:>10.6}{:>15.5}", row,
        number, r[0], r[1], r[2], 0.0);
    let lines = [
      "CRYST1   10.000   12.000   14.000  90.00  95.00  90.00 P 1 2 1       2"
        .to_string(),
      smtry(1, 1, [1.0, 0.0, 0.0]), smtry(2, 1, [0.0, 1.0, 0.0]),
      smtry(3, 1, [0.0, 0.0, 1.0]),
      smtry(1, 2, [-1.0, 0.0, 0.0]), smtry(2, 2, [0.0, 1.0, 0.0]),
      smtry(3, 2, [0.0, 0.0, -1.0]),
      "ATOM      1  C1  LIG A   1       0.005   3.000   0.000  1.00  0.00  \
         C".to_string(),
    ];
    std::fs::write(filename, lines.join("\n")).unwrap();
    for (tolerance, n_atoms) in [(0.02*ANGSTROM, 1), (0.001*ANGSTROM, 2)]{
      let structure = read_structure_file(filename, 0, tolerance,
          ReaderSettings::default()).unwrap();
      assert_eq!(structure.bath_particles.len(), n_atoms, "{}", tolerance);
      assert_eq!(structure.space_group, Some("P 1".to_string()));
    }
    std::fs::remove_file(filename).unwrap();
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_build_structure_from_cif_files(){
    // The TEMPO structure from its PDB and mmCIF files is the same.
    let toml = |file: &str| format!(r##"
        structure.file = "{}"
        structure.radius = 20
        central_spin.position = [28,29]
        pulse_sequence.number_timepoints = [101]
        pulse_sequence.tau_increments = [1e-1]
        cluster_expansion.method = "cce"
        cluster_expansion.max_cluster_size = 2
        conditions.magnetic_field = 1.2
        structure.replicate_unit_cell = true

        [[groups]]
        name = "tempo_h"
        require.elements = ["H"]
        "##, file);
    let build = |file: &str| {
      let mut config = Config::from_toml_string(&toml(file)).unwrap();
      config.set_defaults().unwrap();
      let mut rng = ChaCha20Rng::seed_from_u64(1);
      Structure::build_structure(&mut rng, &config).unwrap()
    };
    let from_pdb = build("assets/TEMPO.pdb");
    let from_cif = build("assets/TEMPO.cif");
    assert_eq!(from_pdb.bath_particles.len(), from_cif.bath_particles.len());
    for (p, q) in from_pdb.bath_particles.iter()
      .zip(from_cif.bath_particles.iter())
    {
      assert_eq!(p.coordinates, q.coordinates);
      assert_eq!((p.element, p.serial, p.active), (q.element, q.serial, 
            q.active));
    }
    assert_eq!(from_pdb.cell_offsets, from_cif.cell_offsets);
    assert_eq!(from_pdb.exchange_groups.as_ref().map(|e| 
          e.exchange_groups.len()), from_cif.exchange_groups.as_ref().map(|e|
          e.exchange_groups.len()));
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
