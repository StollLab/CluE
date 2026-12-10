use crate::clue_println;
use crate::config::{Config,CentralSpinCoordinates,ReplicateUnitCell};
use crate::CluEError;
use crate::cluster::connected_subgraphs::separate_into_connected_subgraphs;
use crate::physical_constants::{ANGSTROM,HBAR,MUB,MUN};
use crate::elements::Element;
use crate::isotopes::Isotope;
use crate::quantum::tensors::construct_symmetric_tensor_from_tensor_specifier;
use crate::structure::ParticleFilter;
use crate::structure::{Structure, exchange_groups::*}; 
use crate::structure::{ParticleConfig,ParticleProperties};
use crate::config::particle_config::Cosubstitute;
use crate::structure::IntegrationGrid;
use crate::structure::CentralSpin;
use crate::structure::reciprocal_vectors;
use crate::math;
use crate::space_3d::Vector3D;

use rand_chacha::ChaCha20Rng;

use num_complex::Complex64;
use ndarray::Array2;
type CxMat = Array2::<Complex64>;
// A group that places the central spin: its label, its filter, and the
// indices of the particles it selects.
type CentralSpinGroup<'a> = (&'a str, &'a ParticleFilter, Vec::<usize>);

impl Structure{
  /// This method uses an input `Config` to set the structure's
  /// spins and exchange groups.  The number of bath particle is unchanged.
  pub fn build_primary_structure(&mut self, 
      rng: &mut ChaCha20Rng, config: &Config)
    -> Result<(),CluEError>
    {

    (self.molecules, self.molecule_ids)  =
      separate_into_connected_subgraphs(&self.connections);

    // Make molecules whole across the unit cell boundary.
    // Particles can end up outside the unit cell; `set_cell_shifts()` 
    // accounts for this when it chooses the number of unit cells.
    self.reconnect_bonds(config)?;

    // Particle filters need the primary cell indices.
    self.init_primary_cell_indices();

    // Set the central spin as the origin, so that distance selections 
    // in the groups below are measured from the central spin.
    let weighted_coordinates = self.set_central_spin_position(config)?;
    
    self.set_spins(config)?;

    // Report particles that the groups cannot select for lack of a field.
    self.report_particles_missing_selection_fields(config);

    // Set methyl and primary amonium groups..
    self.set_exchange_groups();

    self.find_cosubstitution_groups(config)?;

    // Set the central spin properties.
    self.set_central_spin(rng,config,weighted_coordinates)?;

    Ok(())
  }  
  //----------------------------------------------------------------------------
  // This method sets up `primary_cell_indices`, `cell_indices`, and 
  // `cell_ids` for a structure that contains only the primary cell.
  fn init_primary_cell_indices(&mut self){
    let n_particles = self.bath_particles.len();
    self.primary_cell_indices = (0..n_particles).collect::<Vec::<usize>>();
    self.cell_ids = vec![0; n_particles];
    self.cell_indices = (0..n_particles).map(|idx| vec![Some(idx)])
      .collect::<Vec::<Vec::<Option<usize>>>>();
  }
  //----------------------------------------------------------------------------
  // This method returns, for each group `labels` that places the central
  // spin, its label, its filter, and the particles it selects, after
  // checking that the group exists, has a selection without a distance,
  // and selects particles.
  fn central_spin_group_filters<'a>(&self, labels: &'a [String],
      config: &'a Config) 
    -> Result<Vec::<CentralSpinGroup<'a>>,CluEError>
  {
    let mut groups = Vec::with_capacity(labels.len());
    for label in labels.iter(){

      let Some((_id, p_cfg)) = config.find_particle_config(label) else{
        return Err(CluEError::MissingFilter(label.to_string()))
      };

      let Some(filter) = &p_cfg.filter else{
        return Err(CluEError::GroupHasNoSelection(label.to_string()));
      };

      if filter.within_distance.is_some() 
        || filter.not_within_distance.is_some(){
        return Err(CluEError::CentroidGroupHasDistanceSelection(
              label.to_string()));
      }

      // Each group must contribute to the centroid.
      let indices = filter.filter(self);
      if indices.is_empty(){
        return Err(CluEError::CentralSpinSelectsNoParticles(format!(
                "group \"{}\", but that group selects no particles",
                label)));
      }

      groups.push((label.as_str(), filter, indices));
    }
    Ok(groups)
  }
  //----------------------------------------------------------------------------
  // This method checks that the particles selected by the groups that place
  // the central spin are of one symmetry image of a structure expanded to
  // P 1, or else of one molecule.
  // After an expansion, the images of a residue, chain, or atom name all
  // pass the same filter; if they are different molecules, the centroid
  // or the sites would spread the spin over several molecules. The images
  // of a molecule on a special position (e.g. on a 2-fold axis) are one
  // molecule, bonded across the symmetry element, and may be combined.
  // Without an expansion all images are `None`, so the check passes.
  fn check_central_spin_in_one_molecule(&self, groups: &[CentralSpinGroup])
    -> Result<(),CluEError>
  {
    let indices = groups.iter().flat_map(|(_, _, indices)| indices.iter());
    let images = math::unique(indices.clone()
        .map(|&idx| self.bath_particles[idx].symmetry_image)
        .collect::<Vec::<Option<u32>>>());
    if images.len() <= 1{
      return Ok(());
    }
    let molecules = math::unique(indices
        .map(|&idx| self.molecule_ids[idx])
        .collect::<Vec::<usize>>());
    if molecules.len() == 1{
      return Ok(());
    }

    // The images of each group; a group used in several sites is listed
    // once.
    let mut group_images = Vec::<(String,Vec::<u32>)>::new();
    for (label, _, indices) in groups.iter(){
      if group_images.iter().any(|(l, _)| l == label){
        continue;
      }
      let images = math::unique(indices.iter()
          .filter_map(|&idx| self.bath_particles[idx].symmetry_image)
          .collect::<Vec::<u32>>());
      group_images.push((label.to_string(), images));
    }
    Err(CluEError::CentralSpinSpansMolecules(group_images))
  }
  //----------------------------------------------------------------------------
  // This method finds the central spin position, sets it as the origin by
  // translating the bath particles, and returns the translated
  // central spin coordinates.
  // Distances are measured from the central spin, so a group that places
  // the central spin (`CentroidOverGroup`, `WeightedGroupCentroids`) and
  // uses a distance selection is an error.
  fn set_central_spin_position(&mut self, config: &Config) 
      -> Result<IntegrationGrid,CluEError>
  {

    let Some(central_spin_position) = &config.central_spin_position else{
      return Err(CluEError::NoCentralSpinPosition);
    };

    let mut weighted_coordinates = IntegrationGrid::new(3);
    match central_spin_position{
      CentralSpinCoordinates::CentroidOverGroup(labels) =>{
        let groups = self.central_spin_group_filters(labels, config)?;
        self.check_central_spin_in_one_molecule(&groups)?;
        let filters = groups.iter().map(|(_label, filter, _image)| *filter)
          .collect::<Vec::<&ParticleFilter>>();
        let r_ave = self.centroid_over_groups(&filters)?;
        weighted_coordinates.push(vec![r_ave.x(),r_ave.y(),r_ave.z()],1.0)?;
      },
      CentralSpinCoordinates::WeightedGroupCentroids(sites) =>{
        // Each site is the centroid of its groups, with its spin density.
        let mut all_groups = Vec::new();
        for site in sites.iter(){
          let groups = self.central_spin_group_filters(&site.labels, config)?;
          let filters = groups.iter().map(|(_label, filter, _image)| *filter)
            .collect::<Vec::<&ParticleFilter>>();
          let r_site = self.centroid_over_groups(&filters)?;
          weighted_coordinates.push(vec![r_site.x(),r_site.y(),r_site.z()],
              site.weight)?;
          all_groups.extend(groups);
        }
        // All sites are on one molecule.
        self.check_central_spin_in_one_molecule(&all_groups)?;
      },
      CentralSpinCoordinates::CentroidOverSerials(serials) => {
        // Each serial must contribute to the centroid.
        let missing = serials.iter().filter(|&&serial| 
            !self.bath_particles.iter().any(|p| p.serial == Some(serial)))
          .map(|serial| serial.to_string()).collect::<Vec::<String>>();
        if !missing.is_empty(){
          return Err(CluEError::CentralSpinSelectsNoParticles(format!(
                  "serials {:?}, but serial {} {} not in the structure",
                  serials, missing.join(", "), 
                  if missing.len() == 1 {"is"} else {"are"})));
        }

        let r_ave = self.centroid_over_serials(serials.clone())?;
        weighted_coordinates.push(vec![r_ave.x(),r_ave.y(),r_ave.z()],1.0)?;
      },
      CentralSpinCoordinates::XYZ(r) => {
        weighted_coordinates.push(vec![r.x(),r.y(),r.z()],1.0)?;
      },
      CentralSpinCoordinates::ProbabilityDistribution(grid) => 
        weighted_coordinates = grid.clone(),
    
    }

    // The origin is the weighted mean of the central spin coordinates.
    let Some(origin) = weighted_coordinates.weighted_mean() else{
      return Err(CluEError::InvalidSpinGridWeights(
            weighted_coordinates.weights.iter().fold(0.0, |sum, w| sum + w)));
    };
    if origin.iter().any(|x| !x.is_finite()){
      return Err(CluEError::CentralSpinPositionNotFinite(format!(
              "[{}, {}, {}]", origin[0]/ANGSTROM, origin[1]/ANGSTROM, 
              origin[2]/ANGSTROM)));
    }
    self.pdb_origin = Vector3D::from([origin[0],origin[1],origin[2]])
      .scale(-1.0);

    weighted_coordinates.translate_mut(
        &[self.pdb_origin.x(),self.pdb_origin.y(),self.pdb_origin.z() ]); 

    for particle in self.bath_particles.iter_mut(){
      particle.coordinates = &particle.coordinates + &self.pdb_origin;
    }

    Ok(weighted_coordinates)
  }
  //----------------------------------------------------------------------------
  // This method places the central spin into the system.
  // The central spin position should already be set by 
  // `set_central_spin_position()`.
  fn set_central_spin(&mut self, rng: &mut ChaCha20Rng, config: &Config,
      weighted_coordinates: IntegrationGrid) 
      -> Result<(),CluEError>
  {

    // TODO: move to config?
    let Some(isotope) = config.central_spin_identity else{
      return Err(CluEError::NoCentralSpinIdentity);
    };
    
    let Some(spin_multiplicity) = config.central_spin_multiplicity else{
      return Err(CluEError::NoCentralSpinMultiplicity);
    };

    let Some(g_matrix_specifier) = &config.central_spin_g_matrix else{
      return Err(CluEError::NoGMatrixSpecifier);
    };
    
    let (g_matrix,_) = construct_symmetric_tensor_from_tensor_specifier(rng,
        g_matrix_specifier, None, spin_multiplicity,self,config)?;
    
    let mu: f64 = if isotope == Isotope::Electron{
      -MUB
    } else {
      MUN
    };
    let gamma_matrix = g_matrix.scale(mu/HBAR);

    let (zerofield_tensor,zerofield_spherical_coefficients) 
        = match &config.central_spin_zerofield_coupling{
      Some(zerofield_specifier) => { 
        let (ten,coef) = construct_symmetric_tensor_from_tensor_specifier(rng,
            zerofield_specifier, None, spin_multiplicity,self,config)?;
        (Some(ten),coef)
      },
      None => (None,Vec::<CxMat>::new()),
    }; 

    self.central_particle = Some(CentralSpin{
        gamma_matrix,
        isotope,
        weighted_coordinates,
        spin_multiplicity,
        //transition,
        zerofield_tensor, 
        zerofield_spherical_coefficients,
        });


    Ok(())

  }
  //----------------------------------------------------------------------------
  // This method prints a message for each group with a list of serials, 
  // atom names, residues, chain IDs, or residue sequence numbers, 
  // if some particles do not have that field and so cannot be selected by it.
  fn report_particles_missing_selection_fields(&self, config: &Config){
    let mut reported = std::collections::HashSet::<String>::new();
    for particle_config in config.particles.iter()
      .chain(config.extracell_particles.iter())
    {
      let Some(filter) = &particle_config.filter else{ continue; };
      if !reported.insert(particle_config.label.clone()){ continue; }

      for (key, field, n_missing) 
        in filter.count_particles_missing_fields(self)
      {
        let (particles_have, them) = match n_missing{
          0 => continue,
          1 => ("particle has", "it"),
          _ => ("particles have", "them"),
        };
        clue_println!("Group \"{}\": {} {} no {}, \
so require.{} cannot select {}.", 
            particle_config.label, n_missing, particles_have, field, key, them);
      }
    }
  }
  //----------------------------------------------------------------------------
  // This method sets self.bath_spins_indices so that each element corresponds
  // to an element of self_bath_particles that has the potential to have a spin.
  // The extracell groups are set in `set_extracell_groups()`, 
  // once the cell offsets are known.
  fn set_spins(&mut self,config: &Config) -> Result<(),CluEError>
  {

    self.particle_config_ids 
      = self.pair_particle_configs(&config.particles,None)?;

    // Only the primary cell groups apply here; 
    // the copies in other unit cells are set in `extend_structure()`.
    let actives = (0..self.bath_particles.len()).map(|idx| 
        self.max_spin_multiplicity_for_particle(idx, &self.particle_config_ids,
          &config.particles) > 1
      ).collect::<Vec::<bool>>();

    for (particle, active) in self.bath_particles.iter_mut().zip(actives){
      particle.active = active;
    }

    Ok(()) 
  }
  //----------------------------------------------------------------------------
  
  //----------------------------------------------------------------------------
  // This method uses the PBCs to make molecules whole.
  // Starting from the lowest index particle of each molecule, each bonded
  // particle is moved by the lattice vector that brings it closest to the
  // particle it is bonded to, and the search continues from that particle.
  // Particles are only moved by lattice vectors, so the periodic system is
  // unchanged, and molecules that are already whole are not moved.
  // A unit cell much smaller than the structure, or one whose frame may
  // differ from that of the coordinates (`cell_frame_error`), is an error,
  // unless replicate_unit_cell = false, where the particles are left in place.
  fn reconnect_bonds(&mut self, config: &Config) -> Result<(),CluEError>
  {

    // TODO: Decide on better error handeling here.
    match self.cell_offsets.len(){
      0 => return Ok(()),
      3 => (),
      _ => return Err(CluEError::IncorrectNumberOfCellOffsets(
            self.cell_offsets.len(),3)),
    }

    // Reciprocal vectors, which give the fractional coordinates 
    // along the cell edges a, b, and c.
    let Some(reciprocal_vectors) = reciprocal_vectors(&self.cell_offsets) 
    else{
      clue_println!("The unit cell has no volume. \
Molecules will not be made whole across the cell boundary.");
      return Ok(());
    };
    let a = self.cell_offsets[0].clone();
    let b = self.cell_offsets[1].clone();
    let c = self.cell_offsets[2].clone();

    // The lattice vectors of a cell in another frame than the coordinates
    // would also scramble the structure.
    if let Some(err) = &self.cell_frame_error{
      if config.replicate_unit_cell == Some(ReplicateUnitCell::No){
        clue_println!("Warning: {}. Since structure.replicate_unit_cell = \
false, molecules will not be made whole across the cell boundary.", err);
        return Ok(());
      }
      return Err(err.clone());
    }

    // Moving particles by the lattice vectors of a unit cell that does not 
    // describe the structure would scramble it. Without replication the
    // unit cell is only used here, so the particles are left in place.
    if let Err(err) = self.check_structure_fits_cell(&reciprocal_vectors){
      if config.replicate_unit_cell == Some(ReplicateUnitCell::No){
        clue_println!("Warning: {}. Since structure.replicate_unit_cell = false, \
molecules will not be made whole across the cell boundary.", err);
        return Ok(());
      }
      return Err(err);
    }

    let mut is_placed = vec![false; self.bath_particles.len()];

    for molecule in self.molecules.iter(){
      let Some(&root) = molecule.iter().min() else{ continue; };
      is_placed[root] = true;
      let mut to_visit = vec![root];

      while let Some(idx0) = to_visit.pop(){
        let Some(neighbors) = self.connections.get_neighbors(idx0) else{
          continue;
        };

        for &idx in neighbors.iter(){
          if is_placed[idx]{ continue; }
          is_placed[idx] = true;
          to_visit.push(idx);

          // Find the lattice vector closest to the bond vector.
          let delta_r = &self.bath_particles[idx].coordinates
            - &self.bath_particles[idx0].coordinates;
          let n = reciprocal_vectors.iter()
            .map(|g| g.dot(&delta_r).round()).collect::<Vec::<f64>>();
          if n.iter().all(|&ni| ni == 0.0){ continue; }

          // Move the bonded particle next to particle idx0.
          let lattice_vector 
            = &(&a.scale(n[0]) + &b.scale(n[1])) + &c.scale(n[2]);
          self.bath_particles[idx].coordinates 
            = &self.bath_particles[idx].coordinates - &lattice_vector;
        }
      }
    }

    // Structures that are bonded to their own periodic copies, such as 
    // infinite polymers, cannot be made whole.
    const MAX_BOND: f64 = 3.0*ANGSTROM;
    let n_long = self.count_long_bonds(MAX_BOND);
    if n_long > 0{
      clue_println!("{} bonds are longer than {} angstroms after making \
molecules whole across the cell boundary.", n_long, MAX_BOND/ANGSTROM);
    }

    Ok(())
 }
 //-----------------------------------------------------------------------------
 // This function counts the bonds that are longer than `max_bond`.
 fn count_long_bonds(&self, max_bond: f64) -> usize{
   let mut n_long = 0;
   for idx0 in 0..self.connections.len(){
     let Some(neighbors) = self.connections.get_neighbors(idx0) else{
       continue;
     };
     for &idx in neighbors.iter(){
       if idx <= idx0{ continue; }
       let r = &self.bath_particles[idx].coordinates 
         - &self.bath_particles[idx0].coordinates;
       if r.norm() > max_bond{
         n_long += 1;
       }
     }
   }
   n_long
 }
 //-----------------------------------------------------------------------------
 // This function finds all the exchange groups and sets up the 
 // data structures for including exchange couplings in the spin Hamiltonian.
 // All the exchange couplings are initialized to zero.
 fn set_exchange_groups(&mut self){

   let exchange_groups = self.find_exchange_groups();
   
   // Initialize `exchange_group_ids`.
   let mut exchange_group_ids: Vec::<Option<usize>> 
     = (0..self.number()).map(|_| None).collect();

   // Loop through all exchange groups.
   for (ii,exchange_group) in exchange_groups.iter().enumerate(){
   
     //Loop through all hydrogens in the group.
     for h in exchange_group.indices(){

       // Set the group id for each hydrogen. 
       exchange_group_ids[h] = Some(ii);
     }
   }

   // Set default coupling to zero.
   let exchange_couplings: Vec::<f64> = (0..exchange_groups.len())
     .map(|_| 0.0).collect();

   self.exchange_groups = Some( ExchangeGroupManager{
     exchange_groups,
     exchange_group_ids,
     exchange_couplings,
   });
 }  
 //-----------------------------------------------------------------------------
 // This function searches through the structure and finds all methyl groups
 // and primary amonium groups, and returns the info as a 
 // `Vec::<ExchangeGroup>`.
 pub(crate) fn find_exchange_groups(&self) -> Vec::<ExchangeGroup> {
 
   // Five atoms are required to form a methyl group.
   let n_max: usize = self.number()/5;

   let mut exchange_groups = Vec::<ExchangeGroup>::with_capacity(n_max);

   for ii in 0..self.number(){

     let hydrogens = self.get_methyl_hydrogen_indices(ii);
      if let Some([h0,h1,h2]) = hydrogens {
        let r_carbon = self.bath_particles[ii].coordinates.clone();
        let r_h0 = self.bath_particles[h0].coordinates.clone();
        let r_h1 = self.bath_particles[h1].coordinates.clone();
        let r_h2 = self.bath_particles[h2].coordinates.clone();

        
        if self.bath_particles[ii].element == Element::Carbon{
          exchange_groups.push(ExchangeGroup::Methyl(
                C3Rotor::from(r_carbon, r_h0, r_h1, r_h2, [h0,h1,h2]) ));

        }else if self.bath_particles[ii].element == Element::Nitrogen{
          exchange_groups.push(ExchangeGroup::PrimaryAmonium(
                C3Rotor::from(r_carbon, r_h0, r_h1, r_h2, [h0,h1,h2]) ));
        }
      } 
   }

   exchange_groups
 }  
 //-----------------------------------------------------------------------------
 // This method takes an index of a methyl group carbon or of a primary amonium 
 // nitrogen and return the indices of the three bonded hyrogens.
 // If the index is not a C or N bonded to exacly three H, the the return value
 // is `None`; 
 // otherwise the return value is `Some([h[0], h[1], h[2] ])`,
 // where `h` is a list of the indices of the hydrogens in `bath_particles`.
 fn get_methyl_hydrogen_indices(&self, index: usize) ->Option<[usize;3] >{
   
   let particle = &self.bath_particles[index];

   if particle.element != Element::Carbon 
    && particle.element != Element::Nitrogen {
     return None;
   }

   // Get the list of bonded indices, if there are any.
   let connections: &Vec::<usize>;
   {
       let cnc = self.connections.get_neighbors(index)?;
     connections = cnc;
   }
   
   // Methyls and primary amoniums have four atoms bonded to the central
   // carbon and nitrogen respectively.
   if connections.len() != 4 { 
     return None;
   }

   let mut hydrons = Vec::<usize>::with_capacity(3);

   for idx in connections.iter() {

     if self.bath_particles[*idx].element == Element::Hydrogen{
       
       // Skip methane and amonium, which are not implemented. 
       if hydrons.len()==3{ return None;}

       hydrons.push(*idx);
     }
   }


   if hydrons.len()!=3{ return None;}

   Some([hydrons[0], hydrons[1], hydrons[2] ])
 }  
 //-----------------------------------------------------------------------------
   //----------------------------------------------------------------------------
  // TODO: find_cosubstitution_groups() is slow for large systems.
  // This function goes through each particle, applies secondary filters,
  // and records the cosubstitution_groups.
  fn find_cosubstitution_groups(&mut self, config: &Config)
    -> Result<(),CluEError>
  {
    self.cosubstitution_groups = self.build_cosubstitution_groups(
        &self.particle_config_ids, &config.particles, None)?;

    Ok(())
  }
  //----------------------------------------------------------------------------
  // This function returns the cosubstitution groups for the primary cell
  // particles paired to `particle_configs` by `config_ids`.
  // If `cell` is `Some(cell_id)`, the groups are for the copies of the 
  // primary cell particles in cell `cell_id`.
  pub(crate) fn build_cosubstitution_groups(&self, 
      config_ids: &[Option<usize>], particle_configs: &[ParticleConfig],
      cell: Option<usize>)
    -> Result<Vec::<Vec::<usize>>,CluEError>
  {

    let n_particles = config_ids.len();

    let mut cosubstitution_group_ids
      = Vec::<Option<usize>>::with_capacity(n_particles);
    for _ii in 0..n_particles{
      cosubstitution_group_ids.push(None);
    }

    let mut current_cosub_id = 0;


    // Loop through bath particles.
    for idx in 0..n_particles{

      let idx0 = self.primary_cell_indices[idx];
      // Check if there are custom properties for this particle.
      let Some(id) = config_ids[idx0] else{continue;};
      let Some(properties) = &particle_configs[id].properties else{continue;};
      if cosubstitution_group_ids[idx].is_some(){
        continue;
      }

      // Check if this particle has a filter.
      let filter: ParticleFilter;
      if let Some(fltr) = &particle_configs[id].filter{
        filter= fltr.clone();
      }else{
        filter = ParticleFilter::new();
      }

      // Set cosubstitution group for this particle.
      update_cosubstitution_ids(&mut cosubstitution_group_ids,
        idx, current_cosub_id, filter.clone(),properties,self,cell)?;
      current_cosub_id += 1;

    }
    for id in cosubstitution_group_ids.iter_mut(){
      if (*id).is_some() {continue;}
      *id = Some(current_cosub_id);
      current_cosub_id += 1;
    }
    let mut cosubstitution_groups
      = Vec::<Vec::<usize>>::with_capacity(current_cosub_id);
    for _ii in 0..current_cosub_id{
      cosubstitution_groups.push(Vec::<usize>::new());
    }
    for (idx,id_opt) in cosubstitution_group_ids.iter().enumerate(){
      let Some(id) = *id_opt else{
        return Err(CluEError::UnassignedCosubstitutionGroup(idx))
      };
      cosubstitution_groups[id].push(idx);
    }

    Ok(cosubstitution_groups)
  }

 //-----------------------------------------------------------------------------

}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
//------------------------------------------------------------------------------
// This function finds all the particles that cosubstitute with particle idx,
// and records them in cosubstitution_group_ids.
// If `cell` is `Some(cell_id)`, the filter is evaluated for the copies
// in cell `cell_id`.
fn update_cosubstitution_ids(
    cosubstitution_group_ids: &mut [Option<usize>],
    idx: usize,
    current_cosub_id: usize,
    filter: ParticleFilter,
    properties: &ParticleProperties,
    structure: &Structure,
    cell: Option<usize>)
    -> Result<(),CluEError>
  {
      let idx0 = structure.primary_cell_indices[idx];

      let filter_indices = |subset: &[usize]| -> Vec::<usize> {
        match cell{
          Some(cell_id) 
            => filter.filter_indices_in_cell(structure,subset,cell_id),
          None => filter.filter_indices(structure,subset),
        }
      };

      // Check if properties defines a cosubstitution set.
      // Each set contains particle `idx`, since a particle passes the filter
      // of its own group.
      let indices = match properties.cosubstitute{
        Some(Cosubstitute::Group) => match cell{
          Some(cell_id) => filter.filter_in_cell(structure,cell_id),
          None => filter.filter(structure),
        },
        Some(Cosubstitute::SameMolecule) => {
          let mol_id = structure.molecule_ids[idx0];
          filter_indices(&structure.molecules[mol_id])
        },
        Some(Cosubstitute::Particle) | None => vec![idx],
      };
      for index in indices.iter(){
        // A set is only built for an unassigned particle, and contains all
        // particles of its group that it shares a set with, so no particle 
        // is assigned twice.
        debug_assert!(cosubstitution_group_ids[*index].is_none());

        // Assign the particle to this cosubstitution group.
        cosubstitution_group_ids[*index] = Some(current_cosub_id)
      }

    Ok(())
  }
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>



//------------------------------------------------------------------------------
#[cfg(test)]
mod tests{
  use super::*;
  use crate::structure::pdb;
  use crate::config::Config;
  use crate::config::particle_config::ParticleConfig;
  use crate::config::CentralSpinCoordinates;
  use crate::cluster::adjacency::AdjacencyList;
  use crate::structure::particle::Particle;
  use crate::physical_constants::ANGSTROM;
  use rand::SeedableRng;

  //----------------------------------------------------------------------------
  // This function moves the particles in `indices` by `shift`.
  fn shift_particles(structure: &mut Structure, indices: &[usize],
      shift: &Vector3D)
  {
    for &idx in indices.iter(){
      structure.bath_particles[idx].coordinates 
        = &structure.bath_particles[idx].coordinates + shift;
    }
  }
  //----------------------------------------------------------------------------
  // This function reads TEMPO, optionally replaces its cell, and splits it 
  // across the cell boundary: a methyl carbon and two of its hydrogens are 
  // moved by +a, and the oxygen is moved by -b + c.
  // It returns the split structure and the original coordinates.
  fn split_tempo(cell: Option<Vec::<Vector3D>>) 
    -> (Structure, Vec::<Vector3D>)
  {
    let mut structure = pdb::parse_pdb("./assets/TEMPO.pdb",0).unwrap();
    if let Some(cell_edges) = cell{
      structure.cell_offsets = cell_edges;
    }
    assert_eq!(structure.cell_offsets.len(),3);
    let r_original = structure.bath_particles.iter()
      .map(|p| p.coordinates.clone()).collect::<Vec::<Vector3D>>();

    // Find a methyl group that does not contain the first particle.
    let (idx_c, hydrogens) = (1..structure.number()).find_map(|idx|
      structure.get_methyl_hydrogen_indices(idx).map(|h| (idx,h))
    ).unwrap();
    let idx_o = structure.bath_particles.iter()
      .position(|p| p.element == Element::Oxygen).unwrap();

    let a = structure.cell_offsets[0].clone();
    let b = structure.cell_offsets[1].clone();
    let c = structure.cell_offsets[2].clone();
    shift_particles(&mut structure,
        &[idx_c, hydrogens[0], hydrogens[1]], &a);
    shift_particles(&mut structure, &[idx_o], &(&c - &b));

    (structure, r_original)
  }
  //----------------------------------------------------------------------------
  // This function checks that `structure` has the coordinates `r_expected`.
  fn assert_coordinates(structure: &Structure, r_expected: &[Vector3D]){
    for (particle, r) in structure.bath_particles.iter().zip(r_expected){
      assert!((&particle.coordinates - r).norm() < 1e-6*ANGSTROM,
          "{} != {}",particle.coordinates, r);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_reconnect_bonds(){
    // Molecules split across the cell boundary are made whole again.
    let (mut structure, r_original) = split_tempo(None);
    (structure.molecules, structure.molecule_ids) 
      = separate_into_connected_subgraphs(&structure.connections);
    structure.reconnect_bonds(&Config::new()).unwrap();
    assert_coordinates(&structure,&r_original);
    assert_eq!(structure.count_long_bonds(3.0*ANGSTROM),0);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_reconnect_bonds_hexagonal_cell(){
    // The lattice vectors of oblique cells are handled.
    let gamma = 120.0f64.to_radians();
    let cell = vec![
      Vector3D::from([20.0, 0.0, 0.0]).scale(ANGSTROM),
      Vector3D::from([20.0*gamma.cos(), 20.0*gamma.sin(), 0.0]).scale(ANGSTROM),
      Vector3D::from([0.0, 0.0, 25.0]).scale(ANGSTROM),
    ];
    let (mut structure, r_original) = split_tempo(Some(cell));
    (structure.molecules, structure.molecule_ids) 
      = separate_into_connected_subgraphs(&structure.connections);
    structure.reconnect_bonds(&Config::new()).unwrap();
    assert_coordinates(&structure,&r_original);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_reconnect_bonds_whole_molecules_unchanged(){
    // Molecules that are already whole are not moved at all.
    let mut structure = pdb::parse_pdb("./assets/TEMPO.pdb",0).unwrap();
    let r_original = structure.bath_particles.iter()
      .map(|p| p.coordinates.clone()).collect::<Vec::<Vector3D>>();
    (structure.molecules, structure.molecule_ids) 
      = separate_into_connected_subgraphs(&structure.connections);
    structure.reconnect_bonds(&Config::new()).unwrap();
    for (particle, r) in structure.bath_particles.iter().zip(r_original){
      assert!(particle.coordinates.x() == r.x() 
          && particle.coordinates.y() == r.y()
          && particle.coordinates.z() == r.z());
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_reconnect_bonds_periodic_ring(){
    // A ring that is bonded to its own periodic copies cannot be made whole,
    // so one long bond remains.
    let cell_length = 10.0*ANGSTROM;
    let particles = (0..4).map(|ii| Particle::new(Element::Carbon,
          2.5*ANGSTROM*(ii as f64), 0.0, 0.0)).collect::<Vec::<Particle>>();
    let mut connections = AdjacencyList::with_capacity(4);
    for ii in 0..4{
      connections.connect(ii,(ii+1)%4);
    }
    let cell = vec![
      Vector3D::from([cell_length, 0.0, 0.0]),
      Vector3D::from([0.0, cell_length, 0.0]),
      Vector3D::from([0.0, 0.0, cell_length]),
    ];
    let mut structure = Structure::new(particles,connections,cell);
    (structure.molecules, structure.molecule_ids) 
      = separate_into_connected_subgraphs(&structure.connections);
    structure.reconnect_bonds(&Config::new()).unwrap();
    assert_eq!(structure.count_long_bonds(3.0*ANGSTROM),1);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_build_primary_structure_split_tempo(){
    // The methyl rotors of a split molecule are built from bonded atoms.
    let (mut structure, _r_original) = split_tempo(None);
    let mut rng = ChaCha20Rng::seed_from_u64(0);
    let mut config = Config::new();
    config.central_spin_position = Some(
        CentralSpinCoordinates::CentroidOverSerials(vec![28,29]) );
    config.set_defaults().unwrap();
    structure.build_primary_structure(&mut rng, &config).unwrap();

    let exchange_group_manager = structure.exchange_groups.as_ref().unwrap();
    assert_eq!(exchange_group_manager.exchange_groups.len(), 4);
    for exchange_group in exchange_group_manager.exchange_groups.iter(){
      let h0 = exchange_group.indices()[0];
      let idx_c = structure.connections.get_neighbors(h0).unwrap()[0];
      let r_c = &structure.bath_particles[idx_c].coordinates;
      assert!((exchange_group.centroid() - r_c).norm() < 1.1*ANGSTROM);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_inferred_bonds_split_tempo(){
    // Bonds inferred across the cell boundary of TEMPO without its bonds
    // (where = "replace", van der Waals and covalent radii) are the bonds
    // of the file; the molecule is made whole, and its four methyl rotors
    // are found.
    use crate::config::{BondSelection,InferBonds,RadiusTable};
    let file_bonds = |structure: &Structure| (0..structure.number())
      .flat_map(|ii| structure.connections.get_neighbors(ii).unwrap().iter()
          .filter(move |&&jj| jj > ii).map(move |&jj| (ii,jj)))
      .collect::<Vec::<(usize,usize)>>();
    for radii in [RadiusTable::VanDerWaals, RadiusTable::Covalent]{
      let (mut structure, r_original) = split_tempo(None);
      // Bonds across the cell boundary are inferred only in structures 
      // expanded with symmetry operators, which split molecules this way.
      structure.symmetry_expanded = true;
      let expected = file_bonds(&structure);
      structure.connections = AdjacencyList::with_capacity(structure.number());
      let settings = InferBonds{selection: Some(BondSelection::Replace),
        radii: Some(radii), ..InferBonds::default()};
      structure.infer_bonds_with(&settings, "TEMPO.pdb").unwrap();
      assert_eq!(file_bonds(&structure), expected, "{:?}", radii);

      let mut whole = structure.clone();
      (whole.molecules, whole.molecule_ids)
        = separate_into_connected_subgraphs(&whole.connections);
      whole.reconnect_bonds(&Config::new()).unwrap();
      assert_coordinates(&whole,&r_original);

      // build_primary_structure() also moves the origin to the central
      // spin.
      let mut rng = ChaCha20Rng::seed_from_u64(0);
      let mut config = Config::new();
      config.central_spin_position = Some(
          CentralSpinCoordinates::CentroidOverSerials(vec![28,29]) );
      config.set_defaults().unwrap();
      structure.build_primary_structure(&mut rng, &config).unwrap();
      assert_eq!(structure.count_long_bonds(3.0*ANGSTROM),0);
      assert_eq!(structure.exchange_groups.as_ref().unwrap()
          .exchange_groups.len(), 4);
    }
  }

  //----------------------------------------------------------------------------
  #[test]
  fn test_find_cosubstitution_groups(){
    let mut rng = ChaCha20Rng::from_entropy();
    let filename = "./assets/a_TEMPO_a_water_a_glycerol.pdb";
    let mut structure = pdb::parse_pdb(filename,0).unwrap();
    let mut config = Config::new();
    config.central_spin_position = Some(
        CentralSpinCoordinates::CentroidOverSerials(vec![28,29]) );
    config.set_defaults().unwrap();
    structure.build_primary_structure(&mut rng, &config).unwrap();

    let mut filter_nx = ParticleFilter::new();
    filter_nx.elements = vec![Element::Hydrogen];
    filter_nx.not_bonded_elements = vec![Element::Oxygen];

    let mut properties = ParticleProperties::new();
    properties.cosubstitute = Some(Cosubstitute::SameMolecule);

    let mut particle_configs =vec![
      ParticleConfig::new("non-exchangeable".to_string())];
    particle_configs[0].properties = Some(properties);
    particle_configs[0].filter = Some(filter_nx);

    config.particles = particle_configs;

    structure.particle_config_ids 
      = structure.pair_particle_configs(&config.particles,None).unwrap();

    structure.find_cosubstitution_groups(&config).unwrap();
    let expected = vec![
        vec![2,3,4,6,7,8,10,11,13,14,16,17,20,21,22,24,25,26],
        vec![30,31,35,39,40],
        vec![0],vec![1],vec![5],vec![9],vec![12],
        vec![15],vec![18],vec![19],vec![23],vec![27],
        vec![28],vec![29],
        vec![32],vec![33],vec![34],vec![36],vec![37],
        vec![38],vec![41],vec![42],
        vec![43],vec![44],vec![45]
    ];

    assert_eq!(structure.cosubstitution_groups.len(), expected.len());
    assert_eq!(structure.cosubstitution_groups, expected);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_cosubstitution_groups_have_no_empty_groups(){
    // Every cosubstitution group has particles, and every particle is in 
    // exactly one group.
    use crate::io::FromTOMLString;
    for cosubstitute in ["", r#"cosubstitute = "particle""#, 
        r#"cosubstitute = "group""#, r#"cosubstitute = "filter""#,
        r#"cosubstitute = "same_molecule""#]
    {
      let config = Config::from_toml_string(&format!(r##"
          structure.file = "assets/TEMPO.pdb"
          structure.radius = 20
          central_spin.position = [28,29]
          structure.replicate_unit_cell = false
          [[groups]]
          name = "h"
          require.elements = ["H"]
          isotopes = {{1H = 0.5, 2H = 0.5}}
          {}
          "##, cosubstitute)).unwrap();
      let mut structure = pdb::parse_pdb("./assets/TEMPO.pdb",0).unwrap();
      let mut rng = ChaCha20Rng::seed_from_u64(0);
      structure.build_primary_structure(&mut rng,&config).unwrap();

      let n_particles = structure.number();
      let groups = &structure.cosubstitution_groups;
      assert!(groups.iter().all(|group| !group.is_empty()), "{}", cosubstitute);
      let mut members = groups.concat();
      members.sort();
      assert_eq!(members, (0..n_particles).collect::<Vec::<usize>>());

      let n_h = 18;
      let expected_n_groups = match cosubstitute{
        "" | r#"cosubstitute = "particle""# => n_particles,
        _ => n_particles - n_h + 1,
      };
      assert_eq!(groups.len(), expected_n_groups, "{}", cosubstitute);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_same_molecule_cosubstitution_with_split_prone_atom_order(){
    // The glycerol of a_TEMPO_a_water_a_glycerol.pdb with C2 (serial 35) and
    // its H2, O2, HO2 moved after the C3 block.  C1 and C3 are then not
    // bonded to any earlier atom, and only the later C2 joins them, which
    // used to split the molecule in two (N38).
    // The 5 C-bonded H (serials 31, 32, 36, 40, 41) are in a group with
    // cosubstitute = "same_molecule" and must form one set; the 3 O-bonded H
    // (34, 38, 43) are in a group with cosubstitute = "particle".
    use crate::io::FromTOMLString;
    let original = std::fs::read_to_string(
        "./assets/a_TEMPO_a_water_a_glycerol.pdb").unwrap();
    let is_c2_block = |line: &&str| line.starts_with("ATOM") 
        && [35,36,37,38].contains(&line[6..11].trim().parse::<u32>()
            .unwrap_or(0));
    let c2_block = original.lines().filter(is_c2_block)
      .collect::<Vec::<&str>>();
    assert_eq!(c2_block.len(), 4);
    let mut reordered = Vec::<&str>::new();
    for line in original.lines(){
      if is_c2_block(&line){ continue; }
      reordered.push(line);
      if line.starts_with("ATOM") && line[6..11].trim() == "43"{
        reordered.extend(c2_block.iter());
      }
    }
    let filename = std::env::temp_dir().join(format!(
        "clue_oxide_test_reordered_glycerol_{}.pdb", std::process::id()));
    std::fs::write(&filename, reordered.join("\n") + "\n").unwrap();

    let config = Config::from_toml_string(&format!(r##"
        structure.file = "{}"
        structure.radius = 50
        central_spin.position = [28,29]
        structure.replicate_unit_cell = false
        [[groups]]
        name = "ch"
        require.elements = ["H"]
        require.bonded_to.elements = ["C"]
        cosubstitute = "same_molecule"
        [[groups]]
        name = "oh"
        require.elements = ["H"]
        require.bonded_to.elements = ["O"]
        cosubstitute = "particle"
        "##, filename.display())).unwrap();
    let mut structure = pdb::parse_pdb(filename.to_str().unwrap(),0).unwrap();
    std::fs::remove_file(&filename).unwrap();
    let mut rng = ChaCha20Rng::seed_from_u64(0);
    structure.build_primary_structure(&mut rng,&config).unwrap();

    // The glycerol is one molecule.
    let index_of = |serial: u32| structure.bath_particles.iter()
      .position(|p| p.serial == Some(serial)).unwrap();
    let glycerol = (30..=43).map(index_of).collect::<Vec::<usize>>();
    let mol_id = structure.molecule_ids[glycerol[0]];
    assert!(glycerol.iter().all(|&idx| structure.molecule_ids[idx] == mol_id));

    let set_of = |serial: u32| {
      let idx = index_of(serial);
      let mut set = structure.cosubstitution_groups.iter()
        .find(|group| group.contains(&idx)).unwrap()
        .iter().map(|&ii| structure.bath_particles[ii].serial.unwrap())
        .collect::<Vec::<u32>>();
      set.sort();
      set
    };

    // One draw for the 5 C-H of the glycerol, and nothing else.
    for serial in [31,32,36,40,41]{
      assert_eq!(set_of(serial), vec![31,32,36,40,41]);
    }
    // The O-H keep their own setting: one draw each.
    for serial in [34,38,43]{
      assert_eq!(set_of(serial), vec![serial]);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_1omp_is_one_molecule(){
    // The R1 spin label (residue 26) is bonded to the protein by CE (serial 
    // 400) - C3 (serial 404), with C3 listed after atoms it is not bonded to.
    // It used to be split from the protein (N38).
    let structure 
      = pdb::parse_pdb("./assets/1omp_K26R1_0.003228966616048703.pdb",0)
      .unwrap();
    let (molecules, molecule_ids) 
      = separate_into_connected_subgraphs(&structure.connections);
    assert_eq!(molecules.len(), 1);
    let index_of = |serial: u32| structure.bath_particles.iter()
      .position(|p| p.serial == Some(serial)).unwrap();
    assert_eq!(molecule_ids[index_of(400)], molecule_ids[index_of(404)]);
  }
  //----------------------------------------------------------------------------
  // This function builds the primary structure of TEMPO with the central 
  // spin position `position` and the groups `groups`.
  fn build_tempo_with_spin_position(position: &str, groups: &str)
    -> Result<Structure,CluEError>
  {
    use crate::io::FromTOMLString;
    let config = Config::from_toml_string(&format!(r##"
        structure.file = "assets/TEMPO.pdb"
        structure.radius = 20
        central_spin.position = {}
        structure.replicate_unit_cell = false
        [[groups]]
        name = "tempo_n"
        require.elements = ["N"]
        [[groups]]
        name = "nothing"
        require.residues = ["XYZ"]
        {}
        "##, position, groups)).unwrap();
    let mut structure = pdb::parse_pdb("./assets/TEMPO.pdb",0).unwrap();
    let mut rng = ChaCha20Rng::seed_from_u64(0);
    structure.build_primary_structure(&mut rng,&config)?;
    Ok(structure)
  }
  //----------------------------------------------------------------------------
  // This function reads assets/TEMPO.pdb with the CRYST1 space group
  // "P 1 21 1" in place of "P 1", which the reader expands to P 1 from the
  // symbol: the 29 atoms of the file and their 29 images under
  // (-x, y+1/2, -z).
  fn read_tempo_p21() -> Structure{
    let text = std::fs::read_to_string("assets/TEMPO.pdb").unwrap();
    let mut lines = text.lines().filter(|line| !line.starts_with("CRYST1"))
      .map(|line| line.to_string()).collect::<Vec::<String>>();
    lines.insert(0, format!("CRYST1{:9.3}{:9.3}{:9.3}{:7.2}{:7.2}{:7.2} \
{:<11}{:>4}", 72.5676, 72.5676, 72.5676, 90.0, 90.0, 90.0, "P 1 21 1", 2));
    let filename = std::env::temp_dir().join(format!(
          "clue_oxide_test_tempo_p21_{}.pdb", std::process::id()));
    std::fs::write(&filename, lines.join("\n")).unwrap();
    let structure = pdb::parse_pdb(filename.to_str().unwrap(), 0);
    std::fs::remove_file(&filename).unwrap();
    let structure = structure.unwrap();
    assert_eq!(structure.bath_particles.len(), 58);
    assert!(structure.symmetry_expanded);
    structure
  }
  //----------------------------------------------------------------------------
  // Tests 11 and 12 of plan_pdb_symmetry.md: after an expansion to P 1,
  // a group with cells = "asymmetric" selects exactly the atoms of the file,
  // and a group-based central spin position that selects atoms of several
  // symmetry images that are different molecules is an error.
  #[test]
  fn test_asymmetric_group_after_expansion(){
    use crate::io::FromTOMLString;
    let config_with = |cells: &str| Config::from_toml_string(&format!(r##"
        structure.file = "assets/TEMPO.pdb"
        structure.radius = 20
        central_spin.position = ["nitroxide"]
        structure.replicate_unit_cell = false
        [[groups]]
        name = "nitroxide"
        require.names = ["N", "O"]
        {}
        "##, cells)).unwrap();

    // The group selects the N and O atoms of both images.
    let structure = read_tempo_p21();
    let config = config_with("");
    let filter = config.particles[0].filter.as_ref().unwrap();
    let selected = filter.filter(&structure);
    assert_eq!(selected.len(), 4);
    let mut rng = ChaCha20Rng::seed_from_u64(0);
    let mut structure = read_tempo_p21();
    assert_eq!(structure.build_primary_structure(&mut rng, &config).err(),
        Some(CluEError::CentralSpinSpansMolecules(vec![
            ("nitroxide".to_string(), vec![0, 1])])));

    // With cells = "asymmetric", it selects only the N and O of the file,
    // the atoms with serials 28 and 29.
    let structure = read_tempo_p21();
    let config = config_with("cells = \"asymmetric\"");
    let filter = config.particles[0].filter.as_ref().unwrap();
    let selected = filter.filter(&structure);
    assert_eq!(selected.iter().map(|&idx| structure.bath_particles[idx]
          .serial).collect::<Vec::<Option<u32>>>(), vec![Some(28), Some(29)]);
    let asymmetric = {
      let mut all = ParticleFilter::new();
      all.asymmetric_unit = true;
      all.filter(&structure)
    };
    assert_eq!(asymmetric, (0..29).collect::<Vec::<usize>>());
    assert!(structure.bath_particles[..29].iter()
        .all(|p| p.symmetry_image == Some(0)));

    // The central spin is then at the N-O midpoint of the file.
    let mut structure = read_tempo_p21();
    structure.build_primary_structure(&mut rng, &config).unwrap();
    let r_n = Vector3D::from([36.440, 36.900, 37.100]).scale(ANGSTROM);
    let r_o = Vector3D::from([35.290, 36.430, 37.810]).scale(ANGSTROM);
    assert!((&structure.pdb_origin + &(&r_n + &r_o).scale(0.5)).norm()
        < 1e-9*ANGSTROM);

    // Without an expansion, the group with cells = "asymmetric" is the
    // group without it.
    let mut structure = pdb::parse_pdb("./assets/TEMPO.pdb",0).unwrap();
    assert!(structure.bath_particles.iter().all(|p| p.symmetry_image.is_none()));
    assert_eq!(config.particles[0].filter.as_ref().unwrap().filter(&structure)
        .len(), 2);
    structure.build_primary_structure(&mut rng, &config).unwrap();
    assert!((&structure.pdb_origin + &(&r_n + &r_o).scale(0.5)).norm()
        < 1e-9*ANGSTROM);
  }
  //----------------------------------------------------------------------------
  // Tests 4, 5, and 7 of plan_epos.md: central_spin.position as rows
  // ["group", ..., weight] of group centroids with spin densities.
  #[test]
  fn test_weighted_group_centroids(){
    use crate::io::FromTOMLString;
    // Groups must not overlap, so each case names its own groups.
    let group = |name: &str, selection: &str| format!(r#"
        [[groups]]
        name = "{}"
        {}
        "#, name, selection);
    let n_and_o = group("N","require.serials = [28]") 
      + &group("O","require.serials = [29]");
    let build = |position: &str, groups: &str|{
      let config = Config::from_toml_string(&format!(r##"
          structure.file = "assets/TEMPO.pdb"
          structure.radius = 20
          central_spin.position = {}
          structure.replicate_unit_cell = false
          {}
          "##, position, groups)).unwrap();
      let mut structure = pdb::parse_pdb("./assets/TEMPO.pdb",0).unwrap();
      let mut rng = ChaCha20Rng::seed_from_u64(0);
      structure.build_primary_structure(&mut rng, &config).map(|_| structure)
    };
    let grid_of = |structure: &Structure| structure.central_particle
      .as_ref().unwrap().weighted_coordinates.clone();

    let r_n = Vector3D::from([36.440, 36.900, 37.100]).scale(ANGSTROM);
    let r_o = Vector3D::from([35.290, 36.430, 37.810]).scale(ANGSTROM);
    let r_original = pdb::parse_pdb("./assets/TEMPO.pdb",0).unwrap()
      .bath_particles.iter().map(|p| p.coordinates.clone())
      .collect::<Vec::<Vector3D>>();

    // One row of weight 1 is the centroid over the same groups.
    let nitroxide = group("nitroxide","require.serials = [28, 29]");
    let by_groups = build(r#"["nitroxide"]"#, &nitroxide).unwrap();
    let by_sites = build(r#"[["nitroxide", 1.0]]"#, &nitroxide).unwrap();
    assert_eq!(by_sites.pdb_origin, by_groups.pdb_origin);
    assert_eq!(grid_of(&by_sites), grid_of(&by_groups));
    let by_groups = build(r#"["N", "O"]"#, &n_and_o).unwrap();
    let by_sites = build(r#"[["N", "O", 1.0]]"#, &n_and_o).unwrap();
    assert_eq!(by_sites.pdb_origin, by_groups.pdb_origin);
    assert_eq!(grid_of(&by_sites), grid_of(&by_groups));

    // Two sites: the origin is the weighted mean of the N and O positions,
    // and the sites are the N and O positions relative to it.
    let structure = build(r#"[["N", 0.4], ["O", 0.6]]"#, &n_and_o).unwrap();
    let r_mean = &r_n.scale(0.4) + &r_o.scale(0.6);
    assert!((&structure.pdb_origin + &r_mean).norm() < 1e-9*ANGSTROM);
    let grid = grid_of(&structure);
    assert_eq!(grid.weights, vec![0.4, 0.6]);
    for (ii, r) in [&r_n, &r_o].into_iter().enumerate(){
      assert!((&grid.xyz(ii).unwrap() - &(r - &r_mean)).norm() 
          < 1e-9*ANGSTROM);
    }
    // The bath moves with the origin.
    for (particle, r0) in structure.bath_particles.iter()
      .zip(r_original.iter()){
      assert!((&particle.coordinates - &(r0 - &r_mean)).norm() 
          < 1e-9*ANGSTROM);
    }

    // The group errors of ["group", ...] apply to every row.
    let groups = n_and_o.clone() 
      + &group("near","require.distance = [0.0, 2.0]")
      + &group("nothing","require.residues = [\"XYZ\"]");
    assert_eq!(build(r#"[["N", 0.5], ["missing", 0.5]]"#, &groups).err(),
        Some(CluEError::MissingFilter("missing".to_string())));
    assert_eq!(build(r#"[["N", 0.5], ["near", 0.5]]"#, &groups).err(),
        Some(CluEError::CentroidGroupHasDistanceSelection("near".to_string())));
    assert_eq!(build(r#"[["N", 0.5], ["O", "nothing", 0.5]]"#, &groups).err(),
        Some(CluEError::CentralSpinSelectsNoParticles(
            "group \"nothing\", but that group selects no particles"
            .to_string())));
  }
  //----------------------------------------------------------------------------
  // Test 8 of plan_epos.md and test 7 for symmetry images: after an
  // expansion to P 1, the groups that place the central spin must not
  // select atoms of several images that are different molecules (here the
  // two TEMPO molecules of P 2_1), for ["group", ...] and for rows
  // ["group", ..., weight].
  #[test]
  fn test_central_spin_groups_in_one_symmetry_image(){
    use crate::io::FromTOMLString;
    // The O of the image of the second operator.
    let structure = read_tempo_p21();
    let o_image = structure.bath_particles.iter()
      .find(|p| p.name.as_deref() == Some("O") && p.symmetry_image == Some(1))
      .unwrap().serial.unwrap();
    let build = |position: &str, o_selection: &str|{
      let config = Config::from_toml_string(&format!(r##"
          structure.file = "assets/TEMPO.pdb"
          structure.radius = 20
          central_spin.position = {}
          structure.replicate_unit_cell = false
          [[groups]]
          name = "N"
          require.serials = [28]
          [[groups]]
          name = "O"
          {}
          "##, position, o_selection)).unwrap();
      let mut structure = read_tempo_p21();
      let mut rng = ChaCha20Rng::seed_from_u64(0);
      structure.build_primary_structure(&mut rng, &config).map(|_| structure)
    };
    let different_images = Some(CluEError::CentralSpinSpansMolecules(vec![
          ("N".to_string(), vec![0]), ("O".to_string(), vec![1])]));

    for position in [r#"["N", "O"]"#, r#"[["N", 0.4], ["O", 0.6]]"#]{
      // Both groups on the atoms of the file.
      let result = build(position, "require.serials = [29]");
      assert!(result.is_ok(), "{}: {:?}", position, result.err());
      // N of the file and O of the image.
      assert_eq!(build(position, &format!("require.serials = [{}]",o_image))
          .err(), different_images, "{}", position);
    }

    // A group that selects atoms of both molecules.
    assert_eq!(build(r#"[["N", 0.4], ["O", 0.6]]"#, 
          "require.names = [\"O\"]").err(),
        Some(CluEError::CentralSpinSpansMolecules(vec![
            ("N".to_string(), vec![0]), ("O".to_string(), vec![0, 1])])));
  }
  //----------------------------------------------------------------------------
  // Finding 2 of report_audit.md: a molecule on a special position.
  // The file holds half of a C2H2-like molecule, C1-H1, in space group
  // P 1 2 1 (a = b = c = 20 Å); the 2-fold axis (-x, y, -z) through
  // (10, y, 10) Å gives the other half, C1'-H1', as image 1. With the C1-C1'
  // bond across the axis, both halves are one molecule, and the central
  // spin may combine atoms of both images; its position is on the axis.
  // Without that bond they are two molecules, which is an error.
  #[test]
  fn test_central_spin_on_special_position(){
    use crate::io::FromTOMLString;
    let atom = |serial: u32, name: &str, r: [f64;3], element: &str| format!(
        "ATOM  {:5} {:<4} MOL     1    {:8.3}{:8.3}{:8.3}  1.00  0.00\
          {:>12}  ", serial, name, r[0], r[1], r[2], element);
    let build = |position: &str, groups: &str, conect: bool|{
      let mut lines = vec![
        format!("CRYST1{:9.3}{:9.3}{:9.3}{:7.2}{:7.2}{:7.2} {:<11}{:>4}",
            20.0, 20.0, 20.0, 90.0, 90.0, 90.0, "P 1 2 1", 2),
        atom(1, "C1", [10.75, 5.0, 10.0], "C"),
        atom(2, "H1", [11.30, 5.9, 10.4], "H"),
      ];
      if conect{
        lines.push("CONECT    1    2".to_string());
        lines.push("CONECT    2    1".to_string());
      }
      lines.push("END".to_string());
      let filename = std::env::temp_dir().join(format!(
            "clue_oxide_test_special_position_{}_{}.pdb", std::process::id(),
            conect));
      std::fs::write(&filename, lines.join("\n")).unwrap();
      let mut config = Config::from_toml_string(&format!(r##"
          structure.file = "{}"
          structure.radius = 20
          central_spin.position = {}
          structure.replicate_unit_cell = false
          {}
          "##, filename.to_str().unwrap(), position, groups)).unwrap();
      config.set_defaults().unwrap();
      let mut rng = ChaCha20Rng::seed_from_u64(0);
      let structure = Structure::build_structure(&mut rng, &config);
      std::fs::remove_file(&filename).unwrap();
      structure
    };
    // The 2-fold axis through (10, 5, 10) Å, at the height of C1.
    let r_axis = Vector3D::from([10.0, 5.0, 10.0]).scale(ANGSTROM);
    let on_axis = |structure: &Structure|
      (&structure.pdb_origin + &r_axis).norm() < 1e-9*ANGSTROM;

    // One group with both carbons: images 0 and 1, one molecule.
    let both_c = r#"
        [[groups]]
        name = "C"
        require.names = ["C1"]
        "#;
    let structure = build(r#"["C"]"#, both_c, false).unwrap();
    assert!(structure.symmetry_expanded);
    let carbons = structure.bath_particles.iter().enumerate()
      .filter(|(_, p)| p.name.as_deref() == Some("C1"))
      .map(|(idx, p)| (idx, p.symmetry_image, p.serial.unwrap()))
      .collect::<Vec::<_>>();
    assert_eq!(carbons.len(), 2);
    assert_eq!((carbons[0].1, carbons[1].1), (Some(0), Some(1)));
    assert_eq!(structure.molecule_ids[carbons[0].0], 
        structure.molecule_ids[carbons[1].0]);
    assert!(on_axis(&structure));

    // Two sites, one on each carbon.
    let c_image = carbons[1].2;
    let one_c_each = format!(r#"
        [[groups]]
        name = "Ca"
        require.serials = [1]
        [[groups]]
        name = "Cb"
        require.serials = [{}]
        "#, c_image);
    let structure = build(r#"[["Ca", 0.5], ["Cb", 0.5]]"#, &one_c_each, false)
      .unwrap();
    assert!(on_axis(&structure));

    // With CONECT records, every atom has a bond in the file, so the C1-C1'
    // bond is not inferred (structure.infer_bonds.where = "missing"): two
    // molecules.
    assert_eq!(build(r#"["C"]"#, both_c, true).err(),
        Some(CluEError::CentralSpinSpansMolecules(vec![
            ("C".to_string(), vec![0, 1])])));
    assert_eq!(build(r#"[["Ca", 0.5], ["Cb", 0.5]]"#, &one_c_each, true)
        .err(),
        Some(CluEError::CentralSpinSpansMolecules(vec![
            ("Ca".to_string(), vec![0]), ("Cb".to_string(), vec![1])])));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_central_spin_position_must_select_particles(){
    // Every group and serial that places the central spin must match a 
    // particle, and the position must be finite.
    let empty_group = Some(CluEError::CentralSpinSelectsNoParticles(
          "group \"nothing\", but that group selects no particles"
          .to_string()));
    assert_eq!(build_tempo_with_spin_position(r#"["nothing"]"#,"").err(),
        empty_group.clone());
    assert_eq!(build_tempo_with_spin_position(r#"["tempo_n","nothing"]"#,"")
        .err(), empty_group);
    assert_eq!(build_tempo_with_spin_position("[1000]","").err(),
        Some(CluEError::CentralSpinSelectsNoParticles(
            "serials [1000], but serial 1000 is not in the structure"
            .to_string())));
    assert_eq!(build_tempo_with_spin_position("[28,1000,1001]","").err(),
        Some(CluEError::CentralSpinSelectsNoParticles(
            "serials [28, 1000, 1001], but serial 1000, 1001 are not in the \
structure".to_string())));
    for position in ["[nan, 0.0, 0.0]", "[inf, 0.0, 0.0]"]{
      assert!(matches!(build_tempo_with_spin_position(position,""),
            Err(CluEError::CentralSpinPositionNotFinite(_))), "{}", position);
    }

    // Positions that match particles still work.
    let structure = build_tempo_with_spin_position("[28,29]","").unwrap();
    let r_n = Vector3D::from([36.440, 36.900, 37.100]).scale(ANGSTROM);
    let r_o = Vector3D::from([35.290, 36.430, 37.810]).scale(ANGSTROM);
    assert_eq!(structure.pdb_origin, (&r_n + &r_o).scale(-0.5));
    let structure = build_tempo_with_spin_position(r#"["tempo_n"]"#,"")
      .unwrap();
    assert_eq!(structure.pdb_origin, r_n.scale(-1.0));
  }
  //----------------------------------------------------------------------------
  // This function builds TEMPO with a central spin grid of two points: 
  // weight 0.9 at the N-O midpoint and weight 0.1 at 10 A from it along x.
  // It returns the structure, the N-O midpoint, and the original coordinates.
  fn build_tempo_with_spin_grid() -> (Structure, Vector3D, Vec::<Vector3D>){
    let r_n = Vector3D::from([36.440, 36.900, 37.100]).scale(ANGSTROM);
    let r_o = Vector3D::from([35.290, 36.430, 37.810]).scale(ANGSTROM);
    let r_no = (&r_n + &r_o).scale(0.5);
    let r_far = &r_no + &Vector3D::from([10.0*ANGSTROM, 0.0, 0.0]);

    let mut grid = IntegrationGrid::new(3);
    grid.push(vec![r_no.x(), r_no.y(), r_no.z()], 0.9).unwrap();
    grid.push(vec![r_far.x(), r_far.y(), r_far.z()], 0.1).unwrap();
    let mut config = Config::new();
    config.central_spin_position = Some(
        CentralSpinCoordinates::ProbabilityDistribution(grid));
    config.set_defaults().unwrap();

    let mut structure = pdb::parse_pdb("./assets/TEMPO.pdb",0).unwrap();
    let r_original = structure.bath_particles.iter()
      .map(|p| p.coordinates.clone()).collect::<Vec::<Vector3D>>();
    let mut rng = ChaCha20Rng::seed_from_u64(0);
    structure.build_primary_structure(&mut rng,&config).unwrap();
    (structure, r_no, r_original)
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_central_spin_grid_origin_is_weighted_mean(){
    let (structure, r_no, r_original) = build_tempo_with_spin_grid();

    // The weighted mean is 1 A from the N-O midpoint, 
    // and the unweighted mean would be 5 A from it.
    let r_mean = &r_no + &Vector3D::from([1.0*ANGSTROM, 0.0, 0.0]);
    assert!((&structure.pdb_origin + &r_mean).norm() < 1e-6*ANGSTROM);

    // The central spin is at the origin.
    let central_spin = structure.central_particle.as_ref().unwrap();
    assert!(central_spin.get_average_spin_position().unwrap().norm() 
        < 1e-6*ANGSTROM);

    // Vectors between the grid points and the particles are unchanged.
    let grid_original = [r_no.clone(), 
      &r_no + &Vector3D::from([10.0*ANGSTROM, 0.0, 0.0])];
    for (ii, r_grid) in grid_original.iter().enumerate(){
      let r_grid_new = central_spin.weighted_coordinates.xyz(ii).unwrap();
      for (particle, r) in structure.bath_particles.iter().zip(&r_original){
        let delta = &(&r_grid_new - &particle.coordinates) - &(r_grid - r);
        assert!(delta.norm() < 1e-6*ANGSTROM);
      }
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_central_spin_position_in_nanometers(){
    // A position in nm gives the same origin as the serials it points to.
    use crate::io::FromTOMLString;
    let origin_of = |settings: &str| -> Vector3D{
      let config = Config::from_toml_string(&format!(r##"
          structure.file = "assets/TEMPO.pdb"
          structure.radius = 2
          structure.replicate_unit_cell = false
          {}
          "##, settings)).unwrap();
      let mut structure = pdb::parse_pdb("./assets/TEMPO.pdb",0).unwrap();
      let mut rng = ChaCha20Rng::seed_from_u64(0);
      structure.build_primary_structure(&mut rng,&config).unwrap();
      structure.pdb_origin
    };
    let r_serials = origin_of("central_spin.position = [28, 29]");
    let r_nm = origin_of(r#"units.distance = "nm"
          central_spin.position = [3.5865, 3.6665, 3.7455]"#);
    assert!((&r_nm - &r_serials).norm() < 1e-6*ANGSTROM);

    // A one-point grid in nm agrees.
    let r_grid = origin_of(r#"units.distance = "nm"
          central_spin.position = [[3.5865, 3.6665, 3.7455, 1.0]]"#);
    assert!((&r_grid - &r_serials).norm() < 1e-6*ANGSTROM);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_central_spin_position_empty_grid(){
    // The weights of an empty grid sum to zero, which set_defaults() rejects.
    let mut config = Config::new();
    config.central_spin_position = Some(
        CentralSpinCoordinates::ProbabilityDistribution(
          IntegrationGrid::new(3)));
    assert_eq!(config.set_defaults(),
        Err(CluEError::SpinGridWeightsDoNotSumToOne(0.0, 1e-9)));

    // The structure also refuses grids whose weights do not have a positive
    // sum, in case set_defaults() was bypassed.
    let mut config = Config::new();
    config.central_spin_position = Some(CentralSpinCoordinates::XYZ(
          Vector3D::zeros()));
    config.set_defaults().unwrap();
    let mut grid = IntegrationGrid::new(3);
    grid.push(vec![0.0, 0.0, 0.0], 1.0).unwrap();
    grid.push(vec![1.0, 0.0, 0.0], -1.0).unwrap();
    config.central_spin_position = Some(
        CentralSpinCoordinates::ProbabilityDistribution(grid));
    let mut structure = pdb::parse_pdb("./assets/TEMPO.pdb",0).unwrap();
    let mut rng = ChaCha20Rng::seed_from_u64(0);
    assert_eq!(structure.build_primary_structure(&mut rng,&config).err(),
        Some(CluEError::InvalidSpinGridWeights(0.0)));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_centroid_over_groups_of_no_particles(){
    let structure = pdb::parse_pdb("./assets/TEMPO.pdb",0).unwrap();
    let mut structure = structure;
    structure.init_primary_cell_indices();
    let mut filter = ParticleFilter::new();
    filter.residues = vec!["XYZ".to_string()];
    assert_eq!(structure.centroid_over_groups(&[&filter]),
        Err(CluEError::CentroidOfNoParticles));
    filter.residues = Vec::<String>::new();
    filter.serials = vec![28];
    assert_eq!(structure.centroid_over_groups(&[&filter]),
        Ok(Vector3D::from([36.440, 36.900, 37.100]).scale(ANGSTROM)));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_build_primary_structure_distance_selection(){
    // Distance selections are measured from the central spin, not from
    // the origin of the input structure.
    let mut rng = ChaCha20Rng::seed_from_u64(0);
    let mut config = Config::from_toml_file("./assets/solvent_box.toml")
      .unwrap();
    let filename = "./assets/water_gly_20pc_vol.pdb";
    let mut structure = pdb::parse_pdb(filename,0).unwrap();
    let r_spin = Vector3D::from([25.0, 25.0, 25.0]).scale(ANGSTROM);
    config.central_spin_position 
      = Some(CentralSpinCoordinates::XYZ(r_spin.clone()));
    let r_pdb = structure.bath_particles.iter()
      .map(|p| p.coordinates.clone()).collect::<Vec::<Vector3D>>();

    structure.build_primary_structure(&mut rng, &config).unwrap();

    assert_eq!(structure.pdb_origin, r_spin.scale(-1.0));

    let (close_id,_) = config.find_particle_config("CLOSE_H").unwrap();
    let mut n_close = 0;
    for (idx,particle) in structure.bath_particles.iter().enumerate(){
      let r = particle.coordinates.norm();
      match structure.particle_config_ids[idx]{
        Some(id) if id == close_id => {
          assert!(r <= 4e-10);
          n_close += 1;
        },
        Some(_) => assert!(r >= 4e-10),
        None => (),
      }
      // The distance from the origin of the input structure is irrelevant.
      if r_pdb[idx].norm() <= 4e-10 && r > 4e-10{
        assert_ne!(structure.particle_config_ids[idx],Some(close_id));
      }
    }
    assert!(n_close > 0);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_centroid_over_group_with_distance_selection_errors(){
    // A group that places the central spin cannot use a distance selection,
    // since distances are measured from the central spin.
    let mut rng = ChaCha20Rng::seed_from_u64(0);
    let filename = "./assets/TEMPO.pdb";
    let label = "nitroxide".to_string();

    let mut filter = ParticleFilter::new();
    filter.serials = vec![28,29];
    let mut config = Config::new();
    config.particles = vec![ParticleConfig::new(label.clone())];
    config.particles[0].filter = Some(filter.clone());
    config.central_spin_position = Some(
        CentralSpinCoordinates::CentroidOverGroup(vec![label.clone()]) );
    config.set_defaults().unwrap();

    let mut structure = pdb::parse_pdb(filename,0).unwrap();
    structure.build_primary_structure(&mut rng, &config).unwrap();

    for (r_max, r_min) in [(Some(10e-10),None), (None,Some(1e-10))]{
      let mut filter_r = filter.clone();
      filter_r.within_distance = r_max;
      filter_r.not_within_distance = r_min;
      config.particles[0].filter = Some(filter_r);

      let mut structure = pdb::parse_pdb(filename,0).unwrap();
      let result = structure.build_primary_structure(&mut rng, &config);
      assert_eq!(result,
          Err(CluEError::CentroidGroupHasDistanceSelection(label.clone())));
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_build_primary_structure_water(){
    let mut rng = ChaCha20Rng::from_entropy();
    let filename = "./assets/water.pdb";
    let mut structure = pdb::parse_pdb(filename,0).unwrap();
    let mut config = Config::new();
    // The central spin is placed on the oxygen (serial 21030).
    config.central_spin_position = Some(
        CentralSpinCoordinates::CentroidOverSerials(vec![21030]) );
    config.set_defaults().unwrap();
    structure.build_primary_structure(&mut rng, &config).unwrap();

  
    assert_eq!(structure.molecules.len(),1);
    assert_eq!(structure.molecules[0],vec![0,1,2]);
    assert_eq!(structure.molecule_ids,vec![0,0,0]);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_build_primary_structure_tempo(){
    let mut rng = ChaCha20Rng::from_entropy();
    let filename = "./assets/TEMPO.pdb";
    let mut structure = pdb::parse_pdb(filename,0).unwrap();

    let mut config = Config::new();
    config.central_spin_position = Some(
        CentralSpinCoordinates::CentroidOverSerials(vec![28,29]) );
    config.set_defaults().unwrap();
    structure.build_primary_structure(&mut rng, &config).unwrap();

    assert_eq!(structure.bath_particles
        .iter().filter(|p| p.active).count(), 19);
    let exchange_group_manager = structure.exchange_groups
                                 .as_ref().unwrap();
    assert_eq!(exchange_group_manager.exchange_groups.len(), 4);

    let mut ids = vec![None; 29];
    ids[2] = Some(0);
    ids[3] = Some(0);
    ids[4] = Some(0);

    ids[6] = Some(1);
    ids[7] = Some(1);
    ids[8] = Some(1);

    ids[20] = Some(2);
    ids[21] = Some(2);
    ids[22] = Some(2);

    ids[24] = Some(3);
    ids[25] = Some(3);
    ids[26] = Some(3);

    for (idx, id) in exchange_group_manager.exchange_group_ids.iter()
      .enumerate(){
      assert_eq!(*id,ids[idx]);
    }

  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_build_primary_structure_tempo_wat_gly_7nm(){
    let mut rng = ChaCha20Rng::from_entropy();
    // n    : Molecules    : Hydrons
    // 1    : TEMPO        :    18
    // 1500 : glycerols    : 12000
    // 7469 : waters       : 14938
    //
    // total hydrons =  26956.
    //
    let n_wat = 7469;
    let n_gly = 1500;

    let filename = "./assets/TEMPO_wat_gly_70A.pdb";
    let mut structure = pdb::parse_pdb(filename,0).unwrap();
    
    let mut config = Config::new();
    config.central_spin_position = Some(
        CentralSpinCoordinates::CentroidOverSerials(vec![28,29]) );
    config.set_defaults().unwrap();
    structure.build_primary_structure(&mut rng, &config).unwrap();
    
    assert_eq!(structure.molecules.len(), 1 + n_wat + n_gly);

    assert_eq!(structure.molecules[0].len(),29);
    for molecule in structure.molecules[1..=1500].iter(){
      assert_eq!(molecule.len(),14);
    }
    for molecule in structure.molecules.iter().skip(1501){
      assert_eq!(molecule.len(),3);
    }
  }
}



