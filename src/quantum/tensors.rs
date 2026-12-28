
use crate::clue_errors::CluEError;
use crate::config::Config;
use crate::config::particle_config::{EigSpecifier,TensorSpecifier};
use crate::isotopes::Isotope;
use crate::math::{expectation_value,rotation_matrix_to_axis_angle};
use crate::physical_constants::{HBAR, JOULES_TO_HERTZ,
  MU0,MUB,MUN,PI};
use crate::quantum::cluster_operators::{
  expmap_spin_axis_angle,
  spin_x,
  spin_y,
  spin_z,
  stevens_to_spherical_coefficients,
  wigner_dir,
};
use crate::space_3d::{SymmetricTensor3D,UnitSpherePoint,Vector3D};
use crate::structure::{CentralSpin,Structure};
use crate::structure::particle::Particle;
use crate::structure::exchange_groups::ExchangeGroup;
use crate::symmetric_list_2d::SymList2D;

use num_complex::Complex64;
use ndarray::{array,Array2};
type CxMat = Array2::<Complex64>;

use rand_chacha::ChaCha20Rng;

//use std::fs;
//use std::fs::File;
//use std::io::{Error, Write};
use std::collections::HashMap;
use std::fs::File;
use std::io::BufWriter;
use std::io::Write;


pub type SpinSphericalTensors = HashMap::<(usize,usize),Vec::<CxMat>>;
//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `HamiltonianTensors` contians the information needed to write the spin
/// Hamiltonian a the sum of spin operators times coupling tensors.
/// `spin_multiplicities` lists the spin multiplicities, (2S+1), for each spin.
/// 'spin1_tensors' the specifies the terms that contain only a
/// single spin operator, such as the Zeeman coupling.
/// 'spin2_tensors' the specifies the terms that contain two spin operators
/// either between two different spins or from the same spin.
/// Higher order terms are not supported.
/// `central_spin_gamma_matrix` is the gamma matrix matrix for the central spin.
/// `bath_gamma_matrices` holds, for each spin index, the unrotated 
/// (molecular-frame) gamma matrix of a bath spin with a user `g_matrix`;
/// it is `None` for index 0 (the central spin) and for isotropic bath spins,
/// whose Zeeman vectors do not depend on the orientation.
/// `magnetic_field` is the applied magnetic field, assumed to be uniform.
#[derive(Debug,Clone)] 
pub struct HamiltonianTensors{
  pub spin_multiplicities: Vec::<usize>,
  pub spin1_tensors: Spin1Tensors, // O(S)
  pub spin2_tensors: Spin2Tensors, // O(S^2)
  pub spin_spherical_tensors: SpinSphericalTensors, 
  pub max_spherical_tensor_rank: i32,
  pub central_spin_gamma_matrix: SymmetricTensor3D,
  pub bath_gamma_matrices: Vec::<Option<SymmetricTensor3D>>,
  pub magnetic_field: Vector3D,
  pub mean_field_couplings: Option<Vec::<Vec::<Vector3D>>>,
}
impl HamiltonianTensors{
  //----------------------------------------------------------------------------
  /// This function returns the number of spins covered by the Hamiltonian.
  pub fn len(&self) -> usize{
    self.spin1_tensors.len()
  }
  //----------------------------------------------------------------------------
  /// This function return `true` iff there are no spins covered by the 
  /// Hamiltonian.
  pub fn is_empty(&self) -> bool{
    self.spin1_tensors.is_empty()
  }
  //----------------------------------------------------------------------------
  /// This function performs a passive rotation with respect to the system.
  /// The Zeeman vectors of the central spin and of the bath spins with a
  /// stored gamma matrix are rebuilt by rotating their stored 
  /// molecular-frame gamma matrices, since the field stays along the lab 
  /// z-axis: ν = -B·(RγRᵀ)/(2π). Isotropic bath spins (`None`) are left 
  /// unchanged.
  pub fn rotate_pasive(&mut self, dir: &UnitSpherePoint)
    -> Result<(),CluEError>
  {
    let gamma_matrix = self.central_spin_gamma_matrix.rotate_pasive(dir);
    self.spin1_tensors.set(0,
        construct_zeeman_tensor(&gamma_matrix,&self.magnetic_field));

    for (idx, gamma_opt) in self.bath_gamma_matrices.iter().enumerate(){
      if let Some(gamma) = gamma_opt{
        self.spin1_tensors.set(idx, construct_zeeman_tensor(
              &gamma.rotate_pasive(dir),&self.magnetic_field));
      }
    }

    self.spin2_tensors.rotate_pasive(dir);
    spherical_tensors_rotate_passive(&mut self.spin_spherical_tensors,dir)?;
    Ok(())
  }
  //----------------------------------------------------------------------------
  /// This function returns the tensors of the central spin alone (index 0),
  /// without its couplings to the bath and without mean fields. 
  /// `build_central_spin_hamiltonian` gives the same result for them as for
  /// all tensors, and they can be rotated without rotating the bath.
  pub fn central_spin_tensors(&self) -> HamiltonianTensors{
    let mut spin1_tensors = Spin1Tensors::new(1);
    if let Some(zeeman) = self.spin1_tensors.get(0){
      spin1_tensors.set(0, zeeman.clone());
    }
    let mut spin2_tensors = Spin2Tensors::new(1);
    if let Some(zero_field) = self.spin2_tensors.get(0,0){
      spin2_tensors.set(0,0, zero_field.clone());
    }
    let mut spin_spherical_tensors = SpinSphericalTensors::new();
    if let Some(coefficients) = self.spin_spherical_tensors.get(&(0,0)){
      spin_spherical_tensors.insert((0,0), coefficients.clone());
    }
    HamiltonianTensors{
      spin_multiplicities: self.spin_multiplicities.iter().take(1).cloned()
        .collect(),
      spin1_tensors,
      spin2_tensors,
      spin_spherical_tensors,
      max_spherical_tensor_rank: self.max_spherical_tensor_rank,
      central_spin_gamma_matrix: self.central_spin_gamma_matrix.clone(),
      bath_gamma_matrices: vec![None],
      magnetic_field: self.magnetic_field.clone(),
      mean_field_couplings: None,
    }
  }
  //----------------------------------------------------------------------------
  /// This function builds the spin Hamiltonian from the input structure
  /// and user specifications.
  pub fn generate(rng: &mut ChaCha20Rng,
      structure: &Structure, config: &Config) 
    -> Result<Self,CluEError>
  {

    let Some(max_spherical_tensor_rank) = config.max_spherical_tensor_rank
        else{
      return Err(CluEError::NoMaxISTRank);      
    };
    let max_spherical_tensor_rank = max_spherical_tensor_rank as i32;
    let n_spins = structure.number_active() + 1;
    let mut spin_multiplicities = Vec::<usize>::with_capacity(n_spins);
    let mut spin1_tensors = Spin1Tensors::new(n_spins);
    let mut spin2_tensors = Spin2Tensors::new(n_spins);
    let mut spin_spherical_tensors = SpinSphericalTensors::new();
    let mut bath_gamma_matrices 
      = Vec::<Option<SymmetricTensor3D>>::with_capacity(n_spins);
    // The central spin's gamma matrix is `central_spin_gamma_matrix`.
    bath_gamma_matrices.push(None);

    let Some(magnetic_field) = &config.magnetic_field else{
      return Err(CluEError::NoMagneticField);
    };

    let Some(central_particle) = &structure.central_particle else {
      return Err(CluEError::NoCentralParticle);
    };

    let gamma_matrix = central_particle.gyromagnetic_ratio_matrix();

    spin_multiplicities.push(central_particle.spin_multiplicity());

    let det_zeeman = construct_zeeman_tensor(gamma_matrix,magnetic_field);
    if det_zeeman.any_nan(){
      return Err(CluEError::NANTensorCentralSpinZeeman);
    }
    spin1_tensors.add(0, det_zeeman);

    if let Some(zerofield_specifier) = &config.central_spin_zerofield_coupling{
    
      let (tensor,spherical_tensor_coefficients) 
          = construct_symmetric_tensor_from_tensor_specifier(rng,
          zerofield_specifier, None, central_particle.spin_multiplicity(),
          structure,config)?;
      if tensor.any_nan(){
        return Err(CluEError::NANTensorZerofield(
          "the central spin".to_string(),
          central_particle.isotope.to_string()));
      }
      spin2_tensors.add(0,0, tensor.clone());
      spin_spherical_tensors.insert((0usize ,0usize),
          spherical_tensor_coefficients);

    }

    let eye = SymmetricTensor3D::eye();

    let mut tensor_indices = Vec::<Option<usize>>::with_capacity(
        structure.bath_particles.len());

    let mut idx0 = 0;
    for (particle_idx0, particle0) in structure.bath_particles.iter()
      .enumerate(){

      if !particle0.active {
        tensor_indices.push(None);
        continue;
      }
      idx0 += 1;
      tensor_indices.push(Some(idx0));

      let gamma0 = particle0.isotope.gyromagnetic_ratio();

      spin_multiplicities.push(particle0.isotope.spin_multiplicity());


      // nuclear Zeeman
      let (bath_zeeman, bath_gamma_opt) = construct_bath_zeeman_tensor(rng,
          particle_idx0, magnetic_field, structure, config)?;
      bath_gamma_matrices.push(bath_gamma_opt);

      if bath_zeeman.any_nan(){
        return Err(CluEError::NANTensorBathZeeman(
              structure.particle_label(particle_idx0),
              particle0.isotope.to_string()));
      }
      spin1_tensors.add(idx0, bath_zeeman);


      // hyperfine
      let hf_ten = construct_hyperfine_tensor(rng,central_particle, particle0, 
          particle_idx0, structure, config)?; 

      spin2_tensors.add(0,idx0, hf_ten);

      
      // electric quadrupole coupling
      let quadrupole_opt = construct_bath_electric_quadrupole_tensor(rng,particle0, 
          particle_idx0, structure, config)?;

      if let Some(quadrupole_ten) = quadrupole_opt{
        spin2_tensors.add(idx0,idx0, quadrupole_ten);
      }

      // zero-field coupling
      if let Some( (zerofield_ten,zerofield_sphr_coef)) 
          = construct_bath_zerofield_tensor(rng,particle0, 
          particle_idx0, structure, config)?{

        spin2_tensors.add(idx0,idx0, zerofield_ten);
        spin_spherical_tensors.insert((idx0 ,idx0),
            zerofield_sphr_coef);
          
      }


      // nucleus-nucleus dipole-dipole
      let mut idx1 = 0;
      for (particle_idx1,particle1) in structure.bath_particles.iter()
        .enumerate()
      {
        if !particle1.active {continue;}
         idx1 += 1;
         if idx1 == idx0 {break;}

         let gamma1 = particle1.isotope.gyromagnetic_ratio();

         let delta_r01 = &particle0.coordinates - &particle1.coordinates;

         let dd_ten = construct_point_dipole_dipole_tensor(gamma1,gamma0,
              &delta_r01);

         if dd_ten.any_nan(){
           return Err(CluEError::NANTensorBathDipoleDipole(
                 structure.particle_label(particle_idx0),
                 particle0.isotope.to_string(),
                 structure.particle_label(particle_idx1),
                 particle1.isotope.to_string(),
               ));
         }

         spin2_tensors.add(idx1,idx0, dd_ten);
      }
    }


    if let Some(exchange_group_manager) = &structure.exchange_groups{
      'exchange_loop: for (ex_id, exchange_group) in exchange_group_manager
        .exchange_groups.iter().enumerate()
      {
        // Add tensors bassed on the identity of the exchange group.
        match exchange_group{
          ExchangeGroup::Methyl(c3rotor) | 
            ExchangeGroup::PrimaryAmonium(c3rotor) =>{
              let j = exchange_group_manager.exchange_couplings[ex_id];

              let j_tensor = eye.scale(j);

              // Loop through all hydrogens.
              for &h0 in c3rotor.indices.iter(){
                if !structure.bath_particles[h0].active{
                  continue 'exchange_loop;
                }
              }

              for &h0 in c3rotor.indices.iter(){
                //let h0_indices = &structure.cell_indices[h0];
                
                // Loop through all hydrogens with indices less than the first.
                for &h1 in c3rotor.indices.iter(){
                  if h1 == h0 { break; }

                  let Some(h0_idx) = tensor_indices[h0] else{
                    return Err(CluEError::TensorNotSet(h0));
                  };
                  let Some(h1_idx) = tensor_indices[h1] else{
                    return Err(CluEError::TensorNotSet(h1));
                  };

                  if j_tensor.any_nan(){
                    return Err(CluEError::NANTensorExchangeCoupling(
                      structure.particle_label(h0),
                      structure.bath_particles[h0].isotope.to_string(),
                      structure.particle_label(h1),
                      structure.bath_particles[h1].isotope.to_string(),
                      ));
                  }

                  spin2_tensors.add(h0_idx,h1_idx, j_tensor.clone());

                }
              }

            },
        }

       
      }
    }


    Ok(HamiltonianTensors{
      spin_multiplicities,
      spin1_tensors,
      spin2_tensors,
      spin_spherical_tensors,
      max_spherical_tensor_rank,
      central_spin_gamma_matrix: gamma_matrix.clone(),
      bath_gamma_matrices,
      magnetic_field: magnetic_field.clone(),
      mean_field_couplings: None,
      })

  }
  //----------------------------------------------------------------------------
  /// This function calculates the mean field contribution to the energy
  /// of bath spin `index`, from all bath spins not in `exclude`. 
  /// If `mean_field_couplings` have not been set, this functions
  /// returns `None`.
  pub fn get_mean_field_couplings(&self, index: usize, exclude: &[usize]) 
      -> Option<Vector3D>
  {
  
    let Some(mean_field_couplings) = &self.mean_field_couplings else{
      return None;
    };

    if index >= mean_field_couplings.len(){ 
      return None; 
    }

    let mut mean_field = Vector3D::zeros();

    // The first entry is the central spin, and so will always be treated
    // quantum mechanically.
    for (idx, h) in mean_field_couplings[index].iter().enumerate().skip(1){

      if exclude.contains(&idx){ continue; }
      // idx may be be in exclude, but check just in case.
      if idx == index { continue; } 
    
      mean_field = &mean_field + h; 
    } 

    Some(mean_field)
  
  }
  //----------------------------------------------------------------------------
  /// This function sets `self.mean_field_couplings`, where  
  /// `self.mean_field_couplings[m][n]` is the coupling of spin m to the 
  /// magnetic field from spin n.
  // `idx1` is a spin index, not only an index into `states`.
  #[allow(clippy::needless_range_loop)]
  pub fn set_mean_field_couplings(&mut self, states: &[CxMat])
      -> Result<(),CluEError>
  {
  
    let n = states.len();
    let mut mean_field_couplings = Vec::<Vec::<Vector3D>>::with_capacity(n);

    for idx0 in 0..n{
      mean_field_couplings.push(Vec::<Vector3D>::with_capacity(n));

      for idx1 in 0..n{

        if idx1 == idx0 || idx1 == 0{  
          mean_field_couplings[idx0].push(Vector3D::zeros());
          continue
        }

        if let Some(ten) = self.spin2_tensors.get(idx0,idx1){
          let mf_vec = evaluate_mean_field(ten,&states[idx1])?;
          mean_field_couplings[idx0].push(mf_vec);
        }else{
          mean_field_couplings[idx0].push(Vector3D::zeros());
        }

      }
      
    }

    self.mean_field_couplings = Some(mean_field_couplings);
    Ok(())
  }
  //----------------------------------------------------------------------------
  /// This function writes the coupling tensors to a text file.
  pub fn save(&self, filename: &str, structure: &Structure) 
    -> Result<(),CluEError>
  {
    let file = match File::create(filename){
      Ok(file) => file,
      Err(err) => return Err(CluEError::CannotCreateFile(
          filename.to_string(), err.to_string())),
    };

    let n_char_spin_mult = 30;
    let n_char_f64 = 16;
    let n_char_s1 = 30 + 3*n_char_f64;
    let n_char_s2 = 35 + 6*n_char_f64;


    let n_spins = self.spin1_tensors.len();

    let bytes_per_char = 32;

    let n_bytes = 3200 
      + bytes_per_char*(n_spins+1)*(n_char_spin_mult + n_char_s1 + n_char_s2);

    let mut stream = BufWriter::with_capacity(n_bytes,file);
    
    let line = format!("#[tensors(number = {})]\n",n_spins);
    if let Err(err) = stream.write_all(line.as_bytes()){
      return Err(CluEError::CannotWriteFile(filename.to_string(),
            err.to_string()));
    }

    // Write spin multiplicities.
    let line = "\n// Spin Multiplicities\n".to_string();
    if let Err(err) = stream.write_all(line.as_bytes()){
      return Err(CluEError::CannotWriteFile(filename.to_string(),
            err.to_string()));
    }

    for (ii, spin_mult) in self.spin_multiplicities.iter().enumerate(){

      let idx = structure.get_reference_index_of_nth_active(ii)?;

      let line = format!("spin_mutiplicity[{}] = {};\n", idx, spin_mult);

      if let Err(err) = stream.write_all(line.as_bytes()){
        return Err(CluEError::CannotWriteFile(filename.to_string(),
              err.to_string()));
      }
    }

    // Write O(S^1) tensors.
    let line = "\n// One Spin Tensors\n".to_string();
    if let Err(err) = stream.write_all(line.as_bytes()){
      return Err(CluEError::CannotWriteFile(filename.to_string(),
            err.to_string()));
    }

    for ii in 0..n_spins{
      if let Some(tensor) = self.spin1_tensors.get(ii){
        let line = format!("tensor[{}] = {}; // Hz.\n",
            structure.get_reference_index_of_nth_active(ii)?,
            tensor);
       
        if let Err(err) = stream.write_all(line.as_bytes()){
          return Err(CluEError::CannotWriteFile(filename.to_string(),
                err.to_string()));
        } 
      }
    }

    // Write O(S^2) tensors.
    let line = "\n// Two Spin Tensors\n".to_string();
    if let Err(err) = stream.write_all(line.as_bytes()){
      return Err(CluEError::CannotWriteFile(filename.to_string(),
            err.to_string()));
    }

    for ii in 0..n_spins{
      for jj in ii..n_spins{

        if let Some(tensor) = self.spin2_tensors.get(ii,jj){
          let line = format!("tensor[{},{}] = {}; // Hz.\n",
              structure.get_reference_index_of_nth_active(ii)?,
              structure.get_reference_index_of_nth_active(jj)?, 
              tensor);
         
          if let Err(err) = stream.write_all(line.as_bytes()){
            return Err(CluEError::CannotWriteFile(filename.to_string(),
                  err.to_string()));
          }
        }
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


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[derive(Debug,Clone)] 
pub struct Spin1Tensors{
  tensors: Vec::< Option<Vector3D> >,
}

impl<'a> Spin1Tensors{

  pub fn new(number: usize) -> Spin1Tensors {
    
    let mut tensors 
     = Vec::<Option<Vector3D>>::with_capacity(number);
    for _ii in 0..number {
      tensors.push(None);
    }

    Spin1Tensors{
      tensors,
    }
  }
  //----------------------------------------------------------------------------
  pub fn set(&mut self, n: usize, ten: Vector3D) {
    self.tensors[n] = Some(ten);
  }
  //----------------------------------------------------------------------------
  pub fn add(&mut self, n: usize, mut ten: Vector3D){
    if let Some(ten0) = self.get(n){
      ten = &ten + ten0;
    }
    self.set(n,ten);
  }
  //----------------------------------------------------------------------------
  pub fn get(&'a self, n: usize) -> Option< &'a Vector3D> {
    match &self.tensors[n] {
      Some(ten) => Some(ten),
      None => None,  
    }
  }
  //----------------------------------------------------------------------------
  pub fn remove(&mut self, n: usize){
    self.tensors[n] = None;
  }
  //----------------------------------------------------------------------------
  pub fn len(&self) -> usize{
    self.tensors.len()
  }
  //----------------------------------------------------------------------------
  pub fn is_empty(&self) -> bool{
    self.tensors.is_empty()
  }
  //----------------------------------------------------------------------------
  /*
  pub fn find_nans(&self) -> Vec::<usize>{

    let mut nan_indices = Vec::<usize>::new();
    for (idx, ten_opt) in self.tensors.iter().enumerate(){
      if let Some(ten) = &ten_opt{
        if ten.any_nan(){
          nan_indices.push(idx);
        }
      }
    }

    nan_indices
  }
  */
  //----------------------------------------------------------------------------
  /*
  pub fn rotate_active(&mut self, dir: &UnitSpherePoint){
    for tensor in self.tensors.iter_mut().flatten(){
      *tensor = tensor.rotate_active(dir);
    }
  }
  */
  //----------------------------------------------------------------------------

}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[derive(Debug,Clone)] 
pub struct Spin2Tensors{
  tensors: SymList2D::<SymmetricTensor3D>,
}

impl<'a> Spin2Tensors{

  pub fn new(number: usize) -> Self {
    Spin2Tensors{
      tensors: SymList2D::new(number),
    }
  }
  //----------------------------------------------------------------------------
  pub fn get(&'a self, m: usize, n: usize) -> Option<&'a SymmetricTensor3D >{
    self.tensors.get(m,n)
  }
  //----------------------------------------------------------------------------
  pub fn set(&mut self, m: usize, n: usize, ten: SymmetricTensor3D){
    self.tensors.set(m,n,ten);
  }
  //----------------------------------------------------------------------------
  pub fn add(&mut self, m: usize, n: usize, mut ten: SymmetricTensor3D){
    if let Some(ten0) = self.tensors.get(m,n){
      ten = &ten + ten0;
    }
    self.tensors.set(m,n,ten);
  }
  //----------------------------------------------------------------------------
  pub fn remove(&mut self, m: usize, n: usize){
    self.tensors.remove(m,n);
  }
  //----------------------------------------------------------------------------
  /*
  pub fn rotate_active(&mut self, dir: &UnitSpherePoint){

    let dim = self.tensors.dim();
    for m in 0..dim{
      for n in 0..=m{
        if let Some(ten) = self.tensors.get(m,n){
          let rot_ten = ten.rotate_active(dir);
          self.tensors.set(m,n, rot_ten );
        } 
      }
    }
  }
  */
  //----------------------------------------------------------------------------
  pub fn rotate_pasive(&mut self, dir: &UnitSpherePoint){

    let dim = self.tensors.dim();
    for m in 0..dim{
      for n in 0..=m{
        if let Some(ten) = self.tensors.get(m,n){
          let rot_ten = ten.rotate_pasive(dir);
          self.tensors.set(m,n, rot_ten );
        } 
      }
    }
  }
  //----------------------------------------------------------------------------
  /*
  pub fn find_nans(&self) -> Vec::<(usize,usize)>{

    let mut nan_indices = Vec::<(usize,usize)>::new();
    let dim = self.tensors.dim();
    for m in 0..dim{
      for n in 0..=m{
        if let Some(ten) = self.tensors.get(m,n){
          if ten.any_nan(){
            nan_indices.push((m,n));
          }
        } 
      }
    }

    nan_indices
  }
  */
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
pub fn construct_zeeman_tensor(
    gyromagnetic_ratio: &SymmetricTensor3D, 
    magnetic_field: &Vector3D) -> Vector3D
{

  (-0.5/PI)*&(magnetic_field * gyromagnetic_ratio)
}
//------------------------------------------------------------------------------
// This function returns the Zeeman vector of bath particle `particle_index`
// in the molecular frame, and, if the particle has a user `g_matrix`, its 
// gamma matrix, which `HamiltonianTensors::rotate_pasive` needs to rebuild the
// Zeeman vector at each orientation. Without a `g_matrix` the gamma matrix
// is γ·ẑẑᵀ, which gives the same Zeeman vector at every orientation since
// the field is along z, and `None` is returned for it.
fn construct_bath_zeeman_tensor(rng: &mut ChaCha20Rng,
    particle_index: usize, magnetic_field: &Vector3D,
    structure: &Structure, config: &Config)
  -> Result<(Vector3D, Option<SymmetricTensor3D>), CluEError>
{
  let particle = &structure.bath_particles[particle_index];

  if let Some(tensor_specifier) = structure
    .extract_g_matrix_specifier(particle_index,config)
  {
    let spin_multiplicity = structure.bath_particles[particle_index]
      .isotope.spin_multiplicity();
    let (g_matrix,_) = construct_symmetric_tensor_from_tensor_specifier(rng,
        tensor_specifier, Some(particle_index),spin_multiplicity,
        structure, config)?;
     
    let mu: f64 = if particle.isotope == Isotope::Electron{
      -MUB
    }else{
      MUN
    };

    let gamma_matrix = g_matrix.scale(mu/HBAR);

    Ok((construct_zeeman_tensor(&gamma_matrix,magnetic_field),
        Some(gamma_matrix)))

  }else{
    let gamma0 = particle.isotope.gyromagnetic_ratio();

    let zz = SymmetricTensor3D::from([0.0,0.0,0.0,
                                          0.0,0.0,
                                              1.0]);
    
    let gamma_matrix = gamma0*&zz;

    Ok((construct_zeeman_tensor(&gamma_matrix,magnetic_field), None))
  }
}
//------------------------------------------------------------------------------
fn construct_bath_electric_quadrupole_tensor(rng: &mut ChaCha20Rng,
    particle0: &Particle,particle_index: usize,
    structure: &Structure, config: &Config)
  -> Result<Option<SymmetricTensor3D>, CluEError>
{
  if particle0.isotope.spin_multiplicity() < 3 {
    return Ok(None);
  }

  match structure.extract_electric_quadrupole_specifier(particle_index,config)
  {
    Some(tensor_specifier) => {
      let spin_multiplicity = structure.bath_particles[particle_index]
        .isotope.spin_multiplicity();
      let (tensor,_) = construct_symmetric_tensor_from_tensor_specifier(rng,
        tensor_specifier, Some(particle_index),spin_multiplicity,
        structure, config)?;

      if tensor.any_nan(){
        return Err(CluEError::NANTensorQuadrupole(
          structure.particle_label(particle_index),
          particle0.isotope.to_string()));
      }
      Ok(Some(tensor))
    },
    None => Ok(None),
  }
}
//------------------------------------------------------------------------------
fn construct_bath_zerofield_tensor(rng: &mut ChaCha20Rng,
    particle0: &Particle,particle_index: usize,
    structure: &Structure, config: &Config)
  -> Result<Option<(SymmetricTensor3D,Vec::<CxMat>)>, CluEError>
{
  if particle0.isotope.spin_multiplicity() < 3 {
    return Ok(None);
  }

  match structure.extract_zerofield_specifier(particle_index,config)
  {
    Some(tensor_specifier) => {
      let spin_multiplicity = structure.bath_particles[particle_index]
        .isotope.spin_multiplicity();
      let (tensor,spherical_tensor_coefficients) 
          = construct_symmetric_tensor_from_tensor_specifier(rng,
        tensor_specifier, Some(particle_index),spin_multiplicity,
        structure, config)?;

      if tensor.any_nan(){
        return Err(CluEError::NANTensorZerofield(
          structure.particle_label(particle_index),
          particle0.isotope.to_string()));
      }
      Ok(Some((tensor,spherical_tensor_coefficients)))
    },
    None => Ok(None),
  }
}
//------------------------------------------------------------------------------
fn construct_hyperfine_tensor(rng: &mut ChaCha20Rng,
    central_particle: &CentralSpin, 
    particle0: &Particle, particle_index: usize, 
    structure: &Structure, config: &Config) 
  -> Result<SymmetricTensor3D, CluEError>
{

  let tensor: SymmetricTensor3D;
  if let Some(tensor_specifier) = structure
    .extract_hyperfine_specifier(particle_index,config)
  {
    let spin_multiplicity = structure.bath_particles[particle_index]
      .isotope.spin_multiplicity();
    (tensor,_) = construct_symmetric_tensor_from_tensor_specifier(rng,
        tensor_specifier, Some(particle_index),spin_multiplicity,structure, 
        config)?;

  }else{

    let gamma_e = central_particle.isotope.gyromagnetic_ratio();

    let gamma0 = particle0.isotope.gyromagnetic_ratio();
    
    let mut hf_ten = SymmetricTensor3D::zeros();
    for ii in 0..central_particle.weighted_coordinates.len(){
      let r = central_particle.weighted_coordinates.xyz(ii)?;
      let delta_r = &r - &particle0.coordinates;

      // A nucleus at a point of the central spin position (e.g. the N of a
      // nitroxide with spin density on its atom) has no point-dipole
      // coupling to it: 1/r^3 and the direction r/|r| are undefined.
      if delta_r.norm() == 0.0{
        return Err(CluEError::BathSpinAtCentralSpinPosition(
              structure.particle_label(particle_index),
              particle0.isotope.to_string(), ii, 
              central_particle.weighted_coordinates.len()));
      }
    
      let w = central_particle.weighted_coordinates.weight(ii);
    
      let ten = construct_point_dipole_dipole_tensor(gamma_e,gamma0,&delta_r);
      hf_ten = &hf_ten + &(w*&ten);
    }
    tensor = hf_ten;
        
  }

  if tensor.any_nan(){
    return Err(CluEError::NANTensorHyperfine(
          structure.particle_label(particle_index),
          particle0.isotope.to_string()));
  }
  Ok(tensor)
}
//------------------------------------------------------------------------------
pub fn get_perpendicular_dipole_dipole_frequency(
    gyromagnetic_ratio_1: f64,
    gyromagnetic_ratio_2: f64,
    r: f64
    ) -> f64 {
  JOULES_TO_HERTZ*
  MU0/(4.0*PI)*gyromagnetic_ratio_1*gyromagnetic_ratio_2   
  *HBAR*HBAR/r/r/r
}
//------------------------------------------------------------------------------
pub fn construct_point_dipole_dipole_tensor(
    gyromagnetic_ratio_1: f64,
    gyromagnetic_ratio_2: f64,
    delta_r: &Vector3D
    ) -> SymmetricTensor3D {

  let r = delta_r.norm();
  
  let n = (1.0/r) * delta_r;
 
  let n3nt = 3.0 * &n.self_outer(); 

  let h_perp = get_perpendicular_dipole_dipole_frequency(gyromagnetic_ratio_1,
      gyromagnetic_ratio_2,r);

  h_perp*&(&SymmetricTensor3D::eye() - &n3nt)

}
//------------------------------------------------------------------------------
/// This function takes three values and three vectors and constructs
/// ___T___ = ___XE___trans(___X___), where ___E___ is the digonal matrix of
/// the values and ___X___ is a 3×3 matrix with each vector as a column.
pub fn construct_symmetric_tensor_from_values_and_vectors(
    evals: &[f64;3], evecs: &[Vector3D;3]) -> SymmetricTensor3D
{

  let mut ten = SymmetricTensor3D::zeros();
  for (ii,v) in evecs.iter().enumerate(){
    ten = &ten + &(v.self_outer()).scale(evals[ii]);
  }

  ten

}
//------------------------------------------------------------------------------
/// This function takes `&TensorSpecifier` and generates a `SymmetricTensor3D`.
/// Depending on the `TensorSpecifier`, additional information may be 
/// required, which is supplied by the other arguments.
pub fn construct_symmetric_tensor_from_tensor_specifier(rng: &mut ChaCha20Rng,
    tensor_specifier: &TensorSpecifier, particle_index_opt: Option<usize>,
    spin_multiplicity: usize,
    structure: &Structure, config: &Config) 
  -> Result<(SymmetricTensor3D,Vec::<CxMat>), CluEError>
{
  match tensor_specifier{
    TensorSpecifier::Unspecified => Err(CluEError::NoTensorSpecifier),
    TensorSpecifier::Eig(eig_specifier) 
        => construct_symmetric_tensor_from_eig_specifier(rng,eig_specifier,
            particle_index_opt, spin_multiplicity,structure, config),
    TensorSpecifier::SymmetricTensor3D(tensor) 
        => Ok((tensor.clone(),Vec::<CxMat>::new())),
  }
}
//------------------------------------------------------------------------------
fn construct_symmetric_tensor_from_eig_specifier(rng: &mut ChaCha20Rng,
    tensor_specifier: &EigSpecifier, particle_index_opt: Option<usize>,
    spin_multiplicity: usize,
    structure: &Structure, config: &Config) 
  -> Result<(SymmetricTensor3D,Vec::<CxMat>), CluEError>
{
  let Some(values) = tensor_specifier.values else{
    return Err(CluEError::NoTensorValues);
  }; 

  let mut axes = Vec::<Vector3D>::with_capacity(2);
  let mut axis_dims = Vec::<usize>::with_capacity(2);

  const X: usize = 0;
  const Y: usize = 1;
  const Z: usize = 2;
  if let Some(axis_specifier) = &tensor_specifier.z_axis{
    let mut axis = axis_specifier.to_vector3d(rng,particle_index_opt,structure,
        config)?;
    axis = axis.normalize();
    axes.push(axis);
    axis_dims.push(Z);
  }

  if let Some(axis_specifier) = &tensor_specifier.x_axis{
    let mut axis = axis_specifier.to_vector3d(rng,particle_index_opt,structure,
        config)?;

    if axes.len() == 1{
      axis = &axis - &axes[0].scale(axes[0].dot(&axis));
    }
    axis = axis.normalize();
    axes.push(axis);
    axis_dims.push(X);
  }

  if axes.len() < 2 {
    if let Some(axis_specifier) = &tensor_specifier.y_axis{
      let mut axis = axis_specifier.to_vector3d(rng,
          particle_index_opt, structure, 
          config)?;
      if axes.len() == 1{
        axis = &axis - &axes[0].scale(axes[0].dot(&axis));
      }
      axis = axis.normalize();
      axes.push(axis);
      axis_dims.push(Y);
    }
  }


  if axis_dims.len() != 2{
    return Err(CluEError::WrongNumberOfAxes(axes.len(),2))
  }
  let axis_dims = [axis_dims[0],axis_dims[1]];

   
  let all_3_axes: [Vector3D; 3] = match axis_dims{
    [Z,X] => {
       let mut axis = axes[0].cross(&axes[1]);
       axis = axis.scale(1.0/axis.norm());
       [axes[1].clone(),axis,axes[0].clone()]
    },
    [Z,Y] => {
       let mut axis = axes[1].cross(&axes[0]);
       axis = axis.scale(1.0/axis.norm());
       [axis,axes[1].clone(),axes[0].clone()]
    },
    [X,Y] => {
       let mut axis = axes[0].cross(&axes[1]);
       axis = axis.scale(1.0/axis.norm());
       [axes[0].clone(),axes[1].clone(),axis]
    },
    _ => return Err(CluEError::InvalidAxes),
  };

  let rot_mat = array![
    [all_3_axes[0].x(),all_3_axes[1].x(),all_3_axes[2].x()],
    [all_3_axes[0].y(),all_3_axes[1].y(),all_3_axes[2].y()],
    [all_3_axes[0].z(),all_3_axes[1].z(),all_3_axes[2].z()],
  ];
    

  let mut spherical_tensor_coefficients = tensor_specifier
      .spherical_tensor_coefficients.clone(); 

  if !spherical_tensor_coefficients.is_empty(){

    if tensor_specifier.stevens{
      spherical_tensor_coefficients = stevens_to_spherical_coefficients(
          spin_multiplicity,&spherical_tensor_coefficients,1e-12)?;    
    }
  
    let (axis,angle) = rotation_matrix_to_axis_angle(&rot_mat)?;
    let axis = Vector3D::from([ axis[0],axis[1],axis[2] ]); 
  
    for coefs in spherical_tensor_coefficients.iter_mut(){
      let d_mat = expmap_spin_axis_angle(coefs.dim().0, &axis, angle)?;
      *coefs = d_mat.dot(coefs);
    }
  }

  let ten = construct_symmetric_tensor_from_values_and_vectors(
      &values, &all_3_axes);

  Ok((ten,spherical_tensor_coefficients))

}
//------------------------------------------------------------------------------
// 
// <T>_e = sum_e'  <m|I_{e,m}|m> T_{mn}[e][e']
// `ten` = T_{mn}
// `state` = |m>

// TODO: Rethink format and then add error checks.
fn evaluate_mean_field(ten: &SymmetricTensor3D, state: &CxMat)
  -> Result<Vector3D,CluEError>
{

  let spin_multiplicity = state.len();

  let sx = spin_x(spin_multiplicity);
  let sy = spin_y(spin_multiplicity);
  let sz = spin_z(spin_multiplicity);

  let ex = expectation_value(&sx,state)?;
  let ey = expectation_value(&sy,state)?;
  let ez = expectation_value(&sz,state)?;

  let mfx = ten.xx()*ex + ten.xy()*ey + ten.xz()*ez; 
  let mfy = ten.yx()*ex + ten.yy()*ey + ten.yz()*ez; 
  let mfz = ten.zx()*ex + ten.zy()*ey + ten.zz()*ez; 

  Ok(Vector3D::from([mfx.re,mfy.re,mfz.re]))
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/*
#[derive(Debug,Clone,PartialEq)] 
pub struct SpinSphericalTensors{
  tensors: HashMap::<(usize,usize),Vec::<CxMat>>,
}

impl SpinSphericalTensors{
  //----------------------------------------------------------------------------
  pub fn len(&self) -> usize{
    self.tensors.len()
  }
  //----------------------------------------------------------------------------
  pub fn new() -> Self{
    Self { tensors: HashMap::<(usize,usize),Vec::<CxMat>>::new() }
  }
  //----------------------------------------------------------------------------
  pub fn get(&self, m: usize,n: usize) -> Option< &Vec::<CxMat> >
  {
    self.tensors.get(&(m,n))
    /*
    if m != n { return None;} 

    if n >= self.len() { return None; }

    Some(&self.tensors[n])
    */
  }
  //----------------------------------------------------------------------------
  pub fn rotate_passive(&mut self, 
      dir: &UnitSpherePoint,
      ) -> Result<(),CluEError>
  {
  
    let mut d_matrices = HashMap::<usize,CxMat>::new();

    for ( (_m,_n),particle_tensors) in self.tensors.iter_mut(){
    
      for coeficients in particle_tensors.iter_mut(){
        let l = coeficients.dim().0;

        if !d_matrices.contains_key(&l){
          let d_mat = wigner_dir(l, dir)?;
          d_matrices.insert(l, d_mat);
        }

        let Some(d_mat) = d_matrices.get(&l) else {
          return Err(CluEError::MissingDMatrix(l));
        };

        *coeficients = d_mat.dot(coeficients);

      }
    }

    Ok(())
  }
  //----------------------------------------------------------------------------
}
*/
//----------------------------------------------------------------------------
pub fn spherical_tensors_rotate_passive(
    spherical_tensors: &mut SpinSphericalTensors, 
    dir: &UnitSpherePoint,
    ) -> Result<(),CluEError>
{

  let mut d_matrices = HashMap::<usize,CxMat>::new();

  for ( (_m,_n),particle_tensors) in spherical_tensors.iter_mut(){
  
    for coeficients in particle_tensors.iter_mut(){
      let l = coeficients.dim().0;

      if let std::collections::hash_map::Entry::Vacant(e) = d_matrices.entry(l) {
        let d_mat = wigner_dir(l, dir)?;
        e.insert(d_mat);
      }

      let Some(d_mat) = d_matrices.get(&l) else {
        return Err(CluEError::MissingDMatrix(l));
      };

      *coeficients = d_mat.dot(coeficients);

    }
  }

  Ok(())
}
//----------------------------------------------------------------------------

//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[cfg(test)]
mod tests{
  use super::*;
  use crate::physical_constants::*;
  use crate::elements::Element;
  use crate::space_3d::{SymmetricTensor3D, Vector3D};
  use crate::config::particle_config::ParticleConfig;
  use crate::structure::pdb;
  use crate::Config;
  use crate::config::CentralSpinCoordinates;
  use crate::structure::particle_filter::{ParticleFilter, 
    SecondaryParticleFilter,VectorSpecifier};
  //use crate::config::lexer::get_tokens_from_line;
  use crate::io::FromTOMLString;

  use ndarray::array;
  use ndarray_linalg::Norm;
  use rand_chacha::{rand_core::SeedableRng, ChaCha20Rng};

  //----------------------------------------------------------------------------
  #[allow(non_snake_case)]
  #[test]
  fn test_HamiltonianTensors_generate(){

    let mut config = Config::from_toml_string(r##"
        structure.file = "assets/TEMPO.pdb"
        structure.radius = 18 
        pulse_sequence.number_timepoints = [101]
        pulse_sequence.tau_increments = [1e-1] 
        cluster_expansion.method = "cce"
        cluster_expansion.max_cluster_size = 2
        conditions.magnetic_field = 1.2
        structure.replicate_unit_cell = true

        [central_spin]
        position = [28,29]

        [[groups]]
        name = "tempo_h"
        require.residues = ["TEM"]
        require.elements = ["H"]

        1H.c3_tunnel_splitting = 80e-3

        [[groups]]
        name = "tempo_o"
        require.residues = ["TEM"]
        require.elements = ["O"]

        [[groups]]
        name = "tempo_c"
        require.residues = ["TEM"]
        require.elements = ["C"]

        [[groups]]
        name = "tempo_n"
        require.residues = ["TEM"]
        require.elements = ["N"]

        14N.electric_quadrupole.values = [-1.12, -5.88, 7.0]
        14N.electric_quadrupole.axes.x = {to_same_molecule_as = "tempo_o"}
        14N.electric_quadrupole.axes.y.from_bonded_to = "tempo_c"
        14N.electric_quadrupole.axes.y.to_bonded_to = "tempo_c"
        

        14N.hyperfine.values = [16.086, 16.086, 103.356]
        14N.hyperfine.axes.x = [-1.15, -0.47,  0.71]
        14N.hyperfine.axes.y = [-1.09,  2.23, -0.49]

        # unrealistic, but useful for testing
        14N.g_matrix.values = [1.0, 1.0, 1.0]
        14N.g_matrix.axes.x = [-1.15, -0.47,  0.71]
        14N.g_matrix.axes.y = [-1.09,  2.23, -0.49]


        "##).unwrap();
    config.set_defaults().unwrap();

    let mut rng = ChaCha20Rng::from_entropy();

    let structure = Structure::build_structure(&mut rng,&config).unwrap();

    assert_eq!(structure.number_active(),19);

    let tensors = HamiltonianTensors::generate(&mut rng, &structure, &config)
        .unwrap();

    assert_eq!(tensors.spin_multiplicities.len(),20);


    // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    // Test nitrogen Zeeman

    let tensor = tensors.spin1_tensors.get(19).unwrap().clone();

    // -μN·B/h for g = 1 and B = 1.2 T. CODATA 2022 (NIST): μN/h =
    // 7.6225932188(24) MHz/T gives -9147111.8626(29) Hz; the literal is the
    // value the code computes from the constants in physical_constants.rs.
    // The check is relative: an absolute 1e-12 is below the f64 spacing
    // (~1.9e-9) at this magnitude.
    let ref_value = -9147111.862617394;
    assert!( ((tensor.z() - ref_value)/ref_value).abs() < 1e-12);
    assert!( (tensor.x()/ref_value).abs() < 1e-12);
    assert!( (tensor.y()/ref_value).abs() < 1e-12);
    // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    // Test nitrogen electric quadrupole coupling.
    let tensor = tensors.spin2_tensors.get(19,19).unwrap().clone();
    let values = [-1120000.0, -5880000.0, 7000000.0];

    let r_n = Vector3D::from([36.440e-10, 36.900e-10,  37.100e-10]);
    let r_o = Vector3D::from([35.290e-10,  36.430e-10,  37.810e-10]);
    let r_c1 = Vector3D::from([37.700e-10, 36.150e-10, 37.340e-10]);
    let r_c19 = Vector3D::from([36.610e-10, 38.380e-10, 36.850e-10]);

    let r_no = &r_o - &r_n;
    let r_cc = &r_c19 - &r_c1;

    let x = r_no.normalize();
    let y = (&r_cc - &x.scale(x.dot(&r_cc))).normalize();

    assert_eq!(&tensor*&r_no,r_no.scale(values[0]));
    assert!((&(&tensor*&x) 
          - &x.scale(values[0])).norm()/values[0].abs() < 1e-9 );

    assert!((&(&tensor*&y) 
          - &y.scale(values[1])).norm()/values[1].abs() < 1e-9 );

    // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    // Test nitrogen hyperfine coupling.
    let values = [16086000.0, 16086000.0, 103356000.0];
    let tensor = tensors.spin2_tensors.get(0,19).unwrap().clone();

    assert_eq!(&tensor*&r_no,r_no.scale(values[0]));
    assert!((&(&tensor*&x) 
          - &x.scale(values[0])).norm()/values[0].abs() < 1e-9 );

    assert!((&(&tensor*&y) 
          - &y.scale(values[1])).norm()/values[1].abs() < 1e-9 );

    // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    // Test methyl exchange coupling.
    let methyl_tensor_indices = [[1,2,3], [4,5,6], [13,14,15], [16,17,18]];
    let j = -2.0*80e3/3.0;
    let tol = 1e-12;
    for methyl in methyl_tensor_indices.iter(){
      for &h in methyl.iter(){
        for idx in 0..20{
          if h == idx {
            assert!(tensors.spin2_tensors.get(h,idx).is_none());
            continue;
          }
          let ten = tensors.spin2_tensors.get(h,idx).unwrap();

          if methyl.contains(&idx){
            assert!( (ten.trace()/(3.0*j) - 1.0).abs() < tol)
          }else{
            assert!((ten.trace()/ten.xx()).abs() < tol)
          }
        }
      }
    }

  }
  //----------------------------------------------------------------------------
  // N15 (plan_populations.md, Stage 1.5): the Zeeman vector of a bath spin
  // with a user g-matrix follows the orientation; isotropic bath spins do 
  // not change.
  #[test]
  fn test_rotate_pasive_bath_g_matrix(){

    let mut config = Config::from_toml_string(r##"
        structure.file = "assets/TEMPO.pdb"
        structure.radius = 18 
        pulse_sequence.number_timepoints = [101]
        pulse_sequence.tau_increments = [1e-1] 
        cluster_expansion.method = "cce"
        cluster_expansion.max_cluster_size = 2
        conditions.magnetic_field = 1.2
        structure.replicate_unit_cell = true

        [central_spin]
        position = [28,29]

        [[groups]]
        name = "tempo_n"
        require.residues = ["TEM"]
        require.elements = ["N"]

        # unrealistic, but useful for testing
        14N.g_matrix.values = [1.0, 2.0, 3.0]
        14N.g_matrix.axes.x = [-1.15, -0.47,  0.71]
        14N.g_matrix.axes.y = [-1.09,  2.23, -0.49]
        "##).unwrap();
    config.set_defaults().unwrap();

    let mut rng = ChaCha20Rng::seed_from_u64(15);
    let structure = Structure::build_structure(&mut rng,&config).unwrap();
    let tensors = HamiltonianTensors::generate(&mut rng, &structure, &config)
        .unwrap();

    let n_spins = tensors.spin_multiplicities.len();
    let idx_n = n_spins - 1;
    assert_eq!(tensors.spin_multiplicities[idx_n], 3);

    // Only the nitrogen, which has a g-matrix, stores its gamma matrix.
    assert_eq!(tensors.bath_gamma_matrices.len(), n_spins);
    for (idx, gamma_opt) in tensors.bath_gamma_matrices.iter().enumerate(){
      assert_eq!(gamma_opt.is_some(), idx == idx_n);
    }
    let gamma = tensors.bath_gamma_matrices[idx_n].clone().unwrap();

    // The g-matrix is anisotropic, with eigenvalues [1, 2, 3]·μN/ħ.
    let mu_hbar = MUN/HBAR;
    assert!((gamma.trace() - 6.0*mu_hbar).abs() < 1e-12*mu_hbar);

    let b = 1.2;
    let dirs = [Vector3D::from([0.3, -0.5, 0.8]), 
      Vector3D::from([-0.9, 0.2, 0.1]), Vector3D::from([0.0, 0.0, 1.0])];

    for dir in dirs.iter(){
      let d = dir.normalize();
      let mut rotated = tensors.clone();
      rotated.rotate_pasive(&UnitSpherePoint::from(d.clone())).unwrap();

      // The field is along the lab z-axis, which is d in the molecular
      // frame, so ν_z = -B dᵀγd/(2π), and |ν| = B|γd|/(2π).
      let nu = rotated.spin1_tensors.get(idx_n).unwrap();
      let gamma_d = &gamma*&d;
      let nu_z_ref = -b*d.dot(&gamma_d)/(2.0*PI);
      let nu_norm_ref = b*gamma_d.norm()/(2.0*PI);
      assert!((nu.z() - nu_z_ref).abs() <= 1e-12*nu_norm_ref);
      assert!((nu.norm() - nu_norm_ref).abs() <= 1e-12*nu_norm_ref);

      // The central spin satisfies the same relation (same convention).
      let gamma_e = &tensors.central_spin_gamma_matrix;
      let nu_e = rotated.spin1_tensors.get(0).unwrap();
      let gamma_e_d = gamma_e*&d;
      let nu_e_norm_ref = b*gamma_e_d.norm()/(2.0*PI);
      assert!((nu_e.z() + b*d.dot(&gamma_e_d)/(2.0*PI)).abs() 
          <= 1e-12*nu_e_norm_ref);

      // A central spin with the nitrogen's gamma matrix gets the same
      // rotated Zeeman vector as the nitrogen.
      let mut same_gamma = tensors.clone();
      same_gamma.central_spin_gamma_matrix = gamma.clone();
      same_gamma.rotate_pasive(&UnitSpherePoint::from(d.clone())).unwrap();
      let nu_0 = same_gamma.spin1_tensors.get(0).unwrap();
      assert!((nu_0 - nu).norm() <= 1e-12*nu_norm_ref);

      // Isotropic bath spins are unchanged, bit for bit (`Vector3D`'s `==`
      // has a tolerance, so the components are compared).
      for idx in 1..idx_n{
        let v = rotated.spin1_tensors.get(idx).unwrap();
        let v0 = tensors.spin1_tensors.get(idx).unwrap();
        assert_eq!([v.x(), v.y(), v.z()], [v0.x(), v0.y(), v0.z()]);
      }

      // The Zeeman vectors do not accumulate rotations: rotating twice
      // equals rotating once to the last orientation.
      let mut twice = tensors.clone();
      twice.rotate_pasive(&UnitSpherePoint::from(
            Vector3D::from([0.1, 0.7, -0.2]))).unwrap();
      twice.rotate_pasive(&UnitSpherePoint::from(d.clone())).unwrap();
      for idx in 0..n_spins{
        let v = twice.spin1_tensors.get(idx).unwrap();
        let v0 = rotated.spin1_tensors.get(idx).unwrap();
        assert_eq!([v.x(), v.y(), v.z()], [v0.x(), v0.y(), v0.z()]);
      }
    }

    // A tilted orientation changes the nitrogen's Zeeman vector.
    let mut rotated = tensors.clone();
    rotated.rotate_pasive(&UnitSpherePoint::from(dirs[0].clone())).unwrap();
    let nu = rotated.spin1_tensors.get(idx_n).unwrap();
    let nu_unrotated = tensors.spin1_tensors.get(idx_n).unwrap();
    assert!((nu - nu_unrotated).norm() > 1e-3*nu_unrotated.norm());
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_construct_symmetric_tensor_from_tensor_specifier(){
    let mut rng = ChaCha20Rng::from_entropy();
    let filename = "./assets/TEMPO.pdb";
    let mut structure = pdb::parse_pdb(filename,0).unwrap();
    let mut config = Config::new();
    config.central_spin_position = Some(
        CentralSpinCoordinates::CentroidOverSerials(vec![28,29]) );
    config.set_defaults().unwrap();
    structure.build_primary_structure(&mut rng, &config).unwrap();

    config.particles.push( ParticleConfig::new("nitrogen".to_string()) );
    let mut filter = ParticleFilter::new();
    filter.elements = vec![Element::Nitrogen];
    config.particles[0].filter = Some(filter);

    let label = String::from("oxygen");
    config.particles.push( ParticleConfig::new(label.clone()) );
    let mut filter = ParticleFilter::new();
    filter.elements = vec![Element::Oxygen];
    config.particles[1].filter = Some(filter);

    let label = String::from("carbon");
    config.particles.push( ParticleConfig::new(label.clone()) );
    let mut filter = ParticleFilter::new();
    filter.elements = vec![Element::Carbon];
    config.particles[2].filter = Some(filter);

    let vector_specifier_no = VectorSpecifier::Diff(
        SecondaryParticleFilter::Particle,"nitrogen".to_string(),
        SecondaryParticleFilter::Bonded,"oxygen".to_string());

    let vector_specifier_cc = VectorSpecifier::Diff(
        SecondaryParticleFilter::Bonded,"carbon".to_string(),
        SecondaryParticleFilter::Bonded,"carbon".to_string());

    let r_n = Vector3D::from([36.440e-10, 36.900e-10,  37.100e-10]);
    let r_o = Vector3D::from([35.290e-10,  36.430e-10,  37.810e-10]);
    let r_c1 = Vector3D::from([37.700e-10, 36.150e-10, 37.340e-10]);
    let r_c19 = Vector3D::from([36.610e-10, 38.380e-10, 36.850e-10]);

    let delta_r_no = &r_o - &r_n;
    let delta_r_cc = &r_c19 - &r_c1;

    let particle_index = 27;
    assert_eq!(structure.bath_particles[particle_index].element,
        Element::Nitrogen);
    let r_no = vector_specifier_no.to_vector3d(&mut rng,
        Some(particle_index),&structure,
        &config).unwrap();
    assert_eq!(r_no,delta_r_no);

    let r_cc = vector_specifier_cc.to_vector3d(&mut rng,
        Some(particle_index),&structure,
        &config).unwrap();
    assert_eq!(r_cc,delta_r_cc);


    // de Oliveira, M.; Knitsch, R.; Sajid, M.; Stute, A.; Elmer, L.-M.; 
    // Kehr, G.; Erker, G.; Magon, C. J.; Jeschke, G.; Eckert, H.
    // Aminoxyl Radicals of B/P Frustrated Lewis Pairs:
    // Refinement of the Spin-Hamiltonian Parameters by Field- and
    // Temperature-Dependent Pulsed EPR Spectroscopy.
    // PLoS ONE 2016, 11 (6), e0157944.
    // https://doi.org/10.1371/journal.pone.0157944.
    let e2qqh = 3.5*1e6; // Hz
    let eta = 0.68;
    let values = [e2qqh*(eta-1.0), e2qqh*(-eta-1.0), 2.0*e2qqh];
    assert_eq!(values,[-1119999.9999999998, -5880000.000000001, 7000000.0]);

    let tensor_specifier = TensorSpecifier::Eig(EigSpecifier{
      values: Some(values),
      x_axis: Some(vector_specifier_no),
      y_axis: Some(vector_specifier_cc),
      z_axis: None,
      spherical_tensor_coefficients: Vec::<CxMat>::new(),
      stevens: false,
    });

    let (tensor,_) = construct_symmetric_tensor_from_tensor_specifier(&mut rng,
        &tensor_specifier, Some(particle_index),1,&structure, &config).unwrap();

    let x = r_no.normalize();
    let y = (&r_cc - &x.scale(x.dot(&r_cc))).normalize();

    assert_eq!(&tensor*&r_no,r_no.scale(values[0]));
    assert!((&(&tensor*&x) 
          - &x.scale(values[0])).norm()/values[0].abs() < 1e-9 );

    assert!((&(&tensor*&y) 
          - &y.scale(values[1])).norm()/values[1].abs() < 1e-9 );
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_construct_symmetric_tensor_from_values_and_vectors(){
    let x = Vector3D::from([1.0, 0.0, 0.0]);
    let y = Vector3D::from([0.0, 1.0, 0.0]);
    let z = Vector3D::from([0.0, 0.0, 1.0]);

    let xyz = [x,y,z];
    let evals = [-1.0,2.0,10.0];

    let ten = construct_symmetric_tensor_from_values_and_vectors(
        &evals,&xyz);

    let xyz_ten = SymmetricTensor3D::from([evals[0],0.0,0.0,
                                                    evals[1], 0.0,
                                                              evals[2]]);

    assert_eq!(ten.xx(),xyz_ten.xx());
    assert_eq!(ten.xy(),xyz_ten.xy());
    assert_eq!(ten.xz(),xyz_ten.xz());
    assert_eq!(ten.yy(),xyz_ten.yy());
    assert_eq!(ten.yz(),xyz_ten.yz());
    assert_eq!(ten.zz(),xyz_ten.zz());

    let v1 = Vector3D::from([1.0,1.0,1.0]).scale(1.0/3.0f64.sqrt());
    let v2 = Vector3D::from([-1.0,-1.0,2.0]).scale(1.0/6.0f64.sqrt());
    let v3 = Vector3D::from([1.0,-1.0,0.0]).scale(1.0/2.0f64.sqrt());

    assert!( (v1.norm() - 1.0) < 1e-12);
    assert!( (v2.norm() - 1.0) < 1e-12);
    assert!( (v3.norm() - 1.0) < 1e-12);
    assert!( v1.dot(&v2) < 1e-12);
    assert!( v1.dot(&v3) < 1e-12);
    assert!( v2.dot(&v3) < 1e-12);
    
    let evecs = [v1,v2,v3];


    let ten = construct_symmetric_tensor_from_values_and_vectors(
        &evals,&evecs);

    for (ii,v) in evecs.iter().enumerate(){
      assert_eq!(&ten*v , v.scale(evals[ii]));
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_construct_zeeman_tensor() {
    let gmr = -ELECTRON_G*MUB/HBAR;
    // CODATA 2022 (NIST): γe = 1.760 859 627 84(55) × 10^11 s^-1 T^-1.
    assert!((gmr+1.76085962784e11).abs() < 0.00000000055e11);
    let gyromagnetic_ratio = SymmetricTensor3D::from([gmr,0.0, 0.0,
                                                          gmr, 0.0,
                                                               gmr]); 
    let magnetic_field = Vector3D::from([0.0, 0.0, 1.2]);

    let zeeman = construct_zeeman_tensor(&gyromagnetic_ratio,&magnetic_field);
    assert_eq!(zeeman.x(),0.0);
    assert_eq!(zeeman.y(),0.0);
    // γe·B/(2π) with the CODATA 2022 γe; the tolerance is the propagated
    // CODATA uncertainty, 0.00000000055e11·1.2/(2π) ≈ 10.5 Hz.
    assert!( (zeeman.z() - 33629941663.40).abs() < 11.0);

    let gmr =  5.5856946893*MUN/HBAR;
    let gyromagnetic_ratio = SymmetricTensor3D::from([gmr,0.0, 0.0,
                                                          gmr, 0.0,
                                                               gmr]); 
    let magnetic_field = Vector3D::from([0.0, 0.0, 11.7434]);
    let zeeman = construct_zeeman_tensor(&gyromagnetic_ratio,&magnetic_field);
    assert_eq!(zeeman.x(),0.0);
    assert_eq!(zeeman.y(),0.0);
    assert!( (zeeman.z() + 500.0e6).abs() < 1e6);

  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_get_perpendicular_dipole_dipole_frequency(){
    let gmr = Isotope::Hydrogen1.gyromagnetic_ratio();
    // CODATA 2022 (NIST): γp = 2.675 221 8708(11) × 10^8 s^-1 T^-1.
    let gmr0 = 2.6752218708e8;
    assert!( (gmr-gmr0).abs() < 0.000_000_001_1e8);
    let r = 1.5e-10;
    let freq = get_perpendicular_dipole_dipole_frequency(gmr,gmr,r);
    
    // μ0/(4π)·γp²·ħ/r³/(2π) from CODATA 2022 γp and μ0.
    let ref_freq = 35591.15878;
    assert!((freq-ref_freq).abs()/ref_freq<1e-9);
  
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_construct_point_dipole_dipole_tensor(){
  
    let gmr = Isotope::Hydrogen1.gyromagnetic_ratio();
    let r = 1.5e-10;
    let freq = get_perpendicular_dipole_dipole_frequency(gmr,gmr,r);

    let phi_list = (0..=10).map(|x| (x as f64)/10.0*PI*2.0)
      .collect::<Vec::<f64>>();

    let theta_list = (0..=10).map(|x| (2.0*(x as f64)/10.0 - 1.0f64).acos())
      .collect::<Vec::<f64>>();

    for &theta in theta_list.iter(){
      let ct = theta.cos();
      let st = theta.sin();

      for &phi in phi_list.iter(){
        let cp = phi.cos();
        let sp = phi.sin();


        let delta_r = r*&Vector3D::from([st*cp,st*sp,ct]);

        assert!((delta_r.norm()-r).abs()/r<1e-12);

        let ten = construct_point_dipole_dipole_tensor(gmr,gmr,&delta_r);
        
        let nnt = SymmetricTensor3D::from(
            [cp*cp*st*st, cp*sp*st*st, cp*st*ct,
                          sp*sp*st*st, sp*st*ct,
                                          ct*ct]);
        let ref_ten = freq*&(&SymmetricTensor3D::eye() - &(3.0*&nnt));

        let err_ten = &ten - &ref_ten; 

        let tol = freq*1e-9;
        assert!(err_ten.xx().abs() < tol);
        assert!(err_ten.xy().abs() < tol);
        assert!(err_ten.xz().abs() < tol);
        assert!(err_ten.yy().abs() < tol);
        assert!(err_ten.yz().abs() < tol);
        assert!(err_ten.zz().abs() < tol);


      }
    }
  }

  //----------------------------------------------------------------------------
  #[test]
  #[allow(non_snake_case)]
  fn test_Spin1Tensors() {
    let number = 3;
    let mut sf_tens = Spin1Tensors::new(number);

    for ii in 0..number {

      let mut ten = Vector3D::zeros();
      let val = 1.0 + (ii as f64);
      ten.set_x(val);

      sf_tens.set(ii,ten);

    }

    let expected_values = [1.0, 2.0, 3.0];

    for (ii, expected) in expected_values.iter().enumerate() {

      let ten = sf_tens.get(ii).unwrap();
      let val = ten.x();
      assert!( (val-expected).abs() < 1e-12 ); 

    }


  }
  //----------------------------------------------------------------------------
  #[test]
  #[allow(non_snake_case)]
  fn test_Spin2Tensors() {
    let number = 3;
    let mut ss_tens = Spin2Tensors::new(number);

    let mut val = 0.0;
    for ii in 0..number {
      for jj in 0..number {

        let ten = SymmetricTensor3D::eye();
        val += 1.0;
        let ten = ten.scale(val);

        ss_tens.set(ii,jj,ten);
      }
    }
    let expected_values = vec![ 
      1.0, 4.0, 7.0, 
      4.0, 5.0, 8.0,
      7.0, 8.0, 9.0];

    let mut idx = 0;
    for ii in 0..number {
      for jj in 0..number {
        let ten = ss_tens.get(ii,jj).unwrap();
        let val = ten.xx();
        assert!( (val-expected_values[idx]).abs() < 1e-12 ); 
        idx += 1;
      }
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  #[allow(non_snake_case)]
  fn test_SpinSphericalTensors_rotate_passive() {
    let mut s3tens = SpinSphericalTensors::from([
         ( (0,0),vec![
           array![
             [ONE],
             [ZERO],
             [ZERO],
             [ZERO],
           ]
         ]),
    ]);

    let s3tens0 = s3tens.clone();
    spherical_tensors_rotate_passive(&mut s3tens,
        &UnitSpherePoint::new(0.0,0.0)).unwrap();
    assert!(approx_spin3uptensors(&s3tens,&s3tens0,1e-12));


    let a = SpinSphericalTensors::from([
         ( (0,0),vec![
           array![
             [-ONE],
             [ZERO],
             [ZERO],
             [ZERO],
           ]
         ],
        ),
    ]);
    spherical_tensors_rotate_passive(&mut s3tens,
        &UnitSpherePoint::new(2.0*PI,0.0)).unwrap();
    assert!(approx_spin3uptensors(&s3tens,&a,1e-12));

    spherical_tensors_rotate_passive(&mut s3tens,
        &UnitSpherePoint::new(0.0,2.0*PI)).unwrap();
    assert!(approx_spin3uptensors(&s3tens,&s3tens0,1e-12));
  }
  //----------------------------------------------------------------------------
  // Test 6 of plan_epos.md: spin density over group centroids
  // [["N", 0.4], ["O", 0.6]] gives the same point-dipole hyperfine tensors
  // as the distribution [[x_N, y_N, z_N, 0.4], [x_O, y_O, z_O, 0.6]] with
  // the N and O coordinates of the file.
  // The 14N at a site would have a singular point-dipole coupling, so it is
  // given a hyperfine tensor.
  #[test]
  fn test_hyperfine_of_weighted_group_centroids(){
    let generate = |position: &str|{
      let mut config = Config::from_toml_string(&format!(r##"
          structure.file = "assets/TEMPO.pdb"
          structure.radius = 18 
          pulse_sequence.number_timepoints = [101]
          pulse_sequence.tau_increments = [1e-1] 
          cluster_expansion.method = "cce"
          cluster_expansion.max_cluster_size = 2
          conditions.magnetic_field = 1.2
          structure.replicate_unit_cell = false
          central_spin.position = {}

          [[groups]]
          name = "N"
          require.serials = [28]
          14N.hyperfine.values = [16.086, 16.086, 103.356]
          14N.hyperfine.axes.x = [-1.15, -0.47,  0.71]
          14N.hyperfine.axes.y = [-1.09,  2.23, -0.49]

          [[groups]]
          name = "O"
          require.serials = [29]
          "##, position)).unwrap();
      config.set_defaults().unwrap();
      let mut rng = ChaCha20Rng::seed_from_u64(0);
      let structure = Structure::build_structure(&mut rng,&config).unwrap();
      let tensors = HamiltonianTensors::generate(&mut rng, &structure, 
          &config).unwrap();
      (structure, tensors)
    };

    let (structure0, tensors0) = generate(
        "[[36.440, 36.900, 37.100, 0.4], [35.290, 36.430, 37.810, 0.6]]");
    let (structure1, tensors1) = generate(r#"[["N", 0.4], ["O", 0.6]]"#);

    // The same bath, relative to the same origin.
    assert!((&structure1.pdb_origin - &structure0.pdb_origin).norm() 
        < 1e-9*ANGSTROM);
    assert_eq!(structure1.active_indices, structure0.active_indices);
    assert_eq!(tensors1.spin_multiplicities, tensors0.spin_multiplicities);
    assert!(tensors0.spin_multiplicities.len() > 1);

    // Hyperfine tensors: relative agreement.
    for idx in 1..tensors0.spin_multiplicities.len(){
      let a0 = tensors0.spin2_tensors.get(0,idx).unwrap();
      let a1 = tensors1.spin2_tensors.get(0,idx).unwrap();
      let scale = a0.elements.iter().fold(0.0f64, |m, x| m.max(x.abs()));
      assert!(scale > 0.0);
      for (x0, x1) in a0.elements.iter().zip(a1.elements.iter()){
        assert!((x1 - x0).abs() <= 1e-12*scale, "spin {}: {} vs {}", 
            idx, x0, x1);
      }
    }
  }
  //----------------------------------------------------------------------------
  // A bath nucleus at a point of the central spin position has no
  // point-dipole hyperfine coupling: the run stops with an error that names
  // the nucleus and the remedies, and each remedy (a hyperfine tensor, or
  // drop_probability = 1.0) lets the tensors be built.
  #[test]
  fn test_bath_spin_at_central_spin_position(){
    let generate = |position: &str, n_settings: &str|{
      let mut config = Config::from_toml_string(&format!(r##"
          structure.file = "assets/TEMPO.pdb"
          structure.radius = 18 
          pulse_sequence.number_timepoints = [101]
          pulse_sequence.tau_increments = [1e-1] 
          cluster_expansion.method = "cce"
          cluster_expansion.max_cluster_size = 2
          conditions.magnetic_field = 1.2
          structure.replicate_unit_cell = false
          central_spin.position = {}

          [[groups]]
          name = "N"
          require.serials = [28]
          {}

          [[groups]]
          name = "O"
          require.serials = [29]
          "##, position, n_settings)).unwrap();
      config.set_defaults().unwrap();
      let mut rng = ChaCha20Rng::seed_from_u64(0);
      let structure = Structure::build_structure(&mut rng,&config).unwrap();
      let n_label = structure.particle_label(structure.bath_particles.iter()
          .position(|p| p.serial == Some(28)).unwrap());
      (HamiltonianTensors::generate(&mut rng, &structure, &config), n_label)
    };
    let sites = r#"[["N", 0.4], ["O", 0.6]]"#;

    // The 14N (spin 1, active by default) is at site 0.
    let (result, n_label) = generate(sites, "");
    assert_eq!(result.err(), Some(CluEError::BathSpinAtCentralSpinPosition(
            n_label.clone(), "14N".to_string(), 0, 2)));
    // The same for a single point on the N.
    let (result, _) = generate("[28]", "");
    assert_eq!(result.err(), Some(CluEError::BathSpinAtCentralSpinPosition(
            n_label, "14N".to_string(), 0, 1)));

    // The remedies.
    let (result, _) = generate(sites, r#"
          14N.hyperfine.values = [16.086, 16.086, 103.356]
          14N.hyperfine.axes.x = [-1.15, -0.47,  0.71]
          14N.hyperfine.axes.y = [-1.09,  2.23, -0.49]"#);
    assert!(result.is_ok(), "{:?}", result.err());
    let (result, _) = generate(sites, "drop_probability = 1.0");
    assert!(result.is_ok(), "{:?}", result.err());
  }
  //----------------------------------------------------------------------------
  fn approx_spin3uptensors(
      tens0: &SpinSphericalTensors,
      tens1: &SpinSphericalTensors,
      thr: f64,
      ) -> bool
  {
    
    if tens0.len() != tens1.len(){ return false; }

    for (mn,part0) in tens0.iter(){
      let part1 = &tens1.get(mn).unwrap();
    
      if part0.len() != part1.len(){ return false; }

      for (jj,coef0) in part0.iter().enumerate(){
        let coef1 = &part1[jj];
        let err = (coef1 - coef0).norm();

        if err >= thr { return  false; }
      }
    }
    true
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
