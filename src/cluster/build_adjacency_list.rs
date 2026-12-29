use crate::config::Config;
//use crate::config::{Config,NeighborCutoff};
use crate::clue_errors::CluEError;
use crate::cluster::adjacency::AdjacencyList;
use crate::quantum::tensors::{
  get_perpendicular_dipole_dipole_frequency, HamiltonianTensors};
use crate::cluster_methods::appa::{
  appa_hahn_modulation_depth,
  appa_hahn_fourth_order_coefficient,
};
use crate::structure::Structure;
use crate::structure::exchange_groups::GetIndices;

//------------------------------------------------------------------------------
/// This function builds the clusterization graph, where spins are vertices,
/// and edges are crerated based on criteria defined in `config`.
pub fn build_adjacency_list(tensors: &HamiltonianTensors, 
    structure: &Structure, config: &Config) 
  -> Result<AdjacencyList, CluEError>
{

  let n_spins = tensors.len();
  let mut adjacency_list = AdjacencyList::with_capacity(n_spins);

  for idx0 in 1..n_spins{
    adjacency_list.connect(idx0,idx0);


    for idx1 in idx0+1..n_spins{

      if are_spins_neighbors(idx0,idx1, tensors,structure,config)?{
        adjacency_list.connect(idx0,idx1);
      }

    }
  }

  if config.connect_exchange_groups == Some(true){
    connect_exchange_groups(&mut adjacency_list,structure)?;
  }
  Ok(adjacency_list)
}
//------------------------------------------------------------------------------
/// This function returns `true` if the spins with tensor indices `idx0` and
/// `idx1` could be neighbors: they have the same spin multiplicity and pass
/// the cutoffs on their Zeeman frequencies. The other pair cutoffs
/// (`are_spins_neighbors()`) are not checked. 
/// As there, the checks are written as negated comparisons, so that a NaN 
/// value fails them.
#[allow(clippy::neg_cmp_op_on_partial_ord)]
pub fn are_spins_eligible(idx0: usize,idx1: usize,
    tensors: &HamiltonianTensors, config: &Config) -> bool
{
  // CluE can only handle clusters where all spin have the same 
  // spin multiplicity. 
  if tensors.spin_multiplicities[idx0] != tensors.spin_multiplicities[idx1]{
    return false;
  }

  let Some(zeeman0) = tensors.spin1_tensors.get(idx0) else {
    return false;
  };

  let Some(zeeman1) = tensors.spin1_tensors.get(idx1) else {
    return false;
  };

  let delta_zeeman = zeeman1 - zeeman0;

  // Assume conservation of Zeeman energy:
  // let H_Zeeman = dot(omega_1,I_1) + dot(omega_2,I_2),
  // and check if |omega_1 - omega_2| > cutoff.
  if let Some(cutoff_delta_zeeman) = &config.neighbor_cutoff_delta_zeeman{
    if !(delta_zeeman.norm() <= *cutoff_delta_zeeman) {
      return false;
    }
  }
  if let Some(cutoff_ave_zeeman) = &config.neighbor_cutoff_average_zeeman{
    let ave_zeeman = 0.5*(zeeman1 + zeeman0).norm();
    if !(ave_zeeman > *cutoff_ave_zeeman) {
      return false;
    }
  }

  true
}
//------------------------------------------------------------------------------
// This function determines if an edge should be placed between the vertices
// of spins with tensor indices `idx0` and `idx1`.
// The cutoff checks are written as negated comparisons, such as
// `!(x >= cutoff)`, so that a NaN value fails them and the spins are not
// neighbors.
#[allow(clippy::neg_cmp_op_on_partial_ord)]
fn are_spins_neighbors(idx0: usize,idx1: usize,
    tensors: &HamiltonianTensors, structure: &Structure, config: &Config) 
  -> Result<bool, CluEError>
{

  if !are_spins_eligible(idx0,idx1, tensors,config){
    return Ok(false);
  }

  let Some(dipdip) = tensors.spin2_tensors.get(idx0,idx1) else {
    return Ok(false);
  };

  let Some(hf0) = tensors.spin2_tensors.get(0,idx0) else {
    return Ok(false);
  };
  
  let Some(hf1) = tensors.spin2_tensors.get(0,idx1) else {
    return Ok(false);
  };

  let delta_hf = (hf0.zz() -hf1.zz()).abs();
  let b = ( -dipdip.xx() - dipdip.yy() ).abs();

  if let Some(cutoff) = &config.neighbor_cutoff_delta_hyperfine_zz{
    if !(delta_hf >= *cutoff) {return Ok(false);}
  }
  if let Some(cutoff) = &config.neighbor_cutoff_coupling_xx_yy{
    if !(b >= *cutoff) {return Ok(false);}
  }
  if let Some(cutoff) = &config.neighbor_cutoff_point_dipole_perpendicular{
    let structure_index0 = structure.get_bath_index_of_nth_active(idx0)?;
    let structure_index1 = structure.get_bath_index_of_nth_active(idx1)?;

    let r0 = &structure.bath_particles[structure_index0].coordinates;
    let r1 = &structure.bath_particles[structure_index1].coordinates;

    let delta_r = (r1 - r0).norm();

    let gamma_0 = structure.bath_particles[structure_index0].isotope
      .gyromagnetic_ratio();
    let gamma_1 = structure.bath_particles[structure_index1].isotope
      .gyromagnetic_ratio();

    let b_perp = get_perpendicular_dipole_dipole_frequency(
        gamma_0, gamma_1, delta_r);
    if !(b_perp >= *cutoff) {return Ok(false);}
  }

  if let Some(cutoff) = &config.neighbor_cutoff_3_spin_hahn_mod_depth{
    let k = appa_hahn_modulation_depth(delta_hf,b);
    if !(k >= *cutoff) {return Ok(false);}
  }
  if let Some(cutoff) = &config.neighbor_cutoff_3_spin_hahn_taylor_4{
    let kom4 = appa_hahn_fourth_order_coefficient(delta_hf,b);
    if !(kom4 >= *cutoff) {return Ok(false);}
  }

  if let Some(cutoff) = &config.neighbor_cutoff_distance{
    let structure_index0 = structure.get_bath_index_of_nth_active(idx0)?;
    let structure_index1 = structure.get_bath_index_of_nth_active(idx1)?;

    let r0 = &structure.bath_particles[structure_index0].coordinates;
    let r1 = &structure.bath_particles[structure_index1].coordinates;

    let delta_r = (r1 - r0).norm();

    if !(delta_r <= *cutoff) { return Ok(false); } 
  }

  Ok(true)
}
//------------------------------------------------------------------------------
fn connect_exchange_groups(
    adjacency_list: &mut AdjacencyList, structure: &Structure)
  -> Result<(),CluEError>
{
  let Some(manager) = &structure.exchange_groups else{
    return Ok(());
  };

  'ex_grp: for exchange_group in manager.exchange_groups.iter(){

    for idx in (*exchange_group).indices(){
      if !structure.bath_particles[idx].active{ continue 'ex_grp;}
    } 

    let indices = (*exchange_group).indices().iter()
        .filter_map(|idx| structure.bath_indices_to_active_indices[*idx])
        .collect::<Vec::<usize>>();

    for &idx0 in indices.iter(){
      for &idx1 in indices.iter(){
        if idx1 <= idx0{ continue; }

        adjacency_list.connect(idx0,idx1)
      }
    }
  }

  Ok(())
}  




//------------------------------------------------------------------------------
#[cfg(test)]
mod tests{
  use super::*;
  use crate::io::FromTOMLString;
  use rand_chacha::{rand_core::SeedableRng, ChaCha20Rng};

  //----------------------------------------------------------------------------
  // A NaN cutoff makes every pair fail the check, so the spins are not
  // neighbors. All cutoffs are first set to values that every finite pair
  // passes, so that each check is evaluated.
  #[test]
  fn test_are_spins_neighbors_rejects_nan_cutoffs(){
    let mut config = Config::from_toml_string(r##"
      structure.file = "./assets/TEMPO.pdb"
      central_spin.position = [28,29]
      structure.radius = 73.5676
      conditions.magnetic_field = 1.2
      structure.replicate_unit_cell = false
      pulse_sequence.sequence = "hahn"
      pulse_sequence.tau_increments = [1e-2]
      pulse_sequence.number_timepoints = [101]
    "##).unwrap();
    config.neighbor_cutoff_delta_hyperfine_zz = Some(f64::NEG_INFINITY);
    config.neighbor_cutoff_coupling_xx_yy = Some(f64::NEG_INFINITY);
    config.neighbor_cutoff_point_dipole_perpendicular 
      = Some(f64::NEG_INFINITY);
    config.neighbor_cutoff_3_spin_hahn_mod_depth = Some(f64::NEG_INFINITY);
    config.neighbor_cutoff_3_spin_hahn_taylor_4 = Some(f64::NEG_INFINITY);
    config.neighbor_cutoff_distance = Some(f64::INFINITY);
    config.neighbor_cutoff_delta_zeeman = Some(f64::INFINITY);
    config.neighbor_cutoff_average_zeeman = Some(f64::NEG_INFINITY);

    let mut rng = ChaCha20Rng::seed_from_u64(0);
    let mut structure = Structure::build_structure(&mut rng, &config)
      .unwrap();
    structure.map_nth_active_to_reference_indices();
    let tensors = HamiltonianTensors::generate(&mut rng, &structure, &config)
      .unwrap();

    // Spins 1 and 2 are bath spins (0 is the central spin).
    let (idx0, idx1) = (1, 2);
    assert!(are_spins_neighbors(idx0,idx1,&tensors,&structure,&config)
        .unwrap());

    // Each entry returns a mutable reference to one cutoff of a config.
    type CutoffField = fn(&mut Config) -> &mut Option<f64>;
    let cutoffs: [(&str, CutoffField); 8] = [
      ("delta_zeeman", |c| &mut c.neighbor_cutoff_delta_zeeman),
      ("average_zeeman", |c| &mut c.neighbor_cutoff_average_zeeman),
      ("delta_hyperfine_zz", |c| &mut c.neighbor_cutoff_delta_hyperfine_zz),
      ("coupling_xx_yy", |c| &mut c.neighbor_cutoff_coupling_xx_yy),
      ("point_dipole_perpendicular", 
       |c| &mut c.neighbor_cutoff_point_dipole_perpendicular),
      ("3_spin_hahn_mod_depth", 
       |c| &mut c.neighbor_cutoff_3_spin_hahn_mod_depth),
      ("3_spin_hahn_taylor_4", 
       |c| &mut c.neighbor_cutoff_3_spin_hahn_taylor_4),
      ("distance", |c| &mut c.neighbor_cutoff_distance),
    ];
    for (name, cutoff) in cutoffs.iter(){
      let mut nan_config = config.clone();
      *cutoff(&mut nan_config) = Some(f64::NAN);
      assert!(!are_spins_neighbors(idx0,idx1,&tensors,&structure,
            &nan_config).unwrap(), "NaN {} cutoff", name);
    }
  }
}
