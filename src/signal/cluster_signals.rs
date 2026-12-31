use crate::clue_println;
use crate::config::{
  ClusterMethod,
  Config,
  SAVE_DIR_AUXILIARY_SIGNALS,
  SAVE_DIR_CLUSTER_SIGNALS,
};
use crate::clue_errors::CluEError;
use crate::cluster::{Cluster,
  get_subclusters::build_subclusters,
  cluster_set::ClusterSet,
};
use crate::signal::{Signal, load_batch_signals, write_batch_signals};
use crate::structure::Structure;
use crate::HamiltonianTensors;
use crate::math;
use crate::quantum::{
  cluster_operators::ClusterSpinOperators,
  spin_states::SpinStates,  
};
use crate::cluster_methods::{
  cce::{cce,gcce},
  appa::appa,
  lce::lce,
};

use rayon::prelude::*;
use std::path::Path;

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `BatchFiles` names the directories of the batch files of one cluster
/// correlation expansion: the subdirectory `element_dir` of 
/// `<orientation_dir>/auxiliary_signals` and of 
/// `<orientation_dir>/cluster_signals`, or these directories themselves. 
/// Saved batches are loaded, so the expansions for several matrix elements of 
/// the detection operator need different subdirectories.
#[derive(Debug,Clone,Copy,PartialEq)]
pub struct BatchFiles<'a>{
  pub orientation_dir: &'a str,
  pub element_dir: Option<&'a str>,
}
impl BatchFiles<'_>{
  // This function returns the directory of the batch files of type `name`.
  fn dir(&self, name: &str) -> String{
    match self.element_dir{
      Some(element_dir) => format!("{}/{}/{}", self.orientation_dir, name,
          element_dir),
      None => format!("{}/{}", self.orientation_dir, name),
    }
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// This function calculates the cluster correlation expansion (CCE)
/// approximation of the echo decay.
/// The CCE method is developed  in
/// W. Yang and R.-B. Liu, “Quantum many-body theory of qubit decoherence
/// in a finite-size spin bath baths,” Phys. Rev. B 78, 085315 (2008).
/// and 
/// W. Yang and R.-B. Liu, “Quantum many-body theory of qubit decoherence
/// in a finite-size spin bath. II. Ensemble dynamics,” Phys. Rev. B 79, 115320
/// (2009).
/// The cluster signals and auxiliary signals are saved in `batch_files_opt`,
/// if it is not `None` and `config` asks for them. Saved auxiliary signals 
/// are loaded.
pub fn calculate_cluster_signals(
    cluster_set: &mut ClusterSet, states: &SpinStates,
    spin_ops: &ClusterSpinOperators,
    tensors: &HamiltonianTensors, config: &Config, 
    batch_files_opt: Option<BatchFiles>, structure: &Structure,
    ) -> Result<Vec::<Signal>,CluEError>
{

  
  calculate_auxiliary_signals(cluster_set, states, spin_ops, tensors, config, 
      batch_files_opt, structure)?; 


  let n_tot = config.get_total_number_timesteps();

  let mut order_n_signals = Vec::<Signal>::with_capacity(
      cluster_set.clusters.len()
  );
  let mut signal = Signal::ones(n_tot);

  for cluster_of_size in cluster_set.clusters.iter(){
    for cluster in cluster_of_size.iter(){
      match &cluster.signal{
        Ok(Some(aux_sig)) => signal = &signal * aux_sig,
        Ok(None) => (),
        Err(err) => {
          return Err(err.clone());
        }
      }
    }
    order_n_signals.push(signal.clone());
  }

  Ok(order_n_signals)
}
//------------------------------------------------------------------------------
// For each cluster in cluster_set this function replaces cluster.signal
// with that cluster's auxiliary signal.
fn calculate_auxiliary_signals(
    cluster_set: &mut ClusterSet, states: &SpinStates,
    spin_ops: &ClusterSpinOperators, tensors: &HamiltonianTensors, 
    config: &Config, 
    batch_files_opt: Option<BatchFiles>, structure: &Structure,
    ) 
  -> Result<(),CluEError>
{

  let Some(run_in_parallel) = config.run_in_parallel else{
    return Err(CluEError::NoRunInParallel);
  };

  let Some(method) = &config.cluster_method else{
    return Err(CluEError::NoClusterMethod);
  }; 
  let clusters = &mut cluster_set.clusters;
  let cluster_indices = &cluster_set.cluster_indices;

  let Some(batch_size) = config.cluster_batch_size else{
    return Err(CluEError::NoClusterBatchSize);
  };
  if batch_size == 0{
    return Err(CluEError::ZeroClusterBatchSize);
  }

  let n_tot = config.get_total_number_timesteps();

  // Loop over cluster sizes.
  for cluster_size in 0..clusters.len(){

    // Split the cluster into batches.
    let n_clusters = clusters[cluster_size].len();

    let n_batches 
      = math::ceil( (n_clusters as f64)/(batch_size as f64)) as usize;

    // Loop over batches
    for ibatch in 0..n_batches{
      let idx = ibatch*batch_size;

      // Check for saved data.
      if let Some(batch_files) = &batch_files_opt{
        if config.write_auxiliary_signals == Some(true){
          let load_dir = batch_files.dir(SAVE_DIR_AUXILIARY_SIGNALS);
          let aux_filename = format!("{}/cluster_size_{}_batch_{}.csv",
              load_dir, cluster_size,ibatch);

          // The record of the output directory (clue_manifest.toml)
          // guarantees that saved batches belong to this run (same
          // config, seed, and batch size). A file that does not match the
          // batch, for example one left incomplete by an older version,
          // is recomputed and overwritten.
          // A loaded batch skips the cluster signals, so with 
          // output.cluster_signals a batch is loaded only if its cluster 
          // signals are saved too.
          let cluster_signals_missing 
            = config.write_cluster_signals == Some(true)
            && !Path::new(&format!("{}/cluster_size_{}_batch_{}.csv",
                  batch_files.dir(SAVE_DIR_CLUSTER_SIGNALS), cluster_size, 
                  ibatch))
            .exists();
          if !cluster_signals_missing && Path::new(&aux_filename).exists(){
             match load_batch_signals(&mut clusters[cluster_size],
                 idx,batch_size,n_tot,&aux_filename)
             {
               Ok(()) => continue,
               Err(err @ CluEError::WrongNumberOfBatchSignals(..))
               | Err(err @ CluEError::WrongBatchSignalLength(..))
               | Err(err @ CluEError::CannotParseSignalEntry(..))
               | Err(err @ CluEError::CannotReadFile(..)) => {
                 clue_println!("Recomputing batch {} of the clusters of size {}: \
{}.", ibatch, cluster_size, err);
               },
               Err(err) => return Err(err),
             }
          }
        }
      }

      // Calculate cluster signals for batch.
      if run_in_parallel{
          clusters[cluster_size].par_iter_mut().skip(idx).take(batch_size)
            .for_each(|cluster| 
              cluster.signal = evaluate_cluster(cluster.vertices(),
                states,spin_ops,tensors,config,method)
          );
      }else{
          clusters[cluster_size].iter_mut().skip(idx).take(batch_size)
            .for_each(|cluster| 
              cluster.signal = evaluate_cluster(cluster.vertices(),
                states,spin_ops,tensors,config,method)
          );
      }
      //

      // Decide if the cluster signals should be saved.
      if let Some(batch_files) = &batch_files_opt{
        if config.write_cluster_signals == Some(true){
          let save_dir = batch_files.dir(SAVE_DIR_CLUSTER_SIGNALS);
          match std::fs::create_dir_all(save_dir.clone()){
            Ok(_) => (),
            Err(err) => return Err(CluEError::CannotCreateDir(save_dir,
                  err.to_string())),
          }
          let aux_filename = format!("{}/cluster_size_{}_batch_{}.csv",
              save_dir, cluster_size,ibatch);

          write_batch_signals(&clusters[cluster_size], n_tot, idx, batch_size,
              &aux_filename, structure)?; 
        }
      }

      // Loop over cluster in this batch and calculate the auxiliary signals
      // from the cluster signals.
      // The empty cluster has no subclusters: its auxiliary signal is its
      // cluster signal (for CCE all ones, times the phase of the rotating
      // frame in an FID; for gCCE the bare central-spin signal), so it is 
      // skipped here but still saved below.
      let cluster_range = if cluster_size == 0 { 0..0 } else { 0..n_clusters };
      for iclu in cluster_range.skip(idx).take(batch_size){
        let mut cluster = clusters[cluster_size][iclu].clone();
        let cluster_num_spins = cluster.vertices().len();

        // Find subclusters.
        let subclusters = build_subclusters(cluster.vertices());

        // Unpack signal.
        let aux_signal: &mut Signal = match &mut cluster.signal{
          Ok(Some(sig)) => sig,
          Ok(None) => return Err(
              CluEError::ClusterHasNoSignal(cluster.to_string())),
          Err(err) => return Err(err.clone()),
        };
       
        if let Ok(Some(zero_cluster_signal)) = &clusters[0][0].signal{
           *aux_signal = &(*aux_signal)/zero_cluster_signal;
        } 

        // Loop over subclusters.
        for subcluster_vertices in subclusters.iter(){
          if subcluster_vertices.is_empty(){ continue; }

          let subcluster_num_spins = subcluster_vertices.len();

          // error check
          if subcluster_num_spins >= cluster_num_spins{
            let subcluster = Cluster::from(subcluster_vertices.clone());
            return Err(CluEError::NotAProperSubset(
                  subcluster.to_string(),cluster.to_string()));
          }


          let start_idx = 0;
          let end_idx = std::cmp::min(subcluster_num_spins-1,cluster_size-1);
          /*
          let (start_idx,end_idx) = match config.unit_of_clustering{
            Some(UnitOfClustering::Spin) 
                => (subcluster_num_spins-1,subcluster_num_spins-1),
            Some(UnitOfClustering::Set) 
              => (0,std::cmp::min(subcluster_num_spins-1,cluster_size-1)),
          };
          */
          

          for subcluster_size_idx in start_idx..=end_idx{
            // Devide out subcluster auxiliary signals.
            if let Some(subcluster_idx) 
                = cluster_indices[subcluster_size_idx+1]
                .get(subcluster_vertices)
            {
              let subcluster = &clusters[subcluster_size_idx+1][*subcluster_idx];
              match &subcluster.signal{
                Ok(Some(subsignal)) =>  {
                  *aux_signal = &(*aux_signal)/subsignal;
                  break;
                },
                Ok(None) => continue,
                Err(err) => return Err(err.clone()),
              }
            }
          }
        
        }
        clusters[cluster_size][iclu] = cluster;
      }


      // Decide if the auxiliary signals should be saved.
      if let Some(batch_files) = &batch_files_opt{
        if config.write_auxiliary_signals == Some(true){
          let save_dir = batch_files.dir(SAVE_DIR_AUXILIARY_SIGNALS);
          match std::fs::create_dir_all(save_dir.clone()){
            Ok(_) => (),
            Err(err) => return Err(CluEError::CannotCreateDir(save_dir,
                  err.to_string())),
          }
          let aux_filename = format!("{}/cluster_size_{}_batch_{}.csv",
              save_dir, cluster_size,ibatch);

          write_batch_signals(&clusters[cluster_size], n_tot, idx, batch_size,
              &aux_filename, structure)?; 
        }
      }

    }
  }

  Ok(())
}
//------------------------------------------------------------------------------
fn evaluate_cluster(
    tensor_indices: &[usize],
    states: &SpinStates,
    spin_ops: &ClusterSpinOperators, 
    tensors: &HamiltonianTensors,
    config: &Config,
    method: &ClusterMethod) -> Result<Option<Signal>,CluEError> 
{
  match method{
    ClusterMethod::CCE => cce(tensor_indices,states,spin_ops,tensors,config),
    ClusterMethod::GCCE => gcce(tensor_indices,states,spin_ops,tensors,config),
    ClusterMethod::APPA => appa(tensor_indices,tensors,config),
    ClusterMethod::LCE => lce(tensor_indices,tensors,config),
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>



//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[cfg(test)]
mod tests{
  use super::*;

  use crate::cluster::adjacency::AdjacencyList;
  use crate::find_clusters;
  use crate::physical_constants::{ONE,PI};
  use crate::quantum::tensors::*;
  use crate::quantum::rotating_frame::cce_fid_phase;
  use crate::cluster_methods::appa;
  use crate::structure::particle::Particle;
  use crate::space_3d::{SymmetricTensor3D,Vector3D};
  use crate::config::pulse_sequence::PulseSequence;

  use rand_chacha::ChaCha20Rng;
  use rand::SeedableRng;

  use num_complex::Complex64;
  use ndarray::{Array1,Array2};
  type CxMat = Array2::<Complex64>;
  //----------------------------------------------------------------------------
  #[test]
  fn test_calculate_cluster_signals(){

    let z0 = 33.0e9;
    let z1 = 80.0e6;
    let a1 = 10.0e6;
    let a2 = -10.0e6;
    let b = 10.0e3;
    let tensors = build_restricted_three_spin_tensors(z0, z1, a1, a2, b);
  
    let mut config = Config::new();
    config.set_defaults().unwrap();

    
    let det_h = (Array1::<f64>::zeros(1) ,CxMat::eye(1));
    let spin_ops = ClusterSpinOperators::new(det_h,&[2],3, &config).unwrap();

    let mut config = Config::new();
    config.cluster_method = Some(ClusterMethod::CCE);
    config.number_timepoints = vec![21];
    let delta_hf = a1 - a2;
    let freq = appa::appa_hahn_frequency(delta_hf,b);
    config.tau_increments = vec![0.05/freq];
    config.pulse_sequence = Some(PulseSequence::CarrPurcell(1));

    config.set_defaults().unwrap();
    config.set_tau_axis().unwrap();
  

    let mut adjacency_list = AdjacencyList::with_capacity(5);
    adjacency_list.connect(1,2);
    adjacency_list.connect(1,3);
    adjacency_list.connect(1,4);
    adjacency_list.connect(2,3);
    adjacency_list.connect(2,4);
    adjacency_list.connect(3,4);

    let mut cluster_set = find_clusters(&adjacency_list, 3).unwrap();

    let bath_particles = Vec::<Particle>::with_capacity(4);
    let connections = AdjacencyList::with_capacity(4);
    let cell_offsets =  vec![Vector3D::zeros()];
    
    let structure = Structure::new( bath_particles, connections, cell_offsets);

    // The analytic pair signal (appa_hahn) is that of the unpolarized bath,
    // ρ = 1/4: ensemble CCE without a temperature.
    config.ensemble_cce = Some(true);
    config.temperature = None;

    let mut rng = ChaCha20Rng::seed_from_u64(5);
    let states = SpinStates::generate(&mut rng, &tensors,&config).unwrap();
    let order_n_signals = calculate_cluster_signals(&mut cluster_set, &states,
        &spin_ops, &tensors, &config, None, &structure).unwrap();

    let spin_indices = vec![1,2];


    let ref_signal_opt = appa::appa_hahn(
        &spin_indices,&tensors,&config).unwrap();
    let Some(ref_signal) = ref_signal_opt else{
      panic!("Could not calculate reference signal.");
    };

    for (ii,v) in order_n_signals[2].data.iter().enumerate(){
      let v0 = ref_signal.data[ii];
      assert!((v-v0*v0).norm() < 1e-12);
      assert!((order_n_signals[0].data[ii]-ONE).norm() < 1e-12);
    }
  }
  //----------------------------------------------------------------------------
  // The CCE FID has the phase φ of the central spin once, for any number of
  // clusters (report_issues.md FD1). Without dipolar couplings, the FID of 
  // the 4 spins is φ·Π_i cos(π a_i t), and the auxiliary signals of the
  // pairs are one. If φ were a factor of only the empty cluster or only the
  // nonempty clusters, the total would have another power of φ.
  #[test]
  fn test_cce_fid_has_the_central_spin_phase_once(){
    let a1 = 10.0e6;
    let a2 = -3.0e6;
    let resonance = 33.0e9;
    let tensors = build_restricted_three_spin_tensors(resonance, 80.0e6, a1, 
        a2, 0.0);

    let mut config = Config::new();
    config.cluster_method = Some(ClusterMethod::CCE);
    config.number_timepoints = vec![41];
    config.tau_increments = vec![1.3e-9];
    config.pulse_sequence = Some(PulseSequence::CarrPurcell(0));
    config.set_defaults().unwrap();
    config.set_tau_axis().unwrap();
    config.ensemble_cce = Some(true);
    config.temperature = None;
    let tau = config.get_tau_axis().unwrap();

    let mut adjacency_list = AdjacencyList::with_capacity(5);
    for (m,n) in [(1,2), (1,3), (1,4), (2,3), (2,4), (3,4)]{
      adjacency_list.connect(m,n);
    }
    let structure = Structure::new(Vec::<Particle>::with_capacity(4), 
        AdjacencyList::with_capacity(4), vec![Vector3D::zeros()]);
    let mut rng = ChaCha20Rng::seed_from_u64(5);
    let states = SpinStates::generate(&mut rng, &tensors,&config).unwrap();

    // On resonance, 7 MHz off resonance, and in the lab frame.
    for frequency in [resonance, resonance - 7.0e6, 0.0]{
      let phase = cce_fid_phase(resonance, frequency, &[0,1], &tau);
      let det_h = (Array1::<f64>::zeros(1) ,CxMat::eye(1));
      let mut spin_ops = ClusterSpinOperators::new(det_h,&[2],3, &config)
        .unwrap();
      spin_ops.set_cce_fid_phase(phase.clone());

      let mut cluster_set = find_clusters(&adjacency_list, 2).unwrap();
      let signals = calculate_cluster_signals(&mut cluster_set, &states,
          &spin_ops, &tensors, &config, None, &structure).unwrap();

      assert_eq!(cluster_set.clusters[2].len(), 6);
      for cluster in cluster_set.clusters[2].iter(){
        let aux = cluster.signal.as_ref().unwrap().as_ref().unwrap();
        assert!(aux.data.iter().all(|v| (v - ONE).norm() < 1e-9));
      }
      for (it, &t) in tau.iter().enumerate(){
        let bath = ((PI*a1*t).cos()*(PI*a2*t).cos()).powi(2);
        assert!((signals[0].data[it] - phase.data[it]).norm() < 1e-12);
        for order in [1,2]{
          assert!((signals[order].data[it] - phase.data[it]*bath).norm() 
              < 1e-9, "{} {} {}", frequency, order, it);
        }
      }
    }
  }
  //----------------------------------------------------------------------------
  // APPA and LCE give signals for the empty cluster, single spins (both
  // one), and pairs; the product of the auxiliary signals is the product of
  // the pair signals. Pairs without a coupling tensor give one.
  #[test]
  fn test_calculate_cluster_signals_pair_methods(){
    let z0 = 33.0e9;
    let z1 = 80.0e6;
    let a1 = 10.0e6;
    let a2 = -10.0e6;
    let b = 10.0e3;
    let tensors = build_restricted_three_spin_tensors(z0, z1, a1, a2, b);

    let mut config = Config::new();
    config.set_defaults().unwrap();
    let det_h = (Array1::<f64>::zeros(1) ,CxMat::eye(1));
    let spin_ops = ClusterSpinOperators::new(det_h,&[2],3, &config).unwrap();

    let mut adjacency_list = AdjacencyList::with_capacity(5);
    for (m,n) in [(1,2), (1,3), (1,4), (2,3), (2,4), (3,4)]{
      adjacency_list.connect(m,n);
    }

    let structure = Structure::new(Vec::<Particle>::with_capacity(4), 
        AdjacencyList::with_capacity(4), vec![Vector3D::zeros()]);

    for method in [ClusterMethod::APPA, ClusterMethod::LCE]{
      let mut config = Config::new();
      config.cluster_method = Some(method.clone());
      config.number_timepoints = vec![21];
      let freq = appa::appa_hahn_frequency(a1 - a2,b);
      config.tau_increments = vec![0.05/freq];
      config.pulse_sequence = Some(PulseSequence::CarrPurcell(1));
      config.set_defaults().unwrap();
      config.set_tau_axis().unwrap();
      config.ensemble_cce = Some(true);
      config.temperature = None;

      let mut rng = ChaCha20Rng::seed_from_u64(5);
      let states = SpinStates::generate(&mut rng, &tensors,&config).unwrap();

      // Pairs (1,2) and (3,4) are coupled; the other pairs have no
      // dipole-dipole tensor.
      let mut cluster_set = find_clusters(&adjacency_list, 2).unwrap();
      let order_n_signals = calculate_cluster_signals(&mut cluster_set, 
          &states, &spin_ops, &tensors, &config, None, &structure).unwrap();
      assert_eq!(order_n_signals.len(), 3);

      let ref_signal = evaluate_cluster(&[1,2], &states, &spin_ops, &tensors,
          &config, &method).unwrap().unwrap();
      assert_eq!(ref_signal.len(), 21);
      // The pair signal is modulated (depth ≈ (2b/ΔA)^2 = 1e-6), so the
      // test is not trivial.
      let max_dev = ref_signal.data.iter().map(|v| (v - ONE).norm())
        .fold(0.0, f64::max);
      assert!(max_dev > 1e-7, "{:?}: {}", method, max_dev);

      for (ii,v0) in ref_signal.data.iter().enumerate(){
        assert!((order_n_signals[0].data[ii]-ONE).norm() < 1e-12);
        assert!((order_n_signals[1].data[ii]-ONE).norm() < 1e-12);
        assert!((order_n_signals[2].data[ii]-v0*v0).norm() < 1e-12);
      }

      // Clusters of three spins are not supported.
      let mut cluster_set = find_clusters(&adjacency_list, 3).unwrap();
      match calculate_cluster_signals(&mut cluster_set, &states, &spin_ops,
          &tensors, &config, None, &structure)
      {
        Err(CluEError::WrongClusterSizeForAnalyticCCE(name, 3)) 
          => assert_eq!(name, format!("{:?}", method).to_lowercase()),
        other => panic!("{:?}: expected a size-3 error, got {:?}", method,
            other.map(|signals| signals.len())),
      }
    }
  }
  //----------------------------------------------------------------------------
  // The LCE exponent is evaluated in a form that is continuous at ΔA = 0:
  // it agrees with the documented formula -(2b/ΔA)^2 sin^4(2π ΔA 2τ/8) 
  // for ΔA ≠ 0, and gives one (the limit) for ΔA = 0 and for a ΔA so 
  // small that 1/ΔA overflows. APPA also gives one for ΔA = 0.
  #[test]
  fn test_lce_hyperfine_difference_limit(){
    let z0 = 33.0e9;
    let z1 = 80.0e6;
    let a1 = 10.0e6;
    let a2 = -10.0e6;
    let b = 1.0e6;
    let mut config = Config::new();
    config.number_timepoints = vec![41];
    config.tau_increments = vec![0.05*8.0/(a1 - a2)];
    config.pulse_sequence = Some(PulseSequence::CarrPurcell(1));
    config.set_defaults().unwrap();
    config.set_tau_axis().unwrap();
    let tau_axis = config.get_tau_axis_as_ref().unwrap().clone();

    // ΔA ≠ 0: the documented formula, written out here.
    let tensors = build_restricted_three_spin_tensors(z0, z1, a1, a2, b);
    let signal = lce(&[1,2], &tensors, &config).unwrap().unwrap();
    assert_eq!(signal.len(), tau_axis.len());
    let delta_hf = a1 - a2;
    let k = (2.0*b/delta_hf).powi(2);
    let omega = 2.0*PI*delta_hf/8.0;
    let mut max_dev = 0.0f64;
    for (v, t) in signal.data.iter().zip(tau_axis.iter()){
      let expected = (-k*(omega*2.0*t).sin().powi(4)).exp();
      assert!((v - Complex64::new(expected, 0.0)).norm() < 1e-14,
          "{}: {} vs {}", t, v, expected);
      max_dev = max_dev.max(1.0 - expected);
    }
    // k = 0.01, so the comparison is not trivial.
    assert!(max_dev > 5e-3, "{}", max_dev);

    // ΔA = 0, and ΔA = 1e-310 Hz (1/ΔA = ∞): the limit, one.
    for (a, a_other) in [(a1, a1), (1e-310, 0.0)]{
      let tensors = build_restricted_three_spin_tensors(z0, z1, a, a_other, 
          b);
      let signal = lce(&[1,2], &tensors, &config).unwrap().unwrap();
      assert_eq!(signal.len(), tau_axis.len());
      for v in signal.data.iter(){
        assert!((v-ONE).norm() < 1e-12, "{}, {}: {}", a, a_other, v);
      }
    }

    // ΔA → 0: continuous approach to one. At ΔA = 1 Hz (with b = 1 MHz,
    // 2τ ≤ 2 μs) the exponent is ≈ (2b·c·2τ)^2·(c·ΔA·2τ)^2 ≤ 1e-11.
    let tensors = build_restricted_three_spin_tensors(z0, z1, a1, a1 - 1.0, 
        b);
    let signal = lce(&[1,2], &tensors, &config).unwrap().unwrap();
    for v in signal.data.iter(){
      assert!(v.re.is_finite() && (v-ONE).norm() < 1e-10, "{}", v);
    }

    // For ΔA = 0, the APPA modulation depth is zero.
    let tensors = build_restricted_three_spin_tensors(z0, z1, a1, a1, b);
    let signal = appa::appa_hahn(&[1,2], &tensors, &config).unwrap().unwrap();
    for v in signal.data.iter(){
      assert!((v-ONE).norm() < 1e-12);
    }
  }
  //----------------------------------------------------------------------------
  // APPA and LCE reject pairs that are not two spin-1/2 spins, or whose
  // nuclear Zeeman vectors differ; rounding-level differences are accepted.
  #[test]
  fn test_analytic_pair_methods_reject_unsupported_pairs(){
    let z1 = 80.0e6;
    let mut config = Config::new();
    config.number_timepoints = vec![11];
    config.tau_increments = vec![1e-7];
    config.pulse_sequence = Some(PulseSequence::CarrPurcell(1));
    config.set_defaults().unwrap();
    config.set_tau_axis().unwrap();

    type PairFn = fn(&[usize], &HamiltonianTensors, &Config) 
      -> Result<Option<Signal>,CluEError>;
    let methods: [(&str, PairFn); 2] = [("appa", appa::appa), ("lce", lce)];
    for (name, method) in methods{
      let mut config = config.clone();
      config.cluster_method = Some(ClusterMethod::from(name).unwrap());

      let base = build_restricted_three_spin_tensors(33.0e9, z1, 10.0e6, 
          -10.0e6, 10.0e3);
      assert!(method(&[1,2], &base, &config).is_ok());

      // A spin-1 bath spin.
      let mut tensors = base.clone();
      tensors.spin_multiplicities[2] = 3;
      assert_eq!(method(&[1,2], &tensors, &config), 
          Err(CluEError::AnalyticCCEPairNotSpinHalf(name.to_string(), 
              1, 2, 2, 3)));
      // Single spins are still one.
      let signal = method(&[2], &tensors, &config).unwrap().unwrap();
      assert!(signal.data.iter().all(|v| (v-ONE).norm() < 1e-15));

      // A Zeeman mismatch of 1e-9 relative (0.08 Hz), and one at rounding
      // level (4e-16 relative), which is accepted.
      let mut tensors = base.clone();
      tensors.spin1_tensors.set(2, Vector3D::from([0.0, 0.0, 
            z1*(1.0 + 1e-9)]));
      match method(&[1,2], &tensors, &config){
        Err(CluEError::AnalyticCCEPairZeemanMismatch(n, 1, 2, d)) => {
          assert_eq!(n, name);
          assert!((d - z1*1e-9).abs() < 1e-3*z1*1e-9, "{}", d);
        },
        other => panic!("{}: expected a Zeeman mismatch, got {:?}", name,
            other.map(|s| s.map(|s| s.len()))),
      }
      let mut tensors = base.clone();
      tensors.spin1_tensors.set(2, Vector3D::from([0.0, 0.0, 
            z1*(1.0 + 4e-16)]));
      assert!(method(&[1,2], &tensors, &config).is_ok());
    }
  }
  //----------------------------------------------------------------------------
  fn build_restricted_three_spin_tensors(z0: f64, z1: f64, a1: f64, a2: f64, 
      b: f64) -> HamiltonianTensors{
    let spin_multiplicities = vec![2,2,2,2,2];

    let mut spin1_tensors = Spin1Tensors::new(5);
    let zeeman0 = Vector3D::from([0.0, 0.0, z0]);
    let zeeman1 = Vector3D::from([0.0, 0.0, z1]);
    spin1_tensors.set(0,zeeman0);
    spin1_tensors.set(1,zeeman1.clone());
    spin1_tensors.set(2,zeeman1.clone());
    spin1_tensors.set(3,zeeman1.clone());
    spin1_tensors.set(4,zeeman1);

    let mut spin2_tensors = Spin2Tensors::new(5);
    let hf1 = SymmetricTensor3D::from([ 0.0, 0.0, 0.0,
                                             0.0, 0.0,
                                                    a1]);
    let hf2 = SymmetricTensor3D::from([ 0.0, 0.0, 0.0,
                                             0.0, 0.0,
                                                   a2]);

    let dip = SymmetricTensor3D::from([ -b/2.0,    0.0, 0.0,
                                                -b/2.0, 0.0,
                                                         b]);

    spin2_tensors.set(0,1,hf1.clone());
    spin2_tensors.set(0,2,hf2.clone());
    spin2_tensors.set(1,2,dip.clone());

    spin2_tensors.set(0,3,hf1);
    spin2_tensors.set(0,4,hf2);
    spin2_tensors.set(3,4,dip);

    let ge = -1.7609e11;
    HamiltonianTensors{
      spin_multiplicities,
      // No bath gamma matrices: every bath Zeeman vector is fixed.
      bath_gamma_matrices: vec![None; spin1_tensors.len()],
      spin1_tensors,
      spin2_tensors,
      central_spin_gamma_matrix: SymmetricTensor3D::from([ge, 0.0, 0.0,
                                                           ge, 0.0,
                                                                ge]),
      magnetic_field: Vector3D::from([0.0,0.0,1.2]),
      mean_field_couplings: None,
      spin_spherical_tensors: SpinSphericalTensors::new(),
      max_spherical_tensor_rank: 0,
      }
  }  
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
