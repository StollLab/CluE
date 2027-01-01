
use crate::clue_println;
use crate::build_adjacency_list;
use crate::find_clusters;
use crate::config::{
  Config,
  ClusterMethod,
  OrientationAveraging,
  ClusterSource,
  LocalClusteringSetting,
  StructureInput,
  SAVE_FILE_BATH, 
  SAVE_FILE_BATH_SPINS_PDB,
  SAVE_FILE_CLUSTERS, 
  SAVE_FILE_CENTRAL_SPIN_COOR,
  SAVE_FILE_ROTORS,
  SAVE_FILE_METHYL_PARTITIONS,
  SAVE_DIR_DETECT_PREFIX,
  SAVE_DIR_ELEMENT_PREFIX,
  SAVE_DIR_ORIENTATION_PREFIX,
  SAVE_DIR_PATHWAY_PREFIX,
  SAVE_FILE_ORIENTATIONS,
  SAVE_FILE_PRIMARY_CELL_PDB,
  SAVE_FILE_SANS_SPIN_SIGNALS,
  SAVE_FILE_TENSORS,
};
use crate::CluEError;
use crate::config::pulse_sequence::PulseSequence;
use crate::cluster_methods::cce::gcce;
use crate::cluster::methyl_clusters::partition_cluster_set_by_exchange_groups;
use crate::cluster::{
  Cluster,
  cluster_set::ClusterSet, 
  find_local_clusters::find_local_cluster_set,
  read_clusters::read_cluster_file,
};
use crate::cluster::partition::{
  expand_block_clusters,
  get_partition_table,
  PartitioningMethod,
  partition_system,
};
use crate::HamiltonianTensors;
use crate::integration_grid::IntegrationGrid;
use crate::physical_constants::{ANGSTROM,ONE,PI};
use crate::signal::{
  Signal,
  TauAxes,
  load_csv_to_vec_signals,
  write_vec_signals,
  cluster_signals::{BatchFiles,calculate_cluster_signals},
  decoherence_time::report_decoherence_time,
  element_warnings::{ElementProblem,ElementWarning},
  zero_delay::{
    ZeroDelay,
    calculate_zero_delay_amplitude,
    load_zero_delay,
    write_zero_delay,
  },
};
use crate::output_manifest::{
  OutputState,
  SIGNAL_FILE,
  ZERO_DELAY_FILE,
  draw_seeds,
  instance_seeds,
  orientation_outputs,
  structure_seed,
};
use crate::Structure;
use crate::quantum::{
  general_spin_hamiltonian::build_central_spin_hamiltonian,
  rotating_frame::{
    cce_fid_phase,
    cce_pathway_phase,
    mean_resonance_frequency,
    resonance_frequency,
  },
  cluster_operators::{ClusterSpinOperators,DetectionElement},
  coherence_pathways::{
    CoherencePathway,
    ElementTransfers,
    PathwaySearch,
    calculate_signal_zero_delay,
    zero_delay_of_pathways,
  },
  spin_states::SpinStates,
};
use crate::math;
use crate::space_3d::UnitSpherePoint;

use num_complex::Complex64;
use ndarray::{Array1,Array2};
use std::collections::BTreeMap;
type CxMat = Array2::<Complex64>;
use rand_chacha::{rand_core::SeedableRng, ChaCha20Rng};
use rayon::prelude::*;

// The bare signal of a matrix element is very small if it is below this
// fraction of its scale (`split_elements_without_bare_signal()`). It is a 
// choice: for an electron with three protons, the expansion diverged at 1e-7, 
// and was still good at 1e-5 (plan_norm.md, step 5_audit, C2).
const SMALL_BARE_SIGNAL: f64 = 1e-3;
// A run warns if a custom sequence has more coherence transfer pathways than this
// (plan_norm.md, step 6). Three π/2 pulses give 8, and four 32, for S = 1/2 and
// "S+".
const MANY_PATHWAYS: u128 = 32;
// The largest length of the name of a directory in common file systems.
const MAX_NAME_LENGTH: usize = 255;
// The polarization of a bath spin is small compared with that of the central
// spin if the ratio of their Zeeman frequencies is not above this value
// (`polarized_bath_warning()`). It is a choice, not a derived limit: the ratio
// is 0.0015 for a proton and an electron.
const SMALL_POLARIZATION_RATIO: f64 = 0.01;

//------------------------------------------------------------------------------
/// This function calculates the signal of each input structure, averaged 
/// over `number_runs` instances of building the system, and returns the
/// average over the structures, weighted by their weights, and the 
/// zero-delay amplitude (`signal::zero_delay`), averaged in the same way.
/// Every random draw derives from the main seed `run.rng_seed`: each 
/// structure has a seed (`output_manifest::structure_seed()`), each 
/// instance a seed drawn from the structure seed, and each orientation a 
/// seed drawn from the instance generator after the structure, the 
/// coupling tensors, and the orientation grid are built.
/// `output` records the progress; complete instances and orientations
/// whose files are present are loaded instead of computed.
/// `tau_axes` are the time columns of the run (`TauAxes::from_config()`):
/// they are written into every signal file, and a saved signal file is 
/// loaded only if its time columns equal them.
pub fn calculate_signals(config: &Config, output: &mut OutputState,
    tau_axes: &TauAxes) 
  -> Result<(Vec::<Signal>,ZeroDelay),CluEError>
{
  let Some(max_cluster_size) = config.max_cluster_size else {
    return Err(CluEError::NoMaxClusterSize);
  };
  let Some(number_runs) = config.number_runs else {
    return Err(CluEError::NoNumberSystemInstances);
  }; 
  let Some(main_seed) = config.rng_seed else{
    return Err(CluEError::NoRngSeed);
  };

  let n_tot = config.get_total_number_timesteps();

  let structures = config.structure_inputs()?;
  let total_weight = structures.iter().map(|s| s.weight).sum::<f64>();

  let mut signals = (0..=max_cluster_size).map(|_ii| Signal::zeros(n_tot))
    .collect::<Vec::<Signal>>();
  let mut zero_delay = ZeroDelay::zero();

  for (i_structure, structure_input) in structures.iter().enumerate(){

    let seed = structure_seed(main_seed, structure_input.content_hash);
    let new_seeds = instance_seeds(seed, number_runs);
    let s_idx = output.begin_structure(structure_input, seed, &new_seeds)?;

    // A single-structure run prints no structure line.
    if structures.len() > 1{
      let n_identical = structure_input.sources.len() - 1;
      let identical = match n_identical{
        0 => String::new(),
        1 => " and 1 file with identical contents".to_string(),
        n => format!(" and {} files with identical contents", n),
      };
      clue_println!("\nStructure {}/{}: {}{} ({}).", i_structure + 1, 
          structures.len(), structure_input.file, identical,
          output.manifest().structures[s_idx].id);
    }

    let mut structure_signals = (0..=max_cluster_size)
      .map(|_ii| Signal::zeros(n_tot))
      .collect::<Vec::<Signal>>();
    let mut structure_zero_delay = ZeroDelay::zero();

    for (ii,&seed) in new_seeds.iter().enumerate(){

      clue_println!("\nSystem instance: {}/{}.", ii+1, number_runs);

      let saved_signals = if output.instance_is_complete(s_idx, ii){
        output.instance_dir(s_idx, ii).and_then(|dir| 
            load_saved_signals(&format!("{}/{}", dir, SIGNAL_FILE),
              max_cluster_size, n_tot, tau_axes)
            .zip(load_zero_delay(&format!("{}/{}", dir, ZERO_DELAY_FILE))))
      }else{
        None
      };

      let (inst_signals, inst_zero_delay) = match saved_signals{
        Some(saved) => {
          clue_println!("Loaded the saved signal of this instance.");
          saved
        },
        None => calculate_structure_signal(seed, config, structure_input,
            s_idx, ii, output, tau_axes)?,
      };

      report_decoherence_time("Orientation average", 
          &inst_signals[max_cluster_size], &inst_zero_delay, config)?;

      for (order_idx, sig) in inst_signals.iter().enumerate(){
        structure_signals[order_idx] = &structure_signals[order_idx] + sig;
      }
      structure_zero_delay.add_weighted(&inst_zero_delay, 
          1.0/(number_runs as f64));
    }

    // If every instance was loaded, the files of the structure directory
    // that are missing are written from a structure built with the 
    // structure seed. These files do not depend on the seed: the seed 
    // only enters the central-spin tensors, the isotopes, and the voids,
    // which change no atom or bond of the primary cell.
    if !output.structure_files_are_written(s_idx){
      let mut rng = ChaCha20Rng::seed_from_u64(seed);
      let structure = Structure::build_structure_from_file(&mut rng, config,
          &structure_input.file)?;
      write_structure_files(output, s_idx, &structure, config)?;
    }

    for sig in structure_signals.iter_mut(){
      sig.scale_mut(ONE/(number_runs as f64));
    }

    report_decoherence_time("System instance average", 
        &structure_signals[max_cluster_size], &structure_zero_delay, config)?;

    if let Some(structure_dir) = output.structure_dir(s_idx){
      write_signals(tau_axes, &structure_signals, 
          &format!("{}/{}", structure_dir, SIGNAL_FILE))?;
      write_zero_delay(&structure_zero_delay,
          &format!("{}/{}", structure_dir, ZERO_DELAY_FILE))?;
    }

    // With one structure, the weight is 1, and the scaling is exact.
    let weight = Complex64{re: structure_input.weight/total_weight, im: 0.0};
    for (order_idx, sig) in structure_signals.iter().enumerate(){
      signals[order_idx] = &signals[order_idx] + &sig.scale(weight);
    }
    zero_delay.add_weighted(&structure_zero_delay, weight.re);
  }

  output.write_structures_index(&structures)?;

  Ok((signals, zero_delay))
}
//------------------------------------------------------------------------------
// This function loads saved signals of orders 0, ..., `max_cluster_size` 
// from `filename`. It returns `None`, with a message, if the file cannot be
// read, does not have that many signals with `n_tot` time points each, or
// does not have the time columns `tau_axes` of the run; the signals are 
// then computed again.
fn load_saved_signals(filename: &str, max_cluster_size: usize, n_tot: usize,
    tau_axes: &TauAxes)
  -> Option<Vec::<Signal>>
{
  match load_csv_to_vec_signals(filename){
    Ok((read_axes, mut signals)) => {
      if signals.len() <= max_cluster_size 
        || signals.iter().any(|s| s.len() != n_tot)
      {
        clue_println!("\"{}\" does not have {} signals of {} time points; \
it is computed again.", filename, max_cluster_size + 1, n_tot);
        None
      }else if read_axes.as_ref() != Some(tau_axes){
        clue_println!("\"{}\" does not have the time columns of this run; \
it is computed again.", filename);
        None
      }else{
        signals.truncate(max_cluster_size + 1);
        Some(signals)
      }
    },
    Err(err) => {
      clue_println!("{}; it is computed again.", err);
      None
    },
  }
}
//------------------------------------------------------------------------------
// This function writes the time columns and the signals of orders 
// 0, 1, ..., to `filename`.
fn write_signals(tau_axes: &TauAxes, signals: &[Signal], filename: &str) 
  -> Result<(),CluEError>
{
  let headers = (0..signals.len())
    .map(|ii| format!("signal_{}",ii))
    .collect::<Vec::<String>>();
  write_vec_signals(tau_axes, signals, headers, filename)
}
//------------------------------------------------------------------------------
// This function builds instance `k` (from 0) of structure `structure_input`
// (record `s_idx` of `output`) from the instance seed `seed`, and 
// calculates the signal and the zero-delay amplitude, averaged over the 
// orientations.
// Orientations that `output` records as complete are loaded.
// The orientation loop is indexed: `iori` is also the index into
// `integration_grid` and the orientation record of `output`.
#[allow(clippy::needless_range_loop)]
fn calculate_structure_signal(seed: u64, config: &Config, 
    structure_input: &StructureInput, s_idx: usize, k: usize,
    output: &mut OutputState, tau_axes: &TauAxes) 
  -> Result<(Vec::<Signal>,ZeroDelay),CluEError>
{
  let mut rng = ChaCha20Rng::seed_from_u64(seed);
  output.begin_instance(s_idx, k)?;

  // Determine maximum cluster size.
  let Some(max_cluster_size) = config.max_cluster_size else{
    return Err(CluEError::NoMaxClusterSize);
  };

  
  // Initialize output.
  let mut order_n_signals = {
    // Get number of data points per trace.
    let n_tot = config.get_total_number_timesteps();

    (0..=max_cluster_size).map(|_| Signal::zeros(n_tot))
    .collect::<Vec::<Signal>>()
  };
  let mut zero_delay = ZeroDelay::zero();


  // Build input structure.
  let structure = Structure::build_structure_from_file(&mut rng, config,
      &structure_input.file)?;

  // The first computed instance of a structure writes the files of the 
  // structure directory.
  if !output.structure_files_are_written(s_idx){
    write_structure_files(output, s_idx, &structure, config)?;
  }

  // Generate coupling tensors.
  let tensors = HamiltonianTensors::generate(&mut rng, &structure, config)?;
  if let Some(warning) = polarized_bath_warning(&tensors, config){
    output.warn_once(warning);
  }


  // Determine if/where to save results.
  let save_dir_opt = output.instance_dir(s_idx, k);
  if let Some(save_dir) = &save_dir_opt{
    write_instance_info(save_dir, &structure, config)?;
  }

  optionally_save_tensors(&save_dir_opt,&tensors,&structure,config)?;


  let n_electron = if config.cluster_method == Some(ClusterMethod::GCCE){
    1
  }else{
    0
  };

  // The bath spin operators are built once. For gCCE, the central-spin
  // operators built here (from the unrotated tensors) are replaced at
  // every computed orientation in calculate_signal_at_orientation().
  let mut spin_ops = {

    let spin_multiplicity_set =
        math::unique(tensors.spin_multiplicities.clone());

   let max_spins_per_cluster_unit = match config.partitioning{
     Some(PartitioningMethod::Particles) => 1,
     Some(PartitioningMethod::ExchangeGroupsAndParticles) => 3,
     Some(PartitioningMethod::KMeans(kmeans_size)) => kmeans_size,
     Some(PartitioningMethod::RestrictedKMeans(kmeans_size)) => kmeans_size,
     None => return Err(CluEError::NoPartitioningMethod),
   };


   let potential_max_order = n_electron 
       + max_cluster_size*max_spins_per_cluster_unit;
   
   let max_spins = match config.max_spins{
     Some(s) => s + n_electron,
     None => potential_max_order,
   };

   let det_hamiltonian = if config.cluster_method == Some(ClusterMethod::GCCE){
     build_central_spin_hamiltonian(&tensors)?
   }else{
     (Array1::<f64>::zeros(1) ,CxMat::eye(1))
   };

   ClusterSpinOperators::new(det_hamiltonian,&spin_multiplicity_set,
     max_spins,config)?
  };


  // Determin orientation averaging method.
  let integration_grid = match &config.orientation_grid{
    Some(OrientationAveraging::Grid(grid)) => grid.clone(),
    Some(OrientationAveraging::Lebedev(n_ori)) 
      => IntegrationGrid::lebedev(*n_ori)?.remove_3d_hemisphere(),
    Some(OrientationAveraging::Random(n_ori)) 
      => IntegrationGrid::random_unit_sphere(*n_ori,&mut rng),
    None => IntegrationGrid::z_3d(),
  };

  if config.write_orientation_grid == Some(true){
    // The instance directory exists (write_instance_info()).
    if let Some(save_dir) = &save_dir_opt{
      
      let ori_file = format!("{}/{}.xyzw",save_dir,SAVE_FILE_ORIENTATIONS);

      integration_grid.to_csv(&ori_file)?;

      let ori_file = format!("{}/{}_polar.csv",save_dir,SAVE_FILE_ORIENTATIONS);

      integration_grid.to_polar_csv(&ori_file)?;
    }
  }

  // One seed per orientation, so that each orientation can be computed,
  // and resumed, on its own.
  let orientation_seeds = draw_seeds(&mut rng, integration_grid.len());
  output.set_orientation_seeds(s_idx, k, &orientation_seeds)?;

  let rotating_frame_frequency = get_rotating_frame_frequency(&tensors,
      &integration_grid, config, output)?;

  let n_tot = config.get_total_number_timesteps();

  // Loop over orientations.
  for iori in 0..integration_grid.len(){
    
    let rot_dir = UnitSpherePoint::from(integration_grid.xyz(iori)?);

    let (ori_name, ori_path_opt) 
      = get_orientation_save_dir(&rot_dir,config,&save_dir_opt)?;

    let saved_signals = if output.orientation_is_complete(s_idx, k, iori){
      ori_path_opt.as_ref().and_then(|dir| 
          load_saved_signals(&format!("{}/{}", dir, SIGNAL_FILE),
            max_cluster_size, n_tot, tau_axes))
    }else{
      None
    };
    
    let (mut ori_sigs, ori_zero_delay) = match saved_signals{
      Some(signals) => {
        clue_println!("Loaded the saved signal of this orientation.");
        let ori_zero_delay = load_or_calculate_zero_delay(&ori_path_opt, 
            &rot_dir, &tensors, config)?;
        (signals, ori_zero_delay)
      },
      None => {
        output.begin_orientation(s_idx, k, iori)?;
        let mut ori_rng = ChaCha20Rng::seed_from_u64(orientation_seeds[iori]);
        let (signals, zero_delay, warnings) = calculate_signal_at_orientation(&mut ori_rng, rot_dir,
            &mut spin_ops,tensors.clone(), rotating_frame_frequency, 
            &structure,config, &ori_name, &ori_path_opt, tau_axes, output)?;
        output.add_element_warnings(warnings);
        output.finish_orientation(s_idx, k, iori, &ori_path_opt)?;
        (signals, zero_delay)
      },
    };

    report_decoherence_time("Orientation", &ori_sigs[max_cluster_size], 
        &ori_zero_delay, config)?;

    let weight = Complex64{ re: integration_grid.weight(iori), im: 0.0};

    for size_idx in 0..=max_cluster_size{
      ori_sigs[size_idx].scale_mut(weight);
      order_n_signals[size_idx] 
        = &order_n_signals[size_idx] + &ori_sigs[size_idx];
    }
    zero_delay.add_weighted(&ori_zero_delay, weight.re);

  }


  // Optionally save signals.
  if let Some(save_dir) =  &save_dir_opt{
    write_signals(tau_axes, &order_n_signals, 
        &format!("{}/{}", save_dir, SIGNAL_FILE))?;
    write_zero_delay(&zero_delay, 
        &format!("{}/{}", save_dir, ZERO_DELAY_FILE))?;
  }
  output.finish_instance(s_idx, k)?;

  Ok((order_n_signals, zero_delay))
}
//------------------------------------------------------------------------------
// This function returns a warning if CCE or gCCE drops the unpolarized part of 
// the central spin 
// (`general_spin_hamiltonian::remove_unpolarized_central_spin()`) although 
// its signal is not small. This signal comes from the polarization of the 
// bath and needs two π/2 pulses; relative to the main signal, it is of the 
// order of the ratio of the polarizations, which is that of the Zeeman 
// frequencies for hν << k_B T. The ratio is not small for electrons in the
// bath, or for a nucleus as central spin. Without a temperature, the average
// polarization of the bath is zero.
fn polarized_bath_warning(tensors: &HamiltonianTensors, config: &Config)
  -> Option<String>
{
  let number_half_pi_pulses = config.pulse_sequence.as_ref()?
    .number_half_pi_pulses();
  if !matches!(config.cluster_method, 
      Some(ClusterMethod::CCE) | Some(ClusterMethod::GCCE))
    || config.drop_unpolarized_density_matrix != Some(true)
    || config.temperature.is_none() || number_half_pi_pulses < 2
  {
    return None;
  }
  let frequency = |index: usize| tensors.spin1_tensors.get(index)
    .map_or(0.0, |zeeman| zeeman.norm());
  let bath = (1..tensors.len()).map(frequency).fold(0.0, f64::max);
  if bath <= SMALL_POLARIZATION_RATIO*frequency(0){
    return None;
  }
  Some(format!("the bath has spins whose polarization is not small compared \
with that of the central spin (the ratio of the Zeeman frequencies is up to \
{:.2}), and the pulse sequence has {} \"pi/2\" pulses, which can transfer it \
to the central spin; this part of the signal is left out. Set \
central_spin.drop_unpolarized_density_matrix = false to keep it", 
        bath/frequency(0), number_half_pi_pulses))
}
//------------------------------------------------------------------------------
// This function returns the zero-delay amplitude of an orientation whose 
// signal is loaded from the directory `ori_path_opt`. If the directory has no
// readable zero-delay file, as in outputs written before the file existed, 
// the amplitude is calculated from the unrotated `tensors` and saved. It is
// the same as in the run that saved the signal, which already contains it.
fn load_or_calculate_zero_delay(ori_path_opt: &Option<String>, 
    rot_dir: &UnitSpherePoint, tensors: &HamiltonianTensors, config: &Config)
  -> Result<ZeroDelay,CluEError>
{
  let file_opt = ori_path_opt.as_ref()
    .map(|dir| format!("{}/{}", dir, ZERO_DELAY_FILE));
  if let Some(zero_delay) = file_opt.as_ref().and_then(|f| load_zero_delay(f)){
    return Ok(zero_delay);
  }
  let mut rotated_tensors = tensors.clone();
  rotated_tensors.rotate_pasive(rot_dir)?;
  let zero_delay = calculate_signal_zero_delay(&rotated_tensors, config)?;
  if let Some(file) = &file_opt{
    write_zero_delay(&zero_delay, file)?;
  }
  Ok(zero_delay)
}
//------------------------------------------------------------------------------
// This function returns the frequency (Hz) of the rotating frame, or `None`
// if the signal does not depend on it (an echo sequence, APPA, or LCE).
// It is the frequency in the record of the output, if there is one, or else
// `conditions.rotating_frame_frequency`, or else the mean resonance frequency
// of the central spin over `grid`; it is then recorded. All orientations,
// instances, and structures of an output, resumed runs included, therefore 
// use the frequency of the instance that was computed first.
fn get_rotating_frame_frequency(tensors: &HamiltonianTensors,
    grid: &IntegrationGrid, config: &Config, output: &mut OutputState)
  -> Result<Option<f64>,CluEError>
{
  let Some(pulse_sequence) = &config.pulse_sequence else{
    return Err(CluEError::NoPulseSequence);
  };
  let is_cce_or_gcce = matches!(config.cluster_method, 
      Some(ClusterMethod::CCE) | Some(ClusterMethod::GCCE));
  if !is_cce_or_gcce || !pulse_sequence.uses_rotating_frame(){
    return Ok(None);
  }

  if let Some(frequency) = output.manifest().rotating_frame_frequency{
    return Ok(Some(frequency));
  }

  let (frequency, source) = match config.rotating_frame_frequency{
    Some(frequency) => (frequency, "conditions.rotating_frame_frequency"),
    None => (mean_resonance_frequency(tensors, grid, config)?,
        "the mean resonance frequency of the central spin over the \
orientations"),
  };
  output.set_rotating_frame_frequency(frequency)?;
  clue_println!("Rotating frame frequency: {} MHz ({}).", frequency*1e-6, 
      source);
  Ok(Some(frequency))
}
//------------------------------------------------------------------------------
// This function calculates the signal for the input structure at the input
// orientation, the zero-delay amplitude of the bare central spin, and the 
// warnings about matrix elements of the detection operator.
// `rotating_frame_frequency` is from `get_rotating_frame_frequency()`.
// `save_dir` is the name of the orientation directory, and `save_path_opt`
// its path, if the orientation's files are saved; `tau_axes` are the time
// columns of the saved signal files.
#[allow(clippy::too_many_arguments)]
fn calculate_signal_at_orientation(rng: &mut ChaCha20Rng, 
    rot_dir: UnitSpherePoint,
    spin_ops: &mut ClusterSpinOperators,
    mut tensors: HamiltonianTensors, rotating_frame_frequency: Option<f64>,
    structure: &Structure, config: &Config, save_dir: &str, save_path_opt: &Option<String>,
    tau_axes: &TauAxes, output: &mut OutputState)
  -> Result<(Vec::<Signal>,ZeroDelay,Vec::<ElementWarning>),CluEError>
{

  // Rotate the coupling tensor to the specified orientation.
  tensors.rotate_pasive(&rot_dir)?;

  // The populations of the central spin depend on the orientation. The amplitude 
  // is that of the whole pulse sequence until pathways are selected.
  let mut zero_delay = calculate_zero_delay_amplitude(&tensors, config)?;

  // The central-spin density matrix, detection operator and pulses 
  // depend on the orientation through the eigenvectors of the central-spin
  // Hamiltonian. It is built here, before mean fields are set, so that it 
  // has no coupling to the bath (plan_populations.md, S2-A, S2-D).
  // The frame of the FID depends on it as well, also for CCE.
  let is_gcce = config.cluster_method == Some(ClusterMethod::GCCE);
  let is_cce = config.cluster_method == Some(ClusterMethod::CCE);
  let has_pathways = (is_cce || is_gcce)
    && matches!(config.pulse_sequence, Some(PulseSequence::Custom(_)));
  // The resonance frequency and that of the frame, for the phases of the 
  // pathways in CCE.
  let mut cce_frequencies: Option<(f64,f64)> = None;
  if is_gcce || rotating_frame_frequency.is_some(){
    let central_spin = build_central_spin_hamiltonian(&tensors)?;

    if let Some(frequency) = rotating_frame_frequency{
      let Some(transition) = &config.central_spin_transition else{
        return Err(CluEError::NoCentralSpinTransition);
      };
      if is_gcce{
        spin_ops.set_rotating_frame(frequency, &central_spin.1, transition)?;
      }else if has_pathways{
        cce_frequencies = Some((resonance_frequency(&central_spin.0, 
                transition), frequency));
      }else{
        spin_ops.set_cce_fid_phase(cce_fid_phase(
              resonance_frequency(&central_spin.0, transition), frequency,
              transition, config.get_tau_axis_as_ref()?));
      }
    }
    if is_gcce{
      spin_ops.set_central_spin(central_spin, config)?;
    }
  }

  let states = SpinStates::generate(rng, &tensors,config)?;
  
  let Some(ensemble_cce) = config.ensemble_cce else{
    return Err(CluEError::NoEnsembleCCE);
  };
  let Some(do_mean_field_averaging) = config.mean_fields else{
    return Err(CluEError::NoMeanFields);
  };
  
  if ensemble_cce && do_mean_field_averaging{
    return Err(CluEError::MeanFieldECCENotImplemented);
  }

  if do_mean_field_averaging{
    tensors.set_mean_field_couplings(&states.states)?;
  }

  // Determine maximum cluster size.
  let Some(max_cluster_size) = config.max_cluster_size else{
    return Err(CluEError::NoMaxClusterSize);
  };


  // Find clusters.
  let mut cluster_set = match &config.cluster_source{
    Some(ClusterSource::File(clusters_file)) 
      => read_cluster_file(clusters_file, structure)?,
    Some(ClusterSource::OrientationsDir(ori_dir)) => {
      let clusters_file = format!("{}/{}/clusters.toml",ori_dir,save_dir);
      read_cluster_file(&clusters_file, structure)?
    },
    Some(ClusterSource::Structure) => {

      // Determine spin adjacencies.
      let spin_adjacency_list 
          = build_adjacency_list(&tensors, structure, config)?;

      // Partition the system into blocks.
      // The partition table references spins by their tensor/active index.
      let partition_table = get_partition_table(rng,
         &spin_adjacency_list,
         &tensors, structure, config)?;

      if let Some(path) = &save_path_opt{
        if config.write_partition_table == Some(true){
          partition_table.to_csv(path,structure)?;
        }
      } 
      // Determine block adjacencies for the partitioned system.
      let block_adjacency_list 
          = partition_system(&spin_adjacency_list,&partition_table)?;

      // Find clusters of blocks: those of local CCE, or all.
      let block_cluster_set = match &config.local_clustering{
        Some(LocalClusteringSetting::On(settings)) => find_local_cluster_set(
            &block_adjacency_list, &partition_table, &tensors, structure, 
            config, settings, max_cluster_size)?,
        Some(LocalClusteringSetting::Off) | None => find_clusters(
            &block_adjacency_list, max_cluster_size)?,
      };

      // Expand block clusters out to spin clusters.
      let mut clu_set = expand_block_clusters(
            block_cluster_set,&partition_table)?;

      if let Some(max_spins) = config.max_spins{
        clu_set.prune_large_clusters(max_spins)?;
      } 

     clu_set
    },
    None => return Err(CluEError::NoClusterSource),
  };

  for (size_idx,clusters_of_size) in cluster_set.clusters
      .iter().enumerate().skip(1)
  {
    clue_println!("Found {} clusters of size {}.",clusters_of_size.len(),size_idx);
  }

  if let Some(path) = &save_path_opt{
    if config.write_clusters == Some(true){
      let cluster_save_path = format!("{}/{}.toml",path,SAVE_FILE_CLUSTERS);
      cluster_set.save(&cluster_save_path,structure)?;
    }
  }


  // The gCCE is made for each matrix element of the detection operator 
  // (`DetectionElement`), or, as the CCE, for each coherence transfer pathway of
  // a custom sequence (`CoherencePathway`), and the signals are summed. The 
  // elements are those of this orientation, so they are summed before the 
  // average. Otherwise, the other methods have one coherence.
  let mut warnings = Vec::<ElementWarning>::new();
  let expansions = if has_pathways{
    let search = PathwaySearch::new(&tensors, &zero_delay, config)?;
    // Before the list, which can be too long for the memory.
    let numbers = search.number_by_row();
    let number = numbers.iter().fold(0u128, |sum, n| sum.saturating_add(*n));
    if number > MANY_PATHWAYS{
      output.warn_once_about("many pathways", format!("the pulse sequence has \
{}{} coherence transfer pathways. CluE makes one cluster correlation expansion \
for each, or for a pathway and its mirror image, so the run time grows with \
this number. Each further \"pi/2\" pulse multiplies it by about 4. \
central_spin.coherence_transfer_pathways selects pathways", 
            if search.rows_can_overlap(){ "up to " }else{ "" }, number));
    }
    let has_selection = config.coherence_transfer_pathways.is_some();
    if has_selection{
      for (ii, _) in numbers.iter().enumerate().filter(|(_, n)| **n == 0){
        output.warn_once_about(&format!("pathway row {}", ii + 1), format!(
              "row {} of central_spin.coherence_transfer_pathways has no \
pathway with a signal of the central spin alone at one or more orientations, and \
adds nothing to the signal there", ii + 1));
      }
    }
    let pathways = search.list();
    print_pathways(&pathways, has_selection, output);

    // In CCE, the bath does not mix the levels, so nothing is missing.
    if is_gcce{
      let size = estimate_dropped_signal(search.transfers(), &cluster_set, 
          spin_ops, &states, &tensors, config)?;
      warnings.extend(size.map(|size| ElementWarning::dropped_pathways(size, 
              has_selection.then_some(&zero_delay))));
    }
    if has_selection{
      zero_delay = zero_delay_of_pathways(&pathways);
    }
    pathways.into_iter().enumerate()
      .map(|(ii, pathway)| Expansion::Pathway(ii, pathway)).collect()
  }else if is_gcce{
    let split = split_elements_without_bare_signal(spin_ops, &states, &tensors,
        &zero_delay, config)?;
    let size = estimate_left_out_signal(&split.undefined, &cluster_set, 
        spin_ops, &states, &tensors, config)?;
    warnings.extend(ElementWarning::new(ElementProblem::LeftOut, 
          &split.undefined, size));
    warnings.extend(ElementWarning::new(ElementProblem::SmallBareSignal, 
          &split.small, None));
    if split.defined.len() > 1{
      let labels = split.defined.iter().map(|element| element.label())
        .collect::<Vec::<String>>();
      clue_println!("{} cluster correlation expansions, for the matrix elements \
{}.", labels.len(), labels.join(", "));
    }
    split.defined.into_iter().map(Expansion::Element).collect()
  }else{
    vec![Expansion::Whole]
  };
  let number_expansions = expansions.len();

  let n_tot = config.get_total_number_timesteps();
  let mut order_n_signals = Vec::<Signal>::new();
  let mut sans_spin_signals = Vec::<Signal>::new();
  let mut methyl_partitions = MethylPartitions::new(number_expansions > 1
      || expansions.iter().filter_map(|expansion| expansion.element())
        .any(|e| e.conjugate_ratio.is_some()), n_tot);
  let save_sans_spin_signals = save_path_opt.is_some() 
    && config.write_sans_spin_signals == Some(true);
  let save_methyl_partitions = save_path_opt.is_some() 
    && config.write_methyl_partitions == Some(true);

  for (iexpansion, expansion) in expansions.iter().enumerate(){
    // Each expansion needs clusters without signals. The last one can take them.
    let mut clusters = if iexpansion + 1 < number_expansions{
      cluster_set.clone()
    }else{
      std::mem::replace(&mut cluster_set, ClusterSet::from(Vec::new()))
    };

    // Batch files are loaded if they exist, so each expansion has its own.
    let element_dir = if number_expansions > 1{
      expansion.dir()
    }else{
      None
    };
    match expansion{
      Expansion::Whole => (),
      Expansion::Element(element) => spin_ops.set_detection_element(element)?,
      Expansion::Pathway(_, pathway) => spin_ops.set_pathway(pathway)?,
    }

    let batch_files = save_path_opt.as_ref().map(|path| BatchFiles{
      orientation_dir: path,
      element_dir: element_dir.as_deref(),
    });

    // Calculate cluster signals.
    let mut signals = calculate_cluster_signals(&mut clusters, &states, 
        &*spin_ops, &tensors, config, batch_files, structure)?;

    // The CCE product starts at 1. The amplitude of the central spin is the 
    // same for every cluster, so it multiplies the signal of each order once,
    // as in the gCCE product (report_norm.md, 16.2). It depends on the
    // orientation, so it must enter before the average. It is 1 without a 
    // temperature. A pathway has its own amplitude, and a phase.
    let cce_pathway = match expansion{
      Expansion::Pathway(_, pathway) if is_cce => Some(pathway),
      _ => None,
    };
    if let Some(pathway) = cce_pathway{
      let Some((resonance, frame)) = cce_frequencies else{
        return Err(CluEError::NoRotatingFrameFrequency);
      };
      let bare_signal = cce_pathway_phase(resonance, frame, pathway, config)?
        .scale(pathway.amplitude);
      for signal in signals.iter_mut(){
        *signal = &*signal * &bare_signal;
      }
    }else if is_cce{
      for signal in signals.iter_mut(){
        signal.scale_mut(zero_delay.amplitude);
      }
    }

    // The contribution of the expansion, and of its conjugate, to a sum.
    let contribution = |signal: Signal| match expansion.element(){
      Some(element) => element.add_conjugate(signal),
      None => signal,
    };

    if save_sans_spin_signals{
      // The reference is the full signal, of order max_cluster_size.
      let sans_spin = calculate_sans_spin_signals(&signals[max_cluster_size],
          &clusters, structure, config)?;
      add_signals(&mut sans_spin_signals, 
          sans_spin.into_iter().map(&contribution).collect());
    }
    if save_methyl_partitions{
      // The empty cluster is that of order 0.
      let mut partitions = calculate_methyl_partitions(clusters, structure, 
          config)?;
      // The empty cluster of CCE does not hold the signal of the central spin,
      // which is the weight of the pathway (plan_norm.md, Q49).
      if cce_pathway.is_some(){
        for (product, has_empty_cluster) in partitions.values_mut(){
          if *has_empty_cluster{
            *product = &*product * &signals[0];
          }
        }
      }
      methyl_partitions.add(partitions, &signals[0], contribution);
    }
    add_signals(&mut order_n_signals, 
        signals.into_iter().map(&contribution).collect());
  }

  // Without any element or pathway, the signal is zero.
  if number_expansions == 0{
    order_n_signals = vec![Signal::zeros(n_tot); max_cluster_size + 1];
    sans_spin_signals = vec![Signal::zeros(n_tot); structure.number_active()];
  }

  if let Some(save_dir) =  &save_path_opt{
    if config.write_orientation_signals == Some(true){
      let save_path = format!("{}/{}", save_dir, SIGNAL_FILE);
      let headers = (0..=max_cluster_size)
        .map(|ii| format!("signal_{}",ii))
        .collect::<Vec::<String>>();

      write_vec_signals(tau_axes, &order_n_signals, headers, &save_path)?;
      write_zero_delay(&zero_delay, 
          &format!("{}/{}", save_dir, ZERO_DELAY_FILE))?;
    }

    if save_sans_spin_signals{
      let save_path = format!("{}/{}.csv",save_dir,
          SAVE_FILE_SANS_SPIN_SIGNALS);
      write_sans_spin_signals(&sans_spin_signals, structure, &save_path, 
          tau_axes)?;
    }

    if save_methyl_partitions{
      let save_path = format!("{}/{}",save_dir,SAVE_FILE_METHYL_PARTITIONS);
      methyl_partitions.write(&save_path, tau_axes, zero_delay.tolerance)?;
    }
  }

  Ok((order_n_signals, zero_delay, warnings))
} 
//------------------------------------------------------------------------------
// This function prints the number of coherence transfer pathways and of their
// expansions at an orientation, if there are several or if pathways are 
// selected. The first time in a run, it prints the elements and the zero-delay 
// amplitudes as well, unless there are more than `MANY_PATHWAYS`.
fn print_pathways(pathways: &[CoherencePathway], has_selection: bool, 
    output: &mut OutputState)
{
  if pathways.len() <= 1 && !has_selection{
    return;
  }
  let number = pathways.iter().map(|p| p.number()).sum::<usize>();
  clue_println!("{} cluster correlation expansions, for {} coherence transfer \
pathways.", pathways.len(), number);
  if number as u128 > MANY_PATHWAYS || pathways.is_empty()
    || !output.is_first_message_about("pathways")
  {
    return;
  }
  clue_println!("Elements [k, b] of the density matrix after each pulse, and \
zero-delay amplitudes at this orientation:");
  for pathway in pathways.iter(){
    clue_println!("  \"detect\" step {}: {}; {:.3e}", pathway.detect_step + 1, 
        pathway.label(), pathway.amplitudes().sum::<Complex64>());
  }
}
//------------------------------------------------------------------------------
// `Expansion` is what one cluster correlation expansion is made for.
enum Expansion{
  // The only coherence of a method without a central spin in its clusters, for a
  // named pulse sequence.
  Whole,
  // A matrix element of the detection operator, for a named pulse sequence. 
  Element(DetectionElement),
  // A coherence transfer pathway of a custom pulse sequence, with its index in
  // the list of the pathways.
  Pathway(usize, CoherencePathway),
}
impl Expansion{
  //----------------------------------------------------------------------------
  fn element(&self) -> Option<&DetectionElement>{
    match self{
      Expansion::Whole => None,
      Expansion::Element(element) => Some(element),
      Expansion::Pathway(_, pathway) => Some(&pathway.element),
    }
  }
  //----------------------------------------------------------------------------
  // This function returns the subdirectory of the batch files, which are those 
  // of only this expansion.
  fn dir(&self) -> Option<String>{
    match self{
      Expansion::Whole => None,
      Expansion::Element(element) => {
        let [i, j] = element.levels;
        Some(format!("{}{}_{}", SAVE_DIR_ELEMENT_PREFIX, i, j))
      },
      Expansion::Pathway(index, pathway) => {
        let with_name = |name: String| format!("{}{}_{}{}", 
            SAVE_DIR_DETECT_PREFIX, pathway.detect_step + 1, 
            SAVE_DIR_PATHWAY_PREFIX, name);
        let dir = with_name(pathway.name());
        // The name has 4 characters for each π/2 pulse. A number is no name of a 
        // pathway, which has a "-".
        if dir.len() > MAX_NAME_LENGTH{
          Some(with_name((index + 1).to_string()))
        }else{
          Some(dir)
        }
      },
    }
  }
  //----------------------------------------------------------------------------
}
//------------------------------------------------------------------------------
// This function adds `signals` to `sums`, which is empty at first.
fn add_signals(sums: &mut Vec::<Signal>, signals: Vec::<Signal>){
  if sums.is_empty(){
    *sums = signals;
    return;
  }
  for (sum, signal) in sums.iter_mut().zip(signals.iter()){
    *sum = &*sum + signal;
  }
}
//------------------------------------------------------------------------------
// `SplitElements` holds the elements of the detection operator at the current
// orientation: those with a signal of the bare central spin (`defined`), those 
// of them whose bare signal is very small (`small`), and those without one at 
// any time point (`undefined`).
struct SplitElements{
  defined: Vec::<DetectionElement>,
  small: Vec::<DetectionElement>,
  undefined: Vec::<DetectionElement>,
}
//------------------------------------------------------------------------------
// This function sorts the elements of the detection operator by the signal of
// the bare central spin.
// The signal of every cluster is divided by that of the empty cluster, so the
// CCE of an element without this signal is undefined (plan_norm.md, Q8), and it
// can diverge if the signal is very small (Q29). A signal counts as zero below 
// the tolerance of the zero-delay amplitude, and as very small below 
// `SMALL_BARE_SIGNAL` times its scale, both multiplied by the size of the 
// element.
fn split_elements_without_bare_signal(spin_ops: &mut ClusterSpinOperators, 
    states: &SpinStates, tensors: &HamiltonianTensors, zero_delay: &ZeroDelay,
    config: &Config) -> Result<SplitElements,CluEError>
{
  let mut split = SplitElements{
    defined: Vec::<DetectionElement>::new(),
    small: Vec::<DetectionElement>::new(),
    undefined: Vec::<DetectionElement>::new(),
  };
  for element in spin_ops.get_detection_elements().to_vec(){
    spin_ops.set_detection_element(&element)?;
    let Some(signal) = gcce(&[], states, spin_ops, tensors, config)? else{
      return Err(CluEError::ClusterHasNoSignal("[]".to_string()));
    };
    let max = largest_absolute_value(&signal);
    if max > zero_delay.tolerance*element.relative_size{
      if max < SMALL_BARE_SIGNAL*zero_delay.scale()*element.relative_size{
        split.small.push(element.clone());
      }
      split.defined.push(element);
    }else{
      split.undefined.push(element);
    }
  }
  Ok(split)
}
//------------------------------------------------------------------------------
fn largest_absolute_value(signal: &Signal) -> f64{
  signal.data.iter().map(|v| v.norm()).fold(0.0, f64::max)
}
//------------------------------------------------------------------------------
// This function estimates the signal of the left-out elements `undefined`: it 
// returns the largest |signal| of an element in a cluster of size 1, or `None` 
// if there are no such clusters or elements. These are raw signals, which need 
// no division by the signal of the empty cluster. This is an estimate for one 
// cluster, and not for the whole bath (plan_norm.md, Q28).
fn estimate_left_out_signal(undefined: &[DetectionElement], 
    cluster_set: &ClusterSet, spin_ops: &mut ClusterSpinOperators, 
    states: &SpinStates, tensors: &HamiltonianTensors, config: &Config)
  -> Result<Option<f64>,CluEError>
{
  let Some(run_in_parallel) = config.run_in_parallel else{
    return Err(CluEError::NoRunInParallel);
  };
  let Some(clusters) = cluster_set.clusters.get(1) else{
    return Ok(None);
  };
  let mut largest: Option<f64> = None;
  for element in undefined.iter(){
    spin_ops.set_detection_element(element)?;
    let spin_ops = &*spin_ops;
    let size_in = |cluster: &Cluster| -> Result<f64,CluEError>{
      match gcce(cluster.vertices(), states, spin_ops, tensors, config)?{
        Some(signal) 
          => Ok(largest_absolute_value(&element.add_conjugate(signal))),
        None => Err(CluEError::ClusterHasNoSignal(cluster.to_string())),
      }
    };
    let sizes = if run_in_parallel{
      clusters.par_iter().map(size_in).collect::<Result<Vec::<f64>,_>>()?
    }else{
      clusters.iter().map(size_in).collect::<Result<Vec::<f64>,_>>()?
    };
    // `None` is less than every `Some`.
    for size in sizes{
      if Some(size) > largest{
        largest = Some(size);
      }
    }
  }
  Ok(largest)
}
//------------------------------------------------------------------------------
// This function estimates the signal that a custom sequence loses because only 
// pathways with a signal of the bare central spin are calculated. 
// The bath can mix the levels during a delay, and then gives other pathways a 
// signal as well. The estimate is the largest difference between the signal of
// the whole sequence and the sum of these pathways, `transfers`, in a cluster of 
// size 1. The sum includes the pathways that are not selected. It returns `None` if there are no such clusters. It is for one cluster, and not for the 
// whole bath (plan_norm.md, Q37). The `detect` steps are summed, as in the output, 
// so missing parts of different steps can cancel (Q42).
// Call it before a pathway is set in `spin_ops`.
fn estimate_dropped_signal(transfers: ElementTransfers, 
    cluster_set: &ClusterSet, spin_ops: &mut ClusterSpinOperators, 
    states: &SpinStates, tensors: &HamiltonianTensors, config: &Config)
  -> Result<Option<f64>,CluEError>
{
  let Some(run_in_parallel) = config.run_in_parallel else{
    return Err(CluEError::NoRunInParallel);
  };
  let clusters = match cluster_set.clusters.get(1){
    Some(clusters) if !clusters.is_empty() => clusters,
    _ => return Ok(None),
  };
  let calculate = |spin_ops: &ClusterSpinOperators| 
    -> Result<Vec::<Signal>,CluEError>
  {
    let signal_of = |cluster: &Cluster| gcce(cluster.vertices(), states, 
        spin_ops, tensors, config)?
      .ok_or_else(|| CluEError::ClusterHasNoSignal(cluster.to_string()));
    if run_in_parallel{
      clusters.par_iter().map(signal_of).collect()
    }else{
      clusters.iter().map(signal_of).collect()
    }
  };

  let whole = calculate(spin_ops)?;
  spin_ops.set_sum_of_pathways(transfers);
  let sum = calculate(spin_ops)?;
  Ok(Some(whole.iter().zip(sum.iter())
        .map(|(whole, sum)| largest_absolute_value(&(whole - sum)))
        .fold(0.0, f64::max)))
}
//------------------------------------------------------------------------------
// For each active spin in structure, this function calculates the signal,
// where the spin is dropped: `ref_signal` (the full signal) divided by the
// product of the auxiliary signals of the clusters that contain the spin.
fn calculate_sans_spin_signals(ref_signal: &Signal,
    cluster_set: &ClusterSet, structure: &Structure, config: &Config)
  -> Result<Vec::<Signal>,CluEError>
{
  
  let mut spin_signals 
    = caculate_bath_spin_contributions(cluster_set, structure, config)?;

  for sig in spin_signals.iter_mut(){
    *sig = ref_signal / sig;
  }
  Ok(spin_signals)
}
//------------------------------------------------------------------------------
// This function writes the signals of `calculate_sans_spin_signals()`. 
// Column `sans_<i>` is the spin with reference index i, the `index` column
// of bath.csv.
fn write_sans_spin_signals(spin_signals: &[Signal], structure: &Structure,
    save_path: &str, tau_axes: &TauAxes) -> Result<(),CluEError>
{
  let mut headers = Vec::<String>::with_capacity(spin_signals.len());
  for (idx,particle) in structure.bath_particles.iter().enumerate(){
    if particle.active{
      let ref_idx = structure.get_reference_index_from_bath_index(idx)?;
      headers.push( format!("sans_{}",ref_idx) );
    }
  }

  write_vec_signals(tau_axes,spin_signals,headers,save_path)
}
//------------------------------------------------------------------------------
// For each active spin in structure, this function calculates the product of
// auxiliary signals for clusters that contain the spin.
// Note that since clusters contain multiple spins, the contributions from
// multiple spins are not independent of each other, 
// meaning that the product of contributions will not in general equal the 
// calculated signal.
fn caculate_bath_spin_contributions(
    cluster_set: &ClusterSet, structure: &Structure, config: &Config)
  -> Result<Vec::<Signal>,CluEError>
{

  // Get number of data points per trace.
  let n_tot = config.get_total_number_timesteps();

  let mut spin_contributions = (0..structure.number_active())
    .map(|_| Signal::ones(n_tot)).collect::<Vec::<Signal>>();

  let mut index = 0;
  let vertex_to_index = structure.bath_particles.iter()
    .filter_map(|particle| 
        if particle.active{
          let idx = index;
          index += 1;
          Some(idx)
        }else{
          None
        }  
    ).collect::< Vec::<usize> >();

  for clusters_of_size in cluster_set.clusters.iter(){

    for cluster in clusters_of_size{

      for &vertex in cluster.vertices(){

        let idx = vertex_to_index[vertex-1];

        match &cluster.signal{
          Ok(Some(signal)) => 
            spin_contributions[idx] = &spin_contributions[idx] * signal,
          Ok(None) => (),
          Err(err) => return Err(err.clone()),
        }
      } 
    }

  }

  Ok(spin_contributions)
}
//------------------------------------------------------------------------------
// This function returns, for each methyl partition (the methyl groups that
// contribute to a cluster), the product of the auxiliary signals of its 
// clusters, and whether the partition holds the empty cluster.
fn calculate_methyl_partitions(cluster_set: ClusterSet, structure: &Structure, 
    config: &Config) -> Result<BTreeMap::<String,(Signal,bool)>,CluEError>
{
  let mut partitions = BTreeMap::<String,(Signal,bool)>::new();

  if let Some(exchange_group_manager) = &structure.exchange_groups{

    let cluster_partitions = partition_cluster_set_by_exchange_groups(
        cluster_set, exchange_group_manager, structure)?;

    let n_tot = config.get_total_number_timesteps();

    for (key_name, value_cluster_set) in cluster_partitions.iter(){

      let mut part_signal = Signal::ones(n_tot);

      for clusters_of_size in value_cluster_set.clusters.iter(){
        for cluster in clusters_of_size.iter(){
          if let Ok(Some(aux_signal)) = &cluster.signal{
            part_signal = &part_signal * aux_signal;
          }
        }
      }

      let has_empty_cluster = value_cluster_set.clusters.first()
        .is_some_and(|clusters| !clusters.is_empty());
      partitions.insert(key_name.clone(), (part_signal, has_empty_cluster));
    }
  }

  Ok(partitions)
} 
//------------------------------------------------------------------------------
// `MethylPartitions` holds the signals of the methyl partitions, summed over
// the elements e of the detection operator.
// The product P_e of the auxiliary signals of a partition contains the signal
// E_e of the empty cluster only if the partition holds this cluster. The other
// products are ratios that start at 1. If `is_weighted`, their sum is 
// Σ_e E_e P_e/Σ_e E_e, which starts at 1 as well. For one element without a 
// conjugate, this is P_e, and no weights are needed.
struct MethylPartitions{
  is_weighted: bool,
  partitions: BTreeMap::<String,(Signal,bool)>,
  // Σ_e E_e.
  bare_signal: Signal,
}
impl MethylPartitions{
  //----------------------------------------------------------------------------
  fn new(is_weighted: bool, n_tot: usize) -> Self{
    MethylPartitions{
      is_weighted,
      partitions: BTreeMap::new(),
      bare_signal: Signal::zeros(n_tot),
    }
  }
  //----------------------------------------------------------------------------
  // This function adds the partitions of an element with the signal 
  // `bare_signal` of the empty cluster. `contribution` adds the signal of the
  // conjugate element, if there is one.
  fn add(&mut self, partitions: BTreeMap::<String,(Signal,bool)>, 
      bare_signal: &Signal, contribution: impl Fn(Signal) -> Signal)
  {
    self.bare_signal = &self.bare_signal + &contribution(bare_signal.clone());
    for (key, (product, has_empty_cluster)) in partitions{
      let term = if self.is_weighted && !has_empty_cluster{
        contribution(&product * bare_signal)
      }else{
        contribution(product)
      };
      match self.partitions.get_mut(&key){
        Some((sum, _)) => *sum = &*sum + &term,
        None => {
          self.partitions.insert(key, (term, has_empty_cluster));
        },
      }
    }
  }
  //----------------------------------------------------------------------------
  // This function returns `true` if Σ_e E_e is zero within `tolerance` at a time 
  // point, so that the average weighted by E_e does not exist there. This 
  // happens if the signals of coherence transfer pathways cancel, as for 
  // π/2 – τ – π/2.
  fn has_no_average(&self, tolerance: f64) -> bool{
    self.is_weighted 
      && self.bare_signal.data.iter().any(|v| v.norm() <= tolerance)
  }
  //----------------------------------------------------------------------------
  // This function writes one file per partition to the directory `save_path`.
  // Averages that do not exist are left out. `tolerance` is that of the 
  // zero-delay amplitude (`has_no_average()`).
  fn write(&self, save_path: &str, tau_axes: &TauAxes, tolerance: f64) 
    -> Result<(),CluEError>
  {
    if let Err(err) = std::fs::create_dir_all(save_path){
      return Err(CluEError::CannotCreateDir(save_path.to_string(),
            err.to_string()));
    }
    let has_no_average = self.has_no_average(tolerance);
    let number_left_out = if has_no_average{
      self.partitions.values().filter(|(_, has_empty)| !has_empty).count()
    }else{
      0
    };
    if number_left_out > 0{
      clue_println!("{} methyl partitions are not written: they are averages \
weighted by the signals of the central spin alone, whose sum is zero at one or \
more time points.", number_left_out);
    }
    for (key, (sum, has_empty_cluster)) in self.partitions.iter(){
      if has_no_average && !has_empty_cluster{
        continue;
      }
      let filename = format!("{}/{}.csv", save_path, key);
      if self.is_weighted && !has_empty_cluster{
        (sum / &self.bare_signal).write_to_csv(tau_axes, &filename)?;
      }else{
        sum.write_to_csv(tau_axes, &filename)?;
      }
    }
    Ok(())
  }
  //----------------------------------------------------------------------------
}
//------------------------------------------------------------------------------
// This function writes the files of the directory of structure `s_idx` 
// (`output_manifest::structure_outputs()`), built as `structure`, and 
// records them, if the output is saved.
fn write_structure_files(output: &mut OutputState, s_idx: usize,
    structure: &Structure, config: &Config) -> Result<(),CluEError>
{
  let Some(structure_dir) = output.structure_dir(s_idx) else{
    return Ok(());
  };
  if config.write_primary_cell_pdb == Some(true){
    structure.write_primary_cell_pdb(&format!("{}/{}.pdb", structure_dir,
          SAVE_FILE_PRIMARY_CELL_PDB))?;
  }
  output.finish_structure_files(s_idx)
}
//------------------------------------------------------------------------------
// This function creates the directory `save_dir` of an instance and
// writes the files about the structure into it (`bath`, `bath_spins`, 
// `central_spin`, and `exchange_groups`).
fn write_instance_info(
    save_dir: &str,
    structure: &Structure,
    config: &Config,
    ) -> Result<(),CluEError>
{
  match std::fs::create_dir_all(save_dir){
    Ok(_) => (),
    Err(err) => return Err(CluEError::CannotCreateDir(save_dir.to_string(),
          err.to_string())),
  }

  if config.write_central_spin == Some(true){
    if let Some(det) = &structure.central_particle{
      let mut coors = det.weighted_coordinates.clone();
      let pdb_origin = &structure.pdb_origin;
      coors.translate_mut(
          &[-pdb_origin.x(),-pdb_origin.y(),-pdb_origin.z()]
      );
      coors = coors.scale(1.0/ANGSTROM);
      coors.to_csv(
        &format!("{}/{}.xyzw", save_dir, SAVE_FILE_CENTRAL_SPIN_COOR),
      )?;
    }
  }

  if config.write_bath == Some(true){
    structure.bath_to_csv(
        &format!("{}/{}.csv", save_dir, SAVE_FILE_BATH),
        config)?;
  }

  // The active particles depend on the isotopes and voids of the instance.
  if config.write_bath_spins_pdb == Some(true){
    structure.write_pdb(&format!("{}/{}.pdb", 
          save_dir, SAVE_FILE_BATH_SPINS_PDB))?;
  }

  if let Some(exchange_group_manager) = &structure.exchange_groups{
    if config.write_exchange_groups == Some(true){
      let csv_file = format!("{}/{}.csv",
          save_dir,SAVE_FILE_ROTORS);
      exchange_group_manager.to_csv(&csv_file,structure)?;
    }
  }

  Ok(())
}
//------------------------------------------------------------------------------
fn optionally_save_tensors(
      save_dir_opt: &Option<String>,
      tensors: &HamiltonianTensors,
      structure: &Structure,
      config: &Config
      ) -> Result<(),CluEError>
{
  // The instance directory exists (write_instance_info()).
  if let Some(save_dir) = &save_dir_opt{
    if config.write_tensors == Some(true){
      let tensor_path = format!("{}/{}.txt",save_dir,SAVE_FILE_TENSORS);

      tensors.save(&tensor_path,structure)?;
    }
  }
  Ok(())
}
//------------------------------------------------------------------------------
fn get_orientation_save_dir(
      rot_dir: &UnitSpherePoint,
      config: &Config,
      path_opt: &Option<String>,
      ) -> Result<(String,Option<String>),CluEError>
{
  let theta_degrees = rot_dir.theta()*180.0/PI;
  let phi_degrees = rot_dir.phi()*180.0/PI;
  let save_dir = format!("{}theta_{}deg_phi_{}deg", 
      SAVE_DIR_ORIENTATION_PREFIX, theta_degrees, phi_degrees);
  clue_println!(
      "\nMagnetic field orientation: θ = {} degrees; φ = {} degrees.", 
      theta_degrees, phi_degrees);
  // Determine if/where to save results: the orientation directory is 
  // written if the orientation signal or any other file of it is written.
  let save_path_opt = match path_opt{
    Some(path) => {

      if config.write_orientation_signals == Some(true)
        || !orientation_outputs(config).is_empty()
      { 
      
        let save_path = format!("{}/{}", path, save_dir);
      
        match std::fs::create_dir_all(save_path.clone()){
          Ok(_) => (),
          Err(err) => return Err(CluEError::CannotCreateDir(save_path,
                err.to_string())),
        }

        Some(save_path)
      }else{
        None
      }
    },
    None => None,
  };

  Ok((save_dir,save_path_opt))
}
//------------------------------------------------------------------------------


#[cfg(test)]
mod tests{
  use super::*;
  use crate::config::pulse_sequence::PulseStepSpecifier;
  use crate::io::FromTOMLString;
  use crate::output_manifest::{instance_dir_name,structure_output_dirs};

  const ASSET: &str = "assets/1omp_K26R1_0.003228966616048703.toml";
  const ASSET_GCCE: &str 
    = "assets/1omp_K26R1_0.003228966616048703_gcce.toml";
  //----------------------------------------------------------------------------
  // This function runs the 1omp test input with a radius of 8 Å, 11 time
  // points, single-spin clusters up to pairs, and sans-spin signals, with the
  // replacements `changes`, and returns the output directory, the
  // orientation directory and the instance directory of the run (one
  // structure, one instance, one orientation).
  fn run_small(name: &str, changes: &[(&str,&str)])
    -> (String,String,String)
  {
    let dir = std::env::temp_dir().join(format!(
          "clue_oxide_test_sans_spin_{}_{}", name, std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let dir = dir.to_str().unwrap().to_string();

    let mut toml = std::fs::read_to_string(ASSET).unwrap()
      .replace("radius = 300","radius = 8")
      .replace("number_timepoints = [301]","number_timepoints = [11]")
      .replace("partitioning = \"rotors\"",
          "partitioning = \"singles\"")
      .replace("[output]", &format!(
            "[output]\n  directory = '{}'\n  sans_spin_signals = true", dir));
    for (old, new) in changes.iter(){
      assert!(toml.contains(old), "{}", old);
      toml = toml.replace(old, new);
    }
    let config = Config::from_toml_string(&toml).unwrap();
    assert_eq!(config.max_cluster_size, Some(2));
    assert_eq!(config.mean_fields, Some(false));
    crate::run(config).unwrap();

    let structures = structure_output_dirs(&dir).unwrap();
    assert_eq!(structures.len(), 1);
    let instance_dir = format!("{}/{}", structures[0].2, instance_dir_name(1));
    let ori_dirs = std::fs::read_dir(&instance_dir).unwrap()
      .map(|e| e.unwrap().path())
      .filter(|p| p.is_dir() && p.file_name().unwrap().to_str().unwrap()
          .starts_with(SAVE_DIR_ORIENTATION_PREFIX))
      .map(|p| p.to_str().unwrap().to_string())
      .collect::<Vec::<String>>();
    assert_eq!(ori_dirs.len(), 1);
    (dir, ori_dirs[0].clone(), instance_dir)
  }
  //----------------------------------------------------------------------------
  // This function returns the names (the "re_" headers without the prefix)
  // and the signals of a signal csv file.
  fn read_named_signals(filename: &str) -> Vec::<(String,Signal)>{
    let header = std::fs::read_to_string(filename).unwrap()
      .lines().next().unwrap().to_string();
    let names = header.split(',')
      .filter_map(|h| h.strip_prefix("re_").map(|n| n.to_string()));
    let (_, signals) = load_csv_to_vec_signals(filename).unwrap();
    let named = names.zip(signals).collect::<Vec::<(String,Signal)>>();
    assert!(!named.is_empty());
    named
  }
  //----------------------------------------------------------------------------
  // This function returns the (index, particle, active) columns of bath.csv.
  fn read_bath(instance_dir: &str) -> Vec::<(String,String,String)>{
    std::fs::read_to_string(format!("{}/{}.csv",instance_dir,SAVE_FILE_BATH))
      .unwrap().lines().skip(1).map(|line| {
        let cols = line.split(',').collect::<Vec::<&str>>();
        (cols[0].to_string(), cols[1].to_string(), cols[5].to_string())
      }).collect()
  }
  //----------------------------------------------------------------------------
  // In CCE without mean fields, the auxiliary signal of a cluster depends
  // only on the spins of the cluster, and the clusters of the bath without
  // spin i are the clusters that do not contain i. The column sans_<i> of
  // sans_spin_signals.csv (the full signal divided by the auxiliary signals
  // of the clusters that contain i) must therefore equal the signal of a
  // second run in which spin i is not active. The second run does not use
  // the sans-spin code. The removed spin is the nitroxide 14N (group
  // "r1_n"); the column is found through the `index` column of bath.csv,
  // which also checks the column labels.
  #[test]
  fn test_sans_spin_signal_equals_run_without_the_spin(){
    let (out_full, ori_full, inst_full) = run_small("full", &[]);
    let (out_drop, ori_drop, inst_drop) = run_small("drop", &[(
        "require.names = \"N1\"\n",
        "require.names = \"N1\"\n  14N.active = false\n")]);

    // The baths differ only in the activity of the 14N.
    let bath_full = read_bath(&inst_full);
    let bath_drop = read_bath(&inst_drop);
    assert_eq!(bath_full.len(), bath_drop.len());
    let differences = bath_full.iter().zip(bath_drop.iter())
      .filter(|(a,b)| a != b).collect::<Vec::<_>>();
    assert_eq!(differences.len(), 1);
    let (full_row, drop_row) = differences[0];
    assert_eq!((full_row.1.as_str(), full_row.2.as_str()), ("14N", "true"));
    assert_eq!((drop_row.1.as_str(), drop_row.2.as_str()), ("14N", "false"));

    // One column per active spin, labelled with its bath.csv index.
    let sans_signals = read_named_signals(
        &format!("{}/{}.csv", ori_full, SAVE_FILE_SANS_SPIN_SIGNALS));
    let active_labels = bath_full.iter().filter(|row| row.2 == "true")
      .map(|row| format!("sans_{}", row.0)).collect::<Vec::<String>>();
    let labels = sans_signals.iter().map(|(name,_)| name.clone())
      .collect::<Vec::<String>>();
    assert_eq!(labels, active_labels);

    let label = format!("sans_{}", full_row.0);
    let sans = &sans_signals.iter().find(|(name,_)| *name == label).unwrap().1;

    let full = &read_named_signals(&format!("{}/{}", ori_full, SIGNAL_FILE))[2];
    let drop = &read_named_signals(&format!("{}/{}", ori_drop, SIGNAL_FILE))[2];
    assert_eq!(full.0, "signal_2");
    assert_eq!(drop.0, "signal_2");

    assert_eq!(sans.len(), drop.1.len());
    let a = read_amplitude(&out_full).norm();
    for (v, v0) in sans.data.iter().zip(drop.1.data.iter()){
      assert!((v - v0).norm() < 1e-12*a, "{} != {}", v, v0);
    }

    // Removing the 14N changes the signal (by about 0.08 of the zero-delay
    // amplitude here), so the comparison above can tell the spin's sans-spin
    // signal from the full signal.
    let change = full.1.data.iter().zip(drop.1.data.iter())
      .map(|(v, v0)| (v - v0).norm()).fold(0.0, f64::max);
    assert!(change > 1e-2*a, "{}", change);

    for dir in [out_full, out_drop]{
      let _ = std::fs::remove_dir_all(dir);
    }
  }
  //----------------------------------------------------------------------------
  // This function returns the averaged zero-delay amplitude of the output in 
  // `dir`.
  fn read_amplitude(dir: &str) -> Complex64{
    load_zero_delay(&format!("{}/{}", dir, ZERO_DELAY_FILE)).unwrap()
      .amplitude
  }
  //----------------------------------------------------------------------------
  // At max_cluster_size = 0, gCCE has only the empty cluster: the central
  // spin without a bath. For a spin-1/2 with a static Hamiltonian H_S and
  // π pulses on the transition between the eigenstates of H_S, the Hahn
  // echo refocuses exactly, so the signal is the zero-delay amplitude, and
  // the normalized signal is 1, at every τ.
  // The asset has an anisotropic g and a field orientation off the
  // molecular axes, so the eigenstates of H_S depend on the orientation:
  // the signal is 1 only if the state, the detection operator and the
  // pulses are built from H_S of the rotated tensors
  // (calculate_signal_at_orientation; report_issues.md L1-obs, AR1).
  #[test]
  fn test_bare_gcce_hahn_echo_is_one(){
    let dir = std::env::temp_dir().join(format!(
          "clue_oxide_test_bare_gcce_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let dir = dir.to_str().unwrap().to_string();

    let mut toml = std::fs::read_to_string(ASSET_GCCE).unwrap();
    for (old, new) in [
      ("radius = 300", "radius = 8"),
      ("max_cluster_size = 2", "max_cluster_size = 0"),
      ("[output]", &format!("[output]\n  directory = '{}'", dir)),
    ]{
      assert!(toml.contains(old), "{}", old);
      toml = toml.replace(old, new);
    }
    // The test needs an anisotropic g and a tilted orientation.
    for setting in ["g_matrix.values = [2.00841, 2.00604, 2.00223]",
      "vector = [0.67436015, 0.67436015, 0.3007936 ]",
      "sequence = \"hahn\"", "method = \"gcce\""]{
      assert!(toml.contains(setting), "{}", setting);
    }
    let config = Config::from_toml_string(&toml).unwrap();
    assert_eq!(config.number_timepoints, vec![301]);

    let (_, signal, _) = crate::run(config).unwrap();
    let v0 = read_amplitude(&dir);
    let _ = std::fs::remove_dir_all(&dir);

    assert_eq!(signal.len(), 301);
    for v in signal.iter().map(|v| v/v0){
      assert!((v - ONE).norm() < 1e-12, "{}", v);
    }
  }
  //----------------------------------------------------------------------------
  // CCE keeps only the secular hyperfine terms S_z·(A_zx I_x + A_zy I_y
  // + A_zz I_z) along the field (build_block_diag_hamiltonian); gCCE
  // diagonalizes the full electron + cluster Hamiltonian. The terms CCE
  // drops shift the nuclear frequencies by about A²/ν_e, so the two
  // methods must agree when ν_e ≫ A²·t_max. With a radius of 1.5 Å the
  // only bath spin is the nitroxide 14N (A_zz = 101.4 MHz, a single
  // cluster), whose ESEEM shows the difference. The g-matrix is isotropic
  // because CCE quantizes the electron along the field, not along gᵀB.
  // At 120 T the methods agree (RMSD 8.8e-5 when written). At 1.2 T they
  // differ (RMSD 4.1e-2 when written, the 14N part of report_issues.md
  // AR8); this also shows that the 14N is in the bath.
  #[test]
  fn test_cce_and_gcce_agree_for_14n_at_high_field(){
    let rmsd_cce_gcce = |field: &str| -> f64{
      let mut signals = Vec::<Vec::<Complex64>>::with_capacity(2);
      for method in ["cce", "gcce"]{
        let dir = std::env::temp_dir().join(format!(
              "clue_oxide_test_14n_{}_{}_{}", method, field,
              std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let dir = dir.to_str().unwrap().to_string();

        let mut toml = std::fs::read_to_string(ASSET_GCCE).unwrap();
        for (old, new) in [
          ("radius = 300", "radius = 1.5"),
          ("magnetic_field = 1.2", &format!("magnetic_field = {}", field)),
          ("method = \"gcce\"", &format!("method = \"{}\"", method)),
          ("g_matrix.values = [2.00841, 2.00604, 2.00223]",
           "g_matrix.values = [2.0023, 2.0023, 2.0023]"),
          ("[output]", &format!("[output]\n  directory = '{}'", dir)),
        ]{
          assert!(toml.contains(old), "{}", old);
          toml = toml.replace(old, new);
        }
        let config = Config::from_toml_string(&toml).unwrap();
        let (_, mut signal, v0) = crate::run(config).unwrap();
        signal.iter_mut().for_each(|v| *v /= v0);
        let _ = std::fs::remove_dir_all(&dir);
        assert_eq!(signal.len(), 301);
        signals.push(signal);
      }
      let sum_sq: f64 = signals[0].iter().zip(signals[1].iter())
        .map(|(a, b)| (a - b).norm_sqr()).sum();
      (sum_sq/(signals[0].len() as f64)).sqrt()
    };

    let rmsd_high = rmsd_cce_gcce("120");
    assert!(rmsd_high < 1e-3, "{}", rmsd_high);

    let rmsd_low = rmsd_cce_gcce("1.2");
    assert!(rmsd_low > 1e-2, "{}", rmsd_low);
  }
  //----------------------------------------------------------------------------
  // The names of file systems have up to 255 characters, so a long sequence uses
  // the number of the pathway.
  #[test]
  fn test_directories_of_long_pathways(){
    let pathway = |number_pulses: usize| Expansion::Pathway(6, CoherencePathway{
      detect_step: 1,
      steps: vec![PulseStepSpecifier::Pulse("pi/2".to_string()); number_pulses],
      initial: None,
      after_pulses: vec![[1,0]; number_pulses],
      element: DetectionElement{levels: [0,1], operator: CxMat::eye(2), 
        relative_size: 1.0, conjugate_ratio: None},
      amplitude: ONE,
    });
    assert_eq!(pathway(2).dir().unwrap(), "detect_2_pathway_1-0_1-0");
    // 17 characters, and 4 for each pulse except for the last "_".
    assert_eq!(pathway(59).dir().unwrap().len(), 252);
    assert_eq!(pathway(60).dir().unwrap(), "detect_2_pathway_7");
  }
}
