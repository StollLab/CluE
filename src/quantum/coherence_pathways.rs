//! Coherence transfer pathways of custom pulse sequences (gCCE).
//!
//! A pathway names the element |k⟩⟨b| of the central-spin density matrix, 
//! between eigenstates of the bare central spin, after each pulse, and ends at
//! one `detect` step with one matrix element of the detection operator. The 
//! cluster correlation expansion is a product, which holds for one pathway, but
//! not for a sum of pathways or of detection times (report_norm.md, 11 and 14).
//! The expansion is therefore made for each pathway, and the signals are summed.
//!
//! A pathway without a signal of the bare central spin is dropped, since the 
//! signals of the clusters are divided by it. This is exact if the bath does 
//! not mix the levels of the central spin (plan_norm.md, Q37).
use crate::clue_errors::CluEError;
use crate::config::Config;
use crate::config::pulse_sequence::{
  PulseSequence,
  PulseStepSpecifier,
  number_detect_steps,
  steps_to_detection,
};
use crate::quantum::cluster_operators::{
  DetectionElement,
  get_detection_elements,
  is_hermitian,
};
use crate::quantum::pulse_sequences::PI_PULSE_NAME;
use crate::quantum::tensors::HamiltonianTensors;
use crate::signal::zero_delay::{BareCentralSpin,ZeroDelay};

use ndarray::Array2;
use ndarray_linalg::Norm;
use num_complex::Complex64;
use std::collections::HashMap;

type CxMat = Array2::<Complex64>;

// A pulse transfers nothing between two elements of the density matrix if the
// product of its matrix elements is not larger than this, which is rounding.
const ZERO_TRANSFER: f64 = 1e-12;

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `CoherencePathway` is one coherence transfer pathway, or a pathway and its 
/// mirror image (ket and bra exchanged) if `element.conjugate_ratio` is set. 
/// Elements [k, b] of the density matrix stand for |v_k⟩⟨v_b|, where 0 is the
/// ground state.
#[derive(Debug,Clone,PartialEq)]
pub struct CoherencePathway{
  /// The index of the `detect` step at which the pathway ends (from 0).
  pub detect_step: usize,
  /// The pulse sequence up to this step, without earlier `detect` steps.
  pub steps: Vec::<PulseStepSpecifier>,
  /// The element of the initial state. It is `None` if the sequence starts 
  /// with a pulse: all elements are then transferred at the same time, and need
  /// no pathways of their own.
  pub initial: Option<[usize;2]>,
  /// The element after each pulse.
  pub after_pulses: Vec::<[usize;2]>,
  /// The element [b, k] of the detection operator that detects the last 
  /// element [k, b] of the pathway.
  pub element: DetectionElement,
  /// The contribution of the pathway (without its mirror image) to the 
  /// zero-delay amplitude.
  pub amplitude: Complex64,
}
impl CoherencePathway{
  //----------------------------------------------------------------------------
  /// This function returns the number of pathways, 2 with the mirror image.
  pub fn number(&self) -> usize{
    1 + usize::from(self.element.conjugate_ratio.is_some())
  }
  //----------------------------------------------------------------------------
  /// This function returns the name of the pathway in file paths: the elements
  /// `<k>-<b>` of the initial state (if it is part of the pathway), after the 
  /// first pulse, and after every later pulse other than "pi", which only 
  /// exchanges levels. It is unique for each `detect` step.
  pub fn name(&self) -> String{
    let pulses = self.steps.iter().filter_map(|step| match step{
      PulseStepSpecifier::Pulse(name) => Some(name),
      _ => None,
    });
    let mut elements = Vec::<[usize;2]>::from_iter(self.initial);
    elements.extend(self.after_pulses.iter().zip(pulses).enumerate()
      .filter(|(ii, (_, pulse))| *ii == 0 || *pulse != PI_PULSE_NAME)
      .map(|(_, (element, _))| *element));
    if elements.is_empty(){
      let [b, k] = self.element.levels;
      elements.push([k, b]);
    }
    elements.iter().map(|[k, b]| format!("{}-{}", k, b))
      .collect::<Vec::<String>>().join("_")
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `PathwayProjectors` holds the projectors onto the ket and the bra level of 
/// a pathway, tensored with the identity of the bath spins of a cluster.
#[derive(Debug,Clone,PartialEq)]
pub struct PathwayProjectors<'a>{
  pub initial: Option<[&'a CxMat;2]>,
  pub after_pulses: Vec::<[&'a CxMat;2]>,
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `PathwaySearch` holds what the coherence transfer pathways of a custom pulse 
/// sequence follow from, as matrices in the levels of the bare central spin.
pub struct PathwaySearch{
  sequence: Vec::<PulseStepSpecifier>,
  density_matrix: CxMat,
  pulses: HashMap::<String,CxMat>,
  // The matrix elements of the detection operator. Mirror images are found 
  // later, so every element is listed.
  elements: Vec::<DetectionElement>,
  eigvecs: CxMat,
  // Elements of the density matrix up to this absolute value count as zero.
  limit: f64,
}
impl PathwaySearch{
  //----------------------------------------------------------------------------
  /// This function prepares the search for the custom pulse sequence in `config`
  /// at the orientation to which `tensors` are rotated. `zero_delay` is that of 
  /// this orientation; its tolerance decides which amplitudes count as zero.
  pub fn new(tensors: &HamiltonianTensors, zero_delay: &ZeroDelay, 
      config: &Config) -> Result<Self,CluEError>
  {
    let Some(PulseSequence::Custom(sequence)) = &config.pulse_sequence else{
      return Err(CluEError::NoPulseSequence);
    };
    let central_spin = BareCentralSpin::new(tensors, config)?;
    let eigvecs = &central_spin.eigvecs;
    let eigvecs_dag = eigvecs.t().map(|v| v.conj());
    let to_levels = |mat: &CxMat| eigvecs_dag.dot(&mat.dot(eigvecs));

    let mut pulses = HashMap::<String,CxMat>::new();
    for step in sequence.iter(){
      if let PulseStepSpecifier::Pulse(name) = step{
        pulses.insert(name.clone(), to_levels(central_spin.pulse(name)?));
      }
    }

    // The tolerance is a fraction of ‖ρ_S - Tr(ρ_S)/d‖ ‖D‖, and pulses do not 
    // make an element of the density matrix larger, so a branch below this 
    // limit has no signal later. The limit is not used if D is zero, since there 
    // are no elements.
    let detection_operator = central_spin.detection_operator()?;
    let limit = zero_delay.tolerance/detection_operator.norm();
    Ok(PathwaySearch{
      sequence: sequence.clone(),
      density_matrix: to_levels(&central_spin.density_matrix),
      pulses,
      elements: get_detection_elements(detection_operator, eigvecs, false),
      eigvecs: eigvecs.clone(),
      limit,
    })
  }
  //----------------------------------------------------------------------------
  /// This function returns an upper limit of the number of pathways, with 
  /// mirror images, without listing them. It follows only the number of 
  /// pathways in each element of the density matrix, and not their weights, 
  /// except for the first elements. It is the exact number unless a later 
  /// weight is too small.
  pub fn max_number(&self) -> u128{
    let dim = self.density_matrix.dim().0;
    let count_first = |matrix: &CxMat| 
      matrix.map(|weight| u128::from(weight.norm() > self.limit));

    let mut number: u128 = 0;
    // The numbers are `None` until the first pulse or delay, as in 
    // `find_branches()`.
    let mut counts: Option<Array2::<u128>> = None;
    for step in self.sequence.iter(){
      match step{
        PulseStepSpecifier::Detect => {
          let counts = counts.clone()
            .unwrap_or_else(|| count_first(&self.density_matrix));
          for element in self.elements.iter(){
            let [b, k] = element.levels;
            number = number.saturating_add(counts[[k, b]]);
          }
        },
        PulseStepSpecifier::Pulse(name) => {
          let u = &self.pulses[name];
          counts = Some(match counts{
            None => count_first(&transform(u, &self.density_matrix)),
            Some(old) => {
              let mut new = Array2::<u128>::zeros((dim, dim));
              for ((k, b), &count) in old.indexed_iter(){
                for ((m, n), sum) in new.indexed_iter_mut(){
                  if (u[[m, k]]*u[[n, b]]).norm() > ZERO_TRANSFER{
                    *sum = sum.saturating_add(count);
                  }
                }
              }
              new
            },
          });
        },
        PulseStepSpecifier::FixedDelay(..) | PulseStepSpecifier::FixedDelay2(..)
          | PulseStepSpecifier::TauDelay | PulseStepSpecifier::Tau2Delay
          | PulseStepSpecifier::InvTauDelay | PulseStepSpecifier::InvTau2Delay 
          => if counts.is_none(){
            counts = Some(count_first(&self.density_matrix));
          },
      }
    }
    number
  }
  //----------------------------------------------------------------------------
  /// This function lists the coherence transfer pathways for which the bare 
  /// central spin has a signal. Their amplitudes add up to the zero-delay 
  /// amplitude. Without mean fields, the bare signal of a pathway has the 
  /// absolute value of its amplitude at every time point; a transverse mean 
  /// field tilts the central spin and changes it slightly.
  /// A pathway and its mirror image are one entry if both are in the list and 
  /// the initial state is Hermitian: the signals of their elements of the 
  /// density matrix are then complex conjugates.
  pub fn list(&self) -> Vec::<CoherencePathway>{
    let mut pathways = Vec::<CoherencePathway>::new();
    if self.elements.is_empty(){
      return pathways;
    }
    let state_is_hermitian = is_hermitian(&self.density_matrix);
    for detect_step in 0..number_detect_steps(&self.sequence){
      let steps = steps_to_detection(&self.sequence, detect_step);
      let mut of_step = Vec::<CoherencePathway>::new();
      for branch in find_branches(&steps, &self.density_matrix, &self.pulses, 
          self.limit)
      {
        let [k, b] = branch.last;
        let Some(element) = self.elements.iter().find(|e| e.levels == [b, k]) 
        else{
          continue;
        };
        of_step.push(CoherencePathway{
          detect_step,
          steps: steps.clone(),
          initial: branch.initial,
          after_pulses: branch.after_pulses,
          element: element.clone(),
          amplitude: branch.weight*matrix_element(element, &self.eigvecs),
        });
      }
      if state_is_hermitian{
        of_step = pair_mirror_images(of_step, &self.eigvecs);
      }
      pathways.append(&mut of_step);
    }
    pathways
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//------------------------------------------------------------------------------
// This function returns U ρ U†.
fn transform(u: &CxMat, density_matrix: &CxMat) -> CxMat{
  u.dot(&density_matrix.dot(&u.t().map(|v| v.conj())))
}
//------------------------------------------------------------------------------
// `Branch` is the beginning of a pathway: its elements so far, the last one,
// and its weight, the value of the last element of the density matrix.
#[derive(Debug,Clone)]
struct Branch{
  initial: Option<[usize;2]>,
  after_pulses: Vec::<[usize;2]>,
  last: [usize;2],
  weight: Complex64,
}
//------------------------------------------------------------------------------
// This function follows the elements of the density matrix through `steps`, 
// whose `pulses` are matrices in the levels of the central spin. Delays do not 
// mix the levels. Branches with |weight| <= `limit` are dropped.
fn find_branches(steps: &[PulseStepSpecifier], density_matrix: &CxMat, 
    pulses: &HashMap::<String,CxMat>, limit: f64) -> Vec::<Branch>
{
  let split = |matrix: &CxMat, initial: Option<[usize;2]>, 
      after_pulses: &[[usize;2]], is_pulse: bool| -> Vec::<Branch>
  {
    matrix.indexed_iter().filter(|(_, weight)| weight.norm() > limit)
      .map(|((k, b), weight)|{
        let mut after_pulses = after_pulses.to_vec();
        if is_pulse{
          after_pulses.push([k, b]);
        }
        Branch{initial, after_pulses, last: [k, b], weight: *weight}
      }).collect()
  };

  // The initial state has branches only once a delay separates it from the 
  // first pulse.
  let mut branches: Option<Vec::<Branch>> = None;
  for step in steps.iter(){
    match step{
      PulseStepSpecifier::Detect => (),
      PulseStepSpecifier::Pulse(name) => {
        let u = &pulses[name];
        branches = Some(match branches{
          None => split(&transform(u, density_matrix), None, &[], true),
          Some(old) => old.iter().flat_map(|branch|{
            let [k, b] = branch.last;
            // w U|k⟩⟨b|U†.
            let matrix = CxMat::from_shape_fn(u.dim(), |(m, n)| 
                branch.weight*u[[m, k]]*u[[n, b]].conj());
            split(&matrix, branch.initial, &branch.after_pulses, true)
          }).collect(),
        });
      },
      PulseStepSpecifier::FixedDelay(..) | PulseStepSpecifier::FixedDelay2(..)
        | PulseStepSpecifier::TauDelay | PulseStepSpecifier::Tau2Delay
        | PulseStepSpecifier::InvTauDelay | PulseStepSpecifier::InvTau2Delay 
        => if branches.is_none(){
          let mut initial = split(density_matrix, None, &[], false);
          for branch in initial.iter_mut(){
            branch.initial = Some(branch.last);
          }
          branches = Some(initial);
        },
    }
  }
  branches.unwrap_or_else(|| split(density_matrix, None, &[], false))
}
//------------------------------------------------------------------------------
// This function returns D_bk = ⟨v_b|D|v_k⟩ of `element`, whose operator is 
// D_bk |v_b⟩⟨v_k|.
fn matrix_element(element: &DetectionElement, eigvecs: &CxMat) -> Complex64{
  let [b, k] = element.levels;
  let ket = element.operator.dot(&eigvecs.column(k));
  eigvecs.column(b).iter().zip(ket.iter()).map(|(u, v)| u.conj()*v).sum()
}
//------------------------------------------------------------------------------
// This function joins the pathways that are mirror images of each other. The
// signals of |k⟩⟨b| and |b⟩⟨k| are complex conjugates for a Hermitian initial 
// state, so that of the mirror image is the complex conjugate times 
// D_kb/D_bk*. A pathway of only populations is its own mirror image.
fn pair_mirror_images(pathways: Vec::<CoherencePathway>, eigvecs: &CxMat) 
  -> Vec::<CoherencePathway>
{
  type Key = (Option<[usize;2]>, Vec::<[usize;2]>, [usize;2]);
  let mirror = |[k, b]: [usize;2]| [b, k];
  let index = pathways.iter().enumerate().map(|(ii, p)|
      ((p.initial, p.after_pulses.clone(), p.element.levels), ii))
    .collect::<HashMap::<Key,usize>>();

  let mut joined = Vec::<CoherencePathway>::with_capacity(pathways.len());
  for (ii, pathway) in pathways.iter().enumerate(){
    let key: Key = (pathway.initial.map(mirror), 
        pathway.after_pulses.iter().map(|e| mirror(*e)).collect(),
        mirror(pathway.element.levels));
    match index.get(&key){
      Some(&jj) if jj < ii => (),
      Some(&jj) if jj > ii => {
        let mut pathway = pathway.clone();
        pathway.element.conjugate_ratio = Some(
            matrix_element(&pathways[jj].element, eigvecs)
            /matrix_element(&pathway.element, eigvecs).conj());
        joined.push(pathway);
      },
      _ => joined.push(pathway.clone()),
    }
  }
  joined
}
//------------------------------------------------------------------------------


#[cfg(test)]
mod tests{
  use super::*;
  use crate::cluster_methods::cce::gcce;
  use crate::io::FromTOMLString;
  use crate::quantum::cluster_operators::ClusterSpinOperators;
  use crate::quantum::general_spin_hamiltonian::build_central_spin_hamiltonian;
  use crate::quantum::spin_states::SpinStates;
  use crate::quantum::tensors::{Spin1Tensors,Spin2Tensors,SpinSphericalTensors};
  use crate::signal::zero_delay::calculate_zero_delay_amplitude;
  use crate::space_3d::{SymmetricTensor3D,Vector3D};

  use rand_chacha::{rand_core::SeedableRng, ChaCha20Rng};
  //----------------------------------------------------------------------------
  // A central spin at 33 GHz and a proton with the hyperfine tensor elements
  // A_zz = 2 MHz and A_xz = `a_xz`. For S = 1, a tilted zero-field splitting 
  // mixes the Zeeman states.
  fn tensors(multiplicity: usize, a_xz: f64) -> HamiltonianTensors{
    let mut spin1_tensors = Spin1Tensors::new(2);
    spin1_tensors.set(0, Vector3D::from([0.0, 0.0, 33.0e9]));
    spin1_tensors.set(1, Vector3D::from([0.0, 0.0, -50.0e6]));
    let mut spin2_tensors = Spin2Tensors::new(2);
    spin2_tensors.set(0, 1, SymmetricTensor3D::from([0.0, 0.0, a_xz, 
          0.0, 0.0, 2.0e6]));
    if multiplicity > 2{
      spin2_tensors.set(0, 0, SymmetricTensor3D::from([-3.0e9, 0.5e9, 2.0e9, 
            -7.0e9, 1.0e9, 10.0e9]));
    }
    let ge = -1.7609e11;
    HamiltonianTensors{
      spin_multiplicities: vec![multiplicity, 2],
      bath_gamma_matrices: vec![None; 2],
      spin1_tensors,
      spin2_tensors,
      central_spin_gamma_matrix: SymmetricTensor3D::from([ge, 0.0, 0.0, 
          ge, 0.0, ge]),
      magnetic_field: Vector3D::from([0.0, 0.0, 1.2]),
      mean_field_couplings: None,
      spin_spherical_tensors: SpinSphericalTensors::new(),
      max_spherical_tensor_rank: 0,
    }
  }
  //----------------------------------------------------------------------------
  // `steps` are "90" and "180" for pulses, "t" for τ, and "d" for a `detect` 
  // step.
  fn config(steps: &str, central_spin: &str) -> Config{
    let sequence = steps.split(' ').map(|step| match step{
      "90" => r#"["pulse","pi/2"]"#,
      "180" => r#"["pulse","pi"]"#,
      "t" => r#"["delay","tau"]"#,
      "d" => r#"["detect"]"#,
      _ => panic!("{}", step),
    }).collect::<Vec::<&str>>().join(", ");
    let mut config = Config::from_toml_string(&format!(r##"
      cluster_expansion.method = "gcce"
      cluster_expansion.max_cluster_size = 1
      cluster_expansion.ensemble = true
      conditions.magnetic_field = 1.2
      conditions.temperature = 50
      pulse_sequence.sequence = [{}]
      pulse_sequence.number_timepoints = [11]
      pulse_sequence.tau_increments = [0.13]
      [central_spin]
      {}
    "##, sequence, central_spin)).unwrap();
    config.set_defaults().unwrap();
    config.set_tau_axis().unwrap();
    config
  }
  //----------------------------------------------------------------------------
  fn pathways(tensors: &HamiltonianTensors, config: &Config)
    -> (Vec::<CoherencePathway>, ZeroDelay)
  {
    let zero_delay = calculate_zero_delay_amplitude(tensors, config).unwrap();
    let search = PathwaySearch::new(tensors, &zero_delay, config).unwrap();
    let pathways = search.list();
    // No weight is too small in these tests, so the limit is the number.
    assert_eq!(search.max_number(), 
        pathways.iter().map(|p| p.number() as u128).sum::<u128>());
    (pathways, zero_delay)
  }
  const S_PLUS: &str = "detection_operator = \"S+\"";
  const TRIPLET: &str 
    = "multiplicity = 3\ntransition = [0, 1]\ndetection_operator = [1, 0]";
  //----------------------------------------------------------------------------
  // The numbers of pathways are those of report_norm.md, 14.7, and with the 
  // unpolarized part of the density matrix 14.4. Their amplitudes add up to the
  // zero-delay amplitude.
  #[test]
  fn test_number_and_amplitudes_of_the_pathways(){
    let keep = format!("{}\ndrop_unpolarized_density_matrix = false", S_PLUS);
    let sx = "detection_operator = \"Sx\"";
    for (steps, lines, expansions, number) in [
      ("90 t d", S_PLUS, 1, 1),
      ("90 t 180 t d", S_PLUS, 1, 1),
      ("90 t 180 t 180 t 180 t d", S_PLUS, 1, 1),
      ("90 t 90 t d", S_PLUS, 2, 2),
      ("90 t 90 t 90 t d", S_PLUS, 8, 8),
      ("90 t 90 t 90 t 90 t d", S_PLUS, 32, 32),
      ("90 t 90 t 90 t d", keep.as_str(), 16, 16),
      ("90 t 90 t 90 t d", TRIPLET, 16, 16),
      // Pairs of mirror images.
      ("90 t d", sx, 1, 2),
      ("90 t 90 t 90 t d", sx, 8, 16),
      // Two detection steps.
      ("90 t 90 t d 90 t d", S_PLUS, 10, 10),
      // A population after an odd number of π/2 pulses needs a coherence before.
      ("90 t 90 t d", "detection_operator = \"Sz\"", 2, 4),
      ("90 t d", "detection_operator = \"Sz\"", 0, 0),
      ("t", S_PLUS, 0, 0),
      // The initial populations of the two levels.
      ("t 90 t d", S_PLUS, 2, 2),
    ]{
      let config = config(steps, lines);
      let tensors = tensors(config.central_spin_multiplicity.unwrap(), 0.0);
      let (pathways, zero_delay) = pathways(&tensors, &config);
      let name = format!("{} {}", steps, lines);
      assert_eq!((pathways.len(), pathways.iter().map(|p| p.number())
            .sum::<usize>()), (expansions, number), "{}", name);

      let sum = pathways.iter().map(|p| p.amplitude 
          + p.element.conjugate_ratio.map_or(Complex64::from(0.0), 
            |ratio| p.amplitude.conj()*ratio)).sum::<Complex64>();
      assert!((sum - zero_delay.amplitude).norm() < 1e-12, "{}: {} {}", name, 
          sum, zero_delay.amplitude);

      let mut names = pathways.iter().map(|p| (p.detect_step, p.name()))
        .collect::<Vec::<_>>();
      names.sort();
      names.dedup();
      assert_eq!(names.len(), pathways.len(), "{:?}", names);
    }
  }
  //----------------------------------------------------------------------------
  // The number of pathways is found without a list, which would not fit in the
  // memory for 30 π/2 pulses: 2·4^(n-2) for n pulses and "S+".
  #[test]
  fn test_large_number_of_pathways(){
    let tensors = tensors(2, 0.0);
    for n in [5, 30]{
      let config = config(&format!("{}d", "90 t ".repeat(n)), S_PLUS);
      let zero_delay = calculate_zero_delay_amplitude(&tensors, &config)
        .unwrap();
      let search = PathwaySearch::new(&tensors, &zero_delay, &config).unwrap();
      assert_eq!(search.max_number(), 2*4u128.pow(n as u32 - 2));
    }
  }
  //----------------------------------------------------------------------------
  // S+ = |1⟩⟨0| detects the element |0⟩⟨1|, and the π pulse exchanges the levels.
  #[test]
  fn test_elements_of_a_pathway(){
    let config = config("90 t 180 t d", S_PLUS);
    let (pathways, _) = pathways(&tensors(2, 0.0), &config);
    let [pathway] = pathways.as_slice() else{ panic!("{:?}", pathways); };
    assert_eq!(pathway.after_pulses, [[1,0], [0,1]]);
    assert_eq!((pathway.initial, pathway.element.levels), (None, [1,0]));
    assert_eq!(pathway.name(), "1-0");
  }
  //----------------------------------------------------------------------------
  // The pathways add up to the whole signal of the cluster if the bath does not 
  // mix the levels of the central spin, also for a state with coherences, an
  // initial delay, and several detection steps. With the non-secular element
  // A_xz, a small signal is missing.
  #[test]
  fn test_sum_of_the_pathways(){
    let general = "density_matrix = [[0.3, [0.1, 0.2]], [[0.1, -0.2], 0.7]]
detection_operator = [[0.7, [0.5, 0.3]], [[0.2, -0.6], -0.4]]";
    let not_hermitian = "density_matrix = [[0.3, [0.1, 0.2]], [0.3, 0.7]]
detection_operator = [[0.7, [0.5, 0.3]], [[0.2, -0.6], -0.4]]";
    for (steps, lines) in [("90 t 90 t 90 t d", S_PLUS), 
      ("90 t 90 t 90 t d", TRIPLET), ("90 t 90 t d 90 t d", general), 
      ("t 90 t 180 t d", general), ("t d", general), ("t 90 t d", not_hermitian)]
    {
      let config = config(steps, lines);
      let multiplicity = config.central_spin_multiplicity.unwrap();
      // The largest difference, and the largest signal.
      let missing = |a_xz: f64, frequency: f64|{
        let mut tensors = tensors(multiplicity, a_xz);
        if a_xz == 0.0{
          // Secular for S = 1 as well.
          tensors.spin2_tensors.set(0, 0, SymmetricTensor3D::from([
                -5.0e9, 0.0, 0.0, -5.0e9, 0.0, 10.0e9]));
        }
        let (pathways, _) = pathways(&tensors, &config);
        let central_spin = build_central_spin_hamiltonian(&tensors).unwrap();
        let mut spin_ops = ClusterSpinOperators::new(central_spin.clone(), 
            &[2, 3], 2, &config).unwrap();
        spin_ops.set_rotating_frame(frequency, &central_spin.1, &[0,1]).unwrap();
        let mut rng = ChaCha20Rng::seed_from_u64(0);
        let states = SpinStates::generate(&mut rng, &tensors, &config).unwrap();
        let signal = |spin_ops: &ClusterSpinOperators, cluster: &[usize]| 
          gcce(cluster, &states, spin_ops, &tensors, &config).unwrap().unwrap();

        let mut difference = signal(&spin_ops, &[1]);
        let largest = difference.data.iter().map(|v| v.norm())
          .fold(0.0, f64::max);
        for pathway in pathways.iter(){
          spin_ops.set_pathway(pathway).unwrap();
          difference = &difference 
            - &pathway.element.add_conjugate(signal(&spin_ops, &[1]));
          // The bare signal is never zero, so the CCE is defined.
          for v in signal(&spin_ops, &[]).data.iter(){
            assert!((v.norm()/pathway.amplitude.norm() - 1.0).abs() < 1e-9);
          }
        }
        difference.data.iter().map(|v| v.norm()).fold(0.0, f64::max)/largest
      };
      for frequency in [0.0, 32.9e9]{
        let secular = missing(0.0, frequency);
        assert!(secular < 1e-9, "{} {}: {}", steps, lines, secular);
        let mixed = missing(3.0e6, frequency);
        assert!(mixed > 1e-9 && mixed < 1e-3, "{} {}: {}", steps, lines, mixed);
      }
    }
  }
  //----------------------------------------------------------------------------
}
