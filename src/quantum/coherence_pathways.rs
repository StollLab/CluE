//! Coherence transfer pathways of custom pulse sequences (gCCE and CCE).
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
//! not mix the levels of the central spin (plan_norm.md, Q37), as in CCE.
//!
//! `central_spin.coherence_transfer_pathways` selects pathways 
//! (`config::pathway_selection`). The number of pathways grows by about 4 with 
//! each π/2 pulse, so a selection must not list or propagate the others: the 
//! search follows only elements from which a row can be completed, and the sum of 
//! all pathways is propagated as one block for each element of the density matrix
//! (`ElementTransfers`).
use crate::clue_errors::CluEError;
use crate::config::{CentralSpinFrame,Config,DetectionOp};
use crate::config::pathway_selection::{
  DrivenLevels,
  PathwayEntry,
};
use crate::config::pulse_sequence::{
  PulseSequence,
  PulseStepSpecifier,
  number_detect_steps,
  steps_to_detection,
};
use crate::physical_constants::PI;
use crate::quantum::cluster_operators::{
  DetectionElement,
  SpinOp,
  get_detection_elements,
  get_spin_operator,
  is_hermitian,
};
use crate::quantum::pulse_sequences::{
  PI_OVER_2_PULSE_NAME,
  PI_PULSE_NAME,
  ideal_pulse,
};
use crate::quantum::tensors::HamiltonianTensors;
use crate::signal::zero_delay::{
  BareCentralSpin,
  ZeroDelay,
  calculate_zero_delay_amplitude,
  with_central_spin_of_method,
};

use ndarray::{Array2,s};
use ndarray_linalg::Norm;
use num_complex::Complex64;
use std::collections::{HashMap,HashSet};

type CxMat = Array2::<Complex64>;
// One value for each element [k, b] of the density matrix.
type ElementSet = Array2::<bool>;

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
  /// This function returns the amplitudes of the pathway, and of its mirror image
  /// if it is included.
  pub fn amplitudes(&self) -> impl Iterator<Item = Complex64>{
    let a = self.amplitude;
    std::iter::once(a)
      .chain(self.element.conjugate_ratio.map(|ratio| a.conj()*ratio))
  }
  //----------------------------------------------------------------------------
  /// This function returns the elements of the pathway for the terminal output,
  /// that of the initial state first if it is part of the pathway.
  pub fn label(&self) -> String{
    let elements = self.initial.iter().chain(self.after_pulses.iter())
      .map(|[k, b]| format!("[{}, {}]", k, b)).collect::<Vec::<String>>();
    let elements = if elements.is_empty(){
      let [b, k] = self.element.levels;
      format!("[{}, {}]", k, b)
    }else{
      elements.join(" -> ")
    };
    match self.element.conjugate_ratio{
      Some(_) => format!("{} and its mirror image", elements),
      None => elements,
    }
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
/// `ElementTransfers` holds which elements of the central-spin density matrix
/// the pathways with a bare signal go through. The sum of all these pathways
/// needs only one block of the cluster density matrix for each element, since 
/// the propagation is linear: blocks that arrive in the same element are added. 
/// The number of blocks is at most (2S + 1)², for any number of pathways.
#[derive(Debug,Clone,PartialEq)]
pub struct ElementTransfers{
  /// The elements of the initial state that are not zero.
  pub initial: Vec::<[usize;2]>,
  /// Those after the first pulse, for a sequence that starts with it.
  pub first: Vec::<[usize;2]>,
  /// The matrix of each pulse of the sequence, in the levels of the central 
  /// spin.
  pulses: Vec::<CxMat>,
}
impl ElementTransfers{
  //----------------------------------------------------------------------------
  /// This function returns the elements to which the pulse with the index 
  /// `pulse_index` transfers `element`.
  pub fn after_pulse(&self, pulse_index: usize, element: [usize;2]) 
    -> Vec::<[usize;2]>
  {
    let u = &self.pulses[pulse_index];
    elements_of(&ElementSet::from_shape_fn(u.dim(), |(m, n)| 
          is_transferred(u, element, [m, n])))
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `PathwayPropagation` is the part of a custom pulse sequence whose signal a 
/// gCCE cluster has, with the operators for the size of the cluster.
#[derive(Debug,Clone,PartialEq)]
pub enum PathwayPropagation<'a>{
  /// The whole sequence, without projections.
  Whole,
  /// One pathway.
  Pathway(PathwayProjectors<'a>),
  /// The sum of all pathways and `detect` steps, in blocks. `projectors` are 
  /// those onto each level.
  Blocks{
    transfers: &'a ElementTransfers, 
    projectors: Vec::<&'a CxMat>,
  },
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
  // The first elements of the density matrix (after the first pulse, or of the 
  // initial state) count as zero up to this absolute value.
  limit: f64,
  // The elements that each entry of the selected rows allows, or `None` if all 
  // pathways are used.
  rows: Option<Vec::<Vec::<ElementSet>>>,
}
impl PathwaySearch{
  //----------------------------------------------------------------------------
  /// This function prepares the search for the custom pulse sequence in `config`
  /// at the orientation to which `tensors` are rotated. `zero_delay` is that of 
  /// the whole sequence at this orientation; its tolerance decides which first
  /// elements count as zero.
  pub fn new(tensors: &HamiltonianTensors, zero_delay: &ZeroDelay, 
      config: &Config) -> Result<Self,CluEError>
  {
    let Some(PulseSequence::Custom(sequence)) = &config.pulse_sequence else{
      return Err(CluEError::NoPulseSequence);
    };
    let config = &with_central_spin_of_method(config)?;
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
    // Later weights are not tested: each π/2 pulse halves them, so a pathway of a 
    // long sequence would be lost.
    let detection_operator = central_spin.detection_operator()?;
    let limit = zero_delay.tolerance/detection_operator.norm();
    let dim = eigvecs.dim();
    let rows = match (&config.coherence_transfer_pathways, 
        config.driven_levels())
    {
      (Some(rows), Some(driven)) => Some(rows.iter()
          .map(|row| allowed_elements(row, dim, &driven)).collect()),
      (Some(_), None) => return Err(CluEError::NoCentralSpinTransition),
      (None, _) => None,
    };
    Ok(PathwaySearch{
      sequence: sequence.clone(),
      density_matrix: to_levels(&central_spin.density_matrix),
      pulses,
      elements: get_detection_elements(detection_operator, eigvecs, false),
      eigvecs: eigvecs.clone(),
      limit,
      rows,
    })
  }
  //----------------------------------------------------------------------------
  // This function returns the steps up to the `detect` step `detect_step`, and
  // for each row that applies to it, the index of the row and the elements after 
  // each pulse from which the rest of the row and a detected element can be
  // reached. Without a selection, there is one row, which allows everything.
  fn rows_of_step(&self, detect_step: usize) 
    -> (Vec::<PulseStepSpecifier>, Vec::<(usize,Vec::<ElementSet>)>)
  {
    let steps = steps_to_detection(&self.sequence, detect_step);
    let pulses = steps.iter().filter_map(|step| match step{
      PulseStepSpecifier::Pulse(name) => Some(&self.pulses[name]),
      _ => None,
    }).collect::<Vec::<&CxMat>>();
    let dim = self.density_matrix.dim();
    let everything = [vec![ElementSet::from_elem(dim, true); pulses.len()]];
    let rows: &[Vec::<ElementSet>] = match &self.rows{
      Some(rows) => rows,
      None => &everything,
    };

    let mut detected = ElementSet::from_elem(dim, false);
    for element in self.elements.iter(){
      let [b, k] = element.levels;
      detected[[k, b]] = true;
    }
    let rows = rows.iter().enumerate()
      .filter(|(_, row)| row.len() == pulses.len())
      .map(|(ii, row)| (ii, completable_elements(row, &pulses, &detected)))
      .collect();
    (steps, rows)
  }
  //----------------------------------------------------------------------------
  // This function returns the elements of `matrix` that do not count as zero.
  fn first_elements(&self, matrix: &CxMat) -> ElementSet{
    matrix.map(|weight| weight.norm() > self.limit)
  }
  //----------------------------------------------------------------------------
  /// This function returns the number of pathways that each selected row has at
  /// all its `detect` steps, with mirror images, without listing them. It 
  /// follows only the number of pathways in each element of the density matrix. 
  /// Without a selection, it is one number, that of all pathways.
  pub fn number_by_row(&self) -> Vec::<u128>{
    let mut numbers = vec![0u128; self.rows.as_ref().map_or(1, |r| r.len())];
    for detect_step in 0..number_detect_steps(&self.sequence){
      let (steps, rows) = self.rows_of_step(detect_step);
      for (ii, completable) in rows{
        numbers[ii] = numbers[ii].saturating_add(
            self.count(&steps, &completable));
      }
    }
    numbers
  }
  //----------------------------------------------------------------------------
  // This function returns the number of pathways through the elements 
  // `completable` (`rows_of_step()`) to the end of `steps`.
  fn count(&self, steps: &[PulseStepSpecifier], completable: &[ElementSet]) 
    -> u128
  {
    let as_counts = |set: ElementSet| set.map(|is_in| u128::from(*is_in));
    // The numbers are `None` until the first pulse or delay, as in 
    // `find_branches()`.
    let mut counts: Option<Array2::<u128>> = None;
    let mut allowed = completable.iter();
    for step in steps.iter(){
      match step{
        PulseStepSpecifier::Detect => (),
        PulseStepSpecifier::Pulse(name) => {
          let u = &self.pulses[name];
          let mut new = match counts{
            None => as_counts(self.first_elements(
                  &transform(u, &self.density_matrix))),
            Some(old) => {
              let mut new = Array2::<u128>::zeros(old.dim());
              for ((k, b), &count) in old.indexed_iter(){
                for ((m, n), sum) in new.indexed_iter_mut(){
                  if is_transferred(u, [k, b], [m, n]){
                    *sum = sum.saturating_add(count);
                  }
                }
              }
              new
            },
          };
          if let Some(allowed) = allowed.next(){
            new.zip_mut_with(allowed, |count, is_allowed| if !is_allowed{
              *count = 0;
            });
          }
          counts = Some(new);
        },
        PulseStepSpecifier::FixedDelay(..) | PulseStepSpecifier::FixedDelay2(..)
          | PulseStepSpecifier::TauDelay | PulseStepSpecifier::Tau2Delay
          | PulseStepSpecifier::InvTauDelay | PulseStepSpecifier::InvTau2Delay 
          => if counts.is_none(){
            counts = Some(as_counts(self.first_elements(&self.density_matrix)));
          },
      }
    }
    let counts = counts.unwrap_or_else(
        || as_counts(self.first_elements(&self.density_matrix)));
    self.elements.iter().fold(0u128, |sum, element|{
      let [b, k] = element.levels;
      sum.saturating_add(counts[[k, b]])
    })
  }
  //----------------------------------------------------------------------------
  /// This function returns `true` if two selected rows apply to the same 
  /// `detect` step. They can then have pathways in common, so that the sum of 
  /// `number_by_row()` is an upper limit.
  pub fn rows_can_overlap(&self) -> bool{
    self.rows.as_ref().is_some_and(|rows| rows.iter().enumerate()
        .any(|(ii, row)| rows[..ii].iter().any(|r| r.len() == row.len())))
  }
  //----------------------------------------------------------------------------
  /// This function returns the transfers for the sum of all pathways, whether or
  /// not they are selected.
  pub fn transfers(&self) -> ElementTransfers{
    let pulses = self.sequence.iter().filter_map(|step| match step{
      PulseStepSpecifier::Pulse(name) => Some(self.pulses[name].clone()),
      _ => None,
    }).collect::<Vec::<CxMat>>();
    let first = pulses.first().map_or(Vec::<[usize;2]>::new(), |u| 
        elements_of(&self.first_elements(&transform(u, &self.density_matrix))));
    ElementTransfers{
      initial: elements_of(&self.first_elements(&self.density_matrix)),
      first,
      pulses,
    }
  }
  //----------------------------------------------------------------------------
  /// This function lists the selected coherence transfer pathways for which the 
  /// bare central spin has a signal. Without a selection, their amplitudes add up
  /// to the zero-delay amplitude. Without mean fields, the bare signal of a pathway has the 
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
      let (steps, rows) = self.rows_of_step(detect_step);
      let mut of_step = Vec::<CoherencePathway>::new();
      // A pathway that matches several rows is used once.
      let mut known = HashSet::<(Option<[usize;2]>,Vec::<[usize;2]>,
          [usize;2])>::new();
      for branch in rows.iter()
        .flat_map(|(_, completable)| self.find_branches(&steps, completable))
      {
        let [k, b] = branch.last;
        let Some(element) = self.elements.iter().find(|e| e.levels == [b, k]) 
        else{
          continue;
        };
        if rows.len() > 1 
          && !known.insert((branch.initial, branch.after_pulses.clone(), 
                branch.last))
        {
          continue;
        }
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
  // This function follows the elements of the density matrix through `steps`, 
  // only through the elements `completable` (`rows_of_step()`) after the pulses. 
  // Delays do not mix the levels.
  fn find_branches(&self, steps: &[PulseStepSpecifier], 
      completable: &[ElementSet]) -> Vec::<Branch>
  {
    let first = |matrix: &CxMat, allowed: Option<&ElementSet>|
      -> Vec::<([usize;2],Complex64)>
    {
      elements_of(&self.first_elements(matrix)).into_iter()
        .filter(|element| allowed.is_none_or(|set| set[*element]))
        .map(|element| (element, matrix[element])).collect()
    };
    let initial = ||{
      first(&self.density_matrix, None).into_iter().map(|(last, weight)| 
          Branch{initial: Some(last), after_pulses: vec![], last, weight})
        .collect::<Vec::<Branch>>()
    };

    // The initial state has branches only once a delay separates it from the 
    // first pulse.
    let mut branches: Option<Vec::<Branch>> = None;
    let mut completable = completable.iter();
    for step in steps.iter(){
      match step{
        PulseStepSpecifier::Detect => (),
        PulseStepSpecifier::Pulse(name) => {
          let u = &self.pulses[name];
          let allowed = completable.next();
          branches = Some(match branches{
            None => first(&transform(u, &self.density_matrix), allowed)
              .into_iter().map(|(last, weight)| Branch{initial: None, 
                after_pulses: vec![last], last, weight}).collect(),
            Some(old) => old.iter().flat_map(|branch|{
              let [k, b] = branch.last;
              let transferred = ElementSet::from_shape_fn(u.dim(), |(m, n)|
                  is_transferred(u, [k, b], [m, n]) 
                  && allowed.is_none_or(|set| set[[m, n]]));
              elements_of(&transferred).into_iter().map(|[m, n]|{
                let mut after_pulses = branch.after_pulses.clone();
                after_pulses.push([m, n]);
                // w U|k⟩⟨b|U†.
                let weight = branch.weight*u[[m, k]]*u[[n, b]].conj();
                Branch{initial: branch.initial, after_pulses, last: [m, n], 
                  weight}
              }).collect::<Vec::<Branch>>()
            }).collect(),
          });
        },
        PulseStepSpecifier::FixedDelay(..) | PulseStepSpecifier::FixedDelay2(..)
          | PulseStepSpecifier::TauDelay | PulseStepSpecifier::Tau2Delay
          | PulseStepSpecifier::InvTauDelay | PulseStepSpecifier::InvTau2Delay 
          => if branches.is_none(){
            branches = Some(initial());
          },
      }
    }
    // Without a pulse or delay, the initial element is no part of the pathway.
    branches.unwrap_or_else(|| initial().into_iter()
        .map(|branch| Branch{initial: None, ..branch}).collect())
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//------------------------------------------------------------------------------
/// This function returns the zero-delay amplitude of the signal at the 
/// orientation to which `tensors` are rotated: that of the selected coherence
/// transfer pathways, or of the whole sequence if there is no selection.
pub fn calculate_signal_zero_delay(tensors: &HamiltonianTensors, 
    config: &Config) -> Result<ZeroDelay,CluEError>
{
  let whole = calculate_zero_delay_amplitude(tensors, config)?;
  if config.coherence_transfer_pathways.is_none(){
    return Ok(whole);
  }
  let pathways = PathwaySearch::new(tensors, &whole, config)?.list();
  Ok(zero_delay_of_pathways(&pathways))
}
//------------------------------------------------------------------------------
/// This function returns the zero-delay amplitude of the selected `pathways`.
pub fn zero_delay_of_pathways(pathways: &[CoherencePathway]) -> ZeroDelay{
  ZeroDelay::from_pathways(pathways.iter().flat_map(|p| p.amplitudes()))
}
//------------------------------------------------------------------------------
/// This function returns the elements of the density matrix that the cluster 
/// method detects, for gCCE with `central_spin.detection_operator` and for CCE 
/// the coherence of `central_spin.transition`, as far as they are known from
/// `config`. If they can depend on the orientation, all elements are returned. It
/// returns `None` if a setting is missing or invalid.
pub(crate) fn detected_elements(config: &Config) -> Option<ElementSet>{
  let dim = config.central_spin_multiplicity.filter(|&m| m >= 2)?;
  let transition = config.central_spin_transition.filter(|[i, j]| i != j 
      && *i.max(j) < dim)?;
  let config = &with_central_spin_of_method(config).ok()?;
  let is_zeeman = config.central_spin_frame == Some(CentralSpinFrame::Zeeman);

  // The elements D_bk of the detection operator, between levels. In the eigen 
  // frame, the matrix index i is the level m-1-i.
  let in_eigen_frame = |mat: &CxMat|{
    let norm = mat.norm();
    mat.slice(s![..;-1, ..;-1]).map(|d| d.norm() > ZERO_TRANSFER*norm)
  };
  let everything = ElementSet::from_elem((dim, dim), true);
  let operator = match config.detection_operator.as_ref()?{
    DetectionOp::Transition(i, j) => {
      let mut operator = ElementSet::from_elem((dim, dim), false);
      *operator.get_mut([*i, *j])? = true;
      operator
    },
    DetectionOp::Matrix(mat) if mat.dim() != (dim, dim) => return None,
    DetectionOp::Matrix(_) if is_zeeman => everything,
    DetectionOp::Matrix(mat) => in_eigen_frame(mat),
    DetectionOp::S(sop) if is_zeeman => {
      // The resonant part of a transverse operator is between the two levels of 
      // `transition`.
      let minus = config.driven_levels()?.minus;
      let [i, j] = transition;
      let is_detected = |[k, b]: [usize;2]| match sop{
        SpinOp::Sp => [k, b] == minus,
        SpinOp::Sm => [b, k] == minus,
        SpinOp::Sx | SpinOp::Sy => [k, b] == [i, j] || [k, b] == [j, i],
        SpinOp::S2 => k == b,
        _ => true,
      };
      ElementSet::from_shape_fn((dim, dim), |(b, k)| is_detected([k, b]))
    },
    DetectionOp::S(sop) => in_eigen_frame(&get_spin_operator(dim, sop)),
  };
  // D_bk detects [k, b].
  Some(operator.reversed_axes())
}
//------------------------------------------------------------------------------
/// This function returns `true` if the pulses in `steps` can transfer some 
/// element of the density matrix through the entries of `row` to one of the 
/// `detected` elements. The ideal pulses act on the levels of `transition`, so 
/// this does not depend on the orientation. It is also `true` for an unknown 
/// pulse, which is an error of the run.
pub(crate) fn row_can_be_completed(row: &[PathwayEntry], 
    steps: &[PulseStepSpecifier], driven: &DrivenLevels, detected: &ElementSet) 
  -> bool
{
  let (dim, _) = detected.dim();
  let mut pulses = Vec::<CxMat>::with_capacity(row.len());
  for step in steps.iter(){
    let PulseStepSpecifier::Pulse(name) = step else{
      continue;
    };
    let angle = match name.as_str(){
      PI_OVER_2_PULSE_NAME => 0.5*PI,
      PI_PULSE_NAME => PI,
      _ => return true,
    };
    // ideal_pulse() places level l at the matrix index m-1-l.
    let pulse = ideal_pulse(&SpinOp::Sy, angle, dim, 
        &[driven.lower, driven.upper]);
    pulses.push(pulse.slice(s![..;-1, ..;-1]).to_owned());
  }
  let completable = completable_elements(
      &allowed_elements(row, detected.dim(), driven), 
      &pulses.iter().collect::<Vec::<&CxMat>>(), detected);
  completable.first().unwrap_or(detected).iter().any(|is_in| *is_in)
}
//------------------------------------------------------------------------------
// This function returns the elements that each entry of `row` allows, for a 
// density matrix with the dimensions `dim`.
fn allowed_elements(row: &[PathwayEntry], dim: (usize,usize), 
    driven: &DrivenLevels) -> Vec::<ElementSet>
{
  row.iter().map(|entry| ElementSet::from_shape_fn(dim, 
        |(k, b)| entry.allows([k, b], driven))).collect()
}
//------------------------------------------------------------------------------
// This function returns, for each of `pulses`, the `allowed` elements after it 
// from which the later pulses can transfer the density matrix, through allowed 
// elements, to one of the `detected` elements.
fn completable_elements(allowed: &[ElementSet], pulses: &[&CxMat], 
    detected: &ElementSet) -> Vec::<ElementSet>
{
  let mut completable = allowed.to_vec();
  let Some(last) = completable.last_mut() else{
    return completable;
  };
  last.zip_mut_with(detected, |is_in, is_detected| *is_in &= *is_detected);
  for ii in (1..allowed.len()).rev(){
    let targets = elements_of(&completable[ii]);
    for ((k, b), is_in) in completable[ii - 1].indexed_iter_mut(){
      *is_in &= targets.iter().any(|target| 
          is_transferred(pulses[ii], [k, b], *target));
    }
  }
  completable
}
//------------------------------------------------------------------------------
// This function returns the elements in `set`.
fn elements_of(set: &ElementSet) -> Vec::<[usize;2]>{
  set.indexed_iter().filter(|(_, is_in)| **is_in)
    .map(|((k, b), _)| [k, b]).collect()
}
//------------------------------------------------------------------------------
// This function returns `true` if the pulse `u` transfers the element [k, b] of 
// the density matrix to [m, n]: ⟨m|U|k⟩⟨b|U†|n⟩ is not zero.
fn is_transferred(u: &CxMat, [k, b]: [usize;2], [m, n]: [usize;2]) -> bool{
  (u[[m, k]]*u[[n, b]]).norm() > ZERO_TRANSFER
}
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
  use crate::cluster_methods::cce::{cce,gcce};
  use crate::config::ClusterMethod;
  use crate::io::FromTOMLString;
  use crate::quantum::cluster_operators::ClusterSpinOperators;
  use crate::quantum::general_spin_hamiltonian::build_central_spin_hamiltonian;
  use crate::quantum::rotating_frame::{cce_pathway_phase,resonance_frequency};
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
  // `steps` are "90" and "180" for pulses, "t" and "t2" for τ and τ2, numbers 
  // for fixed delays, and "d" for a `detect` step.
  fn config(steps: &str, central_spin: &str) -> Config{
    let sequence = steps.split(' ').map(|step| match step{
      "90" => r#"["pulse","pi/2"]"#,
      "180" => r#"["pulse","pi"]"#,
      "t" => r#"["delay","tau"]"#,
      "-t" => r#"["delay","-tau"]"#,
      "3" => r#"["delay",3]"#,
      "-2" => r#"["delay",-2]"#,
      "t2" => r#"["delay2","tau2"]"#,
      "-t2" => r#"["delay2","-tau2"]"#,
      "-3" => r#"["delay",-3]"#,
      "-2@1" => r#"["delay2",-2,1]"#,
      "2@1" => r#"["delay2",2,1]"#,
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
    assert_eq!(search.number_by_row(), 
        [pathways.iter().map(|p| p.number() as u128).sum::<u128>()]);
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
      assert_eq!(search.number_by_row(), [2*4u128.pow(n as u32 - 2)]);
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
  // A central spin whose levels the bath mixes, for each kind of sequence, state,
  // and detection operator that changes the pathways.
  const GENERAL: &str = "density_matrix = [[0.3, [0.1, 0.2]], [[0.1, -0.2], 0.7]]
detection_operator = [[0.7, [0.5, 0.3]], [[0.2, -0.6], -0.4]]";
  const GENERAL_TRIPLET: &str = "multiplicity = 3\ntransition = [0, 1]
density_matrix = [[0.2, 0.1, [0.0, 0.1]], [0.1, 0.3, 0.05], [[0.0, -0.1], 0.05, \
0.5]]
detection_operator = [[0.7, 0.3, 0.1], [0.2, -0.4, [0.1, 0.5]], [0.3, 0.1, 0.2]]";
  const SEQUENCES: [(&str,&str); 9] = [
    ("90 t 90 t 90 t d", S_PLUS), 
    ("90 t 90 t 90 t 90 t 90 t d", S_PLUS), 
    ("90 t 90 t 90 t 90 t 90 t d", TRIPLET), 
    ("90 t 90 t d 90 t d", GENERAL), 
    ("90 t 90 t d 180 t 90 t d", GENERAL_TRIPLET), 
    ("t 90 t 180 t 90 t d", GENERAL), 
    ("t 90 t 90 t d", GENERAL_TRIPLET), 
    ("d 90 t d", GENERAL), 
    ("t d 90 90 t d", GENERAL),
  ];
  //----------------------------------------------------------------------------
  // The CCE signal of a cluster, with the amplitude and the phase of the pathway,
  // is that of gCCE, which has the central spin in the cluster. They are equal 
  // without the element A_xz, and otherwise up to terms of the order of 
  // A_xz/ν_e. CCE ignores the detection operator, the density matrix, and the
  // frame of the input.
  #[test]
  fn test_cce_gives_the_pathways_of_gcce(){
    let triplet = "multiplicity = 3\ntransition = [1, 2]";
    for steps in ["90 t d", "90 t 180 t d", "90 3 90 t 90 3 d", 
      "90 t 90 t2 d 90 -2 180 t d", "t 90 2@1 90 -t2 90 -t 3 d"]
    {
      for (lines, multiplicity, transition) in [
        ("transition = [0, 1]", 2, [0,1]),
        ("transition = [1, 0]", 2, [1,0]), (triplet, 3, [1,2])]
      {
        for (a_xz, drop, frequency) in [(0.0, true, 32.9e9), (0.0, false, 0.0),
          (3.0e6, true, 0.0), (3.0e6, false, 32.9e9)]
        {
          let name = format!("{} {:?} {} {}", steps, transition, a_xz, drop);
          let with_time_axes = |mut config: Config|{
            config.number_timepoints = vec![4, 3];
            // The central spin must not make whole turns in these steps, or the
            // test does not see its phase.
            config.tau_increments = vec![1.317e-7, 2.131e-7];
            config.number_timepoints2 = vec![2, 2];
            config.tau2_increments = vec![0.723e-7, 1.919e-7];
            config.drop_unpolarized_density_matrix = Some(drop);
            config.set_tau_axis().unwrap();
            config
          };
          let [i, j] = transition;
          let gcce_config = with_time_axes(config(steps, &format!(
                "{}\ndetection_operator = [{}, {}]\n\
density_matrix = \"thermal\"", lines, j, i)));
          let mut cce_config = with_time_axes(config(steps, &format!(
                "{}\ndetection_operator = \"Sx\"\ndensity_matrix = \"Sx\"\n\
frame = \"zeeman\"", lines)));
          cce_config.cluster_method = Some(ClusterMethod::CCE);

          let mut tensors = tensors(multiplicity, a_xz);
          // A low nuclear frequency, for a deep modulation by A_xz.
          tensors.spin1_tensors.set(1, Vector3D::from([0.0, 0.0, -3.0e6]));
          if multiplicity > 2{
            tensors.spin2_tensors.set(0, 0, SymmetricTensor3D::from([
                  -5.0e9, 0.0, 0.0, -5.0e9, 0.0, 10.0e9]));
          }
          let (of_gcce, a) = pathways(&tensors, &gcce_config);
          let (of_cce, a_cce) = pathways(&tensors, &cce_config);
          assert_eq!(a, a_cce, "{}", name);
          assert_eq!(of_gcce, of_cce, "{}", name);
          assert!(!of_cce.is_empty(), "{}", name);

          let central_spin = build_central_spin_hamiltonian(&tensors).unwrap();
          let resonance = resonance_frequency(&central_spin.0, &transition);
          let mut gcce_ops = ClusterSpinOperators::new(central_spin.clone(), 
              &[2, 3], 2, &gcce_config).unwrap();
          gcce_ops.set_rotating_frame(frequency, &central_spin.1, &transition)
            .unwrap();
          let mut cce_ops = ClusterSpinOperators::new(
              (ndarray::Array1::zeros(1), CxMat::eye(1)), &[2, 3], 1, 
              &cce_config).unwrap();
          let mut rng = ChaCha20Rng::seed_from_u64(0);
          let states = SpinStates::generate(&mut rng, &tensors, &gcce_config)
            .unwrap();

          let mut largest_decay = 0.0f64;
          for pathway in of_cce.iter(){
            gcce_ops.set_pathway(pathway).unwrap();
            cce_ops.set_pathway(pathway).unwrap();
            let bare = cce_pathway_phase(resonance, frequency, pathway, 
                &cce_config).unwrap().scale(pathway.amplitude);
            for cluster in [&[][..], &[1]]{
              let signal = cce(cluster, &states, &cce_ops, &tensors, &cce_config)
                .unwrap().unwrap();
              let expected = gcce(cluster, &states, &gcce_ops, &tensors, 
                  &gcce_config).unwrap().unwrap();
              assert_eq!(signal.data.len(), 7*4);
              let error = (&(&signal*&bare) - &expected).data.iter()
                .map(|v| v.norm()).fold(0.0, f64::max)/pathway.amplitude.norm();
              let limit = if a_xz == 0.0 || cluster.is_empty(){ 1e-8 }
                else{ 2e-3 };
              assert!(error < limit, "{} {}: {}", name, pathway.name(), error);
              largest_decay = signal.data.iter().map(|v| (v - 1.0).norm())
                .fold(largest_decay, f64::max);
            }
          }
          // The bath contributes. Without A_xz, a Hahn echo refocuses it.
          assert!(a_xz == 0.0 || largest_decay > 0.1, "{}: {}", name, 
              largest_decay);
        }
      }
    }
  }
  //----------------------------------------------------------------------------
  // A delay followed by its inverse changes nothing. This does not compare the two
  // methods, which use the same loop over the delays 
  // (`general_spin_hamiltonian::propagate_sequence_state()`), so an error there
  // shows here. The delay alone changes the signal.
  #[test]
  fn test_inverse_delays(){
    for method in [ClusterMethod::CCE, ClusterMethod::GCCE]{
      let signal = |steps: &str| -> Vec::<Complex64>{
        let mut config = config(steps, 
            "detection_operator = [1, 0]\ndensity_matrix = \"thermal\"");
        config.cluster_method = Some(method.clone());
        config.number_timepoints = vec![4, 3];
        config.tau_increments = vec![1.317e-7, 2.131e-7];
        config.number_timepoints2 = vec![2, 2];
        config.tau2_increments = vec![0.723e-7, 1.919e-7];
        config.set_tau_axis().unwrap();
        let mut tensors = tensors(2, 3.0e6);
        tensors.spin1_tensors.set(1, Vector3D::from([0.0, 0.0, -3.0e6]));
        let (list, _) = pathways(&tensors, &config);
        assert_eq!(list.len(), 1);
        let central_spin = build_central_spin_hamiltonian(&tensors).unwrap();
        let resonance = resonance_frequency(&central_spin.0, &[0,1]);
        let is_cce = method == ClusterMethod::CCE;
        // The clusters of CCE do not contain the central spin.
        let hamiltonian = if is_cce{ 
          (ndarray::Array1::zeros(1), CxMat::eye(1)) 
        }else{ 
          central_spin.clone() 
        };
        let mut ops = ClusterSpinOperators::new(hamiltonian, &[2, 3], 2, &config)
          .unwrap();
        if !is_cce{
          ops.set_rotating_frame(32.9e9, &central_spin.1, &[0,1]).unwrap();
        }
        ops.set_pathway(&list[0]).unwrap();
        let mut rng = ChaCha20Rng::seed_from_u64(0);
        let states = SpinStates::generate(&mut rng, &tensors, &config).unwrap();
        if is_cce{
          let bare = cce_pathway_phase(resonance, 32.9e9, &list[0], &config)
            .unwrap().scale(list[0].amplitude);
          (&cce(&[1], &states, &ops, &tensors, &config).unwrap().unwrap()
            *&bare).data
        }else{
          gcce(&[1], &states, &ops, &tensors, &config).unwrap().unwrap().data
        }
      };
      let largest = |a: &[Complex64], b: &[Complex64]| a.iter().zip(b.iter())
        .map(|(v, w)| (v - w).norm()).fold(0.0, f64::max)/b[0].norm();
      let reference = signal("90 3 d");
      for (forward, back) in [("t", "-t"), ("t2", "-t2"), ("3", "-3"), 
        ("2@1", "-2@1")]
      {
        let there_and_back = signal(&format!("90 3 {} {} d", forward, back));
        let error = largest(&there_and_back, &reference);
        let change = largest(&signal(&format!("90 3 {} d", forward)), &reference);
        assert!(error < 1e-8 && change > 0.1, "{:?} {}: {} {}", method, 
            forward, error, change);
      }
    }
  }
  //----------------------------------------------------------------------------
  // CCE has only the two levels of `transition`.
  #[test]
  fn test_cce_pathway_with_another_level(){
    let config = config("90 t d", TRIPLET);
    let (mut pathways, _) = pathways(&tensors(3, 0.0), &config);
    pathways[0].after_pulses[0] = [2, 1];
    assert_eq!(cce_pathway_phase(33.0e9, 0.0, &pathways[0], &config)
        .unwrap_err(), CluEError::PathwayLevelNotInTransition(2, [0, 1]));
  }
  //----------------------------------------------------------------------------
  // One block for each element of the density matrix gives the sum over the 
  // single pathways, in the lab and the rotating frame.
  #[test]
  fn test_blocks_give_the_sum_of_the_pathways(){
    for (steps, lines) in SEQUENCES{
      let config = config(steps, lines);
      let tensors = tensors(config.central_spin_multiplicity.unwrap(), 3.0e6);
      let zero_delay = calculate_zero_delay_amplitude(&tensors, &config)
        .unwrap();
      let search = PathwaySearch::new(&tensors, &zero_delay, &config).unwrap();
      let central_spin = build_central_spin_hamiltonian(&tensors).unwrap();
      for frequency in [0.0, 32.9e9]{
        let mut spin_ops = ClusterSpinOperators::new(central_spin.clone(), 
            &[2, 3], 2, &config).unwrap();
        spin_ops.set_rotating_frame(frequency, &central_spin.1, &[0,1]).unwrap();
        let mut rng = ChaCha20Rng::seed_from_u64(0);
        let states = SpinStates::generate(&mut rng, &tensors, &config).unwrap();
        let signal = |spin_ops: &ClusterSpinOperators| 
          gcce(&[1], &states, spin_ops, &tensors, &config).unwrap().unwrap();

        spin_ops.set_sum_of_pathways(search.transfers());
        let blocks = signal(&spin_ops);
        let largest = blocks.data.iter().map(|v| v.norm()).fold(0.0, f64::max);
        let mut difference = blocks;
        for pathway in search.list().iter(){
          spin_ops.set_pathway(pathway).unwrap();
          difference = &difference 
            - &pathway.element.add_conjugate(signal(&spin_ops));
        }
        let error = difference.data.iter().map(|v| v.norm())
          .fold(0.0, f64::max)/largest;
        assert!(error < 1e-12, "{} {} {}: {}", steps, lines, frequency, error);
      }
    }
  }
  //----------------------------------------------------------------------------
  // The search follows only elements from which a row can be completed. It finds
  // the pathways that a filter of the whole list keeps, each once.
  #[test]
  fn test_selected_pathways_are_those_of_a_filter(){
    use PathwayEntry::*;
    // Selections for 0, 1, 2, ... pulses use the beginnings of these rows.
    let selections: [&[[PathwayEntry;5]]; 6] = [
      &[[Any; 5]],
      &[[Plus, Population, Minus, Any, Minus]],
      // Overlapping rows.
      &[[Any, Upper, Any, Any, Any], [Plus, Any, Any, Any, Minus]],
      &[[Element([1,0]), Lower, Minus, Any, Any], [Any; 5], [Any; 5]],
      &[[Minus, Minus, Minus, Any, Any], [Any, Plus, Element([1,1]), Any, Any]],
      // No branch of this row can be completed for "S+".
      &[[Any, Any, Any, Any, Plus]],
    ];
    for (steps, lines) in SEQUENCES{
      let mut config = config(steps, lines);
      let tensors = tensors(config.central_spin_multiplicity.unwrap(), 0.0);
      let zero_delay = calculate_zero_delay_amplitude(&tensors, &config)
        .unwrap();
      // Without mirror images, which are joined only if both are selected.
      let list = |config: &Config|{
        let search = PathwaySearch::new(&tensors, &zero_delay, config).unwrap();
        let number = search.number_by_row().iter().sum::<u128>();
        let mut pathways = Vec::new();
        for pathway in search.list(){
          let [b, k] = pathway.element.levels;
          let mirror = |[k, b]: [usize;2]| [b, k];
          let after = pathway.after_pulses.clone();
          let amplitudes = pathway.amplitudes().collect::<Vec::<_>>();
          if let Some(a) = amplitudes.get(1){
            pathways.push((pathway.detect_step, pathway.initial.map(mirror),
                after.iter().copied().map(mirror).collect(), [b, k], *a));
          }
          pathways.push((pathway.detect_step, pathway.initial, after, [k, b], 
                amplitudes[0]));
        }
        pathways.sort_by_key(|p| (p.0, p.1, p.2.clone(), p.3));
        (pathways, number, search.rows_can_overlap(), search)
      };
      let (all, number, _, _) = list(&config);
      assert_eq!(number, all.len() as u128);
      let driven = config.driven_levels().unwrap();

      let mut lengths = all.iter().map(|p| p.2.len()).collect::<Vec::<_>>();
      lengths.sort();
      lengths.dedup();
      for selection in selections.iter(){
        let rows = lengths.iter().flat_map(|n| selection.iter()
            .map(|row| row[..*n].to_vec())).collect::<Vec::<_>>();
        let expected = all.iter().filter(|p| rows.iter().any(|row| 
              row.len() == p.2.len() && row.iter().zip(p.2.iter())
              .all(|(entry, element)| entry.allows(*element, &driven))))
          .cloned().collect::<Vec::<_>>();
        config.coherence_transfer_pathways = Some(rows);
        let (selected, number, can_overlap, search) = list(&config);
        let name = format!("{} {} {:?}", steps, lines, selection);
        assert_eq!(selected.len(), expected.len(), "{}", name);
        for (p, q) in selected.iter().zip(expected.iter()){
          assert_eq!((p.0, p.1, &p.2, p.3), (q.0, q.1, &q.2, q.3), "{}", name);
          assert!((p.4 - q.4).norm() < 1e-14, "{}", name);
        }
        assert!(number >= selected.len() as u128, "{}", name);
        assert!(can_overlap || number == selected.len() as u128, "{}", name);
        // Every branch ends as a pathway.
        for step in 0..number_detect_steps(&search.sequence){
          let (steps, rows) = search.rows_of_step(step);
          for (_, completable) in rows.iter().filter(|(_, r)| !r.is_empty()){
            for branch in search.find_branches(&steps, completable){
              let [k, b] = branch.last;
              assert!(search.elements.iter().any(|e| e.levels == [b, k]), "{}", 
                  name);
            }
          }
        }
        let zero_delay = calculate_signal_zero_delay(&tensors, &config).unwrap();
        let sum = expected.iter().map(|p| p.4).sum::<Complex64>();
        assert!((zero_delay.amplitude - sum).norm() < 1e-13, "{}", name);
      }
    }
  }
  //----------------------------------------------------------------------------
  // One of the 2·4^28 pathways of 30 π/2 pulses. Its amplitude is a coherence of 
  // half the polarization, halved by each later pulse. It is far below the 
  // tolerance for the whole sequence, but not negligible.
  #[test]
  fn test_selected_pathway_of_a_long_sequence(){
    let tensors = tensors(2, 0.0);
    let mut config = config(&format!("{}d", "90 t ".repeat(30)), S_PLUS);
    let whole = calculate_zero_delay_amplitude(&tensors, &config).unwrap();
    let mut row = vec![PathwayEntry::Upper; 30];
    row[0] = PathwayEntry::Plus;
    row[29] = PathwayEntry::Minus;
    config.coherence_transfer_pathways = Some(vec![row]);
    let search = PathwaySearch::new(&tensors, &whole, &config).unwrap();
    assert_eq!(search.number_by_row(), [1]);
    assert_eq!(search.list().len(), 1);

    let selected = calculate_signal_zero_delay(&tensors, &config).unwrap();
    let polarization = search.density_matrix[[0,0]] 
      - search.density_matrix[[1,1]];
    let expected = 0.5*polarization.norm()*0.5f64.powi(29);
    assert!((selected.amplitude.norm()/expected - 1.0).abs() < 1e-12, "{} {}", 
        selected.amplitude, expected);
    assert!(expected < whole.tolerance && !selected.is_negligible());
  }
  //----------------------------------------------------------------------------
}
