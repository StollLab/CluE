//! Warnings about matrix elements of the detection operator (`DetectionElement`)
//! and coherence transfer pathways (`CoherencePathway`) whose cluster correlation
//! expansion is undefined or can diverge.
//!
//! They are found at each orientation, and are saved in the record of the
//! output directory (`Manifest::warnings`) when the orientation finishes. 
//! They are printed once, at the end of a run, so that a run that loads saved
//! signals prints them as well.
use crate::clue_println;
use crate::quantum::cluster_operators::DetectionElement;
use crate::signal::zero_delay::ZeroDelay;

use serde::{Serialize,Deserialize};

// The estimated signal of the dropped pathways is reported above this fraction of
// the zero-delay amplitude. It is a choice, not a derived limit (plan_norm.md, 
// Q37).
const DROPPED_SIGNAL_LIMIT: f64 = 1e-3;

/// `ElementProblem` is what an `ElementWarning` is about.
#[derive(Debug,Clone,Copy,PartialEq,Serialize,Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ElementProblem{
  /// The bare central spin has no signal in the elements, so they are left out.
  LeftOut,
  /// The signal of the bare central spin is very small, but not zero. The
  /// elements are calculated.
  SmallBareSignal,
  /// Custom pulse sequences: pathways without a signal of the bare central spin
  /// are dropped. There are no levels, and the text is printed only if the 
  /// estimated signal is above `DROPPED_SIGNAL_LIMIT`.
  DroppedPathways,
}

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `ElementWarning` holds the matrix elements with the same problem, at any
/// orientation of any instance and structure.
#[derive(Debug,Clone,PartialEq,Serialize,Deserialize)]
pub struct ElementWarning{
  pub problem: ElementProblem,
  /// The levels [i, j] of the elements (0 = ground state).
  pub levels: Vec::<[usize;2]>,
  /// For `LeftOut`, the largest |signal| of the elements in a cluster of size 
  /// 1, at any time point, in the units of the raw signal, and for 
  /// `DroppedPathways` that of the sum of the dropped pathways. It is `None` if
  /// there are no such clusters.
  #[serde(default, skip_serializing_if = "Option::is_none")]
  pub largest_cluster_signal: Option<f64>,
  /// For `DroppedPathways` with selected pathways 
  /// (`central_spin.coherence_transfer_pathways`), the largest ratio of the 
  /// estimated signal to the zero-delay amplitude of the whole pulse sequence at 
  /// the same orientation, or to its scale if the amplitude is negligible. The 
  /// saved amplitude is that of the selected pathways, which can be much smaller
  /// (plan_norm.md, Q43).
  #[serde(default, skip_serializing_if = "Option::is_none")]
  pub ratio_to_whole_sequence: Option<f64>,
}
impl ElementWarning{
  //----------------------------------------------------------------------------
  /// This function returns the warning for `elements`, or `None` if there are
  /// none.
  pub fn new(problem: ElementProblem, elements: &[DetectionElement],
      largest_cluster_signal: Option<f64>) -> Option<Self>
  {
    if elements.is_empty(){
      return None;
    }
    let mut levels = Vec::<[usize;2]>::new();
    for element in elements.iter(){
      let [i, j] = element.levels;
      levels.push([i, j]);
      if element.conjugate_ratio.is_some(){
        levels.push([j, i]);
      }
    }
    Some(ElementWarning{problem, levels, largest_cluster_signal, 
      ratio_to_whole_sequence: None})
  }
  //----------------------------------------------------------------------------
  /// This function returns the record of the estimated signal of all dropped 
  /// pathways. `whole_sequence` is the zero-delay amplitude of the whole pulse 
  /// sequence at the orientation if pathways are selected.
  pub fn dropped_pathways(largest_cluster_signal: f64, 
      whole_sequence: Option<&ZeroDelay>) -> Self
  {
    ElementWarning{
      problem: ElementProblem::DroppedPathways,
      levels: Vec::<[usize;2]>::new(),
      largest_cluster_signal: Some(largest_cluster_signal),
      ratio_to_whole_sequence: whole_sequence.map(|v0| reference(v0).0)
        .filter(|reference| *reference > 0.0)
        .map(|reference| largest_cluster_signal/reference),
    }
  }
  //----------------------------------------------------------------------------
  /// This function adds this warning to `warnings`, which holds at most one 
  /// for each problem: the levels are united, and the larger signal and ratio are 
  /// kept.
  pub fn merge_into(self, warnings: &mut Vec::<ElementWarning>){
    let Some(known) = warnings.iter_mut().find(|w| w.problem == self.problem) 
    else{
      warnings.push(self);
      return;
    };
    for levels in self.levels{
      if !known.levels.contains(&levels){
        known.levels.push(levels);
      }
    }
    // `None` is less than every `Some`.
    if self.largest_cluster_signal > known.largest_cluster_signal{
      known.largest_cluster_signal = self.largest_cluster_signal;
    }
    if self.ratio_to_whole_sequence > known.ratio_to_whole_sequence{
      known.ratio_to_whole_sequence = self.ratio_to_whole_sequence;
    }
  }
  //----------------------------------------------------------------------------
  /// This function returns the text of the warning. The size of the signal is 
  /// given relative to the zero-delay amplitude `v0` of the averaged signal,
  /// or to its scale if it is negligible, and with selected pathways as
  /// `ratio_to_whole_sequence`. It returns `None` if the signal of the
  /// dropped pathways is small.
  pub fn text(&self, v0: &ZeroDelay) -> Option<String>{
    let size = self.size_text(v0);
    let labels = self.levels.iter().map(|[i, j]| format!("[{}, {}]", i, j))
      .collect::<Vec::<String>>();
    let labels = match labels.as_slice(){
      [first @ .., last] if !first.is_empty() 
        => format!("{} and {}", first.join(", "), last),
      _ => labels.join(", "),
    };
    let elements = format!("the matrix elements {} of \
central_spin.detection_operator (between energy levels, 0 = ground state)", 
      labels);

    let text = match self.problem{
      ElementProblem::LeftOut => format!("{} have no signal without a bath, so \
their cluster correlation expansion is undefined, and they are left out. This \
is exact unless the bath mixes the levels of the central spin{}", elements, 
        size),
      ElementProblem::SmallBareSignal => format!("{} have a very small signal \
without a bath. Every cluster signal is divided by it, so their cluster \
correlation expansion can diverge. Compare the signals of different orders", 
        elements),
      ElementProblem::DroppedPathways => {
        let is_small = match self.ratio_to_whole_sequence{
          Some(ratio) => ratio <= DROPPED_SIGNAL_LIMIT,
          None => {
            let limit = DROPPED_SIGNAL_LIMIT*reference(v0).0;
            self.largest_cluster_signal.is_none_or(|size| size <= limit)
          },
        };
        if is_small{
          return None;
        }
        format!("the coherence transfer pathways without a signal of the \
central spin alone are dropped, since their cluster correlation expansion is \
undefined, but the bath mixes the levels of the central spin during the delays \
and gives them a signal{}", size)
      },
    };
    Some(text)
  }
  //----------------------------------------------------------------------------
  // This function returns the sentence about the size of the left-out signal.
  fn size_text(&self, v0: &ZeroDelay) -> String{
    if let Some(ratio) = self.ratio_to_whole_sequence{
      return format!(". Estimated size: for the whole pulse sequence, the bath \
spins of one cluster of size 1 give a dropped signal of up to {:.1e} of the \
zero-delay amplitude of the whole sequence. This shows how strongly the bath \
mixes the levels, and is not the error of the selected pathways", ratio);
    }
    let (reference, name) = reference(v0);
    match self.largest_cluster_signal{
      Some(size) if reference > 0.0 => format!(". Estimated size: the bath \
spins of one cluster of size 1 give a left-out signal of up to {:.1e} of {}. \
This is not the sum over the bath, which can be larger", size/reference, name),
      _ => String::new(),
    }
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//------------------------------------------------------------------------------
// This function returns the reference of the size of a signal, and its name.
fn reference(v0: &ZeroDelay) -> (f64, &'static str){
  if v0.is_negligible(){
    (v0.scale(), "the largest possible amplitude (the zero-delay amplitude \
is zero)")
  }else{
    (v0.amplitude.norm(), "the zero-delay amplitude")
  }
}
//------------------------------------------------------------------------------
/// This function prints the warnings of an output, whose averaged signal has
/// the zero-delay amplitude `v0`.
pub fn print_element_warnings(warnings: &[ElementWarning], v0: &ZeroDelay){
  for text in warnings.iter().filter_map(|warning| warning.text(v0)){
    clue_println!("Warning: {}.", text);
  }
}
//------------------------------------------------------------------------------


#[cfg(test)]
mod tests{
  use super::*;
  use num_complex::Complex64;
  //----------------------------------------------------------------------------
  // One warning for each problem, with all levels and the largest signal. An
  // orientation without an estimate does not remove one.
  #[test]
  fn test_merged_warnings(){
    let left_out = |levels: &[[usize;2]], size| ElementWarning{
      problem: ElementProblem::LeftOut, levels: levels.to_vec(), 
      largest_cluster_signal: size, ratio_to_whole_sequence: None};
    let small = ElementWarning{problem: ElementProblem::SmallBareSignal, 
      levels: vec![[1,0]], largest_cluster_signal: None, 
      ratio_to_whole_sequence: None};

    let mut warnings = Vec::<ElementWarning>::new();
    for warning in [left_out(&[[2,1]], Some(2e-3)), small.clone(), 
      left_out(&[[2,1],[1,2]], Some(4e-3)), left_out(&[[2,0]], Some(1e-3)), 
      left_out(&[[2,1]], None)]
    {
      warning.merge_into(&mut warnings);
    }
    assert_eq!(warnings, 
        [left_out(&[[2,1],[1,2],[2,0]], Some(4e-3)), small]);

    // Relative to |a| = 0.5, or to the scale 1 if a is negligible.
    let v0 = |re: f64| ZeroDelay{amplitude: Complex64{re, im: 0.0}, 
      tolerance: 1e-6};
    let text = warnings[0].text(&v0(-0.5)).unwrap();
    assert!(text.contains("elements [2, 1], [1, 2] and [2, 0] of"), "{}", text);
    assert!(text.contains("up to 8.0e-3 of the zero-delay"), "{}", text);
    let text = warnings[0].text(&v0(0.0)).unwrap();
    assert!(text.contains("up to 4.0e-3 of the largest"), "{}", text);
    assert!(!left_out(&[[2,1]], None).text(&v0(0.5)).unwrap()
        .contains("Estimated"));

    // Dropped pathways are reported above 1e-3 of |a|, or of the scale.
    let dropped = |size| ElementWarning::dropped_pathways(size, None);
    assert_eq!(dropped(4e-4).text(&v0(0.5)), None);
    assert!(dropped(6e-4).text(&v0(0.5)).unwrap().contains("up to 1.2e-3 of"));
    assert_eq!(dropped(9e-4).text(&v0(0.0)), None);
    assert!(dropped(2e-3).text(&v0(0.0)).is_some());

    // With selected pathways, the reference is that of the whole sequence at the
    // orientation, and not the averaged amplitude, here 1e-3.
    let of_whole = |size, whole| ElementWarning::dropped_pathways(size, 
        Some(&v0(whole)));
    assert_eq!(of_whole(4e-4, 0.5).text(&v0(1e-3)), None);
    let mut warnings = vec![of_whole(4e-4, 0.5)];
    of_whole(3e-4, 0.1).merge_into(&mut warnings);
    assert_eq!(warnings[0].largest_cluster_signal, Some(4e-4));
    let text = warnings[0].text(&v0(1e-3)).unwrap();
    assert!(text.contains("up to 3.0e-3 of the zero-delay amplitude of the whole \
sequence"), "{}", text);
    // The scale 1 if the amplitude of the whole sequence is negligible.
    assert_eq!(of_whole(9e-4, 0.0).text(&v0(1e-3)), None);
    assert!(of_whole(2e-3, 0.0).text(&v0(1e-3)).is_some());
  }
  //----------------------------------------------------------------------------
}
