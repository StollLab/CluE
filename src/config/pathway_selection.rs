//! `central_spin.coherence_transfer_pathways`: the selection of coherence 
//! transfer pathways of a custom pulse sequence (plan_norm.md, step 6b).
//!
//! A row has one entry for each pulse, which names the elements |v_k⟩⟨v_b| of the
//! central-spin density matrix that are allowed after this pulse. It applies to
//! every `detect` step with as many pulses before it as it has entries.
use crate::clue_errors::CluEError;
use crate::config::{CentralSpinFrame,ClusterMethod,Config};
use crate::config::pulse_sequence::{
  PulseSequence,
  PulseStepSpecifier,
  number_detect_steps,
  steps_to_detection,
};
use crate::quantum::coherence_pathways::{
  detected_elements,
  row_can_be_completed,
};
use crate::quantum::rotating_frame::lower_and_upper;

const KEY: &str = "central_spin.coherence_transfer_pathways";

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `PathwayEntry` names elements of the central-spin density matrix after a 
/// pulse. All but `Any` and `Element` are elements between the two levels of 
/// `central_spin.transition`.
#[derive(Debug,Clone,Copy,PartialEq)]
pub enum PathwayEntry{
  /// "+": the coherence that "S-" detects.
  Plus,
  /// "-": the coherence that "S+" detects.
  Minus,
  /// "a": the population of the upper level.
  Upper,
  /// "b": the population of the lower level.
  Lower,
  /// "0": the population of either level.
  Population,
  /// "*": every element, those with other levels included.
  Any,
  /// [k, b]: |v_k⟩⟨v_b|, where 0 is the ground state.
  Element([usize;2]),
}
impl PathwayEntry{
  //----------------------------------------------------------------------------
  fn from_toml_value(value: &toml::Value) -> Result<Self,CluEError>{
    let invalid = || CluEError::InvalidTOMLValue(
        format!("an entry of {}", KEY), 
        "\"+\", \"-\", \"a\", \"b\", \"0\", \"*\", or two energy levels [k, b]"
        .to_string(), value.to_string());
    match value{
      toml::Value::String(name) => match name.as_str(){
        "+" => Ok(PathwayEntry::Plus),
        "-" => Ok(PathwayEntry::Minus),
        "a" => Ok(PathwayEntry::Upper),
        "b" => Ok(PathwayEntry::Lower),
        "0" => Ok(PathwayEntry::Population),
        "*" => Ok(PathwayEntry::Any),
        _ => Err(invalid()),
      },
      toml::Value::Array(levels) => {
        let levels = levels.iter().map(|level| level.as_integer()
            .and_then(|l| usize::try_from(l).ok()))
          .collect::<Option<Vec::<usize>>>().ok_or_else(invalid)?;
        let [k, b] = levels[..] else{
          return Err(invalid());
        };
        Ok(PathwayEntry::Element([k, b]))
      },
      _ => Err(invalid()),
    }
  }
  //----------------------------------------------------------------------------
  /// This function returns `true` if the entry includes `element`.
  pub fn allows(&self, element: [usize;2], driven: &DrivenLevels) -> bool{
    let DrivenLevels{lower, upper, minus} = *driven;
    match self{
      PathwayEntry::Plus => element == [minus[1], minus[0]],
      PathwayEntry::Minus => element == minus,
      PathwayEntry::Upper => element == [upper, upper],
      PathwayEntry::Lower => element == [lower, lower],
      PathwayEntry::Population 
        => element == [upper, upper] || element == [lower, lower],
      PathwayEntry::Any => true,
      PathwayEntry::Element(levels) => element == *levels,
    }
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `DrivenLevels` holds the levels of `central_spin.transition` by energy, and 
/// the element [k, b] of the density matrix that "-" stands for.
#[derive(Debug,Clone,Copy,PartialEq)]
pub struct DrivenLevels{
  pub lower: usize,
  pub upper: usize,
  pub minus: [usize;2],
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//------------------------------------------------------------------------------
/// This function reads the rows of `central_spin.coherence_transfer_pathways`.
pub fn pathway_rows_from_toml_value(value: &toml::Value) 
  -> Result<Vec::<Vec::<PathwayEntry>>,CluEError>
{
  let invalid = |found: &toml::Value| CluEError::InvalidTOMLValue(
      KEY.to_string(), "an array of rows, such as [[\"+\", \"0\", \"-\"]]"
      .to_string(), found.to_string());
  value.as_array().ok_or_else(|| invalid(value))?.iter()
    .map(|row| row.as_array().ok_or_else(|| invalid(value))?.iter()
        .map(PathwayEntry::from_toml_value).collect())
    .collect()
}
//------------------------------------------------------------------------------
/// This function returns the number of pulses in `steps`.
pub fn number_pulses(steps: &[PulseStepSpecifier]) -> usize{
  steps.iter().filter(|step| matches!(step, PulseStepSpecifier::Pulse(_)))
    .count()
}
//------------------------------------------------------------------------------

impl Config{
  //----------------------------------------------------------------------------
  /// This function returns the levels of `central_spin.transition`, or `None` if
  /// it is not set. "S+" detects |lower⟩⟨upper| in the eigen frame. In the Zeeman
  /// frame, it does so for a central spin that precesses like an electron, and 
  /// |upper⟩⟨lower| otherwise (`cluster_operators::resonant_detection_operator()`;
  /// plan_norm.md, Q32). CCE has no frame, and uses the signs of the eigen 
  /// frame.
  pub fn driven_levels(&self) -> Option<DrivenLevels>{
    let (lower, upper) = lower_and_upper(&self.central_spin_transition?);
    let is_reversed = self.cluster_method != Some(ClusterMethod::CCE)
      && self.central_spin_frame == Some(CentralSpinFrame::Zeeman)
      && !self.central_spin_precesses_like_an_electron();
    let minus = if is_reversed{ [upper, lower] }else{ [lower, upper] };
    Some(DrivenLevels{lower, upper, minus})
  }
  //----------------------------------------------------------------------------
  /// This function returns the problems of 
  /// `central_spin.coherence_transfer_pathways` that are known without the 
  /// structure (plan_norm.md, Q34, Q38 and Q45).
  pub(crate) fn pathway_selection_problems(&self) -> Vec::<String>{
    let mut problems = Vec::<String>::new();
    let (Some(rows), Some(pulse_sequence)) 
      = (&self.coherence_transfer_pathways, &self.pulse_sequence) 
    else{
      return problems;
    };
    let PulseSequence::Custom(sequence) = pulse_sequence else{
      problems.push(format!("{} needs a custom pulse sequence \
(pulse_sequence.sequence as an array of steps); a named sequence has one \
pathway for each matrix element of the detection operator", KEY));
      return problems;
    };
    if rows.is_empty(){
      problems.push(format!("{} has no rows; leave it out to use all pathways",
            KEY));
      return problems;
    }

    if let Some(multiplicity) = self.central_spin_multiplicity{
      for (ii, row) in rows.iter().enumerate(){
        for entry in row.iter(){
          if let PathwayEntry::Element([k, b]) = entry{
            if *k.max(b) >= multiplicity{
              problems.push(format!("row {} of {} has the entry [{}, {}], which \
must name levels from 0 to {}", ii + 1, KEY, k, b, multiplicity - 1));
            }
          }
        }
      }
    }

    // A row applies to the `detect` steps with as many pulses before them as it 
    // has entries.
    let to_steps = (0..number_detect_steps(sequence))
      .map(|step| steps_to_detection(sequence, step))
      .collect::<Vec::<Vec::<PulseStepSpecifier>>>();
    for (ii, row) in rows.iter().enumerate(){
      if !to_steps.iter().any(|steps| number_pulses(steps) == row.len()){
        problems.push(format!("row {} of {} has {} entries, but no \"detect\" \
step has {} pulses before it", ii + 1, KEY, row.len(), row.len()));
      }
    }
    for (ii, steps) in to_steps.iter().enumerate(){
      let number = number_pulses(steps);
      if !rows.iter().any(|row| row.len() == number){
        problems.push(format!("{} has no row for \"detect\" step {}: a row with \
{} entries is needed, one for each pulse before the step. To leave the step out, \
delete it from pulse_sequence.sequence", KEY, ii + 1, number));
      }
    }

    if problems.is_empty() && matches!(self.cluster_method, 
        Some(ClusterMethod::CCE) | Some(ClusterMethod::GCCE))
    {
      problems.append(&mut self.incomplete_row_problems(rows, &to_steps));
    }
    problems
  }
  //----------------------------------------------------------------------------
  // This function returns a problem for each row that the pulses can never 
  // complete, for any initial state, at any of the `detect` steps that it fits.
  // `to_steps` are the steps up to each `detect` step.
  fn incomplete_row_problems(&self, rows: &[Vec::<PathwayEntry>], 
      to_steps: &[Vec::<PulseStepSpecifier>]) -> Vec::<String>
  {
    // Missing or invalid settings are reported by `check_completeness()`.
    let (Some(driven), Some(detected)) 
      = (self.driven_levels(), detected_elements(self)) 
    else{
      return Vec::<String>::new();
    };
    let last_entries = detected.indexed_iter().filter(|(_, is_detected)| 
        **is_detected).map(|((k, b), _)|{
      let name = [(PathwayEntry::Plus, "+"), (PathwayEntry::Minus, "-"), 
        (PathwayEntry::Upper, "a"), (PathwayEntry::Lower, "b")].into_iter()
        .find(|(entry, _)| entry.allows([k, b], &driven));
      match name{
        Some((_, name)) => format!("[{}, {}] (\"{}\")", k, b, name),
        None => format!("[{}, {}]", k, b),
      }
    }).collect::<Vec::<String>>();
    let last_entries = if last_entries.is_empty(){
      "nothing".to_string()
    }else{
      last_entries.join(", ")
    };

    let detector = if self.cluster_method == Some(ClusterMethod::CCE){
      "cluster_expansion.method = \"cce\""
    }else{
      "central_spin.detection_operator"
    };

    rows.iter().enumerate().filter(|(_, row)| !to_steps.iter()
        .filter(|steps| number_pulses(steps) == row.len())
        .any(|steps| row_can_be_completed(row, steps, &driven, &detected)))
      .map(|(ii, _)| format!("row {} of {} selects no pathway: the pulses cannot \
transfer the central spin through its entries to an element that \
{} detects. It detects {}", ii + 1, KEY, detector, last_entries)).collect()
  }
  //----------------------------------------------------------------------------
}


#[cfg(test)]
mod tests{
  use super::*;
  use crate::io::FromTOMLString;
  //----------------------------------------------------------------------------
  const ECHO: &str = r#"[["pulse","pi/2"], ["delay","tau"], ["pulse","pi"], 
    ["delay","tau"], ["pulse","pi/2"], ["delay","tau"], ["detect"]]"#;
  const TWO_STEPS: &str = r#"[["pulse","pi/2"], ["delay",4], ["pulse","pi/2"], 
    ["delay",4], ["detect"], ["delay","tau"], ["pulse","pi/2"], ["delay",4], 
    ["detect"]]"#;
  //----------------------------------------------------------------------------
  fn config(sequence: &str, rows: &str, central_spin: &str) 
    -> Result<Config,CluEError>
  {
    let mut config = Config::from_toml_string(&format!(r##"
      cluster_expansion.method = "gcce"
      pulse_sequence.sequence = {}
      [central_spin]
      coherence_transfer_pathways = {}
      {}
    "##, sequence, rows, central_spin))?;
    config.set_defaults()?;
    Ok(config)
  }
  //----------------------------------------------------------------------------
  fn problems(sequence: &str, rows: &str, central_spin: &str) -> Vec::<String>{
    config(sequence, rows, central_spin).unwrap().pathway_selection_problems()
  }
  const S_PLUS: &str = "detection_operator = \"S+\"";
  //----------------------------------------------------------------------------
  #[test]
  fn test_entries_of_a_row(){
    let config = config(ECHO, r#"[["+", "*", [1, 0]], ["a", "b", "0"], []]"#, 
        S_PLUS).unwrap();
    assert_eq!(config.coherence_transfer_pathways, Some(vec![
        vec![PathwayEntry::Plus, PathwayEntry::Any, 
          PathwayEntry::Element([1,0])],
        vec![PathwayEntry::Upper, PathwayEntry::Lower, 
          PathwayEntry::Population],
        vec![]]));

    for rows in ["\"+\"", "[\"+\"]", "[[\"x\"]]", "[[1]]", "[[[1]]]", 
      "[[[1, -1]]]", "[[[1, 0, 1]]]"]
    {
      let err = self::config(ECHO, rows, S_PLUS).unwrap_err();
      assert!(matches!(err, CluEError::InvalidTOMLValue(..)), "{}: {}", rows, 
          err);
      assert!(err.to_string().contains(KEY), "{}", err);
    }
  }
  //----------------------------------------------------------------------------
  // "-" is what "S+" detects. In the Zeeman frame, this depends on the sense of
  // the precession, here through the sign of g. "a" and "b" follow the energy.
  #[test]
  fn test_signs_of_the_coherences(){
    for (lines, minus) in [
      ("", [0, 1]),
      ("transition = [1, 0]", [0, 1]),
      ("frame = \"zeeman\"", [0, 1]),
      ("frame = \"zeeman\"\ng_matrix = [[-2.0, 0.0, 0.0], [0.0, -2.0, 0.0], \
[0.0, 0.0, -2.0]]", [1, 0]),
      ("frame = \"eigen\"\ng_matrix = [[-2.0, 0.0, 0.0], [0.0, -2.0, 0.0], \
[0.0, 0.0, -2.0]]", [0, 1]),
    ]{
      let mut config = config(ECHO, "[[\"*\"]]", 
          &format!("{}\n{}", S_PLUS, lines)).unwrap();
      config.magnetic_field = Some(crate::space_3d::Vector3D::from(
            [0.0, 0.0, 1.2]));
      let driven = config.driven_levels().unwrap();
      assert_eq!(driven, DrivenLevels{lower: 0, upper: 1, minus}, "{}", lines);
      assert!(PathwayEntry::Minus.allows(minus, &driven));
      assert!(PathwayEntry::Plus.allows([minus[1], minus[0]], &driven));
      assert!(PathwayEntry::Upper.allows([1, 1], &driven));
      assert!(PathwayEntry::Lower.allows([0, 0], &driven));
    }
  }
  //----------------------------------------------------------------------------
  // CCE detects |v_j⟩⟨v_i| for `transition = [i, j]`, whatever 
  // `detection_operator` and `frame` are: "-" for [0, 1], and "+" for [1, 0].
  #[test]
  fn test_rows_of_cce(){
    for (transition, good, bad) in [("[0, 1]", "-", "+"), ("[1, 0]", "+", "-")]{
      for lines in ["", "detection_operator = \"Sz\"", 
        "frame = \"zeeman\"\ng_matrix = [[-2.0, 0.0, 0.0], [0.0, -2.0, 0.0], \
[0.0, 0.0, -2.0]]"]
      {
        let found = |last: &str|{
          let mut config = config(ECHO, &format!("[[\"*\", \"*\", \"{}\"]]", 
                last), &format!("transition = {}\n{}", transition, lines))
            .unwrap();
          config.cluster_method = Some(ClusterMethod::CCE);
          config.magnetic_field = Some(crate::space_3d::Vector3D::from(
                [0.0, 0.0, 1.2]));
          config.pathway_selection_problems()
        };
        assert!(found(good).is_empty(), "{} {}", transition, lines);
        let problems = found(bad);
        assert_eq!(problems.len(), 1, "{} {}", transition, lines);
        assert!(problems[0].contains("method = \"cce\" detects") 
            && problems[0].ends_with(&format!("(\"{}\")", good)), "{}", 
            problems[0]);
      }
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_rows_that_fit_the_sequence(){
    let good = Vec::<String>::new();
    assert_eq!(problems(TWO_STEPS, r#"[["+", "-"], ["+", "0", "-"]]"#, S_PLUS),
        good);
    // A `detect` step before any pulse needs an empty row. The initial state can
    // have the coherence.
    let first = r#"[["detect"], ["pulse","pi/2"], ["detect"]]"#;
    assert_eq!(problems(first, r#"[[], ["-"]]"#, S_PLUS), good);

    for (sequence, rows, messages) in [
      ("\"hahn\"", "[[\"+\"]]", vec!["needs a custom pulse sequence"]),
      (ECHO, "[]", vec!["has no rows"]),
      (TWO_STEPS, r#"[["+", "-"]]"#, 
       vec!["no row for \"detect\" step 2: a row with 3 entries"]),
      (TWO_STEPS, r#"[["+", "-"], ["+", "0", "-"], ["*", "*", "*", "*"]]"#, 
       vec!["row 3 of", "has 4 entries"]),
      (first, r#"[["-"]]"#, 
       vec!["no row for \"detect\" step 1: a row with 0 entries"]),
      (ECHO, r#"[["+", [2, 0], "-"]]"#, vec!["[2, 0]", "from 0 to 1"]),
    ]{
      let found = problems(sequence, rows, S_PLUS);
      assert_eq!(found.len(), 1, "{}: {:?}", rows, found);
      for message in messages{
        assert!(found[0].contains(message), "{}: {}", rows, found[0]);
      }
    }
  }
  //----------------------------------------------------------------------------
  // The π pulse makes "-" from "+". Rows are errors only if no initial state 
  // and no orientation can give them a signal.
  #[test]
  fn test_rows_that_the_pulses_cannot_complete(){
    let triplet = "multiplicity = 3\ntransition = [0, 1]\n";
    let fid = r#"[["pulse","pi/2"], ["delay","tau"], ["detect"]]"#;
    for (sequence, row, central_spin, last_entry) in [
      (ECHO, r#""+", "-", "-""#, S_PLUS.to_string(), None),
      (ECHO, r#""0", "0", "-""#, S_PLUS.to_string(), None),
      (ECHO, r#""+", "+", "-""#, S_PLUS.to_string(), Some("[0, 1] (\"-\")")),
      (ECHO, r#""a", "a", "*""#, S_PLUS.to_string(), Some("[0, 1] (\"-\")")),
      (ECHO, r#""+", "-", "+""#, S_PLUS.to_string(), Some("[0, 1] (\"-\")")),
      (ECHO, r#""+", "-", "+""#, "detection_operator = \"Sx\"".to_string(), 
       None),
      (ECHO, r#""+", "-", "-""#, "detection_operator = [0, 1]".to_string(), 
       Some("[1, 0] (\"+\")")),
      (ECHO, r#""+", "-", "+""#, "detection_operator = [0, 1]".to_string(), 
       None),
      // A matrix is known in the eigen frame, where its first index is the 
      // upper level, but not in the Zeeman frame.
      (fid, "\"-\"", "detection_operator = [[0.0, 0.0], [1.0, 0.0]]"
       .to_string(), Some("[1, 0] (\"+\")")),
      (fid, "\"-\"", "detection_operator = [[0.0, 0.0], [1.0, 0.0]]\n\
frame = \"zeeman\"".to_string(), None),
      // The pulses do not reach the third level.
      (fid, "\"0\"", format!("{}detection_operator = [2, 2]", triplet), 
       Some("[2, 2]")),
      (fid, "[2, 2]", format!("{}detection_operator = [2, 2]", triplet), None),
      (fid, "\"*\"", format!("{}detection_operator = [2, 2]", triplet), None),
    ]{
      let found = problems(sequence, &format!("[[{}]]", row), &central_spin);
      let name = format!("{} {}: {:?}", row, central_spin, found);
      match last_entry{
        None => assert!(found.is_empty(), "{}", name),
        Some(entry) => {
          assert_eq!(found.len(), 1, "{}", name);
          assert!(found[0].contains("row 1 of") 
              && found[0].ends_with(&format!("It detects {}", entry)), "{}", 
              name);
        },
      }
    }
  }
  //----------------------------------------------------------------------------
}
