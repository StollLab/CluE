//! The decoherence time T_dec = ∫ V(t)/V(0) dt, Eq. (2) of G. Jeschke,
//! "Quantitative Simulation of Dynamical Decoupling by Local Cluster 
//! Correlation Expansion", preprint (2026), DOI 10.21203/rs.3.rs-11846201/v1.
//!
//! The time t is the total delay time of the pulse sequence, not the axis τ
//! of the signal files: it is 2τ for the Hahn echo.
use crate::clue_errors::CluEError;
use crate::clue_println;
use crate::config::Config;
use crate::config::pulse_sequence::{PulseSequence,PulseStepSpecifier};
use crate::physical_constants::{
  FEMTOSECOND,MICROSECOND,MILLISECOND,NANOSECOND,PICOSECOND,SECOND,
};
use crate::signal::Signal;
use crate::signal::zero_delay::ZeroDelay;

use num_complex::Complex64;

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `DecoherenceTime` is the integral of Re[V(t)/V(0)] up to `delay_max`.
/// `t_dec` and `delay_max`, the last total delay time, have the unit of the
/// time axis; `remaining` is |V(delay_max)/V(0)|, which shows whether the
/// signal has decayed, that is, whether `t_dec` is truncated.
#[derive(Debug,Clone,PartialEq)]
pub struct DecoherenceTime{
  pub t_dec: f64,
  pub delay_max: f64,
  pub remaining: f64,
}
impl DecoherenceTime{
  //----------------------------------------------------------------------------
  /// This function integrates `signal` over the total delay times `delays`
  /// with the trapezoidal rule. `v0` is V(0), the signal at zero delay; the
  /// first delay should be 0.
  /// It returns the reason as an `Err` if V(0) is zero or if a value is not
  /// finite.
  pub fn from_signal(delays: &[f64], signal: &[Complex64], v0: Complex64) 
    -> Result<Self,String>
  {
    let (Some(&v_last), Some(&delay_max)) = (signal.last(), delays.last()) 
    else{
      return Err("the signal has no points".to_string());
    };
    if delays.len() != signal.len(){
      return Err(format!("the signal has {} points, but the time axis has {}",
            signal.len(), delays.len()));
    }
    if v0.norm() == 0.0{
      return Err("the signal is zero at zero delay".to_string());
    }

    let t_dec = delays.windows(2).zip(signal.windows(2))
      .map(|(t,v)| 0.5*(t[1] - t[0])*((v[0]/v0).re + (v[1]/v0).re))
      .sum::<f64>();
    if !t_dec.is_finite(){
      return Err("the signal has values that are not finite".to_string());
    }

    Ok(DecoherenceTime{t_dec, delay_max, remaining: (v_last/v0).norm()})
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//------------------------------------------------------------------------------
/// This function returns the total delay time (s) of the pulse sequence at 
/// each point of the τ axis: the sum of all delays of the sequence, 2Nτ for 
/// N ≥ 1 π pulses of a Carr-Purcell sequence.
/// `Config::set_tau_axis()` must have been called.
/// The inner result is an `Err`, with the reason, for runs without a 
/// decoherence time: more than one τ2 point, inverse delays, or a total 
/// delay time that does not increase from point to point.
pub fn get_total_delays(config: &Config) 
  -> Result<Result<Vec::<f64>,String>,CluEError>
{
  let Some(pulse_sequence) = &config.pulse_sequence else{
    return Err(CluEError::NoPulseSequence);
  };
  let tau_axis = config.get_tau_axis_as_ref()?;
  let tau2_axis = config.get_tau2_axis_as_ref()?;

  if tau2_axis.len() != 1{
    return Ok(Err(format!("the signal has {} tau2 points", tau2_axis.len())));
  }
  let tau2 = tau2_axis[0];

  let delays = match pulse_sequence{
    PulseSequence::FreeEvolution | PulseSequence::CarrPurcell(0) 
      => tau_axis.clone(),
    PulseSequence::CarrPurcell(n_pi) => tau_axis.iter()
      .map(|tau| 2.0*(*n_pi as f64)*tau).collect(),
    PulseSequence::RefocusedHahnEcho => tau_axis.iter()
      .map(|tau| 2.0*tau + 2.0*tau2).collect(),
    PulseSequence::Custom(steps) => {
      match get_custom_delays(steps, tau_axis, tau2, config){
        Ok(delays) => delays,
        Err(reason) => return Ok(Err(reason)),
      }
    },
  };

  if delays.len() < 2 || delays.windows(2)
    .any(|t| t[1].partial_cmp(&t[0]) != Some(std::cmp::Ordering::Greater))
  {
    return Ok(Err("the total delay time does not increase along the signal"
          .to_string()));
  }

  Ok(Ok(delays))
}
//------------------------------------------------------------------------------
// This function returns the total delay time (s) of the custom sequence 
// `steps` at each point of `tau_axis`, or the reason why it has none.
// A fixed delay without an index is a multiple of the increment of the τ (or
// τ2) segment of the point, as in 
// `general_spin_hamiltonian::propagate_custom_pulse_sequence()`.
fn get_custom_delays(steps: &[PulseStepSpecifier], tau_axis: &[f64], 
    tau2: f64, config: &Config) -> Result<Vec::<f64>,String>
{
  // The τ segment of each point.
  let segments = config.number_timepoints.iter().enumerate()
    .flat_map(|(segment,&n)| std::iter::repeat_n(segment,n));
  // The segment of the one τ2 point.
  let segment2 = config.number_timepoints2.iter().position(|&n| n > 0)
    .unwrap_or(0);

  let fixed_delay = |number: i32, segment: usize, increments: &[f64]| 
    -> Result<f64,String>
  {
    match increments.get(segment){
      _ if number < 0 => Err(inverse_delay_reason()),
      Some(dt) => Ok((number as f64)*dt),
      None => Err(format!("a delay names the time increment {}, but there are \
only {}", segment, increments.len())),
    }
  };

  tau_axis.iter().zip(segments).map(|(&tau, segment)| {
    let mut total = 0.0;
    for step in steps.iter(){
      total += match step{
        PulseStepSpecifier::Pulse(_) | PulseStepSpecifier::Detect => 0.0,
        PulseStepSpecifier::TauDelay => tau,
        PulseStepSpecifier::Tau2Delay => tau2,
        PulseStepSpecifier::FixedDelay(n,index) => fixed_delay(*n,
            index.unwrap_or(segment), &config.tau_increments)?,
        PulseStepSpecifier::FixedDelay2(n,index) => fixed_delay(*n,
            index.unwrap_or(segment2), &config.tau2_increments)?,
        PulseStepSpecifier::InvTauDelay | PulseStepSpecifier::InvTau2Delay 
          => return Err(inverse_delay_reason()),
      };
    }
    Ok(total)
  }).collect()
}
//------------------------------------------------------------------------------
fn inverse_delay_reason() -> String{
  "the pulse sequence has inverse delays, so its total delay time is \
ambiguous".to_string()
}
//------------------------------------------------------------------------------
// This function returns the name of the unit of time (units.time) that is
// `unit` seconds.
fn time_unit_name(unit: f64) -> String{
  for (value, name) in [(FEMTOSECOND,"fs"), (PICOSECOND,"ps"), 
    (NANOSECOND,"ns"), (MICROSECOND,"μs"), (MILLISECOND,"ms"), (SECOND,"s")]
  {
    if unit == value{
      return name.to_string();
    }
  }
  // Only a `Config` built in code can have another unit.
  format!("({} s)", unit)
}
//------------------------------------------------------------------------------
// This function returns the total delay times of `get_total_delays()` if they
// start at 0, and otherwise the reason why the run has no decoherence time: 
// with a first delay t0 > 0, the integral from 0 to t0 is not known.
fn get_delays_from_zero(config: &Config) 
  -> Result<Result<Vec::<f64>,String>,CluEError>
{
  let Some(unit) = config.unit_of_time_to_seconds else{
    return Err(CluEError::NoUnitOfTime);
  };
  Ok(get_total_delays(config)?.and_then(|delays| match delays.first(){
    Some(&t0) if t0 != 0.0 => Err(format!("the first point of the signal has \
the total delay time {} {}, not 0, and the signal at shorter delays is not \
known", t0/unit, time_unit_name(unit))),
    _ => Ok(delays),
  }))
}
//------------------------------------------------------------------------------
/// This function prints why the run has no decoherence times, if so 
/// (`get_delays_from_zero()`). It is called once per run; 
/// `report_decoherence_time()` then prints nothing.
pub fn report_if_no_decoherence_time(config: &Config) -> Result<(),CluEError>{
  if let Err(reason) = get_delays_from_zero(config)?{
    clue_println!("T_dec is not calculated: {}.", reason);
  }
  Ok(())
}
//------------------------------------------------------------------------------
/// This function prints the decoherence time of `signal`, named `label`, or
/// the reason why the signal has none.
/// Times are in units.time. The highest-order signal is the one to report.
/// `zero_delay` is the zero-delay amplitude, averaged like `signal`; V(0) is
/// this amplitude for the methods whose signals contain it, and 1 for the
/// others (`ZeroDelay::of_signals()`).
pub fn report_decoherence_time(label: &str, signal: &Signal, 
    zero_delay: &ZeroDelay, config: &Config) -> Result<(),CluEError>
{
  let Some(unit) = config.unit_of_time_to_seconds else{
    return Err(CluEError::NoUnitOfTime);
  };
  let Ok(delays) = get_delays_from_zero(config)? else{
    return Ok(());
  };
  let v0 = zero_delay.of_signals(config);
  if v0.is_negligible(){
    clue_println!("{}: T_dec is not calculated: the zero-delay amplitude is \
zero ({} with the tolerance {}).", label, v0.amplitude, v0.tolerance);
    return Ok(());
  }
  match DecoherenceTime::from_signal(&delays, &signal.data, v0.amplitude){
    Ok(time) => {
      let name = time_unit_name(unit);
      clue_println!("{}: T_dec = {} {}; delay_max = {} {}; \
|V(delay_max)/V(0)| = {}.", label, time.t_dec/unit, name, 
          time.delay_max/unit, name, time.remaining);
    },
    Err(reason) => clue_println!("{}: T_dec is not calculated: {}.", label, 
        reason),
  }
  Ok(())
}
//------------------------------------------------------------------------------


#[cfg(test)]
mod tests{
  use super::*;
  use crate::io::FromTOMLString;
  use crate::physical_constants::time_unit_to_seconds;

  //----------------------------------------------------------------------------
  // This function returns the total delays, in μs, of the [pulse_sequence]
  // table with `lines`.
  fn delays_of(lines: &str) -> Result<Vec::<f64>,String>{
    let mut config = Config::from_toml_string(
        &format!("[pulse_sequence]\n{}", lines)).unwrap();
    config.set_defaults().unwrap();
    config.set_tau_axis().unwrap();
    get_total_delays(&config).unwrap()
      .map(|delays| delays.iter().map(|t| t*1e6).collect())
  }
  //----------------------------------------------------------------------------
  fn assert_close(delays: &[f64], expected: &[f64]){
    assert_eq!(delays.len(), expected.len());
    for (t, t0) in delays.iter().zip(expected.iter()){
      assert!((t - t0).abs() < 1e-12, "{:?} {:?}", delays, expected);
    }
  }
  //----------------------------------------------------------------------------
  // The τ axis is 0, 1, 2 (steps of 1), then 12 (steps of 10).
  #[test]
  fn test_total_delays_of_named_sequences(){
    for (sequence, factor) in [("fid",1.0), ("free_evolution",1.0), 
      ("hahn",2.0), ("cp-1",2.0), ("cp-2",4.0), ("cp-5",10.0),
      ("refocused_hahn_echo",2.0)]
    {
      let delays = delays_of(&format!("sequence = \"{}\"\n\
number_timepoints = [2,2]\ntau_increments = [1,10]", sequence)).unwrap();
      assert_close(&delays, &[0.0, factor, 2.0*factor, 12.0*factor]);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_total_delays_of_custom_sequences(){
    let axis = "number_timepoints = [2,2]\ntau_increments = [1,10]";
    // The Hahn echo.
    let delays = delays_of(&format!("sequence = [[\"pulse\",\"pi/2\"],\
[\"delay\",\"tau\"],[\"pulse\",\"pi\"],[\"delay\",\"tau\"],[\"detect\"]]\n{}",
          axis)).unwrap();
    assert_close(&delays, &[0.0,2.0,4.0,24.0]);

    // A fixed delay of 3 steps of increment 0, and one of 1 step of the
    // increment of the segment.
    let delays = delays_of(&format!("sequence = [[\"delay\",\"tau\"],\
[\"delay\",3,0],[\"delay\",1],[\"detect\"]]\n{}", axis)).unwrap();
    assert_close(&delays, &[4.0,5.0,15.0,25.0]);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_runs_without_a_decoherence_time(){
    let axis = "number_timepoints = [3]\ntau_increments = [1]";
    for (lines, reason) in [
      ("sequence = \"refocused_hahn_echo\"\nnumber_timepoints2 = [4]\n\
tau2_increments = [1]", "the signal has 4 tau2 points"),
      ("sequence = [[\"delay\",\"tau\"],[\"delay\",\"-tau\"],[\"detect\"]]", 
       "the pulse sequence has inverse delays, so its total delay time is \
ambiguous"),
      ("sequence = [[\"delay\",\"tau\"],[\"delay\",-1],[\"detect\"]]", 
       "the pulse sequence has inverse delays, so its total delay time is \
ambiguous"),
      ("sequence = [[\"delay\",5],[\"detect\"]]", 
       "the total delay time does not increase along the signal"),
    ]{
      assert_eq!(delays_of(&format!("{}\n{}", lines, axis)), 
          Err(reason.to_string()));
    }
    assert!(delays_of("sequence = \"hahn\"\nnumber_timepoints = [1]\n\
tau_increments = [1]").is_err());
  }
  //----------------------------------------------------------------------------
  // With a fixed delay, the first point is not at zero delay.
  #[test]
  fn test_no_decoherence_time_after_a_fixed_delay(){
    let delays = |fixed: &str|{
      let mut config = Config::from_toml_string(&format!(r##"
        [pulse_sequence]
        sequence = [["pulse","pi/2"], {} ["delay","tau"], ["detect"]]
        number_timepoints = [3]
        tau_increments = [0.5]"##, fixed)).unwrap();
      config.set_defaults().unwrap();
      config.set_tau_axis().unwrap();
      get_delays_from_zero(&config).unwrap()
    };
    assert_eq!(delays("[\"delay\",3],"), Err("the first point of the signal \
has the total delay time 1.5 μs, not 0, and the signal at shorter delays is \
not known".to_string()));
    assert_close(&delays("").unwrap().iter().map(|t| t*1e6)
        .collect::<Vec::<f64>>(), &[0.0,0.5,1.0]);
  }
  //----------------------------------------------------------------------------
  // For V = V0 exp(-t/T), the integral to t_max is T(1 - exp(-t_max/T)); the
  // error of the trapezoidal rule is about T(dt/T)²/12 for the steps dt.
  // The axis has two segments with different steps, and V0 is complex.
  #[test]
  fn test_t_dec_of_an_exponential_is_its_time_constant(){
    let t_c = 3.0;
    let delays = (0..1000).map(|ii| 0.01*(ii as f64))
      .chain((0..1500).map(|ii| 10.0 + 0.05*(ii as f64)))
      .collect::<Vec::<f64>>();
    let v0 = Complex64::new(0.2,-0.7);
    let signal = delays.iter().map(|t| v0*(-t/t_c).exp())
      .collect::<Vec::<Complex64>>();
    let time = DecoherenceTime::from_signal(&delays,&signal,v0).unwrap();
    assert!((time.t_dec - t_c).abs() < 1e-5, "{}", time.t_dec);
    assert_eq!(time.delay_max, delays[delays.len() - 1]);
    assert!((time.remaining - (-time.delay_max/t_c).exp()).abs() < 1e-15);
  }
  //----------------------------------------------------------------------------
  // The trapezoidal rule is exact for a line: V = 1 - t/4 to t = 2.
  #[test]
  fn test_t_dec_of_a_truncated_line(){
    let delays = [0.0,0.5,2.0];
    let v0 = Complex64::new(1.0,0.0);
    let signal = delays.map(|t| Complex64::new(1.0 - 0.25*t,0.0));
    let time = DecoherenceTime::from_signal(&delays,&signal,v0).unwrap();
    assert!((time.t_dec - 1.5).abs() < 1e-15);
    assert_eq!((time.delay_max, time.remaining), (2.0,0.5));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_signals_without_a_decoherence_time(){
    let c = |re: f64| Complex64::new(re,0.0);
    assert_eq!(DecoherenceTime::from_signal(&[0.0,1.0],&[c(0.0),c(1.0)],
          c(0.0)),
        Err("the signal is zero at zero delay".to_string()));
    assert_eq!(DecoherenceTime::from_signal(&[0.0,1.0],&[c(1.0),c(f64::NAN)],
          c(1.0)),
        Err("the signal has values that are not finite".to_string()));
    assert!(DecoherenceTime::from_signal(&[],&[],c(1.0)).is_err());
    assert!(DecoherenceTime::from_signal(&[0.0],&[c(1.0),c(1.0)],c(1.0)).is_err());
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_time_unit_name(){
    for name in ["fs","ps","ns","μs","ms","s"]{
      assert_eq!(time_unit_name(time_unit_to_seconds(name).unwrap()), name);
    }
  }
  //----------------------------------------------------------------------------
}
