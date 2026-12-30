use pyo3::prelude::*;

use numpy::PyArray;

use ndarray::Ix1;

use num_complex::Complex;

use std::collections::HashMap;

use crate::py_clue_errors::PyCluEError;
use crate::PyConfig;
use crate::dict_to_toml_string;




/// This function runs the simulation of the input `config` and returns 
/// `(tau, tau2, signal, v0)`, as `Config.run()`: the time columns, the 
/// highest-order signal, and V(0), so that `signal/v0` is the normalized 
/// signal. V(0) can be zero within its tolerance (a warning is then 
/// printed); dividing by it is then meaningless.
#[pyfunction]
pub fn run(config: HashMap::<String,PyObject>)
    -> Result<
         (Py<PyArray<f64,Ix1>>,Py<PyArray<f64,Ix1>>,
          Py<PyArray<Complex::<f64>,Ix1>>, Complex::<f64>),
         PyCluEError
       >
{

  let toml_string = dict_to_toml_string(config)?;
  let pyconfig = PyConfig::from_input(toml_string)?;
  pyconfig.run()
}
