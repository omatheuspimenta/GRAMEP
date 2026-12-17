//! PyO3 bindings of GRAMEP, built as the Python extension module `gramep.utilrs`.

use gramep_core::error::GramepError;
use pyo3::exceptions::{PyOSError, PyRuntimeError, PyValueError};
use pyo3::prelude::*;

mod api;

/// The Python extension module `gramep.utilrs`.
#[pymodule]
pub fn utilrs(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(api::exclusive_kmers, m)?)?;
    m.add_function(wrap_pyfunction!(api::call_mutations, m)?)?;
    m.add_function(wrap_pyfunction!(api::count_matrix, m)?)?;
    Ok(())
}

/// Converts a gramep-core error into the matching Python exception:
/// `Io` becomes `OSError`, `Internal` becomes `RuntimeError`, every other
/// variant becomes `ValueError`. The message is the error's `Display` text.
pub fn to_py_err(err: GramepError) -> PyErr {
    let message = err.to_string();
    match err {
        GramepError::Io { .. } => PyOSError::new_err(message),
        GramepError::Internal(_) => PyRuntimeError::new_err(message),
        _ => PyValueError::new_err(message),
    }
}
