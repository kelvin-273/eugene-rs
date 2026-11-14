//! Python iterator bindings for weighted anytime Distribute A*.

use crate::solution::PyCrossingSchedule;
use eugene_core::solvers::base_min_crossings_distribute_astar_anytime::{
    breeding_program_distribute_anytime, AnytimeDistribute,
};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

/// Iterator yielding strictly improving crossing schedules.
///
/// Use and drop this iterator on the thread that created it. Each call to
/// `next()` runs synchronously until an improvement is found or the search is
/// exhausted. Exhaustion proves the last schedule optimal. There is no timeout.
#[pyclass(unsendable, name = "AnytimeDistribute")]
pub struct PyAnytimeDistribute {
    search: AnytimeDistribute,
}

#[pymethods]
impl PyAnytimeDistribute {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&mut self) -> Option<PyCrossingSchedule> {
        self.search.next().map(PyCrossingSchedule::new)
    }
}

/// Returns a lazy iterator of improving schedules for distribute array `xs`.
///
/// `weight` must be finite and at least 1; larger weights favour the heuristic.
/// Empty input yields no schedules. Stop consuming the iterator to pause the
/// search, or exhaust it to obtain the optimal schedule as its final result.
#[pyfunction]
#[pyo3(signature = (xs, weight=2.0))]
pub fn breeding_program_distribute_anytime_python(
    xs: Vec<usize>,
    weight: f64,
) -> PyResult<PyAnytimeDistribute> {
    if !weight.is_finite() || weight < 1.0 {
        return Err(PyValueError::new_err(
            "weight must be finite and at least 1",
        ));
    }
    Ok(PyAnytimeDistribute {
        search: breeding_program_distribute_anytime(&xs.into(), weight),
    })
}
