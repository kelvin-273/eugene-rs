use eugene_core::plants::dist_array::{self, is_canonical_dist_array, DistArray};
use num_bigint::{BigInt, BigUint, Sign};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

/// Return the one-based global ordinal of a canonical, nonempty distribute array.
///
/// Arrays are ordered by length, then lexicographically. Labels must start at
/// zero, introduce new labels consecutively, and differ at adjacent loci.
/// Raises ValueError for empty or noncanonical arrays. The result is an
/// arbitrary-precision Python integer.
#[pyfunction]
pub fn to_ordinal(xs: Vec<usize>) -> PyResult<BigUint> {
    let xs = DistArray::from(xs);
    if !is_canonical_dist_array(&xs) {
        return Err(PyValueError::new_err(
            "expected a nonempty canonical distribute array: labels must start at zero, introduce new labels consecutively, and differ at adjacent loci",
        ));
    }
    Ok(dist_array::to_ordinal(&xs))
}

/// Return the canonical distribute array for a one-based global ordinal.
///
/// Accepts arbitrary-precision Python integers and returns a list of labels.
/// Raises ValueError if the ordinal is not positive.
#[pyfunction]
pub fn from_ordinal(ordinal: BigInt) -> PyResult<Vec<usize>> {
    if ordinal.sign() != Sign::Plus {
        return Err(PyValueError::new_err(
            "ordinals are one-based and must be positive",
        ));
    }
    Ok(dist_array::from_ordinal(ordinal.magnitude()).to_vec())
}
