use super::{is_canonical_dist_array, DistArray};
use num_bigint::BigUint;
use std::sync::{Mutex, OnceLock};

static COUNTS: OnceLock<Mutex<OrdinalCounts>> = OnceLock::new();

/// Cached completion counts and cumulative counts of nonempty arrays.
struct OrdinalCounts {
    // H(0, x) = 1; H(i, x) = H(i - 1, x + 1) + x * H(i - 1, x).
    completions: Vec<Vec<BigUint>>,
    // totals[n] counts all instances with 1 through n loci.
    totals: Vec<BigUint>,
}

impl OrdinalCounts {
    fn new() -> Self {
        Self {
            completions: Vec::new(),
            totals: vec![BigUint::from(0u32)],
        }
    }

    fn ensure_loci(&mut self, n: usize) {
        while self.completions.len() < n {
            let size = self.completions.len() + 1;
            self.completions.push(Vec::new());
            self.completions[0].push(BigUint::from(1u32));
            // Extend one diagonal, reusing every previously computed entry.
            for remaining in 1..size {
                let x = size - remaining - 1;
                let previous = &self.completions[remaining - 1];
                let count = &previous[x + 1] + &previous[x] * x;
                self.completions[remaining].push(count);
            }
            let total = &self.totals[size - 1] + &self.completions[size - 1][0];
            self.totals.push(total);
        }
    }
}

/// One-based rank of a canonical, nonempty array, ordered first by number of
/// loci and then lexicographically. Includes all instances with fewer loci.
///
/// # Panics
/// Panics if the array is empty or noncanonical (labels must start at zero,
/// introduce new labels consecutively, and differ at adjacent loci).
pub fn to_ordinal(xs: &DistArray) -> BigUint {
    let n = xs.n_loci();
    assert!(n > 0, "a distribute array must be nonempty");
    assert!(
        is_canonical_dist_array(xs),
        "a distribute array must be canonical"
    );

    let mut counts = COUNTS
        .get_or_init(|| Mutex::new(OrdinalCounts::new()))
        .lock()
        .expect("ordinal count cache poisoned");
    counts.ensure_loci(n);

    let mut total = &counts.totals[n - 1] + 1u32;
    let mut x_max = 0;
    for i in 1..n {
        let m = xs[i] - usize::from(xs[i - 1] < xs[i]);
        total += &counts.completions[n - i - 1][x_max] * m;
        x_max = x_max.max(xs[i]);
    }
    total
}

/// Inverts the one-based global ordinal without enumerating earlier arrays.
///
/// # Panics
/// Panics if the ordinal is zero.
pub fn from_ordinal(ordinal: &BigUint) -> DistArray {
    assert!(*ordinal > BigUint::from(0u32), "ordinals are one-based");
    let mut counts = COUNTS
        .get_or_init(|| Mutex::new(OrdinalCounts::new()))
        .lock()
        .expect("ordinal count cache poisoned");
    let mut n = 1;
    loop {
        counts.ensure_loci(n);
        if ordinal <= &counts.totals[n] {
            break;
        }
        n += 1;
    }
    let mut rank = ordinal - &counts.totals[n - 1] - 1u32;
    let mut xs = vec![0];
    let mut x_max = 0;
    for i in 1..n {
        for label in 0..=x_max + 1 {
            if label == xs[i - 1] {
                continue;
            }
            let next_max = x_max.max(label);
            let block = &counts.completions[n - i - 1][next_max];
            if rank < *block {
                xs.push(label);
                x_max = next_max;
                break;
            }
            rank -= block;
        }
    }
    xs.into()
}

#[cfg(test)]
mod ordinal_tests {
    use super::*;
    use crate::plants::dist_array::{
        count_distribute_instances, ordinal_index, DistArrayGenerator,
    };

    #[test]
    fn matches_library_and_generator_order() {
        let mut offset = BigUint::from(0u32);
        for n_loci in 1..=8 {
            for (index, xs) in DistArrayGenerator::new(n_loci).enumerate() {
                let rank = to_ordinal(&xs);
                assert_eq!(rank, &offset + BigUint::from(index + 1), "xs = {xs:?}");
                assert_eq!(rank, &offset + BigUint::from(ordinal_index(&xs)));
            }
            offset += count_distribute_instances(n_loci);
        }
    }

    #[test]
    fn cache_extends_without_changing_previous_counts() {
        let mut counts = OrdinalCounts::new();
        for n in 1..=12 {
            let previous = counts.completions.clone();
            counts.ensure_loci(n);
            for (row, old) in counts.completions.iter().zip(&previous) {
                assert_eq!(&row[..old.len()], old);
            }
            assert_eq!(
                counts.completions[n - 1][0],
                BigUint::from(count_distribute_instances(n))
            );
        }
        let previous = counts.completions.clone();
        counts.ensure_loci(5);
        assert_eq!(counts.completions, previous);
    }

    #[test]
    fn ranks_large_arrays_beyond_usize() {
        let first = DistArray::from((0..30).map(|i| i % 2).collect::<Vec<_>>());
        let last = DistArray::from((0..30).collect::<Vec<_>>());
        let previous_last = DistArray::from((0..29).collect::<Vec<_>>());
        assert_eq!(to_ordinal(&first), to_ordinal(&previous_last) + 1u32);
        let last_rank = to_ordinal(&last);
        assert!(last_rank > to_ordinal(&first));
        assert!(last_rank > BigUint::from(usize::MAX));
    }

    #[test]
    #[should_panic(expected = "a distribute array must be nonempty")]
    fn rejects_empty_arrays() {
        to_ordinal(&DistArray::from(Vec::<usize>::new()));
    }
}
