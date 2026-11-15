use eugene_core::plants::dist_array::{canonical_dist_array, DistArray, DistArrayGenerator};
use eugene_core::solvers::base_min_crossings_distribute_astar::{
    breeding_program_distribute_general, Config,
};
use num_bigint::BigUint;
use rangemap::RangeMap;
use serde::{Deserialize, Serialize};
use std::sync::{Mutex, OnceLock};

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
fn to_ordinal(xs: &DistArray) -> BigUint {
    static COUNTS: OnceLock<Mutex<OrdinalCounts>> = OnceLock::new();

    let n = xs.n_loci();
    assert!(n > 0, "a distribute array must be nonempty");
    debug_assert_eq!(xs[0], 0);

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

fn _from_ordinal(_n_xs: BigUint) -> DistArray {
    unimplemented!()
}

#[cfg(test)]
mod ordinal_tests {
    use super::*;
    use eugene_core::plants::dist_array::{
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

/// Represents the result of a completed instance comparison between HEU and OPT.
///
/// # Variants
/// - `HeuEqualsOpt`: Indicates that the heuristic solution equals the optimal solution.
/// - `HeuNotEqualsOpt`: Indicates that the heuristic solution does not equal the optimal
///   solution.
/// - `Timeout`: Indicates that the comparison resulted in a timeout.
///
/// # Examples
/// ```
/// let result = CompletedInstanceResult::HeuEqualsOpt;
/// assert_eq!(Option::<bool>::from(result), Some(true));
///
/// let result = CompletedInstanceResult::HeuNotEqualsOpt;
/// assert_eq!(Option::<bool>::from(result), Some(false));
///
/// let result = CompletedInstanceResult::Timeout;
/// assert_eq!(Option::<bool>::from(result), None);
///
/// let result = CompletedInstanceResult::from(Some(true));
/// assert_eq!(result, CompletedInstanceResult::HeuEqualsOpt);
///
/// let result = CompletedInstanceResult::from(Some(false));
/// assert_eq!(result, CompletedInstanceResult::HeuNotEqualsOpt);
///
/// let result = CompletedInstanceResult::from(None);
/// assert_eq!(result, CompletedInstanceResult::Timeout);
/// ```
#[derive(Debug, PartialEq, Eq, Clone, Copy, Hash, Serialize, Deserialize)]
enum CompletedInstanceResult {
    HeuEqualsOpt,
    HeuNotEqualsOpt,
    Timeout,
}

impl From<Option<bool>> for CompletedInstanceResult {
    /// Creates a CompletedInstanceResult from an `Option<bool>`.
    ///
    /// # Arguments
    /// - `ob`: Whether HEU equals OPT, or `None` for a timeout.
    ///
    /// # Returns
    /// - `CompletedInstanceResult`: The corresponding CompletedInstanceResult.
    ///
    /// # Examples
    /// ```
    /// let result = CompletedInstanceResult::from(Some(true));
    /// assert_eq!(result, CompletedInstanceResult::HeuEqualsOpt);
    ///
    /// let result = CompletedInstanceResult::from(Some(false));
    /// assert_eq!(result, CompletedInstanceResult::HeuNotEqualsOpt);
    ///
    /// let result = CompletedInstanceResult::from(None);
    /// assert_eq!(result, CompletedInstanceResult::Timeout);
    /// ```
    fn from(ob: Option<bool>) -> Self {
        match ob {
            Some(true) => CompletedInstanceResult::HeuEqualsOpt,
            Some(false) => CompletedInstanceResult::HeuNotEqualsOpt,
            None => CompletedInstanceResult::Timeout,
        }
    }
}

impl From<CompletedInstanceResult> for Option<bool> {
    /// Converts the result to an `Option<bool>`.
    ///
    /// # Returns
    /// - `Some(true)`: if HEU equals OPT.
    /// - `Some(false)`: if HEU not equals OPT.
    /// - `None`: if the result is a timeout.
    ///
    /// # Examples
    /// ```
    /// let result = CompletedInstanceResult::HeuEqualsOpt;
    /// assert_eq!(Option::<bool>::from(result), Some(true));
    ///
    /// let result = CompletedInstanceResult::HeuNotEqualsOpt;
    /// assert_eq!(Option::<bool>::from(result), Some(false));
    ///
    /// let result = CompletedInstanceResult::Timeout;
    /// assert_eq!(Option::<bool>::from(result), None);
    /// ```
    fn from(result: CompletedInstanceResult) -> Self {
        match result {
            CompletedInstanceResult::HeuEqualsOpt => Some(true),
            CompletedInstanceResult::HeuNotEqualsOpt => Some(false),
            CompletedInstanceResult::Timeout => None,
        }
    }
}

/// Results stored as coalesced half-open ranges of global canonical ordinals.
/// Missing keys are unprocessed; a stored `Timeout` is a completed attempt.
#[derive(Debug, Default, Clone, PartialEq, Eq, Serialize, Deserialize)]
struct CompletedInstances {
    ranges: RangeMap<BigUint, CompletedInstanceResult>,
}

impl CompletedInstances {
    pub fn new() -> Self {
        Self::default()
    }

    fn canonical_ordinal(xs: &DistArray) -> BigUint {
        assert!(!xs.is_empty(), "a distribute array must be nonempty");
        assert!(
            xs.iter().zip(xs.iter().skip(1)).all(|(a, b)| a != b),
            "adjacent loci must have different labels"
        );
        to_ordinal(&canonical_dist_array(xs))
    }

    /// Looks up an array after canonicalizing its labels.
    pub fn get(&self, xs: &DistArray) -> Option<CompletedInstanceResult> {
        self.ranges.get(&Self::canonical_ordinal(xs)).copied()
    }

    /// Stores or replaces a result, merging adjacent ranges with equal results.
    /// `None` records a timeout, rather than removing the stored result.
    pub fn insert(&mut self, xs: DistArray, result: Option<bool>) {
        let start = Self::canonical_ordinal(&xs);
        let end = &start + 1u32;
        self.ranges.insert(start..end, result.into());
    }
}

#[cfg(test)]
mod completed_instances_tests {
    use super::*;

    #[test]
    fn canonical_labels_share_a_key_and_timeout_is_not_absence() {
        let mut db = CompletedInstances::new();
        let canonical = DistArray::from(vec![0, 1, 0]);
        assert_eq!(db.get(&canonical), None);
        db.insert(DistArray::from(vec![7, 3, 7]), None);
        assert_eq!(db.get(&canonical), Some(CompletedInstanceResult::Timeout));
        db.insert(canonical, Some(false));
        assert_eq!(
            db.get(&DistArray::from(vec![2, 9, 2])),
            Some(CompletedInstanceResult::HeuNotEqualsOpt)
        );
        assert_eq!(db.ranges.len(), 1);
    }

    #[test]
    fn merges_both_neighbors_but_preserves_gaps() {
        let xs: Vec<_> = DistArrayGenerator::new(4).collect();
        let mut db = CompletedInstances::new();
        db.insert(xs[0].clone(), Some(true));
        db.insert(xs[2].clone(), Some(true));
        assert_eq!(db.ranges.len(), 2);
        assert_eq!(db.get(&xs[1]), None);
        db.insert(xs[1].clone(), Some(true));
        assert_eq!(db.ranges.len(), 1);
        let (range, _) = db.ranges.iter().next().unwrap();
        assert_eq!(range.start, to_ordinal(&xs[0]));
        assert_eq!(range.end, to_ordinal(&xs[2]) + 1u32);
    }

    #[test]
    fn overwrites_split_and_then_remerge_ranges() {
        let xs: Vec<_> = DistArrayGenerator::new(4).collect();
        let mut db = CompletedInstances::new();
        for x in &xs {
            db.insert(x.clone(), Some(true));
        }
        db.insert(xs[2].clone(), Some(false));
        assert_eq!(db.ranges.len(), 3);
        for (i, x) in xs.iter().enumerate() {
            assert_eq!(db.get(x), Some(CompletedInstanceResult::from(Some(i != 2))));
        }
        db.insert(xs[2].clone(), Some(true));
        assert_eq!(db.ranges.len(), 1);
    }

    #[test]
    fn merges_across_locus_counts() {
        let mut db = CompletedInstances::new();
        let last = DistArray::from(vec![0, 1, 2]);
        let first = DistArray::from(vec![0, 1, 0, 1]);
        db.insert(last.clone(), Some(true));
        db.insert(first.clone(), Some(true));
        assert_eq!(db.ranges.len(), 1);
        assert_eq!(db.get(&last), db.get(&first));
    }

    #[test]
    fn arbitrary_updates_match_an_uncompressed_map() {
        let xs: Vec<_> = (1..=6).flat_map(DistArrayGenerator::new).collect();
        let mut db = CompletedInstances::new();
        let mut expected = std::collections::BTreeMap::new();
        for step in 0..xs.len() * 3 {
            let x = &xs[(step * 37) % xs.len()];
            let result = [Some(true), Some(false), None][step % 3];
            db.insert(x.clone(), result);
            expected.insert(x.clone(), CompletedInstanceResult::from(result));
            for key in &xs {
                assert_eq!(db.get(key), expected.get(key).copied());
            }
            let ranges: Vec<_> = db.ranges.iter().collect();
            for pair in ranges.windows(2) {
                assert!(pair[0].0.end <= pair[1].0.start);
                assert!(pair[0].0.end != pair[1].0.start || pair[0].1 != pair[1].1);
            }
        }
    }

    #[test]
    #[should_panic(expected = "a distribute array must be nonempty")]
    fn rejects_empty_keys() {
        CompletedInstances::new().get(&DistArray::from(Vec::<usize>::new()));
    }

    #[test]
    #[should_panic(expected = "adjacent loci must have different labels")]
    fn rejects_keys_outside_the_ordinal_domain() {
        CompletedInstances::new().insert(DistArray::from(vec![0, 0]), Some(true));
    }
}

pub fn main() {
    let mut db = CompletedInstances::new();
    let conf_opt = Config::new(false, false, false, None);
    let conf_heu = Config::new(true, false, false, None);

    for n_loci in 2..usize::MAX {
        for xs in DistArrayGenerator::new(n_loci) {
            println!("Solving instance: {:?}", xs);

            // Reverse check
            let rev_xs = canonical_dist_array(&xs.iter().rev().collect());
            if to_ordinal(&xs) <= to_ordinal(&rev_xs) {
                println!(" Already completed in reverse. Skipping.");
                continue;
            }
            if let Some(result) = db.get(&xs) {
                println!(
                    " Already completed with result: {}. Skipping.",
                    match result {
                        CompletedInstanceResult::HeuEqualsOpt => "HEU=OPT",
                        CompletedInstanceResult::HeuNotEqualsOpt => "HEU!=OPT",
                        CompletedInstanceResult::Timeout => "TIMEOUT",
                    }
                );
                continue;
            }

            let Some(res_heu) = breeding_program_distribute_general(&xs, &conf_heu) else {
                println!(" HEU returned None");
                break;
            };
            let Some(res_opt) = breeding_program_distribute_general(&xs, &conf_opt) else {
                println!(" OPT returned None");
                break;
            };

            if !(res_heu.objective() == res_opt.objective()) {
                println!(" HEU!=OPT");
            } else {
                println!(" HEU=OPT");
            }
            let _res = db.get(
                &({
                    let rev = xs.iter().rev().cloned().collect::<DistArray>();
                    canonical_dist_array(&rev)
                }),
            );
            db.insert(xs, Some(res_heu.objective() == res_opt.objective()));
        }
    }
}
