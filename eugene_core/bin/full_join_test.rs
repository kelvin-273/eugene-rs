use eugene_core::plants::dist_array::{canonical_dist_array, DistArray, DistArrayGenerator};
use eugene_core::solvers::base_min_crossings_distribute_astar::{
    breeding_program_distribute_general, Config,
};
use num_bigint::BigUint;
use serde::{Deserialize, Serialize};

/// One-based lexicographic rank among canonical arrays with the same number of loci.
fn to_ordinal(xs: &DistArray) -> BigUint {
    //let base_n = count_distribute_instances(xs.n_loci());
    //unimplemented!()
    let n = xs.n_loci();
    assert!(n > 0, "a distribute array must be nonempty");
    debug_assert_eq!(xs[0], 0);

    // Build the same completion counts as H_LOOKUP, without a size limit:
    // H(0, x) = 1; H(i, x) = H(i - 1, x + 1) + x * H(i - 1, x).
    let mut counts = vec![vec![BigUint::from(1u32); n]];
    for remaining in 1..n {
        let previous = &counts[remaining - 1];
        let row = (0..n - remaining)
            .map(|x| &previous[x + 1] + &previous[x] * x)
            .collect::<Vec<_>>();
        counts.push(row);
    }

    let mut total = BigUint::from(1u32);
    let mut x_max = 0;
    for i in 1..n {
        let m = xs[i] - usize::from(xs[i - 1] < xs[i]);
        total += &counts[n - i - 1][x_max] * m;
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
    use eugene_core::plants::dist_array::{ordinal_index, DistArrayGenerator};

    #[test]
    fn matches_library_and_generator_order() {
        for n_loci in 1..=8 {
            for (index, xs) in DistArrayGenerator::new(n_loci).enumerate() {
                let rank = to_ordinal(&xs);
                assert_eq!(rank, BigUint::from(index + 1), "xs = {xs:?}");
                assert_eq!(rank, BigUint::from(ordinal_index(&xs)));
            }
        }
    }

    #[test]
    fn ranks_large_arrays_beyond_usize() {
        let first = DistArray::from((0..30).map(|i| i % 2).collect::<Vec<_>>());
        let last = DistArray::from((0..30).collect::<Vec<_>>());
        assert_eq!(to_ordinal(&first), BigUint::from(1u32));
        let last_rank = to_ordinal(&last);
        //assert_eq!(last_rank, count_distribute_instances(30));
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

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
struct CompletedInstances {}

impl CompletedInstances {
    pub fn new() -> Self {
        CompletedInstances {}
    }

    pub fn get(&self, _xs: &DistArray) -> Option<CompletedInstanceResult> {
        unimplemented!()
    }

    pub fn insert(&mut self, _xs: DistArray, result: Option<bool>) {
        let _res_enum = CompletedInstanceResult::from(result);
        unimplemented!()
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
