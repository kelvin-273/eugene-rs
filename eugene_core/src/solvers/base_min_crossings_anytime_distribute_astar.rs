//! Weighted anytime A* for distribute instances.

use super::base_min_crossings_distribute_astar::{
    branching_general, compute_crossing_schedule, AstarNode, Config,
};
use crate::plants::dist_array::{canonical_dist_array, DistArray};
use crate::solution::{CrossingSchedule, TreeType};
use bit_vec::BitVec;
use std::cmp::{Ordering, Reverse};
use std::collections::{BinaryHeap, HashMap};

struct Entry {
    priority: f64,
    serial: usize,
    node: AstarNode,
}

impl PartialEq for Entry {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Entry {}
impl PartialOrd for Entry {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Entry {
    fn cmp(&self, other: &Self) -> Ordering {
        self.priority
            .total_cmp(&other.priority)
            .then_with(|| self.serial.cmp(&other.serial))
    }
}

// Costs are doubled, as in Distribute A*. Subtract the terminal value (2)
// so the heuristic estimates the remaining cost to a single gamete. The
// final selfing is common to every nontrivial solution.
fn heuristic(node: &AstarNode) -> usize {
    let xs = node.dist_array();
    let segments = 1 + xs.windows(2).filter(|pair| pair[0] != pair[1]).count();
    segments + xs.n_pop() - 2
}

/// A resumable search yielding strictly improving crossing schedules.
///
/// Exhausting the iterator proves the last schedule optimal. Each `next()`
/// searches until an improvement is found or the frontier is exhausted; it
/// does not impose a time limit. Dropping the iterator stops further search.
pub struct AnytimeDistribute {
    open: BinaryHeap<Reverse<Entry>>,
    best_g: HashMap<DistArray, usize>,
    incumbent_g: Option<usize>,
    weight: f64,
    serial: usize,
}

/// Searches for breeding programs using weighted anytime Distribute A*.
///
/// Nodes are ordered by `g + weight * h`, while pruning uses the admissible
/// unweighted bound `g + h`. Better paths reopen previously expanded states.
/// The weight stays fixed; continuing after a solution refines the incumbent
/// until optimality is established. Weight 1 gives ordinary A* ordering.
/// Empty input yields no schedules; an existing target yields zero crossings.
/// Labels are canonicalized, and repeated adjacent labels are supported.
///
/// # Panics
/// Panics if `weight` is not finite or is less than 1.
///
/// # Examples
/// ```
/// use eugene_core::plants::dist_array::dist_array;
/// use eugene_core::solvers::base_min_crossings_anytime_distribute_astar::breeding_program_distribute_anytime;
/// let best = breeding_program_distribute_anytime(&dist_array![0, 1, 0], 2.0)
///     .last().unwrap();
/// assert_eq!(best.crossings(), 3);
/// ```
pub fn breeding_program_distribute_anytime(xs: &DistArray, weight: f64) -> AnytimeDistribute {
    assert!(
        weight.is_finite() && weight >= 1.0,
        "weight must be finite and at least 1"
    );
    let mut search = AnytimeDistribute {
        open: BinaryHeap::new(),
        best_g: HashMap::new(),
        incumbent_g: None,
        weight,
        serial: 0,
    };
    if !xs.is_empty() {
        search.push(AstarNode::new(&canonical_dist_array(xs)));
    }
    search
}

impl AnytimeDistribute {
    fn push(&mut self, node: AstarNode) {
        self.best_g.insert(node.dist_array().clone(), node.g());
        self.open.push(Reverse(Entry {
            priority: node.g() as f64 + self.weight * heuristic(&node) as f64,
            serial: self.serial,
            node,
        }));
        self.serial += 1;
    }

    fn cannot_improve(&self, node: &AstarNode) -> bool {
        self.incumbent_g
            .is_some_and(|bound| node.g() + heuristic(node) >= bound)
    }
}

impl Iterator for AnytimeDistribute {
    type Item = CrossingSchedule;

    fn next(&mut self) -> Option<Self::Item> {
        while let Some(Reverse(Entry { node, .. })) = self.open.pop() {
            if self.best_g.get(node.dist_array()) != Some(&node.g()) || self.cannot_improve(&node) {
                continue;
            }
            if node.success() {
                self.incumbent_g = Some(node.g());
                if node.g() == 0 {
                    let n = node.dist_array().len();
                    return Some(CrossingSchedule::new(
                        n,
                        vec![[BitVec::from_elem(n, true), BitVec::from_elem(n, true)]],
                        vec![TreeType::Leaf],
                        vec![0],
                        vec![0],
                    ));
                }
                return Some(compute_crossing_schedule(&node));
            }
            // Keep every redistribution: greedy diving cannot prove optimality.
            for child in branching_general(&node, &Config::new(false, false, false, None)) {
                if !self.cannot_improve(&child)
                    && self
                        .best_g
                        .get(child.dist_array())
                        .is_none_or(|&g| child.g() < g)
                {
                    self.push(child);
                }
            }
        }
        None
    }
}

impl std::iter::FusedIterator for AnytimeDistribute {}

#[cfg(test)]
mod tests {
    use super::super::base_min_crossings_distribute_astar::breeding_program_distribute_general;
    use super::*;
    use crate::plants::dist_array::{dist_array, DistArrayGenerator};

    #[test]
    fn matches_exact_astar_on_small_instances() {
        for n in 2..=6 {
            for xs in DistArrayGenerator::new(n) {
                let expected = breeding_program_distribute_general(
                    &xs,
                    &Config::new(false, false, false, None),
                )
                .unwrap()
                .objective()
                .unwrap();
                for weight in [1.0, 2.0, 10.0] {
                    let solutions: Vec<_> =
                        breeding_program_distribute_anytime(&xs, weight).collect();
                    assert!(solutions
                        .windows(2)
                        .all(|s| s[1].crossings() < s[0].crossings()));
                    assert_eq!(
                        solutions.last().unwrap().crossings(),
                        expected,
                        "{xs:?}, weight {weight}"
                    );
                    assert!(solutions.iter().all(|s| s.n_loci() == n));
                }
            }
        }
    }

    #[test]
    fn empty_target_and_repeated_labels() {
        assert!(breeding_program_distribute_anytime(&dist_array![], 2.0)
            .next()
            .is_none());
        for xs in [dist_array![0], dist_array![7, 7, 7]] {
            let mut search = breeding_program_distribute_anytime(&xs, 2.0);
            let sol = search.next().unwrap();
            assert_eq!(sol.crossings(), 0);
            assert_eq!(sol.n_loci(), xs.len());
            assert!(search.next().is_none());
            assert!(search.next().is_none());
        }
        let sol = breeding_program_distribute_anytime(&dist_array![4, 4, 2, 2, 4], 2.0)
            .last()
            .unwrap();
        assert_eq!(sol.crossings(), 3);
        assert_eq!(sol.n_loci(), 5);
    }

    #[test]
    fn rejects_invalid_weights() {
        for weight in [0.0, 0.9, -1.0, f64::NAN, f64::INFINITY] {
            assert!(
                std::panic::catch_unwind(|| breeding_program_distribute_anytime(
                    &dist_array![0, 1],
                    weight
                ))
                .is_err()
            );
        }
    }
}
