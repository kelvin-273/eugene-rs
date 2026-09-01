use crate::abstract_plants::{Crosspoint, Dominance, WGam, WGen};
use crate::plants::bit_array::*;
use crate::plants::dist_array::DistArray;
use crate::solution::{BaseSolution, Objective};
use std::collections::HashSet;

/// Computes a breeding program for the supplied instance.
pub fn breeding_program(n_loci: usize, pop_0: &[SingleChromGenotype]) -> Option<BaseSolution> {
    let ideotype = SingleChromGenotype::ideotype(n_loci);
    if pop_0.contains(&ideotype) {
        return Some(WGen::new(ideotype).to_base_sol(n_loci, Objective::Generations));
    }
    let pop_0: Vec<WGen<SingleChromGenotype, _>> =
        pop_0.iter().map(|x| WGen::new(x.clone())).collect();
    let mut h: HashSet<SingleChromGamete> = HashSet::new();
    let mut contained_gametes: Vec<WGam<SingleChromGenotype, SingleChromGamete>> = vec![];
    for wx in pop_0 {
        for gx in CrosspointBitVec::crosspoints(&n_loci).map(|k| k.cross(wx.genotype())) {
            if !h.contains(&gx) {
                let wgx = WGam::new_from_genotype(gx.clone(), wx.clone());
                h.insert(gx);
                contained_gametes.push(wgx);
            }
        }
    }
    contained_gametes = filter_non_dominating_fn(contained_gametes, |wgx, wgy| {
        DomGamete::dom(wgx.gamete(), wgy.gamete())
    });
    let ideotype_gamete = SingleChromGamete::ideotype(n_loci);
    while !h.contains(&ideotype_gamete) {
        let mut v = vec![];
        for i in 0..contained_gametes.len() {
            for j in i + 1..contained_gametes.len() {
                let wgx = &contained_gametes[i];
                let wgy = &contained_gametes[j];
                let wz = WGen::from_gametes(wgx, wgy);
                for k in CrosspointBitVec::crosspoints(&n_loci) {
                    let gz = k.cross(wz.genotype());
                    if !h.contains(&gz) {
                        let wgz = WGam::new_from_genotype(gz.clone(), wz.clone());
                        h.insert(gz);
                        v.push(wgz);
                    }
                }
            }
        }
        contained_gametes =
            filter_non_dominating_fn(v, |wgx, wgy| DomGamete::dom(wgx.gamete(), wgy.gamete()));
    }
    let wg_star = contained_gametes.first().expect("hash map doesn't have g*");
    let wx_star = WGen::from_gametes(wg_star, wg_star);
    Some(wx_star.to_base_sol(n_loci, Objective::Generations))
}

/// Computes a lower bound on generations using dominance relations.
pub fn min_generations_dominator(n_loci: usize, pop_0: &[SingleChromGenotype]) -> usize {
    let ideotype = SingleChromGenotype::ideotype(n_loci);
    if pop_0.contains(&ideotype) {
        return 0;
    }
    let pop_0: Vec<WGen<SingleChromGenotype, _>> =
        pop_0.iter().map(|x| WGen::new(x.clone())).collect();
    let mut h: HashSet<SingleChromGamete> = HashSet::new();
    let mut contained_gametes: Vec<WGam<SingleChromGenotype, SingleChromGamete>> = vec![];
    for wx in pop_0 {
        for gx in CrosspointBitVec::crosspoints(&n_loci).map(|k| k.cross(wx.genotype())) {
            if !h.contains(&gx) {
                let wgx = WGam::new_from_genotype(gx.clone(), wx.clone());
                h.insert(gx);
                contained_gametes.push(wgx);
            }
        }
    }
    let mut gen = 0;
    contained_gametes = filter_non_dominating_fn(contained_gametes, |wgx, wgy| {
        DomGamete::dom(wgx.gamete(), wgy.gamete())
    });
    let ideotype_gamete = SingleChromGamete::ideotype(n_loci);
    while !h.contains(&ideotype_gamete) {
        gen += 1;
        let mut v = vec![];
        for i in 0..contained_gametes.len() {
            for j in i + 1..contained_gametes.len() {
                let wgx = &contained_gametes[i];
                let wgy = &contained_gametes[j];
                let wz = WGen::from_gametes(wgx, wgy);
                for k in CrosspointBitVec::crosspoints(&n_loci) {
                    let gz = k.cross(wz.genotype());
                    if !h.contains(&gz) {
                        let wgz = WGam::new_from_genotype(gz.clone(), wz.clone());
                        h.insert(gz);
                        v.push(wgz);
                    }
                }
            }
        }
        contained_gametes =
            filter_non_dominating_fn(v, |wgx, wgy| DomGamete::dom(wgx.gamete(), wgy.gamete()));
    }
    gen + 1
}

/// Computes a breeding program for the supplied instance.
pub fn breeding_program_distribute(xs: &DistArray) -> Option<BaseSolution> {
    let n_loci = xs.n_loci();
    let pop_0 = SingleChromGenotype::init_pop_distribute(xs);
    breeding_program(n_loci, &pop_0)
}

/// Filters values that are dominated by another value.
pub fn filter_non_dominating<T, D>(s: impl IntoIterator<Item = T>) -> Vec<T>
where
    D: Dominance<T>,
{
    let v: Vec<T> = s.into_iter().collect();
    let mut keeps: Vec<bool> = vec![true; v.len()];
    for i in 0..v.len() {
        let x = &v[i];
        for j in i + 1..v.len() {
            let y = &v[j];
            if D::dom(x, y) {
                keeps[j] = false;
            } else if D::dom(y, x) {
                keeps[i] = false;
                break;
            }
        }
    }
    v.into_iter()
        .enumerate()
        .filter_map(|(i, x)| match keeps[i] {
            true => Some(x),
            false => None,
        })
        .collect()
}

/// Filters values that are dominated by another value.
pub fn filter_non_dominating_key<T, U, F, D>(s: impl IntoIterator<Item = T>, key: F) -> Vec<T>
where
    F: Fn(&T) -> &U,
    D: Dominance<U>,
{
    let v: Vec<T> = s.into_iter().collect();
    let mut keeps: Vec<bool> = vec![true; v.len()];
    for i in 0..v.len() {
        let x = &v[i];
        for j in i + 1..v.len() {
            let y = &v[j];
            let _x = key(x);
            let _y = key(y);
            if D::dom(_x, _y) {
                keeps[j] = false;
            } else if D::dom(_y, _x) {
                keeps[i] = false;
                break;
            }
        }
    }
    v.into_iter()
        .enumerate()
        .filter_map(|(i, x)| match keeps[i] {
            true => Some(x),
            false => None,
        })
        .collect()
}

/// Returns a non-dominating subset of `s` where `x` dominates `y` if `func(x, y)` holds.
///
/// Requires that `func` is transitive, i.e. `f(x, y)` and `func(y, z)` implies `func(x, z)`.
pub fn filter_non_dominating_fn<T>(
    s: impl IntoIterator<Item = T>,
    func: impl Fn(&T, &T) -> bool,
) -> Vec<T> {
    let v: Vec<T> = s.into_iter().collect();
    let mut keeps: Vec<bool> = vec![true; v.len()];
    for i in 0..v.len() {
        if !keeps[i] {
            continue;
        }
        let x = &v[i];
        for j in i + 1..v.len() {
            if !keeps[j] {
                continue;
            }
            let y = &v[j];
            if func(x, y) {
                keeps[j] = false;
            } else if func(y, x) {
                keeps[i] = false;
                break;
            }
        }
    }
    v.into_iter()
        .enumerate()
        .filter_map(|(i, x)| match keeps[i] {
            true => Some(x),
            false => None,
        })
        .collect()
}

/// Iterator adaptor that yields only non-dominated items.
pub struct NonDominating<F, I: Iterator> {
    dom: F,
    arr: Vec<I::Item>,
    choice: Vec<bool>,
    n_rem: usize,
}

impl<F, I: Iterator> NonDominating<F, I> {
    /// Collects an iterator and initializes dominance filtering with `dom`.
    pub fn new(iter: I, dom: F) -> Self {
        let arr: Vec<I::Item> = iter.collect();
        let n_rem = arr.len();
        let choice = vec![true; n_rem];
        Self {
            dom,
            arr,
            choice,
            n_rem,
        }
    }
}

impl<F, I> Iterator for NonDominating<F, I>
where
    I: Iterator,
    F: FnMut(&I::Item, &I::Item) -> bool,
{
    type Item = I::Item;

    fn next(&mut self) -> Option<Self::Item> {
        while self.n_rem > 0 && !self.choice[self.n_rem - 1] {
            self.choice.pop();
            self.n_rem -= 1;
            self.arr.pop();
        }
        if !self.arr.is_empty() {
            for j in 0..self.n_rem - 1 {
                if !self.choice[j] {
                } else if (self.dom)(&self.arr[self.n_rem - 1], &self.arr[j]) {
                    self.choice[j] = false;
                } else if (self.dom)(&self.arr[j], &self.arr[self.n_rem - 1]) {
                    self.choice.pop();
                    self.n_rem -= 1;
                    self.arr.pop();
                    break;
                }
            }
            self.choice.pop();
            self.n_rem -= 1;
            return self.arr.pop();
        }
        None
    }
}

/// Extension trait for constructing iterators that filter dominated items.
pub trait IteratorNonDominating: IntoIterator + Sized {
    /// Returns an iterator that removes items dominated by an earlier item.
    fn filter_non_dominating_fn<F>(self, dom: F) -> NonDominating<F, Self::IntoIter>
    where
        F: FnMut(&<Self as IntoIterator>::Item, &<Self as IntoIterator>::Item) -> bool;
}

impl<I> IteratorNonDominating for I
where
    I: IntoIterator + Iterator,
{
    fn filter_non_dominating_fn<F>(self, dom: F) -> NonDominating<F, Self::IntoIter> {
        NonDominating::new(self.into_iter(), dom)
    }
}

//pub trait IteratorNonDominating: Iterator + Sized {
//fn filter_non_dominating_fn<F>(self, dom: F) -> NonDominating<F, Self>;
//}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{random, random_range};

    #[test]
    fn filter_non_dominating_test() {
        #[derive(PartialEq, Eq, PartialOrd, Ord, Debug, Clone, Copy)]
        struct MyInt(i32);
        impl Dominance<MyInt> for MyInt {
            fn dom(x: &MyInt, y: &MyInt) -> bool {
                x.0 >= y.0
            }
        }

        for _ in 0..100 {
            let n: usize = random_range(1..=100);
            let v: Vec<MyInt> = (0..n).map(|_| MyInt(random())).collect();
            let res = filter_non_dominating::<MyInt, MyInt>(v.clone());
            assert_eq!(res.len(), 1);
            assert_eq!(v.iter().max(), res.first());
        }
    }

    #[derive(Debug, PartialEq, Eq)]
    struct Pair {
        a: i32,
        b: i32,
    }
    impl Dominance<Pair> for Pair {
        fn dom(x: &Pair, y: &Pair) -> bool {
            x.a >= y.a && x.b >= y.b
        }
    }
    impl Pair {
        pub fn new(a: i32, b: i32) -> Self {
            Self { a, b }
        }
        fn random() -> Self {
            Self {
                a: random(),
                b: random(),
            }
        }
    }

    #[test]
    fn filter_non_dominating_pair_test() {
        let pairs = vec![
            Pair::new(2, 3),
            Pair::new(4, 5),
            Pair::new(0, 9),
            Pair::new(5, 1),
            Pair::new(5, 0),
            Pair::new(2, 5),
            Pair::new(9, 7),
            Pair::new(5, 4),
            Pair::new(0, 8),
            Pair::new(5, 5),
            Pair::new(6, 2),
            Pair::new(4, 4),
            Pair::new(4, 3),
            Pair::new(2, 2),
            Pair::new(9, 1),
            Pair::new(8, 8),
            Pair::new(4, 3),
            Pair::new(2, 1),
            Pair::new(0, 4),
        ];
        assert_eq!(
            vec![Pair::new(0, 9), Pair::new(9, 7), Pair::new(8, 8),],
            filter_non_dominating::<Pair, Pair>(pairs)
        );

        let pairs = vec![
            Pair::new(2, 3),
            Pair::new(4, 5),
            Pair::new(0, 9),
            Pair::new(5, 1),
            Pair::new(5, 0),
            Pair::new(2, 5),
            Pair::new(5, 4),
            Pair::new(0, 8),
            Pair::new(5, 5),
            Pair::new(6, 2),
            Pair::new(4, 4),
            Pair::new(4, 3),
            Pair::new(2, 2),
            Pair::new(9, 1),
            Pair::new(4, 3),
            Pair::new(2, 1),
            Pair::new(0, 4),
        ];
        assert_eq!(
            vec![
                Pair::new(0, 9),
                Pair::new(5, 5),
                Pair::new(6, 2),
                Pair::new(9, 1),
            ],
            filter_non_dominating::<Pair, Pair>(pairs)
        );

        for _ in 0..100 {
            let n: usize = random_range(1..=100);
            let v: Vec<Pair> = (0..n).map(|_| Pair::random()).collect();
            let res = filter_non_dominating::<Pair, Pair>(v);
            assert!(!res.is_empty());
            for i in 0..res.len() {
                for j in 0..i {
                    let x = &res[i];
                    let y = &res[j];
                    assert!((x.a < y.a || x.b < y.b) && (x.a > y.a || x.b > y.b));
                }
            }
        }
    }

    #[test]
    fn bitvec_breeding_program_4_zigzag_test() {
        use crate::plants::bit_array::*;
        let n_loci = 4;
        let pop_0 = vec![SingleChromGenotype::from_str("0101", "1010")];
        assert_eq!(
            2,
            breeding_program(n_loci, &pop_0)
                .expect("infeasible")
                .objective
        );
    }

    #[test]
    fn bitvec_breeding_program_4_dist_zigzag_test() {
        use crate::plants::bit_array::*;
        let n_loci = 4;
        let pop_0 = vec![
            SingleChromGenotype::from_str("0101", "0101"),
            SingleChromGenotype::from_str("1010", "1010"),
        ];
        let op_sol = breeding_program(n_loci, &pop_0);
        dbg!(&op_sol);
        assert_eq!(3, op_sol.expect("infeasible").objective);
    }

    #[test]
    fn bitvec_breeding_program_dist_test() {
        use crate::extra::instance_generators;
        fn tester(actual: usize, v: &[usize]) {
            let pop_0 = instance_generators::distarray_to_homo(v);
            let n_loci = v.len();
            let op_sol = breeding_program(n_loci, &pop_0);
            dbg!(&op_sol);
            assert_eq!(actual, op_sol.expect("infeasible").objective);
        }
        tester(2, &[0, 1]);
        tester(3, &[0, 1, 0]);
        tester(3, &[0, 1, 2, 0]);
        tester(4, &[0, 1, 0, 2, 1]);
    }

    #[test]
    fn enumerator_dominance_test() {
        use rand::rng;
        let n_loci = 10;
        let n_pop = 5;
        let mut rng = rng();
        for _ in 0..10 {
            let pop_0 = SingleChromGenotype::init_pop_random(&mut rng, n_loci, n_pop);
            let sol1 = breeding_program(n_loci, &pop_0);
            let sol2 =
                crate::solvers::base_min_generations_enumerator::breeding_program(n_loci, &pop_0);
            assert!(sol1.is_some());
            assert!(sol2.is_some());
            assert_eq!(sol1.unwrap().objective, sol2.unwrap().objective);
        }
    }

    #[test]
    fn non_dominating_test() {
        let u = vec![1, 2, 2, 3, 3];
        let v: Vec<i32> = u
            .into_iter()
            .filter_non_dominating_fn(|x, y| x >= y)
            .collect();
        assert_eq!(v, vec![3])
    }
}
