use std::fmt;
use std::ops::Deref;

use crate::abstract_plants::*;

#[derive(Debug, Clone)]
/// Resource model parameterized by recombination rates between adjacent loci.
pub struct RecRate {
    rec_between_loci: Vec<f64>,
}

#[derive(Debug, Clone)]
/// Resource model using single-point recombination probabilities between adjacent loci.
pub struct SinglePointRecProb {
    rec_between_loci: Vec<f64>,
}

#[derive(Debug, Clone, PartialEq)]
/// Error returned when recombination rates cannot be converted to single-point probabilities.
pub enum RecRateConversionError {
    /// A supplied recombination-rate value is outside the accepted interval.
    InvalidRate {
        /// Position of the invalid value in the input rate vector.
        index: usize,
        /// Supplied rate, which must lie between zero and one half inclusive.
        rate: f64,
    },
}

impl fmt::Display for RecRateConversionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidRate { index, rate } => write!(
                f,
                "rec_rate[{index}] must be in the range [0.0, 0.5], got {rate}"
            ),
        }
    }
}

impl std::error::Error for RecRateConversionError {}

/// Computes the resource requirement of a crossing under a recombination model.
pub trait ResourceModel {
    /// Returns the resources needed to obtain `z` by crossing `x` and `y`.
    fn crossing_resources<A, B>(&self, gamma: f64, x: &A, y: &A, z: &A) -> usize
    where
        A: Diploid<B>,
        B: Haploid;
}

fn validate_single_point_rec_probs(rec_between_loci: &[f64]) {
    assert!(rec_between_loci.iter().all(|&r| (0.0..=1.0).contains(&r)));
    assert!(rec_between_loci.iter().sum::<f64>() <= 1.0);
}

impl RecRate {
    /// Creates a resource model from per-interval recombination rates.
    pub fn new(rec_between_loci: Vec<f64>) -> Self {
        Self { rec_between_loci }
    }

    /// Returns the probability that genotype `x` produces gamete `gx`.
    pub fn probability_gamete<A, B>(&self, x: &A, gx: &B) -> f64
    where
        A: Diploid<B>,
        B: Haploid,
    {
        let v_xu = x.upper().alleles();
        let v_xl = x.lower().alleles();
        let v_gx = gx.alleles();
        assert!(!v_gx.is_empty());
        assert!(v_xu.len() == v_xl.len() && v_xu.len() == v_gx.len());
        //assert!((0..v_gx.len()).all(|i| v_gx[i] == v_xu[i] || v_gx[i] == v_xl[i]));
        // Dynamic programming to calculate the probability of gamete
        let mut dp = [
            if v_gx[0] == v_xu[0] { 0.5 } else { 0.0 }, // upper parent
            if v_gx[0] == v_xl[0] { 0.5 } else { 0.0 }, // lower parent
        ];
        for i in 0..v_gx.len() - 1 {
            // dp[c] is the probability of creating the gamete up to locus i having sourced locus i
            // from the upper (c=0) or lower (c=1) parent
            let r = self.rec_between_loci[i];
            let b_u = if v_gx[i + 1] == v_xu[i + 1] { 1.0 } else { 0.0 };
            let b_l = if v_gx[i + 1] == v_xl[i + 1] { 1.0 } else { 0.0 };

            dp = [
                b_u * (dp[0] * (1.0 - r) + dp[1] * r), // upper parent
                b_l * (dp[1] * (1.0 - r) + dp[0] * r), // lower parent
            ]
        }
        // The probability of creating the gamete is the sum of the probabilities of sourcing it
        // from either parent
        dp[0] + dp[1]
    }

    /// Computes the number of resources (as `f64`) required by a given crossing of `(x, y -> z)`
    /// with a given threshold probability `gamma`.
    ///
    /// # Panics
    ///
    /// Panics if `gamma` is not in the range [0.0, 1.0].
    pub fn crossing_resources<A, B>(&self, gamma: f64, x: &A, y: &A, z: &A) -> usize
    where
        A: Diploid<B>,
        B: Haploid,
    {
        assert!((0.0..=1.0).contains(&gamma));
        let px = self.probability_gamete(x, &z.upper());
        let py = self.probability_gamete(y, &z.lower());
        cost_of_crossing(gamma, px, py).ceil() as usize
    }

    /// Computes the number of resources (as `f64`) required by a given crossing of `(x, y -> z)`
    /// with a given threshold probability `gamma`.
    ///
    /// # Panics
    ///
    /// Panics if `gamma` is not in the range [0.0, 1.0].
    pub fn crossing_resources_f64<A, B>(&self, gamma: f64, x: &A, y: &A, z: &A) -> f64
    where
        A: Diploid<B>,
        B: Haploid,
    {
        assert!((0.0..=1.0).contains(&gamma));
        let px = self.probability_gamete(x, &z.upper());
        let py = self.probability_gamete(y, &z.lower());
        cost_of_crossing(gamma, px, py)
    }
}

impl SinglePointRecProb {
    /// Creates a single-point model from per-interval recombination probabilities.
    pub fn new(rec_between_loci: Vec<f64>) -> Self {
        validate_single_point_rec_probs(&rec_between_loci);
        Self { rec_between_loci }
    }

    /// Returns the probability that genotype `x` produces gamete `gx`.
    pub fn probability_gamete<A, B>(&self, x: &A, gx: &B) -> f64
    where
        A: Diploid<B>,
        B: Haploid,
    {
        let v_xu = x.upper().alleles();
        let v_xl = x.lower().alleles();
        let v_gx = gx.alleles();
        assert!(!v_gx.is_empty());
        assert!(v_xu.len() == v_xl.len() && v_xu.len() == v_gx.len());
        assert!(self.rec_between_loci.len() + 1 == v_gx.len());

        fn common_prefix_len<T: PartialEq>(a: &[T], b: &[T]) -> usize {
            a.iter().zip(b.iter()).take_while(|(x, y)| x == y).count()
        }

        fn common_suffix_len<T: PartialEq>(a: &[T], b: &[T]) -> usize {
            a.iter()
                .rev()
                .zip(b.iter().rev())
                .take_while(|(x, y)| x == y)
                .count()
        }

        let pref_len_u = common_prefix_len(&v_gx, &v_xu);
        let pref_len_l = common_prefix_len(&v_gx, &v_xl);
        let suff_len_u = common_suffix_len(&v_gx, &v_xu);
        let suff_len_l = common_suffix_len(&v_gx, &v_xl);

        fn range_sum(xs: &[f64], start: usize, end: usize) -> f64 {
            if start > end {
                0.0
            } else {
                xs[start..=end].iter().sum()
            }
        }

        fn valid_interval(
            n_loci: usize,
            pref_len: usize,
            suff_len: usize,
        ) -> Option<(usize, usize)> {
            let max_j = n_loci - 2;
            let end = pref_len.checked_sub(1)?.min(max_j);
            let start = n_loci.saturating_sub(suff_len + 1);
            (start <= end).then_some((start, end))
        }

        if self.rec_between_loci.is_empty() {
            return 0.0;
        }

        let n_loci = v_gx.len();
        let upper_first = valid_interval(n_loci, pref_len_u, suff_len_l)
            .map(|(start, end)| range_sum(&self.rec_between_loci, start, end))
            .unwrap_or(0.0);
        let lower_first = valid_interval(n_loci, pref_len_l, suff_len_u)
            .map(|(start, end)| range_sum(&self.rec_between_loci, start, end))
            .unwrap_or(0.0);
        let no_crossover = 1.0 - self.rec_between_loci.iter().sum::<f64>();
        let upper_whole = if pref_len_u == n_loci {
            no_crossover / 2.0
        } else {
            0.0
        };
        let lower_whole = if pref_len_l == n_loci {
            no_crossover / 2.0
        } else {
            0.0
        };

        (upper_first + lower_first) / 2.0 + upper_whole + lower_whole
    }

    /// Computes the number of resources (as `f64`) required by a given crossing of `(x, y -> z)`
    /// with a given threshold probability `gamma`.
    ///
    /// # Panics
    ///
    /// Panics if `gamma` is not in the range [0.0, 1.0].
    pub fn crossing_resources<A, B>(&self, gamma: f64, x: &A, y: &A, z: &A) -> usize
    where
        A: Diploid<B>,
        B: Haploid,
    {
        assert!((0.0..=1.0).contains(&gamma));
        let px = self.probability_gamete(x, &z.upper());
        let py = self.probability_gamete(y, &z.lower());
        cost_of_crossing(gamma, px, py).ceil() as usize
    }

    /// Computes the number of resources (as `f64`) required by a given crossing of `(x, y -> z)`
    /// with a given threshold probability `gamma`.
    ///
    /// # Panics
    ///
    /// Panics if `gamma` is not in the range [0.0, 1.0].
    pub fn crossing_resources_f64<A, B>(&self, gamma: f64, x: &A, y: &A, z: &A) -> f64
    where
        A: Diploid<B>,
        B: Haploid,
    {
        assert!((0.0..=1.0).contains(&gamma));
        let px = self.probability_gamete(x, &z.upper());
        let py = self.probability_gamete(y, &z.lower());
        cost_of_crossing(gamma, px, py)
    }

    /// Returns the number of loci described by this recombination model.
    pub fn n_loci(&self) -> usize {
        self.rec_between_loci.len() + 1
    }
}

impl ResourceModel for RecRate {
    fn crossing_resources<A, B>(&self, gamma: f64, x: &A, y: &A, z: &A) -> usize
    where
        A: Diploid<B>,
        B: Haploid,
    {
        RecRate::crossing_resources(self, gamma, x, y, z)
    }
}

impl ResourceModel for SinglePointRecProb {
    fn crossing_resources<A, B>(&self, gamma: f64, x: &A, y: &A, z: &A) -> usize
    where
        A: Diploid<B>,
        B: Haploid,
    {
        SinglePointRecProb::crossing_resources(self, gamma, x, y, z)
    }
}

impl<T: ResourceModel + ?Sized> ResourceModel for &T {
    fn crossing_resources<A, B>(&self, gamma: f64, x: &A, y: &A, z: &A) -> usize
    where
        A: Diploid<B>,
        B: Haploid,
    {
        (*self).crossing_resources(gamma, x, y, z)
    }
}

impl From<Vec<f64>> for RecRate {
    fn from(rec_between_loci: Vec<f64>) -> Self {
        assert!(rec_between_loci.iter().all(|&r| (0.0..=0.5).contains(&r)));
        RecRate { rec_between_loci }
    }
}

impl From<&[f64]> for RecRate {
    fn from(rec_between_loci: &[f64]) -> Self {
        RecRate::from(rec_between_loci.to_vec())
    }
}

impl From<Vec<f64>> for SinglePointRecProb {
    fn from(rec_between_loci: Vec<f64>) -> Self {
        validate_single_point_rec_probs(&rec_between_loci);
        SinglePointRecProb { rec_between_loci }
    }
}

impl From<&[f64]> for SinglePointRecProb {
    fn from(rec_between_loci: &[f64]) -> Self {
        SinglePointRecProb::from(rec_between_loci.to_vec())
    }
}

impl TryFrom<&RecRate> for SinglePointRecProb {
    type Error = RecRateConversionError;

    fn try_from(rec_rate: &RecRate) -> Result<Self, Self::Error> {
        if let Some((index, &rate)) = rec_rate
            .iter()
            .enumerate()
            .find(|(_, rate)| !(0.0..=0.5).contains(*rate))
        {
            return Err(RecRateConversionError::InvalidRate { index, rate });
        }

        let normalizer = 1.0 + rec_rate.iter().map(|rate| rate / (1.0 - rate)).sum::<f64>();
        let rec_between_loci = rec_rate
            .iter()
            .map(|rate| rate / (1.0 - rate) / normalizer)
            .collect();
        Ok(SinglePointRecProb::new(rec_between_loci))
    }
}

impl RecRate {
    /// Returns the number of loci described by this recombination model.
    pub fn n_loci(&self) -> usize {
        self.rec_between_loci.len() + 1
    }
}

impl Deref for RecRate {
    type Target = [f64];

    fn deref(&self) -> &Self::Target {
        &self.rec_between_loci
    }
}

impl Deref for SinglePointRecProb {
    type Target = [f64];

    fn deref(&self) -> &Self::Target {
        &self.rec_between_loci
    }
}

/// Computes the resource cost of a crossing under the supplied model.
pub fn cost_of_crossing(gamma: f64, px: f64, py: f64) -> f64 {
    assert!((0.0..=1.0).contains(&gamma));
    assert!((0.0..=1.0).contains(&px));
    assert!((0.0..=1.0).contains(&px));
    let rho = px * py;
    match rho {
        0.0 => f64::INFINITY,
        1.0 => 1.0,
        _ => f64::log2(1.0 - gamma) / f64::log2(1.0 - rho),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_rec_rate_probability_gamete_2_loci() {
        use crate::plants::bit_array::{SingleChromGamete, SingleChromGenotype};
        let rec_rate = RecRate::from(vec![0.1]);

        let x = SingleChromGenotype::from_str("01", "10");
        let gx = SingleChromGamete::from_str("01");
        assert_eq!(rec_rate.probability_gamete(&x, &gx), 0.45);
        let gx = SingleChromGamete::from_str("10");
        assert_eq!(rec_rate.probability_gamete(&x, &gx), 0.45);
        let gx = SingleChromGamete::from_str("00");
        assert_eq!(rec_rate.probability_gamete(&x, &gx), 0.05);
        let gx = SingleChromGamete::from_str("11");
        assert_eq!(rec_rate.probability_gamete(&x, &gx), 0.05);

        let x = SingleChromGenotype::from_str("10", "11");
        let gx = SingleChromGamete::from_str("01");
        assert_eq!(rec_rate.probability_gamete(&x, &gx), 0.0);
        let gx = SingleChromGamete::from_str("10");
        assert_eq!(rec_rate.probability_gamete(&x, &gx), 0.5);
        let gx = SingleChromGamete::from_str("00");
        assert_eq!(rec_rate.probability_gamete(&x, &gx), 0.0);
        let gx = SingleChromGamete::from_str("11");
        assert_eq!(rec_rate.probability_gamete(&x, &gx), 0.5);
    }

    #[test]
    fn test_single_point_rec_prob_probability_gamete_2_loci() {
        use crate::plants::bit_array::{SingleChromGamete, SingleChromGenotype};
        let rec_prob = SinglePointRecProb::from(vec![0.2]);

        let x = SingleChromGenotype::from_str("01", "10");
        let gx = SingleChromGamete::from_str("01");
        assert_eq!(rec_prob.probability_gamete(&x, &gx), 0.4);
        let gx = SingleChromGamete::from_str("10");
        assert_eq!(rec_prob.probability_gamete(&x, &gx), 0.4);
        let gx = SingleChromGamete::from_str("00");
        assert_eq!(rec_prob.probability_gamete(&x, &gx), 0.1);
        let gx = SingleChromGamete::from_str("11");
        assert_eq!(rec_prob.probability_gamete(&x, &gx), 0.1);

        let x = SingleChromGenotype::from_str("10", "11");
        let gx = SingleChromGamete::from_str("01");
        assert_eq!(rec_prob.probability_gamete(&x, &gx), 0.0);
        let gx = SingleChromGamete::from_str("10");
        assert_eq!(rec_prob.probability_gamete(&x, &gx), 0.5);
        let gx = SingleChromGamete::from_str("00");
        assert_eq!(rec_prob.probability_gamete(&x, &gx), 0.0);
        let gx = SingleChromGamete::from_str("11");
        assert_eq!(rec_prob.probability_gamete(&x, &gx), 0.5);
    }

    #[test]
    fn test_single_point_rec_prob_try_from_rec_rate() {
        let rec_rate = RecRate::new(vec![0.1, 0.2]);
        let rec_prob = SinglePointRecProb::try_from(&rec_rate).unwrap();

        assert_eq!(rec_prob.rec_between_loci.len(), 2);
        assert!((rec_prob.rec_between_loci[0] - 0.08163265306122448).abs() < 1e-12);
        assert!((rec_prob.rec_between_loci[1] - 0.18367346938775508).abs() < 1e-12);
    }

    #[test]
    fn test_single_point_rec_prob_try_from_empty_rec_rate() {
        let rec_rate = RecRate::new(vec![]);
        let rec_prob = SinglePointRecProb::try_from(&rec_rate).unwrap();

        assert_eq!(rec_prob.rec_between_loci, Vec::<f64>::new());
    }

    #[test]
    fn test_single_point_rec_prob_try_from_rec_rate_rejects_invalid_values() {
        let rec_rate = RecRate::new(vec![0.1, 0.8]);
        let err = SinglePointRecProb::try_from(&rec_rate).unwrap_err();

        assert_eq!(
            err,
            RecRateConversionError::InvalidRate {
                index: 1,
                rate: 0.8
            }
        );
    }

    #[test]
    fn test_single_point_rec_prob_probability_counts_both_orientations() {
        use crate::plants::bit_array::{SingleChromGamete, SingleChromGenotype};
        let rec_prob = SinglePointRecProb::from(vec![0.2]);
        let x = SingleChromGenotype::from_str("00", "00");
        let gx = SingleChromGamete::from_str("00");
        assert_eq!(rec_prob.probability_gamete(&x, &gx), 1.0);
    }

    #[test]
    fn test_single_point_rec_prob_3_loci() {
        use crate::plants::bit_array::{SingleChromGamete, SingleChromGenotype};
        let rec_prob = SinglePointRecProb::from(vec![0.1, 0.2]);
        let x = SingleChromGenotype::from_str("000", "111");
        let gx = SingleChromGamete::from_str("000");
        assert_eq!(rec_prob.probability_gamete(&x, &gx), 0.35);
        let gx = SingleChromGamete::from_str("001");
        assert_eq!(rec_prob.probability_gamete(&x, &gx), 0.1);
        let gx = SingleChromGamete::from_str("010");
        assert_eq!(rec_prob.probability_gamete(&x, &gx), 0.0);
        let gx = SingleChromGamete::from_str("011");
        assert_eq!(rec_prob.probability_gamete(&x, &gx), 0.05);
        let gx = SingleChromGamete::from_str("100");
        assert_eq!(rec_prob.probability_gamete(&x, &gx), 0.05);
        let gx = SingleChromGamete::from_str("101");
        assert_eq!(rec_prob.probability_gamete(&x, &gx), 0.0);
        let gx = SingleChromGamete::from_str("110");
        assert_eq!(rec_prob.probability_gamete(&x, &gx), 0.1);
        let gx = SingleChromGamete::from_str("111");
        assert_eq!(rec_prob.probability_gamete(&x, &gx), 0.35);
    }

    #[test]
    fn test_single_point_rec_prob_3_loci_overlap() {
        use crate::plants::bit_array::{SingleChromGamete, SingleChromGenotype};
        let rec_prob = SinglePointRecProb::from(vec![0.1, 0.2]);
        let x = SingleChromGenotype::from_str("011", "110");
        let gx = SingleChromGamete::from_str("111");
        assert_eq!(rec_prob.probability_gamete(&x, &gx), 0.15000000000000002);
    }

    #[test]
    #[should_panic]
    fn test_single_point_rec_prob_rejects_negative_values() {
        let _ = SinglePointRecProb::new(vec![-0.1]);
    }

    #[test]
    #[should_panic]
    fn test_single_point_rec_prob_rejects_values_greater_than_one() {
        let _ = SinglePointRecProb::new(vec![1.2]);
    }

    #[test]
    #[should_panic]
    fn test_single_point_rec_prob_rejects_sum_greater_than_one() {
        let _ = SinglePointRecProb::new(vec![0.6, 0.5]);
    }

    #[test]
    fn test_cost_of_crossing() {
        use rand::rng;

        let gamma = 0.99;
        assert_eq!(cost_of_crossing(gamma, 1.0, 1.0), 1.0);
        assert!({
            let cost = cost_of_crossing(gamma, 0.5, 0.5);
            16.0 < cost && cost <= 17.0
        });
        assert!({
            use rand::prelude::*;
            let mut rng = rng();
            let px = rng.random_range(0.0..=1.0);
            let py = rng.random_range(0.0..=1.0);
            cost_of_crossing(gamma, px, py) == cost_of_crossing(gamma, py, px)
        });
    }
}
