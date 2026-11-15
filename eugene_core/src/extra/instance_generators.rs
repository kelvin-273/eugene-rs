use crate::plants::bit_array;
use rand::Rng;

/// Generates a population of `SingleChromGenotype`s from an array
pub fn distarray_to_homo(v: &[usize]) -> Vec<bit_array::SingleChromGenotype> {
    dbg!(v);
    let n_loci = v.len();
    let n_pop0 = v.iter().max().map(|&length| length + 1).unwrap_or(0);
    let mut xs = vec![vec![(false, false); n_loci]; n_pop0];
    for (i, x) in v.iter().enumerate() {
        xs[*x][i] = (true, true);
    }
    dbg!(&xs);
    xs.iter()
        .map(|x| bit_array::SingleChromGenotype::new(x.clone()))
        .collect()
}

/// Reads the bundled example genotype arrays from disk.
pub fn read_arrays() -> std::io::Result<Vec<(usize, Vec<bit_array::SingleChromGenotype>)>> {
    use std::io;
    let mut out = Vec::new();
    let mut lines = io::stdin().lines();
    while let Some(Ok(s)) = lines.next() {
        out.push(parse_homozygous(s.as_str()));
    }
    Ok(out)
}

/// Parses homozygous genotypes from the textual instance format.
pub fn parse_homozygous(s: &str) -> (usize, Vec<bit_array::SingleChromGenotype>) {
    let mut v = Vec::new();
    for w in s.split_whitespace() {
        let x: usize = w.parse().unwrap();
        v.push(x);
    }
    (v.len(), distarray_to_homo(&v))
}

type DistArray = Vec<usize>;

/// Randomly selects a canonical distribute instance with no equal adjacent labels.
/// Sampling is not uniform over all instances of the given size.
pub fn random_distribute_instance<R: Rng + ?Sized>(n_loci: usize, rng: &mut R) -> DistArray {
    let mut out = vec![0; n_loci];
    let mut x_max = 0;
    for i in 1..n_loci {
        // Allow every existing label and one new label, excluding the previous
        // label by shifting draws at or above it up by one.
        out[i] = rng.random_range(0..=x_max);
        out[i] += (out[i] >= out[i - 1]) as usize;
        x_max = x_max.max(out[i]);
    }
    out
}
