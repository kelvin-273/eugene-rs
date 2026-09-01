use crate::abstract_plants::*;
use crate::extra::visualisation;
use crate::extra::visualisation::Draw;
use std::str::FromStr;

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
/// Compact bit-array representation of a single-chromosome gamete.
pub struct SingleChromGamete {
    /// Allele values, ordered by locus.
    pub array: Vec<bool>,
}

impl SingleChromGamete {
    /// Creates a gamete from its ordered allele values.
    pub fn new(array: Vec<bool>) -> Self {
        Self { array }
    }

    /// Creates the all-favourable ideotype for the requested number of loci.
    pub fn ideotype(n_loci: usize) -> Self {
        Self {
            array: vec![true; n_loci],
        }
    }

    #[allow(clippy::should_implement_trait)]
    /// Parses a gamete from a string of `0` and `1` characters.
    pub fn from_str(s: &str) -> Self {
        <Self as FromStr>::from_str(s).expect("invalid bit string")
    }
}

impl FromStr for SingleChromGamete {
    type Err = &'static str;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let array = s
            .chars()
            .map(|c| match c {
                '0' => Ok(false),
                '1' => Ok(true),
                _ => Err("non-01 character entered!"),
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self { array })
    }
}

impl BioSize for SingleChromGamete {
    fn get_sizes(&self) -> Vec<(usize, usize)> {
        vec![(1, self.array.len())]
    }
}

impl Gamete<SingleChromGenotype> for SingleChromGamete {
    fn lift_b(&self) -> WGam<SingleChromGenotype, Self> {
        WGam::new(self.clone())
    }
}

impl IndexAllele<usize> for SingleChromGamete {
    fn index(&self, idx: usize) -> Allele {
        Allele::from(self.array[idx])
    }
}

impl Haploid for SingleChromGamete {
    fn alleles(&self) -> Vec<Allele> {
        self.array.iter().map(|x| Allele::from(*x)).collect()
    }
}

impl Draw for SingleChromGamete {
    fn view_box_size(&self) -> Option<(usize, usize)> {
        Some((
            self.get_n_loci(0) * visualisation::BLOCKSIZE + 1,
            self.get_n_chrom() * visualisation::BLOCKSIZE + 1,
        ))
    }

    fn draw(&self) -> svg::node::element::Group {
        visualisation::draw_gam_base(self, (0, 0))
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
/// Compact bit-array representation of a single-chromosome diploid genotype.
pub struct SingleChromGenotype {
    /// Paired upper and lower allele values, ordered by locus.
    pub array: Vec<(bool, bool)>,
}

impl SingleChromGenotype {
    /// Creates a diploid genotype from paired allele values.
    pub fn new(array: Vec<(bool, bool)>) -> Self {
        Self { array }
    }

    /// Creates the all-favourable ideotype for the requested number of loci.
    pub fn ideotype(n_loci: usize) -> Self {
        Self {
            array: vec![(true, true); n_loci],
        }
    }

    /// Creates a genotype from its upper and lower binary allele strings.
    pub fn from_str(s1: &str, s2: &str) -> Self {
        assert_eq!(s1.len(), s2.len());
        Self {
            array: SingleChromGamete::from_str(s1)
                .array
                .into_iter()
                .zip(SingleChromGamete::from_str(s2).array)
                .collect(),
        }
    }
}

impl BioSize for SingleChromGenotype {
    fn get_sizes(&self) -> Vec<(usize, usize)> {
        vec![(2, self.array.len())]
    }
}
impl Genotype<SingleChromGamete> for SingleChromGenotype {
    fn lift_a(&self) -> WGen<Self, SingleChromGamete> {
        WGen::new(self.clone())
    }

    fn from_gametes(gx: &SingleChromGamete, gy: &SingleChromGamete) -> Self {
        assert_eq!(gx.get_sizes(), gy.get_sizes());
        Self {
            array: gx
                .array
                .iter()
                .zip(gy.array.iter())
                .map(|(a, b)| (*a, *b))
                .collect(),
        }
    }
}

impl Diploid<SingleChromGamete> for SingleChromGenotype {
    fn upper(&self) -> SingleChromGamete {
        SingleChromGamete::new((0..self.get_n_loci(0)).map(|i| self.array[i].0).collect())
    }

    fn lower(&self) -> SingleChromGamete {
        SingleChromGamete::new((0..self.get_n_loci(0)).map(|i| self.array[i].1).collect())
    }
}

impl Draw for SingleChromGenotype {
    fn view_box_size(&self) -> Option<(usize, usize)> {
        Some((
            self.get_n_loci(0) * visualisation::BLOCKSIZE + 1,
            self.get_n_chrom() * visualisation::BLOCKSIZE + 1,
        ))
    }

    fn draw(&self) -> svg::node::element::Group {
        visualisation::draw_gen_base(self, (0, 0))
    }
}

#[derive(Debug)]
/// Single-crossover operator for vector-of-bools chromosome representations.
pub struct CrosspointSingleVob {
    start: bool,
    len_prefix: usize,
}

impl CrosspointSingleVob {
    /// Creates a single-crossover operator at the supplied chromosome and locus.
    pub fn new(start: bool, len_prefix: usize) -> Self {
        Self { start, len_prefix }
    }
}

impl Crosspoint<SingleChromGenotype, SingleChromGamete, usize> for CrosspointSingleVob {
    fn cross(&self, x: &SingleChromGenotype) -> SingleChromGamete {
        SingleChromGamete::new(
            (0..x.get_n_loci(0))
                .map(|i| match (self.start, i < self.len_prefix) {
                    (true, true) => x.array[i].0,
                    (true, false) => x.array[i].1,
                    (false, true) => x.array[i].1,
                    (false, false) => x.array[i].0,
                })
                .collect(),
        )
    }

    fn crosspoints(data: &usize) -> Box<dyn std::iter::Iterator<Item = Self>> {
        let _data = *data;
        Box::new([false, true].iter().flat_map(move |start| {
            (0.._data).map(move |len_prefix| CrosspointSingleVob {
                start: *start,
                len_prefix,
            })
        }))
    }
}

#[derive(Debug)]
/// Multi-crossover operator for vector-of-bools chromosome representations.
pub struct CrosspointMultiVob {
    start: bool,
    len_prefix: Vec<usize>,
}

impl CrosspointMultiVob {
    /// Creates a multi-crossover operator from its selected breakpoints.
    pub fn new(start: bool, len_prefix: Vec<usize>) -> Self {
        Self { start, len_prefix }
    }
}

impl Crosspoint<SingleChromGenotype, SingleChromGamete, (usize, usize)> for CrosspointMultiVob {
    fn cross(&self, x: &SingleChromGenotype) -> SingleChromGamete {
        let n_loci = x.array.len();
        let mut j = 0;
        let mut v = Vec::with_capacity(n_loci);
        let mut current_chrom = self.start;
        for (i, vi) in v.iter_mut().enumerate() {
            while j < self.len_prefix.len() && i >= self.len_prefix[j] {
                current_chrom = !current_chrom;
                j += 1;
            }
            *vi = match current_chrom {
                true => x.array[i].0,
                false => x.array[i].1,
            }
        }
        SingleChromGamete::new(v)
    }

    fn crosspoints(_data: &(usize, usize)) -> Box<dyn std::iter::Iterator<Item = Self>> {
        unimplemented!()
    }
}

/// Weak dominance relation for single-chromosome vector-of-bools gametes.
pub struct WeakDomSingle {}

impl Dominance<SingleChromGenotype> for WeakDomSingle {
    fn dom(x: &SingleChromGenotype, y: &SingleChromGenotype) -> bool {
        assert_eq!(x.array.len(), y.array.len());
        x.array
            .iter()
            .zip(y.array.iter())
            .all(|((aa, ab), (ba, bb))| (aa >= ba && ab >= bb) || (aa >= bb && ab >= ba))
    }
}

impl Dominance<SingleChromGamete> for WeakDomSingle {
    fn dom(x: &SingleChromGamete, y: &SingleChromGamete) -> bool {
        assert_eq!(x.array.len(), y.array.len());
        x.array.iter().zip(y.array.iter()).all(|(a, b)| a >= b)
    }
}

impl Feasible<usize> for SingleChromGenotype {
    fn is_feasible(n_loci: &usize, pop: &[Self]) -> bool {
        let mut total = vec![false; *n_loci];
        for x in pop {
            for (i, (a, b)) in x.array.iter().enumerate() {
                total[i] |= a | b;
            }
        }
        total.iter().all(|b| *b)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vob_cross_test() {
        // Want to test that all of the crossings work
        let x = SingleChromGenotype::from_str("00101", "10011");
        assert_eq!(
            CrosspointSingleVob::new(true, 0).cross(&x),
            SingleChromGamete::from_str("10011")
        );
        assert_eq!(
            CrosspointSingleVob::new(true, 1).cross(&x),
            SingleChromGamete::from_str("00011")
        );
        assert_eq!(
            CrosspointSingleVob::new(true, 2).cross(&x),
            SingleChromGamete::from_str("00011")
        );
        assert_eq!(
            CrosspointSingleVob::new(true, 3).cross(&x),
            SingleChromGamete::from_str("00111")
        );
        assert_eq!(
            CrosspointSingleVob::new(true, 4).cross(&x),
            SingleChromGamete::from_str("00101")
        );
        assert_eq!(
            CrosspointSingleVob::new(false, 0).cross(&x),
            SingleChromGamete::from_str("00101")
        );
        assert_eq!(
            CrosspointSingleVob::new(false, 1).cross(&x),
            SingleChromGamete::from_str("10101")
        );
        assert_eq!(
            CrosspointSingleVob::new(false, 2).cross(&x),
            SingleChromGamete::from_str("10101")
        );
        assert_eq!(
            CrosspointSingleVob::new(false, 3).cross(&x),
            SingleChromGamete::from_str("10001")
        );
        assert_eq!(
            CrosspointSingleVob::new(false, 4).cross(&x),
            SingleChromGamete::from_str("10011")
        );
    }
}
