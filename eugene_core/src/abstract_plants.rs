use std::collections::HashMap;
use std::hash::Hash;
use std::rc::Rc;

/// Describes the chromosome count, locus count, and ploidy of a biological representation.
pub trait BioSize {
    /// Creates an array of sizes where each size is a tuple (n_chrom_i, n_loci_i) is a tuple of
    /// the number of chromosomes in the homologous group and the number of QTL on those
    /// chromosomes
    fn get_sizes(&self) -> Vec<(usize, usize)>;

    /// Returns the number of loci on the specified chromosome.
    fn get_n_loci(&self, chromosome_i: usize) -> usize {
        self.get_sizes()[chromosome_i].1
    }

    /// Returns the number of chromosome groups.
    fn get_n_chrom(&self) -> usize {
        self.get_sizes().len()
    }

    /// Returns the ploidy of the specified chromosome group.
    fn get_n_ploid(&self, chromosome_i: usize) -> usize {
        self.get_sizes()[chromosome_i].0
    }
}

/// Provides indexed access to an allele.
pub trait IndexAllele<Idx> {
    /// Returns the allele at the specified index.
    fn index(&self, idx: Idx) -> Allele;
}

/// Describes a diploid genotype that can be built from gametes and tracked in a pedigree.
pub trait Genotype<B: Gamete<Self>>: Sized + BioSize + std::fmt::Debug {
    /// Wraps this genotype in a history-tracking genotype node.
    fn lift_a(&self) -> WGen<Self, B>;

    /// Reconstructs a genotype from its two haploid gametes.
    fn from_gametes(gx: &B, gy: &B) -> Self;
}

/// Describes a haploid gamete that can be tracked in a pedigree.
pub trait Gamete<A: Genotype<Self>>: Sized + BioSize + std::fmt::Debug {
    /// Wraps this gamete in a history-tracking gamete node.
    fn lift_b(&self) -> WGam<A, Self>;
}

/// Describes a recombination event that turns a genotype into a gamete.
pub trait Crosspoint<A: Genotype<B>, B: Gamete<A>, Data>: std::fmt::Debug {
    /// Produces a gamete using this crosspoint.
    fn cross(&self, x: &A) -> B;

    /// Returns an iterator over crosspoints available for the supplied instance data.
    fn crosspoints(data: &Data) -> Box<dyn std::iter::Iterator<Item = Self>>;
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
/// Binary allele state at a locus.
pub enum Allele {
    /// Absence of the favourable allele at a locus.
    Z,
    /// Presence of the favourable allele at a locus.
    O,
}

impl From<bool> for Allele {
    fn from(value: bool) -> Self {
        match value {
            true => Allele::O,
            false => Allele::Z,
        }
    }
}

impl From<Allele> for bool {
    fn from(val: Allele) -> Self {
        match val {
            Allele::Z => false,
            Allele::O => true,
        }
    }
}

/// Describes a haploid representation that can expose all of its alleles.
pub trait Haploid: IndexAllele<usize> {
    /// Returns the alleles in this haplotype.
    fn alleles(&self) -> Vec<Allele>;
}

/// Describes a diploid representation made up of upper and lower haplotypes.
pub trait Diploid<B: Haploid> {
    /// Returns the upper haplotype.
    fn upper(&self) -> B;

    /// Returns the lower haplotype.
    fn lower(&self) -> B;
}

/// Marker trait for representations with a single chromosome.
pub trait SingleChrom {}

/// Defines the partial-order relation used to discard dominated breeding states.
pub trait Dominance<T> {
    /// Returns whether `x` dominates `y` under this dominance relation.
    fn dom(x: &T, y: &T) -> bool;
}

/// Defines callbacks and traversal orders for breeding-history trees.
pub trait Traverse<A, B, S> {
    /// Visits a genotype node while traversing a breeding history.
    fn f_gen(x: &WGen<A, B>, state: &mut S);

    /// Visits a gamete node while traversing a breeding history.
    fn f_gam(gx: &WGam<A, B>, state: &mut S);

    /// Traverses a genotype history in preorder, invoking the genotype visitor.
    fn traverse_gen_preorder(x: &WGen<A, B>, state: &mut S) {
        Self::f_gen(x, state);
        match &x.history() {
            None => {}
            Some((gx, gy)) => {
                Self::traverse_gam_preorder(gx, state);
                Self::traverse_gam_preorder(gy, state);
            }
        }
    }

    /// Traverses a gamete history in preorder, invoking the gamete visitor.
    fn traverse_gam_preorder(gx: &WGam<A, B>, state: &mut S) {
        Self::f_gam(gx, state);
        gx.history()
            .iter()
            .for_each(|x| Self::traverse_gen_preorder(x, state));
    }

    /// Traverses a genotype history in postorder, invoking the genotype visitor.
    fn traverse_gen_postorder(x: &WGen<A, B>, state: &mut S) {
        match &x.history() {
            None => {}
            Some((gx, gy)) => {
                Self::traverse_gam_postorder(gx, state);
                Self::traverse_gam_postorder(gy, state);
            }
        }
        Self::f_gen(x, state);
    }

    /// Traverses a gamete history in postorder, invoking the gamete visitor.
    fn traverse_gam_postorder(gx: &WGam<A, B>, state: &mut S) {
        gx.history()
            .iter()
            .for_each(|x| Self::traverse_gen_postorder(x, state));
        Self::f_gam(gx, state);
    }
}

/// Defines a feasibility test for a population under particular instance data.
pub trait Feasible<Data>: Sized {
    /// Returns whether the supplied population is feasible for the instance data.
    fn is_feasible(data: &Data, pop: &[Self]) -> bool;
}

#[derive(Debug, PartialEq, Eq, Clone, Copy, Hash)]
/// Selects one of the two haplotypes in a diploid genotype.
pub enum Chrom {
    /// The upper haplotype of a diploid genotype.
    Upper,
    /// The lower haplotype of a diploid genotype.
    Lower,
}

impl From<bool> for Chrom {
    fn from(value: bool) -> Self {
        match value {
            false => Self::Upper,
            true => Self::Lower,
        }
    }
}

///////////////////////////////
//  New version of WGen API  //
///////////////////////////////

#[derive(Debug, PartialEq, Eq)]
/// Reference-counted genotype node that retains the gametes from which it was bred.
pub struct WGen<A, B> {
    head: Rc<WGenSCell<A, B>>,
}

#[derive(Debug, PartialEq, Eq)]
/// Reference-counted gamete node that retains the genotype from which it was produced.
pub struct WGam<A, B> {
    head: Rc<WGamSCell<A, B>>,
}

#[derive(Debug, PartialEq, Eq)]
struct WGenSCell<A, B> {
    genotype: A,
    history: Option<WGamPair<A, B>>,
}

#[derive(Debug, PartialEq, Eq)]
struct WGamSCell<A, B> {
    gamete: B,
    history: Option<Rc<WGenSCell<A, B>>>,
}

type WGamPair<A, B> = (Rc<WGamSCell<A, B>>, Rc<WGamSCell<A, B>>);

impl<A, B> WGen<A, B> {
    /// Creates a founder genotype with no recorded parentage.
    pub fn new(x: A) -> Self {
        Self {
            head: Rc::new(WGenSCell {
                genotype: x,
                history: None,
            }),
        }
    }

    /// Returns the genotype stored by this wrapper.
    pub fn genotype(&self) -> &A {
        &self.head.genotype
    }

    /// Returns the recorded breeding history, when available.
    pub fn history(&self) -> Option<(WGam<A, B>, WGam<A, B>)> {
        self.head
            .history
            .as_ref()
            .map(|(wgl, wgr)| (WGam { head: wgl.clone() }, WGam { head: wgr.clone() }))
    }

    /// Returns the parent genotypes, when this genotype was created by crossing.
    pub fn parents(&self) -> Option<(WGen<A, B>, WGen<A, B>)> {
        let (wgx, wgy) = self.history()?;
        let wx = wgx.history()?;
        let wy = wgy.history()?;
        Some((wx, wy))
    }

    /// Creates a genotype from tracked parental gametes and records their provenance.
    pub fn from_gametes(wgl: &WGam<A, B>, wgr: &WGam<A, B>) -> Self
    where
        A: Genotype<B>,
        B: Gamete<A>,
    {
        Self {
            head: Rc::new(WGenSCell {
                genotype: A::from_gametes(wgl.gamete(), wgr.gamete()),
                history: Some((wgl.head.clone(), wgr.head.clone())),
            }),
        }
    }

    /// Creates or reuses a provenance-tracked genotype in the supplied cache.
    pub fn from_gametes_with_store(
        h: &mut HashMap<A, WGen<A, B>>,
        wgl: &WGam<A, B>,
        wgr: &WGam<A, B>,
    ) -> Self
    where
        A: Genotype<B> + Sized + PartialEq + Eq + Hash + Clone,
        B: Gamete<A> + Clone,
    {
        let x = A::from_gametes(wgl.gamete(), wgr.gamete());
        h.entry(x.clone())
            .or_insert_with(|| Self {
                head: Rc::new(WGenSCell {
                    genotype: x,
                    history: Some((wgl.head.clone(), wgr.head.clone())),
                }),
            })
            .clone()
    }

    /// Produces a gamete using this crosspoint.
    pub fn cross<K, Data>(&self, k: K) -> WGam<A, B>
    where
        K: Crosspoint<A, B, Data>,
        A: Genotype<B>,
        B: Gamete<A>,
    {
        WGam {
            head: Rc::new(WGamSCell {
                gamete: k.cross(self.genotype()),
                history: Some(self.head.clone()),
            }),
        }
    }

    /// Creates a tracked gamete with the supplied crossing function.
    pub fn cross_fn<K: Fn(&A) -> B>(&self, k: K) -> WGam<A, B> {
        WGam {
            head: Rc::new(WGamSCell {
                gamete: k(self.genotype()),
                history: Some(self.head.clone()),
            }),
        }
    }

    /// Creates or reuses a tracked gamete in the supplied cache.
    pub fn cross_with_store<K, Data>(&self, h: &mut HashMap<B, WGam<A, B>>, k: K) -> WGam<A, B>
    where
        K: Crosspoint<A, B, Data>,
        A: Genotype<B>,
        B: Gamete<A> + Sized + PartialEq + Eq + Hash + Clone,
    {
        let g = k.cross(self.genotype());
        h.entry(g.clone())
            .or_insert_with(|| WGam {
                head: Rc::new(WGamSCell {
                    gamete: g,
                    history: Some(self.head.clone()),
                }),
            })
            .clone()
    }

    /// Creates or reuses a tracked gamete using the supplied crossing function.
    pub fn cross_with_store_fn(
        &self,
        h: &mut HashMap<B, WGam<A, B>>,
        k: &dyn Fn(&A) -> B,
    ) -> WGam<A, B>
    where
        B: Sized + PartialEq + Eq + Hash + Clone,
    {
        let g = k(self.genotype());
        h.entry(g.clone())
            .or_insert_with(|| WGam {
                head: Rc::new(WGamSCell {
                    gamete: g,
                    history: Some(self.head.clone()),
                }),
            })
            .clone()
    }

    /// Returns the number of generations represented by this history.
    pub fn generations(&self) -> usize {
        unimplemented!()
    }

    /// Returns the number of crossings represented by this history.
    pub fn crossings(&self) -> usize {
        unimplemented!()
    }

    /// Returns whether both wrappers share the same history node.
    pub fn ptr_eq(&self, other: &Self) -> bool {
        Rc::ptr_eq(&self.head, &other.head)
    }
}

impl<A, B> WGam<A, B> {
    /// Creates a founder gamete with no recorded source genotype.
    pub fn new(gx: B) -> Self {
        Self {
            head: Rc::new(WGamSCell {
                gamete: gx,
                history: None,
            }),
        }
    }

    /// Returns the gamete stored by this wrapper.
    pub fn gamete(&self) -> &B {
        &self.head.gamete
    }

    /// Returns the recorded breeding history, when available.
    pub fn history(&self) -> Option<WGen<A, B>> {
        self.head
            .history
            .as_ref()
            .map(|wx| WGen { head: wx.clone() })
    }

    /// Creates a tracked gamete produced from the supplied tracked genotype.
    pub fn new_from_genotype(gx: B, wx: WGen<A, B>) -> Self {
        Self {
            head: Rc::new(WGamSCell {
                gamete: gx,
                history: Some(wx.head.clone()),
            }),
        }
    }

    /// Returns the number of generations represented by this history.
    pub fn generations(&self) -> usize {
        unimplemented!()
    }

    /// Returns the number of crossings represented by this history.
    pub fn crossings(&self) -> usize {
        unimplemented!()
    }

    /// Returns whether both wrappers share the same history node.
    pub fn ptr_eq(&self, other: &Self) -> bool {
        Rc::ptr_eq(&self.head, &other.head)
    }
}

impl<A, B> Clone for WGen<A, B> {
    fn clone(&self) -> Self {
        Self {
            head: self.head.clone(),
        }
    }
}

impl<A, B> Clone for WGam<A, B> {
    fn clone(&self) -> Self {
        Self {
            head: self.head.clone(),
        }
    }
}
