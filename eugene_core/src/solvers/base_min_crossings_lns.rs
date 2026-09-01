use crate::abstract_plants::*;
use crate::plants::bit_array::*;
use crate::solvers::base_min_generations_segment;

/// Computes a breeding program for the supplied instance.
pub fn breeding_program(
    n_loci: usize,
    pop_0: &[SingleChromGenotype],
) -> Option<WGen<SingleChromGenotype, SingleChromGamete>> {
    let _initial_solution = base_min_generations_segment::breeding_program(n_loci, pop_0)?;
    unimplemented!();
}
