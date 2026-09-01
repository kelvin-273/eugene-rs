use eugene_core::plants::dist_array::dist_array;
use eugene_core::solvers::base_min_crossings_distribute_astar;
use std::hint::black_box;

pub fn main() {
    let v = dist_array![0, 1, 0, 2, 3, 1, 2, 0, 3, 1, 4, 2, 0, 3, 1, 2, 4];
    let res = base_min_crossings_distribute_astar::breeding_program_distribute(&v);
    black_box(res);
}
