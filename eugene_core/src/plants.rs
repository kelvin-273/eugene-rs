/// Single-chromosome plant representation backed by fixed-width integers.
pub mod u64_and_u32;

/// Single- and multi-chromosome plant representations backed by boolean vectors.
pub mod vec_of_bools;

/// Compact bit-array single-chromosome plant representation.
pub mod bit_array;

pub mod dist_array;

#[cfg(test)]
mod tests {}
