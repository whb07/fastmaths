//! cos(x) implementation.
//!
//! Thin wrapper around trig.rs: table-driven IBM kernels for small |x|, and
//! glibc's reducers (`reduce_sincos`, `branred`) for larger arguments.

/// Cosine (x in radians).
#[inline(always)]
pub fn cos(x: f64) -> f64 {
    super::trig::cos(x)
}
