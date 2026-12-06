//! cos(x) implementation.
//!
//! Thin wrapper around trig.rs: table-driven kernels for small |x|, and
//! Cody-Waite / Payne-Hanek range reduction (`reduce_sincos`,
//! `reduce_large_ph`, `rem_pio2`) for larger arguments.

/// Cosine (x in radians).
#[inline(always)]
pub fn cos(x: f64) -> f64 {
    super::trig::cos(x)
}
