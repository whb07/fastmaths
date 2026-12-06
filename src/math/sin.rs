//! sin(x) implementation.
//!
//! Thin wrapper around `trig.rs`: unified `pi / 64` Cody-Waite / 64-bit
//! integer Payne-Hanek range reduction and double-double table kernels.

/// Sine (x in radians).
#[inline(always)]
pub fn sin(x: f64) -> f64 {
    super::trig::sin(x)
}
