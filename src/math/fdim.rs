//! fdim(x,y) implementation.
//!
//! Computes max(x-y, 0) with IEEE NaN propagation rules. This is a thin helper
//! but kept for libm parity.

#[inline(always)]
pub fn fdim(x: f64, y: f64) -> f64 {
    if x > y {
        x - y
    } else if x <= y {
        0.0
    } else {
        // A NaN argument, quieted.
        x + y
    }
}
