//! fdim(x,y) implementation.
//!
//! x - y if x > y, else +0; a NaN argument is returned quieted.

/// Positive difference: x - y if x > y, else +0.
#[inline(always)]
pub fn fdim(x: f64, y: f64) -> f64 {
    if x > y {
        x - y
    } else if x <= y {
        0.0
    } else {
        // A NaN argument, quieted.
        super::utils::quiet_nan2(x, y)
    }
}
