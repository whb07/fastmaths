//! fmin implementation.
//!
//! IEEE 754-2008 minNum: a quiet NaN operand is ignored, a signaling NaN
//! raises `INVALID` and returns a quiet NaN, and `-0.0` is treated as smaller
//! than `+0.0`.

/// The smaller of `x` and `y` (IEEE 754-2008 `minNum`).
///
/// A quiet NaN operand is ignored; a signaling NaN raises `INVALID` and
/// returns a quiet NaN. Note: `-0.0` is treated as smaller than `+0.0`
/// (unlike x86_64 glibc's `minsd`, which returns the second operand when both
/// are zero).
#[inline(always)]
pub fn fmin(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        // One quiet NaN: the other operand. A signaling NaN: a quiet NaN,
        // raising INVALID (IEEE 754-2008 minNum, as glibc).
        return if super::is_snan(x) || super::is_snan(y) {
            super::utils::quiet_nan2(x, y)
        } else if x.is_nan() {
            y
        } else {
            x
        };
    }
    if x < y {
        return x;
    }
    if y < x {
        return y;
    }
    // Equal values (including +-0.0): setting the sign bit when either is
    // -0.0 yields -0.0 < +0.0 and leaves equal nonzero values unchanged.
    f64::from_bits(x.to_bits() | y.to_bits())
}
