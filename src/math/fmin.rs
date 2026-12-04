//! fmin implementation.
//!
//! IEEE 754-2008 minNum, as glibc: a quiet NaN operand is ignored, a
//! signaling one gives NaN. Unlike glibc, -0 counts as smaller than +0.

const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;

/// The smaller of x and y; a quiet NaN argument is ignored.
#[inline(always)]
pub fn fmin(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        // One quiet NaN: the other operand. A signaling NaN: a quiet NaN,
        // raising INVALID (IEEE 754-2008 maxNum/minNum, as glibc).
        return if super::is_snan(x) || super::is_snan(y) {
            x + y
        } else if x.is_nan() {
            y
        } else {
            x
        };
    }
    if x == 0.0 && y == 0.0 {
        let sx = x.to_bits() & SIGN_MASK;
        let sy = y.to_bits() & SIGN_MASK;
        if sx != 0 || sy != 0 {
            return f64::from_bits(SIGN_MASK);
        }
        return 0.0;
    }
    if x < y { x } else { y }
}
