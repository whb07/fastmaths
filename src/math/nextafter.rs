//! nextafter(x,y) implementation.
//!
//! Moves x to the adjacent representable value in the direction of y by
//! incrementing/decrementing the bit pattern. Handles zero, subnormals, NaNs,
//! and infinities per IEEE-754.

const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;

/// The next representable value after x in the direction of y.
#[inline(always)]
pub fn nextafter(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        // A NaN argument, quieted.
        return x + y;
    }
    if x == y {
        return y;
    }
    if x == 0.0 {
        let sign = y.to_bits() & SIGN_MASK;
        super::utils::raise_underflow();
        return f64::from_bits(sign | 1);
    }
    let mut ux = x.to_bits();
    let sx = ux & SIGN_MASK;
    if x > y {
        if sx == 0 {
            ux -= 1;
        } else {
            ux += 1;
        }
    } else if sx == 0 {
        ux += 1;
    } else {
        ux -= 1;
    }
    let magnitude = ux & !SIGN_MASK;
    if magnitude < f64::MIN_POSITIVE.to_bits() {
        super::utils::raise_underflow();
    } else if magnitude == f64::INFINITY.to_bits() {
        // The adjacent value is infinity even when overflow rounds toward zero.
        super::overflow(sx != 0);
    }
    f64::from_bits(ux)
}
