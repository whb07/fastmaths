//! logb(x) implementation.
//!
//! Returns unbiased exponent as a floating value; handles subnormals by
//! normalization and returns ±inf/NaN per IEEE-754.

const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;

/// The unbiased exponent of x as a float.
#[inline(always)]
pub fn logb(x: f64) -> f64 {
    let ux = x.to_bits() & !SIGN_MASK;
    let exp = (ux >> 52) as i32;
    if (1..0x7ff).contains(&exp) {
        return (exp - 1023) as f64;
    }
    if ux == 0 {
        return super::utils::div_by_zero(-1.0);
    }
    if exp == 0x7ff {
        return if ux == f64::INFINITY.to_bits() {
            f64::INFINITY
        } else {
            super::utils::quiet_nan(x)
        };
    }
    // A subnormal is a 52-bit integer times 2^-1074.
    (63 - ux.leading_zeros() as i32 - 1074) as f64
}
