//! ilogb(x) implementation.
//!
//! Extracts unbiased exponent from IEEE-754 bits, with normalization for
//! subnormals. Matches glibc behavior for zero, NaN, and infinity.

const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;
const EXP_MASK: u64 = 0x7ff0_0000_0000_0000u64;
const MANT_MASK: u64 = 0x000f_ffff_ffff_ffffu64;

// glibc's FP_ILOGB0 / FP_ILOGBNAN: both INT_MIN on x86 (sysdeps/x86/bits/
// fp-logb.h), and -INT_MAX / INT_MAX elsewhere (bits/fp-logb.h). Infinity is
// INT_MAX everywhere.
#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
pub(crate) const FP_ILOGB0: i32 = i32::MIN;
#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
pub(crate) const FP_ILOGBNAN: i32 = i32::MIN;
#[cfg(not(any(target_arch = "x86_64", target_arch = "x86")))]
pub(crate) const FP_ILOGB0: i32 = -i32::MAX;
#[cfg(not(any(target_arch = "x86_64", target_arch = "x86")))]
pub(crate) const FP_ILOGBNAN: i32 = i32::MAX;

/// The unbiased exponent of x as an integer. As glibc: `i32::MAX` for inf;
/// for 0 and NaN `i32::MIN` on x86, -`i32::MAX` and `i32::MAX` elsewhere.
#[inline(always)]
pub fn ilogb(x: f64) -> i32 {
    let ux = x.to_bits() & !SIGN_MASK;
    if ux == 0 {
        return FP_ILOGB0;
    }
    if (ux & EXP_MASK) == EXP_MASK {
        return if ux == EXP_MASK {
            i32::MAX
        } else {
            FP_ILOGBNAN
        };
    }
    let exp = ((ux >> 52) & 0x7ff) as i32;
    if exp == 0 {
        let mant = ux & MANT_MASK;
        let k = 63 - mant.leading_zeros();
        return k as i32 - 1074;
    }
    exp - 1023
}
