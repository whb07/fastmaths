//! ilogb(x) implementation.
//!
//! Extracts unbiased exponent from IEEE-754 bits, with normalization for
//! subnormals. Matches glibc behavior for zero, NaN, and infinity.

const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;
const EXP_MASK: u64 = 0x7ff0_0000_0000_0000u64;

/// Return value of [`ilogb`] for `±0.0` (`i32::MIN` on x86/x86_64, `-i32::MAX` elsewhere).
#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
pub const FP_ILOGB0: i32 = i32::MIN;
/// Return value of [`ilogb`] for `NaN` (`i32::MIN` on x86/x86_64, `i32::MAX` elsewhere).
#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
pub const FP_ILOGBNAN: i32 = i32::MIN;
/// Return value of [`ilogb`] for `±0.0` (`i32::MIN` on x86/x86_64, `-i32::MAX` elsewhere).
#[cfg(not(any(target_arch = "x86_64", target_arch = "x86")))]
pub const FP_ILOGB0: i32 = -i32::MAX;
/// Return value of [`ilogb`] for `NaN` (`i32::MIN` on x86/x86_64, `i32::MAX` elsewhere).
#[cfg(not(any(target_arch = "x86_64", target_arch = "x86")))]
pub const FP_ILOGBNAN: i32 = i32::MAX;

/// The unbiased exponent of `x` as an integer.
///
/// Raises `INVALID` and returns [`FP_ILOGB0`] for `±0.0`, [`FP_ILOGBNAN`] for
/// `NaN`, and `i32::MAX` for `±∞`, matching glibc's target conventions.
#[inline(always)]
pub fn ilogb(x: f64) -> i32 {
    let ux = x.to_bits() & !SIGN_MASK;
    let exp = (ux >> 52) as i32;
    if (1..0x7ff).contains(&exp) {
        return exp - 1023;
    }
    if exp == 0 && ux != 0 {
        return 63 - ux.leading_zeros() as i32 - 1074;
    }
    ilogb_exception(ux)
}

#[cold]
#[inline(never)]
fn ilogb_exception(magnitude: u64) -> i32 {
    super::utils::raise_invalid();
    match magnitude {
        0 => FP_ILOGB0,
        EXP_MASK => i32::MAX,
        _ => FP_ILOGBNAN,
    }
}
