//! ilogb(x) implementation.
//!
//! Extracts unbiased exponent from IEEE-754 bits, with normalization for
//! subnormals. Matches glibc behavior for zero, NaN, and infinity.

const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;
const EXP_MASK: u64 = 0x7ff0_0000_0000_0000u64;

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
    static ZERO: f64 = 0.0;
    let mut sink = 0.0;
    // SAFETY: the load and store access valid initialized storage.
    // Volatile accesses keep the division that raises INVALID at run time.
    unsafe {
        let zero = core::ptr::read_volatile(&ZERO);
        core::ptr::write_volatile(&mut sink, super::domain_nan(zero));
    }
    match magnitude {
        0 => FP_ILOGB0,
        EXP_MASK => i32::MAX,
        _ => FP_ILOGBNAN,
    }
}
