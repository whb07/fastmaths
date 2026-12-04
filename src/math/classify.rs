//! IEEE-754 classification helpers.
//!
//! fpclassify, isfinite, isinf, isnan and signbit on the bits (no
//! floating-point operation, so no flags, and signbit sees the sign of zeros
//! and NaNs).

use super::f64_to_bits;

/// `fpclassify` value for NaN.
pub const FP_NAN: i32 = 0;
/// `fpclassify` value for +-inf.
pub const FP_INFINITE: i32 = 1;
/// `fpclassify` value for +-0.
pub const FP_ZERO: i32 = 2;
/// `fpclassify` value for subnormals.
pub const FP_SUBNORMAL: i32 = 3;
/// `fpclassify` value for normal numbers.
pub const FP_NORMAL: i32 = 4;

/// Whether x is neither infinite nor NaN.
#[inline(always)]
pub fn isfinite(x: f64) -> bool {
    let u = f64_to_bits(x);
    (u & 0x7ff0_0000_0000_0000u64) != 0x7ff0_0000_0000_0000u64
}

/// Whether x is +-inf.
#[inline(always)]
pub fn isinf(x: f64) -> bool {
    let u = f64_to_bits(x);
    (u & 0x7fff_ffff_ffff_ffffu64) == 0x7ff0_0000_0000_0000u64
}

/// Whether x is a NaN.
#[inline(always)]
pub fn isnan(x: f64) -> bool {
    let u = f64_to_bits(x);
    (u & 0x7ff0_0000_0000_0000u64) == 0x7ff0_0000_0000_0000u64
        && (u & 0x000f_ffff_ffff_ffffu64) != 0
}

/// Whether the sign bit of x is set (also for -0 and negative NaNs).
#[inline(always)]
pub fn signbit(x: f64) -> bool {
    (f64_to_bits(x) >> 63) != 0
}

/// The class of x: one of `FP_NAN`, `FP_INFINITE`, `FP_ZERO`, `FP_SUBNORMAL`, `FP_NORMAL`.
#[inline(always)]
pub fn fpclassify(x: f64) -> i32 {
    let u = f64_to_bits(x);
    let e = (u >> 52) & 0x7ff;
    let mant = u & 0x000f_ffff_ffff_ffffu64;
    if e == 0x7ff {
        if mant == 0 { FP_INFINITE } else { FP_NAN }
    } else if e == 0 {
        if mant == 0 { FP_ZERO } else { FP_SUBNORMAL }
    } else {
        FP_NORMAL
    }
}
