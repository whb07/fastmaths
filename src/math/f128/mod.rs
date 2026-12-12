//! IEEE 754 `binary128` (`F128` / quadruple precision) matching the
//! `aarch64-unknown-linux-gnu` C `long double` in-memory representation (1 sign
//! + 15 exp + 112 fraction = 113-bit significand, 16-byte aligned).
//!
//! Pure-Rust `no_std` software implementation powered by `ExtFloat` (192-bit
//! internal arithmetic), honoring `arch::rounding_mode()` and raising IEEE 754
//! exception flags.

mod math;
#[cfg(test)]
mod tests;
#[cfg(all(
    test,
    any(target_os = "linux", target_os = "macos"),
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
// The tests shared with the other extended format, instantiated for this one.
#[allow(clippy::duplicate_mod)]
#[path = "../ext/tests_exact.rs"]
mod tests_exact;
#[cfg(all(
    test,
    any(target_os = "linux", target_os = "macos"),
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
mod tests_format;

pub use math::{
    FP_ILOGB0, FP_ILOGBNAN, FP_INFINITE, FP_NAN, FP_NORMAL, FP_SUBNORMAL, FP_ZERO, acos, acosh,
    asin, asinh, atan, atan2, atanh, cbrt, ceil, copysign, cos, cosh, erf, erfc, exp, exp2, exp10,
    expm1, fabs, fdim, floor, fma, fmax, fmin, fmod, fpclassify, frexp, hypot, ilogb, isfinite,
    isinf, isnan, j0, j1, jn, ldexp, lgamma, lgamma_r, llrint, llround, ln, log1p, log2, log10,
    logb, lrint, lround, modf, nearbyint, nextafter, pow, remainder, remquo, rint, round, scalbln,
    scalbn, signbit, sin, sincos, sinh, sqrt, tan, tanh, tgamma, trunc, y0, y1, yn,
};

use super::arch::rounding_mode;
use super::ext::{ExtFloat, ext_float_ops, ext_to_f32, ext_to_f64, round_ext_to_ieee};
use super::utils::{
    div_by_zero as raise_div_by_zero_f64, overflow as raise_overflow_f64, raise_inexact,
    raise_invalid, raise_underflow,
};
use core::cmp::Ordering;
use core::fmt;
use core::ops::Neg;

const SIGN_BIT: u128 = 1u128 << 127;
const EXP_MASK: u128 = 0x7fff_u128 << 112;
const FRAC_MASK: u128 = (1u128 << 112) - 1;
const IMPLICIT_BIT: u128 = 1u128 << 112;
const QNAN_BIT: u128 = 1u128 << 111;

/// IEEE 754 `binary128` quadruple-precision floating-point value (`#[repr(C, align(16))]`).
///
/// In-memory layout matches `aarch64-unknown-linux-gnu` `long double` (size 16,
/// align 16; passing by value across `extern "C"` may differ from hardware `q0`
/// register calling conventions).
#[repr(C, align(16))]
#[derive(Clone, Copy)]
#[must_use]
pub struct F128(u128);

impl F128 {
    /// Exponent bias (`16383`).
    pub const BIAS: u16 = 16383;
    /// Significand precision in bits including implicit leading bit (`113`).
    pub const MANT_DIG: u32 = 113;
    /// Minimum normal unbiased exponent (`-16382`).
    pub const MIN_EXP: i32 = -16382;
    /// Maximum finite unbiased exponent (`16383`).
    pub const MAX_EXP: i32 = 16383;

    /// Positive zero (`+0.0`).
    pub const ZERO: Self = Self(0);
    /// Negative zero (`-0.0`).
    pub const NEG_ZERO: Self = Self(SIGN_BIT);
    /// `1.0`.
    pub const ONE: Self = Self(0x3fff_u128 << 112);
    /// `-1.0`.
    pub const NEG_ONE: Self = Self(SIGN_BIT | (0x3fff_u128 << 112));
    /// `2.0`.
    pub const TWO: Self = Self(0x4000_u128 << 112);
    /// `0.5`.
    pub const HALF: Self = Self(0x3ffe_u128 << 112);
    /// `+∞`.
    pub const INFINITY: Self = Self(EXP_MASK);
    /// `-∞`.
    pub const NEG_INFINITY: Self = Self(SIGN_BIT | EXP_MASK);
    /// Canonical quiet NaN.
    pub const NAN: Self = Self(EXP_MASK | QNAN_BIT);
    /// Smallest positive normal (`2^-16382`).
    pub const MIN_POSITIVE: Self = Self(1u128 << 112);
    /// Smallest positive subnormal (`2^-16494`).
    pub const MIN_SUBNORMAL: Self = Self(1);
    /// Largest finite value.
    pub const MAX: Self = Self((0x7ffe_u128 << 112) | FRAC_MASK);
    /// Most negative finite value.
    pub const MIN: Self = Self(SIGN_BIT | (0x7ffe_u128 << 112) | FRAC_MASK);
    /// Machine epsilon (`2^-112`).
    pub const EPSILON: Self = Self((16383 - 112) << 112);
    /// `pi` rounded to 113 bits.
    pub const PI: Self = Self(0x4000_921f_b544_42d1_8469_898c_c517_01b8);

    /// Construct from raw IEEE 754 `binary128` `u128` bits.
    #[inline(always)]
    pub const fn from_bits(bits: u128) -> Self {
        Self(bits)
    }

    /// Return raw IEEE 754 `binary128` `u128` bits.
    #[inline(always)]
    pub const fn to_bits(self) -> u128 {
        self.0
    }

    /// Construct from 16 little-endian bytes.
    #[inline(always)]
    pub const fn from_le_bytes(bytes: [u8; 16]) -> Self {
        Self(u128::from_le_bytes(bytes))
    }

    /// Serialize to 16 little-endian bytes.
    #[inline(always)]
    pub const fn to_le_bytes(self) -> [u8; 16] {
        self.0.to_le_bytes()
    }

    /// Sign bit (`true` if negative).
    #[inline(always)]
    pub const fn is_sign_negative(self) -> bool {
        (self.0 >> 127) != 0
    }

    /// Sign bit (`true` if positive, including `+0.0` and `+NaN`).
    #[inline(always)]
    pub const fn is_sign_positive(self) -> bool {
        !self.is_sign_negative()
    }

    /// Biased 15-bit exponent (`0..=0x7fff`).
    #[inline(always)]
    pub const fn biased_exp(self) -> u16 {
        ((self.0 >> 112) & 0x7fff) as u16
    }

    /// Whether `self` is NaN.
    #[inline(always)]
    pub const fn is_nan(self) -> bool {
        (self.0 & !SIGN_BIT) > EXP_MASK
    }

    /// Whether `self` is a signaling NaN.
    #[inline(always)]
    pub(super) const fn is_snan(self) -> bool {
        self.is_nan() && (self.0 & QNAN_BIT) == 0
    }

    /// Whether `self` is `±∞`.
    #[inline(always)]
    pub const fn is_infinite(self) -> bool {
        (self.0 & !SIGN_BIT) == EXP_MASK
    }

    /// Whether `self` is finite.
    #[inline(always)]
    pub const fn is_finite(self) -> bool {
        (self.0 & EXP_MASK) != EXP_MASK
    }

    /// Whether `self` is a normal finite value (neither zero, subnormal, infinite, nor NaN).
    #[inline(always)]
    pub const fn is_normal(self) -> bool {
        let e = self.biased_exp();
        e != 0 && e != 0x7fff
    }

    /// Whether `self` is a nonzero subnormal value.
    #[inline(always)]
    pub const fn is_subnormal(self) -> bool {
        self.biased_exp() == 0 && (self.0 & FRAC_MASK) != 0
    }

    /// Whether `self` is `±0.0`.
    #[inline(always)]
    pub const fn is_zero(self) -> bool {
        (self.0 & !SIGN_BIT) == 0
    }

    /// Absolute value.
    #[inline(always)]
    pub const fn abs(self) -> Self {
        Self(self.0 & !SIGN_BIT)
    }

    #[inline]
    pub(super) fn quiet_nan(self) -> Self {
        if self.is_snan() {
            raise_invalid();
        }
        Self(self.0 | QNAN_BIT)
    }

    /// NaN result of a two-operand operation when at least one operand is NaN
    /// (AArch64 / soft-fp rule: a signaling NaN takes priority, then the first
    /// operand; `INVALID` is raised for any signaling NaN).
    #[inline]
    pub(super) fn nan2(a: Self, b: Self) -> Self {
        let invalid = a.is_snan() || b.is_snan();
        let pick = if a.is_snan() || (a.is_nan() && !b.is_snan()) {
            a
        } else {
            b
        };
        if invalid {
            raise_invalid();
        }
        Self(pick.0 | QNAN_BIT)
    }

    /// Exact conversion from `f64`.
    #[inline]
    pub fn from_f64(x: f64) -> Self {
        let u = x.to_bits();
        let sign = ((u >> 63) as u128) << 127;
        let exp = ((u >> 52) & 0x7ff) as i32;
        let frac = u & ((1u64 << 52) - 1);
        if exp == 0 {
            if frac == 0 {
                return Self(sign);
            }
            let lz = frac.leading_zeros();
            let shift = lz - 11;
            let m = (frac << shift) & ((1u64 << 52) - 1);
            let e128 = (16383 - 1022 - shift as i32) as u128;
            return Self(sign | (e128 << 112) | ((m as u128) << 60));
        }
        if exp == 0x7ff {
            if frac == 0 {
                return Self(sign | EXP_MASK);
            }
            if (frac >> 51) == 0 {
                raise_invalid();
            }
            return Self(sign | EXP_MASK | QNAN_BIT | ((frac as u128) << 60));
        }
        let e128 = (exp - 1023 + 16383) as u128;
        Self(sign | (e128 << 112) | ((frac as u128) << 60))
    }

    /// Exact conversion from `f32`.
    #[inline]
    pub fn from_f32(x: f32) -> Self {
        Self::from_f64(x as f64)
    }

    /// Exact conversion from `i64`.
    #[inline]
    pub const fn from_i64(v: i64) -> Self {
        if v == 0 {
            return Self::ZERO;
        }
        let sign = if v < 0 { SIGN_BIT } else { 0 };
        let mag = v.unsigned_abs();
        let lz = mag.leading_zeros();
        let e128 = (16383 + 63 - lz) as u128;
        let frac = ((mag << lz) as u128) << 49;
        Self(sign | (e128 << 112) | (frac & FRAC_MASK))
    }

    /// Exact conversion from `u64`.
    #[inline]
    pub const fn from_u64(v: u64) -> Self {
        if v == 0 {
            return Self::ZERO;
        }
        let lz = v.leading_zeros();
        let e128 = (16383 + 63 - lz) as u128;
        let frac = ((v << lz) as u128) << 49;
        Self((e128 << 112) | (frac & FRAC_MASK))
    }

    /// Round `self` to `f64` honoring the active rounding mode and IEEE flags.
    pub fn to_f64(self) -> f64 {
        let neg = self.is_sign_negative();
        if self.is_zero() {
            return if neg { -0.0 } else { 0.0 };
        }
        if self.is_infinite() {
            return if neg {
                f64::NEG_INFINITY
            } else {
                f64::INFINITY
            };
        }
        if self.is_nan() {
            if self.is_snan() {
                raise_invalid();
            }
            let payload = ((self.0 >> 60) as u64) & ((1u64 << 51) - 1);
            return f64::from_bits(
                (if neg { 1u64 << 63 } else { 0 }) | 0x7ff8_0000_0000_0000 | payload,
            );
        }
        ext_to_f64(self.to_ext())
    }

    /// Round `self` to `f32` honoring the active rounding mode and IEEE flags.
    pub fn to_f32(self) -> f32 {
        let neg = self.is_sign_negative();
        if self.is_zero() {
            return if neg { -0.0 } else { 0.0 };
        }
        if self.is_infinite() {
            return if neg {
                f32::NEG_INFINITY
            } else {
                f32::INFINITY
            };
        }
        if self.is_nan() {
            if self.is_snan() {
                raise_invalid();
            }
            let payload = ((self.0 >> 89) as u32) & ((1u32 << 22) - 1);
            return f32::from_bits((if neg { 1u32 << 31 } else { 0 }) | 0x7fc0_0000 | payload);
        }
        ext_to_f32(self.to_ext())
    }

    /// Convert finite `F128` to exact 192-bit `ExtFloat` (zero loss: 113 <= 128 bits!).
    #[inline]
    pub(super) fn to_ext(self) -> ExtFloat {
        let sign = self.is_sign_negative();
        let exp = self.biased_exp();
        let frac = self.0 & FRAC_MASK;
        if exp == 0 {
            if frac == 0 {
                return ExtFloat {
                    sign,
                    exp: 0,
                    hi: 0,
                    lo: 0,
                };
            }
            let lz = frac.leading_zeros(); // >= 16
            let shift = lz - 15; // put MSB at bit 112
            return ExtFloat {
                sign,
                exp: -16382 - (shift as i32),
                hi: frac << lz,
                lo: 0,
            };
        }
        ExtFloat {
            sign,
            exp: (exp as i32) - 16383,
            hi: (frac | IMPLICIT_BIT) << 15,
            lo: 0,
        }
    }

    /// Round a 192-bit `ExtFloat` to `F128` honoring active rounding mode and IEEE flags.
    pub(super) fn from_ext_rounded(v: ExtFloat, force_inexact: bool) -> Self {
        let mode = rounding_mode();
        let sign_bit = if v.sign { SIGN_BIT } else { 0 };
        if v.is_zero() {
            return if force_inexact {
                Self::underflow(v.sign)
            } else {
                Self(sign_bit)
            };
        }
        let (sig, biased, ovf, unf, inexact) =
            round_ext_to_ieee(v, 113, -16382, 16383, mode, force_inexact);
        if ovf {
            return Self::overflow(v.sign);
        }
        if unf {
            raise_underflow();
        } else if inexact {
            raise_inexact();
        }
        Self(sign_bit | ((biased as u128) << 112) | (sig & FRAC_MASK))
    }

    pub(super) fn overflow(neg: bool) -> Self {
        let mode = rounding_mode();
        let _ = raise_overflow_f64(neg);
        let finite = mode.rounds_inward(neg);
        let sign_bit = if neg { SIGN_BIT } else { 0 };
        if finite {
            Self(sign_bit | (0x7ffe_u128 << 112) | FRAC_MASK)
        } else {
            Self(sign_bit | EXP_MASK)
        }
    }

    pub(super) fn underflow(neg: bool) -> Self {
        let mode = rounding_mode();
        raise_underflow();
        let sign_bit = if neg { SIGN_BIT } else { 0 };
        if mode.rounds_away(neg) {
            Self(sign_bit | 1)
        } else {
            Self(sign_bit)
        }
    }

    pub(super) fn div_by_zero(neg: bool) -> Self {
        let _ = raise_div_by_zero_f64(if neg { -1.0 } else { 1.0 });
        if neg {
            Self::NEG_INFINITY
        } else {
            Self::INFINITY
        }
    }

    pub(super) fn domain_nan() -> Self {
        raise_invalid();
        Self::NAN
    }
}

// ---- Exact IEEE 754 arithmetic operators for F128 ----

impl Neg for F128 {
    type Output = Self;
    #[inline(always)]
    fn neg(self) -> Self {
        Self(self.0 ^ SIGN_BIT)
    }
}

ext_float_ops!(F128);

impl PartialEq for F128 {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        if self.is_nan() || other.is_nan() {
            return false;
        }
        if self.is_zero() && other.is_zero() {
            return true;
        }
        self.0 == other.0
    }
}

impl PartialOrd for F128 {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        if self.is_nan() || other.is_nan() {
            return None;
        }
        if self.is_zero() && other.is_zero() {
            return Some(Ordering::Equal);
        }
        match (self.is_sign_negative(), other.is_sign_negative()) {
            (true, false) => Some(Ordering::Less),
            (false, true) => Some(Ordering::Greater),
            (false, false) => Some(self.0.cmp(&other.0)),
            (true, true) => Some(other.0.cmp(&self.0)),
        }
    }
}

impl fmt::Debug for F128 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "F128({:#034x})", self.0)
    }
}
