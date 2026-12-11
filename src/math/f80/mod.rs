//! 80-bit x87 extended precision (`F80` / `LongDouble`) matching the System V
//! `x86_64` C `long double` ABI (Linux and macOS) with pure-Rust `no_std`
//! software arithmetic (no x87 inline assembly; works on `x86_64`, `aarch64`,
//! and `wasm32`).
//!
//! Explicitly handles all x87 non-canonical encodings (pseudo-denormals,
//! unnormals, pseudo-infinities, pseudo-NaNs), honors the active IEEE 754
//! rounding mode (`arch::rounding_mode()`), and raises IEEE 754 exception flags.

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

use super::arch::{Rounding, rounding_mode};
use super::ext::{ExtFloat, div_sig, round_ext_to_ieee};
use super::utils::{
    div_by_zero as raise_div_by_zero_f64, overflow as raise_overflow_f64, raise_inexact,
    raise_invalid, raise_underflow,
};
use core::cmp::Ordering;
use core::fmt;
use core::ops::{Add, Div, Mul, Neg, Sub};

/// Alias matching the C `long double` type name on `x86_64`.
pub type LongDouble = F80;

/// 80-bit x87 extended precision floating-point value (`#[repr(C, align(16))]`).
///
/// Layout matches the System V `x86_64` `long double` ABI:
/// - bytes `0..8`: 64-bit significand with explicit integer bit at bit 63
/// - bytes `8..10`: sign (bit 15) + 15-bit biased exponent (bias `16383`)
/// - bytes `10..16`: compiler-managed ABI tail padding (not read or written)
#[repr(C, align(16))]
#[derive(Clone, Copy)]
#[must_use]
pub struct F80 {
    mantissa: u64,
    sign_exp: u16,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum Kind80 {
    Zero,
    Normal,
    Subnormal,
    Infinity,
    QuietNan,
    SignalingNan,
    Unsupported,
}

impl F80 {
    /// Exponent bias (`16383`).
    pub const BIAS: u16 = 16383;
    /// Significand precision in bits including the explicit integer bit (`64`).
    pub const MANT_DIG: u32 = 64;
    /// Minimum normal unbiased exponent (`-16382`).
    pub const MIN_EXP: i32 = -16382;
    /// Maximum finite unbiased exponent (`16383`).
    pub const MAX_EXP: i32 = 16383;

    /// Positive zero (`+0.0`).
    pub const ZERO: Self = Self::from_bits(0, 0);
    /// Negative zero (`-0.0`).
    pub const NEG_ZERO: Self = Self::from_bits(0, 0x8000);
    /// `1.0`.
    pub const ONE: Self = Self::from_bits(0x8000_0000_0000_0000, 0x3fff);
    /// `-1.0`.
    pub const NEG_ONE: Self = Self::from_bits(0x8000_0000_0000_0000, 0xbfff);
    /// `2.0`.
    pub const TWO: Self = Self::from_bits(0x8000_0000_0000_0000, 0x4000);
    /// `0.5`.
    pub const HALF: Self = Self::from_bits(0x8000_0000_0000_0000, 0x3ffe);
    /// `+∞`.
    pub const INFINITY: Self = Self::from_bits(0x8000_0000_0000_0000, 0x7fff);
    /// `-∞`.
    pub const NEG_INFINITY: Self = Self::from_bits(0x8000_0000_0000_0000, 0xffff);
    /// Canonical quiet NaN.
    pub const NAN: Self = Self::from_bits(0xc000_0000_0000_0000, 0x7fff);
    /// x87 default NaN ("real indefinite", negative quiet NaN) produced by invalid
    /// operations, matching glibc `*l` results on `x86_64`.
    pub(super) const DEFAULT_NAN: Self = Self::from_bits(0xc000_0000_0000_0000, 0xffff);
    /// Smallest positive normal (`2^-16382`).
    pub const MIN_POSITIVE: Self = Self::from_bits(0x8000_0000_0000_0000, 0x0001);
    /// Smallest positive subnormal (`2^-16445`).
    pub const MIN_SUBNORMAL: Self = Self::from_bits(1, 0);
    /// Largest finite value (`(2 - 2^-63) * 2^16383`).
    pub const MAX: Self = Self::from_bits(0xffff_ffff_ffff_ffff, 0x7ffe);
    /// Most negative finite value.
    pub const MIN: Self = Self::from_bits(0xffff_ffff_ffff_ffff, 0xfffe);
    /// Machine epsilon (`2^-63`).
    pub const EPSILON: Self = Self::from_bits(0x8000_0000_0000_0000, 0x3fc0);
    /// `pi` rounded to 64 bits.
    pub const PI: Self = Self::from_bits(0xc90f_daa2_2168_c235, 0x4000);

    /// Construct from raw `(mantissa, sign_exp)` 80-bit payload.
    #[inline(always)]
    pub const fn from_bits(mantissa: u64, sign_exp: u16) -> Self {
        Self { mantissa, sign_exp }
    }

    /// Return raw 64-bit significand (including explicit integer bit).
    #[inline(always)]
    pub const fn mantissa(self) -> u64 {
        self.mantissa
    }

    /// Return raw 16-bit sign + biased exponent field.
    #[inline(always)]
    pub const fn sign_exp(self) -> u16 {
        self.sign_exp
    }

    /// Return raw `(mantissa, sign_exp)` 80-bit payload (ignoring ABI tail padding).
    #[inline(always)]
    pub const fn to_bits(self) -> (u64, u16) {
        (self.mantissa, self.sign_exp)
    }

    /// Construct from 10 little-endian payload bytes.
    #[inline]
    pub const fn from_le_bytes(bytes: [u8; 10]) -> Self {
        let m = u64::from_le_bytes([
            bytes[0], bytes[1], bytes[2], bytes[3], bytes[4], bytes[5], bytes[6], bytes[7],
        ]);
        let se = u16::from_le_bytes([bytes[8], bytes[9]]);
        Self {
            mantissa: m,
            sign_exp: se,
        }
    }

    /// Serialize the 10 active payload bytes in little-endian order.
    #[inline]
    pub const fn to_le_bytes(self) -> [u8; 10] {
        let m = self.mantissa.to_le_bytes();
        let se = self.sign_exp.to_le_bytes();
        [m[0], m[1], m[2], m[3], m[4], m[5], m[6], m[7], se[0], se[1]]
    }

    /// Sign bit (`true` if negative).
    #[inline(always)]
    pub const fn is_sign_negative(self) -> bool {
        (self.sign_exp >> 15) != 0
    }

    /// Biased 15-bit exponent (`0..=0x7fff`).
    #[inline(always)]
    pub const fn biased_exp(self) -> u16 {
        self.sign_exp & 0x7fff
    }

    /// Classify including x87 non-canonical encodings (pseudo-denormals, unnormals,
    /// pseudo-infinities, pseudo-NaNs).
    #[inline(always)]
    pub(super) const fn kind(self) -> Kind80 {
        let exp = self.sign_exp & 0x7fff;
        let int_bit = (self.mantissa >> 63) != 0;
        let frac = self.mantissa & 0x7fff_ffff_ffff_ffff;
        if exp == 0 {
            if self.mantissa == 0 {
                Kind80::Zero
            } else {
                // Both true subnormals (int_bit == 0) and pseudo-denormals (int_bit == 1)
                // are valid finite inputs with exponent -16382.
                Kind80::Subnormal
            }
        } else if exp == 0x7fff {
            if !int_bit {
                // Pseudo-infinity (frac == 0) and pseudo-NaN (frac != 0) are unsupported.
                Kind80::Unsupported
            } else if frac == 0 {
                Kind80::Infinity
            } else if (frac >> 62) != 0 {
                Kind80::QuietNan
            } else {
                Kind80::SignalingNan
            }
        } else if !int_bit {
            // Unnormal: 0 < exp < 0x7fff with integer bit clear -> unsupported.
            Kind80::Unsupported
        } else {
            Kind80::Normal
        }
    }

    /// Whether `self` is any NaN or unsupported x87 non-canonical encoding.
    #[inline(always)]
    pub const fn is_nan(self) -> bool {
        matches!(
            self.kind(),
            Kind80::QuietNan | Kind80::SignalingNan | Kind80::Unsupported
        )
    }

    /// Whether `self` is a signaling NaN or an unsupported encoding (both raise
    /// `INVALID` when used as an operand).
    #[inline(always)]
    pub(super) const fn is_snan(self) -> bool {
        matches!(self.kind(), Kind80::SignalingNan | Kind80::Unsupported)
    }

    /// Whether `self` is `±∞`.
    #[inline(always)]
    pub const fn is_infinite(self) -> bool {
        matches!(self.kind(), Kind80::Infinity)
    }

    /// Whether `self` is finite (zero, normal, subnormal, or pseudo-denormal).
    #[inline(always)]
    pub const fn is_finite(self) -> bool {
        matches!(
            self.kind(),
            Kind80::Zero | Kind80::Normal | Kind80::Subnormal
        )
    }

    /// Whether `self` is `±0.0`.
    #[inline(always)]
    pub const fn is_zero(self) -> bool {
        matches!(self.kind(), Kind80::Zero)
    }

    /// Absolute value (clears sign bit without raising exceptions).
    #[inline(always)]
    pub const fn abs(self) -> Self {
        Self {
            mantissa: self.mantissa,
            sign_exp: self.sign_exp & 0x7fff,
        }
    }

    /// Quiet a NaN (or turn an unsupported encoding / sNaN into qNaN raising `INVALID`).
    #[inline]
    pub(super) fn quiet_nan(self) -> Self {
        match self.kind() {
            Kind80::QuietNan => self,
            Kind80::SignalingNan => {
                raise_invalid();
                Self::from_bits(self.mantissa | 0xc000_0000_0000_0000, self.sign_exp)
            }
            _ => {
                raise_invalid();
                Self::DEFAULT_NAN
            }
        }
    }

    /// NaN result of a two-operand operation when at least one operand is NaN or an
    /// unsupported encoding, following the x87 rules: unsupported encodings give the
    /// default NaN; with two NaNs the larger significand wins (quiet NaN preferred
    /// over signaling); `INVALID` is raised for signaling or unsupported operands.
    pub(super) fn nan2(a: Self, b: Self) -> Self {
        let (ka, kb) = (a.kind(), b.kind());
        if ka == Kind80::Unsupported || kb == Kind80::Unsupported {
            raise_invalid();
            return Self::DEFAULT_NAN;
        }
        let a_nan = matches!(ka, Kind80::QuietNan | Kind80::SignalingNan);
        let b_nan = matches!(kb, Kind80::QuietNan | Kind80::SignalingNan);
        if ka == Kind80::SignalingNan || kb == Kind80::SignalingNan {
            raise_invalid();
        }
        let pick = if a_nan && b_nan {
            let a_q = ka == Kind80::QuietNan;
            let b_q = kb == Kind80::QuietNan;
            if a_q != b_q {
                if a_q { a } else { b }
            } else if (b.mantissa & 0x7fff_ffff_ffff_ffff) > (a.mantissa & 0x7fff_ffff_ffff_ffff) {
                b
            } else {
                a
            }
        } else if a_nan {
            a
        } else {
            b
        };
        Self::from_bits(pick.mantissa | 0xc000_0000_0000_0000, pick.sign_exp)
    }

    /// Exact conversion from `f64` (every `f64` is exactly representable in `F80`).
    #[inline]
    pub fn from_f64(x: f64) -> Self {
        let u = x.to_bits();
        let sign = ((u >> 63) as u16) << 15;
        let exp = ((u >> 52) & 0x7ff) as i32;
        let frac = u & ((1u64 << 52) - 1);
        if exp == 0 {
            if frac == 0 {
                return Self::from_bits(0, sign);
            }
            let lz = frac.leading_zeros();
            let shift = lz - 11;
            let m = frac << shift; // bit 52 set
            let e80 = (16383 - 1022 - shift as i32) as u16;
            return Self::from_bits(m << 11, sign | e80);
        }
        if exp == 0x7ff {
            if frac == 0 {
                return Self::from_bits(0x8000_0000_0000_0000, sign | 0x7fff);
            }
            // NaN: quiet sNaN and preserve payload in top bits.
            if (frac >> 51) == 0 {
                raise_invalid();
            }
            return Self::from_bits(0xc000_0000_0000_0000 | (frac << 11), sign | 0x7fff);
        }
        let m = (frac | (1u64 << 52)) << 11;
        let e80 = (exp - 1023 + 16383) as u16;
        Self::from_bits(m, sign | e80)
    }

    /// Exact conversion from `f32`.
    #[inline]
    pub fn from_f32(x: f32) -> Self {
        Self::from_f64(x as f64)
    }

    /// Exact conversion from `i64`.
    #[inline]
    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            return Self::ZERO;
        }
        let sign = if v < 0 { 0x8000u16 } else { 0 };
        let mag = v.unsigned_abs();
        let lz = mag.leading_zeros();
        let e80 = (16383 + 63 - lz) as u16;
        Self::from_bits(mag << lz, sign | e80)
    }

    /// Exact conversion from `u64`.
    #[inline]
    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            return Self::ZERO;
        }
        let lz = v.leading_zeros();
        let e80 = (16383 + 63 - lz) as u16;
        Self::from_bits(v << lz, e80)
    }

    /// Round `self` to `f64` honoring the active IEEE 754 rounding mode and flags.
    pub fn to_f64(self) -> f64 {
        let neg = self.is_sign_negative();
        match self.kind() {
            Kind80::Zero => return if neg { -0.0 } else { 0.0 },
            Kind80::Infinity => {
                return if neg {
                    f64::NEG_INFINITY
                } else {
                    f64::INFINITY
                };
            }
            Kind80::QuietNan => {
                let payload = (self.mantissa >> 11) & ((1u64 << 51) - 1);
                return f64::from_bits(
                    (if neg { 1u64 << 63 } else { 0 }) | 0x7ff8_0000_0000_0000 | payload,
                );
            }
            Kind80::SignalingNan => {
                raise_invalid();
                let payload = (self.mantissa >> 11) & ((1u64 << 51) - 1);
                return f64::from_bits(
                    (if neg { 1u64 << 63 } else { 0 }) | 0x7ff8_0000_0000_0000 | payload,
                );
            }
            Kind80::Unsupported => {
                raise_invalid();
                return f64::from_bits(0xfff8_0000_0000_0000);
            }
            Kind80::Normal | Kind80::Subnormal => {}
        }
        let ext = self.to_ext();
        let (sig, biased, ovf, unf, inexact) =
            round_ext_to_ieee(ext, 53, -1022, 1023, rounding_mode());
        if ovf {
            return raise_overflow_f64(neg);
        }
        if unf {
            raise_underflow();
        } else if inexact {
            raise_inexact();
        }
        let sbit = if neg { 1u64 << 63 } else { 0 };
        let mant = (sig as u64) & ((1u64 << 52) - 1);
        f64::from_bits(sbit | ((biased as u64) << 52) | mant)
    }

    /// Round `self` to `f32` honoring the active IEEE 754 rounding mode and flags.
    pub fn to_f32(self) -> f32 {
        let neg = self.is_sign_negative();
        match self.kind() {
            Kind80::Zero => return if neg { -0.0 } else { 0.0 },
            Kind80::Infinity => {
                return if neg {
                    f32::NEG_INFINITY
                } else {
                    f32::INFINITY
                };
            }
            Kind80::QuietNan => {
                let payload = ((self.mantissa >> 40) as u32) & ((1u32 << 22) - 1);
                return f32::from_bits((if neg { 1u32 << 31 } else { 0 }) | 0x7fc0_0000 | payload);
            }
            Kind80::SignalingNan => {
                raise_invalid();
                let payload = ((self.mantissa >> 40) as u32) & ((1u32 << 22) - 1);
                return f32::from_bits((if neg { 1u32 << 31 } else { 0 }) | 0x7fc0_0000 | payload);
            }
            Kind80::Unsupported => {
                raise_invalid();
                return f32::from_bits(0xffc0_0000);
            }
            Kind80::Normal | Kind80::Subnormal => {}
        }
        let ext = self.to_ext();
        let (sig, biased, ovf, unf, inexact) =
            round_ext_to_ieee(ext, 24, -126, 127, rounding_mode());
        if ovf {
            let _ = raise_overflow_f64(neg);
            let mode = rounding_mode();
            let finite = mode.rounds_inward(neg);
            return if finite {
                if neg { -f32::MAX } else { f32::MAX }
            } else if neg {
                f32::NEG_INFINITY
            } else {
                f32::INFINITY
            };
        }
        if unf {
            raise_underflow();
        } else if inexact {
            raise_inexact();
        }
        let sbit = if neg { 1u32 << 31 } else { 0 };
        let mant = (sig as u32) & 0x007f_ffff;
        f32::from_bits(sbit | ((biased as u32) << 23) | mant)
    }

    /// Convert finite `F80` (normal, subnormal, or pseudo-denormal) to exact `ExtFloat`.
    #[inline]
    pub(super) fn to_ext(self) -> ExtFloat {
        let sign = self.is_sign_negative();
        let exp = self.biased_exp();
        if exp == 0 {
            if self.mantissa == 0 {
                return ExtFloat {
                    sign,
                    exp: 0,
                    hi: 0,
                    lo: 0,
                };
            }
            let lz = self.mantissa.leading_zeros();
            return ExtFloat {
                sign,
                exp: -16382 - (lz as i32),
                hi: ((self.mantissa << lz) as u128) << 64,
                lo: 0,
            };
        }
        ExtFloat {
            sign,
            exp: (exp as i32) - 16383,
            hi: (self.mantissa as u128) << 64,
            lo: 0,
        }
    }

    /// Round a 192-bit `ExtFloat` into `F80` honoring the active rounding mode and IEEE flags.
    pub(super) fn from_ext_rounded(v: ExtFloat, force_inexact: bool) -> Self {
        let mode = rounding_mode();
        let sign_bit = if v.sign { 0x8000u16 } else { 0 };
        if v.is_zero() {
            return Self::from_bits(0, sign_bit);
        }
        let (sig, biased, ovf, unf, inexact) = round_ext_to_ieee(v, 64, -16382, 16383, mode);
        if ovf {
            return Self::overflow(v.sign);
        }
        if unf {
            raise_underflow();
        } else if inexact || force_inexact {
            raise_inexact();
        }
        Self::from_bits(sig as u64, sign_bit | (biased as u16))
    }

    pub(super) fn overflow(neg: bool) -> Self {
        let mode = rounding_mode();
        let _ = raise_overflow_f64(neg);
        let finite = mode.rounds_inward(neg);
        let sign_bit = if neg { 0x8000u16 } else { 0 };
        if finite {
            Self::from_bits(0xffff_ffff_ffff_ffff, sign_bit | 0x7ffe)
        } else {
            Self::from_bits(0x8000_0000_0000_0000, sign_bit | 0x7fff)
        }
    }

    pub(super) fn underflow(neg: bool) -> Self {
        let mode = rounding_mode();
        raise_underflow();
        let sign_bit = if neg { 0x8000u16 } else { 0 };
        if mode.rounds_away(neg) {
            Self::from_bits(1, sign_bit)
        } else {
            Self::from_bits(0, sign_bit)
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
        Self::DEFAULT_NAN
    }
}

// ---- Exact pure-Rust IEEE 754 arithmetic operators for F80 ----

impl Neg for F80 {
    type Output = Self;
    #[inline(always)]
    fn neg(self) -> Self {
        Self::from_bits(self.mantissa, self.sign_exp ^ 0x8000)
    }
}

impl Add for F80 {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        if self.is_nan() || rhs.is_nan() {
            return Self::nan2(self, rhs);
        }
        if self.is_infinite() || rhs.is_infinite() {
            if self.is_infinite()
                && rhs.is_infinite()
                && self.is_sign_negative() != rhs.is_sign_negative()
            {
                return Self::domain_nan();
            }
            return if self.is_infinite() { self } else { rhs };
        }
        if self.is_zero() && rhs.is_zero() {
            let neg = if self.is_sign_negative() == rhs.is_sign_negative() {
                self.is_sign_negative()
            } else {
                rounding_mode() == Rounding::Down
            };
            return if neg { Self::NEG_ZERO } else { Self::ZERO };
        }
        let a = self.to_ext();
        let b = rhs.to_ext();
        let s = a.add_exact_sticky(b);
        if s.is_zero() {
            return if rounding_mode() == Rounding::Down {
                Self::NEG_ZERO
            } else {
                Self::ZERO
            };
        }
        Self::from_ext_rounded(s, false)
    }
}

impl Sub for F80 {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        self + (-rhs)
    }
}

impl Mul for F80 {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        if self.is_nan() || rhs.is_nan() {
            return Self::nan2(self, rhs);
        }
        let neg = self.is_sign_negative() ^ rhs.is_sign_negative();
        if self.is_infinite() || rhs.is_infinite() {
            if self.is_zero() || rhs.is_zero() {
                return Self::domain_nan();
            }
            return if neg {
                Self::NEG_INFINITY
            } else {
                Self::INFINITY
            };
        }
        if self.is_zero() || rhs.is_zero() {
            return if neg { Self::NEG_ZERO } else { Self::ZERO };
        }
        // 64x64 = 128-bit product fits EXACTLY inside 192-bit ExtFloat!
        Self::from_ext_rounded(self.to_ext().mul(rhs.to_ext()), false)
    }
}

impl Div for F80 {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        if self.is_nan() || rhs.is_nan() {
            return Self::nan2(self, rhs);
        }
        let neg = self.is_sign_negative() ^ rhs.is_sign_negative();
        if self.is_infinite() {
            if rhs.is_infinite() {
                return Self::domain_nan();
            }
            return if neg {
                Self::NEG_INFINITY
            } else {
                Self::INFINITY
            };
        }
        if rhs.is_infinite() {
            return if neg { Self::NEG_ZERO } else { Self::ZERO };
        }
        if rhs.is_zero() {
            if self.is_zero() {
                return Self::domain_nan();
            }
            return Self::div_by_zero(neg);
        }
        if self.is_zero() {
            return if neg { Self::NEG_ZERO } else { Self::ZERO };
        }
        let a = self.to_ext();
        let b = rhs.to_ext();
        let (q, adj, inexact) = div_sig(a.hi, b.hi);
        let ext = ExtFloat {
            sign: neg,
            exp: a.exp - b.exp + adj,
            hi: q,
            lo: u64::from(inexact),
        };
        F80::from_ext_rounded(ext, false)
    }
}

impl PartialEq for F80 {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        if self.is_nan() || other.is_nan() {
            return false;
        }
        if self.is_zero() && other.is_zero() {
            return true;
        }
        if self.is_infinite() || other.is_infinite() {
            return self.is_infinite()
                && other.is_infinite()
                && self.is_sign_negative() == other.is_sign_negative();
        }
        self.to_ext().cmp_val(other.to_ext()) == Ordering::Equal
    }
}

impl PartialOrd for F80 {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        if self.is_nan() || other.is_nan() {
            return None;
        }
        if self.is_zero() && other.is_zero() {
            return Some(Ordering::Equal);
        }
        match (self.is_infinite(), other.is_infinite()) {
            (true, true) => Some(other.is_sign_negative().cmp(&self.is_sign_negative())),
            (true, false) => Some(if self.is_sign_negative() {
                Ordering::Less
            } else {
                Ordering::Greater
            }),
            (false, true) => Some(if other.is_sign_negative() {
                Ordering::Greater
            } else {
                Ordering::Less
            }),
            (false, false) => Some(self.to_ext().cmp_val(other.to_ext())),
        }
    }
}

impl fmt::Debug for F80 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "F80({:#018x}, {:#06x})", self.mantissa, self.sign_exp)
    }
}
