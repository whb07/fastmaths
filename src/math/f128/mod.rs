//! IEEE 754 `binary128` (`F128` / quadruple precision) matching the
//! `aarch64-unknown-linux-gnu` C `long double` ABI (1 sign + 15 exp + 112
//! fraction = 113-bit significand, 16-byte aligned).
//!
//! Pure-Rust `no_std` software implementation powered by `ExtFloat` (192-bit
//! internal arithmetic), honoring `arch::rounding_mode()` and raising IEEE 754
//! exception flags.

mod math;
#[cfg(test)]
mod tests;

pub use math::{
    FP_ILOGB0, FP_ILOGBNAN, FP_INFINITE, FP_NAN, FP_NORMAL, FP_SUBNORMAL, FP_ZERO, acos, acosh,
    asin, asinh, atan, atan2, atanh, cbrt, ceil, copysign, cos, cosh, erf, erfc, exp, exp2, exp10,
    expm1, fabs, fdim, floor, fma, fmax, fmin, fmod, fpclassify, frexp, hypot, ilogb, isfinite,
    isinf, isnan, j0, j1, jn, ldexp, lgamma, lgamma_r, llrint, llround, ln, log1p, log2, log10,
    logb, lrint, lround, modf, nearbyint, nextafter, pow, remainder, remquo, rint, round, scalbln,
    scalbn, signbit, sin, sincos, sinh, sqrt, tan, tanh, tgamma, trunc, y0, y1, yn,
};

use super::arch::{Rounding, rounding_mode};
use super::ext::{ExtFloat, round_ext_to_ieee};
use super::utils::{
    div_by_zero as raise_div_by_zero_f64, overflow as raise_overflow_f64, raise_inexact,
    raise_invalid, raise_underflow,
};
use core::cmp::Ordering;
use core::fmt;
use core::ops::{Add, Div, Mul, Neg, Sub};

const SIGN_BIT: u128 = 1u128 << 127;
const EXP_MASK: u128 = 0x7fff_u128 << 112;
const FRAC_MASK: u128 = (1u128 << 112) - 1;
const IMPLICIT_BIT: u128 = 1u128 << 112;
const QNAN_BIT: u128 = 1u128 << 111;

/// IEEE 754 `binary128` quadruple-precision floating-point value (`#[repr(C, align(16))]`).
#[repr(C, align(16))]
#[derive(Clone, Copy)]
#[must_use]
pub struct F128(u128);

impl F128 {
    /// Exponent bias (`16383`).
    pub const BIAS: u32 = 16383;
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

    /// Biased 15-bit exponent (`0..=0x7fff`).
    #[inline(always)]
    pub const fn biased_exp(self) -> u32 {
        ((self.0 >> 112) & 0x7fff) as u32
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
    pub fn from_i64(v: i64) -> Self {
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
    pub fn from_u64(v: u64) -> Self {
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
        let (sig, biased, ovf, unf, inexact) =
            round_ext_to_ieee(self.to_ext(), 53, -1022, 1023, rounding_mode());
        if ovf {
            return raise_overflow_f64(neg);
        }
        if unf {
            raise_underflow();
        } else if inexact {
            raise_inexact();
        }
        let sbit = if neg { 1u64 << 63 } else { 0 };
        f64::from_bits(sbit | ((biased as u64) << 52) | ((sig as u64) & ((1u64 << 52) - 1)))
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
            return Self(sign_bit);
        }
        let (sig, biased, ovf, unf, inexact) = round_ext_to_ieee(v, 113, -16382, 16383, mode);
        if ovf {
            let _ = raise_overflow_f64(v.sign);
            let finite = matches!(
                (v.sign, mode),
                (_, Rounding::TowardZero) | (false, Rounding::Down) | (true, Rounding::Up)
            );
            return if finite {
                Self(sign_bit | (0x7ffe_u128 << 112) | FRAC_MASK)
            } else {
                Self(sign_bit | EXP_MASK)
            };
        }
        if unf {
            raise_underflow();
        } else if inexact || force_inexact {
            raise_inexact();
        }
        Self(sign_bit | ((biased as u128) << 112) | (sig & FRAC_MASK))
    }

    pub(super) fn overflow(neg: bool) -> Self {
        let mode = rounding_mode();
        let _ = raise_overflow_f64(neg);
        let finite = matches!(
            (neg, mode),
            (_, Rounding::TowardZero) | (false, Rounding::Down) | (true, Rounding::Up)
        );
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

impl Add for F128 {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        if self.is_nan() {
            return self.quiet_nan();
        }
        if rhs.is_nan() {
            return rhs.quiet_nan();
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
        let s = self.to_ext().add_exact_sticky(rhs.to_ext());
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

impl Sub for F128 {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        self + (-rhs)
    }
}

impl Mul for F128 {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        if self.is_nan() {
            return self.quiet_nan();
        }
        if rhs.is_nan() {
            return rhs.quiet_nan();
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
        // Exact 113x113 -> 226-bit product via two 64-bit limbs, preserving exact sticky!
        let a = self.to_ext();
        let b = rhs.to_ext();
        let ma = a.hi >> 15; // 113-bit integer, bit 112 set
        let mb = b.hi >> 15;
        let (p_hi, p_lo) = mul_128x128(ma, mb); // 226 bits in [2^224, 2^226)
        // Normalize so bit 225 (p_hi bit 97) or bit 224 (p_hi bit 96) lands at bit 191 of ExtFloat.
        let mut exp = a.exp + b.exp;
        let bit225 = (p_hi >> 97) != 0;
        if bit225 {
            exp += 1;
        }
        // Top 113 bits + guard + sticky packed into ExtFloat (bit 191 down to bit 79 = 113 bits):
        // Shift (p_hi, p_lo) left so MSB is at bit 255 (p_hi bit 127):
        let lsh = if bit225 { 30 } else { 31 };
        let n_hi = (p_hi << lsh) | (p_lo >> (128 - lsh));
        let n_lo = p_lo << lsh;
        // Pack top 192 bits into (hi = n_hi, lo = (n_lo >> 64) as u64 | sticky_from_low_64).
        let lo_top = (n_lo >> 64) as u64;
        let lo_sticky = if (n_lo as u64) != 0 { 1u64 } else { 0 };
        let prod_ext = ExtFloat {
            sign: neg,
            exp,
            hi: n_hi,
            lo: lo_top | lo_sticky,
        };
        Self::from_ext_rounded(prod_ext, false)
    }
}

/// Exact 128x128 -> 256-bit unsigned product `(hi, lo)`.
pub(super) fn mul_128x128(a: u128, b: u128) -> (u128, u128) {
    let a0 = a as u64 as u128;
    let a1 = (a >> 64) as u64 as u128;
    let b0 = b as u64 as u128;
    let b1 = (b >> 64) as u64 as u128;

    let p00 = a0 * b0;
    let p01 = a0 * b1;
    let p10 = a1 * b0;
    let p11 = a1 * b1;

    let mid1 = (p00 >> 64) + (p01 as u64 as u128) + (p10 as u64 as u128);
    let lo = (p00 & 0xffff_ffff_ffff_ffff) | (mid1 << 64);
    let hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid1 >> 64);
    (hi, lo)
}

impl Div for F128 {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        if self.is_nan() {
            return self.quiet_nan();
        }
        if rhs.is_nan() {
            return rhs.quiet_nan();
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
        // Exact 113-bit binary restoring division with exact guard + sticky!
        let a = self.to_ext();
        let b = rhs.to_ext();
        let mut rem = a.hi >> 15; // 113 bits, bit 112 set
        let div = b.hi >> 15;
        let mut exp = a.exp - b.exp;
        if rem < div {
            rem <<= 1;
            exp -= 1;
        }
        let mut q: u128 = 0;
        for _ in 0..113 {
            q <<= 1;
            if rem >= div {
                rem -= div;
                q |= 1;
            }
            rem <<= 1;
        }
        let guard = rem >= div;
        let sticky = if guard { rem > div } else { rem != 0 };
        let q_ext = ExtFloat {
            sign: neg,
            exp,
            hi: (q << 15) | (if guard { 1u128 << 14 } else { 0 }) | (if sticky { 1 } else { 0 }),
            lo: 0,
        };
        Self::from_ext_rounded(q_ext, false)
    }
}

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
