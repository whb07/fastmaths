//! Internal 192-bit software floating-point engine (`ExtFloat`) powering
//! `fastmaths::f80` (64-bit significand) and `fastmaths::f128` (113-bit significand).
//!
//! Pure `no_std` integer arithmetic with unbounded `i32` exponent (no intermediate
//! overflow/underflow) and 79–128 guard bits over `F128`/`F80`.

pub(crate) mod data;
pub(crate) mod elem;
pub(crate) mod libm;
pub(crate) mod mp;
pub(crate) mod special;
mod tables;
#[cfg(test)]
pub(crate) mod test_support;

use super::arch::{Rounding, rounding_mode};
use super::utils::{overflow as raise_overflow_f64, raise_inexact, raise_underflow};
use core::cmp::Ordering;

/// `1/3` rounded to 192 bits.
const ONE_THIRD: ExtFloat = ExtFloat {
    sign: false,
    exp: -2,
    hi: 0xaaaa_aaaa_aaaa_aaaa_aaaa_aaaa_aaaa_aaaa,
    lo: 0xaaaa_aaaa_aaaa_aaab,
};

/// `1 / k` truncated to 192 bits, for `2 <= k < 2^32`.
const fn reciprocal(k: u64) -> ExtFloat {
    // The binary fraction of 1 / k in eight 32-bit digits.
    let (mut rem, mut hi, mut lo) = (1u64, 0u128, 0u128);
    let mut i = 0;
    while i < 8 {
        let cur = rem << 32;
        let q = cur / k;
        rem = cur - q * k;
        if i < 4 {
            hi = (hi << 32) | q as u128;
        } else {
            lo = (lo << 32) | q as u128;
        }
        i += 1;
    }
    let lz = hi.leading_zeros();
    let (hi, lo) = if lz == 0 {
        (hi, lo)
    } else {
        ((hi << lz) | (lo >> (128 - lz)), lo << lz)
    };
    ExtFloat {
        sign: false,
        exp: -(lz as i32) - 1,
        hi,
        lo: (lo >> 64) as u64,
    }
}

/// `1 / k` for `k < 256` (entry 0 is unused).
static RECIPROCALS: [ExtFloat; 256] = {
    let mut table = [ExtFloat::ONE; 256];
    let mut k = 2;
    while k < 256 {
        table[k] = reciprocal(k as u64);
        k += 1;
    }
    table
};

/// Normalized 192-bit binary floating-point value:
/// `(-1)^sign * ((hi * 2^64 + lo) / 2^191) * 2^exp`, with MSB at bit 191 (`hi >> 127 == 1`)
/// for all nonzero values, and `hi == 0 && lo == 0` for zero.
#[derive(Clone, Copy, Debug)]
pub(crate) struct ExtFloat {
    pub sign: bool,
    pub exp: i32,
    pub hi: u128,
    pub lo: u64,
}

impl ExtFloat {
    pub const ZERO: Self = Self {
        sign: false,
        exp: 0,
        hi: 0,
        lo: 0,
    };
    pub const ONE: Self = Self {
        sign: false,
        exp: 0,
        hi: 1u128 << 127,
        lo: 0,
    };
    pub const TWO: Self = Self {
        sign: false,
        exp: 1,
        hi: 1u128 << 127,
        lo: 0,
    };
    pub const HALF: Self = Self {
        sign: false,
        exp: -1,
        hi: 1u128 << 127,
        lo: 0,
    };

    #[inline(always)]
    pub const fn from_raw(sign: bool, exp: i32, hi: u128, lo: u64) -> Self {
        Self { sign, exp, hi, lo }
    }

    #[inline(always)]
    pub const fn is_zero(self) -> bool {
        self.hi == 0 && self.lo == 0
    }

    #[inline(always)]
    pub const fn neg(mut self) -> Self {
        self.sign = !self.sign;
        self
    }

    #[inline(always)]
    pub const fn abs(mut self) -> Self {
        self.sign = false;
        self
    }

    #[inline(always)]
    pub const fn with_sign(mut self, sign: bool) -> Self {
        self.sign = sign;
        self
    }

    #[inline(always)]
    pub const fn is_pow2(self) -> bool {
        self.hi == (1u128 << 127) && self.lo == 0
    }

    /// Whether `self` is an exact integer (zero, or all bits below `2^0` are zero).
    #[inline(always)]
    pub const fn is_int(self) -> bool {
        if self.is_zero() {
            return true;
        }
        if self.exp < 0 {
            return false;
        }
        if self.exp < 127 {
            let frac_hi = (1u128 << (127 - self.exp as u32)) - 1;
            (self.hi & frac_hi) == 0 && self.lo == 0
        } else if self.exp == 127 {
            self.lo == 0
        } else if self.exp < 191 {
            let frac_lo = (1u64 << (191 - self.exp as u32)) - 1;
            (self.lo & frac_lo) == 0
        } else {
            true
        }
    }

    #[inline(always)]
    pub const fn ldexp(mut self, k: i32) -> Self {
        if !self.is_zero() {
            self.exp += k;
        }
        self
    }

    #[inline(always)]
    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            return Self::ZERO;
        }
        let lz = v.leading_zeros();
        Self {
            sign: false,
            exp: 63 - (lz as i32),
            hi: ((v << lz) as u128) << 64,
            lo: 0,
        }
    }

    #[inline(always)]
    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            return Self::ZERO;
        }
        let mut r = Self::from_u64(v.unsigned_abs());
        r.sign = v < 0;
        r
    }

    #[inline(always)]
    pub fn from_u128_scaled(sign: bool, sig: u128, exp_of_msb: i32) -> Self {
        if sig == 0 {
            return Self::ZERO;
        }
        let lz = sig.leading_zeros();
        Self {
            sign,
            exp: exp_of_msb - (lz as i32),
            hi: sig << lz,
            lo: 0,
        }
    }

    /// Approximate signed `f64` (saturating safely if exponent exceeds `f64` range).
    #[inline(always)]
    pub fn to_f64_approx(self) -> f64 {
        if self.is_zero() {
            return if self.sign { -0.0 } else { 0.0 };
        }
        if self.exp > 1020 {
            return if self.sign { -1e307 } else { 1e307 };
        }
        if self.exp < -1020 {
            return if self.sign { -0.0 } else { 0.0 };
        }
        let top53 = (self.hi >> 75) as u64;
        let biased = (self.exp + 1023) as u64;
        let bits = (if self.sign { 1u64 << 63 } else { 0 })
            | (biased << 52)
            | (top53 & ((1u64 << 52) - 1));
        f64::from_bits(bits)
    }

    #[inline(always)]
    pub fn cmp_abs(self, other: Self) -> Ordering {
        if self.is_zero() {
            return if other.is_zero() {
                Ordering::Equal
            } else {
                Ordering::Less
            };
        }
        if other.is_zero() {
            return Ordering::Greater;
        }
        self.exp
            .cmp(&other.exp)
            .then_with(|| self.hi.cmp(&other.hi))
            .then_with(|| self.lo.cmp(&other.lo))
    }

    #[cfg_attr(not(feature = "f80"), allow(dead_code))]
    #[inline(always)]
    pub fn cmp_val(self, other: Self) -> Ordering {
        if self.is_zero() && other.is_zero() {
            return Ordering::Equal;
        }
        match (self.sign, other.sign) {
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
            (false, false) => self.cmp_abs(other),
            (true, true) => other.cmp_abs(self),
        }
    }

    /// Normalize `(hi, lo)` with optional extra `guard` bit (at weight 2^-1 below `lo`)
    /// Normalize and round a 192-bit significand `(hi, lo)` with `guard`, `round`,
    /// and `sticky` bits into a 192-bit normalized `ExtFloat` (round-to-nearest-even).
    #[inline(always)]
    fn normalize_round_grs(
        sign: bool,
        mut exp: i32,
        mut hi: u128,
        mut lo: u64,
        guard: bool,
        round: bool,
        sticky: bool,
    ) -> Self {
        if hi == 0 && lo == 0 {
            if guard {
                return Self {
                    sign,
                    exp: exp - 192,
                    hi: 1u128 << 127,
                    lo: 0,
                };
            }
            return Self::ZERO;
        }
        let lz = if hi != 0 {
            hi.leading_zeros()
        } else {
            128 + lo.leading_zeros()
        };
        let (eff_guard, eff_sticky) = if lz == 0 {
            (guard, round || sticky)
        } else if lz == 1 {
            exp -= 1;
            hi = (hi << 1) | ((lo >> 63) as u128);
            lo = (lo << 1) | u64::from(guard);
            (round, sticky)
        } else {
            exp -= lz as i32;
            if lz < 64 {
                hi = (hi << lz) | ((lo >> (64 - lz)) as u128);
                lo = (lo << lz) | (if guard { 1u64 << (lz - 1) } else { 0 });
            } else if lz == 64 {
                hi = (hi << 64) | (lo as u128);
                lo = if guard { 1u64 << 63 } else { 0 };
            } else if lz < 128 {
                let s = lz - 64;
                hi = (hi << lz) | ((lo as u128) << s) | (if guard { 1u128 << (s - 1) } else { 0 });
                lo = 0;
            } else {
                let s = lz - 128;
                hi = ((lo as u128) << (64 + s)) | (if guard { 1u128 << (63 + s) } else { 0 });
                lo = 0;
            }
            return Self { sign, exp, hi, lo };
        };
        // Normalized (bit 127 of hi is set): round to nearest even using (eff_guard, eff_sticky).
        if eff_guard && (eff_sticky || (lo & 1) != 0) {
            let (new_lo, c1) = lo.overflowing_add(1);
            lo = new_lo;
            if c1 {
                let (new_hi, c2) = hi.overflowing_add(1);
                if c2 {
                    hi = 1u128 << 127;
                    lo = 0;
                    exp += 1;
                } else {
                    hi = new_hi;
                }
            }
        }
        Self { sign, exp, hi, lo }
    }

    /// Normalize and round a 192-bit significand `(hi, lo)` with `guard` and `sticky`.
    #[inline(always)]
    fn normalize_round(sign: bool, exp: i32, hi: u128, lo: u64, guard: bool, sticky: bool) -> Self {
        Self::normalize_round_grs(sign, exp, hi, lo, guard, false, sticky)
    }

    /// `self` plus a term of sign `negative` 2^-180 below its leading bit:
    /// far below the last bit of any target format, it only sets the sticky
    /// bit, so the rounded result moves one step in that direction where the
    /// mode rounds that way (for `f(x) = x (1 +- tiny)` at tiny `x`).
    #[inline]
    pub(crate) fn nudge(self, negative: bool) -> Self {
        self.add_exact_sticky(ExtFloat {
            sign: negative,
            exp: self.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        })
    }

    /// Addition with a single final rounding in mind: the result's top 191 bits are
    /// exact and bit 0 of `lo` is a sticky ("jam") bit that is set whenever any
    /// nonzero bits were discarded, so a later [`round_ext_to_ieee`] to 64 or 113
    /// bits is correctly rounded in every rounding mode (no 192-bit double rounding).
    ///
    /// Both operands must have their own bit 0 clear (true for every value that
    /// carries at most 191 significant bits, e.g. any `F80`/`F128` or exact product).
    pub fn add_exact_sticky(self, rhs: Self) -> Self {
        Wide::from_ext(self).add(Wide::from_ext(rhs)).0.to_ext_jam()
    }

    /// 192-bit addition `self + rhs`.
    pub fn add(self, rhs: Self) -> Self {
        if self.is_zero() {
            return rhs;
        }
        if rhs.is_zero() {
            return self;
        }
        let (a, b) = if self.cmp_abs(rhs) != Ordering::Less {
            (self, rhs)
        } else {
            (rhs, self)
        };
        let diff = i64::from(a.exp) - i64::from(b.exp);
        if diff >= 195 {
            return a;
        }
        let diff = diff as u32;
        // Right-shift b by `diff`, capturing (b_hi, b_lo, guard, round, sticky).
        let (b_hi, b_lo, guard, round, sticky_lo) = shr_192_grs(b.hi, b.lo, diff);

        if a.sign == b.sign {
            let sticky = round || sticky_lo;
            let (lo, c0) = a.lo.overflowing_add(b_lo);
            let (hi1, c1) = a.hi.overflowing_add(b_hi);
            let (hi, c2) = hi1.overflowing_add(c0 as u128);
            if c1 || c2 {
                // Overflowed 192 bits: shift right by 1, increment exp.
                let new_sticky = sticky || guard;
                let new_guard = (lo & 1) != 0;
                let new_lo = (lo >> 1) | ((hi as u64) << 63);
                let new_hi = (hi >> 1) | (1u128 << 127);
                Self::normalize_round(a.sign, a.exp + 1, new_hi, new_lo, new_guard, new_sticky)
            } else {
                Self::normalize_round(a.sign, a.exp, hi, lo, guard, sticky)
            }
        } else {
            // Subtract: |a| >= |b| -> borrow into (guard, round, sticky_lo).
            let sub_borrow = guard || round || sticky_lo;
            let (lo1, b0) = a.lo.overflowing_sub(b_lo);
            let (lo, b1) = lo1.overflowing_sub(sub_borrow as u64);
            let (hi1, _) = a.hi.overflowing_sub(b_hi);
            let hi = hi1.wrapping_sub((b0 as u128) + (b1 as u128));
            // Remainder after borrowing 1 from lo is 1 - (0.5*guard + 0.25*round + eps*sticky_lo).
            let (res_g, res_r, res_s) = if !sub_borrow {
                (false, false, false)
            } else if sticky_lo {
                (!guard, !round, true)
            } else if round {
                (!guard, true, false)
            } else {
                (true, false, false)
            };
            Self::normalize_round_grs(a.sign, a.exp, hi, lo, res_g, res_r, res_s)
        }
    }

    #[inline(always)]
    pub fn sub(self, rhs: Self) -> Self {
        self.add(rhs.neg())
    }

    /// 192-bit multiplication `self * rhs` via 3x3 64-bit schoolbook limbs.
    pub fn mul(self, rhs: Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::ZERO;
        }
        let sign = self.sign ^ rhs.sign;
        let a = [self.lo, self.hi as u64, (self.hi >> 64) as u64];
        let b = [rhs.lo, rhs.hi as u64, (rhs.hi >> 64) as u64];
        let mut p = [0u64; 6];
        for i in 0..3 {
            let mut carry: u128 = 0;
            let ai = a[i] as u128;
            for j in 0..3 {
                let prod = ai * (b[j] as u128) + (p[i + j] as u128) + carry;
                p[i + j] = prod as u64;
                carry = prod >> 64;
            }
            p[i + 3] = carry as u64;
        }
        // Product is in [2^382, 2^384). MSB is either bit 63 or bit 62 of p[5].
        let mut exp = self.exp + rhs.exp;
        if (p[5] >> 63) != 0 {
            exp += 1;
            let hi = ((p[5] as u128) << 64) | (p[4] as u128);
            let lo = p[3];
            let guard = (p[2] >> 63) != 0;
            let sticky = (p[2] & ((1u64 << 63) - 1)) != 0 || p[1] != 0 || p[0] != 0;
            Self::normalize_round(sign, exp, hi, lo, guard, sticky)
        } else {
            // Shift left by 1 so bit 63 of top word is 1.
            let w5 = (p[5] << 1) | (p[4] >> 63);
            let w4 = (p[4] << 1) | (p[3] >> 63);
            let w3 = (p[3] << 1) | (p[2] >> 63);
            let hi = ((w5 as u128) << 64) | (w4 as u128);
            let lo = w3;
            let guard = ((p[2] >> 62) & 1) != 0;
            let sticky = (p[2] & ((1u64 << 62) - 1)) != 0 || p[1] != 0 || p[0] != 0;
            Self::normalize_round(sign, exp, hi, lo, guard, sticky)
        }
    }

    /// Product with an integer.
    #[inline]
    pub fn mul_u64(self, k: u64) -> Self {
        self.mul(Self::from_u64(k))
    }

    /// 192-bit reciprocal `1 / self`: a 125-bit integer reciprocal of the top
    /// 128 bits ([`recip_u128`]) and one Newton-Raphson step. Uses no
    /// floating-point hardware, so it never raises IEEE exception flags.
    pub fn recip(self) -> Self {
        debug_assert!(!self.is_zero());
        let x = Self {
            sign: false,
            exp: 0,
            hi: self.hi,
            lo: self.lo,
        };
        // ~2^255 / hi in [2^127, 2^128): 1 / x scaled by 2^128 (saturated
        // for x = 1, which the Newton step absorbs).
        let seed = recip_u128(self.hi);
        debug_assert!(seed >> 127 != 0);
        let mut r = Self {
            sign: false,
            exp: -1,
            hi: seed,
            lo: 0,
        };
        r = r.mul(Self::TWO.sub(x.mul(r)));
        r.sign = self.sign;
        r.ldexp(-self.exp)
    }

    /// 192-bit division `self / rhs`.
    pub fn div(self, rhs: Self) -> Self {
        if self.is_zero() {
            return Self::ZERO;
        }
        let inv = rhs.recip();
        let q = self.mul(inv);
        // One residual correction guarantees < 1 ULP(192-bit).
        let rem = self.sub(q.mul(rhs));
        q.add(rem.mul(inv))
    }

    /// Division by a small integer: exact long division of the 192-bit significand
    /// in 32-bit digits using native `u64` division (round-to-nearest at 192 bits).
    pub fn div_u64(self, k: u64) -> Self {
        debug_assert!(k != 0);
        if self.is_zero() {
            return Self::ZERO;
        }
        if k >> 32 != 0 {
            return self.div(Self::from_u64(k));
        }
        let digits = [
            (self.hi >> 96) as u32,
            (self.hi >> 64) as u32,
            (self.hi >> 32) as u32,
            self.hi as u32,
            (self.lo >> 32) as u32,
            self.lo as u32,
            0,
            0,
        ];
        let mut rem = 0u64;
        let mut qh = 0u128;
        let mut ql = 0u128;
        for (i, &d) in digits.iter().enumerate() {
            let cur = (rem << 32) | d as u64;
            let q = cur / k;
            rem = cur - q * k;
            if i < 4 {
                qh = (qh << 32) | q as u128;
            } else {
                ql = (ql << 32) | q as u128;
            }
        }
        // Quotient (qh, ql) = floor(sig * 2^64 / k) >= 2^223, so lz <= 32.
        let lz = qh.leading_zeros();
        let (hi, low) = if lz == 0 {
            (qh, ql)
        } else {
            ((qh << lz) | (ql >> (128 - lz)), ql << lz)
        };
        let lo = (low >> 64) as u64;
        let guard = (low >> 63) & 1 != 0;
        let sticky = (low & ((1u128 << 63) - 1)) != 0 || rem != 0;
        Self::normalize_round(self.sign, self.exp - lz as i32, hi, lo, guard, sticky)
    }

    /// Division by a small integer as a product with its tabulated
    /// reciprocal (within an ulp of the quotient; about ten times faster
    /// than [`Self::div_u64`]), for the terms of the series.
    #[inline]
    pub fn div_small(self, k: u64) -> Self {
        if (1..RECIPROCALS.len() as u64).contains(&k) {
            self.mul(RECIPROCALS[k as usize])
        } else {
            self.div_u64(k)
        }
    }

    /// 192-bit square root for non-negative `self`.
    pub fn sqrt(self) -> Self {
        if self.is_zero() {
            return Self::ZERO;
        }
        debug_assert!(!self.sign);
        let odd = (self.exp & 1) != 0;
        let out_exp = self.exp >> 1;
        let x = Self {
            sign: false,
            exp: if odd { 1 } else { 0 },
            hi: self.hi,
            lo: self.lo,
        };
        // Integer seed (no FP flags): s = isqrt(x * 2^62) ~= sqrt(x) * 2^31, x in [1, 4).
        let x64 = (self.hi >> (65 - u32::from(odd))) as u64;
        let s = x64.isqrt().max(1);
        let mut r = Self::from_u64(((1u64 << 63) / s).min(u32::MAX as u64)).ldexp(-32);
        let three = Self::from_u64(3);
        for _ in 0..3 {
            let r2 = r.mul(r);
            let corr = three.sub(x.mul(r2));
            r = r.mul(corr).ldexp(-1);
        }
        let y = x.mul(r);
        // Final refinement y + (x - y^2) / (2 y), the division as a product
        // with r ~ 1 / y (the correction is far below the last bits of y).
        let y = y.add(x.sub(y.mul(y)).mul(r).ldexp(-1));
        y.ldexp(out_exp)
    }

    /// 192-bit cube root `self^(1/3)` preserving sign.
    pub fn cbrt(self) -> Self {
        if self.is_zero() {
            return Self::ZERO;
        }
        let sign = self.sign;
        let e = self.exp;
        let q = e.div_euclid(3);
        let rem = e.rem_euclid(3);
        let x = Self {
            sign: false,
            exp: rem,
            hi: self.hi,
            lo: self.lo,
        };
        // Integer seed (no FP flags): bitwise cube root of x * 2^60, x in [1, 8).
        let n = (self.hi >> (67 - rem as u32)) as u64;
        let mut c = 0u64;
        for b in (0..21).rev() {
            let t = c | (1u64 << b);
            if t * t * t <= n {
                c = t;
            }
        }
        let mut y = Self::from_u64(c).ldexp(-20);
        for _ in 0..4 {
            let y2 = y.mul(y);
            y = y.ldexp(1).add(x.div(y2)).mul(ONE_THIRD);
        }
        let mut out = y.ldexp(q);
        out.sign = sign;
        out
    }

    /// Floor of `self` as an `ExtFloat` (exact for `exp < 192`).
    pub fn floor(self) -> Self {
        if self.is_zero() {
            return Self::ZERO;
        }
        if self.exp < 0 {
            return if self.sign {
                Self::ONE.neg()
            } else {
                Self::ZERO
            };
        }
        if self.exp >= 191 {
            return self;
        }
        let int_bits = (self.exp + 1) as u32;
        let frac_bits = 192 - int_bits;
        let (hi, lo, has_frac) = mask_low_bits_192(self.hi, self.lo, frac_bits);
        let mut r = Self {
            sign: self.sign,
            exp: self.exp,
            hi,
            lo,
        };
        if self.sign && has_frac {
            r = r.sub(Self::ONE);
        }
        r
    }

    /// Nearest integer to `self` (ties away from zero) as `i64` for `|self| < 2^60`.
    pub fn round_i64(self) -> i64 {
        self.add(if self.sign {
            Self::HALF.neg()
        } else {
            Self::HALF
        })
        .trunc_to_i64()
    }

    /// Truncate `self` to `i64` (caller guarantees `|self| < 2^62`).
    pub fn trunc_to_i64(self) -> i64 {
        if self.is_zero() || self.exp < 0 {
            return 0;
        }
        let shift = 127 - (self.exp as u32);
        let mag = (self.hi >> shift) as i64;
        if self.sign { -mag } else { mag }
    }

    /// Whether `self` truncated to an integer is odd, at any magnitude: the
    /// bit worth one, if the significand reaches down to it.
    pub fn trunc_is_odd(self) -> bool {
        match self.exp {
            0..=127 => (self.hi >> (127 - self.exp)) & 1 != 0,
            128..=191 => (self.lo >> (191 - self.exp)) & 1 != 0,
            _ => false,
        }
    }
}

/// Right-shift a 192-bit integer `(hi, lo)` by `shift` bits (`0 <= shift <= 194`),
/// returning `(new_hi, new_lo, guard_bit, round_bit, sticky_bit)`.
#[inline(always)]
fn shr_192_grs(hi: u128, lo: u64, shift: u32) -> (u128, u64, bool, bool, bool) {
    if shift == 0 {
        return (hi, lo, false, false, false);
    }
    let (new_hi, new_lo) = if shift < 64 {
        (hi >> shift, ((hi as u64) << (64 - shift)) | (lo >> shift))
    } else if shift == 64 {
        (hi >> 64, hi as u64)
    } else if shift < 128 {
        (hi >> shift, (hi >> (shift - 64)) as u64)
    } else if shift < 192 {
        (0, (hi >> (shift - 64)) as u64)
    } else {
        (0, 0)
    };
    let bit = |pos: u32| -> bool {
        if pos < 64 {
            ((lo >> pos) & 1) != 0
        } else if pos < 192 {
            ((hi >> (pos - 64)) & 1) != 0
        } else {
            false
        }
    };
    let any_below = |n: u32| -> bool {
        if n == 0 {
            false
        } else if n < 64 {
            (lo & ((1u64 << n) - 1)) != 0
        } else if n == 64 {
            lo != 0
        } else if n < 192 {
            let s = n - 64;
            (hi & ((1u128 << s) - 1)) != 0 || lo != 0
        } else {
            hi != 0 || lo != 0
        }
    };
    let guard = bit(shift - 1);
    let round = shift >= 2 && bit(shift - 2);
    let sticky = shift >= 3 && any_below(shift - 2);
    (new_hi, new_lo, guard, round, sticky)
}

/// Right-shift a 192-bit integer `(hi, lo)` by `shift` bits (`0 <= shift <= 194`),
/// returning `(new_hi, new_lo, guard_bit, sticky_bit)`.
#[inline(always)]
fn shr_192(hi: u128, lo: u64, shift: u32) -> (u128, u64, bool, bool) {
    let (new_hi, new_lo, guard, round, sticky) = shr_192_grs(hi, lo, shift);
    (new_hi, new_lo, guard, round || sticky)
}

#[inline(always)]
fn mask_low_bits_192(hi: u128, lo: u64, n: u32) -> (u128, u64, bool) {
    if n == 0 {
        return (hi, lo, false);
    }
    if n < 64 {
        let mask = (1u64 << n) - 1;
        (hi, lo & !mask, (lo & mask) != 0)
    } else if n == 64 {
        (hi, 0, lo != 0)
    } else {
        let s = n - 64;
        let mask = (1u128 << s) - 1;
        (hi & !mask, 0, (hi & mask) != 0 || lo != 0)
    }
}

/// Round a 192-bit `ExtFloat` significand to `prec` bits (64 for `F80`, 113 for `F128`)
/// with IEEE 754 exponent range `[min_exp, max_exp]` (`[-16382, 16383]`), honoring
/// `mode` and returning `(rounded_sig, biased_exp, overflow, underflow, inexact)`.
///
/// For `F80`: `prec = 64`, `min_exp = -16382`, `max_exp = 16383`, `bias = 16383`.
/// For `F128`: `prec = 113`, `min_exp = -16382`, `max_exp = 16383`, `bias = 16383`.
pub(crate) fn round_ext_to_ieee(
    v: ExtFloat,
    prec: u32,
    min_exp: i32,
    max_exp: i32,
    mode: Rounding,
    force_inexact: bool,
) -> (u128, i32, bool, bool, bool) {
    if v.is_zero() {
        return (0, 0, false, force_inexact, force_inexact);
    }
    let exp = v.exp;
    if exp > max_exp {
        return (0, max_exp + 1, true, false, true);
    }

    // Number of bits to shift right from bit 191 down to bit (prec - 1):
    // Normal: shift = 192 - prec.
    // Subnormal (exp < min_exp): extra shift = min_exp - exp.
    let subnormal_shift = if exp < min_exp {
        (i64::from(min_exp) - i64::from(exp)).min(256) as u32
    } else {
        0
    };
    let total_shift = (192 - prec).saturating_add(subnormal_shift);
    if total_shift > 193 {
        // Strictly smaller than 0.5 * min_subnormal -> underflow!
        let inc = mode.rounds_away(v.sign);
        return (u128::from(inc), 0, false, true, true);
    }

    // Extract `(sig, guard, sticky)` by shifting `(v.hi, v.lo)` right by `total_shift`.
    let (sh_hi, sh_lo, guard, sticky) = shr_192(v.hi, v.lo, total_shift);
    // For prec <= 128, result fits in u128: low 128 bits of (sh_hi, sh_lo).
    let mut sig = ((sh_hi as u64) as u128) << 64 | (sh_lo as u128);
    let round_inexact = guard || sticky;
    let inexact = round_inexact || force_inexact;

    let round_up = if round_inexact {
        match mode {
            Rounding::Nearest => guard && (sticky || (sig & 1) != 0),
            _ => mode.rounds_away(v.sign),
        }
    } else {
        false
    };

    if round_up {
        sig += 1;
    }

    let top_bit = 1u128 << (prec - 1);
    if subnormal_shift > 0 {
        let rounded_to_normal = sig >= top_bit;
        // x86 detects tininess after rounding (to `prec` bits with an unbounded
        // exponent range); other targets (AArch64, soft-fp) before rounding.
        let tiny = if cfg!(any(target_arch = "x86", target_arch = "x86_64")) {
            !(rounded_to_normal && exp == min_exp - 1 && rounds_up_to_power_of_two(v, prec, mode))
        } else {
            true
        };
        let underflow = inexact && tiny;
        if rounded_to_normal {
            // Rounded up from the largest subnormal to the smallest normal.
            return (top_bit, 1, false, underflow, inexact);
        }
        return (sig, 0, false, underflow, inexact);
    }

    let mut out_exp = exp;
    if sig >= (top_bit << 1) {
        sig >>= 1;
        out_exp += 1;
        if out_exp > max_exp {
            return (0, max_exp + 1, true, false, true);
        }
    }
    let biased = out_exp + (max_exp); // bias == max_exp == 16383
    (sig, biased, false, false, inexact)
}

/// Whether rounding `v` (with `v.exp` unchanged) to `prec` bits in `mode` carries
/// into the next power of two, i.e. the rounded magnitude is `2^(v.exp + 1)`.
fn rounds_up_to_power_of_two(v: ExtFloat, prec: u32, mode: Rounding) -> bool {
    let (sh_hi, sh_lo, guard, sticky) = shr_192(v.hi, v.lo, 192 - prec);
    let sig = ((sh_hi as u64) as u128) << 64 | (sh_lo as u128);
    if sig != (1u128 << prec) - 1 || !(guard || sticky) {
        return false;
    }
    match mode {
        Rounding::Nearest => guard,
        _ => mode.rounds_away(v.sign),
    }
}

/// Round a finite nonzero `ExtFloat` to `f64`, honoring the active IEEE 754
/// rounding mode and exception flags.
pub(crate) fn ext_to_f64(v: ExtFloat) -> f64 {
    let neg = v.sign;
    let (sig, biased, ovf, unf, inexact) =
        round_ext_to_ieee(v, 53, -1022, 1023, rounding_mode(), false);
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

/// Round a finite nonzero `ExtFloat` to `f32`, honoring the active IEEE 754
/// rounding mode and exception flags.
pub(crate) fn ext_to_f32(v: ExtFloat) -> f32 {
    let neg = v.sign;
    let mode = rounding_mode();
    let (sig, biased, ovf, unf, inexact) = round_ext_to_ieee(v, 24, -126, 127, mode, false);
    if ovf {
        let _ = raise_overflow_f64(neg);
        return if mode.rounds_inward(neg) {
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
    f32::from_bits(sbit | ((biased as u32) << 23) | ((sig as u32) & 0x007f_ffff))
}

/// Shared exact IEEE 754 arithmetic, assignment, `Default`, and `From` trait
/// implementations for `F80` and `F128`.
macro_rules! ext_float_ops {
    ($T:ident) => {
        impl core::ops::Add for $T {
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
                        $crate::math::arch::rounding_mode() == $crate::math::arch::Rounding::Down
                    };
                    return if neg { Self::NEG_ZERO } else { Self::ZERO };
                }
                let s = self.to_ext().add_exact_sticky(rhs.to_ext());
                if s.is_zero() {
                    return if $crate::math::arch::rounding_mode()
                        == $crate::math::arch::Rounding::Down
                    {
                        Self::NEG_ZERO
                    } else {
                        Self::ZERO
                    };
                }
                Self::from_ext_rounded(s, false)
            }
        }

        impl core::ops::Sub for $T {
            type Output = Self;
            #[inline]
            fn sub(self, rhs: Self) -> Self {
                if self.is_nan() || rhs.is_nan() {
                    return Self::nan2(self, rhs);
                }
                self + (-rhs)
            }
        }

        impl core::ops::Mul for $T {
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
                let a = self.to_ext();
                let b = rhs.to_ext();
                let prod_ext =
                    $crate::math::ext::Wide::product(neg, a.exp, a.hi, b.exp, b.hi).to_ext_jam();
                Self::from_ext_rounded(prod_ext, false)
            }
        }

        impl core::ops::Div for $T {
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
                let (q, adj, inexact) = $crate::math::ext::div_sig(a.hi, b.hi);
                let q_ext = $crate::math::ext::ExtFloat {
                    sign: neg,
                    exp: a.exp - b.exp + adj,
                    hi: q,
                    lo: u64::from(inexact),
                };
                Self::from_ext_rounded(q_ext, false)
            }
        }

        impl core::ops::Rem for $T {
            type Output = Self;
            #[inline]
            fn rem(self, rhs: Self) -> Self {
                $crate::math::ext::libm::fmod(self, rhs)
            }
        }

        impl core::ops::AddAssign for $T {
            #[inline]
            fn add_assign(&mut self, rhs: Self) {
                *self = *self + rhs;
            }
        }

        impl core::ops::SubAssign for $T {
            #[inline]
            fn sub_assign(&mut self, rhs: Self) {
                *self = *self - rhs;
            }
        }

        impl core::ops::MulAssign for $T {
            #[inline]
            fn mul_assign(&mut self, rhs: Self) {
                *self = *self * rhs;
            }
        }

        impl core::ops::DivAssign for $T {
            #[inline]
            fn div_assign(&mut self, rhs: Self) {
                *self = *self / rhs;
            }
        }

        impl core::ops::RemAssign for $T {
            #[inline]
            fn rem_assign(&mut self, rhs: Self) {
                *self = *self % rhs;
            }
        }

        impl Default for $T {
            #[inline(always)]
            fn default() -> Self {
                Self::ZERO
            }
        }

        impl From<f32> for $T {
            #[inline]
            fn from(v: f32) -> Self {
                Self::from_f32(v)
            }
        }

        impl From<f64> for $T {
            #[inline]
            fn from(v: f64) -> Self {
                Self::from_f64(v)
            }
        }

        impl From<i32> for $T {
            #[inline]
            fn from(v: i32) -> Self {
                Self::from_i64(i64::from(v))
            }
        }

        impl From<u32> for $T {
            #[inline]
            fn from(v: u32) -> Self {
                Self::from_u64(u64::from(v))
            }
        }

        impl From<i64> for $T {
            #[inline]
            fn from(v: i64) -> Self {
                Self::from_i64(v)
            }
        }

        impl From<u64> for $T {
            #[inline]
            fn from(v: u64) -> Self {
                Self::from_u64(v)
            }
        }
    };
}
pub(crate) use ext_float_ops;

// ---- Exact integer kernels for correctly rounded F80 / F128 arithmetic ----

/// Exact `128 x 128 -> 256`-bit unsigned product `(hi, lo)`.
#[inline]
pub(crate) fn mul_128x128(a: u128, b: u128) -> (u128, u128) {
    let a0 = a as u64 as u128;
    let a1 = a >> 64;
    let b0 = b as u64 as u128;
    let b1 = b >> 64;
    let p00 = a0 * b0;
    let p01 = a0 * b1;
    let p10 = a1 * b0;
    let p11 = a1 * b1;
    let mid = (p00 >> 64) + (p01 as u64 as u128) + (p10 as u64 as u128);
    let lo = (p00 as u64 as u128) | (mid << 64);
    let hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64);
    (hi, lo)
}

/// 256-bit significand with a sticky ("jam") bit, used to add exact values and
/// round only once. Value is `(hi * 2^128 + lo) / 2^255 * 2^exp`; nonzero values
/// are normalized (bit 127 of `hi` set).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Wide {
    pub sign: bool,
    pub exp: i32,
    pub hi: u128,
    pub lo: u128,
}

impl Wide {
    #[inline]
    pub fn is_zero(self) -> bool {
        self.hi == 0 && self.lo == 0
    }

    /// Exact widening of a (normalized or zero) `ExtFloat`.
    #[inline]
    pub fn from_ext(e: ExtFloat) -> Self {
        Self {
            sign: e.sign,
            exp: e.exp,
            hi: e.hi,
            lo: (e.lo as u128) << 64,
        }
    }

    /// Exact product of two normalized significands (bit 127 set) whose values are
    /// `a / 2^127 * 2^ea` and `b / 2^127 * 2^eb`.
    #[inline]
    pub fn product(sign: bool, ea: i32, a: u128, eb: i32, b: u128) -> Self {
        let (h, l) = mul_128x128(a, b);
        if h >> 127 != 0 {
            Self {
                sign,
                exp: ea + eb + 1,
                hi: h,
                lo: l,
            }
        } else {
            Self {
                sign,
                exp: ea + eb,
                hi: (h << 1) | (l >> 127),
                lo: l << 1,
            }
        }
    }

    /// Narrow to an `ExtFloat`, jamming every discarded bit into bit 0 of `lo`.
    #[inline]
    pub fn to_ext_jam(self) -> ExtFloat {
        if self.is_zero() {
            return ExtFloat::ZERO;
        }
        ExtFloat {
            sign: self.sign,
            exp: self.exp,
            hi: self.hi,
            lo: ((self.lo >> 64) as u64) | u64::from(self.lo as u64 != 0),
        }
    }

    fn cmp_abs(self, other: Self) -> Ordering {
        match (self.is_zero(), other.is_zero()) {
            (true, true) => Ordering::Equal,
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
            _ => self
                .exp
                .cmp(&other.exp)
                .then_with(|| self.hi.cmp(&other.hi))
                .then_with(|| self.lo.cmp(&other.lo)),
        }
    }

    /// `self + rhs` keeping the top 255 bits exact plus a jam bit; also returns
    /// whether any nonzero bits were discarded. Requires bit 0 of the
    /// larger-magnitude operand to be clear (true for at most 255-bit values).
    /// An exactly zero sum is returned as `+0` (callers choose its sign).
    pub fn add(self, rhs: Self) -> (Self, bool) {
        if self.is_zero() {
            return (rhs, false);
        }
        if rhs.is_zero() {
            return (self, false);
        }
        let (a, b) = if self.cmp_abs(rhs) != Ordering::Less {
            (self, rhs)
        } else {
            (rhs, self)
        };
        let d = (a.exp as i64 - b.exp as i64).min(1024) as u32;
        let (bh, bl, lost) = shr256_jam(b.hi, b.lo, d);
        if a.sign == b.sign {
            let (l, c0) = a.lo.overflowing_add(bl);
            let (h1, c1) = a.hi.overflowing_add(bh);
            let (h, c2) = h1.overflowing_add(c0 as u128);
            if c1 || c2 {
                let dropped = l & 1;
                let out = Self {
                    sign: a.sign,
                    exp: a.exp + 1,
                    hi: (h >> 1) | (1u128 << 127),
                    lo: (l >> 1) | (h << 127) | dropped,
                };
                return (out, lost || dropped != 0);
            }
            return (
                Self {
                    sign: a.sign,
                    exp: a.exp,
                    hi: h,
                    lo: l,
                },
                lost,
            );
        }
        let (l, br) = a.lo.overflowing_sub(bl);
        let h = a.hi.wrapping_sub(bh).wrapping_sub(br as u128);
        if h == 0 && l == 0 {
            return (
                Self {
                    sign: false,
                    exp: 0,
                    hi: 0,
                    lo: 0,
                },
                lost,
            );
        }
        let lz = if h != 0 {
            h.leading_zeros()
        } else {
            128 + l.leading_zeros()
        };
        let (hi, lo) = shl256(h, l, lz);
        (
            Self {
                sign: a.sign,
                exp: a.exp - lz as i32,
                hi,
                lo,
            },
            lost,
        )
    }
}

/// Right shift of a 256-bit integer with every shifted-out bit ORed into bit 0.
/// Returns `(hi, lo, lost)`.
#[inline]
fn shr256_jam(hi: u128, lo: u128, n: u32) -> (u128, u128, bool) {
    if n == 0 {
        return (hi, lo, false);
    }
    if n >= 256 {
        let lost = (hi | lo) != 0;
        return (0, u128::from(lost), lost);
    }
    let (h, l, lost) = if n < 128 {
        (
            hi >> n,
            (lo >> n) | (hi << (128 - n)),
            (lo << (128 - n)) != 0,
        )
    } else if n == 128 {
        (0, hi, lo != 0)
    } else {
        let s = n - 128;
        (0, hi >> s, (hi << (128 - s)) != 0 || lo != 0)
    };
    (h, l | u128::from(lost), lost)
}

#[inline]
fn shl256(hi: u128, lo: u128, n: u32) -> (u128, u128) {
    match n {
        0 => (hi, lo),
        1..=127 => ((hi << n) | (lo >> (128 - n)), lo << n),
        128 => (lo, 0),
        129..=255 => (lo << (n - 128), 0),
        _ => (0, 0),
    }
}

/// `~2^255 / d` for `d` in `[2^127, 2^128)`, within a few units (integer Newton).
fn recip_u128(d: u128) -> u128 {
    let d32 = (d >> 96) as u64;
    let mut v = (((1u64 << 63) / d32).min(u32::MAX as u64) as u128) << 96;
    for _ in 0..3 {
        let (ph, pl) = mul_128x128(d, v);
        let half = 1u128 << 127;
        if ph >= half {
            // e = P - 2^255 >= 0: v -= v * e / 2^255.
            let (h, l) = mul_128x128(v, ph - half);
            v = v.saturating_sub((h << 1) | (l >> 127));
        } else {
            // e = 2^255 - P > 0 (top 128 bits; the rest only shifts v by < 2 units).
            let eh = half - ph - u128::from(pl != 0);
            let (h, l) = mul_128x128(v, eh);
            v = v.saturating_add((h << 1) | (l >> 127));
        }
    }
    v
}

/// Quotient of normalized significands `a, b` (bit 127 set): returns `(q, adj, inexact)`
/// with `a / b = (q + f) / 2^127 * 2^adj`, `q` normalized, `0 <= f < 1`, and
/// `inexact = (f != 0)`. Exact: the remainder is checked with full 256-bit products.
pub(crate) fn div_sig(a: u128, b: u128) -> (u128, i32, bool) {
    debug_assert!(a >> 127 == 1 && b >> 127 == 1);
    let v = recip_u128(b);
    let (ph, pl) = mul_128x128(a, v);
    // Numerator N = a * 2^127 (a >= b) or a * 2^128 (a < b); q ~ N / b.
    let (adj, nh, nl, mut q) = if a >= b {
        (0, a >> 1, a << 127, ph)
    } else {
        // Clamp if ph >= 2^127 (can happen when a == b - 1 so a * v >= 2^255).
        let q0 = if ph >> 127 != 0 {
            u128::MAX
        } else {
            (ph << 1) | (pl >> 127)
        };
        (-1, a, 0u128, q0)
    };
    // Signed 256-bit remainder r = N - q*b, then fix q by a few units.
    let (qh, ql) = mul_128x128(q, b);
    let (mut rl, br) = nl.overflowing_sub(ql);
    let mut rh = nh.wrapping_sub(qh).wrapping_sub(br as u128);
    while (rh as i128) < 0 {
        q -= 1;
        let (l, c) = rl.overflowing_add(b);
        rl = l;
        rh = rh.wrapping_add(c as u128);
    }
    while rh != 0 || rl >= b {
        q += 1;
        let (l, br) = rl.overflowing_sub(b);
        rl = l;
        rh = rh.wrapping_sub(br as u128);
    }
    (q, adj, rl != 0)
}

/// `floor(sqrt(M))` for `M = mh * 2^128 + ml` in `[2^254, 2^256)`; returns
/// `(s, exact)` with `s` in `[2^127, 2^128)` and `exact = (s^2 == M)`.
pub(crate) fn isqrt256(mh: u128, ml: u128) -> (u128, bool) {
    debug_assert!(mh >> 126 != 0);
    // y ~= 1/sqrt(x) with x = mh / 2^126 in [1, 4); Y = y * 2^128 (clamped).
    let s0 = ((mh >> 64) as u64).isqrt().max(1);
    let mut y = (((1u64 << 63) / s0).min(u32::MAX as u64) as u128) << 96;
    let quarter = 1u128 << 126;
    for _ in 0..3 {
        let (y2, _) = mul_128x128(y, y);
        let (th, _) = mul_128x128(mh, y2);
        // x*y^2 ~= th / 2^126; correction y * (1 - x y^2) / 2.
        if th >= quarter {
            let (h, l) = mul_128x128(y, th - quarter);
            y = y.saturating_sub((h << 1) | (l >> 127));
        } else {
            let (h, l) = mul_128x128(y, quarter - th);
            y = y.saturating_add((h << 1) | (l >> 127));
        }
    }
    // sqrt(M) = x * y * 2^127 = mh * Y / 2^127.
    let (h, l) = mul_128x128(mh, y);
    // Saturated: for sqrt(M) within a few units of 2^128 the estimate can
    // reach 2^128, and wrapped around it would leave the corrections below
    // 2^127 steps to make.
    let estimate = if h >> 127 != 0 {
        u128::MAX
    } else {
        (h << 1) | (l >> 127)
    };
    let mut s = estimate.max(1u128 << 127);
    // Exact correction against s^2 <= M < (s + 1)^2.
    let le = |s: u128| -> bool {
        let (sh, sl) = mul_128x128(s, s);
        sh < mh || (sh == mh && sl <= ml)
    };
    while !le(s) {
        s -= 1;
    }
    while s != u128::MAX && le(s + 1) {
        s += 1;
    }
    let (sh, sl) = mul_128x128(s, s);
    (s, sh == mh && sl == ml)
}

/// Square root of a nonnegative `Wide` value (`lost` = bits already discarded
/// into its jam bit): top 127 bits exact plus a jam bit, ready for one rounding.
pub(crate) fn sqrt_wide(w: Wide, lost: bool) -> ExtFloat {
    if w.is_zero() {
        return ExtFloat::ZERO;
    }
    let (mh, ml, dropped) = if w.exp & 1 == 0 {
        (w.hi >> 1, (w.lo >> 1) | (w.hi << 127), w.lo & 1 != 0)
    } else {
        (w.hi, w.lo, false)
    };
    let (s, exact) = isqrt256(mh, ml);
    ExtFloat {
        sign: false,
        exp: w.exp >> 1,
        hi: s,
        lo: u64::from(!exact || lost || dropped),
    }
}

/// Exact square root kernel for a finite positive `F80`/`F128` value.
#[inline]
pub(crate) fn sqrt_exact(x: ExtFloat) -> ExtFloat {
    sqrt_wide(Wide::from_ext(x), false)
}

/// Exact `fma` kernel: `a * b + c` with a single jam bit (`a`, `b`, `c` exact
/// values of at most 128 significant bits). Returns `None` for an exact zero sum.
pub(crate) fn fma_exact(a: ExtFloat, b: ExtFloat, c: ExtFloat) -> Option<ExtFloat> {
    let p = if a.is_zero() || b.is_zero() {
        Wide::from_ext(ExtFloat::ZERO)
    } else {
        Wide::product(a.sign ^ b.sign, a.exp, a.hi, b.exp, b.hi)
    };
    let (s, _) = p.add(Wide::from_ext(c));
    if s.is_zero() {
        None
    } else {
        Some(s.to_ext_jam())
    }
}

/// Exact `hypot` kernel: `sqrt(a^2 + b^2)` (both nonzero, finite).
pub(crate) fn hypot_exact(a: ExtFloat, b: ExtFloat) -> ExtFloat {
    let pa = Wide::product(false, a.exp, a.hi, a.exp, a.hi);
    let pb = Wide::product(false, b.exp, b.hi, b.exp, b.hi);
    let (s, lost) = pa.add(pb);
    sqrt_wide(s, lost)
}

/// Odd part and binary exponent of a nonzero value with `lo == 0`:
/// `|x| = odd * 2^k`.
#[inline]
pub(crate) fn odd_part(x: ExtFloat) -> (u128, i64) {
    debug_assert!(x.lo == 0 && !x.is_zero());
    let tz = x.hi.trailing_zeros();
    (x.hi >> tz, x.exp as i64 - 127 + tz as i64)
}

/// `(odd * 2^k)^n` (`n != 0`) formed exactly when possible: for `n > 0` the exact
/// power (if it fits in 191 bits); for `n < 0` the exact quotient `1 / odd^|n|`
/// with a jam bit (if `odd^|n|` fits in 128 bits). Ready for a single rounding.
pub(crate) fn exact_int_power(sign: bool, odd: u128, k: i64, n: i64) -> Option<ExtFloat> {
    let bits = 128 - odd.leading_zeros() as u64;
    let m = n.unsigned_abs();
    let limit = if n > 0 { 191 } else { 128 };
    if n == 0 || bits.saturating_mul(m) > limit {
        return None;
    }
    let base = ExtFloat::from_u128_scaled(false, odd, 127);
    let mut p = ExtFloat::ONE;
    let mut b = base;
    let mut e = m;
    while e != 0 {
        if e & 1 != 0 {
            p = p.mul(b);
        }
        e >>= 1;
        if e != 0 {
            b = b.mul(b);
        }
    }
    let scale = k.saturating_mul(n).clamp(-1_000_000, 1_000_000) as i32;
    if n > 0 {
        let mut r = p.ldexp(scale);
        r.sign = sign;
        return Some(r);
    }
    let (q, adj, inexact) = div_sig(1u128 << 127, p.hi);
    Some(ExtFloat {
        sign,
        exp: adj - p.exp + scale,
        hi: q,
        lo: u64::from(inexact),
    })
}

/// If the round-to-nearest `prec`-bit value of the cube-root approximation `r`
/// cubes exactly to `x`, returns it (so exact cube roots are returned without
/// raising `INEXACT` in any rounding mode).
pub(crate) fn exact_cbrt_candidate(x: ExtFloat, r: ExtFloat, prec: u32) -> Option<ExtFloat> {
    let (sh_hi, sh_lo, guard, sticky) = shr_192(r.hi, r.lo, 192 - prec);
    let mut sig = ((sh_hi as u64) as u128) << 64 | (sh_lo as u128);
    let mut exp = r.exp;
    if guard && (sticky || sig & 1 != 0) {
        sig += 1;
        if sig >> prec != 0 {
            sig >>= 1;
            exp += 1;
        }
    }
    let tz = sig.trailing_zeros();
    let odd = sig >> tz;
    if 128 - odd.leading_zeros() > 38 {
        return None;
    }
    let ck = exp as i64 - (prec as i64 - 1) + tz as i64;
    let (xo, xk) = odd_part(x.abs());
    if odd * odd * odd == xo && 3 * ck == xk {
        let mut c = ExtFloat::from_u128_scaled(false, odd, 127).ldexp(ck as i32);
        c.sign = x.sign;
        Some(c)
    } else {
        None
    }
}

#[cfg(test)]
mod unit_tests {
    use super::*;

    #[test]
    fn ext_float_engine_regressions() {
        // 1.0 - (1 - 2^-192) = 2^-192 (used to drop to ZERO before GRS fix).
        let just_below_one = ExtFloat {
            sign: false,
            exp: -1,
            hi: u128::MAX,
            lo: u64::MAX,
        };
        let d = ExtFloat::ONE.sub(just_below_one);
        assert!(!d.is_zero());
        assert!(!d.sign);
        assert_eq!(d.exp, -192);
        assert_eq!(d.hi, 1u128 << 127);
        assert_eq!(d.lo, 0);

        // lz == 1 subtraction RNE with guard + round + sticky:
        // a = 1.0, b = (1 + 2^-191) * 2^-2 = 0.25 + 2^-193 -> diff = 2,
        // exact a - b = 0.75 - 2^-193 = (1.5 - 2^-192) * 2^-1.
        // Normalized to exp = -1: mantissa is 1.5 - 2^-192 (exact tie at bit -192,
        // below bit -191 = LSB), so RNE ties-to-even rounds to 1.5 * 2^-1 = 0.75!
        let b_tie = ExtFloat {
            sign: false,
            exp: -2,
            hi: 1u128 << 127,
            lo: 1,
        };
        let r_tie = ExtFloat::ONE.sub(b_tie);
        assert_eq!(r_tie.exp, -1);
        assert_eq!(r_tie.hi, 3u128 << 126);
        assert_eq!(r_tie.lo, 0);

        // With an odd LSB (a = 1 + 2^-190 = 1 + 2*ulp(1), wait: at exp = -1, LSB is 2^-192):
        // a = 1 + 2^-191 (odd after shift-left-by-1? Wait: a - b = 0.75 + 2^-191 - 2^-193):
        // Let a = 1 + 2^-191 (lo = 1), b = 0.25 + 2^-193 (b_tie):
        // a - b = (1.5 + 2^-190 - 2^-192) * 2^-1 -> normalized at exp = -1:
        // hi = 3<<126, lo = 1 (LSB weight 2^-191 at exp=-1 -> 2^-192 in value),
        // exact minus 2^-193 is midpoint between lo=1 and lo=2, so RNE rounds to EVEN (lo = 2? no,
        // 1 + 2^-191 - (0.25 + 2^-193) = 0.75 + 3 * 2^-193 = (1.5 + 3 * 2^-192) * 2^-1:
        // at exp = -1, 1 ULP is 2^-192! Wait: 3 * 2^-192 * 2^-1 = 1.5 ULP -> midpoint between lo=1 and lo=2 -> rounds to even lo=2!).
        let a_odd = ExtFloat {
            sign: false,
            exp: 0,
            hi: 1u128 << 127,
            lo: 1,
        };
        let r_odd = a_odd.sub(b_tie);
        assert_eq!(r_odd.exp, -1);
        assert_eq!(r_odd.hi, 3u128 << 126);
        assert_eq!(r_odd.lo, 2);

        // div_sig(b - 1, b) must terminate and satisfy q*b <= 2^128*(b-1) < (q+1)*b
        // (for 2^127 < b < 2^128, floor(2^128*(b-1)/b) = 2^128 - 2 = u128::MAX - 1).
        for b in [(1u128 << 127) | 1, (1u128 << 127) + 12345, u128::MAX] {
            let (q, adj, inexact) = div_sig(b - 1, b);
            assert_eq!(q, u128::MAX - 1);
            assert_eq!(adj, -1);
            assert!(inexact);
        }

        // div_small with k >= 2^32 must not truncate k on 32-bit targets.
        let big_k = 1u64 << 32;
        let q = ExtFloat::from_u64(big_k).div_small(big_k);
        assert_eq!(q.exp, 0);
        assert_eq!(q.hi, 1u128 << 127);
        assert_eq!(q.lo, 0);
    }
}
