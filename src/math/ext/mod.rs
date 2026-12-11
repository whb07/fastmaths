//! Internal 192-bit software floating-point engine (`ExtFloat`) powering
//! `fastmaths::f80` (64-bit significand) and `fastmaths::f128` (113-bit significand).
//!
//! Pure `no_std` integer arithmetic with unbounded `i32` exponent (no intermediate
//! overflow/underflow) and 79–128 guard bits over `F128`/`F80`.

pub(crate) mod data;
pub(crate) mod elem;
pub(crate) mod special;

use super::arch::Rounding;
use core::cmp::Ordering;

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

    #[inline(always)]
    pub fn from_f64(x: f64) -> Self {
        let bits = x.to_bits();
        let sign = (bits >> 63) != 0;
        let exp = ((bits >> 52) & 0x7ff) as i32;
        let frac = bits & ((1u64 << 52) - 1);
        if exp == 0 {
            if frac == 0 {
                return Self {
                    sign,
                    exp: 0,
                    hi: 0,
                    lo: 0,
                };
            }
            let lz = frac.leading_zeros();
            let shift = lz - 11; // bit 52 at position 11 from MSB
            let m = frac << shift;
            return Self {
                sign,
                exp: -1022 - (shift as i32),
                hi: (m as u128) << 75,
                lo: 0,
            };
        }
        let m = frac | (1u64 << 52);
        Self {
            sign,
            exp: exp - 1023,
            hi: (m as u128) << 75,
            lo: 0,
        }
    }

    /// Approximate `f64` value with exponent clamped to `[0, 1]` (returns `(mantissa_in_1_2, exp)`).
    #[inline(always)]
    pub fn approx_mantissa_f64(self) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let top53 = (self.hi >> 75) as u64;
        let bits = (if self.sign { 1u64 << 63 } else { 0 })
            | (1023u64 << 52)
            | (top53 & ((1u64 << 52) - 1));
        f64::from_bits(bits)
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
    /// and `sticky` flag into a 192-bit normalized `ExtFloat` (round-to-nearest-even).
    #[inline(always)]
    fn normalize_round(
        sign: bool,
        mut exp: i32,
        mut hi: u128,
        mut lo: u64,
        guard: bool,
        sticky: bool,
    ) -> Self {
        if hi == 0 && lo == 0 {
            return Self::ZERO;
        }
        let lz = if hi != 0 {
            hi.leading_zeros()
        } else {
            128 + lo.leading_zeros()
        };
        if lz > 0 {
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
        }
        // Already normalized (bit 127 of hi is set): round to nearest even using (guard, sticky).
        if guard && (sticky || (lo & 1) != 0) {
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

    /// Exact-sticky 192-bit addition for IEEE 754 `Add`/`Sub`/`FMA` on `F80`/`F128`:
    /// even when `|a.exp - b.exp| >= 195`, preserves a sticky bit in bit 0 of `lo`
    /// so final rounding to 64 or 113 bits is 100% bit-exact and flag-exact in all 4 modes.
    pub fn add_exact_sticky(self, rhs: Self) -> Self {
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
        let diff = (a.exp - b.exp) as u32;
        if diff >= 195 {
            if a.sign == b.sign {
                return Self {
                    sign: a.sign,
                    exp: a.exp,
                    hi: a.hi,
                    lo: a.lo | 1,
                };
            }
            // Subtract tiny epsilon from |a|: subtract 1 from the 192-bit significand.
            let (lo, borrow) = a.lo.overflowing_sub(1);
            let hi = a.hi.wrapping_sub(borrow as u128);
            return Self::normalize_round(a.sign, a.exp, hi, lo, false, true);
        }
        self.add(rhs)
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
        let diff = (a.exp - b.exp) as u32;
        if diff >= 195 {
            return a;
        }
        // Right-shift b by `diff`, capturing (b_hi, b_lo, guard, sticky).
        let (b_hi, b_lo, guard, sticky) = shr_192(b.hi, b.lo, diff);

        if a.sign == b.sign {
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
            // Subtract: |a| >= |b| -> borrow into (guard, sticky) when guard || sticky.
            let sub_borrow = guard || sticky;
            let (lo1, b0) = a.lo.overflowing_sub(b_lo);
            let (lo, b1) = lo1.overflowing_sub(sub_borrow as u64);
            let (hi1, _) = a.hi.overflowing_sub(b_hi);
            let hi = hi1.wrapping_sub((b0 as u128) + (b1 as u128));
            // Remainder after borrowing 1 from lo is (1 - 0.5*guard - eps*sticky).
            let res_guard = if sticky { !guard } else { guard };
            Self::normalize_round(a.sign, a.exp, hi, lo, res_guard, sticky)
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

    /// Fast multiply by `u64`.
    #[inline]
    pub fn mul_u64(self, k: u64) -> Self {
        self.mul(Self::from_u64(k))
    }

    /// 192-bit reciprocal `1 / self` via `f64`-seeded Newton-Raphson (53 -> 105 -> 192 bits).
    pub fn recip(self) -> Self {
        debug_assert!(!self.is_zero());
        let m_f64 = self.approx_mantissa_f64();
        let mut r = Self::from_f64(1.0 / m_f64);
        // Normalize self into [1, 2) for the iteration, then adjust exp at the end.
        let x = Self {
            sign: self.sign,
            exp: 0,
            hi: self.hi,
            lo: self.lo,
        };
        // 3 Newton steps lift 53 -> 105 -> 192 bits cleanly.
        for _ in 0..3 {
            let err = Self::TWO.sub(x.mul(r));
            r = r.mul(err);
        }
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

    #[inline]
    pub fn div_u64(self, k: u64) -> Self {
        self.div(Self::from_u64(k))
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
        let x_f64 = x.approx_mantissa_f64() * if odd { 2.0 } else { 1.0 };
        let mut r = Self::from_f64(1.0 / super::sqrt(x_f64));
        let three = Self::from_u64(3);
        for _ in 0..3 {
            let r2 = r.mul(r);
            let corr = three.sub(x.mul(r2));
            r = r.mul(corr).ldexp(-1);
        }
        let y = x.mul(r);
        // Final Heron refinement: 0.5 * (y + x / y)
        let y = y.add(x.div(y)).ldexp(-1);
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
        let scale = match rem {
            0 => 1.0,
            1 => 2.0,
            _ => 4.0,
        };
        let x_f64 = x.approx_mantissa_f64() * scale;
        let mut y = Self::from_f64(super::cbrt(x_f64));
        let three = Self::from_u64(3);
        for _ in 0..3 {
            let y2 = y.mul(y);
            let num = y.ldexp(1).add(x.div(y2));
            y = num.div(three);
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

    /// Nearest integer to `self` (ties to even) as `i64` for `|self| < 2^60`,
    /// returning `(k, self - k)`.
    pub fn round_nearest_i64(self) -> (i64, Self) {
        let shifted = self.add(if self.sign {
            Self::HALF.neg()
        } else {
            Self::HALF
        });
        let f = shifted.trunc_to_i64();
        (f, self.sub(Self::from_i64(f)))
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
}

/// Right-shift a 192-bit integer `(hi, lo)` by `shift` bits (`0 <= shift <= 194`),
/// returning `(new_hi, new_lo, guard_bit, sticky_bit)`.
#[inline(always)]
fn shr_192(hi: u128, lo: u64, shift: u32) -> (u128, u64, bool, bool) {
    if shift == 0 {
        return (hi, lo, false, false);
    }
    if shift < 64 {
        let new_hi = hi >> shift;
        let new_lo = ((hi as u64) << (64 - shift)) | (lo >> shift);
        let guard = ((lo >> (shift - 1)) & 1) != 0;
        let mask = if shift == 1 {
            0
        } else {
            (1u64 << (shift - 1)) - 1
        };
        let sticky = (lo & mask) != 0;
        (new_hi, new_lo, guard, sticky)
    } else if shift == 64 {
        let new_hi = hi >> 64;
        let new_lo = hi as u64;
        let guard = (lo >> 63) != 0;
        let sticky = (lo & ((1u64 << 63) - 1)) != 0;
        (new_hi, new_lo, guard, sticky)
    } else if shift < 128 {
        let s = shift - 64;
        let new_hi = hi >> shift;
        let new_lo = (hi >> s) as u64;
        let guard = ((hi >> (s - 1)) & 1) != 0;
        let mask = if s == 1 { 0 } else { (1u128 << (s - 1)) - 1 };
        let sticky = (hi & mask) != 0 || lo != 0;
        (new_hi, new_lo, guard, sticky)
    } else if shift == 128 {
        let new_hi = 0;
        let new_lo = (hi >> 64) as u64;
        let guard = ((hi >> 63) & 1) != 0;
        let sticky = (hi & ((1u128 << 63) - 1)) != 0 || lo != 0;
        (new_hi, new_lo, guard, sticky)
    } else if shift < 192 {
        let s = shift - 128;
        let new_hi = 0;
        let new_lo = (hi >> (64 + s)) as u64;
        let guard = ((hi >> (63 + s)) & 1) != 0;
        let sticky = (hi & ((1u128 << (63 + s)) - 1)) != 0 || lo != 0;
        (new_hi, new_lo, guard, sticky)
    } else if shift == 192 {
        let guard = (hi >> 127) != 0;
        let sticky = (hi & ((1u128 << 127) - 1)) != 0 || lo != 0;
        (0, 0, guard, sticky)
    } else {
        (0, 0, false, hi != 0 || lo != 0)
    }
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
) -> (u128, i32, bool, bool, bool) {
    if v.is_zero() {
        return (0, 0, false, false, false);
    }
    let exp = v.exp;
    if exp > max_exp {
        return (0, max_exp + 1, true, false, true);
    }

    // Number of bits to shift right from bit 191 down to bit (prec - 1):
    // Normal: shift = 192 - prec.
    // Subnormal (exp < min_exp): extra shift = min_exp - exp.
    let subnormal_shift = if exp < min_exp {
        (min_exp - exp) as u32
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
    let inexact = guard || sticky;

    let round_up = if inexact {
        match mode {
            Rounding::Nearest => guard && (sticky || (sig & 1) != 0),
            Rounding::Down => v.sign,
            Rounding::Up => !v.sign,
            Rounding::TowardZero => false,
        }
    } else {
        false
    };

    if round_up {
        sig += 1;
    }

    let top_bit = 1u128 << (prec - 1);
    if subnormal_shift > 0 {
        let tiny_after = sig < top_bit;
        let tiny_before = true;
        let underflow = inexact
            && if cfg!(any(target_arch = "x86", target_arch = "x86_64")) {
                tiny_after
            } else {
                tiny_before
            };
        if !tiny_after {
            // Rounded up from max subnormal to min normal!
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
