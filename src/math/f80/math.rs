//! Complete 80-bit extended precision (`F80`) math routine family matching
//! glibc `*l` (`x86_64`) semantics, rounding modes, and IEEE 754 exception flags.

use super::super::arch::{Rounding, rounding_mode};
use super::super::ext::{ExtFloat, data, elem, special};
use super::super::utils::{raise_inexact, raise_invalid, raise_underflow};
use super::{F80, Kind80};
use core::cmp::Ordering;

/// Classification constants matching `fastmaths`.
pub use super::super::{
    FP_ILOGB0, FP_ILOGBNAN, FP_INFINITE, FP_NAN, FP_NORMAL, FP_SUBNORMAL, FP_ZERO,
};

// ---- Classification & bit manipulation ----

/// Classify `x` into `FP_NAN`, `FP_INFINITE`, `FP_ZERO`, `FP_SUBNORMAL`, or `FP_NORMAL`.
#[inline]
pub fn fpclassify(x: F80) -> i32 {
    match x.kind() {
        Kind80::Zero => FP_ZERO,
        Kind80::Normal => FP_NORMAL,
        Kind80::Subnormal => FP_SUBNORMAL,
        Kind80::Infinity => FP_INFINITE,
        Kind80::QuietNan | Kind80::SignalingNan | Kind80::Unsupported => FP_NAN,
    }
}

/// Whether `x` is finite.
#[inline]
pub fn isfinite(x: F80) -> bool {
    x.is_finite()
}

/// Whether `x` is `±∞`.
#[inline]
pub fn isinf(x: F80) -> bool {
    x.is_infinite()
}

/// Whether `x` is NaN (or unsupported x87 encoding).
#[inline]
pub fn isnan(x: F80) -> bool {
    x.is_nan()
}

/// Whether `x` has its sign bit set.
#[inline]
pub fn signbit(x: F80) -> bool {
    x.is_sign_negative()
}

/// Magnitude of `x` with the sign bit of `y`.
#[inline]
pub fn copysign(x: F80, y: F80) -> F80 {
    F80::from_bits(
        x.mantissa(),
        (x.sign_exp() & 0x7fff) | (y.sign_exp() & 0x8000),
    )
}

/// Absolute value of `x`.
#[inline]
pub fn fabs(x: F80) -> F80 {
    x.abs()
}

/// Positive difference `max(x - y, 0.0)`.
#[inline]
pub fn fdim(x: F80, y: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if y.is_nan() {
        return y.quiet_nan();
    }
    if x <= y { F80::ZERO } else { x - y }
}

/// Maximum of `x` and `y` (`+0.0 > -0.0`, NaN returns other operand).
#[inline]
pub fn fmax(x: F80, y: F80) -> F80 {
    if matches!(x.kind(), Kind80::SignalingNan | Kind80::Unsupported) {
        return x.quiet_nan();
    }
    if matches!(y.kind(), Kind80::SignalingNan | Kind80::Unsupported) {
        return y.quiet_nan();
    }
    if x.is_nan() {
        return if y.is_nan() { x } else { y };
    }
    if y.is_nan() {
        return x;
    }
    if x.is_zero() && y.is_zero() {
        return if x.is_sign_negative() && y.is_sign_negative() {
            F80::NEG_ZERO
        } else {
            F80::ZERO
        };
    }
    if x > y { x } else { y }
}

/// Minimum of `x` and `y` (`-0.0 < +0.0`, NaN returns other operand).
#[inline]
pub fn fmin(x: F80, y: F80) -> F80 {
    if matches!(x.kind(), Kind80::SignalingNan | Kind80::Unsupported) {
        return x.quiet_nan();
    }
    if matches!(y.kind(), Kind80::SignalingNan | Kind80::Unsupported) {
        return y.quiet_nan();
    }
    if x.is_nan() {
        return if y.is_nan() { x } else { y };
    }
    if y.is_nan() {
        return x;
    }
    if x.is_zero() && y.is_zero() {
        return if x.is_sign_negative() || y.is_sign_negative() {
            F80::NEG_ZERO
        } else {
            F80::ZERO
        };
    }
    if x < y { x } else { y }
}

/// Next representable `F80` after `x` toward `y`.
pub fn nextafter(x: F80, y: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if y.is_nan() {
        return y.quiet_nan();
    }
    if x == y {
        return y;
    }
    if x.is_zero() {
        let sign = y.sign_exp() & 0x8000;
        raise_underflow();
        return F80::from_bits(1, sign);
    }
    // Canonicalize pseudo-denormals (exp == 0 && int_bit == 1) to exp == 1.
    let mut exp = x.biased_exp();
    let mut mant = x.mantissa();
    let sign = x.sign_exp() & 0x8000;
    if exp == 0 && (mant >> 63) != 0 {
        exp = 1;
    }
    let away = (!x.is_sign_negative() && y > x) || (x.is_sign_negative() && y < x);
    if away {
        if exp == 0 {
            mant += 1;
            if (mant >> 63) != 0 {
                exp = 1;
            }
        } else if mant == u64::MAX {
            mant = 0x8000_0000_0000_0000;
            exp += 1;
            if exp == 0x7fff {
                let _ = F80::overflow(sign != 0);
                return F80::from_bits(0x8000_0000_0000_0000, sign | 0x7fff);
            }
        } else {
            mant += 1;
        }
    } else if exp == 0 {
        mant -= 1;
        raise_underflow();
        return F80::from_bits(mant, sign);
    } else if exp == 0x7fff {
        return F80::from_bits(u64::MAX, sign | 0x7ffe);
    } else if mant == 0x8000_0000_0000_0000 {
        exp -= 1;
        if exp == 0 {
            mant = 0x7fff_ffff_ffff_ffff;
            raise_underflow();
        } else {
            mant = u64::MAX;
        }
    } else {
        mant -= 1;
    }
    if exp == 0 {
        raise_underflow();
    }
    F80::from_bits(mant, sign | exp)
}

// ---- Scaling & decomposition ----

/// Split `x` into normalized `(mantissa in [0.5, 1.0), exponent)`.
pub fn frexp(x: F80) -> (F80, i32) {
    if x.is_nan() {
        return (x.quiet_nan(), 0);
    }
    if x.is_zero() || x.is_infinite() {
        return (x, 0);
    }
    let e = x.to_ext();
    let sign = if e.sign { 0x8000u16 } else { 0 };
    (
        F80::from_bits((e.hi >> 64) as u64, sign | 0x3ffe),
        e.exp + 1,
    )
}

/// Scale `x` by `2^n` with exact IEEE 754 rounding and flags.
pub fn scalbn(x: F80, n: i32) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() || n == 0 {
        return x;
    }
    let mut e = x.to_ext();
    let new_exp = (e.exp as i64) + (n as i64);
    if new_exp > 16383 {
        return F80::overflow(e.sign);
    }
    if new_exp < -16500 {
        return F80::underflow(e.sign);
    }
    e.exp = new_exp as i32;
    F80::from_ext_rounded(e, false)
}

/// Alias for [`scalbn`].
#[inline]
pub fn ldexp(x: F80, n: i32) -> F80 {
    scalbn(x, n)
}

/// Scale `x` by `2^n` (`i64` exponent).
#[inline]
pub fn scalbln(x: F80, n: i64) -> F80 {
    scalbn(x, n.clamp(i32::MIN as i64, i32::MAX as i64) as i32)
}

/// Unbiased base-2 exponent of `x` as `F80`.
pub fn logb(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F80::div_by_zero(true);
    }
    if x.is_infinite() {
        return F80::INFINITY;
    }
    F80::from_i64(x.to_ext().exp as i64)
}

/// Unbiased base-2 exponent of `x` as `i32`.
pub fn ilogb(x: F80) -> i32 {
    if x.is_zero() {
        raise_invalid();
        return FP_ILOGB0;
    }
    if x.is_nan() {
        raise_invalid();
        return FP_ILOGBNAN;
    }
    if x.is_infinite() {
        raise_invalid();
        return i32::MAX;
    }
    x.to_ext().exp
}

/// Split `x` into `(fractional, integral)` parts.
pub fn modf(x: F80) -> (F80, F80) {
    if x.is_nan() {
        let q = x.quiet_nan();
        return (q, q);
    }
    if x.is_infinite() {
        return (copysign(F80::ZERO, x), x);
    }
    let i = trunc(x);
    let f = x - i;
    (copysign(f, x), i)
}

// ---- Rounding ----

/// Truncate `x` toward zero to an integer (exact, no `INEXACT`).
pub fn trunc(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let e = x.to_ext();
    if e.exp < 0 {
        return copysign(F80::ZERO, x);
    }
    if e.exp >= 63 {
        return x;
    }
    let frac_bits = 63 - (e.exp as u32);
    let mask = (1u64 << frac_bits) - 1;
    let m = (e.hi >> 64) as u64;
    if (m & mask) == 0 {
        return x;
    }
    let sign = if e.sign { 0x8000u16 } else { 0 };
    F80::from_bits(m & !mask, sign | ((e.exp + 16383) as u16))
}

/// Largest integer not greater than `x` (exact, no `INEXACT`).
pub fn floor(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let t = trunc(x);
    if x.is_sign_negative() && t != x {
        t - F80::ONE
    } else {
        t
    }
}

/// Smallest integer not less than `x` (exact, no `INEXACT`).
pub fn ceil(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let t = trunc(x);
    if !x.is_sign_negative() && t != x {
        t + F80::ONE
    } else {
        t
    }
}

/// Nearest integer to `x`, ties away from zero (no `INEXACT`).
pub fn round(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let e = x.to_ext();
    if e.exp < 0 {
        return if e.exp == -1 {
            copysign(F80::ONE, x)
        } else {
            copysign(F80::ZERO, x)
        };
    }
    if e.exp >= 63 {
        return x;
    }
    let frac_bits = 63 - (e.exp as u32);
    let half = 1u64 << (frac_bits - 1);
    let mask = (half << 1) - 1;
    let m = (e.hi >> 64) as u64;
    if (m & mask) == 0 {
        return x;
    }
    let (new_m, carry) = m.overflowing_add(half);
    let sign = if e.sign { 0x8000u16 } else { 0 };
    if carry {
        F80::from_bits(0x8000_0000_0000_0000, sign | ((e.exp + 16384) as u16))
    } else {
        F80::from_bits(new_m & !mask, sign | ((e.exp + 16383) as u16))
    }
}

fn round_even(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let e = x.to_ext();
    if e.exp >= 63 {
        return x;
    }
    if e.exp < 0 {
        let m = (e.hi >> 64) as u64;
        return if e.exp == -1 && m > 0x8000_0000_0000_0000 {
            copysign(F80::ONE, x)
        } else {
            copysign(F80::ZERO, x)
        };
    }
    let frac_bits = 63 - (e.exp as u32);
    let half = 1u64 << (frac_bits - 1);
    let mask = (half << 1) - 1;
    let m = (e.hi >> 64) as u64;
    let frac = m & mask;
    if frac == 0 {
        return x;
    }
    let lsb = 1u64 << frac_bits;
    let base = m & !mask;
    let sign = if e.sign { 0x8000u16 } else { 0 };
    if frac > half || (frac == half && (base & lsb) != 0) {
        let (new_m, carry) = base.overflowing_add(lsb);
        if carry {
            F80::from_bits(0x8000_0000_0000_0000, sign | ((e.exp + 16384) as u16))
        } else {
            F80::from_bits(new_m, sign | ((e.exp + 16383) as u16))
        }
    } else {
        F80::from_bits(base, sign | ((e.exp + 16383) as u16))
    }
}

/// Round `x` to an integer in the active rounding mode without raising `INEXACT`.
#[inline]
pub fn nearbyint(x: F80) -> F80 {
    match rounding_mode() {
        Rounding::Nearest => round_even(x),
        Rounding::Down => floor(x),
        Rounding::Up => ceil(x),
        Rounding::TowardZero => trunc(x),
    }
}

/// Round `x` to an integer in the active rounding mode, raising `INEXACT` if changed.
#[inline]
pub fn rint(x: F80) -> F80 {
    let r = nearbyint(x);
    if x.is_finite() && r != x {
        raise_inexact();
    }
    r
}

fn exact_int_to_i64(r: F80) -> Option<i64> {
    if !r.is_finite() {
        return None;
    }
    if r.is_zero() {
        return Some(0);
    }
    let e = r.to_ext();
    if e.exp > 63 {
        return None;
    }
    if e.exp == 63 {
        if e.sign && e.hi == (1u128 << 127) {
            return Some(i64::MIN);
        }
        return None;
    }
    let m = ((e.hi >> 64) as u64) >> (63 - e.exp as u32);
    if e.sign {
        Some((m as i64).wrapping_neg())
    } else {
        Some(m as i64)
    }
}

/// Round `x` to `i64` using the active rounding mode.
pub fn lrint(x: F80) -> i64 {
    if !x.is_finite() {
        raise_invalid();
        return i64::MIN;
    }
    let r = nearbyint(x);
    match exact_int_to_i64(r) {
        Some(v) => {
            if r != x {
                raise_inexact();
            }
            v
        }
        None => {
            raise_invalid();
            i64::MIN
        }
    }
}

/// Alias for [`lrint`].
#[inline]
pub fn llrint(x: F80) -> i64 {
    lrint(x)
}

/// Round `x` to nearest `i64` (ties away from zero, no `INEXACT`).
pub fn lround(x: F80) -> i64 {
    if !x.is_finite() {
        raise_invalid();
        return i64::MIN;
    }
    let r = round(x);
    match exact_int_to_i64(r) {
        Some(v) => v,
        None => {
            raise_invalid();
            i64::MIN
        }
    }
}

/// Alias for [`lround`].
#[inline]
pub fn llround(x: F80) -> i64 {
    lround(x)
}

// ---- Remainders ----

/// Exact IEEE 754 `fmod` on `F80`.
pub fn fmod(x: F80, y: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if y.is_nan() {
        return y.quiet_nan();
    }
    if x.is_infinite() || y.is_zero() {
        return F80::domain_nan();
    }
    if x.is_zero() || y.is_infinite() {
        return x;
    }
    let ex = x.to_ext();
    let ey = y.to_ext();
    if ex.cmp_abs(ey) == Ordering::Less {
        return x;
    }
    if ex.cmp_abs(ey) == Ordering::Equal {
        return copysign(F80::ZERO, x);
    }
    let mut rem = ex.hi >> 64;
    let div = ey.hi >> 64;
    let mut n = ex.exp - ey.exp;
    while n > 0 {
        let step = n.min(63);
        rem = (rem << step) % div;
        n -= step;
    }
    rem %= div;
    if rem == 0 {
        return copysign(F80::ZERO, x);
    }
    let r_ext = ExtFloat::from_u128_scaled(ex.sign, rem, ey.exp + 64);
    // Note: rem is in [1, 2^64), weight of bit 63 is 2^ey.exp, so exp_of_msb for u128 (bit 127) is ey.exp + 64.
    F80::from_ext_rounded(r_ext, false)
}

/// Exact IEEE 754 `remquo` on `F80`.
pub fn remquo(x: F80, y: F80) -> (F80, i32) {
    if x.is_nan() {
        return (x.quiet_nan(), 0);
    }
    if y.is_nan() {
        return (y.quiet_nan(), 0);
    }
    if x.is_infinite() || y.is_zero() {
        return (F80::domain_nan(), 0);
    }
    if x.is_zero() || y.is_infinite() {
        return (x, 0);
    }
    let ex = x.to_ext();
    let ey = y.to_ext();
    let mx = ex.hi >> 64;
    let my = ey.hi >> 64;
    let mut rem = mx;
    let mut q_low: u32 = 0;

    if ex.exp >= ey.exp {
        let mut n = ex.exp - ey.exp;
        if n == 0 {
            let q = rem / my;
            rem %= my;
            q_low = (q as u32) & 7;
        } else {
            while n > 0 {
                let step = n.min(63);
                let num = rem << step;
                let q = num / my;
                rem = num % my;
                q_low = if step >= 3 {
                    (q as u32) & 7
                } else {
                    ((q_low << step).wrapping_add(q as u32)) & 7
                };
                n -= step;
            }
        }
    }

    let mut out_sign = ex.sign;
    let mut final_e = ey.exp;
    if ex.exp < ey.exp {
        if ey.exp - ex.exp == 1 && mx > my {
            rem = (my << 1) - mx;
            final_e = ex.exp;
            q_low = 1;
            out_sign = !out_sign;
        } else {
            return (x, 0);
        }
    } else {
        let two_rem = rem << 1;
        if two_rem > my || (two_rem == my && (q_low & 1) != 0) {
            rem = my - rem;
            q_low = q_low.wrapping_add(1) & 7;
            out_sign = !out_sign;
        }
    }

    let q_signed = if ex.sign ^ ey.sign {
        -(q_low as i32)
    } else {
        q_low as i32
    };
    if rem == 0 {
        return (if out_sign { F80::NEG_ZERO } else { F80::ZERO }, q_signed);
    }
    let r_ext = ExtFloat::from_u128_scaled(out_sign, rem, final_e + 64);
    (F80::from_ext_rounded(r_ext, false), q_signed)
}

/// Exact IEEE 754 `remainder` on `F80`.
#[inline]
pub fn remainder(x: F80, y: F80) -> F80 {
    remquo(x, y).0
}

// ---- Exact sqrt, fma, cbrt, hypot ----

/// Correctly rounded `F80` square root.
pub fn sqrt(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    if x.is_sign_negative() {
        return F80::domain_nan();
    }
    if x.is_infinite() {
        return F80::INFINITY;
    }
    // Exact integer square root producing 64-bit significand + exact remainder!
    let e = x.to_ext();
    let mut m = e.hi >> 64; // [2^63, 2^64)
    let mut exp = e.exp;
    if (exp & 1) != 0 {
        m <<= 1;
        exp -= 1;
    }
    // n = m * 2^65 in [2^128, 2^130) — wait: compute 65-bit root directly via u128 on m * 2^63,
    // or use ExtFloat::sqrt (192-bit) and check exact square!
    // Even cleaner: ExtFloat::sqrt gives 191 bits; for a 64-bit input, a square root is exact
    // iff its top 64 bits squared equal `m * 2^63` (exact u128 check!).
    let r = e.sqrt();
    let q64 = (r.hi >> 64) as u64;
    let q_sq = (q64 as u128) * (q64 as u128);
    // Exact value of m in Q126: m << 63 (if even exp, m in [2^63, 2^64) -> m << 63 in [2^126, 2^127))
    // or m << 63 (if odd exp, m in [2^64, 2^65) -> m << 63 in [2^127, 2^128))!
    // Wait: if q64 has bit 63 set, q64^2 in [2^126, 2^128)!
    let target = m << 63;
    if q_sq == target {
        return F80::from_bits(q64, ((exp >> 1) + 16383) as u16);
    }
    // Non-square: 192-bit r has >127 guard bits over 64-bit F80 (and no midpoint of a 64-bit float
    // can be a rational square root of a 64-bit float within 2^-129 -> guaranteed exact single rounding!).
    F80::from_ext_rounded(r, true)
}

/// Correctly rounded `F80` fused multiply-add `a * b + c`.
pub fn fma(a: F80, b: F80, c: F80) -> F80 {
    if a.is_nan() {
        return a.quiet_nan();
    }
    if b.is_nan() {
        return b.quiet_nan();
    }
    if c.is_nan() {
        return c.quiet_nan();
    }
    if a.is_infinite() || b.is_infinite() || c.is_infinite() {
        if a.is_finite() && b.is_finite() && c.is_infinite() {
            return c;
        }
        return (a * b) + c;
    }
    let neg_p = a.is_sign_negative() ^ b.is_sign_negative();
    if (a.is_zero() || b.is_zero()) && c.is_zero() {
        let neg = if neg_p == c.is_sign_negative() {
            neg_p
        } else {
            rounding_mode() == Rounding::Down
        };
        return if neg { F80::NEG_ZERO } else { F80::ZERO };
    }
    // 64-bit * 64-bit = 128-bit product is 100% EXACT in 192-bit ExtFloat!
    let p = a.to_ext().mul(b.to_ext());
    let s = p.add_exact_sticky(c.to_ext());
    if s.is_zero() {
        return if rounding_mode() == Rounding::Down {
            F80::NEG_ZERO
        } else {
            F80::ZERO
        };
    }
    F80::from_ext_rounded(s, false)
}

/// Cube root `x^(1/3)`.
pub fn cbrt(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let e = x.to_ext();
    let r = e.cbrt();
    // Check if rounded 64-bit value is an exact cube!
    let cand = F80::from_ext_rounded(r, false);
    let ce = cand.to_ext();
    if ce.mul(ce).mul(ce).cmp_val(e) == Ordering::Equal {
        return cand;
    }
    F80::from_ext_rounded(r, true)
}

/// Euclidean norm `sqrt(x^2 + y^2)` without spurious overflow/underflow.
pub fn hypot(x: F80, y: F80) -> F80 {
    if matches!(x.kind(), Kind80::SignalingNan | Kind80::Unsupported) {
        return x.quiet_nan();
    }
    if matches!(y.kind(), Kind80::SignalingNan | Kind80::Unsupported) {
        return y.quiet_nan();
    }
    if x.is_infinite() || y.is_infinite() {
        return F80::INFINITY;
    }
    if x.is_nan() {
        return x;
    }
    if y.is_nan() {
        return y;
    }
    if x.is_zero() {
        return y.abs();
    }
    if y.is_zero() {
        return x.abs();
    }
    let ax = x.to_ext().abs();
    let ay = y.to_ext().abs();
    let sum = ax.mul(ax).add_exact_sticky(ay.mul(ay));
    let r = sum.sqrt();
    // Check exact Pythagorean triple
    let cand_sig = (r.hi >> 64) as u64;
    let cand_ext = ExtFloat {
        sign: false,
        exp: r.exp,
        hi: (cand_sig as u128) << 64,
        lo: 0,
    };
    if cand_ext.mul(cand_ext).cmp_val(sum) == Ordering::Equal {
        return F80::from_ext_rounded(cand_ext, false);
    }
    F80::from_ext_rounded(r, true)
}

// ---- Elementary functions ----

/// Natural exponential `e^x`.
pub fn exp(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F80::ONE;
    }
    if x.is_infinite() {
        return if x.is_sign_negative() {
            F80::ZERO
        } else {
            F80::INFINITY
        };
    }
    let e = x.to_ext();
    let xf = e.to_f64_approx();
    if xf > 11357.0 {
        return F80::overflow(false);
    }
    if xf < -11405.0 {
        return F80::underflow(false);
    }
    if e.exp < -70 {
        let mut tiny = ExtFloat::ONE.add_exact_sticky(ExtFloat {
            sign: e.sign,
            exp: -180,
            hi: 1u128 << 127,
            lo: 0,
        });
        tiny.sign = false;
        return F80::from_ext_rounded(tiny, true);
    }
    F80::from_ext_rounded(elem::exp(e), true)
}

/// Base-2 exponential `2^x`.
pub fn exp2(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F80::ONE;
    }
    if x.is_infinite() {
        return if x.is_sign_negative() {
            F80::ZERO
        } else {
            F80::INFINITY
        };
    }
    let e = x.to_ext();
    let xf = e.to_f64_approx();
    if xf >= 16384.0 {
        return F80::overflow(false);
    }
    if xf < -16450.0 {
        return F80::underflow(false);
    }
    let r = elem::exp2(e);
    let exact = trunc(x) == x;
    F80::from_ext_rounded(r, !exact)
}

/// Base-10 exponential `10^x`.
pub fn exp10(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F80::ONE;
    }
    if x.is_infinite() {
        return if x.is_sign_negative() {
            F80::ZERO
        } else {
            F80::INFINITY
        };
    }
    let e = x.to_ext();
    let xf = e.to_f64_approx();
    if xf > 4933.0 {
        return F80::overflow(false);
    }
    if xf < -4955.0 {
        return F80::underflow(false);
    }
    // Exact integer powers 10^0 ..= 10^27 fit exactly in 64 bits (5^27 < 2^64).
    if trunc(x) == x && (0.0..=27.0).contains(&xf) {
        let mut p = ExtFloat::ONE;
        let ten = ExtFloat::from_u64(10);
        for _ in 0..(xf as u32) {
            p = p.mul(ten);
        }
        return F80::from_ext_rounded(p, false);
    }
    F80::from_ext_rounded(elem::exp10(e), true)
}

/// `e^x - 1`.
pub fn expm1(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    if x.is_infinite() {
        return if x.is_sign_negative() {
            F80::NEG_ONE
        } else {
            F80::INFINITY
        };
    }
    let e = x.to_ext();
    let xf = e.to_f64_approx();
    if xf > 11357.0 {
        return F80::overflow(false);
    }
    if xf < -70.0 {
        // -1 + tiny positive
        let v = ExtFloat::ONE.neg().add_exact_sticky(ExtFloat {
            sign: false,
            exp: -180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F80::from_ext_rounded(v, true);
    }
    if e.exp < -70 {
        // expm1(x) = x + x^2/2 > x
        let v = e.add_exact_sticky(ExtFloat {
            sign: false,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F80::from_ext_rounded(v, true);
    }
    F80::from_ext_rounded(elem::expm1(e), true)
}

/// Natural logarithm `ln(x)`.
pub fn ln(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F80::div_by_zero(true);
    }
    if x.is_sign_negative() {
        return F80::domain_nan();
    }
    if x.is_infinite() {
        return F80::INFINITY;
    }
    if x == F80::ONE {
        return F80::ZERO;
    }
    F80::from_ext_rounded(elem::ln(x.to_ext()), true)
}

/// Base-2 logarithm `log2(x)`.
pub fn log2(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F80::div_by_zero(true);
    }
    if x.is_sign_negative() {
        return F80::domain_nan();
    }
    if x.is_infinite() {
        return F80::INFINITY;
    }
    let e = x.to_ext();
    let exact = e.hi == (1u128 << 127) && e.lo == 0;
    F80::from_ext_rounded(elem::log2(e), !exact)
}

/// Base-10 logarithm `log10(x)`.
pub fn log10(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F80::div_by_zero(true);
    }
    if x.is_sign_negative() {
        return F80::domain_nan();
    }
    if x.is_infinite() {
        return F80::INFINITY;
    }
    if x == F80::ONE {
        return F80::ZERO;
    }
    F80::from_ext_rounded(elem::log10(x.to_ext()), true)
}

/// `ln(1 + x)`.
pub fn log1p(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    if x == F80::NEG_ONE {
        return F80::div_by_zero(true);
    }
    if x < F80::NEG_ONE {
        return F80::domain_nan();
    }
    if x.is_infinite() {
        return F80::INFINITY;
    }
    let e = x.to_ext();
    if e.exp < -70 {
        let v = e.add_exact_sticky(ExtFloat {
            sign: true,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F80::from_ext_rounded(v, true);
    }
    F80::from_ext_rounded(elem::log1p(e), true)
}

/// Sine `sin(x)`.
pub fn sin(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_infinite() {
        return F80::domain_nan();
    }
    if x.is_zero() {
        return x;
    }
    let e = x.to_ext();
    if e.exp < -35 {
        // sin(x) = x - x^3/6 (strictly inward)
        let v = e.add_exact_sticky(ExtFloat {
            sign: !e.sign,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F80::from_ext_rounded(v, true);
    }
    F80::from_ext_rounded(elem::sincos(e).0, true)
}

/// Cosine `cos(x)`.
pub fn cos(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_infinite() {
        return F80::domain_nan();
    }
    if x.is_zero() {
        return F80::ONE;
    }
    let e = x.to_ext();
    if e.exp < -35 {
        let v = ExtFloat::ONE.add_exact_sticky(ExtFloat {
            sign: true,
            exp: -180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F80::from_ext_rounded(v, true);
    }
    F80::from_ext_rounded(elem::sincos(e).1, true)
}

/// Tangent `tan(x)`.
pub fn tan(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_infinite() {
        return F80::domain_nan();
    }
    if x.is_zero() {
        return x;
    }
    let e = x.to_ext();
    if e.exp < -35 {
        let v = e.add_exact_sticky(ExtFloat {
            sign: e.sign,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F80::from_ext_rounded(v, true);
    }
    F80::from_ext_rounded(elem::tan(e), true)
}

/// Simultaneous `(sin(x), cos(x))`.
pub fn sincos(x: F80) -> (F80, F80) {
    if x.is_nan() {
        let q = x.quiet_nan();
        return (q, q);
    }
    if x.is_infinite() {
        let q = F80::domain_nan();
        return (q, q);
    }
    if x.is_zero() {
        return (x, F80::ONE);
    }
    let e = x.to_ext();
    if e.exp < -35 {
        return (sin(x), cos(x));
    }
    let (s, c) = elem::sincos(e);
    (
        F80::from_ext_rounded(s, true),
        F80::from_ext_rounded(c, true),
    )
}

/// Arcsine `asin(x)`.
pub fn asin(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    let ax = x.abs();
    if ax > F80::ONE {
        return F80::domain_nan();
    }
    if ax == F80::ONE {
        let mut r = data::PI.ldexp(-1);
        r.sign = x.is_sign_negative();
        return F80::from_ext_rounded(r, true);
    }
    let e = x.to_ext();
    if e.exp < -35 {
        let v = e.add_exact_sticky(ExtFloat {
            sign: e.sign,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F80::from_ext_rounded(v, true);
    }
    F80::from_ext_rounded(elem::asin(e), true)
}

/// Arccosine `acos(x)`.
pub fn acos(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.abs() > F80::ONE {
        return F80::domain_nan();
    }
    if x == F80::ONE {
        return F80::ZERO;
    }
    if x == F80::NEG_ONE {
        return F80::from_ext_rounded(data::PI, true);
    }
    F80::from_ext_rounded(elem::acos(x.to_ext()), true)
}

/// Arctangent `atan(x)`.
pub fn atan(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    if x.is_infinite() {
        let mut r = data::PI.ldexp(-1);
        r.sign = x.is_sign_negative();
        return F80::from_ext_rounded(r, true);
    }
    let e = x.to_ext();
    if e.exp < -35 {
        let v = e.add_exact_sticky(ExtFloat {
            sign: !e.sign,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F80::from_ext_rounded(v, true);
    }
    F80::from_ext_rounded(elem::atan(e), true)
}

/// Four-quadrant arctangent `atan2(y, x)`.
pub fn atan2(y: F80, x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if y.is_nan() {
        return y.quiet_nan();
    }
    let neg_y = y.is_sign_negative();
    let neg_x = x.is_sign_negative();
    if y.is_zero() {
        return if neg_x {
            let mut r = data::PI;
            r.sign = neg_y;
            F80::from_ext_rounded(r, true)
        } else {
            y
        };
    }
    if x.is_zero() {
        let mut r = data::PI.ldexp(-1);
        r.sign = neg_y;
        return F80::from_ext_rounded(r, true);
    }
    if x.is_infinite() {
        if y.is_infinite() {
            let mut r = if neg_x {
                data::PI.mul_u64(3).ldexp(-2)
            } else {
                data::PI.ldexp(-2)
            };
            r.sign = neg_y;
            return F80::from_ext_rounded(r, true);
        }
        return if neg_x {
            let mut r = data::PI;
            r.sign = neg_y;
            F80::from_ext_rounded(r, true)
        } else {
            copysign(F80::ZERO, y)
        };
    }
    if y.is_infinite() {
        let mut r = data::PI.ldexp(-1);
        r.sign = neg_y;
        return F80::from_ext_rounded(r, true);
    }
    F80::from_ext_rounded(elem::atan2(y.to_ext(), x.to_ext()), true)
}

/// Hyperbolic sine `sinh(x)`.
pub fn sinh(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let e = x.to_ext();
    if e.abs().to_f64_approx() > 11358.0 {
        return F80::overflow(e.sign);
    }
    if e.exp < -35 {
        let v = e.add_exact_sticky(ExtFloat {
            sign: e.sign,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F80::from_ext_rounded(v, true);
    }
    F80::from_ext_rounded(elem::sinh(e), true)
}

/// Hyperbolic cosine `cosh(x)`.
pub fn cosh(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F80::ONE;
    }
    if x.is_infinite() {
        return F80::INFINITY;
    }
    let e = x.to_ext();
    if e.abs().to_f64_approx() > 11358.0 {
        return F80::overflow(false);
    }
    if e.exp < -35 {
        let v = ExtFloat::ONE.add_exact_sticky(ExtFloat {
            sign: false,
            exp: -180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F80::from_ext_rounded(v, true);
    }
    F80::from_ext_rounded(elem::cosh(e), true)
}

/// Hyperbolic tangent `tanh(x)`.
pub fn tanh(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    if x.is_infinite() {
        return copysign(F80::ONE, x);
    }
    let e = x.to_ext();
    if e.exp < -35 {
        let v = e.add_exact_sticky(ExtFloat {
            sign: !e.sign,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F80::from_ext_rounded(v, true);
    }
    F80::from_ext_rounded(elem::tanh(e), true)
}

/// Inverse hyperbolic sine `asinh(x)`.
pub fn asinh(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let e = x.to_ext();
    if e.exp < -35 {
        let v = e.add_exact_sticky(ExtFloat {
            sign: !e.sign,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F80::from_ext_rounded(v, true);
    }
    F80::from_ext_rounded(elem::asinh(e), true)
}

/// Inverse hyperbolic cosine `acosh(x)`.
pub fn acosh(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x < F80::ONE {
        return F80::domain_nan();
    }
    if x == F80::ONE {
        return F80::ZERO;
    }
    if x.is_infinite() {
        return F80::INFINITY;
    }
    F80::from_ext_rounded(elem::acosh(x.to_ext()), true)
}

/// Inverse hyperbolic tangent `atanh(x)`.
pub fn atanh(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    let ax = x.abs();
    if ax == F80::ONE {
        return F80::div_by_zero(x.is_sign_negative());
    }
    if ax > F80::ONE {
        return F80::domain_nan();
    }
    let e = x.to_ext();
    if e.exp < -35 {
        let v = e.add_exact_sticky(ExtFloat {
            sign: e.sign,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F80::from_ext_rounded(v, true);
    }
    F80::from_ext_rounded(elem::atanh(e), true)
}

/// Check if finite `y` is an integer, returning `(is_int, is_odd_int)`.
fn classify_int_f80(y: F80) -> (bool, bool) {
    if y.is_zero() {
        return (true, false);
    }
    let e = y.to_ext();
    if e.exp < 0 {
        return (false, false);
    }
    if e.exp >= 64 {
        return (true, false);
    }
    let m = (e.hi >> 64) as u64;
    let frac_bits = 63 - (e.exp as u32);
    if frac_bits > 0 && (m & ((1u64 << frac_bits) - 1)) != 0 {
        return (false, false);
    }
    let odd = ((m >> frac_bits) & 1) != 0;
    (true, odd)
}

/// Power function `x^y`.
pub fn pow(x: F80, y: F80) -> F80 {
    if matches!(x.kind(), Kind80::SignalingNan | Kind80::Unsupported) {
        return x.quiet_nan();
    }
    if matches!(y.kind(), Kind80::SignalingNan | Kind80::Unsupported) {
        return y.quiet_nan();
    }
    if y.is_zero() || x == F80::ONE {
        return F80::ONE;
    }
    if x.is_nan() {
        return x;
    }
    if y.is_nan() {
        return y;
    }
    if y == F80::ONE {
        return x;
    }
    if y.is_infinite() {
        let ax = x.abs();
        if ax == F80::ONE {
            return F80::ONE;
        }
        let gt_one = ax > F80::ONE;
        return if gt_one ^ y.is_sign_negative() {
            F80::INFINITY
        } else {
            F80::ZERO
        };
    }
    let (y_is_int, y_is_odd) = classify_int_f80(y);
    if x.is_zero() {
        let neg_out = x.is_sign_negative() && y_is_odd;
        return if y.is_sign_negative() {
            F80::div_by_zero(neg_out)
        } else if neg_out {
            F80::NEG_ZERO
        } else {
            F80::ZERO
        };
    }
    if x.is_infinite() {
        let neg_out = x.is_sign_negative() && y_is_odd;
        return if y.is_sign_negative() {
            if neg_out { F80::NEG_ZERO } else { F80::ZERO }
        } else if neg_out {
            F80::NEG_INFINITY
        } else {
            F80::INFINITY
        };
    }
    let neg_out = if x.is_sign_negative() {
        if !y_is_int {
            return F80::domain_nan();
        }
        y_is_odd
    } else {
        false
    };
    let ax = x.abs().to_ext();
    let ye = y.to_ext();
    // Exact power of 2 base with integer exponent!
    if ax.hi == (1u128 << 127) && ax.lo == 0 && y_is_int && ye.exp < 30 {
        let yi = ye.trunc_to_i64();
        let total_exp = (ax.exp as i64).saturating_mul(yi);
        if total_exp > 16383 {
            return F80::overflow(neg_out);
        }
        if total_exp < -16500 {
            return F80::underflow(neg_out);
        }
        let mut r = ExtFloat::ONE.ldexp(total_exp as i32);
        r.sign = neg_out;
        return F80::from_ext_rounded(r, false);
    }
    let ln_ax = elem::ln(ax);
    let prod = ye.mul(ln_ax);
    let pf = prod.to_f64_approx();
    if pf > 11360.0 {
        return F80::overflow(neg_out);
    }
    if pf < -11410.0 {
        return F80::underflow(neg_out);
    }
    let mut r = elem::exp(prod);
    r.sign = neg_out;
    F80::from_ext_rounded(r, false)
}

// ---- Special functions & Bessel ----

/// Error function `erf(x)`.
pub fn erf(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    if x.is_infinite() {
        return copysign(F80::ONE, x);
    }
    let e = x.to_ext();
    if e.abs().to_f64_approx() > 7.5 {
        let mut v = ExtFloat::ONE.add_exact_sticky(ExtFloat {
            sign: true,
            exp: -180,
            hi: 1u128 << 127,
            lo: 0,
        });
        v.sign = e.sign;
        return F80::from_ext_rounded(v, true);
    }
    F80::from_ext_rounded(special::erf(e), true)
}

/// Complementary error function `erfc(x)`.
pub fn erfc(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F80::ONE;
    }
    if x.is_infinite() {
        return if x.is_sign_negative() {
            F80::TWO
        } else {
            F80::ZERO
        };
    }
    let e = x.to_ext();
    let xf = e.to_f64_approx();
    if xf > 107.0 {
        return F80::underflow(false);
    }
    if xf < -8.0 {
        let v = ExtFloat::TWO.add_exact_sticky(ExtFloat {
            sign: true,
            exp: -180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F80::from_ext_rounded(v, true);
    }
    F80::from_ext_rounded(special::erfc(e), true)
}

/// Natural logarithm of `|Gamma(x)|` and sign of `Gamma(x)`.
pub fn lgamma_r(x: F80) -> (F80, i32) {
    if x.is_nan() {
        return (x.quiet_nan(), 1);
    }
    if x.is_infinite() {
        return (F80::INFINITY, 1);
    }
    if x.is_zero() {
        return (
            F80::div_by_zero(false),
            if x.is_sign_negative() { -1 } else { 1 },
        );
    }
    if x == F80::ONE || x == F80::TWO {
        return (F80::ZERO, 1);
    }
    if x.is_sign_negative() && floor(x) == x {
        return (F80::div_by_zero(false), 1);
    }
    let (v, s) = special::lgamma_r(x.to_ext());
    (F80::from_ext_rounded(v, true), s)
}

/// Natural logarithm of `|Gamma(x)|`.
#[inline]
pub fn lgamma(x: F80) -> F80 {
    lgamma_r(x).0
}

/// Gamma function `Gamma(x)`.
pub fn tgamma(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F80::div_by_zero(x.is_sign_negative());
    }
    if x.is_infinite() {
        return if x.is_sign_negative() {
            F80::domain_nan()
        } else {
            F80::INFINITY
        };
    }
    let e = x.to_ext();
    let xf = e.to_f64_approx();
    if x.is_sign_negative() {
        let fx = floor(x);
        if fx == x {
            return F80::domain_nan();
        }
        if xf < -1765.0 {
            let odd = (fx.to_ext().trunc_to_i64() & 1) != 0;
            return F80::underflow(odd);
        }
    } else if xf > 1756.0 {
        return F80::overflow(false);
    }
    // Exact integer factorials 1! ..= 20! fit exactly in 64 bits.
    if !x.is_sign_negative() && trunc(x) == x && (1.0..=21.0).contains(&xf) {
        let n = xf as u64;
        let mut f = 1u64;
        for k in 2..n {
            f *= k;
        }
        return F80::from_u64(f);
    }
    F80::from_ext_rounded(special::tgamma(e), true)
}

/// Bessel function `J_0(x)`.
pub fn j0(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_infinite() {
        return F80::ZERO;
    }
    if x.is_zero() {
        return F80::ONE;
    }
    let e = x.to_ext();
    if e.exp < -35 {
        let v = ExtFloat::ONE.add_exact_sticky(ExtFloat {
            sign: true,
            exp: -180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F80::from_ext_rounded(v, true);
    }
    F80::from_ext_rounded(special::j0(e), true)
}

/// Bessel function `J_1(x)`.
pub fn j1(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_infinite() {
        return F80::ZERO;
    }
    if x.is_zero() {
        return x;
    }
    let e = x.to_ext();
    if e.exp < -35 {
        let half = e.ldexp(-1);
        let v = half.add_exact_sticky(ExtFloat {
            sign: !e.sign,
            exp: half.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F80::from_ext_rounded(v, true);
    }
    F80::from_ext_rounded(special::j1(e), true)
}

/// Bessel function `Y_0(x)`.
pub fn y0(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F80::div_by_zero(true);
    }
    if x.is_sign_negative() {
        return F80::domain_nan();
    }
    if x.is_infinite() {
        return F80::ZERO;
    }
    F80::from_ext_rounded(special::y0(x.to_ext()), true)
}

/// Bessel function `Y_1(x)`.
pub fn y1(x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F80::div_by_zero(true);
    }
    if x.is_sign_negative() {
        return F80::domain_nan();
    }
    if x.is_infinite() {
        return F80::ZERO;
    }
    F80::from_ext_rounded(special::y1(x.to_ext()), true)
}

/// Bessel function `J_n(x)`.
pub fn jn(n: i32, x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if n == 0 {
        return j0(x);
    }
    let n_abs = n.unsigned_abs();
    let sign_out = ((n < 0) ^ x.is_sign_negative()) && (n_abs & 1 != 0);
    if n_abs == 1 {
        return j1(if sign_out { -x.abs() } else { x.abs() });
    }
    if x.is_infinite() {
        return F80::ZERO;
    }
    if x.is_zero() {
        return if sign_out { F80::NEG_ZERO } else { F80::ZERO };
    }
    F80::from_ext_rounded(special::jn(n, x.to_ext()), true)
}

/// Bessel function `Y_n(x)`.
pub fn yn(n: i32, x: F80) -> F80 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        let pos_inf = n < 0 && (n.unsigned_abs() & 1 != 0);
        return F80::div_by_zero(!pos_inf);
    }
    if x.is_sign_negative() {
        return F80::domain_nan();
    }
    if x.is_infinite() {
        return F80::ZERO;
    }
    if n == 0 {
        return y0(x);
    }
    F80::from_ext_rounded(special::yn(n, x.to_ext()), true)
}
