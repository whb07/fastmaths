//! Complete IEEE 754 `binary128` (`F128`) math routine family matching
//! glibc `*l` (`aarch64-unknown-linux-gnu`) semantics, rounding modes, and IEEE flags.

use super::super::arch::{Rounding, rounding_mode};
use super::super::ext::{ExtFloat, data, elem, special};
use super::super::utils::{raise_inexact, raise_invalid, raise_underflow};
use super::{EXP_MASK, F128, FRAC_MASK, SIGN_BIT, mul_128x128};
use core::cmp::Ordering;

/// Classification constants matching `fastmaths`.
pub use super::super::{
    FP_ILOGB0, FP_ILOGBNAN, FP_INFINITE, FP_NAN, FP_NORMAL, FP_SUBNORMAL, FP_ZERO,
};

// ---- Classification & manipulation ----

/// Classify `x` into `FP_NAN`, `FP_INFINITE`, `FP_ZERO`, `FP_SUBNORMAL`, or `FP_NORMAL`.
#[inline]
pub fn fpclassify(x: F128) -> i32 {
    let u = x.to_bits();
    let exp = u & EXP_MASK;
    let frac = u & FRAC_MASK;
    if exp == EXP_MASK {
        if frac == 0 { FP_INFINITE } else { FP_NAN }
    } else if exp == 0 {
        if frac == 0 { FP_ZERO } else { FP_SUBNORMAL }
    } else {
        FP_NORMAL
    }
}

/// Whether `x` is finite.
#[inline]
pub fn isfinite(x: F128) -> bool {
    x.is_finite()
}

/// Whether `x` is `±∞`.
#[inline]
pub fn isinf(x: F128) -> bool {
    x.is_infinite()
}

/// Whether `x` is NaN.
#[inline]
pub fn isnan(x: F128) -> bool {
    x.is_nan()
}

/// Whether `x` has its sign bit set.
#[inline]
pub fn signbit(x: F128) -> bool {
    x.is_sign_negative()
}

/// Magnitude of `x` with the sign bit of `y`.
#[inline]
pub fn copysign(x: F128, y: F128) -> F128 {
    F128::from_bits((x.to_bits() & !SIGN_BIT) | (y.to_bits() & SIGN_BIT))
}

/// Absolute value of `x`.
#[inline]
pub fn fabs(x: F128) -> F128 {
    x.abs()
}

/// Positive difference `max(x - y, 0.0)`.
#[inline]
pub fn fdim(x: F128, y: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if y.is_nan() {
        return y.quiet_nan();
    }
    if x <= y { F128::ZERO } else { x - y }
}

/// Maximum of `x` and `y` (`+0.0 > -0.0`, NaN returns other operand).
#[inline]
pub fn fmax(x: F128, y: F128) -> F128 {
    if x.is_snan() {
        return x.quiet_nan();
    }
    if y.is_snan() {
        return y.quiet_nan();
    }
    if x.is_nan() {
        return if y.is_nan() { x } else { y };
    }
    if y.is_nan() {
        return x;
    }
    if x.is_zero() && y.is_zero() {
        return F128::from_bits(x.to_bits() & y.to_bits());
    }
    if x > y { x } else { y }
}

/// Minimum of `x` and `y` (`-0.0 < +0.0`, NaN returns other operand).
#[inline]
pub fn fmin(x: F128, y: F128) -> F128 {
    if x.is_snan() {
        return x.quiet_nan();
    }
    if y.is_snan() {
        return y.quiet_nan();
    }
    if x.is_nan() {
        return if y.is_nan() { x } else { y };
    }
    if y.is_nan() {
        return x;
    }
    if x.is_zero() && y.is_zero() {
        return F128::from_bits(x.to_bits() | y.to_bits());
    }
    if x < y { x } else { y }
}

/// Next representable `F128` after `x` toward `y`.
pub fn nextafter(x: F128, y: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if y.is_nan() {
        return y.quiet_nan();
    }
    if x == y {
        return y;
    }
    let ux = x.to_bits();
    let ax = ux & !SIGN_BIT;
    if ax == 0 {
        raise_underflow();
        return F128::from_bits((y.to_bits() & SIGN_BIT) | 1);
    }
    let step_up = (!x.is_sign_negative() && y > x) || (x.is_sign_negative() && y < x);
    let next_u = if step_up { ux + 1 } else { ux - 1 };
    let next_ax = next_u & !SIGN_BIT;
    if next_ax == EXP_MASK {
        let _ = F128::overflow(x.is_sign_negative());
        return F128::from_bits(next_u);
    }
    if next_ax < (1u128 << 112) {
        raise_underflow();
    }
    F128::from_bits(next_u)
}

// ---- Scaling & decomposition ----

/// Split `x` into normalized `(mantissa in [0.5, 1.0), exponent)`.
pub fn frexp(x: F128) -> (F128, i32) {
    if x.is_nan() {
        return (x.quiet_nan(), 0);
    }
    if x.is_zero() || x.is_infinite() {
        return (x, 0);
    }
    let e = x.to_ext();
    let sign = if e.sign { SIGN_BIT } else { 0 };
    let frac = (e.hi >> 15) & FRAC_MASK;
    (
        F128::from_bits(sign | (0x3ffe_u128 << 112) | frac),
        e.exp + 1,
    )
}

/// Scale `x` by `2^n` with exact IEEE 754 rounding and flags.
pub fn scalbn(x: F128, n: i32) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() || n == 0 {
        return x;
    }
    let mut e = x.to_ext();
    let new_exp = (e.exp as i64) + (n as i64);
    if new_exp > 16383 {
        return F128::overflow(e.sign);
    }
    if new_exp < -16550 {
        return F128::underflow(e.sign);
    }
    e.exp = new_exp as i32;
    F128::from_ext_rounded(e, false)
}

/// Alias for [`scalbn`].
#[inline]
pub fn ldexp(x: F128, n: i32) -> F128 {
    scalbn(x, n)
}

/// Scale `x` by `2^n` (`i64` exponent).
#[inline]
pub fn scalbln(x: F128, n: i64) -> F128 {
    scalbn(x, n.clamp(i32::MIN as i64, i32::MAX as i64) as i32)
}

/// Unbiased base-2 exponent of `x` as `F128`.
pub fn logb(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F128::div_by_zero(true);
    }
    if x.is_infinite() {
        return F128::INFINITY;
    }
    F128::from_i64(x.to_ext().exp as i64)
}

/// Unbiased base-2 exponent of `x` as `i32`.
pub fn ilogb(x: F128) -> i32 {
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
pub fn modf(x: F128) -> (F128, F128) {
    if x.is_nan() {
        let q = x.quiet_nan();
        return (q, q);
    }
    if x.is_infinite() {
        return (copysign(F128::ZERO, x), x);
    }
    let i = trunc(x);
    let f = x - i;
    (copysign(f, x), i)
}

// ---- Rounding ----

/// Truncate `x` toward zero to an integer (exact, no `INEXACT`).
pub fn trunc(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let e = x.to_ext();
    if e.exp < 0 {
        return copysign(F128::ZERO, x);
    }
    if e.exp >= 112 {
        return x;
    }
    let frac_bits = 112 - (e.exp as u32);
    let mask = (1u128 << frac_bits) - 1;
    let u = x.to_bits();
    if (u & mask) == 0 {
        return x;
    }
    F128::from_bits(u & !mask)
}

/// Largest integer not greater than `x` (exact, no `INEXACT`).
pub fn floor(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let t = trunc(x);
    if x.is_sign_negative() && t != x {
        t - F128::ONE
    } else {
        t
    }
}

/// Smallest integer not less than `x` (exact, no `INEXACT`).
pub fn ceil(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let t = trunc(x);
    if !x.is_sign_negative() && t != x {
        t + F128::ONE
    } else {
        t
    }
}

/// Nearest integer to `x`, ties away from zero (no `INEXACT`).
pub fn round(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let e = x.to_ext();
    if e.exp < 0 {
        return if e.exp == -1 {
            copysign(F128::ONE, x)
        } else {
            copysign(F128::ZERO, x)
        };
    }
    if e.exp >= 112 {
        return x;
    }
    let frac_bits = 112 - (e.exp as u32);
    let half = 1u128 << (frac_bits - 1);
    let mask = (half << 1) - 1;
    let u = x.to_bits();
    if (u & mask) == 0 {
        return x;
    }
    F128::from_bits(u.wrapping_add(half) & !mask)
}

fn round_even(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let e = x.to_ext();
    if e.exp >= 112 {
        return x;
    }
    if e.exp < 0 {
        return if e.exp == -1 && (x.to_bits() & FRAC_MASK) != 0 {
            copysign(F128::ONE, x)
        } else {
            copysign(F128::ZERO, x)
        };
    }
    let frac_bits = 112 - (e.exp as u32);
    let half = 1u128 << (frac_bits - 1);
    let mask = (half << 1) - 1;
    let u = x.to_bits();
    let frac = u & mask;
    if frac == 0 {
        return x;
    }
    let lsb = 1u128 << frac_bits;
    let mut base = u & !mask;
    if frac > half || (frac == half && (base & lsb) != 0) {
        base = base.wrapping_add(lsb);
    }
    F128::from_bits(base)
}

/// Round `x` to an integer in the active rounding mode without raising `INEXACT`.
#[inline]
pub fn nearbyint(x: F128) -> F128 {
    match rounding_mode() {
        Rounding::Nearest => round_even(x),
        Rounding::Down => floor(x),
        Rounding::Up => ceil(x),
        Rounding::TowardZero => trunc(x),
    }
}

/// Round `x` to an integer in the active rounding mode, raising `INEXACT` if changed.
#[inline]
pub fn rint(x: F128) -> F128 {
    let r = nearbyint(x);
    if x.is_finite() && r != x {
        raise_inexact();
    }
    r
}

fn exact_int_to_i64(r: F128) -> Option<i64> {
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
pub fn lrint(x: F128) -> i64 {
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
pub fn llrint(x: F128) -> i64 {
    lrint(x)
}

/// Round `x` to nearest `i64` (ties away from zero, no `INEXACT`).
pub fn lround(x: F128) -> i64 {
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
pub fn llround(x: F128) -> i64 {
    lround(x)
}

// ---- Remainders ----

/// Exact IEEE 754 `fmod` on `F128`.
pub fn fmod(x: F128, y: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if y.is_nan() {
        return y.quiet_nan();
    }
    if x.is_infinite() || y.is_zero() {
        return F128::domain_nan();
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
        return copysign(F128::ZERO, x);
    }
    let mut rem = ex.hi >> 15; // 113-bit integer, bit 112 set
    let div = ey.hi >> 15;
    let mut n = ex.exp - ey.exp;
    while n > 0 {
        let step = n.min(14); // 113 + 14 = 127 < 128 bits, no overflow!
        rem = (rem << step) % div;
        n -= step;
    }
    rem %= div;
    if rem == 0 {
        return copysign(F128::ZERO, x);
    }
    let r_ext = ExtFloat::from_u128_scaled(ex.sign, rem, ey.exp + 15);
    F128::from_ext_rounded(r_ext, false)
}

/// Exact IEEE 754 `remquo` on `F128`.
pub fn remquo(x: F128, y: F128) -> (F128, i32) {
    if x.is_nan() {
        return (x.quiet_nan(), 0);
    }
    if y.is_nan() {
        return (y.quiet_nan(), 0);
    }
    if x.is_infinite() || y.is_zero() {
        return (F128::domain_nan(), 0);
    }
    if x.is_zero() || y.is_infinite() {
        return (x, 0);
    }
    let ex = x.to_ext();
    let ey = y.to_ext();
    let mx = ex.hi >> 15;
    let my = ey.hi >> 15;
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
                let step = n.min(14);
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
        return (if out_sign { F128::NEG_ZERO } else { F128::ZERO }, q_signed);
    }
    let r_ext = ExtFloat::from_u128_scaled(out_sign, rem, final_e + 15);
    (F128::from_ext_rounded(r_ext, false), q_signed)
}

/// Exact IEEE 754 `remainder` on `F128`.
#[inline]
pub fn remainder(x: F128, y: F128) -> F128 {
    remquo(x, y).0
}

// ---- Exact sqrt, fma, cbrt, hypot ----

/// Correctly rounded `F128` square root.
pub fn sqrt(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    if x.is_sign_negative() {
        return F128::domain_nan();
    }
    if x.is_infinite() {
        return F128::INFINITY;
    }
    let e = x.to_ext();
    let r = e.sqrt();
    // Exact square check using 128x128 -> 256-bit product!
    let q113 = r.hi >> 15; // 113-bit significand
    let (sq_hi, sq_lo) = mul_128x128(q113, q113);
    // Exact target: m * 2^112 (even exp) or m * 2^113 (odd exp).
    let odd = (e.exp & 1) != 0;
    let m113 = e.hi >> 15;
    let shift = if odd { 113 } else { 112 };
    let tgt_lo = m113 << shift;
    let tgt_hi = m113 >> (128 - shift);
    if sq_hi == tgt_hi && sq_lo == tgt_lo {
        let out_exp = (e.exp >> 1) + 16383;
        return F128::from_bits(((out_exp as u128) << 112) | (q113 & FRAC_MASK));
    }
    F128::from_ext_rounded(r, true)
}

/// Correctly rounded `F128` fused multiply-add `a * b + c`.
pub fn fma(a: F128, b: F128, c: F128) -> F128 {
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
        return if neg { F128::NEG_ZERO } else { F128::ZERO };
    }
    // Exact 113x113 -> 226-bit product!
    let ae = a.to_ext();
    let be = b.to_ext();
    let ce = c.to_ext();
    let (p_hi, p_lo) = mul_128x128(ae.hi >> 15, be.hi >> 15);
    let mut p_exp = ae.exp + be.exp;
    let bit225 = (p_hi >> 97) != 0;
    if bit225 {
        p_exp += 1;
    }
    let lsh = if bit225 { 30 } else { 31 };
    let n_hi = (p_hi << lsh) | (p_lo >> (128 - lsh));
    let n_lo = p_lo << lsh;
    let p_top = ExtFloat {
        sign: neg_p,
        exp: p_exp,
        hi: n_hi,
        lo: (n_lo >> 64) as u64,
    };
    let tail_u64 = n_lo as u64;
    let p_tail = if tail_u64 == 0 {
        ExtFloat::ZERO
    } else {
        let lz = tail_u64.leading_zeros();
        ExtFloat {
            sign: neg_p,
            exp: p_exp - 192 - (lz as i32),
            hi: ((tail_u64 << lz) as u128) << 64,
            lo: 0,
        }
    };
    // Add p_top + c with full 192-bit precision, then fold p_tail (exact even on massive cancellation!).
    let s1 = p_top.add_exact_sticky(ce);
    let s = if p_tail.is_zero() {
        s1
    } else {
        s1.add_exact_sticky(p_tail)
    };
    if s.is_zero() {
        return if rounding_mode() == Rounding::Down {
            F128::NEG_ZERO
        } else {
            F128::ZERO
        };
    }
    F128::from_ext_rounded(s, false)
}

/// Cube root `x^(1/3)`.
pub fn cbrt(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let e = x.to_ext();
    let r = e.cbrt();
    let cand = F128::from_ext_rounded(r, false);
    let ce = cand.to_ext();
    if ce.mul(ce).mul(ce).cmp_val(e) == Ordering::Equal {
        return cand;
    }
    F128::from_ext_rounded(r, true)
}

/// Euclidean norm `sqrt(x^2 + y^2)` without spurious overflow/underflow.
pub fn hypot(x: F128, y: F128) -> F128 {
    if x.is_snan() {
        return x.quiet_nan();
    }
    if y.is_snan() {
        return y.quiet_nan();
    }
    if x.is_infinite() || y.is_infinite() {
        return F128::INFINITY;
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
    F128::from_ext_rounded(sum.sqrt(), false)
}

// ---- Elementary functions ----

/// Natural exponential `e^x`.
pub fn exp(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F128::ONE;
    }
    if x.is_infinite() {
        return if x.is_sign_negative() {
            F128::ZERO
        } else {
            F128::INFINITY
        };
    }
    let e = x.to_ext();
    let xf = e.to_f64_approx();
    if xf > 11357.0 {
        return F128::overflow(false);
    }
    if xf < -11440.0 {
        return F128::underflow(false);
    }
    if e.exp < -120 {
        let mut tiny = ExtFloat::ONE.add_exact_sticky(ExtFloat {
            sign: e.sign,
            exp: -180,
            hi: 1u128 << 127,
            lo: 0,
        });
        tiny.sign = false;
        return F128::from_ext_rounded(tiny, true);
    }
    F128::from_ext_rounded(elem::exp(e), true)
}

/// Base-2 exponential `2^x`.
pub fn exp2(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F128::ONE;
    }
    if x.is_infinite() {
        return if x.is_sign_negative() {
            F128::ZERO
        } else {
            F128::INFINITY
        };
    }
    let e = x.to_ext();
    let xf = e.to_f64_approx();
    if xf >= 16384.0 {
        return F128::overflow(false);
    }
    if xf < -16500.0 {
        return F128::underflow(false);
    }
    let r = elem::exp2(e);
    let exact = trunc(x) == x;
    F128::from_ext_rounded(r, !exact)
}

/// Base-10 exponential `10^x`.
pub fn exp10(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F128::ONE;
    }
    if x.is_infinite() {
        return if x.is_sign_negative() {
            F128::ZERO
        } else {
            F128::INFINITY
        };
    }
    let e = x.to_ext();
    let xf = e.to_f64_approx();
    if xf > 4933.0 {
        return F128::overflow(false);
    }
    if xf < -4970.0 {
        return F128::underflow(false);
    }
    if trunc(x) == x && (0.0..=48.0).contains(&xf) {
        let mut p = ExtFloat::ONE;
        let ten = ExtFloat::from_u64(10);
        for _ in 0..(xf as u32) {
            p = p.mul(ten);
        }
        return F128::from_ext_rounded(p, false);
    }
    F128::from_ext_rounded(elem::exp10(e), true)
}

/// `e^x - 1`.
pub fn expm1(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    if x.is_infinite() {
        return if x.is_sign_negative() {
            F128::NEG_ONE
        } else {
            F128::INFINITY
        };
    }
    let e = x.to_ext();
    let xf = e.to_f64_approx();
    if xf > 11357.0 {
        return F128::overflow(false);
    }
    if xf < -120.0 {
        let v = ExtFloat::ONE.neg().add_exact_sticky(ExtFloat {
            sign: false,
            exp: -180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F128::from_ext_rounded(v, true);
    }
    if e.exp < -120 {
        let v = e.add_exact_sticky(ExtFloat {
            sign: false,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F128::from_ext_rounded(v, true);
    }
    F128::from_ext_rounded(elem::expm1(e), true)
}

/// Natural logarithm `ln(x)`.
pub fn ln(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F128::div_by_zero(true);
    }
    if x.is_sign_negative() {
        return F128::domain_nan();
    }
    if x.is_infinite() {
        return F128::INFINITY;
    }
    if x == F128::ONE {
        return F128::ZERO;
    }
    F128::from_ext_rounded(elem::ln(x.to_ext()), true)
}

/// Base-2 logarithm `log2(x)`.
pub fn log2(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F128::div_by_zero(true);
    }
    if x.is_sign_negative() {
        return F128::domain_nan();
    }
    if x.is_infinite() {
        return F128::INFINITY;
    }
    let e = x.to_ext();
    let exact = e.hi == (1u128 << 127) && e.lo == 0;
    F128::from_ext_rounded(elem::log2(e), !exact)
}

/// Base-10 logarithm `log10(x)`.
pub fn log10(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F128::div_by_zero(true);
    }
    if x.is_sign_negative() {
        return F128::domain_nan();
    }
    if x.is_infinite() {
        return F128::INFINITY;
    }
    if x == F128::ONE {
        return F128::ZERO;
    }
    F128::from_ext_rounded(elem::log10(x.to_ext()), true)
}

/// `ln(1 + x)`.
pub fn log1p(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    if x == F128::NEG_ONE {
        return F128::div_by_zero(true);
    }
    if x < F128::NEG_ONE {
        return F128::domain_nan();
    }
    if x.is_infinite() {
        return F128::INFINITY;
    }
    let e = x.to_ext();
    if e.exp < -120 {
        let v = e.add_exact_sticky(ExtFloat {
            sign: true,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F128::from_ext_rounded(v, true);
    }
    F128::from_ext_rounded(elem::log1p(e), true)
}

/// Sine `sin(x)`.
pub fn sin(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_infinite() {
        return F128::domain_nan();
    }
    if x.is_zero() {
        return x;
    }
    let e = x.to_ext();
    if e.exp < -60 {
        let v = e.add_exact_sticky(ExtFloat {
            sign: !e.sign,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F128::from_ext_rounded(v, true);
    }
    F128::from_ext_rounded(elem::sincos(e).0, true)
}

/// Cosine `cos(x)`.
pub fn cos(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_infinite() {
        return F128::domain_nan();
    }
    if x.is_zero() {
        return F128::ONE;
    }
    let e = x.to_ext();
    if e.exp < -60 {
        let v = ExtFloat::ONE.add_exact_sticky(ExtFloat {
            sign: true,
            exp: -180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F128::from_ext_rounded(v, true);
    }
    F128::from_ext_rounded(elem::sincos(e).1, true)
}

/// Tangent `tan(x)`.
pub fn tan(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_infinite() {
        return F128::domain_nan();
    }
    if x.is_zero() {
        return x;
    }
    let e = x.to_ext();
    if e.exp < -60 {
        let v = e.add_exact_sticky(ExtFloat {
            sign: e.sign,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F128::from_ext_rounded(v, true);
    }
    F128::from_ext_rounded(elem::tan(e), true)
}

/// Simultaneous `(sin(x), cos(x))`.
pub fn sincos(x: F128) -> (F128, F128) {
    if x.is_nan() {
        let q = x.quiet_nan();
        return (q, q);
    }
    if x.is_infinite() {
        let q = F128::domain_nan();
        return (q, q);
    }
    if x.is_zero() {
        return (x, F128::ONE);
    }
    let e = x.to_ext();
    if e.exp < -60 {
        return (sin(x), cos(x));
    }
    let (s, c) = elem::sincos(e);
    (
        F128::from_ext_rounded(s, true),
        F128::from_ext_rounded(c, true),
    )
}

/// Arcsine `asin(x)`.
pub fn asin(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    let ax = x.abs();
    if ax > F128::ONE {
        return F128::domain_nan();
    }
    if ax == F128::ONE {
        let mut r = data::PI.ldexp(-1);
        r.sign = x.is_sign_negative();
        return F128::from_ext_rounded(r, true);
    }
    let e = x.to_ext();
    if e.exp < -60 {
        let v = e.add_exact_sticky(ExtFloat {
            sign: e.sign,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F128::from_ext_rounded(v, true);
    }
    F128::from_ext_rounded(elem::asin(e), true)
}

/// Arccosine `acos(x)`.
pub fn acos(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.abs() > F128::ONE {
        return F128::domain_nan();
    }
    if x == F128::ONE {
        return F128::ZERO;
    }
    if x == F128::NEG_ONE {
        return F128::from_ext_rounded(data::PI, true);
    }
    F128::from_ext_rounded(elem::acos(x.to_ext()), true)
}

/// Arctangent `atan(x)`.
pub fn atan(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    if x.is_infinite() {
        let mut r = data::PI.ldexp(-1);
        r.sign = x.is_sign_negative();
        return F128::from_ext_rounded(r, true);
    }
    let e = x.to_ext();
    if e.exp < -60 {
        let v = e.add_exact_sticky(ExtFloat {
            sign: !e.sign,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F128::from_ext_rounded(v, true);
    }
    F128::from_ext_rounded(elem::atan(e), true)
}

/// Four-quadrant arctangent `atan2(y, x)`.
pub fn atan2(y: F128, x: F128) -> F128 {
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
            F128::from_ext_rounded(r, true)
        } else {
            y
        };
    }
    if x.is_zero() {
        let mut r = data::PI.ldexp(-1);
        r.sign = neg_y;
        return F128::from_ext_rounded(r, true);
    }
    if x.is_infinite() {
        if y.is_infinite() {
            let mut r = if neg_x {
                data::PI.mul_u64(3).ldexp(-2)
            } else {
                data::PI.ldexp(-2)
            };
            r.sign = neg_y;
            return F128::from_ext_rounded(r, true);
        }
        return if neg_x {
            let mut r = data::PI;
            r.sign = neg_y;
            F128::from_ext_rounded(r, true)
        } else {
            copysign(F128::ZERO, y)
        };
    }
    if y.is_infinite() {
        let mut r = data::PI.ldexp(-1);
        r.sign = neg_y;
        return F128::from_ext_rounded(r, true);
    }
    F128::from_ext_rounded(elem::atan2(y.to_ext(), x.to_ext()), true)
}

/// Hyperbolic sine `sinh(x)`.
pub fn sinh(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let e = x.to_ext();
    if e.abs().to_f64_approx() > 11358.0 {
        return F128::overflow(e.sign);
    }
    if e.exp < -60 {
        let v = e.add_exact_sticky(ExtFloat {
            sign: e.sign,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F128::from_ext_rounded(v, true);
    }
    F128::from_ext_rounded(elem::sinh(e), true)
}

/// Hyperbolic cosine `cosh(x)`.
pub fn cosh(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F128::ONE;
    }
    if x.is_infinite() {
        return F128::INFINITY;
    }
    let e = x.to_ext();
    if e.abs().to_f64_approx() > 11358.0 {
        return F128::overflow(false);
    }
    if e.exp < -60 {
        let v = ExtFloat::ONE.add_exact_sticky(ExtFloat {
            sign: false,
            exp: -180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F128::from_ext_rounded(v, true);
    }
    F128::from_ext_rounded(elem::cosh(e), true)
}

/// Hyperbolic tangent `tanh(x)`.
pub fn tanh(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    if x.is_infinite() {
        return copysign(F128::ONE, x);
    }
    let e = x.to_ext();
    if e.exp < -60 {
        let v = e.add_exact_sticky(ExtFloat {
            sign: !e.sign,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F128::from_ext_rounded(v, true);
    }
    F128::from_ext_rounded(elem::tanh(e), true)
}

/// Inverse hyperbolic sine `asinh(x)`.
pub fn asinh(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let e = x.to_ext();
    if e.exp < -60 {
        let v = e.add_exact_sticky(ExtFloat {
            sign: !e.sign,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F128::from_ext_rounded(v, true);
    }
    F128::from_ext_rounded(elem::asinh(e), true)
}

/// Inverse hyperbolic cosine `acosh(x)`.
pub fn acosh(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x < F128::ONE {
        return F128::domain_nan();
    }
    if x == F128::ONE {
        return F128::ZERO;
    }
    if x.is_infinite() {
        return F128::INFINITY;
    }
    F128::from_ext_rounded(elem::acosh(x.to_ext()), true)
}

/// Inverse hyperbolic tangent `atanh(x)`.
pub fn atanh(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    let ax = x.abs();
    if ax == F128::ONE {
        return F128::div_by_zero(x.is_sign_negative());
    }
    if ax > F128::ONE {
        return F128::domain_nan();
    }
    let e = x.to_ext();
    if e.exp < -60 {
        let v = e.add_exact_sticky(ExtFloat {
            sign: e.sign,
            exp: e.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F128::from_ext_rounded(v, true);
    }
    F128::from_ext_rounded(elem::atanh(e), true)
}

fn classify_int_f128(y: F128) -> (bool, bool) {
    if y.is_zero() {
        return (true, false);
    }
    let e = y.to_ext();
    if e.exp < 0 {
        return (false, false);
    }
    if e.exp >= 113 {
        return (true, false);
    }
    let m = e.hi >> 15;
    let frac_bits = 112 - (e.exp as u32);
    if frac_bits > 0 && (m & ((1u128 << frac_bits) - 1)) != 0 {
        return (false, false);
    }
    let odd = ((m >> frac_bits) & 1) != 0;
    (true, odd)
}

/// Power function `x^y`.
pub fn pow(x: F128, y: F128) -> F128 {
    if x.is_snan() {
        return x.quiet_nan();
    }
    if y.is_snan() {
        return y.quiet_nan();
    }
    if y.is_zero() || x == F128::ONE {
        return F128::ONE;
    }
    if x.is_nan() {
        return x;
    }
    if y.is_nan() {
        return y;
    }
    if y == F128::ONE {
        return x;
    }
    if y.is_infinite() {
        let ax = x.abs();
        if ax == F128::ONE {
            return F128::ONE;
        }
        let gt_one = ax > F128::ONE;
        return if gt_one ^ y.is_sign_negative() {
            F128::INFINITY
        } else {
            F128::ZERO
        };
    }
    let (y_is_int, y_is_odd) = classify_int_f128(y);
    if x.is_zero() {
        let neg_out = x.is_sign_negative() && y_is_odd;
        return if y.is_sign_negative() {
            F128::div_by_zero(neg_out)
        } else if neg_out {
            F128::NEG_ZERO
        } else {
            F128::ZERO
        };
    }
    if x.is_infinite() {
        let neg_out = x.is_sign_negative() && y_is_odd;
        return if y.is_sign_negative() {
            if neg_out { F128::NEG_ZERO } else { F128::ZERO }
        } else if neg_out {
            F128::NEG_INFINITY
        } else {
            F128::INFINITY
        };
    }
    let neg_out = if x.is_sign_negative() {
        if !y_is_int {
            return F128::domain_nan();
        }
        y_is_odd
    } else {
        false
    };
    let ax = x.abs().to_ext();
    let ye = y.to_ext();
    if ax.hi == (1u128 << 127) && ax.lo == 0 && y_is_int && ye.exp < 30 {
        let yi = ye.trunc_to_i64();
        let total_exp = (ax.exp as i64).saturating_mul(yi);
        if total_exp > 16383 {
            return F128::overflow(neg_out);
        }
        if total_exp < -16550 {
            return F128::underflow(neg_out);
        }
        let mut r = ExtFloat::ONE.ldexp(total_exp as i32);
        r.sign = neg_out;
        return F128::from_ext_rounded(r, false);
    }
    let prod = ye.mul(elem::ln(ax));
    let pf = prod.to_f64_approx();
    if pf > 11360.0 {
        return F128::overflow(neg_out);
    }
    if pf < -11445.0 {
        return F128::underflow(neg_out);
    }
    let mut r = elem::exp(prod);
    r.sign = neg_out;
    F128::from_ext_rounded(r, false)
}

// ---- Special functions & Bessel ----

/// Error function `erf(x)`.
pub fn erf(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    if x.is_infinite() {
        return copysign(F128::ONE, x);
    }
    let e = x.to_ext();
    if e.abs().to_f64_approx() > 9.5 {
        let mut v = ExtFloat::ONE.add_exact_sticky(ExtFloat {
            sign: true,
            exp: -180,
            hi: 1u128 << 127,
            lo: 0,
        });
        v.sign = e.sign;
        return F128::from_ext_rounded(v, true);
    }
    F128::from_ext_rounded(special::erf(e), true)
}

/// Complementary error function `erfc(x)`.
pub fn erfc(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F128::ONE;
    }
    if x.is_infinite() {
        return if x.is_sign_negative() {
            F128::TWO
        } else {
            F128::ZERO
        };
    }
    let e = x.to_ext();
    let xf = e.to_f64_approx();
    if xf > 107.5 {
        return F128::underflow(false);
    }
    if xf < -10.0 {
        let v = ExtFloat::TWO.add_exact_sticky(ExtFloat {
            sign: true,
            exp: -180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F128::from_ext_rounded(v, true);
    }
    F128::from_ext_rounded(special::erfc(e), true)
}

/// Natural logarithm of `|Gamma(x)|` and sign of `Gamma(x)`.
pub fn lgamma_r(x: F128) -> (F128, i32) {
    if x.is_nan() {
        return (x.quiet_nan(), 1);
    }
    if x.is_infinite() {
        return (F128::INFINITY, 1);
    }
    if x.is_zero() {
        return (
            F128::div_by_zero(false),
            if x.is_sign_negative() { -1 } else { 1 },
        );
    }
    if x == F128::ONE || x == F128::TWO {
        return (F128::ZERO, 1);
    }
    if x.is_sign_negative() && floor(x) == x {
        return (F128::div_by_zero(false), 1);
    }
    let (v, s) = special::lgamma_r(x.to_ext());
    (F128::from_ext_rounded(v, true), s)
}

/// Natural logarithm of `|Gamma(x)|`.
#[inline]
pub fn lgamma(x: F128) -> F128 {
    lgamma_r(x).0
}

/// Gamma function `Gamma(x)`.
pub fn tgamma(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F128::div_by_zero(x.is_sign_negative());
    }
    if x.is_infinite() {
        return if x.is_sign_negative() {
            F128::domain_nan()
        } else {
            F128::INFINITY
        };
    }
    let e = x.to_ext();
    let xf = e.to_f64_approx();
    if x.is_sign_negative() {
        let fx = floor(x);
        if fx == x {
            return F128::domain_nan();
        }
        if xf < -1775.0 {
            let odd = (fx.to_ext().trunc_to_i64() & 1) != 0;
            return F128::underflow(odd);
        }
    } else if xf > 1756.0 {
        return F128::overflow(false);
    }
    if !x.is_sign_negative() && trunc(x) == x && (1.0..=35.0).contains(&xf) {
        let n = xf as u64;
        let mut p = ExtFloat::ONE;
        for k in 2..n {
            p = p.mul_u64(k);
        }
        return F128::from_ext_rounded(p, false);
    }
    F128::from_ext_rounded(special::tgamma(e), true)
}

/// Bessel function `J_0(x)`.
pub fn j0(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_infinite() {
        return F128::ZERO;
    }
    if x.is_zero() {
        return F128::ONE;
    }
    let e = x.to_ext();
    if e.exp < -60 {
        let v = ExtFloat::ONE.add_exact_sticky(ExtFloat {
            sign: true,
            exp: -180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F128::from_ext_rounded(v, true);
    }
    F128::from_ext_rounded(special::j0(e), true)
}

/// Bessel function `J_1(x)`.
pub fn j1(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_infinite() {
        return F128::ZERO;
    }
    if x.is_zero() {
        return x;
    }
    let e = x.to_ext();
    if e.exp < -60 {
        let half = e.ldexp(-1);
        let v = half.add_exact_sticky(ExtFloat {
            sign: !e.sign,
            exp: half.exp - 180,
            hi: 1u128 << 127,
            lo: 0,
        });
        return F128::from_ext_rounded(v, true);
    }
    F128::from_ext_rounded(special::j1(e), true)
}

/// Bessel function `Y_0(x)`.
pub fn y0(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F128::div_by_zero(true);
    }
    if x.is_sign_negative() {
        return F128::domain_nan();
    }
    if x.is_infinite() {
        return F128::ZERO;
    }
    F128::from_ext_rounded(special::y0(x.to_ext()), true)
}

/// Bessel function `Y_1(x)`.
pub fn y1(x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return F128::div_by_zero(true);
    }
    if x.is_sign_negative() {
        return F128::domain_nan();
    }
    if x.is_infinite() {
        return F128::ZERO;
    }
    F128::from_ext_rounded(special::y1(x.to_ext()), true)
}

/// Bessel function `J_n(x)`.
pub fn jn(n: i32, x: F128) -> F128 {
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
        return F128::ZERO;
    }
    if x.is_zero() {
        return if sign_out { F128::NEG_ZERO } else { F128::ZERO };
    }
    F128::from_ext_rounded(special::jn(n, x.to_ext()), true)
}

/// Bessel function `Y_n(x)`.
pub fn yn(n: i32, x: F128) -> F128 {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        let pos_inf = n < 0 && (n.unsigned_abs() & 1 != 0);
        return F128::div_by_zero(!pos_inf);
    }
    if x.is_sign_negative() {
        return F128::domain_nan();
    }
    if x.is_infinite() {
        return F128::ZERO;
    }
    if n == 0 {
        return y0(x);
    }
    F128::from_ext_rounded(special::yn(n, x.to_ext()), true)
}
