//! 192-bit `ExtFloat` elementary functions: exponentials, logarithms,
//! trigonometry (with 17,280-bit Payne-Hanek range reduction up to `2^16384`),
//! inverse trigonometry, hyperbolic functions, and `pow`.

use super::ExtFloat;
use super::data::{INV_LN2, INV_LN10, LN2, LN10, PI, TWO_OVER_PI};
use super::tables::{ATAN_TABLE, LN_TABLE, SINCOS_TABLE};
use core::cmp::Ordering;

// ---- Exponentials ----

/// `exp(r) - 1` for `|r| < 1` to ~190 bits via 5 halvings + Taylor series + 5 squarings.
fn expm1_small(r: ExtFloat) -> ExtFloat {
    if r.is_zero() {
        return ExtFloat::ZERO;
    }
    // Halve 5 times so |u| <= 2^-6 (~0.0156); 25 Taylor terms reach < 2^-220.
    let u = r.ldexp(-5);
    let mut term = u;
    let mut sum = u;
    let mut k = 2u64;
    while k <= 32 {
        term = term.mul(u).div_small(k);
        sum = sum.add(term);
        if term.is_zero() || sum.exp - term.exp > 195 {
            break;
        }
        k += 1;
    }
    // Undo 5 halvings: (1 + s)^2 - 1 = 2s + s^2 (exact, zero cancellation).
    for _ in 0..5 {
        sum = sum.ldexp(1).add(sum.mul(sum));
    }
    sum
}

/// `exp(x)` for moderate `|x| <= 12000` (covers the entire 15-bit exponent range `[-16382, 16383]`).
pub(crate) fn exp(x: ExtFloat) -> ExtFloat {
    if x.is_zero() {
        return ExtFloat::ONE;
    }
    // k = round(x / ln2), r = x - k * ln2 with |r| <= ln(2)/2 < 0.35.
    let k = x.mul(INV_LN2).round_i64();
    let r = x.sub(LN2.mul(ExtFloat::from_i64(k)));
    let e_r = ExtFloat::ONE.add(expm1_small(r));
    e_r.ldexp(k as i32)
}

/// `expm1(x) = e^x - 1` accurate near zero and across the full range.
pub(crate) fn expm1(x: ExtFloat) -> ExtFloat {
    if x.is_zero() {
        return ExtFloat::ZERO;
    }
    if x.exp <= -2 {
        // |x| < 0.5: direct zero-cancellation evaluation.
        return expm1_small(x);
    }
    exp(x).sub(ExtFloat::ONE)
}

/// `2^x`.
pub(crate) fn exp2(x: ExtFloat) -> ExtFloat {
    if x.is_zero() {
        return ExtFloat::ONE;
    }
    let k = x.round_i64();
    let f = x.sub(ExtFloat::from_i64(k));
    if f.is_zero() {
        return ExtFloat::ONE.ldexp(k as i32);
    }
    let e_f = ExtFloat::ONE.add(expm1_small(f.mul(LN2)));
    e_f.ldexp(k as i32)
}

/// `10^x`.
pub(crate) fn exp10(x: ExtFloat) -> ExtFloat {
    if x.is_zero() {
        return ExtFloat::ONE;
    }
    exp(x.mul(LN10))
}

// ---- Logarithms ----

/// Odd power series `t + t*q/3 + t*q^2/5 + ...` (used by `ln`, `log1p`, and `atan`).
fn odd_series(t: ExtFloat, q: ExtFloat, max_k: u64) -> ExtFloat {
    let mut pow = t;
    let mut sum = t;
    let mut k = 3u64;
    while k <= max_k {
        pow = pow.mul(q);
        let term = pow.div_small(k);
        sum = sum.add(term);
        if term.is_zero() || sum.exp - term.exp > 195 {
            break;
        }
        k += 2;
    }
    sum
}

/// `ln(x)` for positive `x` to ~190 bits.
pub(crate) fn ln(x: ExtFloat) -> ExtFloat {
    debug_assert!(!x.sign && !x.is_zero());
    // When x is close to 1 (|x - 1| < 0.25), avoid square-root rounding loss near 1:
    // x - 1 is exact by Sterbenz, so delegating to `log1p(x - 1)` keeps full 192-bit accuracy.
    if x.exp == 0 || x.exp == -1 {
        let xm1 = x.sub(ExtFloat::ONE);
        if xm1.is_zero() {
            return ExtFloat::ZERO;
        }
        if xm1.exp <= -3 {
            return log1p(xm1);
        }
    }
    // Normalize m in [sqrt(0.5), sqrt(2)].
    let mut e = x.exp;
    let mut m = ExtFloat {
        sign: false,
        exp: 0,
        hi: x.hi,
        lo: x.lo,
    };
    // Compare m with sqrt(2) ≈ 1.41421356237...
    if m.hi > 0xb504_f333_f9de_6484_597d_89b3_754a_be9f {
        m.exp = -1;
        e += 1;
    }
    // m = c (1 + d) with c = k / 128 the nearest such value:
    // ln(m) = ln(c) + 2 atanh(t), t = (m - c) / (m + c), |t| < 2^-8.4
    // (m - c is exact). Twelve terms reach 2^-200.
    let k = (((m.hi >> (119 - m.exp)) + 1) >> 1) as u64;
    let c = ExtFloat::from_u64(k).ldexp(-7);
    let t = m.sub(c).div(m.add(c));
    let sum = odd_series(t, t.mul(t), 31);
    let ln_m = LN_TABLE[(k - 90) as usize].add(sum.ldexp(1));
    if e == 0 {
        ln_m
    } else {
        LN2.mul(ExtFloat::from_i64(e as i64)).add(ln_m)
    }
}

/// `log2(x)` for positive `x`.
pub(crate) fn log2(x: ExtFloat) -> ExtFloat {
    // Exact powers of 2 stay exact!
    if x.is_pow2() {
        return ExtFloat::from_i64(x.exp as i64);
    }
    ln(x).mul(INV_LN2)
}

/// `log10(x)` for positive `x`.
pub(crate) fn log10(x: ExtFloat) -> ExtFloat {
    ln(x).mul(INV_LN10)
}

/// `ln(1 + x)` for `x > -1`, accurate near zero.
pub(crate) fn log1p(x: ExtFloat) -> ExtFloat {
    if x.is_zero() {
        return ExtFloat::ZERO;
    }
    if x.exp <= -3 {
        // |x| < 0.25: direct t = x / (2 + x), |t| < 0.143 -> zero cancellation!
        let t = x.div(ExtFloat::TWO.add(x));
        return odd_series(t, t.mul(t), 85).ldexp(1);
    }
    ln(ExtFloat::ONE.add(x))
}

// ---- Trigonometry with 17,280-bit Payne-Hanek reduction ----

/// Exact Payne-Hanek range reduction of `x` (with `|x| >= 0.5`, up to `2^16384`)
/// modulo `pi / 2`, returning `(quadrant_mod_4, r)` with `|r| <= pi / 4` to >190 bits.
fn reduce_pio2(x: ExtFloat) -> (u8, ExtFloat) {
    if x.is_zero() || x.exp < -1 {
        // |x| < 0.5 < pi/4: already reduced!
        return (0, x);
    }
    // Fast path for |x| < 2^28 when not very close to a multiple of pi/2:
    if x.exp < 28 {
        let k = x.mul(TWO_OVER_PI).round_i64();
        let r = x.sub(PI.ldexp(-1).mul(ExtFloat::from_i64(k)));
        if r.is_zero() || x.exp - r.exp < 30 {
            return ((k & 3) as u8, r);
        }
    }
    let (q, r) = super::mp::reduce_pio2_exact::<3>(super::mp::Mp::<3>::from_ext(x));
    (q, r.to_ext())
}

/// Evaluate `(sin(r), cos(r))` for `|r| <= pi / 4` to ~190 bits:
/// `|r| = c + d` with `c = k / 64` from a table and `|d| <= 1/128` (exact),
/// whose series need ten terms each.
fn sincos_reduced(r: ExtFloat) -> (ExtFloat, ExtFloat) {
    if r.is_zero() {
        return (ExtFloat::ZERO, ExtFloat::ONE);
    }
    let a = r.abs();
    let k = ((a.to_f64_approx() * 64.0 + 0.5) as u64).min(51);
    let d = a.sub(ExtFloat::from_u64(k).ldexp(-6));
    let neg_d2 = d.mul(d).neg();
    let mut s_term = d;
    let mut s_sum = d;
    let mut c_term = neg_d2.ldexp(-1); // -d^2 / 2
    let mut c_m1 = c_term;
    let mut j = 1u64;
    while j <= 18 && !d.is_zero() {
        let j2 = 2 * j;
        s_term = s_term.mul(neg_d2).div_small(j2).div_small(j2 + 1);
        s_sum = s_sum.add(s_term);
        c_term = c_term.mul(neg_d2).div_small(j2 + 1).div_small(j2 + 2);
        c_m1 = c_m1.add(c_term);
        if s_term.is_zero() || s_sum.exp - s_term.exp > 195 {
            break;
        }
        j += 1;
    }
    let (mut s, c) = if k == 0 {
        (s_sum, ExtFloat::ONE.add(c_m1))
    } else {
        // sin(c + d) = S + (S (cos d - 1) + C sin d), likewise the cosine.
        let [sk, ck] = SINCOS_TABLE[k as usize];
        (
            sk.add(sk.mul(c_m1).add(ck.mul(s_sum))),
            ck.add(ck.mul(c_m1).sub(sk.mul(s_sum))),
        )
    };
    s.sign = r.sign;
    (s, c)
}

/// Simultaneous `(sin(x), cos(x))` for any finite `x` up to `2^16384`.
pub(crate) fn sincos(x: ExtFloat) -> (ExtFloat, ExtFloat) {
    let (q, r) = reduce_pio2(x);
    let (s, c) = sincos_reduced(r);
    match q & 3 {
        0 => (s, c),
        1 => (c, s.neg()),
        2 => (s.neg(), c.neg()),
        _ => (c.neg(), s),
    }
}

/// `tan(x)` for any finite `x` up to `2^16384`.
pub(crate) fn tan(x: ExtFloat) -> ExtFloat {
    let (s, c) = sincos(x);
    s.div(c)
}

// ---- Inverse trigonometry ----

/// `atan(x)` to ~190 bits.
pub(crate) fn atan(x: ExtFloat) -> ExtFloat {
    if x.is_zero() {
        return ExtFloat::ZERO;
    }
    let sign = x.sign;
    let ax = x.abs();
    let recip_reduced = ax.cmp_abs(ExtFloat::ONE) == Ordering::Greater;
    // atan(a) = atan(c) + atan((a - c) / (1 + a c)) with c = k / 64 next to
    // a (or to 1 / a, as pi/2 - atan(1 / a), with the same single division:
    // (1 / a - c) / (1 + c / a) = (1 - c a) / (a + c)). The reduced
    // argument is below 2^-6.9: fourteen terms reach 2^-200.
    let af = ax.to_f64_approx();
    let k = if recip_reduced {
        (64.0 / af + 0.5) as u64
    } else {
        (64.0 * af + 0.5) as u64
    }
    .min(64);
    let c = ExtFloat::from_u64(k).ldexp(-6);
    let t = if k == 0 {
        if recip_reduced { ax.recip() } else { ax }
    } else if recip_reduced {
        ExtFloat::ONE.sub(c.mul(ax)).div(ax.add(c))
    } else {
        ax.sub(c).div(ExtFloat::ONE.add(ax.mul(c)))
    };
    let sum = odd_series(t, t.mul(t).neg(), 35);
    let mut res = ATAN_TABLE[k as usize].add(sum);
    if recip_reduced {
        res = PI.ldexp(-1).sub(res);
    }
    res.with_sign(sign)
}

/// `atan2(y, x)` for finite nonzero `(y, x)`.
pub(crate) fn atan2(y: ExtFloat, x: ExtFloat) -> ExtFloat {
    let a = atan(y.abs().div(x.abs()));
    (if x.sign { PI.sub(a) } else { a }).with_sign(y.sign)
}

/// `asin(x)` for `|x| < 1`.
pub(crate) fn asin(x: ExtFloat) -> ExtFloat {
    if x.is_zero() {
        return ExtFloat::ZERO;
    }
    let ax = x.abs();
    let one_m_x2 = ExtFloat::ONE.sub(ax).mul(ExtFloat::ONE.add(ax));
    let mut r = atan(ax.div(one_m_x2.sqrt()));
    r.sign = x.sign;
    r
}

/// `acos(x)` for `-1 < x < 1`.
pub(crate) fn acos(x: ExtFloat) -> ExtFloat {
    let num = ExtFloat::ONE.sub(x);
    let den = ExtFloat::ONE.add(x);
    atan(num.div(den).sqrt()).ldexp(1)
}

// ---- Hyperbolic & inverse hyperbolic ----

/// `sinh(x)` for moderate `|x| <= 12000`.
pub(crate) fn sinh(x: ExtFloat) -> ExtFloat {
    if x.is_zero() {
        return ExtFloat::ZERO;
    }
    let sign = x.sign;
    let ax = x.abs();
    let mut r = if ax.exp < 0 {
        // |x| < 1: sinh(x) = 0.5 * (u + u / (u + 1)) where u = expm1(|x|) (zero cancellation).
        let u = expm1_small(ax);
        u.add(u.div(u.add(ExtFloat::ONE))).ldexp(-1)
    } else {
        let e = exp(ax);
        e.sub(e.recip()).ldexp(-1)
    };
    r.sign = sign;
    r
}

/// `cosh(x)` for moderate `|x| <= 12000`.
pub(crate) fn cosh(x: ExtFloat) -> ExtFloat {
    if x.is_zero() {
        return ExtFloat::ONE;
    }
    let e = exp(x.abs());
    e.add(e.recip()).ldexp(-1)
}

/// `tanh(x)`.
pub(crate) fn tanh(x: ExtFloat) -> ExtFloat {
    if x.is_zero() {
        return ExtFloat::ZERO;
    }
    let sign = x.sign;
    let ax = x.abs();
    // For |x| > 67: 1 - tanh(|x|) < 2 e^-134 < 2^-192, below what the
    // quotient can hold: just inside 1, so that a directed mode rounds to
    // the right side.
    if ax.to_f64_approx() > 67.0 {
        let mut r = ExtFloat::ONE.sub(ExtFloat::ONE.ldexp(-190));
        r.sign = sign;
        return r;
    }
    let u = expm1(ax.ldexp(1));
    let mut r = u.div(u.add(ExtFloat::TWO));
    r.sign = sign;
    r
}

/// `asinh(x)`.
pub(crate) fn asinh(x: ExtFloat) -> ExtFloat {
    if x.is_zero() {
        return ExtFloat::ZERO;
    }
    let sign = x.sign;
    let ax = x.abs();
    let mut r = if ax.exp > 100 {
        // |x| > 2^100: asinh(|x|) = ln(2|x|) + O(1/x^2) (< 2^-200).
        ln(ax).add(LN2)
    } else {
        // log1p(ax + ax^2 / (1 + sqrt(1 + ax^2))) — zero cancellation near 0!
        let ax2 = ax.mul(ax);
        let denom = ExtFloat::ONE.add(ExtFloat::ONE.add(ax2).sqrt());
        log1p(ax.add(ax2.div(denom)))
    };
    r.sign = sign;
    r
}

/// `acosh(x)` for `x >= 1`.
pub(crate) fn acosh(x: ExtFloat) -> ExtFloat {
    let xm1 = x.sub(ExtFloat::ONE);
    if xm1.is_zero() {
        return ExtFloat::ZERO;
    }
    if x.exp > 100 {
        return ln(x).add(LN2);
    }
    let xp1 = x.add(ExtFloat::ONE);
    log1p(xm1.add(xm1.mul(xp1).sqrt()))
}

/// `atanh(x)` for `|x| < 1`.
pub(crate) fn atanh(x: ExtFloat) -> ExtFloat {
    if x.is_zero() {
        return ExtFloat::ZERO;
    }
    let sign = x.sign;
    let ax = x.abs();
    let mut r = log1p(ax.ldexp(1).div(ExtFloat::ONE.sub(ax))).ldexp(-1);
    r.sign = sign;
    r
}
