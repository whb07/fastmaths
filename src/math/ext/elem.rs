//! 192-bit `ExtFloat` elementary functions: exponentials, logarithms,
//! trigonometry (with 17,280-bit Payne-Hanek range reduction up to `2^16384`),
//! inverse trigonometry, hyperbolic functions, and `pow`.

use super::ExtFloat;
use super::data::{LN2, LN10, PI, TWO_OVER_PI, TWO_OVER_PI_EXT};
use core::cmp::Ordering;

// ---- Exponentials ----

/// `exp(r) - 1` for `|r| <= 0.5` to ~190 bits via 5 halvings + Taylor series + 5 squarings.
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
        term = term.mul(u).div_u64(k);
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
    let q = x.div(LN2);
    let (k, _) = q.round_nearest_i64();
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
    let (k, f) = x.round_nearest_i64();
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
    // Normalize m in [sqrt(0.5), sqrt(2)] so |m - 1| is small.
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
    // Take 3 square roots so m_3 in [0.957, 1.045], |t| <= 0.0217.
    for _ in 0..3 {
        m = m.sqrt();
    }
    let t = m.sub(ExtFloat::ONE).div(m.add(ExtFloat::ONE));
    let t2 = t.mul(t);
    let mut pow = t;
    let mut sum = t;
    let mut k = 3u64;
    while k <= 51 {
        pow = pow.mul(t2);
        let term = pow.div_u64(k);
        sum = sum.add(term);
        if term.is_zero() || sum.exp - term.exp > 195 {
            break;
        }
        k += 2;
    }
    // ln(m) = 8 * 2 * sum = 16 * sum
    let ln_m = sum.ldexp(4);
    if e == 0 {
        ln_m
    } else {
        LN2.mul(ExtFloat::from_i64(e as i64)).add(ln_m)
    }
}

/// `log2(x)` for positive `x`.
pub(crate) fn log2(x: ExtFloat) -> ExtFloat {
    // Exact powers of 2 stay exact!
    if x.hi == (1u128 << 127) && x.lo == 0 {
        return ExtFloat::from_i64(x.exp as i64);
    }
    ln(x).div(LN2)
}

/// `log10(x)` for positive `x`.
pub(crate) fn log10(x: ExtFloat) -> ExtFloat {
    ln(x).div(LN10)
}

/// `ln(1 + x)` for `x > -1`, accurate near zero.
pub(crate) fn log1p(x: ExtFloat) -> ExtFloat {
    if x.is_zero() {
        return ExtFloat::ZERO;
    }
    if x.exp <= -3 {
        // |x| < 0.25: direct t = x / (2 + x), |t| < 0.143 -> zero cancellation!
        let t = x.div(ExtFloat::TWO.add(x));
        let t2 = t.mul(t);
        let mut pow = t;
        let mut sum = t;
        let mut k = 3u64;
        while k <= 85 {
            pow = pow.mul(t2);
            let term = pow.div_u64(k);
            sum = sum.add(term);
            if term.is_zero() || sum.exp - term.exp > 195 {
                break;
            }
            k += 2;
        }
        return sum.ldexp(1);
    }
    ln(ExtFloat::ONE.add(x))
}

// ---- Trigonometry with 17,280-bit Payne-Hanek reduction ----

/// Exact Payne-Hanek range reduction of `x` (with `|x| >= 0.5`, up to `2^16384`)
/// modulo `pi / 2`, returning `(quadrant_mod_4, r)` with `|r| <= pi / 4` to >190 bits.
pub(crate) fn reduce_pio2(x: ExtFloat) -> (u8, ExtFloat) {
    if x.is_zero() || x.exp < -1 {
        // |x| < 0.5 < pi/4: already reduced!
        return (0, x);
    }
    // Fast path for |x| < 2^28 when not very close to a multiple of pi/2:
    if x.exp < 28 {
        let q = x.mul(TWO_OVER_PI);
        let (k, _) = q.round_nearest_i64();
        let r = x.sub(PI.ldexp(-1).mul(ExtFloat::from_i64(k)));
        if r.is_zero() || x.exp - r.exp < 30 {
            return ((k & 3) as u8, r);
        }
    }
    // Exact integer Payne-Hanek against 17,280-bit `TWO_OVER_PI_EXT`.
    // Represent |x| = M * 2^(exp - 127) where M = x.hi (128-bit integer, bit 127 set;
    // note F80 and F128 inputs always have x.lo == 0!).
    // We want (|x| * (2 / pi)) mod 4.
    // Let b = exp - 127: we need bits of (2/pi) from bit position `start = b - 2`
    // (where bit 0 of TWO_OVER_PI_EXT has weight 2^-1, so bit p has weight 2^-(p+1)).
    // Weight of M * TWO_OVER_PI_EXT_bit(p) = 2^(b - (p + 1)) -> integer bits are at p <= b - 1,
    // quadrant bits (2^1, 2^0) are at p = b - 2, b - 1, and fractional bits start at p = b.
    // Wait: M is 128 bits [0..127] so M * 2^b has MSB at 2^(b + 127) = 2^exp!
    // To capture the 2 quadrant bits of M * (2/pi) * 2^b AND 320 fractional bits:
    // we need bits of (2/pi) starting at bit index `bit_start = (exp - 1).max(0)`?
    // Check: bit `p` of (2/pi) has weight `2^-(p + 1)`.
    // Multiplying by `M * 2^(exp - 127)` gives top contribution `2^127 * 2^(exp - 127) * 2^-(p + 1) = 2^(exp - p - 1)`.
    // For the quadrant bit `2^1` to be inside our window (not dropped above), we need `exp - p - 1 >= 1`,
    // i.e. `p <= exp - 2`. Wait: the LSB of `M` is `2^(exp - 127)`, so bit `p` contributes `2^(exp - 127 - p - 1)`!
    // Actually, for `2^0` (units place of `|x| * 2/pi`):
    // Contribution of bit `p` of `(2/pi)` times `2^j` of `M` (`j in 0..128`) is `2^(exp - 127 + j - p - 1)`.
    // Any bit `p` with `exp - 128 - p >= 2` (i.e. `p <= exp - 130`) contributes an integer multiple of 4 (dropped mod 4!).
    // So we start at `bit_start = (exp - 130).max(0)` and take 7 u64 words (448 bits)!
    let bit_start = (x.exp - 130).max(0) as usize;
    let word_idx = bit_start >> 6;
    let bit_sh = (bit_start & 63) as u32;

    let mut w = [0u64; 8];
    for (i, slot) in w.iter_mut().enumerate() {
        let idx = word_idx + i;
        let a = TWO_OVER_PI_EXT.get(idx).copied().unwrap_or(0);
        let b = TWO_OVER_PI_EXT.get(idx + 1).copied().unwrap_or(0);
        *slot = if bit_sh == 0 {
            a
        } else {
            (a << bit_sh) | (b >> (64 - bit_sh))
        };
    }

    // Multiply 128-bit M = (m_hi << 64) | m_lo by the 512-bit integer W = sum w[i] * 2^(64*(7-i)).
    // Weight of W_lsb (bit 0 of w[7]) is 2^-(bit_start + 512).
    // Weight of product bit 0 is 2^(exp - 127 - bit_start - 512).
    // Units place (2^0) is at bit position `unit_pos = bit_start + 512 - (exp - 127)` = `bit_start + 639 - exp`.
    let m_lo = x.hi as u64;
    let m_hi = (x.hi >> 64) as u64;
    // prod[0] is LSW, prod[9] is MSW (little-endian limbs).
    let mut prod = [0u64; 10];
    for i in 0..8 {
        let wi = w[7 - i] as u128;
        let p0 = wi * (m_lo as u128) + (prod[i] as u128);
        prod[i] = p0 as u64;
        let p1 = wi * (m_hi as u128) + (prod[i + 1] as u128) + (p0 >> 64);
        prod[i + 1] = p1 as u64;
        let mut c = p1 >> 64;
        let mut j = i + 2;
        while c != 0 && j < 10 {
            let s = (prod[j] as u128) + c;
            prod[j] = s as u64;
            c = s >> 64;
            j += 1;
        }
    }

    let unit_pos = (bit_start as i32 + 639 - x.exp) as usize;
    // Helper to extract bit `pos` (0 = LSB of prod[0]).
    let get_bit = |pos: usize| -> u64 {
        let wi = pos >> 6;
        let bi = pos & 63;
        if wi < 10 { (prod[wi] >> bi) & 1 } else { 0 }
    };
    let mut q = ((get_bit(unit_pos + 1) << 1) | get_bit(unit_pos)) as u8;
    // Extract 256 fractional bits immediately below `unit_pos`: bits [unit_pos-1 .. unit_pos-256].
    let mut frac = [0u64; 4]; // frac[0] = MSW (bits unit_pos-1 .. unit_pos-64)
    for (k, slot) in frac.iter_mut().enumerate() {
        let top = unit_pos - 1 - 64 * k; // MSB of this 64-bit slice
        let bot = top.saturating_sub(63);
        let mut word = 0u64;
        for b in (bot..=top).rev() {
            word = (word << 1) | get_bit(b);
        }
        *slot = word;
    }
    // Round to nearest integer quadrant: if frac >= 0.5 (MSB of frac[0] set), q += 1 and negate frac.
    let neg_f = (frac[0] >> 63) != 0;
    if neg_f {
        q = (q + 1) & 3;
        // Two's complement of 256-bit frac:
        let mut borrow = 0u128;
        for i in (0..4).rev() {
            let sub = (frac[i] as u128) + borrow;
            let res = (1u128 << 64) - sub;
            frac[i] = res as u64;
            borrow = if sub == 0 { 0 } else { 1 };
        }
    }
    // Convert 256-bit normalized fraction `frac * 2^-256` into 192-bit ExtFloat.
    let mut lz = 0u32;
    let mut first = 4usize;
    for (i, &w) in frac.iter().enumerate() {
        if w != 0 {
            lz += w.leading_zeros();
            first = i;
            break;
        }
        lz += 64;
    }
    if first == 4 {
        if x.sign {
            q = (4 - q) & 3;
        }
        return (q, ExtFloat::ZERO);
    }
    // Shift left by `lz` so MSB is at bit 63 of norm[0].
    let w_off = (lz / 64) as usize;
    let b_sh = lz % 64;
    let mut norm = [0u64; 4];
    for (i, slot) in norm.iter_mut().enumerate() {
        let a = frac.get(w_off + i).copied().unwrap_or(0);
        let b = frac.get(w_off + i + 1).copied().unwrap_or(0);
        *slot = if b_sh == 0 {
            a
        } else {
            (a << b_sh) | (b >> (64 - b_sh))
        };
    }
    let f_hi = ((norm[0] as u128) << 64) | (norm[1] as u128);
    let f_lo = norm[2];
    let f_guard = (norm[3] >> 63) != 0;
    let f_sticky = (norm[3] & ((1u64 << 63) - 1)) != 0;
    let f_ext = ExtFloat::normalize_round(
        neg_f ^ x.sign,
        -1 - (lz as i32),
        f_hi,
        f_lo,
        f_guard,
        f_sticky,
    );
    if x.sign {
        q = (4 - q) & 3;
    }
    (q, f_ext.mul(PI.ldexp(-1)))
}

/// Evaluate `(sin(r), cos(r))` for `|r| <= pi / 4` to ~190 bits.
fn sincos_reduced(r: ExtFloat) -> (ExtFloat, ExtFloat) {
    if r.is_zero() {
        return (ExtFloat::ZERO, ExtFloat::ONE);
    }
    // Halve 3 times so |u| <= pi/32 < 0.0982; 16 terms reach < 2^-210.
    let u = r.ldexp(-3);
    let neg_u2 = u.mul(u).neg();
    let mut s_term = u;
    let mut s_sum = u;
    let mut c_term = neg_u2.ldexp(-1); // -u^2 / 2
    let mut c_m1 = c_term;
    let mut k = 1u64;
    while k <= 18 {
        let k2 = 2 * k;
        s_term = s_term.mul(neg_u2).div_u64(k2 * (k2 + 1));
        s_sum = s_sum.add(s_term);
        c_term = c_term.mul(neg_u2).div_u64((k2 + 1) * (k2 + 2));
        c_m1 = c_m1.add(c_term);
        if s_term.is_zero() || s_sum.exp - s_term.exp > 195 {
            break;
        }
        k += 1;
    }
    let mut s = s_sum;
    let mut c = ExtFloat::ONE.add(c_m1);
    // Double-angle 3 times: sin(2a) = 2*s*c, cos(2a) = 1 - 2*s^2.
    for _ in 0..3 {
        let s2 = s.mul(c).ldexp(1);
        let c2 = ExtFloat::ONE.sub(s.mul(s).ldexp(1));
        s = s2;
        c = c2;
    }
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
    let mut t = if recip_reduced { ax.recip() } else { ax };
    // Apply half-angle formula 4 times: atan(t) = 2 * atan(t / (1 + sqrt(1 + t^2))).
    // After 4 steps, |t| <= tan(pi / 64) < 0.0491 -> 24 terms reach < 2^-210!
    for _ in 0..4 {
        let denom = ExtFloat::ONE.add(ExtFloat::ONE.add(t.mul(t)).sqrt());
        t = t.div(denom);
    }
    let neg_t2 = t.mul(t).neg();
    let mut pow = t;
    let mut sum = t;
    let mut k = 3u64;
    while k <= 55 {
        pow = pow.mul(neg_t2);
        let term = pow.div_u64(k);
        sum = sum.add(term);
        if term.is_zero() || sum.exp - term.exp > 195 {
            break;
        }
        k += 2;
    }
    let mut res = sum.ldexp(4);
    if recip_reduced {
        res = PI.ldexp(-1).sub(res);
    }
    res.sign = sign;
    res
}

/// `atan2(y, x)` for finite nonzero `(y, x)`.
pub(crate) fn atan2(y: ExtFloat, x: ExtFloat) -> ExtFloat {
    let a = atan(y.abs().div(x.abs()));
    let mut r = if x.sign { PI.sub(a) } else { a };
    r.sign = y.sign;
    r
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
    // For |x| > 100: 1 - tanh(|x|) < 2 * e^-200 < 2^-287 -> 1 - 2^-287 (captured cleanly).
    if ax.exp >= 7 {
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
