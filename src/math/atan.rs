//! atan(x) implementation, and the double-double core shared with atan2.
//!
//! Table-driven reduction in double-double: a = |x| (or 1/|x|) is reduced
//! against a nearby table point c, atan(a) = atan(c) + atan(t) with
//! t = (a - c) / (1 + a c) and |t| <= 1/128, so atan(t) needs only a short
//! odd polynomial. t and the final sum are kept in double-double and atan(c)
//! comes from a double-double table, so the result is rounded essentially
//! once (correctly rounded except in rare hard cases).
//! - |x| <= 1: c = i/64.
//! - 1 < |x| <= 128: c = |x| rounded to 5 mantissa bits, c = (1 + j/32) 2^e
//!   (the index comes from the bits, so no division is needed to pick it).
//! - |x| > 128: atan(|x|) = pi/2 - atan(1/|x|) with c = 0.

use super::invtrig_data::{ACOT_I64, ATAN_GRID, ATAN_I64};
use super::{PIO2_HI, PIO2_LO, fasttwosum, mla, mul_err, residual, two_sum};

const C3: f64 = 1.0 / 3.0;
const C5: f64 = 1.0 / 5.0;
const C7: f64 = 1.0 / 7.0;
const C9: f64 = 1.0 / 9.0;
const TWO46: f64 = 70_368_744_177_664.0;

/// atan(p / q) for 0 <= p <= q (both double-doubles, q > 0), or with `swap`,
/// pi/2 - atan(p / q) = atan(q / p), as an unevaluated sum (h, l).
///
/// `ratio` is any approximation of p / q in [0, 1]; it only picks the table
/// point c = i/64, and the result stays accurate if c is a neighbour of the
/// nearest point (as it can be in directed rounding modes), except that
/// c = 0 is kept for ratio < 1/128.
///
/// The caller keeps p and q away from the underflow range: p / q >= 2^-70
/// or p = 0, and q in [2^-70, 2^70].
#[inline(always)]
pub(super) fn atan_frac_dd<const HW: bool>(
    ph: f64,
    pl: f64,
    qh: f64,
    ql: f64,
    ratio: f64,
    swap: bool,
) -> (f64, f64) {
    // c = ratio rounded to a multiple of 1/64: adding 2^46 (ULP 2^-6) rounds
    // it, in any rounding mode to a neighbour, so c is in [0, 1] and the
    // index i = 64 c (the low mantissa bits of s) is in 0..=64. Below 1/128
    // c must be 0, which round-to-nearest gives but rounding upward does
    // not: atan(1/64) + atan(t) would then cancel to a far smaller result.
    let s = if ratio < 1.0 / 128.0 {
        TWO46
    } else {
        ratio + TWO46
    };
    let c = s - TWO46;
    let i = (s.to_bits() & 0x7f) as usize;
    let (th, tail) = atan_reduced::<HW>(ph, pl, qh, ql, c);
    if swap {
        sum_dd(ACOT_I64[i.min(64)], -th, -tail)
    } else {
        sum_dd(ATAN_I64[i.min(64)], th, tail)
    }
}

/// atan(t) for t = (p - c q) / (q + c p), as th + tail with th the leading
/// term, for |t| <= ~1/128.
#[inline(always)]
fn atan_reduced<const HW: bool>(ph: f64, pl: f64, qh: f64, ql: f64, c: f64) -> (f64, f64) {
    // Numerator and denominator as double-doubles (the products' rounding
    // errors recovered exactly). Only the denominator's high part is on the
    // critical path to the division.
    let cp = c * ph;
    let (dh, de) = two_sum(qh, cp);
    let inv = 1.0 / dh;
    let dl = de + (ql + mul_err::<HW>(c, ph, cp) + c * pl);
    let cq = c * qh;
    let (nh, ne) = two_sum(ph, -cq);
    let nl = ne + (pl - mul_err::<HW>(c, qh, cq) - c * ql);
    let th = nh * inv;
    let tl = (residual::<HW>(th, dh, nh) + nl - th * dl) * inv;
    // atan(t) = t - t z (1/3 - z/5 + z^2/7 - z^3/9) with z = t^2; the next
    // term is below 2^-70 relative for |t| <= 1/128. Estrin form for a
    // shorter dependency chain.
    let z = th * th;
    let z2 = z * z;
    let poly = mla::<HW>(z2, mla::<HW>(-z, C9, C7), mla::<HW>(-z, C5, C3));
    (th, mla::<HW>(-th * z, poly, tl))
}

/// (bh + bl) + (th + tail) as an unevaluated sum, for |bh| >= |th| or
/// bh = 0 (table values are at least 1/64 > |t| unless 0), so the fast
/// two-sum is exact.
#[inline(always)]
fn sum_dd((bh, bl): (f64, f64), th: f64, tail: f64) -> (f64, f64) {
    let mut e = 0.0;
    let h = fasttwosum(bh, th, &mut e);
    (h, e + (bl + tail))
}

/// Arctangent, in [-pi/2, pi/2].
#[inline]
pub fn atan(x: f64) -> f64 {
    dispatch_fma!(atan_impl, atan_fma, x)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
unsafe fn atan_fma(x: f64) -> f64 {
    atan_impl::<true>(x)
}

#[inline(always)]
fn atan_impl<const HW: bool>(x: f64) -> f64 {
    let ux = x.to_bits();
    let ax = f64::from_bits(ux & 0x7fff_ffff_ffff_ffff);
    let ix = (ax.to_bits() >> 32) as u32;

    if ix >= 0x4410_0000 {
        // |x| >= 2^66, inf or NaN: atan is pi/2 rounded (or NaN).
        if ax.is_nan() {
            return x + x;
        }
        let r = PIO2_HI + PIO2_LO;
        return if ux >> 63 != 0 { -r } else { r };
    }
    if ix < 0x3e40_0000 {
        // |x| < 2^-27: atan(x) = x - x^3/3 rounds to x.
        return x;
    }

    let (h, l) = if ax <= 1.0 {
        atan_frac_dd::<HW>(ax, 0.0, 1.0, 0.0, ax, false)
    } else if ax <= 128.0 {
        // c = |x| rounded to 5 mantissa bits (on the bits), atan(|x|) =
        // atan(c) + atan((|x| - c) / (1 + |x| c)), with |t| <= 1/128 since
        // |x - c| <= c / 64. |x| - c is exact.
        let cb = (ax.to_bits() + (1 << 46)) & !((1u64 << 47) - 1);
        let k = ((cb >> 47) - (0x3ff << 5)) as usize;
        let (th, tail) = atan_reduced::<HW>(ax, 0.0, 1.0, 0.0, f64::from_bits(cb));
        sum_dd(ATAN_GRID[k.min(224)], th, tail)
    } else {
        // atan(|x|) = pi/2 - atan(1/|x|), with 1/|x| < 1/128 used directly.
        atan_frac_dd::<HW>(1.0, 0.0, ax, 0.0, 0.0, true)
    };
    // Apply the sign of x on the bits: a branch here mispredicts on mixed
    // signs.
    f64::from_bits((h + l).to_bits() | (ux & 0x8000_0000_0000_0000))
}
