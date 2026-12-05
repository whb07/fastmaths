//! atanh(x) implementation.
//!
//! |x| < 0.25: CORE-MATH's polynomial with double-double correction.
//! 0.25 <= |x| < 1: ln((1 + |x|) / (1 - |x|)) / 2, with the quotient and its
//! logarithm in double-double. Directed rounding near a representable result
//! uses the fixed-point difference of ln(1 + x) and ln(1 - x).

use super::atanh_data::{CH, CL};
use super::log::ln_of_dd;
use super::log_precision::atanh_directed;
use super::utils::{div_by_zero, rounds_to_nearest};
use super::{asdouble, copysign, fasttwosum, fma_t, mla, mul_err, residual};

const TINY_BITS: u64 = 0x3e4d_12ed_0af1_a27f; // 0x1.d12ed0af1a27fp-27
const SMALL_BITS: u64 = 0x3fd0_0000_0000_0000; // 0x1p-2
const ONE_BITS: u64 = 0x3ff0_0000_0000_0000;
const INF_BITS: u64 = 0x7ff0_0000_0000_0000;

const SMALL_C: [f64; 9] = [
    f64::from_bits(0x3fc9_9999_9999_999a),
    f64::from_bits(0x3fc2_4924_9249_2244),
    f64::from_bits(0x3fbc_71c7_1c79_715f),
    f64::from_bits(0x3fb7_45d1_6f77_7723),
    f64::from_bits(0x3fb3_b13c_a417_4634),
    f64::from_bits(0x3fb1_10c9_7249_89bd),
    f64::from_bits(0x3fae_2d17_608a_5b2e),
    f64::from_bits(0x3faa_0b56_308c_ba0b),
    f64::from_bits(0x3faf_b634_1208_ad2e),
];

const SMALL_T: f64 = f64::from_bits(0x3c75_5555_5555_5555); // 0x1.5555555555555p-56
const SMALL_BASE: f64 = f64::from_bits(0x3fd5_5555_5555_5555); // 0x1.5555555555555p-2
const EPS_X4: f64 = f64::from_bits(0x3cad_0000_0000_0000); // 0x1.dp-53
// EPS_X4 plus the separately rounded x2 p of the no-FMA path: |p| < 0.2095, so
// up to 0.419 * 2^-53 x^4 more (one ulp, in any rounding mode).
const EPS_X4_SOFT: f64 = f64::from_bits(0x3cb2_0000_0000_0000); // 0x1.2p-52
// x 2^-55 is normal (so exact) from here on.
const TINY_EXACT_BITS: u64 = 0x03d0_0000_0000_0000; // 0x1p-962
const EPS_TINY: f64 = f64::from_bits(0x3980_0000_0000_0000); // 0x1p-103

#[inline(always)]
fn muldd_acc<const HW: bool>(xh: f64, xl: f64, ch: f64, cl: f64, l: &mut f64) -> f64 {
    let ahlh = ch * xl;
    let alhh = cl * xh;
    let ahhh = ch * xh;
    let mut ahhl = mul_err::<HW>(ch, xh, ahhh);
    ahhl += alhh + ahlh;
    let chh = ahhh + ahhl;
    *l = (ahhh - chh) + ahhl;
    chh
}

#[inline(always)]
fn muldd_acc2<const HW: bool>(xh: f64, xl: f64, ch: f64, cl: f64, l: &mut f64) -> f64 {
    let ahlh = ch * xl;
    let alhh = cl * xh;
    let ahhh = ch * xh;
    let mut ahhl = mul_err::<HW>(ch, xh, ahhh);
    ahhl += alhh + ahlh;
    fasttwosum(ahhh, ahhl, l)
}

#[inline(always)]
fn mulddd3<const HW: bool>(xh: f64, xl: f64, ch: f64, l: &mut f64) -> f64 {
    let hh = xh * ch;
    *l = mul_err::<HW>(ch, xh, hh) + xl * ch;
    hh
}

#[inline(always)]
fn polydd3<const HW: bool>(xh: f64, xl: f64, n: usize, c: &[[f64; 2]], l: &mut f64) -> f64 {
    let mut i = n - 1;
    let mut cl = 0.0;
    let mut ch = fasttwosum(c[i][0], *l, &mut cl);
    cl += c[i][1];
    while i > 0 {
        i -= 1;
        ch = muldd_acc2::<HW>(xh, xl, ch, cl, &mut cl);
        let mut tl = 0.0;
        let th = fasttwosum(c[i][0], ch, &mut tl);
        ch = th;
        cl += tl + c[i][1];
    }
    *l = cl;
    ch
}

#[inline(always)]
fn as_atanh_zero<const HW: bool>(x: f64) -> f64 {
    let x2 = x * x;
    let x2l = mul_err::<HW>(x, x, x2);
    let y2 = x2 * (CL[0] + x2 * (CL[1] + x2 * (CL[2] + x2 * (CL[3] + x2 * (CL[4])))));
    let mut y2v = y2;
    let mut y1 = polydd3::<HW>(x2, x2l, CH.len(), CH, &mut y2v);
    y1 = mulddd3::<HW>(y1, y2v, x, &mut y2v);
    y1 = muldd_acc2::<HW>(x2, x2l, y1, y2v, &mut y2v);
    let mut y1e = 0.0;
    let y0 = fasttwosum(x, y1, &mut y1e);
    let mut y2e = 0.0;
    let mut y1h = fasttwosum(y1e, y2v, &mut y2e);
    let mut t = (y1h).to_bits();
    if (t & (!0u64 >> 12)) == 0 {
        let w = (y2e).to_bits();
        if ((w ^ t) >> 63) != 0 {
            t = t.wrapping_sub(1);
        } else {
            t = t.wrapping_add(1);
        }
        y1h = asdouble(t);
    }
    y0 + y1h
}

#[cold]
#[inline(never)]
fn atanh_special(x: f64, aix: u64) -> f64 {
    if aix == ONE_BITS {
        return div_by_zero(x);
    }
    if aix > INF_BITS {
        return x + x;
    }
    // Raise INVALID for finite inputs outside [-1, 1] and for infinities.
    0.0 / (x + -x)
}

/// Inverse hyperbolic tangent; +-inf at +-1, NaN for |x| > 1.
#[inline]
pub fn atanh(x: f64) -> f64 {
    dispatch_fma!(atanh_impl, atanh_fma, x)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
unsafe fn atanh_fma(x: f64) -> f64 {
    atanh_impl::<true>(x)
}

#[inline(always)]
fn atanh_impl<const HW: bool>(x: f64) -> f64 {
    let ax = x.abs();
    let aix = (ax).to_bits();
    if aix == 0 {
        return x;
    }
    if aix >= ONE_BITS {
        return atanh_special(x, aix);
    }

    if aix < SMALL_BITS {
        if aix < TINY_BITS {
            // x + x 2^-55, rounded once (x in round-to-nearest, else the
            // neighbour in the direction of the rounding). x 2^-55 is exact
            // when normal, so then the separate multiply rounds identically.
            if HW || aix >= TINY_EXACT_BITS {
                return mla::<HW>(x, f64::from_bits(0x3c80_0000_0000_0000), x);
            }
            return fma_t::<HW>(x, f64::from_bits(0x3c80_0000_0000_0000), x);
        }
        let x2 = x * x;
        let dx2 = mul_err::<HW>(x, x, x2);
        let x4 = x2 * x2;
        let x3 = x2 * x;
        let x8 = x4 * x4;
        let dx3 = mul_err::<HW>(x2, x, x3) + dx2 * x;
        let p = (SMALL_C[0] + x2 * SMALL_C[1])
            + x4 * (SMALL_C[2] + x2 * SMALL_C[3])
            + x8 * ((SMALL_C[4] + x2 * SMALL_C[5])
                + x4 * (SMALL_C[6] + x2 * SMALL_C[7])
                + x8 * SMALL_C[8]);
        // Without FMA x2 p is rounded on its own; EPS_X4_SOFT covers that.
        let t = mla::<HW>(x2, p, SMALL_T);
        let mut pl = 0.0;
        let mut ph = fasttwosum(SMALL_BASE, t, &mut pl);
        ph = muldd_acc::<HW>(ph, pl, x3, dx3, &mut pl);
        let mut tl = 0.0;
        ph = fasttwosum(x, ph, &mut tl);
        pl += tl;
        let eps = x * (x4 * if HW { EPS_X4 } else { EPS_X4_SOFT } + EPS_TINY);
        let lb = ph + (pl - eps);
        let ub = ph + (pl + eps);
        if lb == ub {
            return lb;
        }
        return as_atanh_zero::<HW>(x);
    }

    // 0.25 <= |x| < 1: atanh = ln((1 + |x|) / (1 - |x|)) / 2, with the
    // numerator, denominator and quotient as double-doubles and the log taken
    // of the double-double quotient (a log1p difference or a single-double
    // log reaches 1.3 ULP).
    // nh - 1 and dh - 1 are exact by Sterbenz, or because dh = 1 - ax is
    // already exact when ax >= 0.5.
    let nh = 1.0 + ax;
    let nl = ax - (nh - 1.0);
    let dh = 1.0 - ax;
    let dl = -ax - (dh - 1.0);
    let qh = nh / dh;
    let ql = (residual::<HW>(qh, dh, nh) + nl - qh * dl) / dh;
    let (lh, ll) = ln_of_dd::<HW>(qh, ql);
    if rounds_to_nearest() {
        return copysign(0.5 * (lh + ll), x);
    }
    // Round the sum with its final sign in the active mode.
    let scale = copysign(0.5, x);
    atanh_directed(x, lh * scale, ll * scale)
}
