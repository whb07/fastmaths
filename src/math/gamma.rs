//! lgamma and tgamma, ported from CORE-MATH, in double-double arithmetic.
//!
//! SPDX-License-Identifier: MIT
//! Copyright (c) 2024-2025 Alexei Sibidanov (CORE-MATH `tgamma`/`lgamma`).
//! See `THIRD_PARTY_NOTICES`.
//!
//! lgamma: table-driven log and sinpi reductions, the reflection formula and
//! asymptotic expansions. tgamma: a fast path (exact factorials, a
//! polynomial around [2, 4] with recurrences, exp of the asymptotic lgamma
//! for larger |x|, reflection for x < -3) whose error bound decides whether
//! a slower, more accurate path (also covering half- and quarter-integers)
//! is needed.

use super::arch::{Rounding, rounding_mode};
use super::gamma_data::*;
use super::utils::{
    div_by_zero, raise_underflow, rounds_to_nearest, signed_sum, square_err_approx,
};
use super::{copysign, floor, rint};
use super::{exp, expm1, fasttwosum, fma_t, mla, mul_err, residual, roundeven_finite};

// === ddcoremath helpers (ported) ===

#[inline(always)]
fn twosum(x: f64, y: f64, e: &mut f64) -> f64 {
    if x.abs() > y.abs() {
        fasttwosum(x, y, e)
    } else {
        fasttwosum(y, x, e)
    }
}

#[inline(always)]
fn fastsum(xh: f64, xl: f64, yh: f64, yl: f64, e: &mut f64) -> f64 {
    let mut sl = 0.0;
    let sh = fasttwosum(xh, yh, &mut sl);
    *e = (xl + yl) + sl;
    sh
}

#[inline(always)]
fn sumdd(xh: f64, xl: f64, yh: f64, yl: f64, e: &mut f64) -> f64 {
    let mut sl = 0.0;
    let sh = if xh.abs() > yh.abs() {
        fasttwosum(xh, yh, &mut sl)
    } else {
        fasttwosum(yh, xh, &mut sl)
    };
    *e = (xl + yl) + sl;
    sh
}

#[inline(always)]
fn muldd2<const HW: bool>(xh: f64, xl: f64, ch: f64, cl: f64, l: &mut f64) -> f64 {
    let ahhh = ch * xh;
    *l = (ch * xl + cl * xh) + mul_err::<HW>(ch, xh, ahhh);
    ahhh
}

#[inline(always)]
fn mulddd2<const HW: bool>(x: f64, ch: f64, cl: f64, l: &mut f64) -> f64 {
    let ahhh = ch * x;
    *l = cl * x + mul_err::<HW>(ch, x, ahhh);
    ahhh
}

#[inline(always)]
fn polydd2<const HW: bool>(xh: f64, xl: f64, n: usize, c: &[[f64; 2]], l: &mut f64) -> f64 {
    let mut i = n - 1;
    let mut cl = 0.0;
    let mut ch = fasttwosum(c[i][0], *l, &mut cl);
    cl += c[i][1];
    while i > 0 {
        i -= 1;
        ch = muldd2::<HW>(xh, xl, ch, cl, &mut cl);
        ch = fastsum(c[i][0], c[i][1], ch, cl, &mut cl);
    }
    *l = cl;
    ch
}

#[inline(always)]
fn polyddd<const HW: bool>(x: f64, n: usize, c: &[[f64; 2]], l: &mut f64) -> f64 {
    let mut i = n - 1;
    let mut cl = 0.0;
    let mut ch = fasttwosum(c[i][0], *l, &mut cl);
    cl += c[i][1];
    while i > 0 {
        i -= 1;
        ch = mulddd2::<HW>(x, ch, cl, &mut cl);
        ch = sumdd(c[i][0], c[i][1], ch, cl, &mut cl);
    }
    *l = cl;
    ch
}

/// The degree-4 case of `polydddfst` (c0 + c1 z + ... + (c4 + l) z^4 with
/// double-double coefficients), as a Horner scheme in z^2 over the pairs
/// c0 + c1 z and c2 + c3 z: two dependent double-double steps instead of
/// four. The callers' coefficients (LGAMMA_CH over their z ranges) satisfy
/// |c_i| > 1.5 |c_{i+1} z|, and each pair exceeds the rest by a factor 5, so
/// every fast sum is exact; the double-double rounding errors (~2^-100) stay
/// far below the callers' error bounds (~2^-63).
#[inline(always)]
fn polydd5_pairs<const HW: bool>(z: f64, c: &[[f64; 2]], l: &mut f64) -> f64 {
    let z2h = z * z;
    let z2l = square_err_approx::<HW>(z, z2h);
    let mut t = 0.0;
    let p1 = mulddd2::<HW>(z, c[1][0], c[1][1], &mut t);
    let mut e0l = 0.0;
    let e0h = fastsum(c[0][0], c[0][1], p1, t, &mut e0l);
    let p3 = mulddd2::<HW>(z, c[3][0], c[3][1], &mut t);
    let mut e2l = 0.0;
    let e2h = fastsum(c[2][0], c[2][1], p3, t, &mut e2l);
    let mut e4l = 0.0;
    let e4h = fasttwosum(c[4][0], *l, &mut e4l);
    e4l += c[4][1];
    let m = muldd2::<HW>(e4h, e4l, z2h, z2l, &mut t);
    let mut rl = 0.0;
    let rh = fastsum(e2h, e2l, m, t, &mut rl);
    let m = muldd2::<HW>(rh, rl, z2h, z2l, &mut t);
    fastsum(e0h, e0l, m, t, l)
}

#[inline(always)]
fn polydddfst<const HW: bool>(x: f64, n: usize, c: &[[f64; 2]], l: &mut f64) -> f64 {
    let mut i = n - 1;
    let mut cl = 0.0;
    let mut ch = fasttwosum(c[i][0], *l, &mut cl);
    cl += c[i][1];
    while i > 0 {
        i -= 1;
        ch = mulddd2::<HW>(x, ch, cl, &mut cl);
        ch = fastsum(c[i][0], c[i][1], ch, cl, &mut cl);
    }
    *l = cl;
    ch
}

#[inline(always)]
fn polyd(x: f64, n: usize, c: &[[f64; 2]]) -> f64 {
    let mut i = n - 1;
    let mut ch = c[i][0];
    while i > 0 {
        i -= 1;
        ch = c[i][0] + x * ch;
    }
    ch
}

#[inline(never)]
fn as_lgamma_database(x: f64, mut f: f64) -> f64 {
    let mut a: i32 = 0;
    let mut b: i32 = (LGAMMA_DB.len() as i32) - 1;
    let mut m = (a + b) / 2;
    while a <= b {
        let v = LGAMMA_DB[m as usize][0];
        if v < x {
            a = m + 1;
        } else if v == x {
            let row = LGAMMA_DB[m as usize];
            f = row[1] + row[2];
            break;
        } else {
            b = m - 1;
        }
        m = (a + b) / 2;
    }
    f
}

#[inline(always)]
fn logd_reduce<const HW: bool>(x: f64) -> (f64, usize, usize, f64, f64, f64, f64) {
    let mut t = x.to_bits();
    let mut ex = (t >> 52) as i32;
    if ex == 0 {
        let k = t.leading_zeros() as i32;
        t <<= (k - 11) as u32;
        ex -= k - 12;
    }
    let e = ex - 0x3ff;
    t &= (!0u64) >> 12;
    let ed = e as f64;
    let i = (t >> (52 - 5)) as usize;
    let d = t & ((!0u64) >> 17);
    let c1_term = (LOG_B[i].c1 as i64).wrapping_mul((d >> 16) as i64) as u64;
    let j = t
        .wrapping_add((LOG_B[i].c0 as u64) << 33)
        .wrapping_add(c1_term)
        >> (52 - 10);
    t |= (0x3ffu64) << 52;
    let i1 = (j >> 5) as usize;
    let i2 = (j & 0x1f) as usize;
    let r = LOG_R1[i1] * LOG_R2[i2];
    let tf = f64::from_bits(t);
    let o = r * tf;
    let dxl = mul_err::<HW>(r, tf, o);
    let dxh = o - 1.0;
    (ed, i1, i2, r, tf, dxh, dxl)
}

fn as_logd<const HW: bool>(x: f64, l: &mut f64) -> f64 {
    let (ed, i1, i2, r, tf, dxh, dxl) = logd_reduce::<HW>(x);
    // r tf - 1 rounded once: o - 1 is exact (o is near 1), so without FMA
    // dxh + dxl is the same single rounding of the same exact value.
    let dx = if HW {
        fma_t::<HW>(r, tf, -1.0)
    } else {
        dxh + dxl
    };
    let dx2 = dx * dx;
    let f = dx2 * ((LOG_C[0] + dx * LOG_C[1]) + dx2 * (LOG_C[2] + dx * LOG_C[3]));
    let lt = (LOG_L1[i1][1] + LOG_L2[i2][1]) + ed * f64::from_bits(0x3fe62e42fef80000);
    let lh = lt + dxh;
    let mut ll = (lt - lh) + dxh;
    ll += (LOG_L1[i1][0] + LOG_L2[i2][0]) + f64::from_bits(0x3db1cf79abc9e3b4) * ed + dxl;
    ll += f;
    *l = ll;
    lh
}

fn as_logd_accurate<const HW: bool>(x: f64, l: &mut f64, l2: &mut f64) -> f64 {
    let (ed, i1, i2, _, _, mut dxh, dxl) = logd_reduce::<HW>(x);

    let mut dxl2 = 0.0;
    dxh = fasttwosum(dxh, dxl, &mut dxl2);
    let mut fl = dxh * (LOG_C_ACC[6][0] + dxh * (LOG_C_ACC[7][0] + dxh * LOG_C_ACC[8][0]));
    let mut fh = polydd2::<HW>(dxh, dxl2, 6, &LOG_C_ACC, &mut fl);
    fh = muldd2::<HW>(dxh, dxl2, fh, fl, &mut fl);

    let s2 = LOG_H1[i1][2] + LOG_H2[i2][2];
    let s1 = LOG_H1[i1][1] + LOG_H2[i2][1];
    let s0 = LOG_H1[i1][0] + LOG_H2[i2][0];

    let mut l0 = f64::from_bits(0x3fe62e42fefa3800) * ed;
    let mut l1 = f64::from_bits(0x3d2ef35793c76000) * ed;
    let mut l2v = f64::from_bits(0x3a8cc01f97b57a08) * ed;

    l0 += s2;
    l1 = sumdd(l1, l2v, s1, s0, &mut l2v);
    l1 = sumdd(l1, l2v, fh, fl, &mut l2v);

    l0 = fasttwosum(l0, l1, &mut l1);
    l1 = fasttwosum(l1, l2v, &mut l2v);

    *l = l1;
    *l2 = l2v;
    l0
}
#[inline(never)]
fn as_sinpipid<const HW: bool>(mut x: f64, l: &mut f64) -> f64 {
    x -= 0.5;
    let ax = x.abs();
    let sx = ax * 128.0;
    let ix = roundeven_finite(sx);
    let ky = ix as i32;
    let kx = 64 - ky;
    if kx < 2 {
        let z = 0.5 - ax;
        let z2 = z * z;
        let z2l = square_err_approx::<HW>(z, z2);
        let mut fl = z2 * (SINPID_CL_NEAR[0] + z2 * (SINPID_CL_NEAR[1] + z2 * SINPID_CL_NEAR[2]));
        let mut e = 0.0;
        let mut fh = fasttwosum(SINPID_C_NEAR[0], fl, &mut fl);
        fl += SINPID_C_NEAR[1];
        fh = muldd2::<HW>(z2, z2l, fh, fl, &mut fl);
        fh = mulddd2::<HW>(z, fh, fl, &mut fl);
        fh = fasttwosum(z, fh, &mut e);
        fl += e;
        *l = fl;
        return fh;
    }

    let d = ix - sx;
    let d2 = d * d;

    let mut sh = STPI[kx as usize][1];
    let sl = STPI[kx as usize][0];
    let mut ch = STPI[ky as usize][1];
    let mut cl = STPI[ky as usize][0];

    let c0 = f64::from_bits(0xbbd692b66e3cf6e8);
    let s0 = f64::from_bits(0x3c31a624b88c9448);

    let p = d2 * (SINPID_C_COEFF[1] + d2 * (SINPID_C_COEFF[2] + d2 * SINPID_C_COEFF[3]));
    let q = d2 * (SINPID_S_COEFF[1] + d2 * (SINPID_S_COEFF[2] + d2 * SINPID_S_COEFF[3]));

    let mut ql = 0.0;
    let qh = fasttwosum(SINPID_S_COEFF[0], q, &mut ql);
    ql += s0;
    ch = muldd2::<HW>(qh, ql, ch, cl, &mut cl);
    let mut tl = 0.0;
    let mut th = fasttwosum(SINPID_C_COEFF[0], p, &mut tl);
    tl += c0;
    th = mulddd2::<HW>(d, th, tl, &mut tl);
    let mut pl = 0.0;
    let ph = muldd2::<HW>(th, tl, sh, sl, &mut pl);
    ch = fastsum(ch, cl, ph, pl, &mut cl);
    ch = mulddd2::<HW>(d, ch, cl, &mut cl);
    sh = fastsum(sh, sl, ch, cl, l);
    sh
}

#[inline(never)]
fn as_sinpipid_accurate<const HW: bool>(mut x: f64, l: &mut f64) -> f64 {
    x -= 0.5;
    x = x.abs();
    x *= 128.0;
    let ix = roundeven_finite(x);
    let d = ix - x;
    let ky = ix as i32;
    let kx = 64 - ky;

    let mut sh = STPI[kx as usize][1];
    let sl = STPI[kx as usize][0];
    let mut ch = STPI[ky as usize][1];
    let mut cl = STPI[ky as usize][0];

    let d2h = d * d;
    let d2l = square_err_approx::<HW>(d, d2h);
    let mut pl = 0.0;
    let mut ph = polydd2::<HW>(d2h, d2l, SINPID_ACC_C.len(), &SINPID_ACC_C, &mut pl);
    let mut ql = 0.0;
    let mut qh = polydd2::<HW>(d2h, d2l, SINPID_ACC_S.len(), &SINPID_ACC_S, &mut ql);

    ph = mulddd2::<HW>(d, ph, pl, &mut pl);
    ph = muldd2::<HW>(sh, sl, ph, pl, &mut pl);
    qh = muldd2::<HW>(ch, cl, qh, ql, &mut ql);

    ch = fastsum(qh, ql, ph, pl, &mut cl);
    ch = mulddd2::<HW>(d, ch, cl, &mut cl);
    sh = fastsum(sh, sl, ch, cl, l);
    sh
}

#[inline(never)]
fn as_lgamma_asym<const HW: bool>(xh: f64, xl: &mut f64) -> f64 {
    let zh = 1.0 / xh;
    let dz = *xl * zh;
    let zl = (residual::<HW>(zh, xh, 1.0) - dz) * zh;
    let mut ll = 0.0;
    let mut lh = as_logd::<HW>(xh, &mut ll);
    ll += dz;
    lh = muldd2::<HW>(xh - 0.5, *xl, lh - 1.0, ll, &mut ll);
    let mut z2l = 0.0;
    let z2h = muldd2::<HW>(zh, zl, zh, zl, &mut z2l);
    let x2 = z2h * z2h;
    let mut fh;
    let mut fl;
    if xh > 11.5 {
        let c = &LGAMMA_ASYM_C_BIG;
        lh = fastsum(lh, ll, c[0][0], c[0][1], &mut ll);
        let q0 = c[2][0] + z2h * c[3][0];
        let q2 = c[4][0] + z2h * c[5][0];
        let q4 = c[6][0] + z2h * c[7][0];
        fl = z2h * (q0 + x2 * (q2 + x2 * q4));
        fh = polydd2::<HW>(z2h, z2l, 1, &c[1..], &mut fl);
    } else {
        let c = &LGAMMA_ASYM_C_SMALL;
        lh = fastsum(lh, ll, c[0][0], c[0][1], &mut ll);
        let x4 = x2 * x2;
        let q0 = c[3][0] + z2h * c[4][0];
        let q2 = c[5][0] + z2h * c[6][0];
        let q4 = c[7][0] + z2h * c[8][0];
        let q6 = c[9][0] + z2h * c[10][0];
        let q8 = c[11][0] + z2h * c[12][0];
        let q4 = q4 + x2 * (q6 + x2 * q8);
        let q0 = q0 + x2 * q2 + x4 * q4;
        fl = z2h * q0;
        fh = polydd2::<HW>(z2h, z2l, 2, &c[1..], &mut fl);
    }
    fh = muldd2::<HW>(zh, zl, fh, fl, &mut fl);
    fastsum(lh, ll, fh, fl, xl)
}

#[inline(never)]
fn as_lgamma_asym_accurate<const HW: bool>(xh: f64, xl: &mut f64, e: &mut f64) -> f64 {
    let mut l2 = 0.0;
    let mut l1 = 0.0;
    let mut l0 = as_logd_accurate::<HW>(xh, &mut l1, &mut l2);
    let mut l0x: f64;
    let mut l1x: f64;
    let mut l2x: f64;

    if xh < f64::from_bits(0x47b0000000000000) {
        // 0x1p124
        let zh = 1.0 / xh;
        let dz = *xl * zh;
        let zl = (residual::<HW>(zh, xh, 1.0) - dz) * zh;
        if *xl != 0.0 {
            let mut dl2 = 0.0;
            let dl1 = mulddd2::<HW>(*xl, zh, residual::<HW>(zh, xh, 1.0) * zh, &mut dl2);
            dl2 -= dl1 * dl1 * 0.5;
            l1 = sumdd(l1, l2, dl1, dl2, &mut l2);
        }

        let (wh, wl) = if ((xh).to_bits() >> 52) > (0x3ff + 51) {
            (xh, *xl - 0.5)
        } else {
            (xh - 0.5, *xl)
        };
        l0 -= 1.0;

        l0x = l0 * wh;
        let l0xl = mul_err::<HW>(l0, wh, l0x);
        l1x = l1 * wh;
        let l1xl = mul_err::<HW>(l1, wh, l1x);
        l2x = l2 * wh;

        l1x = sumdd(l1x, l2x, l0xl, l1xl, &mut l2x);
        l1x = sumdd(l1x, l2x, l0 * wl, l1 * wl, &mut l2x);

        let mut z2l = 0.0;
        let z2h = muldd2::<HW>(zh, zl, zh, zl, &mut z2l);
        let table: &[[f64; 2]] = if xh >= 48.0 {
            &LGAMMA_ASYM_ACC_C1
        } else if xh >= 14.5 {
            &LGAMMA_ASYM_ACC_C2
        } else {
            &LGAMMA_ASYM_ACC_C3
        };
        l1x = sumdd(l1x, l2x, table[0][0], table[0][1], &mut l2x);
        let mut fl = 0.0;
        let mut fh = polydd2::<HW>(z2h, z2l, table.len() - 1, &table[1..], &mut fl);
        fh = muldd2::<HW>(zh, zl, fh, fl, &mut fl);
        l1x = sumdd(l1x, l2x, fh, fl, &mut l2x);
        l0x = fasttwosum(l0x, l1x, &mut l1x);
        l1x = fasttwosum(l1x, l2x, &mut l2x);
    } else {
        let wl = *xl - 0.5;
        l0 -= 1.0;
        // xh >= 2^120 (up to 2^1014).
        l0x = l0 * xh;
        let l0xl = mul_err::<HW>(l0, xh, l0x);
        l1x = l1 * xh;
        let l1xl = mul_err::<HW>(l1, xh, l1x);
        l2x = l2 * xh;
        l1x = sumdd(l1x, l2x, l0xl, l1xl, &mut l2x);
        l1x = sumdd(l1x, l2x, l0 * wl, l1 * wl, &mut l2x);
    }

    *xl = l1x;
    *e = l2x;
    l0x
}

/// eh em1 + el, the low part of (eh + el)(1 + em1) for |em1| < ~2^-16 and
/// eh >= 2^-940. Without FMA eh em1 is rounded separately (at most ~2^-69
/// relative to eh, against exp_dd's ~2^-62) and dropped for |em1| < 2^-80
/// (below 2^-80 relative), where it could underflow and raise a spurious
/// UNDERFLOW.
#[inline(always)]
fn exp_l_corr<const HW: bool>(eh: f64, em1: f64, el: f64) -> f64 {
    if !HW && em1.abs() < f64::from_bits(0x3af0_0000_0000_0000) {
        return el;
    }
    mla::<HW>(eh, em1, el)
}

#[inline(always)]
fn exp_dd_parts<const HW: bool>(h: f64, l: f64) -> (f64, f64) {
    if (-650.0..=709.79).contains(&h) {
        // e^h as a double-double (relative error ~2^-60) times e^l. A rounded
        // exp(h) here would leave its 0.5 ULP error uncompensated (tgamma
        // reached 1.4 ULP). l is not necessarily tiny (lgamma's split can
        // leave |l| ~ 1e-5), so e^l - 1 needs a real expm1. e^h is formed as
        // 2 * (e^h / 2), which is exact and keeps exp_dd's scale finite up to
        // the overflow threshold and slightly past it (h up to 709.79, for
        // results just below DBL_MAX once e^l < 1 is applied; doubling last
        // overflows only when the result does). h >= -650 keeps the low part
        // normal (no spurious UNDERFLOW). Smaller results go through
        // exp_dd_sum_tiny_safe.
        let (eh, el) = super::exp::exp_dd_scaled::<HW>(h, -1);
        let em1 = expm1(l);
        let mut lo = 0.0;
        let hi = fasttwosum(eh, exp_l_corr::<HW>(eh, em1, el), &mut lo);
        return (2.0 * hi, 2.0 * lo);
    }
    // Overflow (or NaN): no double-double needed.
    let eh = exp(h);
    if !eh.is_finite() || l == 0.0 {
        return (eh, 0.0);
    }
    let em1 = expm1(l);
    let ch = 1.0 + em1;
    let cl = em1 - (ch - 1.0);
    // eh may be subnormal (or huge), outside Dekker's range: muldd2 with
    // the exact error kept fused.
    let ph = ch * eh;
    let pl = cl * eh + fma_t::<HW>(ch, eh, -ph);
    (ph, pl)
}

/// Signed `exp(h + l)` rounded to one double, without the spurious UNDERFLOW that
/// `exp_dd_parts(h, l)` + sum raises for tiny normal results (its low-order
/// product is ~2^-53 below the result and becomes subnormal). For results in
/// [2^-1022, 2^-900) the product is formed scaled up by 2^200 (exact, on the
/// bits); the final scaling back is exact because the result is normal.
#[inline]
fn exp_dd_sum_tiny_safe<const HW: bool>(h: f64, l: f64, negative: bool) -> f64 {
    if h < -745.2 {
        // Even after adding l, the magnitude is below half a subnormal ULP.
        return super::underflow(negative);
    }
    if h < -650.0 {
        // Result below ~5e-283: form e^(h + l) * 2^200 as a double-double
        // (all parts normal) and scale back with a single rounding.
        let (eh, el) = super::exp::exp_dd_scaled::<HW>(h, 200);
        let sign = if negative { -1.0 } else { 1.0 };
        let correction = exp_l_corr::<HW>(eh, expm1(l), el);
        let mut sl = 0.0;
        let sh = fasttwosum(sign * eh, sign * correction, &mut sl);
        if sh.abs() > TWO_POW_M822
            || (sh.abs() == TWO_POW_M822 && (sl == 0.0 || (sh < 0.0) == (sl < 0.0)))
        {
            // Normal result: scaling back is exact.
            return sh * TWO_POW_M200;
        }
        // Subnormal result: round sh + sl to a multiple of 2^-874 (2^-1074
        // after scaling) once, instead of rounding sh to 53 bits and then
        // again to the subnormal grid. The signed shift has spacing 1,
        // and the low part resolves any rounding boundary.
        let nh = sh * TWO_POW_874;
        let nl = sl * TWO_POW_874;
        let shift = sign * ROUND_INT_SHIFT;
        let mut k = (nh + shift) - shift;
        let d = nh - k;
        let mode = rounding_mode();
        if mode == Rounding::Nearest {
            if d == 0.5 && nl > 0.0 {
                k += 1.0;
            } else if d == -0.5 && nl < 0.0 {
                k -= 1.0;
            }
        } else {
            let upward = mode == Rounding::Up || (mode == Rounding::TowardZero && negative);
            let step = if upward { -1.0 } else { 1.0 };
            let residual = step * (d + nl);
            if residual < 0.0 {
                k -= step;
            } else if residual >= 1.0 {
                k += step;
            }
        }
        if k.abs() < ROUND_INT_SHIFT || !cfg!(any(target_arch = "x86", target_arch = "x86_64")) {
            raise_underflow();
        }
        // The product is exact. Preserve the sign if k rounded to zero.
        return copysign(k * f64::from_bits(1), sign);
    }
    let (ph, pl) = exp_dd_parts::<HW>(h, l);
    signed_sum(ph, pl, u64::from(negative) << 63)
}

const TGAMMA_EPS: f64 = f64::from_bits(0x3b92e3b40a0e9b4f);
const TGAMMA_EPS_BIG: f64 = f64::from_bits(0x3ba2e3b40a0e9b4f);
const TGAMMA_EPS_BIG2: f64 = f64::from_bits(0x3b66aad80c11872c);

const TWO_POW_M60: f64 = f64::from_bits(0x3c30_0000_0000_0000);
const TWO_POW_M110: f64 = f64::from_bits(0x3910_0000_0000_0000);
const TWO_POW_M200: f64 = f64::from_bits(0x3370_0000_0000_0000);
const TWO_POW_M822: f64 = f64::from_bits(0x0c90_0000_0000_0000);
const TWO_POW_874: f64 = f64::from_bits(0x7690_0000_0000_0000);
/// 2^52: adding and subtracting it rounds a value in [0, 2^52) to an integer
/// (the sum lies in [2^52, 2^53), where the spacing is exactly 1).
const ROUND_INT_SHIFT: f64 = 4_503_599_627_370_496.0;
const TWO_POW_M900: f64 = f64::from_bits(0x07b0_0000_0000_0000);
const EULER_GAMMA: f64 = 0.577_215_664_901_532_9;

#[inline(always)]
fn tgamma_fast<const HW: bool>(x: f64) -> Option<f64> {
    let ax = x.abs();
    if ax < TWO_POW_M60 {
        // Gamma(x) = 1/x - gamma_E + O(x); the O(x) term is below 2^-120
        // relative to the result. Handling this separately keeps x * x (and
        // the polynomial below) from raising a spurious UNDERFLOW.
        let fh = 1.0 / x;
        if fh.is_infinite() || ax <= f64::from_bits(1 << 50) {
            // |x| <= 2^-1024: the reciprocal provides the range result.
            return Some(fh);
        }
        if ax < TWO_POW_M110 {
            // For a non-power of two, the odd significand of x is at most
            // 53 bits. On the normalized reciprocal grid the reciprocal
            // is at least 2^-106 from a boundary or midpoint. The gamma
            // correction is too small to change that rounding.
            let fraction = ax.to_bits() & ((1u64 << 52) - 1);
            let power_of_two = if ax < f64::MIN_POSITIVE {
                fraction.is_power_of_two()
            } else {
                fraction == 0
            };
            return Some(if power_of_two { fh - EULER_GAMMA } else { fh });
        }
        // 1 - fh * x is exact, so fl recovers 1/x - fh to working precision.
        let fl = residual::<HW>(fh, x, 1.0) * fh;
        return gamma_interval(fh, fl - EULER_GAMMA, 0.0);
    }
    if ax < 0.25 {
        let x2 = x * x;
        let x4 = x2 * x2;
        let mut c0 = TGAMMA_SMALL_C[0]
            + x * TGAMMA_SMALL_C[1]
            + x2 * (TGAMMA_SMALL_C[2] + x * TGAMMA_SMALL_C[3]);
        let c4 = TGAMMA_SMALL_C[4]
            + x * TGAMMA_SMALL_C[5]
            + x2 * (TGAMMA_SMALL_C[6] + x * TGAMMA_SMALL_C[7]);
        c0 += x4 * c4;

        let mut cl = x * c0;
        let ch = polyddd::<HW>(x, TGAMMA_SMALL_CC.len(), &TGAMMA_SMALL_CC, &mut cl);
        let mut fh = 1.0 / x;
        let dh = residual::<HW>(fh, x, 1.0);
        let mut fl = dh * fh;
        // dh - fl x: dh - RN(fl x) is exact (Sterbenz), so `residual` rounds
        // the exact value once, as the fused form does.
        let mut fll = residual::<HW>(fl, x, dh) * fh;
        fl = sumdd(fl, fll, ch, cl, &mut fll);
        fl = twosum(fl, fll, &mut fll);
        fh = fasttwosum(fh, fl, &mut fl);
        fl = fasttwosum(fl, fll, &mut fll);
        if let Some(value) = directed_gamma_interval(fh, fl + fll) {
            return Some(value);
        }
        if !rounds_to_nearest() {
            return None;
        }
        let mut et = 0.0;
        fasttwosum(fh, 2.0 * fl, &mut et);
        if et == 0.0 {
            let bump = f64::from_bits(0x3cb0000000000000);
            if copysign(1.0, fl) * copysign(1.0, fll) > 0.0 {
                fl *= 1.0 + bump;
            } else {
                fl *= 1.0 - bump;
            }
        }
        return Some(fh + fl);
    }

    if x >= f64::from_bits(0x406573fae561f648) {
        return Some(super::overflow(false));
    }

    let fx = floor(x);
    if fx == x {
        // A positive integer (tgamma_impl has handled zeros and poles).
        let n = x as i64;
        if n <= 23 {
            let mut acc: u128 = 1;
            for i in 2..n {
                acc *= i as u128;
            }
            return Some(acc as f64);
        }
        let mut hi = 1.0;
        let mut lo = 0.0;
        let mut x0 = 1.0;
        for _ in 1..n {
            let mut l = 0.0;
            hi = mulddd2::<HW>(x0, hi, lo, &mut l);
            lo = l;
            x0 += 1.0;
        }
        return gamma_interval(hi, lo, 0.0);
    }

    if x < -3.0 {
        let mut ll = 0.0;
        let lh = as_lgamma_asym::<HW>(fasttwosum(-x, 1.0, &mut ll), &mut ll);
        if lh > 709.0 {
            // Gamma(1 - x) overflows (x < ~-170): exp would return inf and the
            // products below inf - inf, raising spurious OVERFLOW/INVALID. The
            // slow path computes these via lgamma(x) directly.
            return None;
        }
        let (yh, yl) = exp_dd_parts::<HW>(lh, ll);
        let mut sl = 0.0;
        let sh = sinpi_parts::<HW>(x, &mut sl);
        let mut pl = 0.0;
        let ph = muldd2::<HW>(sh, sl, yh, yl, &mut pl);
        let rh = 1.0 / ph;
        if rh.abs() < f64::from_bits(0x0490_0000_0000_0000) {
            // |result| < 2^-950: the error bound below (~1e-20 * rh) and the
            // low parts would underflow and raise a spurious UNDERFLOW even
            // for normal results; let the slow path handle these.
            return None;
        }
        let rl = (residual::<HW>(rh, ph, 1.0) - pl * rh) * rh;
        let eps =
            rh * (f64::from_bits(0x3bbeb2049057bc61) - x * f64::from_bits(0x3b661019f74442b7));
        return gamma_interval(rh, rl, eps);
    }

    if x > 4.0 {
        let mut ll = 0.0;
        let lh = as_lgamma_asym::<HW>(x, &mut ll);
        let (yh, yl) = exp_dd_parts::<HW>(lh, ll);
        let eps = yh * (TGAMMA_EPS_BIG + x * TGAMMA_EPS_BIG2);
        return gamma_interval(yh, yl, eps);
    }

    let z = x;
    let m = z - f64::from_bits(0x400c000000000000);
    let i = roundeven_finite(m);
    let d = z - (i + f64::from_bits(0x400c000000000000));
    let d2 = d * d;
    let d4 = d2 * d2;
    let mut fl = d
        * ((TGAMMA_C[10] + d * TGAMMA_C[11])
            + d2 * (TGAMMA_C[12] + d * TGAMMA_C[13])
            + d4 * ((TGAMMA_C[14] + d * TGAMMA_C[15]) + d2 * (TGAMMA_C[16] + d * TGAMMA_C[17])));
    let mut fh = polyddd::<HW>(d, 10, &TGAMMA_CC, &mut fl);
    let jm = i.abs() as i32;
    let mut wh = 1.0;
    let mut wl = 0.0;
    let mut xph = z;
    let mut xpl = 0.0;
    if jm != 0 {
        wh = xph;
        for _ in 1..jm {
            let mut l = 0.0;
            if xph.abs() > 1.0 {
                xph = fasttwosum(xph, 1.0, &mut l);
            } else {
                xph = fasttwosum(1.0, xph, &mut l);
            }
            xpl += l;
            wh = muldd2::<HW>(xph, xpl, wh, wl, &mut wl);
        }
    }
    let rh = 1.0 / wh;
    let rl = (residual::<HW>(rh, wh, 1.0) - wl * rh) * rh;
    fh = muldd2::<HW>(rh, rl, fh, fl, &mut fl);
    let eps = fh * TGAMMA_EPS;
    gamma_interval(fh, fl, eps)
}

#[inline(always)]
fn gamma_interval(hi: f64, lo: f64, eps: f64) -> Option<f64> {
    directed_gamma_interval(hi, lo).or_else(|| {
        if rounds_to_nearest() {
            gamma_bounds(hi, lo, eps)
        } else {
            None
        }
    })
}

#[inline(always)]
fn directed_gamma_interval(hi: f64, lo: f64) -> Option<f64> {
    // Allow for the directed errors in the polynomial and its corrections.
    let wide = hi.abs() * f64::from_bits(0x3c60_0000_0000_0000); // 2^-57
    gamma_bounds(hi, lo, wide)
}

#[inline(always)]
fn gamma_bounds(hi: f64, lo: f64, eps: f64) -> Option<f64> {
    let ub = hi + (lo + eps);
    let lb = hi + (lo - eps);
    if ub == lb {
        return Some(ub);
    }
    None
}

#[inline(always)]
fn sinpi_parts<const HW: bool>(x: f64, sl: &mut f64) -> f64 {
    let k = floor(x);
    let phi = x - k;
    let sh = as_sinpipid_accurate::<HW>(phi, sl);
    if ((k as i64) & 1) != 0 {
        *sl = -*sl;
        return -sh;
    }
    sh
}

/// sqrt(pi) = Gamma(1/2) as a double-double.
const SQRT_PI_HI: f64 = f64::from_bits(0x3ffc5bf891b4ef6b);
const SQRT_PI_LO: f64 = f64::from_bits(0xbc9618f13eb7ca89);

#[inline(always)]
fn tgamma_quarter<const HW: bool>(x: f64, frac: f64) -> f64 {
    let (hi, lo) = tgamma_quarter_dd::<HW>(x, frac);
    hi + lo
}

/// Gamma(x) for x = n + frac, frac in {1/4, 1/2, 3/4}, as a double-double:
/// Gamma(frac) times (or divided by) the factors frac + i in double-double.
#[inline(always)]
fn tgamma_quarter_dd<const HW: bool>(x: f64, frac: f64) -> (f64, f64) {
    let (base, mut hi, mut lo) = if frac == 0.25 {
        (
            0.25,
            f64::from_bits(0x400d013fc47eeeea), // gamma(1/4)
            f64::from_bits(0x3c9e6ce29429451b),
        )
    } else if frac == 0.5 {
        (0.5, SQRT_PI_HI, SQRT_PI_LO)
    } else {
        (
            0.75,
            f64::from_bits(0x3ff39b4e8b50f62c), // gamma(3/4)
            f64::from_bits(0x3c43d7a9256698c6),
        )
    };
    let n = rint(x - base) as i32;
    if n >= 0 {
        for i in 0..n {
            let mut l = 0.0;
            hi = mulddd2::<HW>(base + i as f64, hi, lo, &mut l);
            lo = l;
        }
    } else {
        for k in 1..=(-n) {
            let d = base - k as f64;
            let inv = 1.0 / d;
            // 1/d - inv = (1 - inv d) / d, with 1 - inv d exact.
            let inv_err = residual::<HW>(inv, d, 1.0) * inv;
            let mut l = 0.0;
            hi = muldd2::<HW>(hi, lo, inv, inv_err, &mut l);
            lo = l;
        }
    }
    (hi, lo)
}

#[inline(always)]
fn add_td(fh: &mut f64, fl: &mut f64, fll: &mut f64, lh: f64, ll: f64, lll: f64) {
    *fl = sumdd(*fl, *fll, ll, lll, fll);
    let mut lh_err = 0.0;
    *fh = twosum(*fh, lh, &mut lh_err);
    *fl = sumdd(*fl, *fll, lh_err, 0.0, fll);
}

#[inline(always)]
fn add_log_td<const HW: bool>(fh: &mut f64, fl: &mut f64, fll: &mut f64, arg: f64) {
    let mut lll = 0.0;
    let mut ll = 0.0;
    let lh = as_logd_accurate::<HW>(arg, &mut ll, &mut lll);
    add_td(fh, fl, fll, lh, ll, lll);
}

#[inline(always)]
fn sum_two_logs_td<const HW: bool>(a: f64, b: f64) -> (f64, f64, f64) {
    let mut l2ll = 0.0;
    let mut l2l = 0.0;
    let l2h = as_logd_accurate::<HW>(b, &mut l2l, &mut l2ll);
    let mut l1ll = 0.0;
    let mut l1l = 0.0;
    let l1h = as_logd_accurate::<HW>(a, &mut l1l, &mut l1ll);
    l1l = sumdd(l1l, l1ll, l2l, l2ll, &mut l1ll);
    let mut l2h_err = 0.0;
    let l1h2 = fasttwosum(l1h, l2h, &mut l2h_err);
    l1l = sumdd(l1l, l1ll, l2h_err, 0.0, &mut l1ll);
    (l1h2, l1l, l1ll)
}

#[inline(always)]
fn eval_lgamma_acc_block<const HW: bool>(
    sx: f64,
    x0: &[f64; 3],
    c: &[[f64; 2]],
    sc: f64,
    k: usize,
    fh: &mut f64,
    fl: &mut f64,
) {
    let mut zl = 0.0;
    let zh = fasttwosum(x0[0] + sx, x0[1], &mut zl);
    zl += x0[2];
    let sh = zh * sc;
    let sl = zl * sc;
    let n = c.len();
    *fl = sh * polyd(sh, k, &c[n - k..]);
    *fh = polydd2::<HW>(sh, sl, n - k, c, fl);
    *fh = muldd2::<HW>(zh, zl, *fh, *fl, fl);
}

#[inline(never)]
#[allow(unused_assignments)]
fn as_lgamma_accurate_dd<const HW: bool>(mut x: f64) -> (f64, f64) {
    let sx = x;
    let mut fh = 0.0;
    let mut fl = 0.0;
    let mut fll = 0.0;
    x = x.abs();

    if x < f64::from_bits(0x3ab0000000000000) {
        // 0x1p-100
        let mut lll = 0.0;
        let mut ll = 0.0;
        let lh = as_logd_accurate::<HW>(x, &mut ll, &mut lll);
        fh = -lh;
        fl = -ll;
        fll = -lll;
        fh = fasttwosum(fh, fl, &mut fl);
        fl = fasttwosum(fl, fll, &mut fll);
        let mut e = 0.0;
        fasttwosum(fh, 2.0 * fl, &mut e);
        if e == 0.0 && rounds_to_nearest() {
            fl *= 1.0 + copysign(f64::from_bits(0x3cb0000000000000), fl) * copysign(1.0, fll);
        }
    } else if x < f64::from_bits(0x3fd0000000000000) {
        // 0x1p-2
        fh = polydddfst::<HW>(sx, LGAMMA_C0.len(), &LGAMMA_C0, &mut fl);
        fh = mulddd2::<HW>(sx, fh, fl, &mut fl);
        let mut lll = 0.0;
        let mut ll = 0.0;
        let lh = as_logd_accurate::<HW>(x, &mut ll, &mut lll);
        fh = sumdd(fh, fl, -ll, -lll, &mut fl);
        fh = twosum(-lh, fh, &mut fll);
        fl = twosum(fll, fl, &mut fll);
        let mut e = 0.0;
        fasttwosum(fh, 2.0 * fl, &mut e);
        if e == 0.0 && rounds_to_nearest() {
            fl *= 1.0 + copysign(f64::from_bits(0x3cb0000000000000), fl) * copysign(1.0, fll);
        }
    } else {
        if (x - 0.5).abs() < f64::from_bits(0x3fd0000000000000) {
            // 0x1p-2
            fh = polydddfst::<HW>(x - 0.5, LGAMMA_B.len(), &LGAMMA_B, &mut fl);
            if sx > 0.0 {
                let mut lll = 0.0;
                let mut ll = 0.0;
                let lh = as_logd_accurate::<HW>(x, &mut ll, &mut lll);
                add_td(&mut fh, &mut fl, &mut fll, -lh, -ll, -lll);
            }
        } else if (x - 2.5).abs() < f64::from_bits(0x3fd0000000000000) {
            fh = polydddfst::<HW>(x - 2.5, LGAMMA_B.len(), &LGAMMA_B, &mut fl);
            add_log_td::<HW>(&mut fh, &mut fl, &mut fll, x - 1.0);
            if sx < 0.0 {
                add_log_td::<HW>(&mut fh, &mut fl, &mut fll, x);
            }
        } else if (x - 3.5).abs() < f64::from_bits(0x3fd0000000000000) {
            let (l1h2, l1l, l1ll) = sum_two_logs_td::<HW>(x - 1.0, x - 2.0);
            fh = polydddfst::<HW>(x - 3.5, LGAMMA_B.len(), &LGAMMA_B, &mut fl);
            add_td(&mut fh, &mut fl, &mut fll, l1h2, l1l, l1ll);
            if sx < 0.0 {
                add_log_td::<HW>(&mut fh, &mut fl, &mut fll, x);
            }
        } else if (x - 1.0).abs() < f64::from_bits(0x3fd0000000000000) {
            fh = polydddfst::<HW>(x - 1.0, LGAMMA_C0.len(), &LGAMMA_C0, &mut fl);
            fh = mulddd2::<HW>(x - 1.0, fh, fl, &mut fl);
            if sx < 0.0 {
                add_log_td::<HW>(&mut fh, &mut fl, &mut fll, x);
            }
        } else if (x - 1.5).abs() < f64::from_bits(0x3fd0000000000000) {
            fh = polydddfst::<HW>(x - 1.5, LGAMMA_B.len(), &LGAMMA_B, &mut fl);
            if sx < 0.0 {
                add_log_td::<HW>(&mut fh, &mut fl, &mut fll, x);
            }
        } else if (x - 2.0).abs() < f64::from_bits(0x3fd0000000000000) {
            let mut lll = 0.0;
            let mut ll = 0.0;
            let lh = as_logd_accurate::<HW>(x - 1.0, &mut ll, &mut lll);
            fh = polydddfst::<HW>(x - 2.0, LGAMMA_C0.len(), &LGAMMA_C0, &mut fl);
            fh = mulddd2::<HW>(x - 2.0, fh, fl, &mut fl);
            add_td(&mut fh, &mut fl, &mut fll, lh, ll, lll);
            if sx < 0.0 {
                add_log_td::<HW>(&mut fh, &mut fl, &mut fll, x);
            }
        } else if (x - 3.0).abs() < f64::from_bits(0x3fd0000000000000) {
            let (l1h2, l1l, l1ll) = sum_two_logs_td::<HW>(x - 1.0, x - 2.0);
            fh = polydddfst::<HW>(x - 3.0, LGAMMA_C0.len(), &LGAMMA_C0, &mut fl);
            fh = mulddd2::<HW>(x - 3.0, fh, fl, &mut fl);
            add_td(&mut fh, &mut fl, &mut fll, l1h2, l1l, l1ll);
            if sx < 0.0 {
                add_log_td::<HW>(&mut fh, &mut fl, &mut fll, x);
            }
        } else {
            if sx < 0.0 {
                let mut tmp = 0.0;
                x = fasttwosum(x, 1.0, &mut tmp);
                fl = tmp;
            }
            fh = as_lgamma_asym_accurate::<HW>(x, &mut fl, &mut fll);
        }

        if sx < 0.0 {
            let phi = if sx < -0.5 { sx - floor(sx) } else { -sx };
            let mut sl = 0.0;
            let sh = as_sinpipid_accurate::<HW>(phi, &mut sl);
            let mut lll = 0.0;
            let mut ll = 0.0;
            let lh = as_logd_accurate::<HW>(sh, &mut ll, &mut lll);
            ll += sl / sh + lll;
            add_td(&mut fh, &mut fl, &mut fll, lh, ll, 0.0);
            fh = -fh;
            fl = -fl;
            fll = -fll;
        }
        fh = fasttwosum(fh, fl, &mut fl);
        fl = fasttwosum(fl, fll, &mut fll);
        fh = fasttwosum(fh, fl, &mut fl);
        fl = fasttwosum(fl, fll, &mut fll);
        let mut e = 0.0;
        fasttwosum(fh, 2.0 * fl, &mut e);
        if e == 0.0 {
            let dfl = 1.0
                + copysign(f64::from_bits(0x3e50000000000000), fl)
                    * copysign(f64::from_bits(0x3e50000000000000), fll);
            fl *= dfl;
        }
    }

    if fh.abs() < f64::from_bits(0x3fd8000000000000) {
        let afh = fh.abs();
        for blk in &LGAMMA_ACC_BLOCKS {
            if afh < blk.fh_bound && sx > blk.sx_lo && sx < blk.sx_hi {
                eval_lgamma_acc_block::<HW>(sx, blk.x0, blk.c, blk.sc, blk.k, &mut fh, &mut fl);
                break;
            }
        }
    }

    let ft = (fl).to_bits().wrapping_add(2) & ((!0u64) >> 12);
    if ft <= 2 {
        return (as_lgamma_database(sx, fh + fl), 0.0);
    }
    (fh, fl)
}
#[inline(never)]
fn as_lgamma_accurate<const HW: bool>(x: f64) -> f64 {
    let (fh, fl) = as_lgamma_accurate_dd::<HW>(x);
    fh + fl
}
#[inline(always)]
fn lgamma_interval_idx(au: u32) -> usize {
    let ou = au - UBRD[0];
    let mut j = ((0x157ced865u64 - (ou as u64) * 0x150d) * (ou as u64) + 0x128000000000) >> 45;
    if au < UBRD[j as usize] {
        j -= 1;
    }
    j as usize
}

#[inline(always)]
fn eval_poly8_estrin(z: f64, q: &[f64; 8]) -> f64 {
    let z2 = z * z;
    let z4 = z2 * z2;
    let q0 = q[0] + z * q[1];
    let q2 = q[2] + z * q[3];
    let q4 = q[4] + z * q[5];
    let q6 = q[6] + z * q[7];
    z * ((q0 + z2 * q2) + z4 * (q4 + z2 * q6))
}

#[inline(never)]
#[allow(unused_assignments)]
fn ieee754_lgamma<const HW: bool>(x: f64) -> f64 {
    let t = (x).to_bits();
    let nx = t << 1;
    if nx >= 0xfeaea9b24f16a34c {
        // |x| >= 0x1.006df1bfac84ep+1015
        const LAST_FINITE_INPUT: u64 = 0x7f57_54d9_278b_51a7;
        if (LAST_FINITE_INPUT - 1..=LAST_FINITE_INPUT).contains(&t) {
            // Both results lie a fraction of an ULP below their
            // round-to-nearest values and above the midpoint.
            let hi = f64::from_bits(f64::MAX.to_bits() - (LAST_FINITE_INPUT - t));
            static QUARTER_ULP: f64 = f64::from_bits(0x7c80_0000_0000_0000);
            // SAFETY: a read of a valid static. Perform the subtraction
            // in the active mode at run time and raise INEXACT.
            return hi - unsafe { core::ptr::read_volatile(&QUARTER_ULP) };
        }
        if nx >= ((0x7ffu64) << 53) {
            if nx == ((0x7ffu64) << 53) {
                return x.abs();
            }
            return x + x;
        }
        if (t >> 63) != 0 {
            return div_by_zero(1.0);
        }
        return super::overflow(false);
    }

    let negative = t >> 63 != 0;
    let fx = if negative { floor(x) } else { 0.0 };
    if x == fx {
        return div_by_zero(1.0);
    }
    if x == 1.0 || x == 2.0 {
        return 0.0;
    }

    let mut au = (nx >> 38) as u32;
    let mut fh = 0.0;
    let mut fl = 0.0;
    let mut eps = 0.0;

    if au < UBRD[0] {
        // |x| < 0.5
        let mut ll = 0.0;
        let lh = as_logd::<HW>(x.abs(), &mut ll);
        if au < 0x1da0000 {
            // |x| < 0x1p-75
            fh = -lh;
            fl = -ll;
            eps = 1.5e-22;
        } else if au < 0x1fd0000 {
            // |x| < 0.03125
            fl = eval_poly8_estrin(x, &LGAMMA_SMALL_Q);
            fh = polydddfst::<HW>(x, LGAMMA_SMALL_C0.len(), &LGAMMA_SMALL_C0, &mut fl);
            fh = mulddd2::<HW>(x, fh, fl, &mut fl);
            fh = sumdd(-lh, -ll, fh, fl, &mut fl);
            eps = 1.5e-22;
        } else {
            // -0.5 < x < -0.03125 || 0.03125 < x < 0.5
            let mut xl = 0.0;
            let tf = fasttwosum(1.0, f64::from_bits(t), &mut xl);
            au = ((tf).to_bits() >> 37) as u32;
            let j = lgamma_interval_idx(au);
            let z = (tf - LGAMMA_OFFS[j]) + xl;
            fl = eval_poly8_estrin(z, &LGAMMA_CL[j]);
            fh = polydd5_pairs::<HW>(z, &LGAMMA_CH[j], &mut fl);
            if j == 4 {
                let z = -x;
                fh = mulddd2::<HW>(z, fh, fl, &mut fl);
            }
            eps = fh.abs() * 8.3e-20;
            fh = sumdd(-lh, -ll, fh, fl, &mut fl);
            eps += lh.abs() * 5e-22;
        }
    } else {
        let ax = x.abs();
        if au >= UBRD[19] {
            // |x| >= 8.29541
            // In this range the log kernel needs only one table index.
            // Keep the original extended log for reflection and huge x.
            let table_log = !negative && ax < 1_048_576.0;
            let (mut lh, mut ll) = if table_log {
                super::log::ln_table::<HW, true>(ax.to_bits())
            } else {
                let mut tail = 0.0;
                (as_logd::<HW>(ax, &mut tail), tail)
            };
            lh -= 1.0;
            if au >= 0x2198000 {
                if au >= 0x3fabaa6 {
                    let mut tmp = 0.0;
                    lh = fasttwosum(lh, ll, &mut tmp);
                    ll = tmp;
                }
                let hlh = lh * 0.5;
                lh = mulddd2::<HW>(ax, lh, ll, &mut ll);
                ll -= hlh;
            } else {
                lh = mulddd2::<HW>(ax - 0.5, lh, ll, &mut ll);
            }

            lh = fastsum(lh, ll, LGAMMA_ASYM_C[0][0], LGAMMA_ASYM_C[0][1], &mut ll);
            let correction = if ax < f64::from_bits(0x47b0000000000000) {
                // 0x1p124
                let zh = 1.0 / ax;
                let z2h = zh * zh;
                let z4h = z2h * z2h;
                let q0 = LGAMMA_ASYM_Q[0] + z2h * LGAMMA_ASYM_Q[1];
                let q2 = LGAMMA_ASYM_Q[2] + z2h * LGAMMA_ASYM_Q[3];
                let q4 = LGAMMA_ASYM_Q[4];
                zh * mla::<HW>(z2h, q0 + z4h * (q2 + z4h * q4), LGAMMA_ASYM_C[1][0])
            } else {
                0.0
            };
            fh = fastsum(lh, ll, correction, 0.0, &mut fl);
            // The first Stirling correction is about 1/(12x). Account for
            // rounding the reciprocal, the product, and the coefficient sum,
            // plus dropping the low coefficient. The higher polynomial
            // terms are below 2^-11 of the correction on this interval.
            eps = fh.abs() * 4.5e-20 + correction * 1.0e-15;
            if table_log {
                // Allow 2^-62 absolute log error for the reduced product,
                // polynomial and split table constants, amplified by x-1/2.
                eps += ax * f64::from_bits(0x3c10_0000_0000_0000);
            }
        } else {
            // x in [0.5, 8.29541]
            let j = lgamma_interval_idx(au);
            let z = ax - LGAMMA_OFFS[j];
            fl = eval_poly8_estrin(z, &LGAMMA_CL[j]);
            fh = polydd5_pairs::<HW>(z, &LGAMMA_CH[j], &mut fl);
            if j == 4 {
                let z = 1.0 - ax;
                fh = mulddd2::<HW>(z, fh, fl, &mut fl);
            }
            if j == 10 {
                let z = ax - 2.0;
                fh = mulddd2::<HW>(z, fh, fl, &mut fl);
            }
            eps = fh.abs() * 8.3e-20 + 1e-24;
        }

        if negative {
            let mut sl = 0.0;
            let sh = as_sinpipid::<HW>(x - fx, &mut sl);
            let sh = mulddd2::<HW>(-x, sh, sl, &mut sl);
            let mut ll = 0.0;
            let lh = as_logd::<HW>(sh, &mut ll);
            ll += sl / sh;
            fh = -sumdd(fh, fl, lh, ll, &mut fl);
            fl = -fl;
            eps += lh.abs() * 4e-22;
        }
    }

    let ub = fh + (fl + eps);
    let lb = fh + (fl - eps);
    if ub != lb {
        return as_lgamma_accurate::<HW>(x);
    }
    ub
}
/// Sign of `Gamma(x)` (`+1` or `-1`), matching glibc's `lgamma_r` `signgam`
/// convention without raising floating-point exceptions.
#[inline(always)]
fn lgamma_sign(x: f64) -> i32 {
    let bits = x.to_bits();
    if (bits >> 63) == 0 {
        return 1;
    }
    let ax = bits & !(1u64 << 63);
    if ax == 0 {
        // -0.0: Gamma(-0.0) = -inf, so glibc sets signgam = -1.
        return -1;
    }
    if ax >= (1075u64 << 52) {
        // |x| >= 2^52: negative integer (pole), -inf, or NaN.
        return 1;
    }
    let fx = floor(x);
    if x == fx {
        return 1;
    }
    // Negative non-integer: Gamma(x) < 0 on (-2k - 1, -2k), i.e. odd floor(x).
    if ((fx as i64) & 1) != 0 { -1 } else { 1 }
}

/// Natural logarithm of `|Gamma(x)|` together with the sign of `Gamma(x)`
/// (`+1` or `-1`).
///
/// At non-positive integers (`0, -1, -2, ...`), returns `+∞` and raises
/// `DIVBYZERO`. The sign matches glibc's `lgamma_r` (`-1` for `-0.0` and
/// negative non-integers with odd `floor(x)`, `+1` elsewhere).
#[inline]
pub fn lgamma_r(x: f64) -> (f64, i32) {
    (lgamma(x), lgamma_sign(x))
}

/// Natural logarithm of `|Gamma(x)|`.
///
/// At non-positive integers (`0, -1, -2, ...`), returns `+∞` and raises
/// `DIVBYZERO`. Use [`lgamma_r`] if the sign of `Gamma(x)` is also needed.
#[inline]
pub fn lgamma(x: f64) -> f64 {
    dispatch_fma!(lgamma_impl, lgamma_fma, x)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn lgamma_fma(x: f64) -> f64 {
    lgamma_impl::<true>(x)
}

#[inline(always)]
fn lgamma_impl<const HW: bool>(x: f64) -> f64 {
    ieee754_lgamma::<HW>(x)
}

#[inline(always)]
fn tgamma_slow<const HW: bool>(x: f64) -> f64 {
    // tgamma_impl has handled NaN, inf, zeros, poles and x <= -184.
    debug_assert!(x.is_finite() && (x > 0.0 || x != floor(x)));
    if x < 0.0 {
        let frac = x - floor(x);
        if x > -64.0 && frac == 0.5 {
            return tgamma_quarter::<HW>(x, 0.5);
        }
        // Reflection via Gamma(1 - x) only while that is finite (1 - x below
        // ~171.62); smaller quarter-integers (which returned NaN as inf/inf)
        // take the general path below.
        if (frac == 0.25 || frac == 0.5 || frac == 0.75) && x >= -170.5 {
            let mut sl = 0.0;
            let sh = sinpi_parts::<HW>(x, &mut sl);
            let (yh, yl) = tgamma_pos_dd::<HW>(1.0 - x);
            let mut pl = 0.0;
            let mut ph = muldd2::<HW>(sh, sl, yh, yl, &mut pl);
            // For tiny normal results, r * e (~2^-53 * r) would underflow:
            // run the Newton steps on ph * 2^-200 (exact) and scale back,
            // which is exact again because the result is normal.
            // Select scale factors rather than scaled results, so that no
            // speculated multiply can underflow.
            let r0 = 1.0 / ph;
            let scaled = r0.abs() >= f64::MIN_POSITIVE && r0.abs() < TWO_POW_M900;
            let scale = if scaled { TWO_POW_M200 } else { 1.0 };
            ph *= scale;
            pl *= scale;
            let mut r = 1.0 / ph;
            // Kept fused: unscaled ph can exceed Dekker's 2^995 here (and
            // only exact negative quarter-integers come here).
            let mut e = fma_t::<HW>(ph, r, -1.0) + pl * r;
            r -= r * e;
            e = fma_t::<HW>(ph, r, -1.0) + pl * r;
            r -= r * e;
            return r * scale;
        }
        let mut sl = 0.0;
        let sh = sinpi_parts::<HW>(x, &mut sl);
        let (lh, ll) = as_lgamma_accurate_dd::<HW>(x);
        return exp_dd_sum_tiny_safe::<HW>(lh, ll, sh.is_sign_negative());
    }
    tgamma_pos::<HW>(x)
}

/// The gamma function.
#[inline(never)]
pub fn tgamma(x: f64) -> f64 {
    dispatch_fma!(tgamma_impl, tgamma_fma, x)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn tgamma_fma(x: f64) -> f64 {
    tgamma_impl::<true>(x)
}

#[inline(always)]
fn tgamma_impl<const HW: bool>(x: f64) -> f64 {
    if x.is_nan() {
        return x + x;
    }
    if x == 0.5 {
        static RESIDUAL: f64 = SQRT_PI_LO;
        // SAFETY: a read of a valid static. Keep the addition at runtime so
        // that it rounds in the current mode and raises INEXACT.
        return SQRT_PI_HI + unsafe { core::ptr::read_volatile(&RESIDUAL) };
    }
    if x == 0.0 {
        return div_by_zero(copysign(1.0, x));
    }
    if x.is_infinite() {
        return if x.is_sign_positive() {
            f64::INFINITY
        } else {
            super::domain_nan(x)
        };
    }
    if x <= 0.0 && x == floor(x) {
        return super::domain_nan(x);
    }
    if x <= -184.0 {
        // Non-integer x <= -184: |Gamma(x)| < 1.6e-325 even next to a pole
        // (184! ~ 10^338.3, and doubles there are at least 2^-45 from an
        // integer), so the result rounds to a signed zero. Returning here also
        // avoids the general path, which produced NaN for |x| above ~1e4.
        // Gamma(x) is negative on (k, k + 1) for odd k = floor(x).
        let k = floor(x);
        let k_is_odd = (k * 0.5) != floor(k * 0.5);
        return super::underflow(k_is_odd);
    }
    if let Some(v) = tgamma_fast::<HW>(x) {
        return v;
    }
    if !rounds_to_nearest() {
        return super::gamma_precision::gamma_directed(x);
    }
    tgamma_slow::<HW>(x)
}

#[inline(never)]
fn tgamma_pos<const HW: bool>(x: f64) -> f64 {
    let (yh, yl) = tgamma_pos_dd::<HW>(x);
    yh + yl
}

#[inline(never)]
fn tgamma_pos_dd<const HW: bool>(x: f64) -> (f64, f64) {
    if x < 64.0 {
        let frac = x - floor(x);
        if frac == 0.5 {
            return tgamma_quarter_dd::<HW>(x, 0.5);
        }
        if frac == 0.25 || frac == 0.75 {
            return tgamma_quarter_dd::<HW>(x, frac);
        }
    }
    debug_assert!(x != floor(x));
    let (lh, ll) = as_lgamma_accurate_dd::<HW>(x);
    exp_dd_parts::<HW>(lh, ll)
}

#[cfg(test)]
mod tiny_input_tests {
    use super::tgamma;

    #[test]
    fn tgamma_of_tiny_inputs_overflows_to_signed_infinity() {
        let sub = f64::from_bits(1);
        for x in [sub, 1e-310, 5.0e-309, f64::from_bits(0x0004_0000_0000_0000)] {
            assert_eq!(tgamma(x), f64::INFINITY, "tgamma({x:e})");
            assert_eq!(tgamma(-x), f64::NEG_INFINITY, "tgamma(-{x:e})");
        }
        // Negative quarter-integers whose reflection Gamma(1 - x) overflows
        // used to give NaN; MPFR: Gamma(-171.5) = 1.9316265431712e-310.
        assert_eq!(tgamma(-171.5), 1.931_626_543_171_2e-310);
        for x in [-170.75, -171.25, -175.5, -183.75] {
            let y = tgamma(x);
            assert!(!y.is_nan() && y.abs() < 1e-300, "tgamma({x}) = {y:e}");
        }
        // Just above the 1/x overflow threshold the result is finite.
        let x = 6.0e-309;
        assert!(
            tgamma(x).is_finite() && tgamma(x) > 1.6e308,
            "tgamma({x:e})"
        );
    }

    #[test]
    fn lgamma_r_special_cases_and_signs() {
        use super::{lgamma, lgamma_r};

        let (v, s) = lgamma_r(0.0);
        assert_eq!(v, f64::INFINITY);
        assert_eq!(s, 1);

        let (v, s) = lgamma_r(-0.0);
        assert_eq!(v, f64::INFINITY);
        assert_eq!(s, -1);

        for x in [-1.0, -2.0, -3.0, -4503599627370496.0, -1e100] {
            let (v, s) = lgamma_r(x);
            assert_eq!(v, f64::INFINITY, "lgamma_r({x})");
            assert_eq!(s, 1, "lgamma_r({x}) sign");
        }

        for x in [f64::INFINITY, f64::NEG_INFINITY] {
            let (v, s) = lgamma_r(x);
            assert_eq!(v, f64::INFINITY, "lgamma_r({x})");
            assert_eq!(s, 1, "lgamma_r({x}) sign");
        }

        let (v, s) = lgamma_r(f64::NAN);
        assert!(v.is_nan());
        assert_eq!(s, 1);

        for (x, want_sign) in [
            (0.5, 1),
            (1.0, 1),
            (2.0, 1),
            (10.5, 1),
            (-1e-300, -1),
            (-0.5, -1),
            (-0.999999999999, -1),
            (-1.000000000001, 1),
            (-1.5, 1),
            (-2.5, -1),
            (-3.5, 1),
            (-4503599627370495.5, 1),
            (-4503599627370494.5, -1),
        ] {
            let (v, s) = lgamma_r(x);
            assert_eq!(v.to_bits(), lgamma(x).to_bits(), "lgamma_r({x}) val");
            assert_eq!(s, want_sign, "lgamma_r({x}) sign");
        }
    }

    #[cfg(feature = "mpfr")]
    #[test]
    fn lgamma_r_matches_mpfr_sign_and_value() {
        use super::lgamma_r;
        use core::cmp::Ordering;
        use rug::Float;

        let samples = [
            -100.25, -50.75, -10.5, -3.1, -2.9, -2.5, -1.9, -1.5, -1.1, -0.9, -0.5, -0.1, -1e-20,
            1e-20, 0.1, 0.5, 1.0, 1.5, 2.0, 2.5, 10.5, 100.25, 1e10,
        ];
        for x in samples {
            let (mp, sign) = Float::with_val(256, x).ln_abs_gamma();
            let want_sign = match sign {
                Ordering::Less => -1,
                _ => 1,
            };
            let (got, got_sign) = lgamma_r(x);
            assert_eq!(got_sign, want_sign, "lgamma_r({x}) sign");
            assert_eq!(
                got.to_bits(),
                mp.to_f64().to_bits(),
                "lgamma_r({x}) value vs MPFR"
            );
        }
    }
}
