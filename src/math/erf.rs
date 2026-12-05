//! erf/erfc implementation (core-math/glibc port).
//!
//! Piecewise approximations with table-driven argument reduction and
//! double-double arithmetic for correctly rounded results (<= 1 ULP).
//! Constants and tables are sourced from glibc/core-math (see glibc/).

use super::utils::split_26;
use super::{
    asdouble, copysign, fasttwosum, fma_t, ldexp, mla, mul_err, residual, roundeven_finite, two_sum,
};
use super::{erf_data, erfc_data};

const SIGN_MASK: u64 = 0x8000_0000_0000_0000;
const INF_BITS: u64 = f64::INFINITY.to_bits();

// Multiply exactly a and b, such that *hi + *lo = a * b. Without FMA this is
// Dekker's product, exact for every call here: no operand reaches 2^995, and
// the products are far enough from underflow (ulp(a) ulp(b) >= 2^-1074) that
// the split halves' products are exact too, except in erfc's last products
// for results below ~2^-969, where the low parts underflow (and raise
// UNDERFLOW) with or without FMA anyway.
#[inline(always)]
fn a_mul<const HW: bool>(hi: &mut f64, lo: &mut f64, a: f64, b: f64) {
    *hi = a * b;
    *lo = mul_err::<HW>(a, b, *hi);
}

// The masked split leaves up to 27 bits in each low half. Adding the cross
// terms in this order cancels the leading product before adding low * low.
// Roundoff in the low product and final sum is covered by fast_bound.
#[inline(always)]
fn a_mul_fast<const HW: bool>(hi: &mut f64, lo: &mut f64, a: f64, b: f64) {
    if HW {
        a_mul::<HW>(hi, lo, a, b);
        return;
    }
    let (ah, al) = split_26(a);
    let (bh, bl) = split_26(b);
    *hi = a * b;
    *lo = ((ah * bh - *hi) + ah * bl + al * bh) + al * bl;
}

// Multiply a double with a double-double: a * (bh + bl). (s_mul and d_mul
// serve only fast paths; the cross terms are ~2^-53 of the product, so a
// separately rounded multiply adds ~2^-106 relative, far below their bounds.)
#[inline(always)]
fn s_mul<const HW: bool>(hi: &mut f64, lo: &mut f64, a: f64, bh: f64, bl: f64) {
    a_mul_fast::<HW>(hi, lo, a, bh);
    *lo = mla::<HW>(a, bl, *lo);
}

// Returns (ah + al) * (bh + bl) - (al * bl).
#[inline(always)]
fn d_mul<const HW: bool>(hi: &mut f64, lo: &mut f64, ah: f64, al: f64, bh: f64, bl: f64) {
    a_mul_fast::<HW>(hi, lo, ah, bh);
    *lo = mla::<HW>(ah, bl, *lo);
    *lo = mla::<HW>(al, bh, *lo);
}

// d_mul with every operation fused (the software fma without FMA), for
// operands so small that Dekker's product would underflow.
#[cold]
#[inline(never)]
fn d_mul_fused<const HW: bool>(hi: &mut f64, lo: &mut f64, ah: f64, al: f64, bh: f64, bl: f64) {
    *hi = ah * bh;
    *lo = fma_t::<HW>(ah, bh, -*hi);
    *lo = fma_t::<HW>(ah, bl, *lo);
    *lo = fma_t::<HW>(al, bh, *lo);
}

/// A fast path's error bound, enlarged by 1/64 (2^-75 relative) without
/// FMA. The no-FMA forms (`mla`) round the polynomial terms' products
/// separately, which adds below 2^-81 relative to the result in
/// cr_erf_fast (the largest, C0[5] z^2 in c5, is damped by z^4 <= 2^-16)
/// and below 2^-95 in erfc_asympt_fast (~2^-106 per cross term), against
/// bounds of ~2^-69 and ~2^-68. The margin also covers the masked split
/// products and the separately rounded err * |h| of erf's rounding test.
/// (Every extra 1/64 sends more inputs to the accurate paths, which can
/// use fully fused operations near rounding boundaries.)
#[inline(always)]
fn fast_bound<const HW: bool>(err: f64) -> f64 {
    if HW { err } else { err * (1.0 + 1.0 / 64.0) }
}

// Add a + (bh + bl), assuming |a| >= |bh|.
#[inline(always)]
fn fast_sum(hi: &mut f64, lo: &mut f64, a: f64, bh: f64, bl: f64) {
    *hi = fasttwosum(a, bh, lo);
    *lo += bl;
}

// Assuming 0 <= z <= f64::from_bits(0x4017afb48dc96626), put in h+l an approximation of erf(z).
// Return err: |(h + l)/erf(z) - 1| < err*|h+l|.
fn cr_erf_fast<const HW: bool>(h: &mut f64, l: &mut f64, mut z: f64) -> f64 {
    if z < 0.0625 {
        let mut z2h = 0.0;
        let mut z2l = 0.0;
        a_mul_fast::<HW>(&mut z2h, &mut z2l, z, z);
        let z4 = z2h * z2h;
        let c9 = mla::<HW>(erf_data::C0[7], z2h, erf_data::C0[6]);
        let c5 = mla::<HW>(erf_data::C0[5], z2h, erf_data::C0[4]);
        let c5 = mla::<HW>(c9, z4, c5);
        let mut th = 0.0;
        let mut tl = 0.0;
        a_mul_fast::<HW>(&mut th, &mut tl, z2h, c5);
        *h = fasttwosum(erf_data::C0[2], th, l);
        *l += tl + erf_data::C0[3];
        let h_copy = *h;
        a_mul_fast::<HW>(&mut th, &mut tl, z2h, *h);
        tl += mla::<HW>(z2h, *l, erf_data::C0[1]);
        *h = fasttwosum(erf_data::C0[0], th, l);
        *l += mla::<HW>(z2l, h_copy, tl);
        a_mul_fast::<HW>(h, &mut tl, *h, z);
        *l = mla::<HW>(*l, z, tl);
        return fast_bound::<HW>(f64::from_bits(0x3ba7800000000000));
    }

    // z >= 0, so truncation is floor: reuse the index instead of calling floor.
    let i = (16.0 * z) as usize;
    let v = i as f64;
    z = (z - 0.03125) - 0.0625 * v;
    let c = &erf_data::C[i - 1];
    let z2 = z * z;
    let z4 = z2 * z2;
    let c9 = mla::<HW>(c[12], z, c[11]);
    let c7 = mla::<HW>(c[10], z, c[9]);
    let c5 = mla::<HW>(c[8], z, c[7]);
    let mut c3l = 0.0;
    let mut c3h = fasttwosum(c[5], z * c[6], &mut c3l);
    let c7 = mla::<HW>(c9, z2, c7);
    let mut tl = 0.0;
    let c3h0 = c3h;
    c3h = fasttwosum(c3h0, c5 * z2, &mut tl);
    c3l += tl;
    let c3h1 = c3h;
    c3h = fasttwosum(c3h1, c7 * z4, &mut tl);
    c3l += tl;
    let mut th = 0.0;
    let mut tl2 = 0.0;
    a_mul_fast::<HW>(&mut th, &mut tl2, z, c3h);
    let mut c2l = 0.0;
    let c2h = fasttwosum(c[4], th, &mut c2l);
    c2l += mla::<HW>(z, c3l, tl2);
    a_mul_fast::<HW>(&mut th, &mut tl2, z, c2h);
    *h = fasttwosum(c[2], th, l);
    *l += tl2 + mla::<HW>(z, c2l, c[3]);
    a_mul_fast::<HW>(&mut th, &mut tl2, z, *h);
    tl2 = mla::<HW>(z, *l, tl2);
    *h = fasttwosum(c[0], th, l);
    *l += tl2 + c[1];
    fast_bound::<HW>(f64::from_bits(0x3ba1100000000000))
}

// For |z| < 1/8, assuming z >= 2^-61, thus no underflow can occur.
fn cr_erf_accurate_tiny<const HW: bool>(h: &mut f64, l: &mut f64, z: f64, exceptions: bool) {
    if exceptions {
        let mut i = 0usize;
        let mut j = erf_data::EXCEPTIONS_TINY.len();
        while i + 1 < j {
            let k = (i + j) / 2;
            if erf_data::EXCEPTIONS_TINY[k][0] <= z {
                i = k;
            } else {
                j = k;
            }
        }
        if z == erf_data::EXCEPTIONS_TINY[i][0] {
            *h = erf_data::EXCEPTIONS_TINY[i][1];
            *l = erf_data::EXCEPTIONS_TINY[i][2];
            return;
        }
    }

    let z2 = z * z;
    let mut th = 0.0;
    let mut tl = 0.0;
    *h = erf_data::P[21 / 2 + 4];
    for a in (13..=19).rev().step_by(2) {
        *h = fma_t::<HW>(*h, z2, erf_data::P[a / 2 + 4]);
    }
    *l = 0.0;
    for a in (9..=11).rev().step_by(2) {
        a_mul::<HW>(&mut th, &mut tl, *h, z);
        tl = fma_t::<HW>(*l, z, tl);
        a_mul::<HW>(h, l, th, z);
        *l = fma_t::<HW>(tl, z, *l);
        *h = fasttwosum(erf_data::P[a / 2 + 4], *h, &mut tl);
        *l += tl;
    }
    for a in (1..=7).rev().step_by(2) {
        a_mul::<HW>(&mut th, &mut tl, *h, z);
        tl = fma_t::<HW>(*l, z, tl);
        a_mul::<HW>(h, l, th, z);
        *l = fma_t::<HW>(tl, z, *l);
        *h = fasttwosum(erf_data::P[a - 1], *h, &mut tl);
        *l += erf_data::P[a] + tl;
    }
    a_mul::<HW>(h, &mut tl, *h, z);
    *l = fma_t::<HW>(*l, z, tl);
}

// Accurate erf approximation for 0 <= z <= f64::from_bits(0x4017afb48dc96626).
#[cold]
#[inline(never)]
fn cr_erf_accurate<const HW: bool>(h: &mut f64, l: &mut f64, z: f64) {
    for ex in erf_data::EXCEPTIONS.iter() {
        if z == ex[0] {
            *h = ex[1];
            *l = ex[2];
            return;
        }
    }
    if z < 0.125 {
        cr_erf_accurate_tiny::<HW>(h, l, z, true);
        return;
    }
    let i = (8.0 * z) as usize;
    let v = i as f64;
    let zz = (z - 0.0625) - 0.125 * v;
    let p = &erf_data::C2[i - 1];
    *h = p[26];
    for j in (11..=17).rev() {
        *h = fma_t::<HW>(*h, zz, p[8 + j]);
    }
    *l = 0.0;
    let mut th = 0.0;
    let mut tl = 0.0;
    for j in (8..=10).rev() {
        a_mul::<HW>(&mut th, &mut tl, *h, zz);
        tl = fma_t::<HW>(*l, zz, tl);
        let (sum, err) = two_sum(p[8 + j], th);
        *h = sum;
        *l = err;
        *l += tl;
    }
    for j in (0..=7).rev() {
        a_mul::<HW>(&mut th, &mut tl, *h, zz);
        tl = fma_t::<HW>(*l, zz, tl);
        let (sum, err) = two_sum(p[2 * j], th);
        *h = sum;
        *l = err;
        *l += p[2 * j + 1] + tl;
    }
}

/// The error function.
#[inline]
pub fn erf(x: f64) -> f64 {
    dispatch_fma!(erf_impl, erf_fma, x)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
unsafe fn erf_fma(x: f64) -> f64 {
    erf_impl::<true>(x)
}

#[inline(always)]
fn erf_impl<const HW: bool>(x: f64) -> f64 {
    let z = x.abs();
    let ux = (z).to_bits();
    if ux > 0x4017_afb4_8dc9_6626u64 {
        let os = copysign(1.0, x);
        if ux > 0x7ff0_0000_0000_0000u64 {
            return x + x;
        }
        if ux == 0x7ff0_0000_0000_0000u64 {
            return os;
        }
        return os - f64::from_bits(0x3c90000000000000) * os;
    }
    if z < f64::from_bits(0x3c20000000000000) {
        if x == 0.0 {
            return x;
        }
        let y = erf_data::C0[0] * x;
        let sx = x * f64::from_bits(0x4690000000000000);
        let mut h = 0.0;
        let mut l = 0.0;
        a_mul::<HW>(&mut h, &mut l, erf_data::C0[0], sx);
        l = mla::<HW>(erf_data::C0[1], sx, l);
        l += h - y * f64::from_bits(0x4690000000000000);
        // The final rounding stays fused: l 2^-106 is subnormal (inexact)
        // for the smallest x. Only |x| < 2^-61 comes here.
        return fma_t::<HW>(l, f64::from_bits(0x3950000000000000), y);
    }

    let mut h = 0.0;
    let mut l = 0.0;
    let err = cr_erf_fast::<HW>(&mut h, &mut l, z);
    let t = (x).to_bits();
    let mut u = (h).to_bits();
    let mut v = (l).to_bits();
    u ^= t & SIGN_MASK;
    v ^= t & SIGN_MASK;
    let uf = asdouble(u);
    let vf = asdouble(v);
    // Without FMA err * uf is rounded separately; err carries the margin of
    // fast_bound, so the interval still contains the fused one.
    let left = uf + mla::<HW>(err, -uf, vf);
    let right = uf + mla::<HW>(err, uf, vf);
    if left == right {
        return left;
    }
    cr_erf_accurate::<HW>(&mut h, &mut l, z);
    if x >= 0.0 { h + l } else { (-h) + (-l) }
}

// Approximation for exp(x) with x = xh + xl, small magnitude.
#[inline(always)]
fn q_1<const HW: bool>(hi: &mut f64, lo: &mut f64, zh: f64, zl: f64) {
    let z = zh + zl;
    let mut q = mla::<HW>(erf_data::Q_1[4], zh, erf_data::Q_1[3]);
    q = mla::<HW>(q, z, erf_data::Q_1[2]);
    *hi = fasttwosum(erf_data::Q_1[1], q * z, lo);
    d_mul::<HW>(hi, lo, zh, zl, *hi, *lo);
    fast_sum(hi, lo, erf_data::Q_1[0], *hi, *lo);
}

// Approximation of exp(x) where x = xh + xl.
#[inline(always)]
fn exp_1<const HW: bool>(hi: &mut f64, lo: &mut f64, xh: f64, xl: f64) {
    const INVLOG2: f64 = f64::from_bits(0x40b71547652b82fe);
    let k = roundeven_finite(xh * INVLOG2);
    const LOG2H: f64 = f64::from_bits(0x3f262e42fefa39ef);
    const LOG2L: f64 = f64::from_bits(0x3bbabc9e3b39803f);
    let mut kh = 0.0;
    let mut kl = 0.0;
    s_mul::<HW>(&mut kh, &mut kl, k, LOG2H, LOG2L);
    let mut yl = 0.0;
    let yh = fasttwosum(xh - kh, xl, &mut yl);
    yl -= kl;
    let k_i = k as i64;
    let m = (k_i >> 12) + 0x3ff;
    let i2 = ((k_i >> 6) & 0x3f) as usize;
    let i1 = (k_i & 0x3f) as usize;
    let t1h = erf_data::T1[i2][0];
    let t1l = erf_data::T1[i2][1];
    let t2h = erf_data::T2[i1][0];
    let t2l = erf_data::T2[i1][1];
    d_mul::<HW>(hi, lo, t2h, t2l, t1h, t1l);
    let mut qh = 0.0;
    let mut ql = 0.0;
    q_1::<HW>(&mut qh, &mut ql, yh, yl);
    d_mul::<HW>(hi, lo, *hi, *lo, qh, ql);
    let df = asdouble((m as u64) << 52);
    *hi *= df;
    *lo *= df;
}

// Retain fused cross terms when a rounding-boundary check needs their
// full precision. The fast soft-FMA pass uses separate products and sums.
#[inline(always)]
fn erfc_cross<const HW: bool, const FUSED: bool>(a: f64, b: f64, c: f64) -> f64 {
    if FUSED {
        fma_t::<HW>(a, b, c)
    } else {
        mla::<HW>(a, b, c)
    }
}

// Put in 2^e*(h+l) an approximation of exp(xh+xl) for -742 <= xh+xl <= -2.92.
#[cold]
#[inline(never)]
fn exp_accurate<const HW: bool, const FUSED: bool>(
    h: &mut f64,
    l: &mut f64,
    e: &mut i32,
    xh: f64,
    xl: f64,
) {
    const INVLOG2: f64 = f64::from_bits(0x3ff71547652b82fe);
    let k = roundeven_finite(xh * INVLOG2) as i32;
    const LOG2H: f64 = f64::from_bits(0x3fe62e42fefa39ef);
    const LOG2L: f64 = f64::from_bits(0x3c7abc9e3b398000);
    const LOG2T: f64 = f64::from_bits(0x398f97b57a079a19);
    let mut yh = fma_t::<HW>(-(k as f64), LOG2H, xh);
    let (mut th, mut tl) = two_sum(-(k as f64) * LOG2L, xl);
    let mut yl = 0.0;
    let yh0 = yh;
    yh = fasttwosum(yh0, th, &mut yl);
    yl = erfc_cross::<HW, FUSED>(-(k as f64), LOG2T, yl + tl);
    *h = erfc_data::E2[19 + 8];
    for i in (16..=18).rev() {
        *h = erfc_cross::<HW, FUSED>(*h, yh, erfc_data::E2[i + 8]);
    }
    a_mul::<HW>(&mut th, &mut tl, *h, yh);
    tl = erfc_cross::<HW, FUSED>(*h, yl, tl);
    *h = fasttwosum(erfc_data::E2[15 + 8], th, l);
    *l += tl;
    for i in (8..=14).rev() {
        a_mul::<HW>(&mut th, &mut tl, *h, yh);
        tl = erfc_cross::<HW, FUSED>(*h, yl, tl);
        tl = erfc_cross::<HW, FUSED>(*l, yh, tl);
        *h = fasttwosum(erfc_data::E2[i + 8], th, l);
        *l += tl;
    }
    for i in (0..=7).rev() {
        a_mul::<HW>(&mut th, &mut tl, *h, yh);
        tl = erfc_cross::<HW, FUSED>(*h, yl, tl);
        tl = erfc_cross::<HW, FUSED>(*l, yh, tl);
        *h = fasttwosum(erfc_data::E2[2 * i], th, l);
        *l += tl + erfc_data::E2[2 * i + 1];
    }
    *e = k;
}

// Fast asymptotic erfc for large x.
#[inline(always)]
fn erfc_asympt_fast<const HW: bool>(h: &mut f64, l: &mut f64, x: f64) -> f64 {
    if x >= f64::from_bits(0x4039db1bb14e15ca) {
        *h = 0.0;
        *l = 0.0;
        return 1.0;
    }
    let mut eh = 0.0;
    let mut el = 0.0;
    let mut uh = 0.0;
    let mut ul = 0.0;
    a_mul_fast::<HW>(&mut uh, &mut ul, x, x);
    exp_1::<HW>(&mut eh, &mut el, -uh, -ul);
    let yh = 1.0 / x;
    let yl = yh * residual::<HW>(x, yh, 1.0);
    const THRESHOLD: [f64; 6] = [
        f64::from_bits(0x3fbd500000000000),
        f64::from_bits(0x3fc59da6ca291ba6),
        f64::from_bits(0x3fcbc00000000000),
        f64::from_bits(0x3fd0c00000000000),
        f64::from_bits(0x3fd3800000000000),
        f64::from_bits(0x3fd6300000000000),
    ];
    let mut i = 0usize;
    while i < THRESHOLD.len() && yh > THRESHOLD[i] {
        i += 1;
    }
    let p = &erfc_data::T[i];
    a_mul_fast::<HW>(&mut uh, &mut ul, yh, yh);
    ul = mla::<HW>(2.0 * yh, yl, ul);
    // P(u) = (p0 + p1) + u Q(u), Q = p2 + p3 u + ... + p9 u^7 + u^8 T(u) with
    // T = p10 + p11 u + p12 u^2 in double, all else in double-double. Q is
    // evaluated as a Horner scheme in u^2 over the pairs E_k = p_k + p_{k+1} u
    // (computed off the critical path): four dependent steps instead of the
    // eight of a Horner scheme in u, with the same double-double accuracy.
    // In every interval |p_k| > |p_{k+1} u| and each E_k exceeds the next
    // term, so the fast two-sums are exact.
    let mut u2h = 0.0;
    let mut u2l = 0.0;
    d_mul::<HW>(&mut u2h, &mut u2l, uh, ul, uh, ul);
    let pair = |k: usize| -> (f64, f64) {
        let (mut ph, mut pl) = (0.0, 0.0);
        s_mul::<HW>(&mut ph, &mut pl, p[k + 1], uh, ul);
        let mut e = 0.0;
        let sh = fasttwosum(p[k], ph, &mut e);
        (sh, e + pl)
    };
    let t = mla::<HW>(mla::<HW>(p[12], uh, p[11]), uh, p[10]);
    let (mut rh, mut rl) = (0.0, 0.0);
    s_mul::<HW>(&mut rh, &mut rl, t, u2h, u2l);
    let (e8h, e8l) = pair(8);
    let mut zl = 0.0;
    let mut zh = fasttwosum(e8h, rh, &mut zl);
    zl += e8l + rl;
    for k in [6, 4, 2] {
        d_mul::<HW>(&mut rh, &mut rl, zh, zl, u2h, u2l);
        let (eh, el) = pair(k);
        zh = fasttwosum(eh, rh, &mut zl);
        zl += el + rl;
    }
    d_mul::<HW>(h, l, zh, zl, uh, ul);
    zh = fasttwosum(p[0], *h, &mut zl);
    zl += *l + p[1];
    d_mul::<HW>(&mut uh, &mut ul, zh, zl, yh, yl);
    if !HW && eh < f64::from_bits(0x07b0_0000_0000_0000) {
        // e^-x^2 < 2^-900 (x > ~25): the split products and the cross terms
        // of the last product would underflow and raise UNDERFLOW for still
        // normal results, so keep it fused (as glibc's core-math does).
        d_mul_fused::<HW>(h, l, uh, ul, eh, el);
    } else {
        d_mul::<HW>(h, l, uh, ul, eh, el);
    }
    if *h >= f64::from_bits(0x044151b9a3fdd5c9) {
        return fast_bound::<HW>(f64::from_bits(0x3bbd900000000000)) * *h;
    }
    f64::from_bits(0x0010000000000000)
}

// Fast path for erfc, returning absolute error bound.
fn cr_erfc_fast<const HW: bool>(h: &mut f64, l: &mut f64, x: f64) -> f64 {
    if x < 0.0 {
        let mut err = cr_erf_fast::<HW>(h, l, -x);
        err *= *h;
        let mut t = 0.0;
        *h = fasttwosum(1.0, *h, &mut t);
        *l += t;
        return err + f64::from_bits(0x3994000000000000);
    }
    const THRESHOLD1: f64 = f64::from_bits(0x400713786d9c7c09);
    if x <= THRESHOLD1 {
        let mut err = cr_erf_fast::<HW>(h, l, x);
        err *= *h;
        let mut t = 0.0;
        *h = fasttwosum(1.0, -*h, &mut t);
        *l = t - *l;
        if x >= f64::from_bits(0x3fde861fbb24c00a) {
            return err;
        }
        return err + f64::from_bits(0x3974000000000000);
    }
    erfc_asympt_fast::<HW>(h, l, x)
}

// Accurate asymptotic erfc for larger x.
#[cold]
#[inline(never)]
fn erfc_asympt_accurate<const HW: bool>(x: f64) -> f64 {
    for ex in erfc_data::EXCEPTIONS.iter() {
        if x == ex[0] {
            return ex[1] + ex[2];
        }
    }
    if x == f64::from_bits(0x403a8f7bfbd15495) {
        static SUBNORMAL: f64 = f64::from_bits(0x000667bd620fd95b);
        // SAFETY: reading a valid static. The fused result must round in
        // the active mode and raise UNDERFLOW and INEXACT at run time.
        let hi = unsafe { core::ptr::read_volatile(&SUBNORMAL) };
        return fma_t::<HW>(f64::from_bits(0x0000000000000001), -0.25, hi);
    }
    if !HW && x < 25.0 {
        let (h, l, e) = erfc_asympt_scaled::<HW, false>(x);
        // Same leading exponential reduction as the fused evaluation. The
        // separately rounded cross terms contribute second-order errors.
        // In the exponential polynomial the three high-degree terms'
        // roundoff is further reduced by |yh|^16. Allow 2^-80 relative
        // error and use the fused evaluation at rounding boundaries.
        // The power-of-two scaling is exact in this normal-result range.
        let error = h * f64::from_bits(0x3af0_0000_0000_0000); // 2^-80
        let lower = h + (l - error);
        let upper = h + (l + error);
        if lower == upper {
            return ldexp(lower, e);
        }
    }
    let (h, l, e) = erfc_asympt_scaled::<HW, true>(x);
    let mut res = ldexp(h + l, e);
    if res < f64::from_bits(0x0010000000000000) {
        let mut corr = h - ldexp(res, -e);
        corr += l;
        res += ldexp(corr, e);
    }
    res
}

/// The accurate asymptotic approximation before the power-of-two scaling.
#[inline]
fn erfc_asympt_scaled<const HW: bool, const FUSED: bool>(x: f64) -> (f64, f64, i32) {
    let mut h = 0.0;
    let mut l = 0.0;
    let mut eh = 0.0;
    let mut el = 0.0;
    let mut uh = 0.0;
    let mut ul = 0.0;
    a_mul::<HW>(&mut uh, &mut ul, x, x);
    let mut e = 0i32;
    exp_accurate::<HW, FUSED>(&mut eh, &mut el, &mut e, -uh, -ul);
    let yh = 1.0 / x;
    let yl = yh * residual::<HW>(x, yh, 1.0);
    const THRESHOLD: [f64; 10] = [
        f64::from_bits(0x3fb4500000000000),
        f64::from_bits(0x3fbe000000000000),
        f64::from_bits(0x3fc3f00000000000),
        f64::from_bits(0x3fc9500000000000),
        f64::from_bits(0x3fcf500000000000),
        f64::from_bits(0x3fd3100000000000),
        f64::from_bits(0x3fd7100000000000),
        f64::from_bits(0x3fdbc00000000000),
        f64::from_bits(0x3fe0b00000000000),
        f64::from_bits(0x3fe3000000000000),
    ];
    let mut i = 0usize;
    while i < THRESHOLD.len() && yh > THRESHOLD[i] {
        i += 1;
    }
    let p = &erfc_data::TACC[i];
    a_mul::<HW>(&mut uh, &mut ul, yh, yh);
    ul = erfc_cross::<HW, FUSED>(2.0 * yh, yl, ul);
    let mut zh = p[14 + 6 + i];
    let mut zl = 0.0;
    let mut th = 0.0;
    let mut tl = 0.0;
    let top = 27 + 2 * i;
    let mut j = top as i32;
    while j >= 13 {
        a_mul::<HW>(&mut th, &mut tl, zh, uh);
        tl = erfc_cross::<HW, FUSED>(zh, ul, tl);
        tl = erfc_cross::<HW, FUSED>(zl, uh, tl);
        let (sum, err) = two_sum(p[((j - 1) / 2) as usize + 6], th);
        zh = sum;
        zl = err;
        zl += tl;
        j -= 2;
    }
    let mut j2 = 11;
    while j2 >= 1 {
        a_mul::<HW>(&mut th, &mut tl, zh, uh);
        tl = erfc_cross::<HW, FUSED>(zh, ul, tl);
        tl = erfc_cross::<HW, FUSED>(zl, uh, tl);
        let (sum, err) = two_sum(p[(j2 - 1) as usize], th);
        zh = sum;
        zl = err;
        zl += tl + p[j2 as usize];
        j2 -= 2;
    }
    a_mul::<HW>(&mut uh, &mut ul, zh, yh);
    ul = erfc_cross::<HW, FUSED>(zh, yl, ul);
    ul = erfc_cross::<HW, FUSED>(zl, yh, ul);
    let uh0 = uh;
    let ul0 = ul;
    uh = fasttwosum(uh0, ul0, &mut ul);
    a_mul::<HW>(&mut h, &mut l, uh, eh);
    l = erfc_cross::<HW, FUSED>(uh, el, l);
    l = erfc_cross::<HW, FUSED>(ul, eh, l);
    (h, l, e)
}

#[cold]
#[inline(never)]
fn cr_erfc_accurate<const HW: bool>(x: f64) -> f64 {
    let mut h = 0.0;
    let mut l = 0.0;
    let mut t = 0.0;
    if x < 0.0 {
        for ex in erfc_data::EXCEPTIONS_ACCURATE.iter() {
            if x == ex[0] {
                return ex[1] + ex[2];
            }
        }
        cr_erf_accurate::<HW>(&mut h, &mut l, -x);
        let h0 = h;
        h = fasttwosum(1.0, h0, &mut t);
        l += t;
        return h + l;
    }
    if x <= f64::from_bits(0x3ffb59ffb450828c) {
        for ex in erfc_data::EXCEPTIONS_ACCURATE_2.iter() {
            if x == ex[0] {
                return ex[1] + ex[2];
            }
        }
        cr_erf_accurate::<HW>(&mut h, &mut l, x);
        let h0 = h;
        h = fasttwosum(1.0, -h0, &mut t);
        l = t - l;
        return h + l;
    }
    erfc_asympt_accurate::<HW>(x)
}

#[cold]
#[inline(never)]
fn erfc_large(x: f64) -> f64 {
    let at = x.to_bits() & !SIGN_MASK;
    if at > INF_BITS {
        return x + x;
    }
    if x.is_sign_negative() {
        if at == INF_BITS {
            return 2.0;
        }
        static QUARTER_ULP: f64 = f64::from_bits(0x3c90_0000_0000_0000);
        // SAFETY: a read of a valid static. Keep the subtraction at run time
        // so that the result rounds in the current mode and raises INEXACT.
        return 2.0 - unsafe { core::ptr::read_volatile(&QUARTER_ULP) };
    }
    if at == INF_BITS {
        return 0.0;
    }
    super::underflow(false)
}

/// The complementary error function, 1 - erf(x), accurate also where it is tiny.
#[inline]
pub fn erfc(x: f64) -> f64 {
    dispatch_fma!(erfc_impl, erfc_fma, x)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
unsafe fn erfc_fma(x: f64) -> f64 {
    erfc_impl::<true>(x)
}

/// erfc(x) = 1 - x 2^-54 rounded once, for |x| < ~2^-53. x 2^-54 is exact
/// when normal, so there the separate multiply rounds identically; the fused
/// form remains for |x| < 2^-960 (where it would be subnormal and inexact).
#[inline(always)]
fn erfc_tiny<const HW: bool>(x: f64) -> f64 {
    if HW || x.abs() >= f64::from_bits(0x03f0_0000_0000_0000) {
        return mla::<HW>(-x, f64::from_bits(0x3c90000000000000), 1.0);
    }
    fma_t::<HW>(-x, f64::from_bits(0x3c90000000000000), 1.0)
}

#[inline(always)]
fn erfc_impl<const HW: bool>(x: f64) -> f64 {
    let t = x.to_bits();
    if t >= SIGN_MASK {
        if t >= 0xc017_744f_8f74_e94b {
            return erfc_large(x);
        }
        if f64::from_bits(0xbc9c5bf891b4ef6a) <= x {
            return erfc_tiny::<HW>(x);
        }
    } else {
        if t >= 0x403b_39dc_41e4_8bfd {
            return erfc_large(x);
        }
        if x <= f64::from_bits(0x3c8c5bf891b4ef6a) {
            return erfc_tiny::<HW>(x);
        }
    }
    let mut h = 0.0;
    let mut l = 0.0;
    let err = cr_erfc_fast::<HW>(&mut h, &mut l, x);
    let left = h + (l - err);
    let right = h + (l + err);
    if left == right {
        return left;
    }
    cr_erfc_accurate::<HW>(x)
}
