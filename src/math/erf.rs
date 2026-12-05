//! erf/erfc implementation (core-math/glibc port).
//!
//! Piecewise approximations with table-driven argument reduction and
//! double-double arithmetic for correctly rounded results (<= 1 ULP).
//! Constants and tables are sourced from glibc/core-math (see glibc/).

use super::exp::{EXP_TAB_U64, EXP_TABLE_BITS, INV_LN2_N, N, NEG_LN2_HI_N, NEG_LN2_LO_N, SHIFT};
use super::utils::{mul_err_approx, split_26, square_err_approx};
use super::{
    asdouble, copysign, fasttwosum, fma_t, ldexp, mla, mul_err, residual, roundeven_finite, two_sum,
};
use super::{erf_data, erfc_data};

const SIGN_MASK: u64 = 0x8000_0000_0000_0000;
const INF_BITS: u64 = f64::INFINITY.to_bits();
const ERFCX_START: f64 = 2.0;

// Multiply exactly a and b, such that *hi + *lo = a * b. Without FMA this is
// Dekker's product, exact for every call here: no operand reaches 2^995, and
// the products are far enough from underflow (ulp(a) ulp(b) >= 2^-1074) that
// the split halves' products are exact too.
#[inline(always)]
fn a_mul<const HW: bool>(hi: &mut f64, lo: &mut f64, a: f64, b: f64) {
    *hi = a * b;
    *lo = mul_err::<HW>(a, b, *hi);
}

#[inline(always)]
fn a_mul_fast<const HW: bool>(hi: &mut f64, lo: &mut f64, a: f64, b: f64) {
    *hi = a * b;
    *lo = mul_err_approx::<HW>(a, b, *hi);
}

// Returns (ah + al) * (bh + bl) - (al * bl). The fast path's error
// bound covers the omitted product and the rounding of the cross terms.
#[inline(always)]
fn d_mul<const HW: bool>(hi: &mut f64, lo: &mut f64, ah: f64, al: f64, bh: f64, bl: f64) {
    a_mul_fast::<HW>(hi, lo, ah, bh);
    *lo = mla::<HW>(ah, bl, *lo);
    *lo = mla::<HW>(al, bh, *lo);
}

/// A fast path's error bound, enlarged by 1/64 (2^-75 relative) without
/// FMA. The no-FMA forms (`mla`) round the polynomial terms' products
/// separately, which adds below 2^-81 relative to the result in
/// cr_erf_fast (the largest, C0[5] z^2 in c5, is damped by z^4 <= 2^-16)
/// against a bound of ~2^-69. The margin also covers the masked split
/// products and the separately rounded err * |h| of erf's rounding test.
/// (Every extra 1/64 sends more inputs to the accurate paths, which can
/// use fully fused operations near rounding boundaries.)
#[inline(always)]
fn fast_bound<const HW: bool>(err: f64) -> f64 {
    if HW { err } else { err * (1.0 + 1.0 / 64.0) }
}

// Assuming 0 <= z <= f64::from_bits(0x4017afb48dc96626), put in h+l an approximation of erf(z).
// Return an absolute error bound for h + l.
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
        return fast_bound::<HW>(f64::from_bits(0x3ba7800000000000)) * *h;
    }

    if !HW {
        return erf_table_soft(h, l, z);
    }

    // z >= 0, so truncation gives the index. The subtraction leaves an exact
    // offset from the center of the bin, with |z| <= 1/32.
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
    fast_bound::<HW>(f64::from_bits(0x3ba1100000000000)) * *h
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
    let left = uf + (vf - err);
    let right = uf + (vf + err);
    if left == right {
        return left;
    }
    cr_erf_accurate::<HW>(&mut h, &mut l, z);
    if x >= 0.0 { h + l } else { (-h) + (-l) }
}

#[inline(always)]
fn erf_table_soft(h: &mut f64, l: &mut f64, x: f64) -> f64 {
    let i = (16.0 * x) as u32;
    let center = 0.03125 + 0.0625 * f64::from(i);
    let z = x - center;
    // With x >= 1/16, xh and the center are multiples of 2^-29.
    // c1 is a multiple of 2^-22, so the product and sum with c0
    // are exact on the 2^-51 grid.
    let xh = f64::from_bits(x.to_bits() & (!0u64 << 27));
    let zh = xh - center;
    let zl = x - xh;
    let [c0, c0l, c1, c1l, c2, c3, c4, c5, c6, c7, c8, c9, c10] = erf_data::C_SOFT[i as usize - 1];
    let z2 = z * z;
    let z4 = z2 * z2;
    let p2 = c2 + z * c3;
    let p4 = c4 + z * c5;
    let p6 = c6 + z * c7;
    let p8 = c8 + z * c9;
    let lower = p2 + z2 * p4;
    let upper = p6 + (z2 * p8 + z4 * c10);
    let tail = z2 * (lower + z4 * upper);
    *h = c0 + c1 * zh;
    *l = (c0l + (c1 * zl + c1l * z)) + tail;

    // The terms after the quadratic total less than 0.14*|c2*z²|.
    // The terms of degree 2 through 10 pass through at most 5, 6, 7, 8,
    // 9, 10, 12, 13 and 14 rounding factors, respectively. Their
    // weighted magnitudes total less than 5.9*|c2*z²|. The 2^-67
    // term covers the polynomial's approximation error and the
    // roundoff in the constant and linear corrections.
    tail.abs() * f64::from_bits(0x3ce0_0000_0000_0000) + *h * f64::from_bits(0x3bc0_0000_0000_0000)
}

// The shared exponential table stores a rounded significand and a
// relative tail. The software kernel uses a 26-bit significand and
// folds the original tail into its low part.
static ERFC_EXP_SOFT: [[f64; 2]; N as usize] = {
    let mut table = [[0.0; 2]; N as usize];
    let mut i = 0;
    while i < N as usize {
        let bits = EXP_TAB_U64[2 * i + 1] + ((i as u64) << (52 - EXP_TABLE_BITS));
        let scale = f64::from_bits(bits);
        let hi = f64::from_bits(bits & (!0u64 << 27));
        let tail = f64::from_bits(EXP_TAB_U64[2 * i]);
        table[i] = [hi, (scale - hi) + scale * tail];
        i += 1;
    }
    table
};

// Approximate exp(xh + xl) as (hi + lo) times the returned power of two.
#[inline(always)]
fn erfc_exp_fast<const HW: bool>(hi: &mut f64, lo: &mut f64, xh: f64, xl: f64) -> f64 {
    // SHIFT gives t unit spacing and has zero bits below the significand's
    // leading bit. These low bits of t encode k even in directed modes.
    let t = xh * INV_LN2_N + SHIFT;
    let k = t - SHIFT;
    let ki = t.to_bits();
    let j = ki & (N - 1);

    // k has at most 17 bits, so k * NEG_LN2_HI_N and its sum with xh
    // are exact. The low term stays below 2^-29 in magnitude. When it
    // exceeds |zh|, the sum and residual still have absolute error < 2^-79.
    let zh = xh + k * NEG_LN2_HI_N;
    let zl = mla::<HW>(k, NEG_LN2_LO_N, xl);
    let factor = asdouble(((ki >> EXP_TABLE_BITS) + 0x3ff) << 52);
    if !HW {
        // Compute exp(r) - 1 - r with |r| < 0.005416. The error in
        // the rounded r only enters the nonlinear terms. The bound
        // in erfc_asympt_fast covers their roundoff and the remainder.
        let r = zh + zl;
        let r2 = r * r;
        let p3 = 1.0 / 6.0 + r * (1.0 / 24.0);
        let p5 = 1.0 / 120.0 + r * ((1.0 / 720.0) + r * (1.0 / 5040.0));
        let q = r2 * (0.5 + r * (p3 + r2 * p5));
        let [sh, sl] = ERFC_EXP_SOFT[j as usize];
        let (rh, rl) = split_26(zh);
        // Retain the exact product of the two 26-bit parts. Put the
        // remaining linear and higher-order terms in the correction.
        let leading = sh * rh;
        let mut error = 0.0;
        *hi = fasttwosum(sh, leading, &mut error);
        *lo = (error + (sh * rl + sl * (1.0 + zh))) + (sh + sl) * (zl + q);
        return factor;
    }

    let tail = asdouble(EXP_TAB_U64[2 * j as usize]);
    let scale = asdouble(EXP_TAB_U64[2 * j as usize + 1] + (j << (52 - EXP_TABLE_BITS)));
    let mut re = 0.0;
    let r = fasttwosum(zh, zl, &mut re);

    // |r| < 0.005416, allowing one full grid step in directed modes.
    // Keep the residuals of the linear and quadratic terms of exp(r)-1.
    // The Taylor remainder after degree seven is below 2^-75. Rounding
    // in the cubic and higher terms adds less than 2^-74, even when
    // separately rounded, for total relative error below 2^-73.
    let r2 = r * r;
    let r2e = mul_err_approx::<HW>(r, r, r2);
    let c5 = mla::<HW>(r, 1.0 / 5040.0, 1.0 / 720.0);
    let c3 = mla::<HW>(r, 1.0 / 24.0, 1.0 / 6.0);
    let rest = (r * r2) * mla::<HW>(r2, mla::<HW>(r, c5, 1.0 / 120.0), c3);
    let mut de = 0.0;
    let d = fasttwosum(r, 0.5 * r2, &mut de);
    de += re + mla::<HW>(r, re, 0.5 * r2e) + rest;

    de += mla::<HW>(tail, d, tail);
    *hi = mla::<HW>(scale, d, scale);
    let error = mla::<HW>(scale, d, scale - *hi);
    *lo = mla::<HW>(scale, de, error);
    factor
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

/// Direct Taylor evaluation for 2 < x < 8 when FMA is unavailable.
#[inline(always)]
fn erfc_direct(h: &mut f64, l: &mut f64, x: f64) -> (f64, f64) {
    let bits = x.to_bits();
    let exponent = ((bits >> 52) as u32) - 1024;
    let shift = 46 - 2 * exponent;
    let bin = (((bits & ((1 << 52) - 1)) >> shift) as usize) + 64 * exponent as usize;
    let center = f64::from_bits((bits & (!0u64 << shift)) | (1 << (shift - 1)));
    let z = x - center;
    let [
        scale,
        c0,
        c0l,
        c1,
        c1l,
        c2,
        c2l,
        c3,
        c4,
        c5,
        c6,
        c7,
        c8,
        c9,
        c10,
        c11,
    ] = erfc_data::ERFC_DIRECT[bin];
    let z2 = z * z;
    let z4 = z2 * z2;
    let p3 = c3 + z * c4;
    let p5 = c5 + z * c6;
    let p7 = c7 + z * c8;
    let p9 = c9 + z * c10;
    let p = (p3 + z2 * p5) + z4 * (p7 + z2 * p9 + z4 * c11);

    // Truncate x to 21 significant bits. Since x >= 2, zh is a
    // multiple of 2^-19. The scaled |c1| and c2 are at least 4 and 8
    // respectively, so the truncated coefficients are multiples of
    // 2^-32 and 2^-12. The leading products and their sum with c0
    // lie on the 2^-51 grid and have magnitudes below 4.
    let xh = f64::from_bits(bits & (!0u64 << 32));
    let zh = xh - center;
    let zl = x - xh;
    let linear = c1 * zh;
    let quadratic = c2 * (zh * zh);
    let linear_low = c1 * zl + c1l * z;
    let quadratic_low = (c2 * (z + zh)) * zl + c2l * z2;
    *h = (c0 + linear) + quadratic;
    *l = (c0l + linear_low) + (quadratic_low + (z * z2) * p);

    // Integrating erfc'(c) exp(-2cz - z²) bounds the omitted terms:
    // |2cz| <= 1/8 and z² <= 2^-12 give a tail below 2^-62 erfc(c).
    // Degrees 3 and 4 contribute at most 0.000384 and 0.000013 times
    // erfc(c) with at most eight rounding factors. The higher evaluated
    // terms total less than 0.00000036 with at most twenty factors.
    // erfc(x) > 0.83 erfc(c), so 2^-59 covers the combined errors.
    (*h * f64::from_bits(0x3c40_0000_0000_0000), scale)
}

// Evaluate erfc(x) = erfcx(x) exp(-x²) for x > 2. Defer the exponential's
// power-of-two scaling so low terms stay normal through the rounding check.
#[inline(always)]
fn erfc_asympt_fast<const HW: bool>(h: &mut f64, l: &mut f64, x: f64) -> (f64, f64) {
    if !HW && x < 8.0 {
        return erfc_direct(h, l, x);
    }
    if x >= f64::from_bits(0x4039db1bb14e15ca) {
        *h = 0.0;
        *l = 0.0;
        return (1.0, 1.0);
    }
    let mut eh = 0.0;
    let mut el = 0.0;
    let uh = x * x;
    let ul = square_err_approx::<HW>(x, uh);
    let scale = erfc_exp_fast::<HW>(&mut eh, &mut el, -uh, -ul);
    const BIN_SHIFT: u32 = 47;
    const FIRST_BIN: u64 = ERFCX_START.to_bits() >> BIN_SHIFT;
    let bin = x.to_bits() >> BIN_SHIFT;
    let center = f64::from_bits((bin << BIN_SHIFT) | (1 << (BIN_SHIFT - 1)));
    // The subtraction is exact and |z / center| <= 1/64.
    let z = x - center;
    let index = (bin - FIRST_BIN) as usize;
    let [c0, c0l, c1, c1l, c2, c3, c4, c5, c6, c7, c8, c9, c10] = if HW {
        erfc_data::ERFCX[index]
    } else {
        erfc_data::ERFCX_SOFT[index]
    };
    let p2 = mla::<HW>(c3, z, c2);
    let p4 = mla::<HW>(c5, z, c4);
    let p6 = mla::<HW>(c7, z, c6);
    let p8 = mla::<HW>(c9, z, c8);
    let z2 = z * z;
    let z4 = z2 * z2;
    let t = mla::<HW>(c10, z2, p8);
    let t = mla::<HW>(t, z2, p6);
    let t = mla::<HW>(t, z4, mla::<HW>(p4, z2, p2));
    let (p, pl) = if HW {
        let linear = c1 * z;
        let linear_lo = mla::<HW>(c1l, z, mul_err_approx::<HW>(c1, z, linear));
        let mut e = 0.0;
        let p = fasttwosum(c0, linear, &mut e);
        let mut pl = 0.0;
        let p = fasttwosum(p, z2 * t, &mut pl);
        pl += (c0l + e) + linear_lo;
        (p, pl)
    } else {
        // The input high part and the center lie on the 2^-21 grid
        // or a coarser one. The constant and linear tables put the
        // leading product and sum on the 2^-54 grid.
        let xh = f64::from_bits(x.to_bits() & (!0u64 << 30));
        let zh = xh - center;
        let linear = c1 * zh;
        let extra = c1 * (x - xh) + c1l * z;
        let mut pl = 0.0;
        let p = fasttwosum(c0 + linear, (c0l + extra) + z2 * t, &mut pl);
        (p, pl)
    };
    d_mul::<HW>(h, l, p, pl, eh, el);

    // From the integral of exp(-t² - 2*center*t), the Taylor coefficients
    // obey |c[k] z^k| <= A r^k for A = 1/(sqrt(pi)*center), r = |z/center|.
    // The omitted terms total at most A*r^11/(1-r). There are at most six
    // relative rounding factors in the quadratic term and twenty in each
    // higher term, including the rounding of the coefficients. Their
    // combined error is below A*6.4*2^-52*r². Since erfcx(x) > 0.86*A,
    // 2^-60 also covers the compensated products and the exponential.
    // The software exponential's low part can reach 2^-16 relative.
    // Allow an extra 2^-63 for the roundoff and the omitted product
    // with the normalized low part of erfcx(x).
    let error = f64::from_bits(0x3c30_0000_0000_0000);
    (if HW { error } else { error * 1.125 } * *h, scale)
}

// Return the absolute error bound in the working scale and the factor
// that restores the result's magnitude.
fn cr_erfc_fast<const HW: bool>(h: &mut f64, l: &mut f64, x: f64) -> (f64, f64) {
    if !HW && x <= ERFCX_START && x.abs() >= 0.0625 {
        let err = erf_table_soft(h, l, x.abs());
        // 1 ± h is exact on the same grid as h.
        if x < 0.0 {
            *h += 1.0;
        } else {
            *h = 1.0 - *h;
            *l = -*l;
        }
        return (err, 1.0);
    }
    if x < 0.0 {
        let err = cr_erf_fast::<HW>(h, l, -x);
        let mut t = 0.0;
        *h = fasttwosum(1.0, *h, &mut t);
        *l += t;
        return (err + f64::from_bits(0x3994000000000000), 1.0);
    }
    if x <= ERFCX_START {
        let err = cr_erf_fast::<HW>(h, l, x);
        let mut t = 0.0;
        *h = fasttwosum(1.0, -*h, &mut t);
        *l = t - *l;
        if x >= f64::from_bits(0x3fde861fbb24c00a) {
            return (err, 1.0);
        }
        return (err + f64::from_bits(0x3974000000000000), 1.0);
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
    const START: u64 = 0.0625_f64.to_bits();
    const SPAN: u64 = ERFCX_START.to_bits() - START;
    if x.to_bits().wrapping_sub(START) < SPAN {
        let (h, l, error) = erfc_near(x);
        let lower = h + (l - error);
        if lower == h + (l + error) {
            return lower;
        }
    }
    dispatch_fma!(erfc_impl, erfc_fma, x)
}

/// Direct Taylor evaluation for 1/16 <= x < 2.
#[inline(always)]
fn erfc_near(x: f64) -> (f64, f64, f64) {
    let i = (128.0 * x) as u32;
    let [c0, c0l, c1, c1l, c2, c3, c4, c5, c6, c7, c8] = erfc_data::ERFC_NEAR[i as usize - 8];
    let center = (f64::from(i) + 0.5) * (1.0 / 128.0);
    let z = x - center;
    let xh = f64::from_bits(x.to_bits() & (!0u64 << 30));
    let zh = xh - center;
    let zl = x - xh;
    let z2 = z * z;
    let z4 = z2 * z2;
    let p2 = c2 + z * c3;
    let p4 = c4 + z * c5;
    let p6 = c6 + z * c7;
    let tail = z2 * ((p2 + z2 * p4) + z4 * (p6 + z2 * c8));
    // zh is a multiple of 2^-26, so c1 * zh and its sum with c0
    // are exact on the 2^-53 grid.
    let h = c0 + c1 * zh;
    let l = (c0l + (c1 * zl + c1l * z)) + tail;
    // Integrate the majorant exp(2*center*|z| + z²) of the normalized
    // derivative series. With 2*center*|z| <= 1/64 and z² <= 2^-16,
    // the remainder is below 2^-66*c0. The evaluated terms after the
    // linear one total less than 0.000136*c0, with at most 13 rounding
    // factors each. The bound also covers the final interval additions.
    (h, l, h * f64::from_bits(0x3c30_0000_0000_0000))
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
    let (err, scale) = cr_erfc_fast::<HW>(&mut h, &mut l, x);
    let left = h + (l - err);
    let right = h + (l + err);
    if left == right {
        // The fast path's cutoff keeps the final result normal.
        return left * scale;
    }
    cr_erfc_accurate::<HW>(x)
}
