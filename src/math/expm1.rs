//! expm1(x) implementation.
//!
//! Uses exp's reduction and table: x = (k N + i) ln2/N + r with N = 128 and
//! |r| <= ln2/256, 2^(i/N) = H_i (1 + T_i). With S = 2^k H_i (an exact
//! double) and 1 + w = (1 + T_i)(1 + q), q = e^r - 1,
//!
//!   e^x - 1 = (S - 1) + S w.
//!
//! r, q, S w and the final sum are double-double and S - 1 is exact or
//! recovered by a two-sum, so the result is rounded essentially once
//! (correctly rounded except in rare hard cases). Small |x| needs no
//! special path: there k = i = 0, S = 1, and the result is q itself.
//! (The fdlibm algorithm used before, also glibc's, misrounded ~9% of
//! inputs in [-1, 1].)

use super::exp::{EXP_TAB_U64, INV_LN2_N, NEG_LN2_HI_N, NEG_LN2_LO_N, SHIFT};
use super::{fasttwosum, mla, mul_err, two_sum};

const HUGE: f64 = 1.0e300;
const TINY: f64 = 1.0e-300;
const O_THRESHOLD: f64 = f64::from_bits(0x4086_2e42_fefa_39ef);
/// |x| < 2^-54: expm1(x) rounds to x.
const TINY_BITS: u64 = 0x3c90_0000_0000_0000;
/// |x| >= 38.8 (hi word 0x4043687a): for x < 0, expm1(x) rounds to -1.
const BIG_BITS: u64 = 0x4043_687a_0000_0000;
const TWO64: f64 = 18_446_744_073_709_551_616.0;
const TWO_M64: f64 = 1.0 / TWO64;

// Taylor coefficients of e^r - 1 beyond r + r^2/2; with |r| <= 2^-8.5 the
// first omitted term, r^8/8!, is below 2^-74 relative to r.
const E3: f64 = 1.0 / 6.0;
const E4: f64 = 1.0 / 24.0;
const E5: f64 = 1.0 / 120.0;
const E6: f64 = 1.0 / 720.0;
const E7: f64 = 1.0 / 5040.0;

#[inline(always)]
pub fn expm1(x: f64) -> f64 {
    dispatch_fma!(expm1_impl, expm1_fma, x)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
unsafe fn expm1_fma(x: f64) -> f64 {
    expm1_impl::<true>(x)
}

#[inline(always)]
fn expm1_impl<const HW: bool>(x: f64) -> f64 {
    let ax = x.to_bits() & 0x7fff_ffff_ffff_ffff;
    if ax.wrapping_sub(TINY_BITS) >= BIG_BITS - TINY_BITS {
        if let Some(r) = expm1_special(x) {
            return r;
        }
    }
    expm1_main::<HW>(x)
}

/// expm1 for |x| < 2^-54 or |x| >= 38.8 (including inf and NaN); None for
/// 38.8 <= x <= the overflow threshold, which the main path handles.
#[cold]
#[inline(never)]
fn expm1_special(x: f64) -> Option<f64> {
    let ax = x.to_bits() & 0x7fff_ffff_ffff_ffff;
    if ax < TINY_BITS {
        if x == 0.0 {
            return Some(x);
        }
        // x, raising INEXACT.
        let t = HUGE + x;
        return Some(x - (t - (HUGE + x)));
    }
    if ax >= 0x7ff0_0000_0000_0000 {
        if ax > 0x7ff0_0000_0000_0000 {
            return Some(x + x);
        }
        return Some(if x > 0.0 { x } else { -1.0 });
    }
    if x < 0.0 {
        // e^x < 2^-55: -1 + e^x rounds to -1 (raising INEXACT).
        return Some(TINY - 1.0);
    }
    if x > O_THRESHOLD {
        return Some(HUGE * HUGE);
    }
    None
}

/// expm1 for 2^-54 <= |x| < 38.8 and 38.8 <= x <= the overflow threshold.
#[inline(always)]
fn expm1_main<const HW: bool>(x: f64) -> f64 {
    let z = x * INV_LN2_N;
    let kd = z + SHIFT;
    let ki = kd.to_bits();
    let kd = kd - SHIFT;
    // r = x - kd ln2/N as rh + rl. kd * NEG_LN2_HI_N is exact (the constant
    // has 36 bits and |kd| < 2^17) and so is its sum with x (the result is
    // small), with or without a fused operation.
    let r1 = mla::<HW>(kd, NEG_LN2_HI_N, x);
    let p = kd * NEG_LN2_LO_N;
    let (rh, re) = two_sum(r1, p);
    let rl = re + mul_err::<HW>(kd, NEG_LN2_LO_N, p);

    // S = 2^k H_i, scaled by 2^-64 so it stays finite up to the overflow
    // threshold (and Dekker's split of it cannot overflow); the result is
    // scaled back at the end, exactly.
    let idx = ((ki & 127) << 1) as usize;
    let tail = f64::from_bits(EXP_TAB_U64[idx]);
    let s = f64::from_bits(
        EXP_TAB_U64[idx + 1]
            .wrapping_add(ki << 45)
            .wrapping_sub(64 << 52),
    );

    // q = e^r - 1 = r + r^2/2 + r^3 (1/6 + r/24 + ...), with r + r^2/2 in
    // double-double (|r| >= r^2/2, so the fast two-sum is exact).
    let r2 = rh * rh;
    let mut e0 = 0.0;
    let qh = fasttwosum(rh, 0.5 * r2, &mut e0);
    let poly = mla::<HW>(
        r2,
        mla::<HW>(rh, mla::<HW>(rh, E7, E6), E5),
        mla::<HW>(rh, E4, E3),
    );
    let ql = mla::<HW>(
        rh * r2,
        poly,
        e0 + mla::<HW>(rh, rl, rl + 0.5 * mul_err::<HW>(rh, rh, r2)),
    );
    // w = T + q + T q, with w's high part qh.
    let wl = ql + mla::<HW>(tail, qh, tail);

    // (S - 1) + S w, everything scaled by 2^-64.
    let (ah, al) = two_sum(s, -TWO_M64);
    let bh = s * qh;
    let bl = mla::<HW>(s, wl, mul_err::<HW>(s, qh, bh));
    // |S - 1| >= 2^(1/128) - 1 > 2^-7.6 > |S q| unless S = 1 (then ah = 0),
    // so the fast two-sum is exact.
    let mut e1 = 0.0;
    let h = fasttwosum(ah, bh, &mut e1);
    (h + (e1 + (al + bl))) * TWO64
}
