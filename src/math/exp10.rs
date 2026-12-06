//! exp10(x) implementation.
//!
//! SPDX-License-Identifier: MIT
//! Algorithm structure adapted from Arm `optimized-routines`
//! (Copyright (c) 2018-2024, Arm Limited.). See `THIRD_PARTY_NOTICES`.
//!
//! Reduces x by k * log10(2) / N (split into high and low parts), evaluates
//! its own short polynomial, and scales by 2^(k/N) from the table shared with
//! exp/exp2 (`EXP_TAB_U64`); extreme results use exp2's `specialcase`.

use super::exp::EXP_TAB_U64;
use super::exp_precision::exp_directed;
use super::exp2::specialcase;
use super::fixed::Base;
use super::utils::rounds_to_nearest;
use super::{f64_from_bits, f64_to_bits, mla};

const EXP_TABLE_BITS: u32 = 7;
const N: u64 = 1u64 << EXP_TABLE_BITS;
const SHIFT: f64 = f64::from_bits(0x4338_0000_0000_0000);

/// Just above log10(2)/2N, the largest |r| with k = round(z).
const R_MAX: f64 = 0.001_177;
const INVLOG10_2N: f64 = f64::from_bits(0x407a_934f_0979_a371);
const NEGLOG10_2HI_N: f64 = f64::from_bits(0xbf63_4413_50a0_0000);
const NEGLOG10_2LO_N: f64 = f64::from_bits(0x3d10_c021_9dc1_da99);

const EXP10_C0: f64 = f64::from_bits(0x40026bb1bbb55516);
const EXP10_C1: f64 = f64::from_bits(0x40053524c73ce951);
const EXP10_C2: f64 = f64::from_bits(0x4000470591de2c48);
const EXP10_C3: f64 = f64::from_bits(0x3ff2bd766a35de74);
const EXP10_C4: f64 = f64::from_bits(0x3fe142a03c6a6acd);

const OFLOW_BOUND: f64 = f64::from_bits(0x4073_4413_509f_79ff);
/// Largest f64 with 10^x < 2^-1075 (underflows to 0 in round-to-nearest).
const UFLOW_BOUND: f64 = f64::from_bits(0xc074_39b7_46e3_6b53);
const TINY_BOUND: f64 = f64::from_bits(0x3c70_0000_0000_0000);

// 10^n = 5^n * 2^n is exactly representable through n = 22 because 5^22
// fits in 53 bits. Every larger nonnegative integer power needs more bits.
pub(super) const POWERS_OF_TEN: [f64; 23] = [
    1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16,
    1e17, 1e18, 1e19, 1e20, 1e21, 1e22,
];

#[cold]
#[inline(never)]
fn exact_power(x: f64) -> Option<f64> {
    if !(1.0..=22.0).contains(&x) {
        return None;
    }
    let n = x as i32;
    (f64::from(n) == x).then_some(POWERS_OF_TEN[n as usize])
}

/// 10^x.
#[inline(always)]
pub fn exp10(x: f64) -> f64 {
    dispatch_fma!(exp10_impl, exp10_fma, x)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn exp10_fma(x: f64) -> f64 {
    exp10_impl::<true>(x)
}

#[inline(always)]
fn exp10_impl<const HW: bool>(x: f64) -> f64 {
    // One test for everything unusual: |x| < 2^-56, |x| >= 256, inf or NaN
    // (the over/underflow bounds ~308.25 and ~-323.61 both lie beyond 256).
    let ix = f64_to_bits(x);
    let abstop = ((ix >> 52) & 0x7ff) as u32;
    if abstop.wrapping_sub(0x3c7) >= 0x407 - 0x3c7 {
        if !x.is_finite() {
            return if x.is_nan() {
                x + x
            } else if x.is_sign_positive() {
                f64::INFINITY
            } else {
                0.0
            };
        }
        if x.abs() < TINY_BOUND {
            return 1.0 + x;
        }
        if x >= OFLOW_BOUND {
            return super::overflow(false);
        }
        if x <= UFLOW_BOUND {
            return super::underflow(false);
        }
    }

    // Every integer from 1 to 22 has at least 48 trailing zero bits and lies in
    // [0x3ff0_0000_0000_0000, 0x4036_0000_0000_0000]. Check before reduction so
    // exact powers raise no INEXACT.
    if (ix << 16) == 0 && (0x3ff0_0000_0000_0000..=0x4036_0000_0000_0000).contains(&ix) {
        if let Some(power) = exact_power(x) {
            return power;
        }
    }
    if !rounds_to_nearest() {
        return exp_directed::<HW>(x, Base::Ten);
    }

    let kd = mla::<HW>(x, INVLOG10_2N, SHIFT);
    let mut ki = f64_to_bits(kd);
    let mut kd = kd - SHIFT;
    let mut r = mla::<HW>(kd, NEGLOG10_2LO_N, mla::<HW>(kd, NEGLOG10_2HI_N, x));
    if !super::arch::HAS_ROUNDING_MODE && r.abs() > R_MAX {
        // Directed rounding modes round z to its floor or ceiling, leaving
        // |r| up to log10(2)/N, twice the polynomial's interval (exp10 was
        // 1.19 ULP off rounding down): step k to the nearest integer.
        let step = if r > 0.0 { 1.0 } else { -1.0 };
        kd += step;
        ki = ki.wrapping_add(step as i64 as u64);
        r = mla::<HW>(kd, NEGLOG10_2LO_N, mla::<HW>(kd, NEGLOG10_2HI_N, x));
    }
    // The shift has zero low bits, so ki's low word is the signed k.
    let k = i64::from(ki as i32);

    let idx = ((ki as usize) & ((N - 1) as usize)) << 1;
    let top = ki << (52 - EXP_TABLE_BITS);
    let tail = f64_from_bits(unsafe { *EXP_TAB_U64.get_unchecked(idx) });
    let sbits = unsafe { *EXP_TAB_U64.get_unchecked(idx + 1) }.wrapping_add(top);
    let scale = f64_from_bits(sbits);

    let r2 = r * r;
    let p = mla::<HW>(r, EXP10_C1, EXP10_C0);
    let y = mla::<HW>(r2, EXP10_C4, mla::<HW>(r, EXP10_C3, EXP10_C2));
    let y = mla::<HW>(r2, y, p);
    let tmp = mla::<HW>(y, r, tail);

    let k_adj = k + (1023 * N as i64);
    // Results below ~2^-895 also go through the rescaling special case:
    // without FMA, scale * tmp is rounded separately and can be subnormal
    // (raising a spurious UNDERFLOW) even when the sum is normal.
    let min_scale = if HW { N as i64 } else { (128 * N) as i64 };
    if k_adj < min_scale || k_adj >= (2047 * N as i64) {
        return specialcase(tmp, sbits, k);
    }

    mla::<HW>(scale, tmp, scale)
}
