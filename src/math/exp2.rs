//! exp2(x) implementation.
//!
//! SPDX-License-Identifier: MIT
//! Algorithm structure adapted from Arm `optimized-routines`
//! (Copyright (c) 2018-2024, Arm Limited.). See `THIRD_PARTY_NOTICES`.
//!
//! Splits x into integer k and fractional r, uses a 2^(i/N) lookup table (N=128)
//! and a polynomial for 2^r on a small interval. Handles overflow/underflow
//! boundaries explicitly; polynomial coefficients are generated with MPFR by
//! `scripts/generate_exp_log_tables.c`.

use super::arch::HAS_ROUNDING_MODE;
use super::exp_precision::exp_directed;
use super::fixed::Base;
use super::utils::rounds_to_nearest;
use super::{exp::EXP_TAB_U64, f64_from_bits, f64_to_bits, mla};

/// Biased exponents of 2^-54 and 512, for the single range test.
const TOP_TINY: u32 = 0x3c9;
const TOP_512: u32 = 0x408;

const EXP_TABLE_BITS: u32 = 7;
const N: u64 = 1u64 << EXP_TABLE_BITS;
const EXP2_SHIFT: f64 = f64::from_bits(0x42c8_0000_0000_0000); // 0x1.8p45

/// Just above 1/2N, the largest |r| with k = round(x N).
const R_MAX: f64 = 0.003_91;

/// In directed rounding modes `x + EXP2_SHIFT` rounds x N to its floor or
/// ceiling, leaving |r| up to 1/N, twice the polynomial's interval (exp2 was
/// 1.27 ULP off rounding down): step k to the nearest integer. A branch, so
/// round-to-nearest pays no latency for it.
#[cold]
#[inline(always)]
fn nearest_k(x: f64, kd: f64, ki: u64, r: f64) -> (u64, f64) {
    let step = if r > 0.0 { 1.0 } else { -1.0 };
    let kd = kd + step / N as f64;
    (ki.wrapping_add(step as i64 as u64), x - kd)
}

const C1: f64 = f64::from_bits(0x3fe62e42fefa39ef);
const C2: f64 = f64::from_bits(0x3fcebfbdff82c3fb);
const C3: f64 = f64::from_bits(0x3fac6b08d704a020);
const C4: f64 = f64::from_bits(0x3f83b2abd4ad2543);
const C5: f64 = f64::from_bits(0x3f55d88037824728);

/// Result for k (the exponent of the table scale) outside the normal range,
/// computed without intermediate overflow or underflow. Shared with exp10,
/// which uses the same table and the same k convention.
#[cold]
#[inline(never)]
pub(super) fn specialcase(tmp: f64, sbits: u64, k: i64) -> f64 {
    if k > 0 {
        let sbits = sbits.wrapping_sub(1u64 << 52);
        let scale = f64_from_bits(sbits);
        let y = 2.0 * (scale + scale * tmp);
        return y;
    }

    let sbits = sbits.wrapping_add(1022u64 << 52);
    let scale = f64_from_bits(sbits);
    let mut y = scale + scale * tmp;
    if y < 1.0 {
        let lo = scale - y + scale * tmp;
        let hi = 1.0 + y;
        let lo = 1.0 - hi + y + lo;
        y = (hi + lo) - 1.0;
        // Grid rounding makes the final scaling exact; raise UNDERFLOW on
        // inexact tiny results (exact powers of two have tmp == 0.0).
        if (y < 1.0 || !cfg!(any(target_arch = "x86", target_arch = "x86_64"))) && tmp != 0.0 {
            super::utils::raise_underflow();
        }
        if y == 0.0 {
            y = 0.0;
        }
    }
    f64::from_bits(0x0010_0000_0000_0000) * y
}

#[inline(always)]
fn exp2_impl<const HW: bool>(x: f64) -> f64 {
    // One test for everything unusual: |x| < 2^-54, |x| >= 512,
    // inf or NaN. Tiny x returns early so the reduction cannot raise a
    // spurious UNDERFLOW; 512 <= |x| in range falls through.
    let abstop = ((f64_to_bits(x) >> 52) & 0x7ff) as u32;
    if abstop.wrapping_sub(TOP_TINY) >= TOP_512 - TOP_TINY {
        if abstop < TOP_TINY {
            return 1.0 + x;
        }
        if x.is_nan() {
            return x + x;
        }
        if x.is_infinite() {
            return if x.is_sign_positive() {
                f64::INFINITY
            } else {
                0.0
            };
        }
        if x >= 1024.0 {
            return super::overflow(false);
        }
        if x <= -1075.0 {
            return super::underflow(false);
        }
    }

    let kd = x + EXP2_SHIFT;
    let mut ki = f64_to_bits(kd);
    let kd = kd - EXP2_SHIFT;
    let mut r = x - kd;
    if HAS_ROUNDING_MODE {
        // Skip the inexact probe for integer x. Both the reduced argument
        // and the fractional table index are then zero in every mode.
        let fractional = (r.to_bits() << 1) | (ki & (N - 1));
        if fractional != 0 && !rounds_to_nearest() {
            return exp_directed::<HW>(x, Base::Two);
        }
    } else if r.abs() > R_MAX {
        (ki, r) = nearest_k(x, kd, ki, r);
    }

    let idx = ((ki as usize) & ((N - 1) as usize)) << 1;
    let top = ki << (52 - EXP_TABLE_BITS);
    let tail = f64_from_bits(unsafe { *EXP_TAB_U64.get_unchecked(idx) });
    let sbits = unsafe { *EXP_TAB_U64.get_unchecked(idx + 1) }.wrapping_add(top);
    let scale = f64_from_bits(sbits);

    let r2 = r * r;
    let t1 = mla::<HW>(r, C1, tail);
    let t2 = mla::<HW>(r, C3, C2);
    let t3 = mla::<HW>(r, C5, C4);
    let tmp = mla::<HW>(r2, t2, t1);
    let tmp = mla::<HW>(r2 * r2, t3, tmp);

    // The shift has zero low bits, so ki's low word is the signed k.
    let k = ki as i32;
    let k_adj = k + 1023 * N as i32;
    // Results below ~2^-895 also take the rescaling special case: the
    // separately rounded scale * tmp below can be subnormal (a spurious
    // UNDERFLOW) even when the sum is normal.
    let min_scale = if HW { N } else { 128 * N };
    if k_adj < min_scale as i32 || k_adj >= (2047 * N) as i32 {
        return specialcase(tmp, sbits, i64::from(k));
    }

    mla::<HW>(scale, tmp, scale)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn exp2_fma(x: f64) -> f64 {
    exp2_impl::<true>(x)
}

/// 2^x.
#[inline]
pub fn exp2(x: f64) -> f64 {
    dispatch_fma!(exp2_impl, exp2_fma, x)
}
