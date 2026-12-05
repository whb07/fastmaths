//! exp2(x) implementation.
//!
//! Splits x into integer k and fractional r, uses a 2^(i/N) lookup table (N=128)
//! and a polynomial for 2^r on a small interval. Handles overflow/underflow
//! boundaries explicitly; constants sourced from glibc/core-math.

use super::{exp::EXP_TAB_U64, f64_from_bits, f64_to_bits};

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
fn nearest_k(x: f64, kd: f64, ki: u64, r: f64) -> (f64, u64, f64) {
    let step = if r > 0.0 { 1.0 } else { -1.0 };
    let kd = kd + step / N as f64;
    (kd, ki.wrapping_add(step as i64 as u64), x - kd)
}

const C1: f64 = f64::from_bits(0x3fe6_2e42_fefa_39ef);
const C2: f64 = f64::from_bits(0x3fce_bfbd_ff82_c424);
const C3: f64 = f64::from_bits(0x3fac_6b08_d70c_f4b5);
const C4: f64 = f64::from_bits(0x3f83_b2ab_d246_50cc);
const C5: f64 = f64::from_bits(0x3f55_d7e0_9b4e_3a84);

#[cfg(target_arch = "x86_64")]
use super::fma_hw as fma_f64;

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
        if y == 0.0 {
            y = 0.0;
        }
    }
    f64::from_bits(0x0010_0000_0000_0000) * y
}

#[inline]
fn exp2_generic(x: f64) -> f64 {
    // One test for everything unusual (as in glibc): |x| < 2^-54, |x| >= 512,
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
    let mut kd = kd - EXP2_SHIFT;
    let mut r = x - kd;
    if r.abs() > R_MAX {
        (kd, ki, r) = nearest_k(x, kd, ki, r);
    }

    let idx = ((ki as usize) & ((N - 1) as usize)) << 1;
    let top = ki << (52 - EXP_TABLE_BITS);
    let tail = f64_from_bits(unsafe { *EXP_TAB_U64.get_unchecked(idx) });
    let sbits = unsafe { *EXP_TAB_U64.get_unchecked(idx + 1) }.wrapping_add(top);
    let scale = f64_from_bits(sbits);

    let r2 = r * r;
    let tmp = tail + r * C1 + r2 * (C2 + r * C3) + r2 * r2 * (C4 + r * C5);

    let k = (kd * N as f64) as i64;
    let k_adj = k + (1023 * N as i64);
    // Results below ~2^-895 also take the rescaling special case: the
    // separately rounded scale * tmp below can be subnormal (a spurious
    // UNDERFLOW) even when the sum is normal.
    if k_adj < (128 * N) as i64 || k_adj >= (2047 * N as i64) {
        return specialcase(tmp, sbits, k);
    }

    scale + scale * tmp
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "fma")]
unsafe fn exp2_fma(x: f64) -> f64 {
    // One test for everything unusual (as in glibc): |x| < 2^-54, |x| >= 512,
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
    let mut kd = kd - EXP2_SHIFT;
    let mut r = x - kd;
    if r.abs() > R_MAX {
        (kd, ki, r) = nearest_k(x, kd, ki, r);
    }

    let idx = ((ki as usize) & ((N - 1) as usize)) << 1;
    let top = ki << (52 - EXP_TABLE_BITS);
    let tail = f64_from_bits(unsafe { *EXP_TAB_U64.get_unchecked(idx) });
    let sbits = unsafe { *EXP_TAB_U64.get_unchecked(idx + 1) }.wrapping_add(top);
    let scale = f64_from_bits(sbits);

    let r2 = r * r;
    let t1 = unsafe { fma_f64(r, C1, tail) };
    let t2 = unsafe { fma_f64(r, C3, C2) };
    let t3 = unsafe { fma_f64(r, C5, C4) };
    let tmp = unsafe { fma_f64(r2, t2, t1) };
    let tmp = unsafe { fma_f64(r2 * r2, t3, tmp) };

    let k = (kd * N as f64) as i64;
    let k_adj = k + (1023 * N as i64);
    if k_adj < N as i64 || k_adj >= (2047 * N as i64) {
        return specialcase(tmp, sbits, k);
    }

    unsafe { fma_f64(scale, tmp, scale) }
}

/// 2^x.
#[inline]
pub fn exp2(x: f64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    if super::fma_available() {
        // SAFETY: fma_available() checked that the CPU supports FMA.
        return unsafe { exp2_fma(x) };
    }
    exp2_generic(x)
}
