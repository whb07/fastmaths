//! sinh(x) implementation.
//!
//! |x| < 1: odd Taylor series; 1 <= |x| < 22: (e^x - e^-x) / 2 with e^x as a
//! double-double; up to the overflow threshold: e^|x| / 2, computed without
//! overflowing near the threshold.

use super::arch::{Rounding, rounding_mode};
use super::exp::{exp_dd, exp_dd_scaled, exp_nontiny};
use super::{fasttwosum, mla, mul_err, residual, two_sum};

/// 1/(2k+1)! for k = 1..=10, correctly rounded.
const SINH_C: [f64; 10] = [
    f64::from_bits(0x3fc5_5555_5555_5555),
    f64::from_bits(0x3f81_1111_1111_1111),
    f64::from_bits(0x3f2a_01a0_1a01_a01a),
    f64::from_bits(0x3ec7_1de3_a556_c734),
    f64::from_bits(0x3e5a_e645_67f5_44e4),
    f64::from_bits(0x3de6_1246_13a8_6d09),
    f64::from_bits(0x3d6a_e7f3_e733_b81f),
    f64::from_bits(0x3ce9_52c7_7030_ad4a),
    f64::from_bits(0x3c62_f49b_4681_4157),
    f64::from_bits(0x3bd7_1b8e_f6dc_f572),
];

/// 1/3! - SINH_C[0].
const SINH_C0_LO: f64 = f64::from_bits(0x3c65_5555_5555_5555);

const TINY: f64 = 3.725_290_298_461_914e-09; // 2^-28
const EXP_HI: f64 = 709.782_712_893_384;
/// Largest |x| for which sinh(x) and cosh(x) are finite.
pub(super) const SINH_OVERFLOW: f64 = 710.475_860_073_943_9;
const SMALL: f64 = 22.0;
const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;
const EXP_MASK: u64 = 0x7ff0_0000_0000_0000u64;

/// Hyperbolic sine.
#[inline]
pub fn sinh(x: f64) -> f64 {
    dispatch_fma!(sinh_impl, sinh_fma, x)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
unsafe fn sinh_fma(x: f64) -> f64 {
    sinh_impl::<true>(x)
}

#[inline(always)]
fn sinh_impl<const HW: bool>(x: f64) -> f64 {
    let ux = x.to_bits();
    let ax_bits = ux & !SIGN_MASK;
    if ax_bits >= EXP_MASK {
        return if ax_bits > EXP_MASK { x + x } else { x };
    }
    let ax = f64::from_bits(ax_bits);
    if ax < TINY {
        return sinh_tiny(x);
    }
    if ax < 1.0 {
        // Odd Taylor series x + x^3 P(x^2), truncated after x^21/21! (next
        // term < 2^-74 relative). The tail, up to 0.18 |x|, is formed in
        // double-double (x^3, and P's leading 1/3!) so that its error stays
        // far below the final rounding in every rounding mode (in one double,
        // rounding toward zero reached 1.43 ULP).
        let z = x * x;
        let zl = mul_err::<HW>(x, x, z);
        let x3 = z * x;
        let x3l = mla::<HW>(zl, x, mul_err::<HW>(z, x, x3));
        let mut q = SINH_C[9];
        for &c in SINH_C[1..9].iter().rev() {
            q = mla::<HW>(q, z, c);
        }
        let mut pl = 0.0;
        let ph = fasttwosum(SINH_C[0], z * q, &mut pl);
        let pl = pl + SINH_C0_LO;
        let th = x3 * ph;
        let tl = mla::<HW>(x3, pl, mla::<HW>(x3l, ph, mul_err::<HW>(x3, ph, th)));
        let mut e = 0.0;
        let s = fasttwosum(x, th, &mut e);
        return s + (e + tl);
    }
    if ax < SMALL {
        // (e^x - e^-x) / 2 with e^x as a double-double, so its rounding is
        // not amplified by the subtraction (in single double it reaches
        // 1.17 ULP near x = 1.4).
        let (eh, el) = exp_dd::<HW>(ax);
        let inv = 1.0 / eh;
        let inv_lo = (residual::<HW>(inv, eh, 1.0) - inv * el) * inv;
        let (dh, dl) = two_sum(eh, -inv);
        return 0.5 * signed_sum(dh, dl + (el - inv_lo), ux & SIGN_MASK);
    }
    if ax <= EXP_HI {
        return 0.5 * exp_nontiny::<HW>(ax, x.is_sign_negative());
    }
    if ax <= SINH_OVERFLOW {
        return half_exp_near_overflow::<HW>(ax, ux & SIGN_MASK);
    }
    super::overflow(x.is_sign_negative())
}

#[cold]
#[inline(never)]
fn sinh_tiny(x: f64) -> f64 {
    if x == 0.0 {
        return x;
    }
    // The exact result is less than half an ULP farther from zero than x.
    let away = matches!(
        (x.is_sign_negative(), rounding_mode()),
        (false, Rounding::Up) | (true, Rounding::Down)
    );
    f64::from_bits(x.to_bits() + u64::from(away))
}

#[inline(always)]
fn signed_sum(hi: f64, lo: f64, sign: u64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    {
        use core::arch::x86_64::{_mm_cvtsd_f64, _mm_set_sd, _mm_xor_pd};
        // SAFETY: SSE2 is part of the x86_64 baseline. Keep the low part
        // in an FP register while applying the sign before the addition.
        unsafe {
            let sign = _mm_set_sd(f64::from_bits(sign));
            _mm_cvtsd_f64(_mm_xor_pd(_mm_set_sd(hi), sign))
                + _mm_cvtsd_f64(_mm_xor_pd(_mm_set_sd(lo), sign))
        }
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        f64::from_bits(hi.to_bits() ^ sign) + f64::from_bits(lo.to_bits() ^ sign)
    }
}

/// 0.5 * e^ax for EXP_HI < ax <= SINH_OVERFLOW, where e^ax itself overflows
/// but the result does not. This equals |sinh(x)| and cosh(x) there.
///
/// Formed as 2 * (e^ax / 4): `exp_dd_scaled` keeps its scale finite, the
/// double-double sum is rounded once, and the doubling is exact (max error
/// ~0.5 ULP).
#[cold]
#[inline(never)]
pub(super) fn half_exp_near_overflow<const HW: bool>(ax: f64, sign: u64) -> f64 {
    let (h, l) = exp_dd_scaled::<HW>(ax, -2);
    2.0 * signed_sum(h, l, sign)
}
