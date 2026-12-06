//! sinh(x) implementation.
//!
//! |x| < 1: odd Taylor series; 1 <= |x| < 22: (e^x - e^-x) / 2 with e^x as a
//! double-double; up to the overflow threshold: e^|x| / 2, computed without
//! overflowing near the threshold.

use super::exp::{exp_dd_scaled, exp_nontiny, exp_pair_dd};
use super::utils::{round_tiny, rounds_to_nearest};
use super::{fasttwosum, mla, mul_err, two_sum};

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

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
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
        return round_tiny(x, x);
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
        return finish_hyperbolic::<false>(x, s, e + tl);
    }
    if ax < SMALL {
        // (e^x - e^-x) / 2 in double-double. Both exponentials use the
        // same reduced argument with opposite signs.
        let ((eh, el), (inv, inv_lo)) = exp_pair_dd::<HW>(ax);
        let (dh, dl) = two_sum(eh, -inv);
        let sign = ux & SIGN_MASK;
        let hi = f64::from_bits(dh.to_bits() ^ sign) * 0.5;
        let lo = f64::from_bits((dl + (el - inv_lo)).to_bits() ^ sign) * 0.5;
        return finish_hyperbolic::<false>(x, hi, lo);
    }
    if ax <= EXP_HI && rounds_to_nearest() {
        return 0.5 * exp_nontiny::<HW>(ax, x.is_sign_negative());
    }
    if ax <= SINH_OVERFLOW {
        return half_exp_in_range::<HW, false>(x);
    }
    super::overflow(x.is_sign_negative())
}

/// 0.5 * e^|x| for 22 <= |x| <= SINH_OVERFLOW. The omitted exponential
/// is within 2^-63 relative, so the directed kernel's interval covers it.
///
/// Formed as 2 * (e^|x| / 4) to keep the scale finite even if e^|x| would
/// overflow. The final addition incorporates the sign and exact scaling.
#[cold]
#[inline(never)]
pub(super) fn half_exp_in_range<const HW: bool, const COSH: bool>(x: f64) -> f64 {
    let (h, l) = exp_dd_scaled::<HW>(x.abs(), -2);
    let sign = if COSH { 0 } else { x.to_bits() & SIGN_MASK };
    let hi = f64::from_bits(h.to_bits() ^ sign) * 2.0;
    let lo = f64::from_bits(l.to_bits() ^ sign) * 2.0;
    finish_hyperbolic::<COSH>(x, hi, lo)
}

/// Round the signed double-double approximation, including its error in
/// the directed modes.
#[inline(always)]
pub(super) fn finish_hyperbolic<const COSH: bool>(x: f64, hi: f64, lo: f64) -> f64 {
    if rounds_to_nearest() {
        return hi + lo;
    }
    super::exp_precision::hyperbolic_directed::<COSH>(x, hi, lo)
}
