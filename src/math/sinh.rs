//! sinh(x) implementation.
//!
//! Uses expm1 for small |x| to avoid cancellation; switches to exp for medium
//! and handles overflow for large inputs. Coefficients and thresholds mirror
//! fdlibm/glibc strategies.

use super::exp::{exp_dd, exp_nontiny as exp};
use super::{fma_internal, two_sum};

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

const TINY: f64 = 3.725_290_298_461_914e-09; // 2^-28
const EXP_HI: f64 = 709.782_712_893_384;
/// Largest |x| for which sinh(x) and cosh(x) are finite.
pub(super) const SINH_OVERFLOW: f64 = 710.475_860_073_943_9;
const SMALL: f64 = 22.0;
// High-precision split used only for the near-overflow exp(|x| - ln2) path.
// (This keeps the tail small, which matters for exp_with_tail accuracy.)
const LN2_HI_PRECISE: f64 = f64::from_bits(0x3fe6_2e42_fefa_3800);
const LN2_LO_PRECISE: f64 = f64::from_bits(0x3d2e_f357_93c7_6730);
const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;
const EXP_MASK: u64 = 0x7ff0_0000_0000_0000u64;

#[inline(always)]
pub fn sinh(x: f64) -> f64 {
    let ux = x.to_bits();
    let ax_bits = ux & !SIGN_MASK;
    if ax_bits >= EXP_MASK {
        return if ax_bits > EXP_MASK { f64::NAN } else { x };
    }
    let ax = f64::from_bits(ax_bits);
    if ax < TINY {
        return x;
    }
    if ax < 1.0 {
        // Odd Taylor series x + x^3 * P(x^2), truncated after x^21/21!
        // (next term < 2^-74 relative). The tail is at most 0.18 |x| and is
        // added with one fma, so the error stays below ~0.8 ULP (the previous
        // expm1-based forms reached 1.3 ULP).
        let z = x * x;
        let mut p = SINH_C[9];
        let mut i = 9;
        while i > 0 {
            i -= 1;
            p = fma_internal(p, z, SINH_C[i]);
        }
        return fma_internal(z * x, p, x);
    }
    if ax < SMALL {
        // (e^x - e^-x) / 2 with e^x as a double-double, so its rounding is
        // not amplified by the subtraction (the previous single-double forms
        // reached 1.17 ULP near x = 1.4).
        let (eh, el) = exp_dd(ax);
        let inv = 1.0 / eh;
        let inv_lo = (fma_internal(-inv, eh, 1.0) - inv * el) * inv;
        let (dh, dl) = two_sum(eh, -inv);
        let s = 0.5 * (dh + (dl + (el - inv_lo)));
        return if x.is_sign_negative() { -s } else { s };
    }
    if ax <= EXP_HI {
        let e = exp(ax);
        let s = 0.5 * e;
        return if x.is_sign_negative() { -s } else { s };
    }
    if ax <= SINH_OVERFLOW {
        let s = half_exp_near_overflow(ax);
        return if x.is_sign_negative() { -s } else { s };
    }
    if x.is_sign_negative() {
        f64::NEG_INFINITY
    } else {
        f64::INFINITY
    }
}

/// 0.5 * e^ax for EXP_HI < ax <= SINH_OVERFLOW, where e^ax itself overflows
/// but the result does not. This equals |sinh(x)| and cosh(x) there.
///
/// Computed as e^(ax - ln2) with ln2 split so that ax - LN2_HI_PRECISE is
/// exact; max error 0.505 ULP over the band (MPFR scan). An earlier version
/// averaged this with exp(ax/2)^2/2, which pulled results up to 1.5 ULP off.
#[cold]
#[inline(never)]
pub(super) fn half_exp_near_overflow(ax: f64) -> f64 {
    let (hi, lo) = two_sum(ax, -LN2_HI_PRECISE);
    super::exp::exp_with_tail(hi, lo - LN2_LO_PRECISE)
}
