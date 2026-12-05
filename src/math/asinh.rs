//! asinh(x) implementation.
//!
//! asinh(|x|) = ln(|x| + sqrt(x^2 + 1)) with the argument formed as a
//! double-double (near 0 as 1 + u with u kept exactly) and the logarithm
//! taken of that double-double, so the result is rounded essentially once.
//! For |x| >= 4, evaluate ln(2|x|) plus a series in 1/x².
//! For |x| >= 2^32, asinh(|x|) = ln(2|x|) + 1/(4x^2) - ... is ln(2|x|) to
//! within 2^-18 ULP. In directed modes an interval check resolves results
//! near a rounding boundary with a fixed-point evaluation.

use super::log::{ln_dd, ln_inverse_hyperbolic_large, ln_sum_with_sqrt_corr};
use super::utils::{round_tiny, rounds_to_nearest};
use super::{LN2_HI, LN2_LO, mul_err, residual, sqrt, two_sum};

/// Inverse hyperbolic sine.
#[inline]
pub fn asinh(x: f64) -> f64 {
    dispatch_fma!(asinh_impl, asinh_fma, x)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
unsafe fn asinh_fma(x: f64) -> f64 {
    asinh_impl::<true>(x)
}

#[inline(always)]
fn asinh_impl<const HW: bool>(x: f64) -> f64 {
    let ux = x.to_bits();
    let e = ((ux >> 52) & 0x7ff) as i32;
    let ax = f64::from_bits(ux & 0x7fff_ffff_ffff_ffffu64);

    let (h, l) = if e >= 0x3ff + 32 {
        // |x| >= 2^32, inf or NaN.
        if e == 0x7ff {
            return x + x;
        }
        let (lh, ll) = ln_dd::<HW>(ax);
        let (sh, se) = two_sum(lh, LN2_HI);
        (sh, se + (ll + LN2_LO))
    } else if ax >= 4.0 {
        ln_inverse_hyperbolic_large::<HW, false>(ax)
    } else if e >= 0x3ff - 26 {
        // 2^-26 <= |x| < 4: w = x^2 + 1 exactly as wh + wl, s = sqrt(wh)
        // and err = w - s^2 (exact), so sqrt(w) = s + err / (2s).
        let zh = ax * ax;
        let zl = mul_err::<HW>(ax, ax, zh);
        let (wh, we) = two_sum(1.0, zh);
        let s = sqrt(wh);
        let err = residual::<HW>(s, s, wh) + (we + zl);
        if ax < 1.0 {
            // Argument 1 + u with u = |x| + (s - 1); s - 1 is exact.
            let (uh, ue) = two_sum(ax, s - 1.0);
            let (ah, ae) = two_sum(1.0, uh);
            ln_sum_with_sqrt_corr::<HW>(ah, ae + ue, s, err)
        } else {
            let (ah, ae) = two_sum(ax, s);
            ln_sum_with_sqrt_corr::<HW>(ah, ae, s, err)
        }
    } else {
        // |x| < 2^-26: the correction is below the midpoint toward zero.
        return round_tiny(x, -x);
    };
    if rounds_to_nearest() {
        (h + l).copysign(x)
    } else {
        let (h, l) = if x.is_sign_negative() {
            (-h, -l)
        } else {
            (h, l)
        };
        super::log_precision::asinh_directed(x, h, l)
    }
}
