//! asinh(x) implementation.
//!
//! For |x| < 1/4 use ln(1 + u), keeping u and the square-root residual
//! in the logarithm's low part. For 1/4 <= |x| < 4, use midpoint Taylor
//! polynomials on intervals of width 1/32.
//! For |x| >= 4, evaluate ln(2|x|) plus a series in 1/x².
//! For |x| >= 2^32, asinh(|x|) = ln(2|x|) + 1/(4x^2) - ... is ln(2|x|) to
//! within 2^-18 ULP. In directed modes an interval check resolves results
//! near a rounding boundary with a fixed-point evaluation.

mod table;

use super::log::{ln_dd, ln_inverse_hyperbolic_large, ln_sum_with_sqrt_corr};
use super::utils::{round_tiny, rounds_to_nearest};
use super::{LN2_HI, LN2_LO, mla, mul_err, residual, sqrt, two_sum};

/// Inverse hyperbolic sine.
#[inline]
pub fn asinh(x: f64) -> f64 {
    dispatch_fma!(asinh_impl, asinh_fma, x)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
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
    } else if e >= 0x3ff - 2 {
        asinh_table::<HW>(ax)
    } else if e >= 0x3ff - 26 {
        // 2^-26 <= |x| < 1/4: form w = x^2 + 1 as a double-double.
        // Correct s = sqrt(wh) by (w - s^2) / (2s).
        let zh = ax * ax;
        let zl = mul_err::<HW>(ax, ax, zh);
        let (wh, we) = two_sum(1.0, zh);
        let s = sqrt(wh);
        let err = residual::<HW>(s, s, wh) + (we + zl);
        // Argument 1 + u with u = |x| + (s - 1); s - 1 is exact.
        let (uh, ue) = two_sum(ax, s - 1.0);
        let (ah, ae) = two_sum(1.0, uh);
        ln_sum_with_sqrt_corr::<HW>(ah, ae + ue, s, err)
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

/// Evaluate the polynomial near c = (k + 1/2) / 32. In the expansion of
/// asinh'(c + d) = ((c + d + i) (c + d - i))^-1/2, the magnitude of each
/// coefficient of d^n is bounded by (1 + c^2)^(-(n + 1) / 2). Integrating
/// the omitted terms for |d| <= 1/64 bounds the tail by 2^-63.
#[inline(always)]
fn asinh_table<const HW: bool>(x: f64) -> (f64, f64) {
    // SAFETY: 32x is in [8, 128), which fits in i32.
    let k = unsafe { (x * 32.0).to_int_unchecked::<i32>() };
    let d = x - (f64::from(k) + 0.5) * (1.0 / 32.0);
    let g = &table::COEFFICIENTS[((k - 8) as usize).min(119)];
    // Round d on the 2^-25 grid. The high slope is a multiple of 2^-26,
    // so both its product with dh and the sum with G0 high are exact.
    const BIAS: f64 = 201_326_592.0; // 1.5 * 2^27
    let dh = (d + BIAS) - BIAS;
    let dl = d - dh;
    let h = mla::<HW>(g[2], dh, g[0]);
    let linear = mla::<HW>(g[2], dl, mla::<HW>(g[3], d, g[1]));
    let d2 = d * d;
    let d4 = d2 * d2;
    let p2 = mla::<HW>(d, g[5], g[4]);
    let p4 = mla::<HW>(d, g[7], g[6]);
    let p6 = mla::<HW>(d, g[9], g[8]);
    let p8 = mla::<HW>(d, g[11], g[10]);
    let p = mla::<HW>(d4, mla::<HW>(d2, p8, p6), mla::<HW>(d2, p4, p2));
    (h, mla::<HW>(d2, p, linear))
}
