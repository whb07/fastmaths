//! log1p(x) implementation.
//!
//! For |x| < 2^-4, ln's near-1 polynomial in x itself (x is the exact
//! argument there). The software-FMA table reduces x directly when 1 + x
//! is in [1/2, 2). The general kernel evaluates ln(h) + l/h for h + l =
//! 1 + x. A fixed-point fallback resolves directed rounding close to a
//! representable value.

use super::log::{ln_dd, ln_of_dd, ln1p_near1, log1p_table_soft};
use super::log_precision::{finish_log1p, log1p_directed};
use super::utils::rounds_to_nearest;

const TWO_M4: u64 = 0x3fb0_0000_0000_0000; // 2^-4
const TWO_M35: u64 = 0x3dc0_0000_0000_0000; // 2^-35
const TWO_M54: u64 = 0x3c90_0000_0000_0000; // 2^-54
const TWO_M500: u64 = 0x20b0_0000_0000_0000; // 2^-500
pub(super) const TWO_53: f64 = f64::from_bits(0x4340_0000_0000_0000);

/// ln(1 + x), accurate also for x near 0.
#[inline]
pub fn log1p(x: f64) -> f64 {
    dispatch_fma!(log1p_impl, log1p_fma, x)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
unsafe fn log1p_fma(x: f64) -> f64 {
    log1p_impl::<true>(x)
}

#[inline(always)]
fn log1p_impl<const HW: bool>(x: f64) -> f64 {
    let ax = x.to_bits() & 0x7fff_ffff_ffff_ffff;
    if ax < TWO_M4 {
        if ax < TWO_M35 {
            return log1p_tiny::<HW>(x);
        }
        let (h, l) = ln1p_near1::<HW>(x);
        return finish_log1p(x, h, l);
    }
    if x > -1.0 && x < TWO_53 {
        let h = 1.0 + x;
        if !HW {
            if let Some((hi, lo)) = log1p_table_soft(x, h) {
                return finish_log1p(x, hi, lo);
            }
        }
        // 1 + x = h + l. Sterbenz covers h - 1 for h in [0.5, 2].
        // Below 0.5 the initial sum is exact, and above 2 the spacing
        // through 2^53 allows exact subtraction of 1. Then |l/h| <= 2^-52.
        let l = x - (h - 1.0);
        let (lh, ll) = ln_of_dd::<HW>(h, l);
        return finish_log1p(x, lh, ll);
    }
    log1p_special::<HW>(x)
}

/// |x| < 2^-35: x - x^2/2 (x^3/3 is below 2^-18 ULP).
#[inline(always)]
fn log1p_tiny<const HW: bool>(x: f64) -> f64 {
    let ax = x.to_bits() & 0x7fff_ffff_ffff_ffff;
    if ax < TWO_M500 {
        return log1p_tiniest(x);
    }
    // x^2 / 2 >= 2^-1001 stays normal: no spurious UNDERFLOW.
    if ax < TWO_M54 || rounds_to_nearest() {
        return super::mla::<HW>(-0.5 * x, x, x);
    }
    log1p_directed(x, x, (-0.5 * x) * x)
}

/// |x| < 2^-500, where x^2 would underflow: log1p(x) is x less a tiny
/// positive amount (x^2/2 < 2^-500 ulp(x)), which only shows when rounding
/// down (or toward zero for x > 0). Applied at x 2^200, so that it neither
/// underflows nor vanishes, and scaled back exactly for normal results.
#[cold]
#[inline(never)]
fn log1p_tiniest(x: f64) -> f64 {
    if x == 0.0 {
        return x; // log1p(+-0) = +-0, exact
    }
    const UP: f64 = f64::from_bits(0x4c70_0000_0000_0000); // 2^200
    const DOWN: f64 = f64::from_bits(0x3370_0000_0000_0000); // 2^-200
    const EPS: f64 = f64::from_bits(0x3c30_0000_0000_0000); // 2^-60
    let t = x * UP;
    let t = t - t.abs() * EPS;
    if x.abs() < f64::MIN_POSITIVE {
        // A subnormal result is tiny and inexact: raise UNDERFLOW (as glibc
        // does) even when the scaling back happens to be exact.
        super::utils::raise_underflow();
    }
    t * DOWN
}

/// x <= -1, x >= 2^53, NaN and infinities.
#[cold]
#[inline(never)]
fn log1p_special<const HW: bool>(x: f64) -> f64 {
    if x >= TWO_53 {
        if x == f64::INFINITY {
            return x;
        }
        // 1 + x = x (1 + 1/x): ln(x) + 1/x, the 1/x capped at 2^-1000
        // (far below the rounding of ln(x)) so that it does not underflow.
        let (lh, ll) = ln_dd::<HW>(x);
        let inv = 1.0 / x.min(f64::from_bits(0x7e70_0000_0000_0000)); // 2^1000
        return finish_log1p(x, lh, ll + inv);
    }
    if x == -1.0 {
        return super::utils::div_by_zero(-1.0);
    }
    // A NaN (returned quieted), or x < -1 (NaN, INVALID).
    if x.is_nan() {
        x + x
    } else {
        super::domain_nan(x)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn log1p_special_values() {
        assert_eq!(log1p(0.0).to_bits(), 0.0f64.to_bits());
        assert_eq!(log1p(-0.0).to_bits(), (-0.0f64).to_bits());
        assert_eq!(log1p(-1.0), f64::NEG_INFINITY);
        assert_eq!(log1p(f64::INFINITY), f64::INFINITY);
        assert!(log1p(f64::NEG_INFINITY).is_nan());
        assert!(log1p(-1.5).is_nan());
        assert!(log1p(f64::NAN).is_nan());
        let sub = f64::from_bits(1);
        assert_eq!(log1p(sub), sub);
        assert_eq!(log1p(-sub), -sub);
        assert_eq!(log1p(1e-300), 1e-300);
        assert_eq!(log1p(f64::MAX), 709.782712893384);
    }
}
