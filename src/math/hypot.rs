//! hypot(x,y) implementation.
//!
//! Scales inputs to avoid overflow/underflow, orders by magnitude, then computes
//! sqrt(x^2+y^2) with a correction for the rounding of the sum of squares:
//! exact (double-double) with FMA, glibc's correction terms without.

use super::{mul_err, residual, sqrt, two_sum};

const SCALE: f64 = f64::from_bits(0x1a70_0000_0000_0000); // 2^-600
const LARGE_VAL: f64 = f64::from_bits(0x5fe0_0000_0000_0000); // 2^511
const TINY_VAL: f64 = f64::from_bits(0x2340_0000_0000_0000); // 2^-459
const EPS: f64 = f64::from_bits(0x3c90_0000_0000_0000); // 2^-54

#[inline(always)]
fn kernel<const HW: bool>(ax: f64, ay: f64) -> f64 {
    if HW {
        // ax^2 + ay^2 exactly as sh + sl (FMA recovers the products'
        // errors), h = sqrt(sh), and the first-order correction from the
        // exact residual sh - h^2: the result is rounded essentially once.
        // (sqrt(fma(ax, ax, ay * ay)) alone misrounded ~13% of inputs.)
        let p = ax * ax;
        let q = ay * ay;
        let (sh, se) = two_sum(p, q);
        let sl = se + (mul_err::<HW>(ax, ax, p) + mul_err::<HW>(ay, ay, q));
        let h = sqrt(sh);
        return h + (residual::<HW>(h, h, sh) + sl) / (h + h);
    }

    // glibc's correction for the rounding of ax^2 + ay^2 without FMA.
    let mut h = sqrt(ax * ax + ay * ay);
    let (t1, t2) = if h <= 2.0 * ay {
        let delta = h - ay;
        let t1 = ax * (2.0 * delta - ax);
        let t2 = (delta - 2.0 * (ax - ay)) * delta;
        (t1, t2)
    } else {
        let delta = h - ax;
        let t1 = 2.0 * delta * (ax - 2.0 * ay);
        let t2 = (4.0 * delta - ay) * ay + delta * delta;
        (t1, t2)
    };
    h -= (t1 + t2) / (2.0 * h);
    h
}

/// sqrt(x^2 + y^2) without undue overflow or underflow.
#[inline]
pub fn hypot(x: f64, y: f64) -> f64 {
    dispatch_fma!(hypot_impl, hypot_fma, x, y)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
unsafe fn hypot_fma(x: f64, y: f64) -> f64 {
    hypot_impl::<true>(x, y)
}

#[inline(always)]
fn hypot_impl<const HW: bool>(x: f64, y: f64) -> f64 {
    let mut ax = x.abs();
    let mut ay = y.abs();

    // C99 F.9.4.3: hypot(+-inf, y) is +inf even if y is a quiet NaN, so
    // check infinity before NaN (a signaling NaN still gives NaN, INVALID).
    if ax.is_infinite() || ay.is_infinite() {
        if super::is_snan(x) || super::is_snan(y) {
            return x + y;
        }
        return f64::INFINITY;
    }
    if ax.is_nan() || ay.is_nan() {
        // A NaN argument, quieted.
        return x + y;
    }

    if ax < ay {
        core::mem::swap(&mut ax, &mut ay);
    }
    if ax == 0.0 {
        return 0.0;
    }
    if ax > LARGE_VAL {
        if ay <= ax * EPS {
            return ax + ay;
        }
        return kernel::<HW>(ax * SCALE, ay * SCALE) / SCALE;
    }
    if ay < TINY_VAL {
        if ax >= ay / EPS {
            return ax + ay;
        }
        let res = kernel::<HW>(ax / SCALE, ay / SCALE) * SCALE;
        return res;
    }
    if ay <= ax * EPS {
        return ax + ay;
    }

    kernel::<HW>(ax, ay)
}

#[cfg(test)]
mod special_case_tests {
    use super::hypot;

    #[test]
    fn hypot_infinity_beats_nan() {
        for inf in [f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(hypot(inf, f64::NAN), f64::INFINITY);
            assert_eq!(hypot(f64::NAN, inf), f64::INFINITY);
            assert_eq!(hypot(inf, 1.0), f64::INFINITY);
        }
        assert!(hypot(f64::NAN, 1.0).is_nan());
        assert!(hypot(1.0, f64::NAN).is_nan());
    }
}
