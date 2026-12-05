//! cosh(x) implementation.
//!
//! |x| < 22: (e^x + e^-x) / 2 with e^x as a double-double; beyond that e^|x| / 2,
//! shared with sinh near the overflow threshold. Even: cosh(-x) = cosh(x).

use super::arch::{Rounding, rounding_mode};
use super::exp::{exp_dd, exp_nontiny, exp_pair_dd};
use super::sinh::{SINH_OVERFLOW, finish_hyperbolic, half_exp_in_range};
use super::utils::rounds_to_nearest;
use super::{fasttwosum, residual};

const TINY: f64 = 3.725_290_298_461_914e-09; // 2^-28
const EXP_HI: f64 = 709.782_712_893_384;
const SMALL: f64 = 22.0;
const TINY_BITS: u64 = TINY.to_bits();
const TINY_SQ_SAFE_BITS: u64 = 0x3c80_0000_0000_0000; // 2^-55
const HALF_BITS: u64 = 0.5f64.to_bits();
const SMALL_BITS: u64 = SMALL.to_bits();
const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;
const EXP_MASK: u64 = 0x7ff0_0000_0000_0000u64;

/// Hyperbolic cosine.
#[inline]
pub fn cosh(x: f64) -> f64 {
    dispatch_fma!(cosh_impl, cosh_fma, x)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
unsafe fn cosh_fma(x: f64) -> f64 {
    cosh_impl::<true>(x)
}

#[inline(always)]
fn cosh_impl<const HW: bool>(x: f64) -> f64 {
    let ux = x.to_bits() & !SIGN_MASK;
    if ux >= EXP_MASK {
        return if ux > EXP_MASK { x + x } else { f64::INFINITY };
    }
    if ux < TINY_BITS {
        // x*x/2 < 2^-111 below 2^-55. Select the rounded result directly
        // so x * x cannot raise a spurious UNDERFLOW.
        if ux < TINY_SQ_SAFE_BITS {
            let up = ux != 0 && rounding_mode() == Rounding::Up;
            return f64::from_bits(1.0f64.to_bits() + u64::from(up));
        }
        return 1.0 + x * x * 0.5;
    }
    let ax = f64::from_bits(ux);
    if ux < SMALL_BITS {
        let ((eh, el), (inv, inv_lo)) = if ux < HALF_BITS {
            // Computing the two exponentials independently can lose
            // monotonicity close to 1. The reciprocal shares the positive
            // exponential's error, which cancels to first order in the sum.
            let (eh, el) = exp_dd::<HW>(ax);
            let inv = 1.0 / eh;
            let inv_lo = (residual::<HW>(inv, eh, 1.0) - inv * el) * inv;
            ((eh, el), (inv, inv_lo))
        } else {
            exp_pair_dd::<HW>(ax)
        };
        let mut sl = 0.0;
        let sh = fasttwosum(eh, inv, &mut sl);
        return finish_hyperbolic::<true>(ax, 0.5 * sh, 0.5 * (sl + (el + inv_lo)));
    }
    if ax < EXP_HI && rounds_to_nearest() {
        return 0.5 * exp_nontiny::<HW>(ax, false);
    }
    // e^ax overflows from EXP_HI on, but 0.5 * e^ax stays finite up to
    // SINH_OVERFLOW (~710.4759); there cosh(x) == |sinh(x)| in double precision.
    if ax <= SINH_OVERFLOW {
        return half_exp_in_range::<HW, true>(ax);
    }
    super::overflow(false)
}

#[cfg(test)]
mod tests {
    use super::cosh;
    use crate::math::sinh::SINH_OVERFLOW;

    #[test]
    fn cosh_is_finite_up_to_the_true_overflow_threshold() {
        // Correctly rounded values (MPFR). cosh used to return inf from
        // ~709.78 on, although the result only overflows past ~710.4759.
        let cases = [
            (709.782712893385, 8.988465674320563e307),
            (710.0, 1.1169973830808555e308),
            (SINH_OVERFLOW, 1.7976931348621744e308),
        ];
        for (x, expected) in cases {
            assert_eq!(cosh(x), expected, "cosh({x})");
            assert_eq!(cosh(-x), expected, "cosh(-{x})");
        }
        let past = f64::from_bits(SINH_OVERFLOW.to_bits() + 1);
        assert_eq!(cosh(past), f64::INFINITY);
        assert_eq!(cosh(-past), f64::INFINITY);
    }
}
