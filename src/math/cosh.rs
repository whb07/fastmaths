//! cosh(x) implementation.
//!
//! Uses expm1 for small |x| and exp-based formulas for medium/large inputs.
//! Carefully handles overflow thresholds and preserves symmetry cosh(x)=cosh(-x).

use super::exp::{exp_dd, exp_nontiny as exp};
use super::sinh::{SINH_OVERFLOW, half_exp_near_overflow};
use super::{fma_internal, two_sum};

const TINY: f64 = 3.725_290_298_461_914e-09; // 2^-28
const EXP_HI: f64 = 709.782_712_893_384;
const SMALL: f64 = 22.0;
const TINY_BITS: u64 = TINY.to_bits();
const TINY_SQ_SAFE_BITS: u64 = 0x3c80_0000_0000_0000; // 2^-55
const SMALL_BITS: u64 = SMALL.to_bits();
const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;
const EXP_MASK: u64 = 0x7ff0_0000_0000_0000u64;

#[inline(always)]
pub fn cosh(x: f64) -> f64 {
    let ux = x.to_bits() & !SIGN_MASK;
    if ux >= EXP_MASK {
        return if ux > EXP_MASK {
            f64::NAN
        } else {
            f64::INFINITY
        };
    }
    if ux < TINY_BITS {
        // x*x/2 < 2^-111 below 2^-55: return 1 directly (as glibc does) so
        // x * x cannot raise a spurious UNDERFLOW.
        if ux < TINY_SQ_SAFE_BITS {
            return 1.0;
        }
        return 1.0 + x * x * 0.5;
    }
    let ax = f64::from_bits(ux);
    if ux < SMALL_BITS {
        // (e^x + e^-x) / 2 with e^x as a double-double, rounded once (the
        // single-double form reached 1.01 ULP). No cancellation: both terms
        // are positive.
        let (eh, el) = exp_dd(ax);
        let inv = 1.0 / eh;
        let inv_lo = (fma_internal(-inv, eh, 1.0) - inv * el) * inv;
        let (sh, sl) = two_sum(eh, inv);
        return 0.5 * (sh + (sl + (el + inv_lo)));
    }
    if ax < EXP_HI {
        return 0.5 * exp(ax);
    }
    // e^ax overflows from EXP_HI on, but 0.5 * e^ax stays finite up to
    // SINH_OVERFLOW (~710.4759); there cosh(x) == |sinh(x)| in double precision.
    if ax <= SINH_OVERFLOW {
        return half_exp_near_overflow(ax);
    }
    f64::INFINITY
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
