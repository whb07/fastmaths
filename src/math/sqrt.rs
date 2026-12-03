//! sqrt(x) implementation.
//!
//! Uses an initial bit-level approximation followed by Newton-Raphson refinement.
//! Subnormals are scaled to avoid underflow; rounding behavior matches IEEE-754.

use super::scalbn_internal;

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "sse2")]
unsafe fn sqrt_sse(x: f64) -> f64 {
    use core::arch::x86_64::{_mm_cvtsd_f64, _mm_set_sd, _mm_sqrt_sd};
    _mm_cvtsd_f64(_mm_sqrt_sd(_mm_set_sd(0.0), _mm_set_sd(x)))
}

#[inline]
fn next_up(x: f64) -> f64 {
    if x.is_nan() || x == f64::INFINITY {
        return x;
    }
    if x == 0.0 {
        return f64::from_bits(1);
    }
    let mut ux = x.to_bits();
    if x.is_sign_negative() {
        ux -= 1;
    } else {
        ux += 1;
    }
    f64::from_bits(ux)
}

#[inline]
fn next_down(x: f64) -> f64 {
    if x.is_nan() || x == f64::NEG_INFINITY {
        return x;
    }
    if x == 0.0 {
        return -f64::from_bits(1);
    }
    let mut ux = x.to_bits();
    if x.is_sign_negative() {
        ux += 1;
    } else {
        ux -= 1;
    }
    f64::from_bits(ux)
}

#[inline]
fn sqrt_fallback(x: f64) -> f64 {
    let mut ax = x;
    let mut scale = 0;
    let mut ux = ax.to_bits();
    if ((ux >> 52) & 0x7ff) == 0 {
        // Normalize subnormals.
        ax = scalbn_internal(ax, 54);
        scale = -27;
        ux = ax.to_bits();
    }

    let mut y = f64::from_bits((ux >> 1) + 0x1ff8_0000_0000_0000);
    y = 0.5 * (y + ax / y);
    y = 0.5 * (y + ax / y);
    y = 0.5 * (y + ax / y);
    y = 0.5 * (y + ax / y);
    y = 0.5 * (y + ax / y);
    y = 0.5 * (y + ax / y);

    if scale != 0 {
        y = scalbn_internal(y, scale);
    }

    let y2 = y * y;
    if y2 < x {
        let y_next = next_up(y);
        if y_next * y_next <= x {
            y = y_next;
        }
    } else if y2 > x {
        let y_prev = next_down(y);
        if y_prev * y_prev >= x {
            y = y_prev;
        }
    }

    y
}

#[inline]
pub fn sqrt(x: f64) -> f64 {
    // SSE2 is baseline on x86_64, and `sqrtsd` is correctly rounded and
    // implements every IEEE 754 special case itself: NaN propagation, +-0,
    // +inf, and NaN with FE_INVALID for any negative input (including -inf).
    #[cfg(target_arch = "x86_64")]
    {
        // SAFETY: SSE2 is part of the x86_64 baseline.
        unsafe { sqrt_sse(x) }
    }

    #[cfg(not(target_arch = "x86_64"))]
    {
        sqrt_portable(x)
    }
}

/// Special cases plus [`sqrt_fallback`], for targets without a sqrt
/// instruction wrapper.
#[cfg(any(not(target_arch = "x86_64"), test))]
#[inline]
fn sqrt_portable(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }
    if x == 0.0 {
        return x;
    }
    // Check the sign before infinity so that sqrt(-inf) is NaN, not +inf.
    if x < 0.0 {
        return f64::NAN;
    }
    if x.is_infinite() {
        return x;
    }
    sqrt_fallback(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check_special_cases(f: fn(f64) -> f64, name: &str) {
        let sub = f64::from_bits(1);
        assert!(f(f64::NEG_INFINITY).is_nan(), "{name}(-inf) must be NaN");
        assert!(f(-1.0).is_nan(), "{name}(-1) must be NaN");
        assert!(f(-sub).is_nan(), "{name}(-min subnormal) must be NaN");
        assert!(f(f64::NAN).is_nan(), "{name}(NaN) must be NaN");
        assert_eq!(f(f64::INFINITY), f64::INFINITY, "{name}(+inf)");
        assert_eq!(f(0.0).to_bits(), 0.0f64.to_bits(), "{name}(+0)");
        assert_eq!(f(-0.0).to_bits(), (-0.0f64).to_bits(), "{name}(-0)");
        assert_eq!(f(4.0), 2.0, "{name}(4)");
        // sqrt(2^-1072) = 2^-536 (subnormal input).
        assert_eq!(
            f(f64::from_bits(4)),
            f64::from_bits(487u64 << 52),
            "{name}(2^-1072)"
        );
    }

    #[test]
    fn sqrt_special_cases() {
        check_special_cases(sqrt, "sqrt");
    }

    #[test]
    fn sqrt_portable_special_cases() {
        check_special_cases(sqrt_portable, "sqrt_portable");
    }
}
