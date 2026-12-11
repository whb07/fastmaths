//! `f32` elementary routines: exponentials, logarithms, trigonometry,
//! inverse trigonometry, hyperbolic functions, and `pow`.

use super::utils::{div_by_zero, domain_nan, narrow, overflow, round_tiny, underflow};
use super::{copysign, fabs, isnan, signbit};

const SIGN_BIT: u32 = 0x8000_0000;
const EXP_MASK: u32 = 0x7f80_0000;

// ---- Exponentials ----

/// Natural exponential `e^x`.
#[inline]
pub fn exp(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return x + x;
        }
        return if signbit(x) { 0.0 } else { f32::INFINITY };
    }
    if ax == 0 {
        return 1.0;
    }
    if ax < 0x3300_0000 {
        // |x| < 2^-25: e^x = 1 + x + ...
        return round_tiny(1.0, copysign(1.0, x));
    }
    if x > 89.0 {
        return overflow(false);
    }
    if x < -104.0 {
        return underflow(false);
    }
    narrow(super::super::exp(x as f64))
}

/// Base-2 exponential `2^x`.
#[inline]
pub fn exp2(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return x + x;
        }
        return if signbit(x) { 0.0 } else { f32::INFINITY };
    }
    if ax == 0 {
        return 1.0;
    }
    if ax < 0x3300_0000 {
        return round_tiny(1.0, copysign(1.0, x));
    }
    if x >= 128.0 {
        return overflow(false);
    }
    if x < -150.0 {
        return underflow(false);
    }
    narrow(super::super::exp2(x as f64))
}

/// Base-10 exponential `10^x`.
#[inline]
pub fn exp10(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return x + x;
        }
        return if signbit(x) { 0.0 } else { f32::INFINITY };
    }
    if ax == 0 {
        return 1.0;
    }
    if ax < 0x3280_0000 {
        return round_tiny(1.0, copysign(1.0, x));
    }
    if x > 39.0 {
        return overflow(false);
    }
    if x < -46.0 {
        return underflow(false);
    }
    narrow(super::super::exp10(x as f64))
}

/// `e^x - 1`, accurate near zero.
#[inline]
pub fn expm1(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return x + x;
        }
        return if signbit(x) { -1.0 } else { f32::INFINITY };
    }
    if ax == 0 {
        return x;
    }
    if ax < 0x3300_0000 {
        // expm1(x) = x + x^2/2 + ... > x for all nonzero x.
        return round_tiny(x, fabs(x));
    }
    if x > 89.0 {
        return overflow(false);
    }
    if x < -18.0 {
        // -1 < expm1(x) < -1 + 2^-25
        return round_tiny(-1.0, 1.0);
    }
    narrow(super::super::expm1(x as f64))
}

// ---- Logarithms ----

/// Natural logarithm `ln(x)`.
#[inline]
pub fn ln(x: f32) -> f32 {
    let u = x.to_bits();
    let ax = u & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return x + x;
        }
        return if signbit(x) {
            domain_nan(x)
        } else {
            f32::INFINITY
        };
    }
    if ax == 0 {
        return div_by_zero(-1.0);
    }
    if signbit(x) {
        return domain_nan(x);
    }
    if u == 0x3f80_0000 {
        return 0.0;
    }
    narrow(super::super::ln(x as f64))
}

/// Base-2 logarithm `log2(x)`.
#[inline]
pub fn log2(x: f32) -> f32 {
    let u = x.to_bits();
    let ax = u & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return x + x;
        }
        return if signbit(x) {
            domain_nan(x)
        } else {
            f32::INFINITY
        };
    }
    if ax == 0 {
        return div_by_zero(-1.0);
    }
    if signbit(x) {
        return domain_nan(x);
    }
    if u == 0x3f80_0000 {
        return 0.0;
    }
    narrow(super::super::log2(x as f64))
}

/// Base-10 logarithm `log10(x)`.
#[inline]
pub fn log10(x: f32) -> f32 {
    let u = x.to_bits();
    let ax = u & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return x + x;
        }
        return if signbit(x) {
            domain_nan(x)
        } else {
            f32::INFINITY
        };
    }
    if ax == 0 {
        return div_by_zero(-1.0);
    }
    if signbit(x) {
        return domain_nan(x);
    }
    if u == 0x3f80_0000 {
        return 0.0;
    }
    narrow(super::super::log10(x as f64))
}

/// `ln(1 + x)`, accurate near zero.
#[inline]
pub fn log1p(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return x + x;
        }
        return if signbit(x) {
            domain_nan(x)
        } else {
            f32::INFINITY
        };
    }
    if ax == 0 {
        return x;
    }
    if x <= -1.0 {
        return if x == -1.0 {
            div_by_zero(-1.0)
        } else {
            domain_nan(x)
        };
    }
    if ax < 0x3300_0000 {
        // ln(1 + x) = x - x^2/2 + ... < x for all nonzero x.
        return round_tiny(x, -fabs(x));
    }
    narrow(super::super::log1p(x as f64))
}

// ---- Trigonometry ----

/// Sine `sin(x)`.
#[inline]
pub fn sin(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        return domain_nan(x);
    }
    if ax == 0 {
        return x;
    }
    if ax < 0x3980_0000 {
        // |x| < 2^-12: sin(x) = x - x^3/6 + ... (inward)
        return round_tiny(x, -x);
    }
    narrow(super::super::sin(x as f64))
}

/// Cosine `cos(x)`.
#[inline]
pub fn cos(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        return domain_nan(x);
    }
    if ax == 0 {
        return 1.0;
    }
    if ax < 0x3980_0000 {
        // |x| < 2^-12: cos(x) = 1 - x^2/2 + ... < 1
        return round_tiny(1.0, -1.0);
    }
    narrow(super::super::cos(x as f64))
}

/// Tangent `tan(x)`.
#[inline]
pub fn tan(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        return domain_nan(x);
    }
    if ax == 0 {
        return x;
    }
    if ax < 0x3980_0000 {
        // |x| < 2^-12: tan(x) = x + x^3/3 + ... (outward)
        return round_tiny(x, x);
    }
    narrow(super::super::tan(x as f64))
}

/// Simultaneous `(sin(x), cos(x))`.
#[inline]
pub fn sincos(x: f32) -> (f32, f32) {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        let q = domain_nan(x);
        return (q, q);
    }
    if ax == 0 {
        return (x, 1.0);
    }
    if ax < 0x3980_0000 {
        return (round_tiny(x, -x), round_tiny(1.0, -1.0));
    }
    let (s, c) = super::super::sincos(x as f64);
    (narrow(s), narrow(c))
}

// ---- Inverse trigonometry ----

/// Arcsine `asin(x)` in `[-pi/2, pi/2]`.
#[inline]
pub fn asin(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax > EXP_MASK {
        return x + x;
    }
    if ax > 0x3f80_0000 {
        return domain_nan(x);
    }
    if ax == 0 {
        return x;
    }
    if ax < 0x3980_0000 {
        // asin(x) = x + x^3/6 + ... (outward)
        return round_tiny(x, x);
    }
    narrow(super::super::asin(x as f64))
}

/// Arccosine `acos(x)` in `[0, pi]`.
#[inline]
pub fn acos(x: f32) -> f32 {
    let u = x.to_bits();
    let ax = u & !SIGN_BIT;
    if ax > EXP_MASK {
        return x + x;
    }
    if ax > 0x3f80_0000 {
        return domain_nan(x);
    }
    if u == 0x3f80_0000 {
        return 0.0;
    }
    narrow(super::super::acos(x as f64))
}

/// Arctangent `atan(x)` in `[-pi/2, pi/2]`.
#[inline]
pub fn atan(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax > EXP_MASK {
        return x + x;
    }
    if ax == 0 {
        return x;
    }
    if ax < 0x3980_0000 {
        // atan(x) = x - x^3/3 + ... (inward)
        return round_tiny(x, -x);
    }
    narrow(super::super::atan(x as f64))
}

/// Four-quadrant arctangent `atan2(y, x)` in `[-pi, pi]`.
#[inline]
pub fn atan2(y: f32, x: f32) -> f32 {
    if isnan(x) || isnan(y) {
        return x + y;
    }
    let r = super::super::atan2(y as f64, x as f64);
    // When x > 0 and |y / x| < 2^-27, atan2_f64 returns exact y/x in f64;
    // nudge 1 f64 ULP inward so f32 narrowing rounds inward and raises
    // UNDERFLOW|INEXACT on subnormal y/x just like true atan(y/x) < y/x.
    if x > 0.0 && x.is_finite() && y.is_finite() && y != 0.0 && r != 0.0 {
        let ratio = (y as f64) / (x as f64);
        if r == ratio {
            let bits = r.to_bits();
            return narrow(f64::from_bits(bits - 1));
        }
    }
    narrow(r)
}

// ---- Hyperbolic & inverse hyperbolic ----

/// Hyperbolic sine `sinh(x)`.
#[inline]
pub fn sinh(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        return if ax > EXP_MASK { x + x } else { x };
    }
    if ax == 0 {
        return x;
    }
    if ax < 0x3980_0000 {
        // sinh(x) = x + x^3/6 + ... (outward)
        return round_tiny(x, x);
    }
    if ax > 0x42b4_0000 {
        // |x| > 90
        return overflow(signbit(x));
    }
    narrow(super::super::sinh(x as f64))
}

/// Hyperbolic cosine `cosh(x)`.
#[inline]
pub fn cosh(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        return if ax > EXP_MASK { x + x } else { f32::INFINITY };
    }
    if ax == 0 {
        return 1.0;
    }
    if ax < 0x3980_0000 {
        // cosh(x) = 1 + x^2/2 + ... > 1
        return round_tiny(1.0, 1.0);
    }
    if ax > 0x42b4_0000 {
        return overflow(false);
    }
    narrow(super::super::cosh(x as f64))
}

/// Hyperbolic tangent `tanh(x)`.
#[inline]
pub fn tanh(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return x + x;
        }
        return copysign(1.0, x);
    }
    if ax == 0 {
        return x;
    }
    if ax < 0x3980_0000 {
        // tanh(x) = x - x^3/3 + ... (inward)
        return round_tiny(x, -x);
    }
    if ax > 0x4120_0000 {
        // |x| > 10: |tanh(x)| = 1 - 2e^{-2|x|}, strictly inward from ±1.
        return round_tiny(copysign(1.0, x), copysign(-1.0, x));
    }
    narrow(super::super::tanh(x as f64))
}

/// Inverse hyperbolic sine `asinh(x)`.
#[inline]
pub fn asinh(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        return if ax > EXP_MASK { x + x } else { x };
    }
    if ax == 0 {
        return x;
    }
    if ax < 0x3980_0000 {
        // asinh(x) = x - x^3/6 + ... (inward)
        return round_tiny(x, -x);
    }
    narrow(super::super::asinh(x as f64))
}

/// Inverse hyperbolic cosine `acosh(x)`.
#[inline]
pub fn acosh(x: f32) -> f32 {
    let u = x.to_bits();
    let ax = u & !SIGN_BIT;
    if ax > EXP_MASK {
        return x + x;
    }
    if x < 1.0 {
        return domain_nan(x);
    }
    if u == 0x3f80_0000 {
        return 0.0;
    }
    if ax == EXP_MASK {
        return f32::INFINITY;
    }
    narrow(super::super::acosh(x as f64))
}

/// Inverse hyperbolic tangent `atanh(x)`.
#[inline]
pub fn atanh(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax > EXP_MASK {
        return x + x;
    }
    if ax == 0 {
        return x;
    }
    if ax >= 0x3f80_0000 {
        return if ax == 0x3f80_0000 {
            div_by_zero(x)
        } else {
            domain_nan(x)
        };
    }
    if ax < 0x3980_0000 {
        // atanh(x) = x + x^3/3 + ... (outward)
        return round_tiny(x, x);
    }
    narrow(super::super::atanh(x as f64))
}

// ---- Power ----

#[inline(always)]
fn is_snan(x: f32) -> bool {
    let u = x.to_bits();
    (u & !SIGN_BIT) > EXP_MASK && (u & (1u32 << 22)) == 0
}

/// Power function `x^y`, matching glibc `powf` edge cases, rounding modes, and flags.
#[inline]
pub fn pow(x: f32, y: f32) -> f32 {
    if isnan(x) || isnan(y) {
        if is_snan(x) || is_snan(y) {
            return x + y;
        }
        if x == 1.0 || y == 0.0 {
            return 1.0;
        }
        return x + y;
    }
    if y == 0.0 {
        return 1.0;
    }
    if x == 1.0 {
        return 1.0;
    }
    if y == 1.0 {
        return x;
    }
    let r = super::super::pow(x as f64, y as f64);
    if r.is_nan() {
        return domain_nan(x);
    }
    narrow(r)
}
