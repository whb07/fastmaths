//! `f32` special functions: `erf`, `erfc`, `lgamma`, `lgamma_r`, `tgamma`,
//! and Bessel functions `j0`, `j1`, `jn`, `y0`, `y1`, `yn`.

use super::utils::{div_by_zero, domain_nan, narrow, overflow, round_tiny, underflow};
use super::{copysign, floor, signbit};

const SIGN_BIT: u32 = 0x8000_0000;
const EXP_MASK: u32 = 0x7f80_0000;

/// Error function `erf(x)`.
#[inline]
pub fn erf(x: f32) -> f32 {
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
    narrow(super::super::erf(x as f64))
}

/// Complementary error function `erfc(x) = 1 - erf(x)`.
#[inline]
pub fn erfc(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return x + x;
        }
        return if signbit(x) { 2.0 } else { 0.0 };
    }
    if ax == 0 {
        return 1.0;
    }
    if ax < 0x3280_0000 {
        // |x| < 2^-26: erfc(x) = 1 - (2/sqrt(pi))*x + ...
        return round_tiny(1.0, copysign(-1.0, x));
    }
    if x < -6.0 {
        // erfc(x) = 2 - erfc(|x|), strictly below 2.0.
        return round_tiny(2.0, -1.0);
    }
    if x > 11.0 {
        // erfc(11) < 2^-178 < min subnormal f32.
        return underflow(false);
    }
    narrow(super::super::erfc(x as f64))
}

/// Natural logarithm of `|Gamma(x)|` and the sign of `Gamma(x)` (`+1` or `-1`),
/// matching glibc `lgammaf_r`.
#[inline]
pub fn lgamma_r(x: f32) -> (f32, i32) {
    let u = x.to_bits();
    let ax = u & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return (x + x, 1);
        }
        return (f32::INFINITY, 1);
    }
    if ax == 0 {
        return (div_by_zero(1.0), if signbit(x) { -1 } else { 1 });
    }
    if u == 0x3f80_0000 || u == 0x4000_0000 {
        return (0.0, 1);
    }
    if signbit(x) && floor(x) == x {
        return (div_by_zero(1.0), 1);
    }
    let (v, s) = super::super::lgamma_r(x as f64);
    (narrow(v), s)
}

/// Natural logarithm of `|Gamma(x)|`.
#[inline]
pub fn lgamma(x: f32) -> f32 {
    lgamma_r(x).0
}

/// Gamma function `Gamma(x)`.
#[inline]
pub fn tgamma(x: f32) -> f32 {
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
        return div_by_zero(copysign(1.0, x));
    }
    if signbit(x) {
        let fx = floor(x);
        if fx == x {
            return domain_nan(x);
        }
        if x < -42.0 {
            let odd = ((fx as i64) & 1) != 0;
            return underflow(odd);
        }
    } else if x > 36.0 {
        return overflow(false);
    }
    narrow(super::super::tgamma(x as f64))
}

// ---- Bessel functions ----

/// Bessel function of the first kind of order 0.
#[inline]
pub fn j0(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax == EXP_MASK {
            return 0.0;
        }
        return x + x;
    }
    if ax == 0 {
        return 1.0;
    }
    if ax < 0x3900_0000 {
        // |x| < 2^-13: J_0(x) = 1 - x^2/4 + ..., strictly below 1.0.
        return round_tiny(1.0, -1.0);
    }
    narrow(super::super::j0(x as f64))
}

/// Bessel function of the first kind of order 1.
#[inline]
pub fn j1(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax == EXP_MASK {
            return 0.0;
        }
        return x + x;
    }
    if ax == 0 {
        return x;
    }
    if ax < 0x3900_0000 {
        // |x| < 2^-13: J_1(x) = x/2 * (1 - x^2/8 + ...), magnitude strictly below |x|/2.
        let half = 0.5f32 * x;
        if half == 0.0 {
            return underflow(signbit(x));
        }
        return round_tiny(half, -half);
    }
    narrow(super::super::j1(x as f64))
}

/// Bessel function of the second kind of order 0.
#[inline]
pub fn y0(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax == EXP_MASK {
            return if signbit(x) { domain_nan(x) } else { 0.0 };
        }
        return x + x;
    }
    if ax == 0 {
        return div_by_zero(-1.0);
    }
    if signbit(x) {
        return domain_nan(x);
    }
    narrow(super::super::y0(x as f64))
}

/// Bessel function of the second kind of order 1.
#[inline]
pub fn y1(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax == EXP_MASK {
            return if signbit(x) { domain_nan(x) } else { 0.0 };
        }
        return x + x;
    }
    if ax == 0 {
        return div_by_zero(-1.0);
    }
    if signbit(x) {
        return domain_nan(x);
    }
    narrow(super::super::y1(x as f64))
}

/// Bessel function of the first kind of integer order `n`.
#[inline]
pub fn jn(n: i32, x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax > EXP_MASK {
        return x + x;
    }
    if n == 0 {
        return j0(x);
    }
    let n_abs = n.unsigned_abs();
    let sign_out = ((n < 0) ^ signbit(x)) && (n_abs & 1 != 0);
    if n_abs == 1 {
        let arg = if sign_out {
            -f32::from_bits(ax)
        } else {
            f32::from_bits(ax)
        };
        return j1(arg);
    }
    if ax == EXP_MASK {
        return 0.0;
    }
    if ax == 0 {
        return if sign_out { -0.0 } else { 0.0 };
    }
    narrow(super::super::jn(n, x as f64))
}

/// Bessel function of the second kind of integer order `n`.
#[inline]
pub fn yn(n: i32, x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax > EXP_MASK {
        return x + x;
    }
    if ax == 0 {
        let pos_inf = n < 0 && (n.unsigned_abs() & 1 != 0);
        return div_by_zero(if pos_inf { 1.0 } else { -1.0 });
    }
    if signbit(x) {
        return domain_nan(x);
    }
    if ax == EXP_MASK {
        return 0.0;
    }
    if n == 0 {
        return y0(x);
    }
    narrow(super::super::yn(n, x as f64))
}
