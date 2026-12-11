//! `f32` classification, sign/magnitude manipulation, `fdim`, `fmax`, `fmin`, and `nextafter`.

use super::utils::{keep, opaque, overflow, underflow};

/// Floating-point classification constant: NaN.
pub use super::super::{FP_INFINITE, FP_NAN, FP_NORMAL, FP_SUBNORMAL, FP_ZERO};

const SIGN_BIT: u32 = 0x8000_0000;
const EXP_MASK: u32 = 0x7f80_0000;
const MANT_MASK: u32 = 0x007f_ffff;

/// Classify `x` into `FP_NAN`, `FP_INFINITE`, `FP_ZERO`, `FP_SUBNORMAL`, or `FP_NORMAL`.
#[inline(always)]
pub fn fpclassify(x: f32) -> i32 {
    let u = x.to_bits();
    let exp = u & EXP_MASK;
    let mant = u & MANT_MASK;
    if exp == EXP_MASK {
        if mant == 0 { FP_INFINITE } else { FP_NAN }
    } else if exp == 0 {
        if mant == 0 { FP_ZERO } else { FP_SUBNORMAL }
    } else {
        FP_NORMAL
    }
}

/// Whether `x` is finite (not NaN and not infinite).
#[inline(always)]
pub fn isfinite(x: f32) -> bool {
    (x.to_bits() & EXP_MASK) != EXP_MASK
}

/// Whether `x` is `±∞`.
#[inline(always)]
pub fn isinf(x: f32) -> bool {
    (x.to_bits() & !SIGN_BIT) == EXP_MASK
}

/// Whether `x` is NaN.
#[inline(always)]
pub fn isnan(x: f32) -> bool {
    (x.to_bits() & !SIGN_BIT) > EXP_MASK
}

/// Whether `x` has its sign bit set.
#[inline(always)]
pub fn signbit(x: f32) -> bool {
    (x.to_bits() >> 31) != 0
}

/// Magnitude of `x` with the sign of `y`.
#[inline(always)]
pub fn copysign(x: f32, y: f32) -> f32 {
    f32::from_bits((x.to_bits() & !SIGN_BIT) | (y.to_bits() & SIGN_BIT))
}

/// Absolute value of `x` (clears sign bit without raising exceptions).
#[inline(always)]
pub fn fabs(x: f32) -> f32 {
    f32::from_bits(x.to_bits() & !SIGN_BIT)
}

#[inline(always)]
fn is_snan(x: f32) -> bool {
    let u = x.to_bits();
    (u & !SIGN_BIT) > EXP_MASK && (u & (1u32 << 22)) == 0
}

/// Positive difference `max(x - y, 0.0)`.
#[inline]
pub fn fdim(x: f32, y: f32) -> f32 {
    if isnan(x) || isnan(y) {
        return x + y;
    }
    if x <= y {
        return 0.0;
    }
    let d = opaque(x) - y;
    if d.is_infinite() && x.is_finite() && y.is_finite() {
        return overflow(false);
    }
    keep(d)
}

/// Maximum of `x` and `y` (IEEE 754-2008 `maxNum`, `+0.0 > -0.0`, NaN returns other operand).
#[inline]
pub fn fmax(x: f32, y: f32) -> f32 {
    if isnan(x) {
        if is_snan(x) || is_snan(y) {
            return x + y;
        }
        return if isnan(y) { x + y } else { y };
    }
    if isnan(y) {
        if is_snan(y) {
            return x + y;
        }
        return x;
    }
    if x == 0.0 && y == 0.0 {
        return f32::from_bits(x.to_bits() & y.to_bits());
    }
    if x > y { x } else { y }
}

/// Minimum of `x` and `y` (IEEE 754-2008 `minNum`, `-0.0 < +0.0`, NaN returns other operand).
#[inline]
pub fn fmin(x: f32, y: f32) -> f32 {
    if isnan(x) {
        if is_snan(x) || is_snan(y) {
            return x + y;
        }
        return if isnan(y) { x + y } else { y };
    }
    if isnan(y) {
        if is_snan(y) {
            return x + y;
        }
        return x;
    }
    if x == 0.0 && y == 0.0 {
        return f32::from_bits(x.to_bits() | y.to_bits());
    }
    if x < y { x } else { y }
}

/// Next representable `f32` value after `x` toward `y`.
#[inline]
pub fn nextafter(x: f32, y: f32) -> f32 {
    if isnan(x) || isnan(y) {
        return x + y;
    }
    if x == y {
        return y;
    }
    let ux = x.to_bits();
    let ax = ux & !SIGN_BIT;
    if ax == 0 {
        // Stepping away from ±0 toward nonzero y yields ±min_subnormal and raises UNDERFLOW|INEXACT.
        let r = f32::from_bits((y.to_bits() & SIGN_BIT) | 1);
        keep(opaque(r) * r);
        return r;
    }
    let step_up = (x > 0.0 && y > x) || (x < 0.0 && y < x);
    let next_u = if step_up { ux + 1 } else { ux - 1 };
    let next_ax = next_u & !SIGN_BIT;
    if next_ax == EXP_MASK {
        // Stepped from ±f32::MAX to ±inf: raise OVERFLOW|INEXACT.
        let _ = overflow((ux >> 31) != 0);
        return f32::from_bits(next_u);
    }
    let r = f32::from_bits(next_u);
    if next_ax < 0x0080_0000 {
        // Result is subnormal or zero: raise UNDERFLOW|INEXACT.
        let _ = underflow(false);
    }
    r
}
