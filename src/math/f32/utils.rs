//! Shared `f32` exception-flag, rounding, and narrowing helpers.

use super::super::arch::{Rounding, rounding_mode};

#[inline(always)]
pub(super) fn opaque(x: f32) -> f32 {
    // SAFETY: reading from a valid local prevents constant folding / speculation.
    unsafe { core::ptr::read_volatile(&x) }
}

#[inline(always)]
pub(super) fn keep(x: f32) -> f32 {
    // SAFETY: volatile write preserves observable FP exception side effects.
    let mut sink = 0.0f32;
    unsafe { core::ptr::write_volatile(&mut sink, x) };
    x
}

/// Quiet `NaN` with `INVALID` raised for finite or infinite `x`; a `NaN` `x`
/// comes back quieted (raising `INVALID` only if signaling).
#[allow(clippy::eq_op)]
#[cold]
#[inline(never)]
pub(super) fn domain_nan(x: f32) -> f32 {
    let x = opaque(x);
    keep((x - x) / (x - x))
}

/// Two-argument domain `NaN` (e.g. `fmod`, `remainder`): raises `INVALID` for
/// infinite `x` or zero `y`, and returns any `NaN` argument quieted.
#[allow(clippy::eq_op)]
#[cold]
#[inline(never)]
pub(super) fn domain_nan2(x: f32, y: f32) -> f32 {
    let (x, y) = (opaque(x), opaque(y));
    keep((x * y) / (x * y))
}

/// Divide a finite nonzero `f32` by zero, preserving sign and raising `DIVBYZERO`.
#[cold]
#[inline(never)]
pub(super) fn div_by_zero(x: f32) -> f32 {
    keep(x / opaque(0.0f32))
}

const OVERFLOW_SCALE: f32 = f32::from_bits(0x7d00_0000); // 2^123
const UNDERFLOW_SCALE: f32 = f32::from_bits(0x0280_0000); // 2^-122

#[inline(always)]
fn range_product(scale: f32, negative: bool) -> f32 {
    let x = opaque(scale);
    keep((if negative { -x } else { x }) * scale)
}

/// Overflowing `f32` result rounded in the active mode, raising `OVERFLOW | INEXACT`.
#[cold]
#[inline(never)]
pub(super) fn overflow(negative: bool) -> f32 {
    range_product(OVERFLOW_SCALE, negative)
}

/// Underflowing `f32` result rounded in the active mode, raising `UNDERFLOW | INEXACT`.
#[cold]
#[inline(never)]
pub(super) fn underflow(negative: bool) -> f32 {
    range_product(UNDERFLOW_SCALE, negative)
}

/// Raise `INVALID` when returning an integer or bit-computed result.
#[cold]
#[inline(never)]
pub(super) fn raise_invalid() {
    domain_nan(0.0);
}

/// Raise `UNDERFLOW | INEXACT`.
#[cold]
#[inline(never)]
pub(super) fn raise_underflow() {
    underflow(false);
}

/// Raise `INEXACT`.
#[cold]
#[inline(never)]
pub(super) fn raise_inexact() {
    keep(opaque(1.0f32) + f32::from_bits(0x2d00_0000)); // 1 + 2^-37
}

/// Round a result less than half an `f32` ULP from `x` in the direction of `delta`.
/// `delta` has magnitude `|x|` (or `1.0` when `x = 1.0`) and indicates the sign of the tiny term.
#[cold]
#[inline(never)]
pub(super) fn round_tiny(x: f32, delta: f32) -> f32 {
    let ax = x.to_bits() & !(1u32 << 31);
    if ax == 0 {
        return x;
    }
    if ax < f32::MIN_POSITIVE.to_bits()
        || (ax == f32::MIN_POSITIVE.to_bits()
            && x.is_sign_negative() != delta.is_sign_negative()
            && (!cfg!(any(target_arch = "x86", target_arch = "x86_64"))
                || matches!(
                    (x.is_sign_negative(), rounding_mode()),
                    (_, Rounding::TowardZero) | (false, Rounding::Down) | (true, Rounding::Up)
                )))
    {
        raise_underflow();
    }
    const SCALE: f32 = f32::from_bits(0x5000_0000); // 2^33
    (opaque(x) * SCALE + delta) * (1.0f32 / SCALE)
}

/// Narrow an `f64` value with exact rounding in the active IEEE 754 mode,
/// raising `OVERFLOW`/`UNDERFLOW`/`INEXACT` via hardware `fcvt`/`cvtsd2ss`.
#[inline(always)]
pub(super) fn narrow(y: f64) -> f32 {
    let y = super::super::utils::opaque(y);
    keep(y as f32)
}
