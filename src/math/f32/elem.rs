//! `f32` elementary routines: exponentials, logarithms, trigonometry,
//! inverse trigonometry, hyperbolic functions, and `pow`.
//!
//! Every unary routine here is correctly rounded in all four rounding modes:
//! a fast binary64 kernel (or the crate's `f64` routine) gives an
//! approximation with a known error bound, which is narrowed directly unless
//! it lies within that bound of an `f32` rounding boundary (see
//! [`super::utils::narrow_cr`] and [`super::kernels`]).

use super::classify::is_snan;
use super::hard_cases as hc;
use super::kernels::{
    self, ASIN_BAND, ATAN_BAND, ATAN2_BAND, EXP_BAND, EXPM1_BAND, HYP_BAND, LOG_BAND, LOG1P_BAND,
    TAN_BAND, TRIG_BAND,
};
use super::utils::{
    div_by_zero, domain_nan, fma_dispatch, maybe_near_boundary, narrow, narrow_cr, near_boundary,
    overflow, round_tiny, underflow, with_sign_of,
};
use super::utils::{quiet, quiet2};
use super::{EXP_MASK, MANT_MASK, SIGN_BIT};
use super::{copysign, fabs, isnan, signbit};
use crate::math as m64;

/// Narrow a kernel result, or fall back to `slow` near a rounding boundary.
#[inline(always)]
fn finish_kernel<const BAND: u64>(r: f64, x: f32, slow: fn(f32) -> f32) -> f32 {
    if maybe_near_boundary(r, BAND) {
        return finish_near::<BAND>(r, x, slow);
    }
    r as f32
}

/// The rare half of [`finish_kernel`], out of line and in tail position so
/// the kernel paths stay leaf functions.
#[cold]
#[inline(never)]
fn finish_near<const BAND: u64>(r: f64, x: f32, slow: fn(f32) -> f32) -> f32 {
    if near_boundary(r, BAND) {
        return slow(x);
    }
    r as f32
}

// ---- Exponentials ----

fma_dispatch! {
    /// Natural exponential `e^x`.
    pub fn exp(x: f32) -> f32 = exp_impl;
}

#[inline(always)]
fn exp_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if !(0x3300_0000..0x42b0_0000).contains(&ax) {
        // |x| >= 88, |x| < 2^-25, Inf or NaN.
        return exp_special(x);
    }
    let z = x as f64 * super::kernel_data::EXP_SCALE_E;
    finish_kernel::<EXP_BAND>(kernels::exp2_64::<HW>(z), x, exp_slow)
}

#[cold]
#[inline(never)]
fn exp_special(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return quiet(x);
        }
        return if signbit(x) { 0.0 } else { f32::INFINITY };
    }
    if ax < 0x3300_0000 {
        // |x| < 2^-25: e^x = 1 + x + ..., within half an ulp of 1.
        return if ax == 0 {
            1.0
        } else {
            round_tiny(1.0, copysign(1.0, x))
        };
    }
    if x > 89.0 {
        return overflow(false);
    }
    if x < -104.0 {
        return underflow(false);
    }
    let z = x as f64 * super::kernel_data::EXP_SCALE_E;
    finish_kernel::<EXP_BAND>(kernels::exp2_64::<false>(z), x, exp_slow)
}

#[cold]
#[inline(never)]
fn exp_slow(x: f32) -> f32 {
    narrow_cr(m64::exp(x as f64), x, &hc::EXP)
}

fma_dispatch! {
    /// Base-2 exponential `2^x`.
    pub fn exp2(x: f32) -> f32 = exp2_impl;
}

#[inline(always)]
fn exp2_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if !(0x3300_0000..0x42fc_0000).contains(&ax) {
        // |x| >= 126, |x| < 2^-25, Inf or NaN.
        return exp2_special(x);
    }
    // 64 x is exact; integer x gives an exact power of two without INEXACT.
    finish_kernel::<EXP_BAND>(kernels::exp2_64::<HW>(x as f64 * 64.0), x, exp2_slow)
}

#[cold]
#[inline(never)]
fn exp2_special(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return quiet(x);
        }
        return if signbit(x) { 0.0 } else { f32::INFINITY };
    }
    if ax < 0x3300_0000 {
        return if ax == 0 {
            1.0
        } else {
            round_tiny(1.0, copysign(1.0, x))
        };
    }
    if x >= 128.0 {
        return overflow(false);
    }
    if x < -150.0 {
        return underflow(false);
    }
    finish_kernel::<EXP_BAND>(kernels::exp2_64::<false>(x as f64 * 64.0), x, exp2_slow)
}

#[cold]
#[inline(never)]
fn exp2_slow(x: f32) -> f32 {
    // An integer x gives an exact power of two (the kernel's result then
    // sits on an `f32` value, which is how it got here).
    let k = x as i32;
    if k as f32 == x && (-149..=127).contains(&k) {
        return f32::from_bits(if k >= -126 {
            ((k + 127) as u32) << 23
        } else {
            1 << (k + 149)
        });
    }
    narrow_cr(m64::exp2(x as f64), x, &hc::EXP2)
}

fma_dispatch! {
    /// Base-10 exponential `10^x`.
    pub fn exp10(x: f32) -> f32 = exp10_impl;
}

#[inline(always)]
fn exp10_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if !(0x3200_0000..0x4218_0000).contains(&ax) {
        // |x| >= 38, |x| < 2^-27, Inf or NaN.
        return exp10_special(x);
    }
    // Exact powers of ten (10^10 = 5^10 2^10 with 5^10 < 2^24): the integers
    // 1..=10 all have their low 20 bits clear, which screens out the rest.
    if x.to_bits() << 12 == 0 {
        if let Some(k) = small_integer(x.to_bits()) {
            return POW10[k];
        }
    }
    let z = x as f64 * super::kernel_data::EXP_SCALE_10;
    finish_kernel::<EXP_BAND>(kernels::exp2_64::<HW>(z), x, exp10_slow)
}

const POW10: [f32; 11] = [1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10];

/// `k` when the bit pattern `u` is an integer `k` in `1..=10` (integer
/// arithmetic only, so nothing can raise a flag if speculated).
#[inline(always)]
fn small_integer(u: u32) -> Option<usize> {
    if !(0x3f80_0000..=0x4120_0000).contains(&u) {
        return None;
    }
    let e = (u >> 23) - 127; // 0..=3
    let m = (u & 0x007f_ffff) | 0x0080_0000;
    if m & ((1u32 << (23 - e)) - 1) != 0 {
        return None;
    }
    Some((m >> (23 - e)) as usize)
}

/// `k` when the bit pattern `u` is exactly `10^k` with `1 <= k <= 10`. Each
/// binade holds at most one power of ten: `k = floor((e + 1) log10(2))`.
#[inline(always)]
fn power_of_ten(u: u32) -> Option<usize> {
    let e = (u >> 23) as i32 - 127;
    if !(3..=33).contains(&e) {
        return None;
    }
    let k = (((e + 1) * 1233) >> 12) as usize;
    (k <= 10 && POW10[k].to_bits() == u).then_some(k)
}

#[cold]
#[inline(never)]
fn exp10_special(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return quiet(x);
        }
        return if signbit(x) { 0.0 } else { f32::INFINITY };
    }
    if ax < 0x3200_0000 {
        // |x| < 2^-27: |x ln 10| < 2^-25.8, within half an ulp of 1.
        return if ax == 0 {
            1.0
        } else {
            round_tiny(1.0, copysign(1.0, x))
        };
    }
    if x > 39.0 {
        return overflow(false);
    }
    if x < -46.0 {
        return underflow(false);
    }
    let z = x as f64 * super::kernel_data::EXP_SCALE_10;
    finish_kernel::<EXP_BAND>(kernels::exp2_64::<false>(z), x, exp10_slow)
}

#[cold]
#[inline(never)]
fn exp10_slow(x: f32) -> f32 {
    narrow_cr(m64::exp10(x as f64), x, &hc::EXP10)
}

fma_dispatch! {
    /// `e^x - 1`, accurate near zero.
    pub fn expm1(x: f32) -> f32 = expm1_impl;
}

#[inline(always)]
fn expm1_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return quiet(x);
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
    finish_kernel::<EXPM1_BAND>(kernels::expm1::<HW>(x as f64), x, expm1_slow)
}

#[cold]
#[inline(never)]
fn expm1_slow(x: f32) -> f32 {
    narrow_cr(m64::expm1(x as f64), x, &hc::EXPM1)
}

// ---- Logarithms ----

/// Domain errors and special values shared by the logarithms (`x <= 0`,
/// `Inf`, `NaN`).
#[cold]
#[inline(never)]
fn log_special(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax > EXP_MASK {
        return quiet(x);
    }
    if ax == 0 {
        return div_by_zero(-1.0);
    }
    if signbit(x) {
        return domain_nan(x);
    }
    f32::INFINITY
}

fma_dispatch! {
    /// Natural logarithm `ln(x)`.
    pub fn ln(x: f32) -> f32 = ln_impl;
}

#[inline(always)]
fn ln_impl<const HW: bool>(x: f32) -> f32 {
    let u = x.to_bits();
    if u.wrapping_sub(1) >= EXP_MASK - 1 {
        return log_special(x);
    }
    if u == 0x3f80_0000 {
        return 0.0; // +0 in every mode (the kernel's 1 - 1 is -0 rounding down)
    }
    finish_kernel::<LOG_BAND>(kernels::ln::<HW>(u), x, ln_slow)
}

#[cold]
#[inline(never)]
fn ln_slow(x: f32) -> f32 {
    narrow_cr(m64::ln(x as f64), x, &hc::LN)
}

fma_dispatch! {
    /// Base-2 logarithm `log2(x)`.
    pub fn log2(x: f32) -> f32 = log2_impl;
}

#[inline(always)]
fn log2_impl<const HW: bool>(x: f32) -> f32 {
    let u = x.to_bits();
    if u.wrapping_sub(1) >= EXP_MASK - 1 {
        return log_special(x);
    }
    if u == 0x3f80_0000 {
        return 0.0; // +0 in every mode
    }
    // Powers of two give exact integers without INEXACT.
    finish_kernel::<LOG_BAND>(kernels::log2::<HW>(u), x, log2_slow)
}

#[cold]
#[inline(never)]
fn log2_slow(x: f32) -> f32 {
    // A normal power of two gives its exponent exactly.
    let u = x.to_bits();
    if u & MANT_MASK == 0 {
        return ((u >> 23) as i32 - 127) as f32;
    }
    narrow_cr(m64::log2(x as f64), x, &hc::LOG2)
}

fma_dispatch! {
    /// Base-10 logarithm `log10(x)`.
    pub fn log10(x: f32) -> f32 = log10_impl;
}

#[inline(always)]
fn log10_impl<const HW: bool>(x: f32) -> f32 {
    let u = x.to_bits();
    if u.wrapping_sub(1) >= EXP_MASK - 1 {
        return log_special(x);
    }
    if u == 0x3f80_0000 {
        return 0.0; // +0 in every mode
    }
    if let Some(k) = power_of_ten(u) {
        return k as f32; // exact
    }
    finish_kernel::<LOG_BAND>(kernels::log10::<HW>(u), x, log10_slow)
}

#[cold]
#[inline(never)]
fn log10_slow(x: f32) -> f32 {
    narrow_cr(m64::log10(x as f64), x, &hc::LOG10)
}

fma_dispatch! {
    /// `ln(1 + x)`, accurate near zero.
    pub fn log1p(x: f32) -> f32 = log1p_impl;
}

#[inline(always)]
fn log1p_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return quiet(x);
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
    finish_kernel::<LOG1P_BAND>(kernels::log1p::<HW>(x as f64), x, log1p_slow)
}

#[cold]
#[inline(never)]
fn log1p_slow(x: f32) -> f32 {
    narrow_cr(m64::log1p(x as f64), x, &hc::LOG1P)
}

// ---- Trigonometry ----
//
// The crate's binary64 sin/cos/tan (error below one ulp in every mode) are
// faster than an f32-specific polynomial with the accuracy correct rounding
// needs, so they are narrowed with the band check and hard-case tables.

/// `sin`, `cos`, `tan` of a tiny argument, as glibc and the `f64` routines
/// do it: in round-to-nearest the result is `x` (or 1) without INEXACT,
/// raising UNDERFLOW only for a subnormal result; directed modes round the
/// tiny correction in the direction of `delta` (see [`round_tiny`]).
#[cold]
#[inline(never)]
fn trig_tiny_result(x: f32, delta: f32) -> f32 {
    if !crate::math::utils::mode_is_nearest() {
        return round_tiny(x, delta);
    }
    if (x.to_bits() & !SIGN_BIT) < 0x0080_0000 {
        super::utils::raise_underflow();
    }
    x
}

/// `|x| >= 2^16` (bit pattern): beyond the range of the `f32` trigonometric
/// kernels, which reduce the argument in plain binary64.
const TRIG_KERNEL_END: u32 = 0x4780_0000;

fma_dispatch! {
    /// Sine `sin(x)`.
    pub fn sin(x: f32) -> f32 = sin_impl;
}

#[inline(always)]
fn sin_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if !(0x3980_0000..TRIG_KERNEL_END).contains(&ax) {
        return sin_special(x);
    }
    finish_kernel::<TRIG_BAND>(kernels::sin::<HW>(x as f64), x, sin_slow)
}

#[cold]
#[inline(never)]
fn sin_slow(x: f32) -> f32 {
    narrow_cr(m64::sin(x as f64), x, &hc::SIN)
}

#[cold]
#[inline(never)]
fn sin_special(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        return domain_nan(x);
    }
    if ax >= TRIG_KERNEL_END {
        return sin_slow(x);
    }
    if ax == 0 {
        return x;
    }
    // |x| < 2^-12: sin(x) = x - x^3/6 + ... (inward)
    trig_tiny_result(x, -x)
}

fma_dispatch! {
    /// Cosine `cos(x)`.
    pub fn cos(x: f32) -> f32 = cos_impl;
}

#[inline(always)]
fn cos_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if !(0x3980_0000..TRIG_KERNEL_END).contains(&ax) {
        return cos_special(x);
    }
    finish_kernel::<TRIG_BAND>(kernels::cos::<HW>(x as f64), x, cos_slow)
}

#[cold]
#[inline(never)]
fn cos_slow(x: f32) -> f32 {
    narrow_cr(m64::cos(x as f64), x, &hc::COS)
}

#[cold]
#[inline(never)]
fn cos_special(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        return domain_nan(x);
    }
    if ax >= TRIG_KERNEL_END {
        return cos_slow(x);
    }
    if ax == 0 {
        return 1.0;
    }
    // |x| < 2^-12: cos(x) = 1 - x^2/2 + ... < 1
    trig_tiny_result(1.0, -1.0)
}

fma_dispatch! {
    /// Tangent `tan(x)`.
    pub fn tan(x: f32) -> f32 = tan_impl;
}

#[inline(always)]
fn tan_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if !(0x3980_0000..TRIG_KERNEL_END).contains(&ax) {
        return tan_special(x);
    }
    finish_kernel::<TAN_BAND>(kernels::tan::<HW>(x as f64), x, tan_slow)
}

#[cold]
#[inline(never)]
fn tan_slow(x: f32) -> f32 {
    narrow_cr(m64::tan(x as f64), x, &hc::TAN)
}

#[cold]
#[inline(never)]
fn tan_special(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        return domain_nan(x);
    }
    if ax >= TRIG_KERNEL_END {
        return tan_slow(x);
    }
    if ax == 0 {
        return x;
    }
    // |x| < 2^-12: tan(x) = x + x^3/3 + ... (outward)
    trig_tiny_result(x, x)
}

fma_dispatch! {
    /// Simultaneous `(sin(x), cos(x))`, each bit-identical to [`sin`] and [`cos`].
    pub fn sincos(x: f32) -> (f32, f32) = sincos_impl;
}

#[inline(always)]
fn sincos_impl<const HW: bool>(x: f32) -> (f32, f32) {
    let ax = x.to_bits() & !SIGN_BIT;
    if !(0x3980_0000..TRIG_KERNEL_END).contains(&ax) {
        return (sin_special(x), cos_special(x));
    }
    let (s, c) = kernels::sincos::<HW>(x as f64);
    (
        finish_kernel::<TRIG_BAND>(s, x, sin_slow),
        finish_kernel::<TRIG_BAND>(c, x, cos_slow),
    )
}

// ---- Inverse trigonometry ----

fma_dispatch! {
    /// Arcsine `asin(x)` in `[-pi/2, pi/2]`.
    pub fn asin(x: f32) -> f32 = asin_impl;
}

#[inline(always)]
fn asin_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax > EXP_MASK {
        return quiet(x);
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
    if ax < 0x3f80_0000 {
        let r = kernels::asin::<HW>(x as f64);
        if !maybe_near_boundary(r, ASIN_BAND) {
            return r as f32;
        }
    }
    asin_slow(x)
}

#[cold]
#[inline(never)]
fn asin_slow(x: f32) -> f32 {
    narrow_cr(m64::asin(x as f64), x, &hc::ASIN)
}

fma_dispatch! {
    /// Arccosine `acos(x)` in `[0, pi]`.
    pub fn acos(x: f32) -> f32 = acos_impl;
}

#[inline(always)]
fn acos_impl<const HW: bool>(x: f32) -> f32 {
    let u = x.to_bits();
    let ax = u & !SIGN_BIT;
    if ax > EXP_MASK {
        return quiet(x);
    }
    if ax > 0x3f80_0000 {
        return domain_nan(x);
    }
    if u == 0x3f80_0000 {
        return 0.0;
    }
    // 2^-18 <= |x| < 1. Below, acos(x) = pi/2 - x to 2^-56 and the kernel's
    // powers of x^2 would underflow: those go through the binary64 routine.
    if ax.wrapping_sub(0x3680_0000) < 0x3f80_0000 - 0x3680_0000 {
        let r = kernels::acos::<HW>(x as f64);
        if !maybe_near_boundary(r, ASIN_BAND) {
            return r as f32;
        }
    }
    acos_slow(x)
}

#[cold]
#[inline(never)]
fn acos_slow(x: f32) -> f32 {
    narrow_cr(m64::acos(x as f64), x, &hc::ACOS)
}

fma_dispatch! {
    /// Arctangent `atan(x)` in `[-pi/2, pi/2]`.
    pub fn atan(x: f32) -> f32 = atan_impl;
}

#[inline(always)]
fn atan_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax > EXP_MASK {
        return quiet(x);
    }
    if ax == 0 {
        return x;
    }
    if ax < 0x3980_0000 {
        // atan(x) = x - x^3/3 + ... (inward)
        return round_tiny(x, -x);
    }
    finish_kernel::<ATAN_BAND>(kernels::atan::<HW>(x as f64), x, atan_slow)
}

#[cold]
#[inline(never)]
fn atan_slow(x: f32) -> f32 {
    narrow_cr(m64::atan(x as f64), x, &hc::ATAN)
}

fma_dispatch! {
    /// Four-quadrant arctangent `atan2(y, x)` in `[-pi, pi]` (< 1 ULP; correctly
    /// rounded except possibly when the binary64 result is within two ulps of
    /// an `f32` rounding boundary).
    pub fn atan2(y: f32, x: f32) -> f32 = atan2_impl;
}

#[inline(always)]
fn atan2_impl<const HW: bool>(y: f32, x: f32) -> f32 {
    // Both finite and nonzero: the result is never exact.
    const FINITE_NONZERO: u32 = EXP_MASK - 1;
    let ay = (y.to_bits() & !SIGN_BIT).wrapping_sub(1);
    let ax = (x.to_bits() & !SIGN_BIT).wrapping_sub(1);
    if ay < FINITE_NONZERO && ax < FINITE_NONZERO {
        let r = kernels::atan2::<HW>(y as f64, x as f64);
        if !maybe_near_boundary(r, ATAN2_BAND) {
            return r as f32;
        }
    }
    atan2_slow(y, x)
}

/// [`atan2`] through the binary64 routine: special values, and results
/// next to an `f32` rounding boundary.
#[cold]
#[inline(never)]
fn atan2_slow(y: f32, x: f32) -> f32 {
    if isnan(x) || isnan(y) {
        return quiet2(x, y);
    }
    let r = m64::atan2(y as f64, x as f64);
    if near_boundary(r, super::utils::F64_BAND) {
        return atan2_hard(y, x, r);
    }
    r as f32
}

/// When `x > 0` and `|y / x| < 2^-27`, the binary64 `atan2` returns the
/// quotient `y / x`, but `atan(y / x)` is slightly smaller in magnitude: move
/// one binary64 ulp inward so narrowing rounds (and flags) like the exact
/// value. The division happens only here, after `x > 0` is known.
#[cold]
#[inline(never)]
fn atan2_hard(y: f32, x: f32, r: f64) -> f32 {
    if x > 0.0 && x.is_finite() && y.is_finite() && y != 0.0 && r != 0.0 {
        let ratio = m64::utils::opaque(y as f64) / x as f64;
        if r == ratio {
            return narrow(super::utils::f64_toward_zero(r));
        }
    }
    narrow(r)
}

// ---- Hyperbolic & inverse hyperbolic ----

fma_dispatch! {
    /// Hyperbolic sine `sinh(x)`.
    pub fn sinh(x: f32) -> f32 = sinh_impl;
}

#[inline(always)]
fn sinh_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        return if ax > EXP_MASK { quiet(x) } else { x };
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
    let r = kernels::sinh::<HW>(f32::from_bits(ax) as f64);
    let r = with_sign_of(r, x);
    finish_kernel::<HYP_BAND>(r, x, sinh_slow)
}

#[cold]
#[inline(never)]
fn sinh_slow(x: f32) -> f32 {
    narrow_cr(m64::sinh(x as f64), x, &hc::SINH)
}

fma_dispatch! {
    /// Hyperbolic cosine `cosh(x)`.
    pub fn cosh(x: f32) -> f32 = cosh_impl;
}

#[inline(always)]
fn cosh_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        return if ax > EXP_MASK {
            quiet(x)
        } else {
            f32::INFINITY
        };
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
    finish_kernel::<HYP_BAND>(kernels::cosh::<HW>(x as f64), x, cosh_slow)
}

#[cold]
#[inline(never)]
fn cosh_slow(x: f32) -> f32 {
    narrow_cr(m64::cosh(x as f64), x, &hc::COSH)
}

fma_dispatch! {
    /// Hyperbolic tangent `tanh(x)`.
    pub fn tanh(x: f32) -> f32 = tanh_impl;
}

#[inline(always)]
fn tanh_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return quiet(x);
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
        // |x| > 10: |tanh(x)| = 1 - 2e^{-2|x|} + ..., strictly inside +-1.
        let one = copysign(1.0, x);
        return round_tiny(one, -one);
    }
    let r = kernels::tanh::<HW>(f32::from_bits(ax) as f64);
    let r = with_sign_of(r, x);
    finish_kernel::<HYP_BAND>(r, x, tanh_slow)
}

#[cold]
#[inline(never)]
fn tanh_slow(x: f32) -> f32 {
    narrow_cr(m64::tanh(x as f64), x, &hc::TANH)
}

fma_dispatch! {
    /// Inverse hyperbolic sine `asinh(x)`.
    pub fn asinh(x: f32) -> f32 = asinh_impl;
}

#[inline(always)]
fn asinh_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        return if ax > EXP_MASK { quiet(x) } else { x };
    }
    if ax == 0 {
        return x;
    }
    if ax < 0x3980_0000 {
        // asinh(x) = x - x^3/6 + ... (inward)
        return round_tiny(x, -x);
    }
    let r = kernels::asinh::<HW>(f32::from_bits(ax) as f64);
    let r = with_sign_of(r, x);
    finish_kernel::<LOG1P_BAND>(r, x, asinh_slow)
}

#[cold]
#[inline(never)]
fn asinh_slow(x: f32) -> f32 {
    narrow_cr(m64::asinh(x as f64), x, &hc::ASINH)
}

fma_dispatch! {
    /// Inverse hyperbolic cosine `acosh(x)`.
    pub fn acosh(x: f32) -> f32 = acosh_impl;
}

#[inline(always)]
fn acosh_impl<const HW: bool>(x: f32) -> f32 {
    let u = x.to_bits();
    let ax = u & !SIGN_BIT;
    if ax > EXP_MASK {
        return quiet(x);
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
    finish_kernel::<LOG1P_BAND>(kernels::acosh::<HW>(x as f64), x, acosh_slow)
}

#[cold]
#[inline(never)]
fn acosh_slow(x: f32) -> f32 {
    narrow_cr(m64::acosh(x as f64), x, &hc::ACOSH)
}

fma_dispatch! {
    /// Inverse hyperbolic tangent `atanh(x)`.
    pub fn atanh(x: f32) -> f32 = atanh_impl;
}

#[inline(always)]
fn atanh_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax > EXP_MASK {
        return quiet(x);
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
    let r = kernels::atanh::<HW>(f32::from_bits(ax) as f64);
    let r = with_sign_of(r, x);
    finish_kernel::<LOG1P_BAND>(r, x, atanh_slow)
}

#[cold]
#[inline(never)]
fn atanh_slow(x: f32) -> f32 {
    narrow_cr(m64::atanh(x as f64), x, &hc::ATANH)
}

// ---- Power ----

fma_dispatch! {
    /// Power function `x^y`, matching glibc `powf` edge cases, rounding modes, and
    /// flags; below 1 ULP, and correctly rounded in all four rounding modes
    /// except possibly for a subnormal result or `|y|` outside
    /// `[2^-100, 2^40]` next to an `f32` rounding boundary (elsewhere such
    /// results are resolved in 192-bit fixed point).
    pub fn pow(x: f32, y: f32) -> f32 = pow_impl;
}

#[inline(always)]
fn pow_impl<const HW: bool>(x: f32, y: f32) -> f32 {
    let ux = x.to_bits();
    let uy = y.to_bits();
    // Fast path: x positive normal or subnormal (not 1), y finite with more
    // than five fractional bits (so x^y is never exact unless x is a power of
    // two, which the kernel handles exactly) and |y log2 x| < 126. It makes
    // no calls: everything else is a tail call to `pow_rest`.
    if ux.wrapping_sub(1) < EXP_MASK - 1 && ux != 0x3f80_0000 && pow_y_not_dyadic(uy) {
        let w = y as f64 * kernels::log2_times_64::<HW>(ux);
        if w.abs() < 126.0 * 64.0 {
            let r = kernels::exp2_64::<HW>(w);
            if !maybe_near_boundary(r, POW_BAND) {
                return r as f32;
            }
        }
    }
    pow_rest(x, y)
}

/// [`pow`] off the kernel's path: the commonest exponents it leaves out
/// (their results can be exact), then the general routine.
#[inline(never)]
fn pow_rest(x: f32, y: f32) -> f32 {
    let uy = y.to_bits();
    // x^2 is exact in binary64, so narrowing it is the one correct rounding,
    // with its flags, for every x; and x^(1/2) of a nonnegative finite x is
    // the correctly rounded square root.
    if uy == 0x4000_0000 {
        let xd = x as f64;
        return narrow(xd * xd);
    }
    if uy == 0x3f00_0000 && x.to_bits() < EXP_MASK {
        return super::sqrt(x);
    }
    pow_general(x, y)
}

/// Kernel error bound for `pow`: the relative error of log2 (2^-46) is
/// amplified by `|y log2 x| ln 2 < 88` (2^-39.5 relative, 2^13.5 ulps).
const POW_BAND: u64 = 1 << 18;

/// Whether `y` is finite, nonzero, below 2^18 in magnitude and not a
/// multiple of 2^-5 (so `x^y` is irrational for every positive `x` that is
/// not a power of two).
#[inline(always)]
fn pow_y_not_dyadic(uy: u32) -> bool {
    let e = (uy >> 23) & 0xff;
    // y = m 2^(e - 150) with a 24-bit m: a multiple of 2^-5 iff the low
    // (145 - e) bits of m are zero, which for e >= 122 are the bits left in
    // the word after a shift by e - 113 (the sign, the exponent and the
    // significand bits worth 2^-5 or more go out at the top).
    e.wrapping_sub(1) < 144 && (e < 122 || uy.wrapping_shl(e - 113) != 0)
}

#[cold]
#[inline(never)]
fn pow_general(x: f32, y: f32) -> f32 {
    if isnan(x) || isnan(y) {
        if is_snan(x) || is_snan(y) {
            return quiet2(x, y);
        }
        if x == 1.0 || y == 0.0 {
            return 1.0;
        }
        return quiet2(x, y);
    }
    if y == 0.0 || x == 1.0 {
        return 1.0;
    }
    if y == 1.0 {
        return x;
    }
    let r = m64::pow(x as f64, y as f64);
    if r.is_nan() {
        return domain_nan(x);
    }
    if near_boundary(r, super::utils::F64_BAND) {
        if let Some(v) = pow_resolve(x, y, r) {
            return narrow(v);
        }
    }
    narrow(r)
}

/// For a binary64 power `r` within two ulps of an `f32` rounding boundary
/// `b`, decide on which side of `b` the exact `|x|^y` lies by comparing
/// `y ln|x|` with `ln b` in 192-bit fixed point (error below 2^-130), and
/// return a binary64 value that narrows like the exact power. `None` when
/// the comparison does not apply (subnormal or overflowing results, or
/// `|y|` outside [2^-100, 2^40]).
#[cold]
#[inline(never)]
fn pow_resolve(x: f32, y: f32, r: f64) -> Option<f64> {
    use super::super::fixed::Fixed;
    use super::super::log_precision::log_magnitude;
    use core::cmp::Ordering;

    let ra = r.to_bits() & !(1u64 << 63);
    let ay = fabs(y) as f64;
    if !(0x3810_0000_0000_0000..0x47f0_0000_0000_0000).contains(&ra)
        || !(f64::from_bits(0x39b0_0000_0000_0000)..1.0995e12).contains(&ay)
    {
        return None;
    }
    // The boundary nearest r: a multiple of 2^28 binary64 ulps.
    let b_bits = (ra + (1 << 27)) & !((1u64 << 28) - 1);
    let ax = fabs(x) as f64;
    let lx = log_magnitude::<4>(ax.to_bits());
    let p = lx.mul(Fixed::from_float(ay));
    let p_neg = (ax < 1.0) != (y < 0.0);
    let lb = log_magnitude::<4>(b_bits);
    let b_neg = f64::from_bits(b_bits) < 1.0;
    let (mag, neg) = if p_neg == b_neg {
        let (d, borrow) = p.abs_diff(lb);
        (d, borrow ^ p_neg)
    } else {
        (p.add(lb), p_neg)
    };
    // ln errors below 2^13 units each, amplified by |y| < 2^40.
    let side = if mag.sub(Fixed::<4>::shifted(1, 56)).1 {
        Ordering::Equal
    } else if neg {
        Ordering::Less
    } else {
        Ordering::Greater
    };
    let v = match side {
        Ordering::Equal => b_bits,
        Ordering::Greater => b_bits + 1,
        Ordering::Less => b_bits - 1,
    };
    Some(f64::from_bits(v | (r.to_bits() & (1u64 << 63))))
}
