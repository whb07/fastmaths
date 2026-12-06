//! tan(x) implementation.
//!
//! Uses the shared `pi / 64` reduction (`reduce_fast` for `|x| < 65536`,
//! 64-bit integer Payne-Hanek `reduce_ph_u64` above) and evaluates
//! `tan(x) = sin_dd(x) / cos_dd(x)` from `SINCOS64` using one hardware
//! division plus a double-double quotient refinement for ~0.501 ULP accuracy
//! in all four IEEE-754 rounding modes.

use super::mla;
use super::trig::{add_nearest, reduce_fast, reduce_ph_u64};
use super::trig_data::{SINCOS64, TAN_C3, TAN_C5, TAN_C7, TAN_C9};
use super::utils::{mul_err_approx, residual, rounds_to_nearest};

const SIGN_BIT: u64 = 0x8000_0000_0000_0000u64;
const EXP_MASK: u64 = 0x7ff0_0000_0000_0000u64;
const FAST_LIMIT: u64 = 0x40f0_0000_0000_0000u64; // 65536.0
/// For `|x| < 2^-27`, `x^3 / 3 < 0.25 ULP(x)` so `tan(x)` rounds to `x`.
const TINY_LIMIT: u64 = 0x3e40_0000_0000_0000u64; // 2^-27

/// Evaluate `tan(k * pi/64 + r + dr) = (S + C * tan(r + dr)) / (C - S * tan(r + dr))`
/// from `(k_mod128, r, dr)` with `|r| <= pi / 128`. Since `tan(x + pi) = tan(x)`,
/// only `k & 63` matters.
#[inline(always)]
fn eval_tan64<const HW: bool, const DIR: bool>(k: usize, r: f64, dr: f64) -> f64 {
    let [s_hi, s_lo, c_hi, c_lo] = SINCOS64.0[k & 63];

    let r2 = r * r;
    let r4 = r2 * r2;
    let p0 = mla::<HW>(r2, TAN_C5, TAN_C3);
    let p1 = mla::<HW>(r2, TAN_C9, TAN_C7);
    let p_tan = mla::<HW>(r4, p1, p0);
    let t_tail = mla::<HW>(r * r2, p_tan, dr);

    // Numerator: S + C * (r + t_tail) = sh + sl.
    let cr_hi = c_hi * r;
    let cr_lo = mul_err_approx::<HW>(c_hi, r, cr_hi);
    let sh = s_hi + cr_hi;
    let st_lo = (s_hi - sh) + cr_hi;
    let sl = (st_lo + cr_lo) + mla::<HW>(c_hi, t_tail, mla::<HW>(c_lo, r, s_lo));

    // Denominator: C - S * (r + t_tail) = ch0 + cl0, folded to (ch, cl) so
    // |cl / ch| <= 2^-53 and the single-step quotient residual is exact to >100 bits.
    let sr_hi = s_hi * r;
    let sr_lo = mul_err_approx::<HW>(s_hi, r, sr_hi);
    let ch0 = c_hi - sr_hi;
    let ct_lo = (c_hi - ch0) - sr_hi;
    let cl0 = (ct_lo - sr_lo) + mla::<HW>(-s_hi, t_tail, mla::<HW>(-s_lo, r, c_lo));

    let ch = ch0 + cl0;
    let cl = (ch0 - ch) + cl0;

    let inv = 1.0 / ch;
    let q_hi = sh * inv;
    let rem = residual::<HW>(q_hi, ch, sh) + mla::<HW>(-q_hi, cl, sl);
    let q_lo = rem * inv;
    add_nearest::<DIR>(q_hi, q_lo)
}

#[inline(always)]
fn tan_large_body<const HW: bool, const DIR: bool>(x: f64, ax: u64) -> f64 {
    if ax >= EXP_MASK {
        return super::domain_nan(x);
    }
    if !DIR && !rounds_to_nearest() {
        return tan_large_body::<HW, true>(x, ax);
    }
    let (k, r, dr) = reduce_ph_u64::<HW>(x);
    eval_tan64::<HW, DIR>(k, r, dr)
}

#[cold]
#[inline(never)]
fn tan_large_soft<const DIR: bool>(x: f64, ax: u64) -> f64 {
    tan_large_body::<false, DIR>(x, ax)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[cold]
#[inline(never)]
#[target_feature(enable = "fma")]
unsafe fn tan_large_fma<const DIR: bool>(x: f64, ax: u64) -> f64 {
    tan_large_body::<true, DIR>(x, ax)
}

#[cfg(target_arch = "aarch64")]
#[cold]
#[inline(never)]
fn tan_large_hw<const DIR: bool>(x: f64, ax: u64) -> f64 {
    tan_large_body::<true, DIR>(x, ax)
}

#[cold]
#[inline(never)]
fn tan_directed_soft(x: f64) -> f64 {
    tan_impl::<false, true>(x)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[cold]
#[inline(never)]
#[target_feature(enable = "fma")]
unsafe fn tan_directed_fma(x: f64) -> f64 {
    tan_impl::<true, true>(x)
}

#[cfg(target_arch = "aarch64")]
#[cold]
#[inline(never)]
fn tan_directed_hw(x: f64) -> f64 {
    tan_impl::<true, true>(x)
}

#[inline(always)]
fn tan_impl<const HW: bool, const DIR: bool>(x: f64) -> f64 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax < TINY_LIMIT {
        if ax != 0 && ax < f64::MIN_POSITIVE.to_bits() {
            super::utils::raise_underflow();
        }
        return x;
    }
    if ax >= FAST_LIMIT {
        if HW {
            #[cfg(any(
                target_arch = "x86_64",
                all(target_arch = "x86", target_feature = "sse2")
            ))]
            // SAFETY: HW is true only when FMA is available.
            return unsafe { tan_large_fma::<DIR>(x, ax) };
            #[cfg(target_arch = "aarch64")]
            return tan_large_hw::<DIR>(x, ax);
        }
        return tan_large_soft::<DIR>(x, ax);
    }
    if !DIR && !rounds_to_nearest() {
        if HW {
            #[cfg(any(
                target_arch = "x86_64",
                all(target_arch = "x86", target_feature = "sse2")
            ))]
            // SAFETY: HW is true only when FMA is available.
            return unsafe { tan_directed_fma(x) };
            #[cfg(target_arch = "aarch64")]
            return tan_directed_hw(x);
        }
        return tan_directed_soft(x);
    }
    let (k, r, dr) = reduce_fast::<HW, DIR>(x);
    eval_tan64::<HW, DIR>(k, r, dr)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn tan_fma(x: f64) -> f64 {
    tan_impl::<true, false>(x)
}

#[inline(always)]
fn tan_nearest<const HW: bool>(x: f64) -> f64 {
    tan_impl::<HW, false>(x)
}

/// Tangent (x in radians).
#[inline(always)]
pub fn tan(x: f64) -> f64 {
    dispatch_fma!(tan_nearest, tan_fma, x)
}
