//! tan(x) implementation.
//!
//! Uses the shared `pi / 64` reduction (`reduce_fast` for `|x| < 65536`,
//! 64-bit integer Payne-Hanek `reduce_ph_u64` above) and evaluates
//! `tan(k * pi/64 + r + dr) = (S + C * tan(r + dr)) / (C - S * tan(r + dr))`
//! from `SINCOS64` using one hardware division plus a double-double quotient
//! refinement for ~0.501 ULP accuracy in round-to-nearest. In the directed
//! modes the quotient of the double-double `sin` and `cos` goes through Ziv's
//! rounding test with a triple-double fallback, so it is correctly rounded.

use super::trig::{
    cold_trig_dispatch, reduce_fast, reduce_ph_u64, round_dd_or, sincos_dd_any, tiny_odd_result,
};
use super::trig_data::{SINCOS64, TAN_C3, TAN_C5, TAN_C7, TAN_C9};
use super::triple_double::{sincos_td_any, td_div};
use super::utils::rounds_to_nearest;
use super::{mla, mul_err, residual, two_sum};

const SIGN_BIT: u64 = 0x8000_0000_0000_0000u64;
const EXP_MASK: u64 = 0x7ff0_0000_0000_0000u64;
const FAST_LIMIT: u64 = 0x40f0_0000_0000_0000u64; // 65536.0
/// For `|x| < 2^-27`, `x^3 / 3 < 0.25 ULP(x)` so `tan(x)` rounds to `x` in RN
/// and strictly outward in directed modes.
const TINY_LIMIT: u64 = 0x3e40_0000_0000_0000u64; // 2^-27

/// Evaluate `tan(k * pi/64 + r + dr) = (S + C * tan(r + dr)) / (C - S * tan(r + dr))`
/// from `(k_mod128, r, dr)` with `|r| <= pi / 128` in round-to-nearest mode.
#[inline(always)]
fn eval_tan64<const HW: bool>(k: usize, r: f64, dr: f64) -> f64 {
    let [s_hi, s_lo, c_hi, c_lo] = SINCOS64.0[k & 63];

    let r2 = r * r;
    let r4 = r2 * r2;
    let p0 = mla::<HW>(r2, TAN_C5, TAN_C3);
    let p1 = mla::<HW>(r2, TAN_C9, TAN_C7);
    let p_tan = mla::<HW>(r4, p1, p0);
    let t_tail = mla::<HW>(r * r2, p_tan, dr);

    // Numerator: S + C * (r + t_tail) = sh + sl.
    let cr_hi = c_hi * r;
    let cr_lo = mul_err::<HW>(c_hi, r, cr_hi);
    let sh = s_hi + cr_hi;
    let st_lo = (s_hi - sh) + cr_hi;
    let sl = (st_lo + cr_lo) + mla::<HW>(c_hi, t_tail, mla::<HW>(c_lo, r, s_lo));

    // Denominator: C - S * (r + t_tail) = ch0 + cl0, folded to (ch, cl) so
    // |cl / ch| <= 2^-53 and the single-step quotient residual is exact to >100 bits.
    let sr_hi = s_hi * r;
    let sr_lo = mul_err::<HW>(s_hi, r, sr_hi);
    let ch0 = c_hi - sr_hi;
    let ct_lo = (c_hi - ch0) - sr_hi;
    let cl0 = (ct_lo - sr_lo) + mla::<HW>(-s_hi, t_tail, mla::<HW>(-s_lo, r, c_lo));

    let ch = ch0 + cl0;
    let cl = (ch0 - ch) + cl0;

    let inv = 1.0 / ch;
    let q_hi = sh * inv;
    let rem = residual::<HW>(q_hi, ch, sh) + mla::<HW>(-q_hi, cl, sl);
    let q_lo = rem * inv;
    q_hi + q_lo
}

/// Double-double quotient `s / c` (about 2^-103 relative beyond the errors of
/// `s` and `c`), normalized.
#[inline(always)]
fn dd_tan_from_sincos<const HW: bool>(s: (f64, f64), c: (f64, f64)) -> (f64, f64) {
    let q1 = s.0 / c.0;
    // The corrections q2 (~2^-53 q1) and q3 (~2^-106 q1) only need a few
    // correct bits: multiply by 1/c instead of chaining two more divisions.
    let inv = 1.0 / c.0;
    // r1 = s - c * q1
    let p1 = c.0 * q1;
    let pe1 = mul_err::<HW>(c.0, q1, p1);
    let (d0, d1) = two_sum(s.0, -p1);
    let r1_lo = d1 + (s.1 - pe1 - c.1 * q1);
    let (r1_hi, r1_lo) = two_sum(d0, r1_lo);
    let q2 = r1_hi * inv;
    // r2 = r1 - c * q2
    let p2 = c.0 * q2;
    let pe2 = mul_err::<HW>(c.0, q2, p2);
    let r2 = (r1_hi - p2) + (r1_lo - pe2 - c.1 * q2);
    let q3 = r2 * inv;
    let (hi, lo) = two_sum(q1, q2);
    let mut l = 0.0;
    let h = super::fasttwosum(hi, lo + q3, &mut l);
    (h, l)
}

/// Relative error bound of `dd_tan_from_sincos` on `eval_sincos64_dd` values
/// (twice that of sin and cos, plus margin).
const TAN_DD_REL_ERR: f64 = f64::from_bits(0x3b60_0000_0000_0000); // 2^-73

/// Triple-double `tan(x)` rounded in the active mode.
#[cold]
#[inline(never)]
fn tan_td<const HW: bool>(x: f64) -> f64 {
    let (s, c) = sincos_td_any::<HW>(x);
    let t = td_div::<HW>(s, c);
    t.0 + (t.1 + t.2)
}

#[inline(always)]
fn tan_large_body<const HW: bool>(x: f64, ax: u64) -> f64 {
    if ax >= EXP_MASK {
        return super::domain_nan(x);
    }
    if !rounds_to_nearest() {
        return tan_directed_body::<HW>(x);
    }
    let (k, r, dr) = reduce_ph_u64::<HW>(x);
    eval_tan64::<HW>(k, r, dr)
}

#[inline(always)]
fn tan_directed_body<const HW: bool>(x: f64) -> f64 {
    let (s, c) = sincos_dd_any::<HW>(x);
    round_dd_or(dd_tan_from_sincos::<HW>(s, c), TAN_DD_REL_ERR, || {
        tan_td::<HW>(x)
    })
}

cold_trig_dispatch!(
    tan_large,
    tan_large_soft,
    tan_large_fma,
    tan_large_hw,
    tan_large_body(x: f64, ax: u64) -> f64
);
cold_trig_dispatch!(
    tan_directed,
    tan_directed_soft,
    tan_directed_fma,
    tan_directed_hw,
    tan_directed_body(x: f64) -> f64
);

#[inline(always)]
fn tan_impl<const HW: bool>(x: f64) -> f64 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax < TINY_LIMIT {
        return tiny_odd_result(x, x);
    }
    if ax >= FAST_LIMIT {
        return tan_large::<HW>(x, ax);
    }
    if !rounds_to_nearest() {
        return tan_directed::<HW>(x);
    }
    let (k, r, dr) = reduce_fast::<HW, false>(x);
    eval_tan64::<HW>(k, r, dr)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn tan_fma(x: f64) -> f64 {
    tan_impl::<true>(x)
}

/// Tangent (x in radians).
#[inline(always)]
pub fn tan(x: f64) -> f64 {
    dispatch_fma!(tan_impl, tan_fma, x)
}
