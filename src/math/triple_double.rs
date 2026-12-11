//! Triple-double arithmetic (about 150 bits) for the cold correctly rounded
//! fallbacks of the Bessel functions and of `sin`, `cos`, `tan` in directed
//! rounding modes, and the triple-double `sin`/`cos` built on it.

use super::trig::reduce_ph_frac_td;

/// `pi / 64` in triple-double (~159 bits).
pub(super) const PI_OVER_64_TD: Td = (
    f64::from_bits(0x3fa9_21fb_5444_2d18),
    f64::from_bits(0x3c41_a626_3314_5c07),
    f64::from_bits(0xb8cf_1976_b7ed_8fbc),
);

pub(super) type Td = (f64, f64, f64);

/// Exact 3-term sum `a + b = s + e1 + e2` in ALL four IEEE 754 rounding modes
/// (unlike Knuth's `two_sum`, which loses precision in directed rounding when
/// `|b| < ulp(a)` and `a + b` rounds away from `a`).
#[inline(always)]
pub(super) fn td_two_sum(a: f64, b: f64) -> (f64, f64, f64) {
    let (x, y) = if a.abs() >= b.abs() { (a, b) } else { (b, a) };
    let s = x + y;
    let d = s - x;
    let e1 = y - d;
    let e2 = if d.abs() >= y.abs() {
        y - (e1 + d)
    } else {
        (y - e1) - d
    };
    (s, e1, e2)
}

#[inline(always)]
pub(super) fn td_renorm(a: f64, b: f64, c: f64) -> Td {
    let (s, e1, e1b) = td_two_sum(a, b);
    let (s2, e2, e2b) = td_two_sum(e1, c + e1b);
    let (h, m, mb) = td_two_sum(s, s2);
    let (m, l, _) = td_two_sum(m, e2 + e2b + mb);
    (h, m, l)
}

#[inline(always)]
pub(super) fn td_add(a: Td, b: Td) -> Td {
    let (s0, e0, e0b) = td_two_sum(a.0, b.0);
    let (s1, e1, e1b) = td_two_sum(a.1, b.1);
    let (s2, _, _) = td_two_sum(a.2, b.2);
    let (t1, e2, e2b) = td_two_sum(s1, e0);
    let t2 = s2 + e1 + e2 + e0b + e1b + e2b;
    td_renorm(s0, t1, t2)
}

#[inline(always)]
pub(super) fn td_sub(a: Td, b: Td) -> Td {
    td_add(a, (-b.0, -b.1, -b.2))
}

/// Exact `a * b - p` for `p = a * b`, used only in cold triple-double paths so
/// `soft-fma` achieves full ~158-bit precision (unlike `mul_err::<false>`'s 26/27 split).
#[inline(always)]
pub(super) fn exact_mul_err<const HW: bool>(a: f64, b: f64, p: f64) -> f64 {
    super::utils::fma_t::<HW>(a, b, -p)
}

#[inline(always)]
pub(super) fn td_mul<const HW: bool>(a: Td, b: Td) -> Td {
    let p0 = a.0 * b.0;
    let e0 = exact_mul_err::<HW>(a.0, b.0, p0);
    let p1 = a.0 * b.1;
    let e1 = exact_mul_err::<HW>(a.0, b.1, p1);
    let p2 = a.1 * b.0;
    let e2 = exact_mul_err::<HW>(a.1, b.0, p2);
    let (m0, c0, c0b) = td_two_sum(p1, p2);
    let (m1, c1, c1b) = td_two_sum(e0, m0);
    let lo = c0 + c0b + c1 + c1b + e1 + e2 + a.0 * b.2 + a.2 * b.0 + a.1 * b.1;
    td_renorm(p0, m1, lo)
}

#[inline(always)]
pub(super) fn td_mul_f64<const HW: bool>(a: Td, b: f64) -> Td {
    let p0 = a.0 * b;
    let e0 = exact_mul_err::<HW>(a.0, b, p0);
    let p1 = a.1 * b;
    let e1 = exact_mul_err::<HW>(a.1, b, p1);
    let (m, c, cb) = td_two_sum(e0, p1);
    td_renorm(p0, m, c + cb + e1 + a.2 * b)
}

/// A scalar division the compiler cannot widen. Left alone, it turns a
/// division whose dividend sits in a vector register into a two-lane
/// division, and the unused lane (`0 / 0`, `x / 0`) raises INVALID or
/// DIVBYZERO. A volatile read of each operand keeps it scalar.
#[inline(always)]
fn scalar_div(a: f64, b: f64) -> f64 {
    super::utils::opaque(a) / super::utils::opaque(b)
}

#[inline(always)]
pub(super) fn td_div_f64<const HW: bool>(a: Td, b: f64) -> Td {
    let q0 = scalar_div(a.0, b);
    let r1 = td_sub(a, td_mul_f64::<HW>((q0, 0.0, 0.0), b));
    let q1 = scalar_div(r1.0, b);
    let r2 = td_sub(r1, td_mul_f64::<HW>((q1, 0.0, 0.0), b));
    let q2 = scalar_div(r2.0, b);
    td_renorm(q0, q1, q2)
}

#[inline(always)]
pub(super) fn td_div<const HW: bool>(a: Td, b: Td) -> Td {
    let q0 = scalar_div(a.0, b.0);
    let r1 = td_sub(a, td_mul_f64::<HW>(b, q0));
    let q1 = scalar_div(r1.0, b.0);
    let r2 = td_sub(r1, td_mul_f64::<HW>(b, q1));
    let q2 = scalar_div(r2.0, b.0);
    td_renorm(q0, q1, q2)
}

/// `(sin, cos)` of `x + k_shift * pi / 64` in triple-double (about 2^-150
/// relative) for finite `|x| >= 2^-10`.
#[cold]
#[inline(never)]
pub(super) fn sincos_shifted_td<const HW: bool>(x: f64, k_shift: usize) -> (Td, Td) {
    let (k, f_td) = reduce_ph_frac_td(x);
    let k_s = k.wrapping_add(k_shift) & 127;
    // Nearest quadrant (multiples of 32 steps = pi/2).
    let q = ((k_s + 16) >> 5) & 3;
    let rem_k = (((k_s as i32) - (q as i32) * 32 + 64).rem_euclid(128)) - 64;
    let steps = td_add((f64::from(rem_k), 0.0, 0.0), f_td);
    sincos_td_quadrant::<HW>(td_mul::<HW>(steps, PI_OVER_64_TD), q)
}

/// `(sin, cos)` of any finite `x` with `|x| >= 2^-30` in triple-double.
#[cold]
#[inline(never)]
pub(super) fn sincos_td_any<const HW: bool>(x: f64) -> (Td, Td) {
    if x.abs() < f64::from_bits(0x3f50_0000_0000_0000) {
        // |x| < 2^-10: no reduction needed.
        sincos_td_quadrant::<HW>((x, 0.0, 0.0), 0)
    } else {
        sincos_shifted_td::<HW>(x, 0)
    }
}

/// `(sin, cos)` of `r + q * pi/2` for `|r| <= 0.81` from the Taylor series.
#[inline(always)]
fn sincos_td_quadrant<const HW: bool>(r: Td, q: usize) -> (Td, Td) {
    // 18 terms of the series reach 2^-165 at |r| = 0.81; stop earlier once
    // the terms fall below 2^-160 relative (also avoiding underflow for tiny r).
    let neg_r2 = {
        let r2 = td_mul::<HW>(r, r);
        (-r2.0, -r2.1, -r2.2)
    };
    const STOP: f64 = f64::from_bits(0x35f0_0000_0000_0000); // 2^-160
    let mut s_term = r;
    let mut s_sum = r;
    let mut c_term: Td = (1.0, 0.0, 0.0);
    let mut c_sum = c_term;
    for k in 1u32..=18 {
        let k2 = f64::from(2 * k);
        c_term = td_div_f64::<HW>(td_mul::<HW>(c_term, neg_r2), (k2 - 1.0) * k2);
        c_sum = td_add(c_sum, c_term);
        s_term = td_div_f64::<HW>(td_mul::<HW>(s_term, neg_r2), k2 * (k2 + 1.0));
        s_sum = td_add(s_sum, s_term);
        if s_term.0.abs() <= s_sum.0.abs() * STOP && c_term.0.abs() <= STOP {
            break;
        }
    }
    let neg = |v: Td| (-v.0, -v.1, -v.2);
    match q {
        0 => (s_sum, c_sum),
        1 => (c_sum, neg(s_sum)),
        2 => (neg(s_sum), neg(c_sum)),
        _ => (neg(c_sum), s_sum),
    }
}
