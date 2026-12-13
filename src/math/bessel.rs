//! Bessel functions of the first and second kind: `j0`, `j1`, `jn`, `y0`, `y1`, `yn`.
//!
//! The fast paths evaluate in double-double with an error bound and a Ziv
//! rounding test:
//! - `J_0`, `J_1` on `[0, 38)` and `Y_0`, `Y_1` on `[2, 38)`: MPFR-generated
//!   degree-16 Taylor expansions on short intervals (`bessel_data.rs`); an
//!   interval next to a zero is expanded about the zero itself, so results keep
//!   full relative accuracy there.
//! - `Y_0`, `Y_1` on `(0, 2)`: `(2/pi) ln(x/2) J_nu(x)` plus power series, with
//!   the logarithm of `pow` (2^-67 relative).
//! - `x >= 38`: Hankel's asymptotic expansion with the phase `x - (2nu+1) pi/4`
//!   from the shared `pi / 64` Payne-Hanek reduction in `trig.rs`.
//! - `jn`, `yn`: forward recurrence (`Y_n`, and `J_n` for `n <= x`) or Miller's
//!   backward recurrence (`J_n`, `n > x`) from those seeds, with propagated
//!   error bounds.
//!
//! When the rounding test fails (mostly next to a zero), a cold fallback
//! recomputes the power series or the Hankel expansion in triple-double
//! (~158 bits). The kernels' error bounds are themselves checked against
//! MPFR in every rounding mode (`fast_kernel_error_bounds_hold_all_modes`).

use super::bessel_data::{
    HANKEL_P0, HANKEL_P1, HANKEL_Q0, HANKEL_Q1, J0_TAB, J1_TAB, JN_SERIES, Y0_S0, Y0_TAB, Y1_T1,
    Y1_TAB,
};
use super::pow::ln_dd_pow;
use super::trig::reduce_and_sincos_shifted_dd;
use super::triple_double::{
    Td, sincos_shifted_td, td_add, td_div, td_div_f64, td_mul, td_mul_f64, td_neg, td_prod_f64,
    td_sub,
};
use super::utils::{
    div_by_zero, quiet_nan, round_if_determined, round_tiny, scalar_div, square_err_approx,
};
use super::{domain_nan, fasttwosum, frexp, ln, mla, mul_err, residual, scalbn, sqrt, two_sum};

const SIGN_BIT: u64 = 0x8000_0000_0000_0000u64;
const EXP_MASK: u64 = 0x7ff0_0000_0000_0000u64;
const J01_TINY_LIMIT: u64 = 0x3e30_0000_0000_0000u64; // 2^-28
const Y1_TINY_LIMIT: u64 = 0x3c90_0000_0000_0000u64; // 2^-54

/// `sqrt(2 / pi)` in triple-double (~159 bits).
const SQRT_2_OVER_PI_TD: Td = (
    f64::from_bits(0x3fe9_8845_33d4_3651),
    f64::from_bits(0xbc8c_bc0d_30eb_fd15),
    f64::from_bits(0xb90c_7402_c7d6_0cfb),
);

/// `gamma - ln(2)` in triple-double (~159 bits).
const GAMMA_MINUS_LN2_TD: Td = (
    f64::from_bits(0xbfbd_adb0_1454_1eb2),
    f64::from_bits(0xbc1b_e095_d05c_0a81),
    f64::from_bits(0x38b4_a760_db89_1484),
);

/// `ln(2)` in triple-double (~159 bits).
const LN2_TD: Td = (
    f64::from_bits(0x3fe6_2e42_fefa_39ef),
    f64::from_bits(0x3c7a_bc9e_3b39_803f),
    f64::from_bits(0x3907_b57a_079a_1934),
);

/// `2 / pi` in triple-double (~159 bits).
const TWO_OVER_PI_TD: Td = (
    f64::from_bits(0x3fe4_5f30_6dc9_c883),
    f64::from_bits(0xbc86_b01e_c541_7056),
    f64::from_bits(0xb926_447e_493a_d4ce),
);

const SQRT_2_OVER_PI_DD: (f64, f64) = (SQRT_2_OVER_PI_TD.0, SQRT_2_OVER_PI_TD.1);
const TWO_OVER_PI_DD: (f64, f64) = (TWO_OVER_PI_TD.0, TWO_OVER_PI_TD.1);
const GAMMA_MINUS_LN2_DD: (f64, f64) = (GAMMA_MINUS_LN2_TD.0, GAMMA_MINUS_LN2_TD.1);

/// `2^e` for `-1022 <= e <= 1023`.
#[inline(always)]
const fn pow2(e: i32) -> f64 {
    f64::from_bits(((1023 + e) as u64) << 52)
}

/// Triple-double `sqrt(x)` for `x >= 38` (called only from `asymp_td`).
#[inline(always)]
fn td_sqrt<const HW: bool>(x: f64) -> Td {
    debug_assert!(x >= 1.0);
    let (xs, scale) = if x > pow2(500) {
        (x * pow2(-512), pow2(256))
    } else {
        (x, 1.0)
    };
    let s0 = sqrt(xs);
    let mut y: Td = (s0, 0.0, 0.0);
    // Two Newton steps lift 53 -> 106 -> 158 bits.
    for _ in 0..2 {
        let q = td_div::<HW>((xs, 0.0, 0.0), y);
        let sum = td_add(y, q);
        y = (0.5 * sum.0, 0.5 * sum.1, 0.5 * sum.2);
    }
    (y.0 * scale, y.1 * scale, y.2 * scale)
}

#[inline]
fn hankel_pq_td<const HW: bool>(two_nu: f64, x: f64) -> (Td, Td) {
    let inv_8x = td_div_f64::<HW>((0.125, 0.0, 0.0), x);
    let mut p: Td = (1.0, 0.0, 0.0);
    let mut q: Td = (0.0, 0.0, 0.0);
    let mut term: Td = (1.0, 0.0, 0.0);
    let mut prev_abs = f64::INFINITY;
    let mut m = 1u32;
    // Up to 80 terms reaches optimal truncation (~2^-113 at x = 38).
    while m <= 80 {
        // 4 nu^2 - (2m - 1)^2 as two exact factors (4 nu^2 - 1 exceeds 2^53
        // starting at nu = 47_453_133).
        let odd = f64::from(2 * m - 1);
        let step = td_mul_f64::<HW>(td_mul_f64::<HW>(inv_8x, two_nu - odd), two_nu + odd);
        let next = td_mul::<HW>(term, td_div_f64::<HW>(step, f64::from(m)));
        let next_abs = next.0.abs();
        if next_abs > prev_abs {
            break;
        }
        term = next;
        prev_abs = next_abs;
        let signed = if ((m >> 1) & 1) != 0 {
            td_neg(term)
        } else {
            term
        };
        if (m & 1) == 0 {
            p = td_add(p, signed);
        } else {
            q = td_add(q, signed);
        }
        if next_abs <= 1e-48 {
            break;
        }
        m += 1;
    }
    (p, q)
}

#[inline]
fn asymp_td<const HW: bool>(two_nu: f64, k_shift: usize, x: f64, is_y: bool) -> Td {
    let (sin_t, cos_t) = sincos_shifted_td::<HW>(x, k_shift);
    let amp = td_div::<HW>(SQRT_2_OVER_PI_TD, td_sqrt::<HW>(x));
    let phase = if x >= pow2(165) * (1.0 + two_nu * two_nu) {
        // x >= 2^165 (1 + 4 nu^2): Q = O((1 + 4 nu^2) / x) < 2^-165.
        if is_y { sin_t } else { cos_t }
    } else {
        let (p, q) = hankel_pq_td::<HW>(two_nu, x);
        if is_y {
            td_add(td_mul::<HW>(p, sin_t), td_mul::<HW>(q, cos_t))
        } else {
            td_sub(td_mul::<HW>(p, cos_t), td_mul::<HW>(q, sin_t))
        }
    };
    td_mul::<HW>(amp, phase)
}

#[inline]
fn ln_td<const HW: bool>(x: f64) -> Td {
    let (mut m, mut e) = frexp(x);
    if m < core::f64::consts::FRAC_1_SQRT_2 {
        m *= 2.0;
        e -= 1;
    }
    let ln_m = if m == 1.0 {
        (0.0, 0.0, 0.0)
    } else {
        let num = td_sub((m, 0.0, 0.0), (1.0, 0.0, 0.0));
        let den = td_add((m, 0.0, 0.0), (1.0, 0.0, 0.0));
        let t = td_div::<HW>(num, den);
        let t2 = td_mul::<HW>(t, t);
        let mut sum: Td = (0.0, 0.0, 0.0);
        let mut pow = t;
        // k = 61 reaches 2^-163.7 at worst |t| = (sqrt(2)-1)/(sqrt(2)+1);
        // break early before multiplying so near-power-of-two t never underflows.
        for k in (1u32..=61).step_by(2) {
            let term = td_div_f64::<HW>(pow, f64::from(k));
            sum = td_add(sum, term);
            if k == 61 || t2.0 <= 1e-48 || pow.0.abs() * t2.0 <= sum.0.abs() * 1e-48 {
                break;
            }
            pow = td_mul::<HW>(pow, t2);
        }
        (2.0 * sum.0, 2.0 * sum.1, 2.0 * sum.2)
    };
    td_add(td_mul_f64::<HW>(LN2_TD, f64::from(e)), ln_m)
}

/// `-hx^2` (`hx = x/2`) as an exact triple-double.
#[inline(always)]
fn neg_quarter_square_td<const HW: bool>(hx: f64) -> Td {
    td_neg(td_prod_f64::<HW>(hx, hx))
}

/// `J_0(x)` (`NU1 = false`) or `J_1(x)` from the power series in
/// triple-double: terms `(-x^2/4)^k / (k! (k + nu)!)` times `(x/2)^nu`.
#[inline]
fn j_series_td<const HW: bool, const NU1: bool>(x: f64) -> Td {
    let hx = 0.5 * x;
    let q_td = neg_quarter_square_td::<HW>(hx);
    let nu = if NU1 { 1.0 } else { 0.0 };
    let mut term: Td = (if NU1 { hx } else { 1.0 }, 0.0, 0.0);
    let mut sum = term;
    let mut k = 1u32;
    while k < 120 {
        let kf = f64::from(k);
        term = td_mul::<HW>(term, q_td);
        term = td_div_f64::<HW>(term, kf * (kf + nu));
        sum = td_add(sum, term);
        if kf > hx && term.0.abs() <= sum.0.abs() * 1e-47 {
            break;
        }
        k += 1;
    }
    sum
}

#[inline]
fn y0_series_td<const HW: bool>(x: f64) -> (f64, f64) {
    let hx = 0.5 * x;
    let q_td = neg_quarter_square_td::<HW>(hx);
    let mut term: Td = (1.0, 0.0, 0.0);
    let mut j0_sum = term;
    let mut h_sum: Td = (0.0, 0.0, 0.0);
    let mut harm: Td = (0.0, 0.0, 0.0);
    let mut k = 1u32;
    while k < 120 {
        let kf = f64::from(k);
        harm = td_add(harm, td_div_f64::<HW>((1.0, 0.0, 0.0), kf));
        term = td_mul::<HW>(term, q_td);
        term = td_div_f64::<HW>(term, kf * kf);
        j0_sum = td_add(j0_sum, term);
        let h_term = td_mul::<HW>(term, harm);
        h_sum = td_add(h_sum, h_term);
        if kf > hx && h_term.0.abs() <= (j0_sum.0.abs() + h_sum.0.abs()) * 1e-47 {
            break;
        }
        k += 1;
    }
    let lhg = td_add(ln_td::<HW>(x), GAMMA_MINUS_LN2_TD);
    let total = td_sub(td_mul::<HW>(lhg, j0_sum), h_sum);
    let res = td_mul::<HW>(TWO_OVER_PI_TD, total);
    (res.0, res.1 + res.2)
}

#[inline]
fn y1_series_td<const HW: bool>(x: f64) -> (f64, f64) {
    let hx = 0.5 * x;
    let q_td = neg_quarter_square_td::<HW>(hx);
    let mut term: Td = (hx, 0.0, 0.0);
    let mut j1_sum = term;
    let mut harm_kp1: Td = (1.0, 0.0, 0.0);
    let mut h_sum = term;
    let mut k = 1u32;
    while k < 120 {
        let kf = f64::from(k);
        let kp1 = kf + 1.0;
        let harm_k = harm_kp1;
        harm_kp1 = td_add(harm_kp1, td_div_f64::<HW>((1.0, 0.0, 0.0), kp1));
        term = td_mul::<HW>(term, q_td);
        term = td_div_f64::<HW>(term, kf * kp1);
        j1_sum = td_add(j1_sum, term);
        let h_term = td_mul::<HW>(term, td_add(harm_k, harm_kp1));
        h_sum = td_add(h_sum, h_term);
        if kf > hx && h_term.0.abs() <= (j1_sum.0.abs() + h_sum.0.abs()) * 1e-47 {
            break;
        }
        k += 1;
    }
    let lhg = td_add(ln_td::<HW>(x), GAMMA_MINUS_LN2_TD);
    let inv_x = td_div_f64::<HW>((1.0, 0.0, 0.0), x);
    let half_h = (0.5 * h_sum.0, 0.5 * h_sum.1, 0.5 * h_sum.2);
    let total = td_sub(td_sub(td_mul::<HW>(lhg, j1_sum), inv_x), half_h);
    let res = td_mul::<HW>(TWO_OVER_PI_TD, total);
    (res.0, res.1 + res.2)
}

// ---- Double-double arithmetic (rounding-mode safe with HW FMA or split_26) ----

#[inline(always)]
fn dd_add(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    let (s, e) = two_sum(a.0, b.0);
    let mut lo = 0.0;
    let hi = fasttwosum(s, e + (a.1 + b.1), &mut lo);
    (hi, lo)
}

#[inline(always)]
fn dd_sub(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    dd_add(a, (-b.0, -b.1))
}

#[inline(always)]
fn dd_mul<const HW: bool>(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    let p = a.0 * b.0;
    let pe = mul_err::<HW>(a.0, b.0, p);
    let e = pe + mla::<HW>(a.0, b.1, a.1 * b.0);
    let mut lo = 0.0;
    let hi = fasttwosum(p, e, &mut lo);
    (hi, lo)
}

#[inline(always)]
fn dd_mul_f64<const HW: bool>(a: (f64, f64), b: f64) -> (f64, f64) {
    let p = a.0 * b;
    let pe = mul_err::<HW>(a.0, b, p);
    let mut lo = 0.0;
    let hi = fasttwosum(p, mla::<HW>(a.1, b, pe), &mut lo);
    (hi, lo)
}

#[inline(always)]
fn dd_div<const HW: bool>(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    // Scalar divisions: only cold paths use this, and their flags must not
    // depend on how the compiler pairs the quotients (see `scalar_div`).
    let q1 = scalar_div(a.0, b.0);
    let r = dd_sub(a, dd_mul_f64::<HW>(b, q1));
    let q2 = scalar_div(r.0, b.0);
    let r2 = dd_sub(r, dd_mul_f64::<HW>(b, q2));
    let q3 = scalar_div(r2.0, b.0);
    let (s, e) = two_sum(q1, q2);
    dd_add((s, e), (q3, 0.0))
}

// ---- The accurate tier: triple-double ----

/// `J_0(x)` in full 3-limb triple-double precision.
#[inline(always)]
fn j0_td_3<const HW: bool>(x: f64) -> Td {
    if x < 38.0 {
        j_series_td::<HW, false>(x)
    } else {
        asymp_td::<HW>(0.0, hankel_shift(0), x, false)
    }
}

/// `J_1(x)` in full 3-limb triple-double precision.
#[inline(always)]
fn j1_td_3<const HW: bool>(x: f64) -> Td {
    if x < 38.0 {
        j_series_td::<HW, true>(x)
    } else {
        asymp_td::<HW>(2.0, hankel_shift(1), x, false)
    }
}

/// `J_0(x)` in triple-double precision, as `hi + lo`.
#[inline(always)]
fn j0_td<const HW: bool>(x: f64) -> (f64, f64) {
    let r = j0_td_3::<HW>(x);
    (r.0, r.1 + r.2)
}

/// `Y_0(x)` in triple-double precision, as `hi + lo`.
#[inline(always)]
fn y0_td<const HW: bool>(x: f64) -> (f64, f64) {
    if x < 38.0 {
        y0_series_td::<HW>(x)
    } else {
        let r = asymp_td::<HW>(0.0, hankel_shift(0), x, true);
        (r.0, r.1 + r.2)
    }
}

/// `J_1(x)` in triple-double precision, as `hi + lo`.
#[inline(always)]
fn j1_td<const HW: bool>(x: f64) -> (f64, f64) {
    let r = j1_td_3::<HW>(x);
    (r.0, r.1 + r.2)
}

/// `Y_1(x)` in triple-double precision, as `hi + lo`.
#[inline(always)]
fn y1_td<const HW: bool>(x: f64) -> (f64, f64) {
    if x < 38.0 {
        y1_series_td::<HW>(x)
    } else {
        let r = asymp_td::<HW>(2.0, hankel_shift(1), x, true);
        (r.0, r.1 + r.2)
    }
}

// ---- Fast double-double kernels with a Ziv rounding test ----
//
// Each kernel returns an unrounded double-double approximation `hi + lo` and a
// bound `err` on its absolute error (about 2^-67 relative). `ziv_round` accepts
// the result when every value within the bound rounds to the same `f64` in the
// active rounding mode, which then is the correctly rounded result. Otherwise
// (about one input in 10^4, mostly next to a zero of the function) the caller
// falls back to the slower extended-precision evaluations above.

/// Unrounded double-double result `hi + lo` with absolute error at most `err`.
#[derive(Clone, Copy)]
struct Approx {
    hi: f64,
    lo: f64,
    err: f64,
}

impl Approx {
    /// A value that always fails Ziv's test (sends the caller to its slow path).
    const FAIL: Approx = Approx {
        hi: 0.0,
        lo: 0.0,
        err: f64::INFINITY,
    };

    /// A double-double taken as exact (error not tracked).
    #[inline(always)]
    fn exact(v: (f64, f64)) -> Self {
        Approx {
            hi: v.0,
            lo: v.1,
            err: 0.0,
        }
    }

    #[inline(always)]
    fn neg_if(self, neg: bool) -> Self {
        if neg {
            Approx {
                hi: -self.hi,
                lo: -self.lo,
                err: self.err,
            }
        } else {
            self
        }
    }
}

/// The result rounded in the active rounding mode, if `[hi + lo - err, hi + lo + err]`
/// rounds to a single `f64` (Ziv's test). A non-finite `err` always fails.
#[inline(always)]
fn ziv_round(a: Approx) -> Option<f64> {
    round_if_determined(a.hi, a.lo, a.err)
}

/// `(ah + al) + (th + tl) * (sh + sl)` as a normalized double-double.
#[inline(always)]
fn dd_horner_step<const HW: bool>(
    ah: f64,
    al: f64,
    th: f64,
    tl: f64,
    sh: f64,
    sl: f64,
) -> (f64, f64) {
    let p = sh * th;
    let pe = mul_err::<HW>(sh, th, p);
    let (s, e) = two_sum(ah, p);
    let rest = e + (pe + mla::<HW>(sh, tl, mla::<HW>(sl, th, al)));
    let mut lo = 0.0;
    let hi = fasttwosum(s, rest, &mut lo);
    (hi, lo)
}

/// Double-double reciprocal `k / x` for `x` with `|x| <= 2^1000`, `k` a small power of two.
#[inline(always)]
fn dd_recip<const HW: bool>(k: f64, x: f64) -> (f64, f64) {
    let i = k / x;
    // k - x*i is exact (Sterbenz); multiplying by i / k (exact: k is a power of
    // two) costs 2^-105.
    (i, residual::<HW>(x, i, k) * (i / k))
}

/// Evaluates a packed polynomial `[hi_0..hi_{NHI-1}, lo_0..lo_{NDD-1}]` at `t`:
/// upper terms `NDD..NHI` in binary64, lowest `NDD` terms in double-double.
#[inline(always)]
fn dd_poly_packed<const HW: bool, const NHI: usize, const NDD: usize>(
    tab: &[u64],
    (th, tl): (f64, f64),
) -> (f64, f64) {
    let hi = |k: usize| f64::from_bits(tab[k]);
    let lo = |k: usize| f64::from_bits(tab[NHI + k]);
    let mut q = hi(NHI - 1);
    for k in (NDD..NHI - 1).rev() {
        q = mla::<HW>(q, th, hi(k));
    }
    let (mut sh, mut sl) = (q, 0.0);
    for k in (0..NDD).rev() {
        (sh, sl) = dd_horner_step::<HW>(hi(k), lo(k), th, tl, sh, sl);
    }
    (sh, sl)
}

type Row = [u64; 25];

/// Evaluates the degree-16 Taylor expansion stored in `row` (see
/// `scripts/generate_bessel_tables.c`) at `x`: `sum a_k t^k` with
/// `t = x - (c_hi + c_lo)`, the first six terms in double-double.
#[inline(always)]
fn taylor_eval<const HW: bool>(row: &Row, x: f64) -> Approx {
    let c = |k: usize| f64::from_bits(row[k]);
    // x - c_hi is exact: x and c_hi are within a factor of two (c_hi >= 1/4,
    // |x - c_hi| <= 3/8 * c_hi), or c_hi = 0.
    let (th, tl) = two_sum(x - c(0), -c(1));
    // Terms t^6 .. t^16 in binary64, by pairs (Estrin) to shorten the
    // dependency chain: the rounding stays within a few ulps of the leading
    // terms, far inside the 2^-49 allowed for below.
    let t2 = th * th;
    let t4 = t2 * t2;
    let pair = |k: usize| mla::<HW>(c(k + 1), th, c(k));
    let low = mla::<HW>(
        mla::<HW>(pair(14), t2, pair(12)),
        t4,
        mla::<HW>(pair(10), t2, pair(8)),
    );
    let high = mla::<HW>(c(18), t2, pair(16));
    let q = mla::<HW>(high, t4 * t4, low);
    let (mut sh, mut sl) = (q, 0.0);
    for k in (0..6).rev() {
        (sh, sl) = dd_horner_step::<HW>(c(2 + k), c(19 + k), th, tl, sh, sl);
    }
    let t6 = t4 * t2;
    // Rounding in the f64 part (terms t^6 and above), plus truncation (below
    // 2^-69.9 relative, checked by the generator) and double-double rounding.
    let err = t6 * (q.abs() + c(8).abs()) * pow2(-49) + sh.abs() * pow2(-67);
    Approx {
        hi: sh,
        lo: sl,
        err,
    }
}

/// [`taylor_eval`] in plain binary64, for the `f32` routines: the same
/// expansion without the double-double head, good to a few ulps of the
/// result (also next to a zero, whose interval is expanded about it).
#[inline(always)]
fn taylor_eval_f64<const HW: bool>(row: &Row, x: f64) -> f64 {
    let c = |k: usize| f64::from_bits(row[k]);
    let t = (x - c(0)) - c(1);
    let t2 = t * t;
    let t4 = t2 * t2;
    let t8 = t4 * t4;
    // a_k is entry 2 + k; pairs, then Estrin's scheme.
    let pair = |k: usize| mla::<HW>(c(k + 3), t, c(k + 2));
    let quad = |k: usize| mla::<HW>(pair(k + 2), t2, pair(k));
    let low = mla::<HW>(quad(4), t4, quad(0));
    let high = mla::<HW>(quad(12), t4, quad(8));
    mla::<HW>(mla::<HW>(c(18), t8, high), t8, low)
}

/// `J_0` or `J_1` table row for `0 <= x < 38` (intervals of width 1/4).
#[inline(always)]
fn j_row(tab: &[Row; 152], x: f64) -> &Row {
    // SAFETY: 0 <= 4 x < 152. (A signed conversion is one instruction; the
    // checked unsigned one is several.)
    &tab[unsafe { (x * 4.0).to_int_unchecked::<i64>() } as usize]
}

/// `Y_0` or `Y_1` table row for `2 <= x < 38` (width 1/16 below 8, then 1/4).
#[inline(always)]
fn y_row(tab: &[Row; 216], x: f64) -> &Row {
    // Both subtractions are exact. Select the operands before the single
    // conversion: a branch-free conversion of a negative value would raise
    // INVALID (aarch64 fcvtzu).
    let (base, step, off) = if x < 8.0 {
        (2.0, 16.0, 0.0)
    } else {
        (8.0, 4.0, 96.0)
    };
    // SAFETY: the index is in 0..216.
    &tab[unsafe { ((x - base) * step + off).to_int_unchecked::<i64>() } as usize]
}

/// Approximate `J_0(x)` (`NU1 = false`) or `J_1(x)` for `0 <= x < 38`, for `f32`.
#[inline(always)]
pub(super) fn j_table_f64<const HW: bool, const NU1: bool>(x: f64) -> f64 {
    debug_assert!((0.0..38.0).contains(&x));
    taylor_eval_f64::<HW>(j_row(if NU1 { &J1_TAB } else { &J0_TAB }, x), x)
}

/// Approximate `Y_0(x)` (`NU1 = false`) or `Y_1(x)` for `2 <= x < 38`, for `f32`.
#[inline(always)]
pub(super) fn y_table_f64<const HW: bool, const NU1: bool>(x: f64) -> f64 {
    debug_assert!((2.0..38.0).contains(&x));
    taylor_eval_f64::<HW>(y_row(if NU1 { &Y1_TAB } else { &Y0_TAB }, x), x)
}

/// `J_0` or `J_1` table lookup for `0 <= x < 38` (intervals of width 1/4).
#[inline(always)]
fn j_table<const HW: bool>(tab: &[Row; 152], x: f64) -> Approx {
    taylor_eval::<HW>(j_row(tab, x), x)
}

/// `Y_0` or `Y_1` table lookup for `2 <= x < 38` (width 1/16 below 8, then 1/4).
#[inline(always)]
fn y_table<const HW: bool>(tab: &[Row; 216], x: f64) -> Approx {
    taylor_eval::<HW>(y_row(tab, x), x)
}

/// `1 / sqrt(x)` in double-double for `38 <= x < inf`.
#[inline(always)]
fn inv_sqrt_dd<const HW: bool>(x: f64) -> (f64, f64) {
    let (xs, post) = if x >= pow2(512) {
        (x * pow2(-512), pow2(-256))
    } else {
        (x, 1.0)
    };
    let s = sqrt(xs);
    let r = 1.0 / s;
    // (xs - s^2) / (2 s), the division as a product with r / 2 (2^-105).
    let sl = residual::<HW>(s, s, xs) * (0.5 * r);
    let e = residual::<HW>(s, r, 1.0);
    // 1 / (s + sl) = r (1 + e) - r^2 sl + ...
    let rl = r * mla::<HW>(-sl, r, e);
    (r * post, rl * post)
}

/// The parts of Hankel's expansion shared by the orders and kinds at one `x`:
/// `sin` and `cos` of the phase `chi = x + shift * pi / 64` and the amplitude
/// `sqrt(2 / (pi x))`, all in double-double.
struct HankelBasis {
    sin: (f64, f64),
    cos: (f64, f64),
    amp: (f64, f64),
}

impl HankelBasis {
    #[inline(always)]
    fn new<const HW: bool>(x: f64, shift: usize) -> Self {
        let (sin, cos) = reduce_and_sincos_shifted_dd::<HW>(x, shift);
        let amp = dd_mul::<HW>(SQRT_2_OVER_PI_DD, inv_sqrt_dd::<HW>(x));
        HankelBasis { sin, cos, amp }
    }

    /// The basis for the phase `chi - pi/2`: sin -> -cos, cos -> sin.
    #[inline(always)]
    fn quarter_turn_back(&self) -> Self {
        HankelBasis {
            sin: (-self.cos.0, -self.cos.1),
            cos: self.sin,
            amp: self.amp,
        }
    }

    /// Leading term `sqrt(2 / (pi x)) * (sin(chi) or cos(chi))` for `x >= 2^200`,
    /// where `|Q| < 2^-139` and `|P - 1| < 2^-278`.
    #[inline(always)]
    fn leading<const HW: bool, const IS_Y: bool>(&self) -> Approx {
        let phase = if IS_Y { self.sin } else { self.cos };
        let (hi, lo) = dd_mul::<HW>(self.amp, phase);
        Approx {
            hi,
            lo,
            err: self.amp.0 * pow2(-73),
        }
    }
}

/// `sqrt(2 / (pi x)) (P lead + Q other)` with `lead, other = cos(chi), -sin(chi)`
/// for `J` and `sin(chi), cos(chi)` for `Y` (from `basis`);
/// `P = 1 + p`, `Q = q + qt` (`p`, `q` in double-double, `qt` small).
/// `tail_err` bounds the error of the parts of `P` and `Q` computed in
/// binary64 and `trunc` the series truncation, both relative to the
/// amplitude.
#[inline(always)]
fn hankel_combine<const HW: bool, const IS_Y: bool>(
    basis: &HankelBasis,
    p: (f64, f64),
    q: (f64, f64),
    qt: f64,
    tail_err: f64,
    trunc: f64,
) -> Approx {
    let ((sh, sl), (ch, cl)) = (basis.sin, basis.cos);
    let (lh, ll, oh, ol) = if IS_Y {
        (sh, sl, ch, cl)
    } else {
        (ch, cl, -sh, -sl)
    };
    let qo = dd_mul::<HW>(q, (oh, ol));
    let pl = dd_mul::<HW>(p, (lh, ll));
    let (s, e) = two_sum(lh, qo.0);
    let (s, e2) = two_sum(s, pl.0);
    let (phh, phl) = two_sum(s, (e + e2) + (ll + qo.1 + pl.1 + qt * oh));
    let amp = basis.amp;
    let (hi, lo) = dd_mul::<HW>(amp, (phh, phl));
    let err = amp.0 * (pow2(-73) + trunc + tail_err);
    Approx { hi, lo, err }
}

/// Hankel asymptotic expansion of `J_nu` / `Y_nu` (`nu` = 0 or 1) for `x >= 38`.
#[inline(always)]
fn hankel01<const HW: bool, const NU1: bool, const IS_Y: bool>(x: f64) -> Approx {
    let basis = HankelBasis::new::<HW>(x, hankel_shift(if NU1 { 1 } else { 0 }));
    hankel01_with::<HW, NU1, IS_Y>(x, &basis, hankel_recip::<HW>(x))
}

/// `(C_0(x), C_1(x))` (`J` or `Y`) for `x >= 38`, sharing the range reduction
/// and amplitude: the order-1 phase is the order-0 phase minus `pi/2`.
#[inline(always)]
fn hankel01_pair<const HW: bool, const IS_Y: bool>(x: f64) -> (Approx, Approx) {
    let b0 = HankelBasis::new::<HW>(x, hankel_shift(0));
    let b1 = b0.quarter_turn_back();
    let recip = hankel_recip::<HW>(x);
    (
        hankel01_with::<HW, false, IS_Y>(x, &b0, recip),
        hankel01_with::<HW, true, IS_Y>(x, &b1, recip),
    )
}

/// `1 / x` in double-double where the Hankel tails need it (`x < 2^200`);
/// above, it is unused and not computed (for `x` near `f64::MAX` it would be
/// subnormal and raise UNDERFLOW).
#[inline(always)]
fn hankel_recip<const HW: bool>(x: f64) -> (f64, f64) {
    if x < pow2(200) {
        dd_recip::<HW>(1.0, x)
    } else {
        (0.0, 0.0)
    }
}

/// `hankel01` given the basis and `hankel_recip(x)`.
#[inline(always)]
fn hankel01_with<const HW: bool, const NU1: bool, const IS_Y: bool>(
    x: f64,
    basis: &HankelBasis,
    (i, il): (f64, f64),
) -> Approx {
    let (pc, qc) = if NU1 {
        (&HANKEL_P1, &HANKEL_Q1)
    } else {
        (&HANKEL_P0, &HANKEL_Q0)
    };
    if x >= pow2(200) {
        // |Q| < 2^-198 and |P - 1| < 2^-400: the leading term is exact to 2^-190.
        return basis.leading::<HW, IS_Y>();
    }
    // w = 1 / x^2 in double-double.
    let wh = i * i;
    let wl = mla::<HW>(2.0 * i, il, square_err_approx::<HW>(i, wh));
    // HANKEL_P* stores p_1..p_11 (index k - 1); HANKEL_Q* stores q_0..q_11.
    let hp = |k: usize| f64::from_bits(pc[k - 1]);
    let hq = |k: usize| f64::from_bits(qc[k]);
    let mut pp = hp(11);
    let mut qq = hq(11);
    for k in (2..11).rev() {
        pp = mla::<HW>(pp, wh, hp(k));
        qq = mla::<HW>(qq, wh, hq(k));
    }
    // P - 1 = w (p1 + w pp) and x Q = q0 + w (q1 + w qq), with P - 1 up to
    // 2^-14 and Q - q0 / x up to 2^-19 at x = 38: the first two coefficients
    // (exact, each much larger than what is added to it) and the products
    // are in double-double, leaving only terms of order w^2 to binary64.
    let lead = |c: f64, t: f64| {
        let mut lo = 0.0;
        let hi = fasttwosum(c, t, &mut lo);
        dd_mul::<HW>((hi, lo), (wh, wl))
    };
    let (tp, tq) = (wh * pp, wh * qq);
    let p = lead(hp(1), tp);
    let qw = lead(hq(1), tq);
    let mut xql = 0.0;
    let xqh = fasttwosum(hq(0), qw.0, &mut xql);
    let q = dd_mul::<HW>((xqh, xql + qw.1), (i, il));
    let tail_err = ((tp * wh).abs() + (tq * wh * i).abs()) * pow2(-49);
    // First omitted terms at x = 38 are below 2^-77.
    hankel_combine::<HW, IS_Y>(basis, p, q, 0.0, tail_err, pow2(-76))
}

/// Hankel asymptotic expansion of `J_n` / `Y_n` for `x >= 38` and `x > 16 n^2`
/// (or `x >= 2^302`), summing the series terms on the fly.
#[inline(always)]
fn hankel_general<const HW: bool, const IS_Y: bool>(n_abs: u32, x: f64) -> Approx {
    // chi = x - n pi/2 - pi/4.
    let shift = hankel_shift(n_abs);
    if x >= pow2(200) {
        // |Q| < 2^64 / 2^203 and |P - 1| below that squared.
        return HankelBasis::new::<HW>(x, shift).leading::<HW, IS_Y>();
    }
    if n_abs >= 1 << 25 {
        // 4 n^2 - 1 exceeds 2^53 starting at n = 47_453_133; leave these to the slow path.
        return Approx::FAIL;
    }
    let nf = f64::from(n_abs);
    let mu = 4.0 * nf * nf;
    let (i, il) = dd_recip::<HW>(1.0, x);
    // Term m is prod_{j <= m} (mu - (2j - 1)^2) / (8 j x); odd m go to Q,
    // even m to P, with signs + + - - + + ...
    let c1 = (mu - 1.0) * 0.125;
    let qh = c1 * i;
    let ql = mla::<HW>(c1, il, mul_err::<HW>(c1, i, qh));
    let mut term = qh;
    let (mut pt, mut qt, mut tail_abs) = (0.0, 0.0, 0.0);
    let mut trunc = f64::INFINITY;
    let mut m = 2u32;
    while m <= 64 {
        let odd = f64::from(2 * m - 1);
        let next = term * (((mu - odd * odd) * 0.125 / f64::from(m)) * i);
        if next.abs() >= term.abs() {
            // The asymptotic series starts to diverge: the error is below the last term.
            trunc = term.abs();
            break;
        }
        let signed = if (m >> 1) & 1 != 0 { -next } else { next };
        if m & 1 == 0 {
            pt += signed;
        } else {
            qt += signed;
        }
        tail_abs += next.abs();
        term = next;
        if next.abs() < pow2(-96) {
            trunc = pow2(-96);
            break;
        }
        m += 1;
    }
    // Each term carries the rounding of the ones before it (up to an ulp
    // apiece in the directed modes).
    hankel_combine::<HW, IS_Y>(
        &HankelBasis::new::<HW>(x, shift),
        (pt, 0.0),
        (qh, ql),
        qt,
        tail_abs * pow2(-48),
        trunc,
    )
}

/// `ln(x / 2) + gamma` and `ln(x)`, both in double-double.
#[inline(always)]
fn log_half_x_gamma<const HW: bool>(x: f64) -> ((f64, f64), (f64, f64)) {
    let lx = ln_dd_pow::<HW>(x);
    (dd_add(lx, GAMMA_MINUS_LN2_DD), lx)
}

/// `t = (x / 2)^2` in double-double (`x >= 2^-500`).
#[inline(always)]
fn quarter_square<const HW: bool>(x: f64) -> (f64, f64) {
    let hx = 0.5 * x;
    let th = hx * hx;
    (th, square_err_approx::<HW>(hx, th))
}

/// `Y_0(x)` for `0 < x < 2`: `(2/pi) [(ln(x/2) + gamma) J_0(x) - S_0(x^2/4)]`.
#[inline(always)]
fn y0_small<const HW: bool>(x: f64) -> Approx {
    y0_small_with::<HW>(x, log_half_x_gamma::<HW>(x))
}

/// `y0_small` given `(ln(x/2) + gamma, ln(x))`.
#[inline(always)]
fn y0_small_with<const HW: bool>(x: f64, logs: ((f64, f64), (f64, f64))) -> Approx {
    let (l, lx) = logs;
    if x < pow2(-40) {
        // J_0(x) = 1 and S_0 = -x^2/4 to within 2^-82 relative.
        let (hi, lo) = dd_mul::<HW>(TWO_OVER_PI_DD, l);
        let err = hi.abs() * pow2(-64) + lx.0.abs() * pow2(-64);
        return Approx { hi, lo, err };
    }
    let j = j_table::<HW>(&J0_TAB, x);
    let t = quarter_square::<HW>(x);
    // S_0(t) = t (s_1 + t (s_2 + ...)), entry k - 1 holding s_k; t < 1 and
    // |s_17| < 2^-94.
    let s = dd_poly_packed::<HW, 16, 6>(&Y0_S0, t);
    let sum = dd_mul::<HW>(s, t);
    let lj = dd_mul::<HW>(l, (j.hi, j.lo));
    let (hi, lo) = dd_mul::<HW>(TWO_OVER_PI_DD, dd_sub(lj, sum));
    // The logarithm is accurate to about 2^-67 relative to ln(x).
    let err = (lx.0.abs() + 0.125) * j.hi.abs() * pow2(-66)
        + (lj.0.abs() + sum.0.abs()) * pow2(-98)
        + l.0.abs() * j.err;
    Approx { hi, lo, err }
}

/// `Y_1(x)` for `2^-600 <= x < 2`:
/// `(2/pi) [(ln(x/2) + gamma) J_1(x) - 1/x - (x/4) T_1(x^2/4)]`.
#[inline(always)]
fn y1_small<const HW: bool>(x: f64) -> Approx {
    if x < pow2(-54) {
        // Y_1(x) = -2/(pi x) (1 + O(x^2 ln x)).
        let (hi, lo) = dd_mul::<HW>(TWO_OVER_PI_DD, dd_recip::<HW>(-1.0, x));
        return Approx {
            hi,
            lo,
            err: hi.abs() * pow2(-98),
        };
    }
    y1_small_with::<HW>(x, log_half_x_gamma::<HW>(x))
}

/// `y1_small` for `2^-54 <= x < 2` given `(ln(x/2) + gamma, ln(x))`.
#[inline(always)]
fn y1_small_with<const HW: bool>(x: f64, logs: ((f64, f64), (f64, f64))) -> Approx {
    let (l, lx) = logs;
    let j = j_table::<HW>(&J1_TAB, x);
    let inv = dd_recip::<HW>(1.0, x);
    let t = quarter_square::<HW>(x);
    // T_1(t) = sum_k c_k t^k with t < 1 and |c_17| < 2^-90.
    let s = dd_poly_packed::<HW, 17, 6>(&Y1_T1, t);
    let qx = dd_mul_f64::<HW>(s, 0.25 * x);
    let lj = dd_mul::<HW>(l, (j.hi, j.lo));
    let total = dd_sub(dd_sub(lj, inv), qx);
    let (hi, lo) = dd_mul::<HW>(TWO_OVER_PI_DD, total);
    let err = (lx.0.abs() + 0.125) * j.hi.abs() * pow2(-66)
        + (lj.0.abs() + inv.0 + qx.0.abs()) * pow2(-98)
        + l.0.abs() * j.err;
    Approx { hi, lo, err }
}

/// `J_0(x)` for `2^-28 <= x < inf`.
#[inline(always)]
fn j0_approx<const HW: bool>(x: f64) -> Approx {
    if x < 38.0 {
        j_table::<HW>(&J0_TAB, x)
    } else {
        hankel01::<HW, false, false>(x)
    }
}

/// `J_1(x)` for `2^-28 <= x < inf`.
#[inline(always)]
fn j1_approx<const HW: bool>(x: f64) -> Approx {
    if x < 38.0 {
        j_table::<HW>(&J1_TAB, x)
    } else {
        hankel01::<HW, true, false>(x)
    }
}

/// `Y_0(x)` for `0 < x < inf` (normal or subnormal).
#[inline(always)]
fn y0_approx<const HW: bool>(x: f64) -> Approx {
    if x < 2.0 {
        y0_small::<HW>(x)
    } else if x < 38.0 {
        y_table::<HW>(&Y0_TAB, x)
    } else {
        hankel01::<HW, false, true>(x)
    }
}

/// `Y_1(x)` for `2^-600 <= x < inf`.
#[inline(always)]
fn y1_approx<const HW: bool>(x: f64) -> Approx {
    if x < 2.0 {
        y1_small::<HW>(x)
    } else if x < 38.0 {
        y_table::<HW>(&Y1_TAB, x)
    } else {
        hankel01::<HW, true, true>(x)
    }
}

// ---- Public entry points: j0, y0, j1, y1 ----

#[cold]
#[inline(never)]
fn j0_special(x: f64, ax: u64) -> f64 {
    if ax >= EXP_MASK {
        if ax == EXP_MASK {
            return 0.0;
        }
        return quiet_nan(x);
    }
    if ax == 0 {
        return 1.0;
    }
    // 0 < |x| < 2^-28: J_0(x) = 1 - x^2/4 + ..., strictly below 1.0.
    round_tiny(1.0, -1.0)
}

#[inline(always)]
fn j0_impl<const HW: bool>(x: f64) -> f64 {
    let ax = x.to_bits() & !SIGN_BIT;
    if !(J01_TINY_LIMIT..EXP_MASK).contains(&ax) {
        return j0_special(x, ax);
    }
    let ax_f = f64::from_bits(ax);
    if let Some(r) = ziv_round(j0_approx::<HW>(ax_f)) {
        return r;
    }
    j0_slow::<HW>(ax_f)
}

#[inline(always)]
fn j0_slow_body<const HW: bool>(x: f64) -> f64 {
    let (hi, lo) = j0_td::<HW>(x);
    hi + lo
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn j0_fma(x: f64) -> f64 {
    j0_impl::<true>(x)
}

/// Bessel function of the first kind of order 0.
#[inline(never)]
pub fn j0(x: f64) -> f64 {
    dispatch_fma!(j0_impl, j0_fma, x)
}

/// Out-of-range `x` (`<= 0`, `+inf`, or `NaN`) for `y0`, `y1`, and `yn`.
#[cold]
#[inline(never)]
fn y_special(x: f64, bits: u64, pos_pole: bool) -> f64 {
    let ax = bits & !SIGN_BIT;
    if ax == 0 {
        return div_by_zero(if pos_pole { 1.0 } else { -1.0 });
    }
    if ax > EXP_MASK {
        return quiet_nan(x);
    }
    if bits == EXP_MASK {
        return 0.0;
    }
    domain_nan(x)
}

#[inline(always)]
fn y0_impl<const HW: bool>(x: f64) -> f64 {
    let bits = x.to_bits();
    if !(1..EXP_MASK).contains(&bits) {
        return y_special(x, bits, false);
    }
    if let Some(r) = ziv_round(y0_approx::<HW>(x)) {
        return r;
    }
    y0_slow::<HW>(x)
}

#[inline(always)]
fn y0_slow_body<const HW: bool>(x: f64) -> f64 {
    if x < pow2(-54) {
        // J_0(x) = 1 and the series vanish to 2^-108 relative.
        let lhg = td_add(ln_td::<HW>(x), GAMMA_MINUS_LN2_TD);
        let r = td_mul::<HW>(TWO_OVER_PI_TD, lhg);
        return r.0 + (r.1 + r.2);
    }
    let (hi, lo) = y0_td::<HW>(x);
    hi + lo
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn y0_fma(x: f64) -> f64 {
    y0_impl::<true>(x)
}

/// Bessel function of the second kind of order 0.
#[inline(never)]
pub fn y0(x: f64) -> f64 {
    dispatch_fma!(y0_impl, y0_fma, x)
}

#[cold]
#[inline(never)]
fn j1_special(x: f64, bits: u64, ax: u64) -> f64 {
    if ax >= EXP_MASK {
        if ax == EXP_MASK {
            // glibc returns 1/x: -0.0 at -inf.
            return if bits >> 63 != 0 { -0.0 } else { 0.0 };
        }
        return quiet_nan(x);
    }
    if ax == 0 {
        return x;
    }
    // 0 < |x| < 2^-28: J_1(x) = x/2 * (1 - x^2/8 + ...), magnitude strictly below |x|/2.
    if ax < 2 * f64::MIN_POSITIVE.to_bits() && ax & 1 != 0 {
        // x/2 is not representable: the result lies just inside the
        // midpoint of two subnormals, so it rounds to the inner one
        // unless the mode rounds away from zero (one rounding, not a
        // rounded half rounded again).
        let neg = bits >> 63 != 0;
        let away = super::arch::rounding_mode().rounds_away(neg);
        let out = (ax >> 1) + u64::from(away);
        // On x86 (tininess after rounding), rounding up to MIN_POSITIVE is
        // normal and raises INEXACT without UNDERFLOW.
        if !cfg!(any(target_arch = "x86", target_arch = "x86_64"))
            || out < f64::MIN_POSITIVE.to_bits()
        {
            super::utils::raise_underflow();
        } else {
            super::utils::raise_inexact();
        }
        return f64::from_bits((bits & SIGN_BIT) | out);
    }
    let half = 0.5 * x;
    round_tiny(half, -half)
}

#[inline(always)]
fn j1_impl<const HW: bool>(x: f64) -> f64 {
    let bits = x.to_bits();
    let ax = bits & !SIGN_BIT;
    if !(J01_TINY_LIMIT..EXP_MASK).contains(&ax) {
        return j1_special(x, bits, ax);
    }
    let neg = bits >> 63 != 0;
    let ax_f = f64::from_bits(ax);
    if let Some(r) = ziv_round(j1_approx::<HW>(ax_f).neg_if(neg)) {
        return r;
    }
    j1_slow::<HW>(ax_f, neg)
}

#[inline(always)]
fn j1_slow_body<const HW: bool>(ax: f64, neg: bool) -> f64 {
    let (hi, lo) = apply_dd_sign(j1_td::<HW>(ax), neg);
    hi + lo
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn j1_fma(x: f64) -> f64 {
    j1_impl::<true>(x)
}

/// Bessel function of the first kind of order 1.
#[inline(never)]
pub fn j1(x: f64) -> f64 {
    dispatch_fma!(j1_impl, j1_fma, x)
}

#[inline(always)]
fn y1_special_body<const HW: bool>(x: f64, bits: u64, negate: bool) -> f64 {
    if !(1..EXP_MASK).contains(&bits) {
        return y_special(x, bits, negate);
    }
    // 0 < x < 2^-54: Y_1(x) = -2/(pi*x) * (1 + O(x^2 ln x)).
    // Scale x by 2^100 so the quotient never overflows before the final step.
    let xs = x * pow2(100);
    let num = apply_dd_sign(TWO_OVER_PI_DD, !negate);
    let q = dd_div::<HW>(num, (xs, 0.0));
    let hi_s = q.0 * pow2(100);
    if !hi_s.is_finite() {
        return super::overflow(!negate);
    }
    hi_s + q.1 * pow2(100)
}

#[inline(always)]
fn y1_signed_impl<const HW: bool>(x: f64, negate: bool) -> f64 {
    let bits = x.to_bits();
    if !(Y1_TINY_LIMIT..EXP_MASK).contains(&bits) {
        return y1_special::<HW>(x, bits, negate);
    }
    if let Some(r) = ziv_round(y1_approx::<HW>(x).neg_if(negate)) {
        return r;
    }
    y1_slow::<HW>(x, negate)
}

#[inline(always)]
fn y1_slow_body<const HW: bool>(x: f64, negate: bool) -> f64 {
    let (hi, lo) = apply_dd_sign(y1_td::<HW>(x), negate);
    hi + lo
}

#[inline(always)]
fn y1_impl<const HW: bool>(x: f64) -> f64 {
    y1_signed_impl::<HW>(x, false)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn y1_fma(x: f64) -> f64 {
    y1_impl::<true>(x)
}

/// Bessel function of the second kind of order 1.
#[inline(never)]
pub fn y1(x: f64) -> f64 {
    dispatch_fma!(y1_impl, y1_fma, x)
}

// ---- Arbitrary integer order: jn(n, x) and yn(n, x) ----

/// Debye exponent `n * (sqrt(1 - r^2) - ln((1 + sqrt(1 - r^2)) / r))` for `r = x / n < 1`.
/// Strictly negative; `|J_n(x)| <= exp(debye_exp)` and `|Y_n(x)| ~ exp(-debye_exp)`.
#[inline(always)]
fn debye_exponent(nf: f64, x: f64) -> f64 {
    let r = x / nf;
    let s = sqrt((1.0 - r) * (1.0 + r));
    // ln((1 + s) / r) = ln((1 + s) n) - ln(x) without forming (1 + s) / r,
    // which overflows (raising OVERFLOW) for subnormal x; (1 + s) n <= 2^32.
    nf * (s - (ln((1.0 + s) * nf) - ln(x)))
}

#[inline(always)]
fn apply_dd_sign(v: (f64, f64), neg: bool) -> (f64, f64) {
    if neg { (-v.0, -v.1) } else { v }
}

/// Rescaling of a three-term recurrence whose current value `b` passed 2^256:
/// multiply everything by 2^-e with 2^e <= |b| < 2^(e+1). Callers keep
/// |b| < 2^256 * 2^632 (|2k/x| < 2^632 for x >= 2^-600), so 257 <= e <= 888;
/// parts below 2^(e-960) (at most 2^-960 relative) are flushed to zero rather
/// than underflowing.
struct Rescale {
    e: i32,
    s: f64,
    floor: f64,
}

impl Rescale {
    #[inline(always)]
    fn new(b: f64) -> Self {
        let e = ((b.to_bits() >> 52) & 0x7ff) as i32 - 1023;
        Rescale {
            e,
            s: pow2(-e),
            floor: pow2(e - 960),
        }
    }

    /// Select before multiplying, so no underflowing product is formed even
    /// if the compiler evaluates both arms.
    #[inline(always)]
    fn apply(&self, v: f64) -> f64 {
        (if v.abs() < self.floor { 0.0 } else { v }) * self.s
    }
}

/// Runs `C_{k+1} = (2k/x) C_k - C_{k-1}` from `(C_0, C_1)` to `C_n` (`n >= 2`,
/// `x >= 2^-600`) in double-double, keeping `|C_k|` below 2^256 by rescaling (the
/// returned exponent `scale` means the true value is `result * 2^scale`).
///
/// Error bound: an error `e_0` in `C_0` reaches `C_n` multiplied by `A_n`,
/// the solution of the same recurrence from `(1, 0)` (and `e_1` by `B_n`,
/// from `(0, 1)`); both are run alongside in `f64`. Rounding errors of about
/// 2^-104 per step are bounded the same way.
#[inline(always)]
fn recur_up<const HW: bool, const TRACK_ERR: bool>(
    c0: Approx,
    c1: Approx,
    n: u32,
    x: f64,
) -> (Approx, i32) {
    let inv_x = dd_recip::<HW>(2.0, x);
    let mut a = (c0.hi, c0.lo);
    let mut b = (c1.hi, c1.lo);
    let (mut pa, mut pb) = (1.0f64, 0.0f64);
    let (mut qa, mut qb) = (0.0f64, 1.0f64);
    let mut big = c0.hi.abs().max(c1.hi.abs());
    let mut scale = 0i32;
    for k in 1..n {
        if b.0.abs() > pow2(256) {
            let r = Rescale::new(b.0);
            a = (r.apply(a.0), r.apply(a.1));
            b = (r.apply(b.0), r.apply(b.1));
            if TRACK_ERR {
                pa = r.apply(pa);
                pb = r.apply(pb);
                qa = r.apply(qa);
                qb = r.apply(qb);
                big = r.apply(big);
            }
            scale += r.e;
        }
        let f = dd_mul_f64::<HW>(inv_x, f64::from(k));
        let next = dd_sub(dd_mul::<HW>(b, f), a);
        if TRACK_ERR {
            let np = mla::<HW>(pb, f.0, -pa);
            pa = pb;
            pb = np;
            let nq = mla::<HW>(qb, f.0, -qa);
            qa = qb;
            qb = nq;
            big = big.max(next.0.abs());
        }
        a = b;
        b = next;
    }
    let err = if TRACK_ERR {
        // Rounding errors (about 2^-104 relative per step) injected at step k are
        // amplified like the initial errors; for the growing solution (Y_n) they
        // stay relative to |C_n| <= big, and while oscillating (J_n, n <= x) the
        // amplification |A_n| + |B_n| is O(1). Capping it keeps the bound finite
        // for Y_n, where the cap is never reached relative to big.
        // Clamped below so that the products cannot underflow.
        let (pb, qb) = (pb.abs().max(pow2(-500)), qb.abs().max(pow2(-500)));
        let growth = (pb + qb).min(pow2(20));
        c0.err * pb + c1.err * qb + f64::from(n) * pow2(-96) * big * (1.0 + growth)
    } else {
        0.0
    };
    (
        Approx {
            hi: b.0,
            lo: b.1,
            err,
        },
        scale,
    )
}

/// Rounds `a * 2^scale` (`scale >= 0`) in the active mode, handling overflow;
/// `None` if Ziv's test fails. After a rescale `|a| >= 1`, so the result
/// is far above the subnormal range and scaling it by `2^scale` is exact.
#[inline(always)]
fn finish_scaled(a: Approx, scale: i32) -> Option<f64> {
    if scale == 0 {
        return ziv_round(a);
    }
    // |result| >= 2^(scale - 300): overflow once that passes 2^1024.
    if scale >= 1324 {
        return Some(super::overflow(a.hi < 0.0));
    }
    // scalbn returns the overflow result (in the active mode) past the range.
    Some(scalbn(ziv_round(a)?, scale))
}

/// Orders from which the forward recurrences skip the fast seeds (see
/// `jn_impl`).
const FAST_RECURRENCE_LIMIT: u32 = 1 << 20;

#[inline(always)]
fn jn_impl<const HW: bool>(n: i32, x: f64) -> f64 {
    let bits = x.to_bits();
    let ax = bits & !SIGN_BIT;
    if ax > EXP_MASK {
        return quiet_nan(x);
    }
    if n == 0 {
        return j0_impl::<HW>(x);
    }
    let n_abs = n.unsigned_abs();
    let neg_x = bits >> 63 != 0;
    let sign_out = ((n < 0) ^ neg_x) && (n_abs & 1 != 0);
    if n_abs == 1 {
        let arg = if sign_out {
            -f64::from_bits(ax)
        } else {
            f64::from_bits(ax)
        };
        return j1_impl::<HW>(arg);
    }
    if ax == EXP_MASK || ax == 0 {
        // glibc: (-1)^n-signed zero (J(-n, x) = J(n, -x)).
        return if sign_out { -0.0 } else { 0.0 };
    }

    let ax_f = f64::from_bits(ax);
    let nf = f64::from(n_abs);

    // O(1) Debye early-underflow check for n > x: J_n(x) < exp(debye_exponent(n, x)),
    // so < -760 guarantees strict subnormal underflow (< 2^-1096). It is not
    // needed for n <= 64 and x >= 2^-11, where J_n(x) >= 0.75 (x/2)^n / n!
    // > 2^-1000. Past this check x > 2^-600, so 2n/x stays finite below.
    if (n_abs > 64 || ax_f < pow2(-11)) && ax_f < nf && debye_exponent(nf, ax_f) < -760.0 {
        return super::underflow(sign_out);
    }

    // Asymptotic O(1) path when x >= 38 and x >> n^2 (Hankel converges rapidly),
    // or x >= 2^302 (leading term exact to >106 bits for all i32 orders).
    if ax >= 0x52d0_0000_0000_0000 || (ax_f >= 38.0 && ax_f > 16.0 * nf * nf) {
        if let Some(r) = ziv_round(hankel_general::<HW, false>(n_abs, ax_f).neg_if(sign_out)) {
            return r;
        }
        return asymp_slow::<HW>(n_abs, ax_f, sign_out, false);
    }

    if nf <= ax_f {
        // Forward recurrence (stable while k < x). Its error bound grows
        // with n and rarely passes the rounding test for a huge order, so
        // those go straight to the accurate seeds instead of recurring twice.
        if n_abs < FAST_RECURRENCE_LIMIT {
            let (j0s, j1s) = if ax_f < 38.0 {
                (j0_approx::<HW>(ax_f), j1_approx::<HW>(ax_f))
            } else {
                hankel01_pair::<HW, false>(ax_f)
            };
            let (a, _) = recur_up::<HW, true>(j0s, j1s, n_abs, ax_f);
            if let Some(r) = ziv_round(a.neg_if(sign_out)) {
                return r;
            }
        }
        return jn_forward_slow::<HW>(n_abs, ax_f, sign_out);
    }
    if n_abs <= 22 && ax_f <= 2.0 && ax_f >= pow2(-11) {
        if let Some(r) = ziv_round(jn_series_small::<HW>(n_abs, ax_f).neg_if(sign_out)) {
            return r;
        }
    }
    jn_miller::<HW>(n_abs, ax_f, sign_out)
}

/// `x - n pi/2 - pi/4` as steps of `pi / 64` to add to `x` (mod 128).
#[inline(always)]
const fn hankel_shift(n_abs: u32) -> usize {
    (112 - 32 * (n_abs & 3)) as usize
}

#[inline(always)]
fn asymp_slow_body<const HW: bool>(n_abs: u32, x: f64, sign_out: bool, is_y: bool) -> f64 {
    let two_n = 2.0 * f64::from(n_abs);
    let r = asymp_td::<HW>(two_n, hankel_shift(n_abs), x, is_y);
    let (hi, lo) = apply_dd_sign((r.0, r.1 + r.2), sign_out);
    hi + lo
}

#[inline(always)]
fn jn_forward_slow_body<const HW: bool>(n_abs: u32, x: f64, sign_out: bool) -> f64 {
    let (a, _) = recur_up::<HW, false>(
        Approx::exact(j0_td::<HW>(x)),
        Approx::exact(j1_td::<HW>(x)),
        n_abs,
        x,
    );
    let a = a.neg_if(sign_out);
    a.hi + a.lo
}

/// `J_n(x)` for `2^-11 <= x <= 2` and `2 <= n <= 22` from the power series
/// `(x/2)^n sum_k c_k t^k`, `t = x^2/4 <= 1`, with the MPFR coefficients
/// `c_k = (-1)^k / (n! k! (n+1)...(n+k))`: the terms shrink by at least 3
/// each and alternate without cancelling (the sum is at least 2/3 c_0), the
/// first four in double-double, and the omitted terms are below 2^-80.
#[inline(always)]
fn jn_series_small<const HW: bool>(n_abs: u32, x: f64) -> Approx {
    let row = &JN_SERIES[(n_abs - 2) as usize];
    let t = quarter_square::<HW>(x);
    let s = dd_poly_packed::<HW, 15, 4>(row, t);
    // Multiply by (x/2)^n = (x/2)^(n&1) * ((x/2)^2)^(n/2), reusing t = (x/2)^2 (n >= 2).
    let mut p = if n_abs & 1 != 0 {
        dd_mul_f64::<HW>(s, 0.5 * x)
    } else {
        s
    };
    let mut base = t;
    let mut e = n_abs >> 1;
    loop {
        if e & 1 != 0 {
            p = dd_mul::<HW>(p, base);
        }
        e >>= 1;
        if e == 0 {
            break;
        }
        base = dd_mul::<HW>(base, base);
    }
    let (hi, lo) = p;
    // f64 tail (|c_4 t^4| <= 2^-13 c_0) plus about 2^-100 per operation.
    Approx {
        hi,
        lo,
        err: hi.abs() * pow2(-64),
    }
}

/// Extra steps `k` above `n_abs` so `q_k >= q_target` (giving relative `Y`
/// contamination `< 1 / q_target^2`). When `w = 2 n / x >= w_cap`, one step
/// already suffices and avoids overflowing `w * z`.
#[inline(always)]
fn miller_extra_steps(n_abs: u32, x: f64, w_cap: f64, q_target: f64) -> u32 {
    let w = 2.0 * f64::from(n_abs) / x;
    let h = 2.0 / x;
    let mut k = 1u32;
    if w < w_cap {
        let mut z = w + h;
        let mut q0 = w;
        let mut q1 = w * z - 1.0;
        while q1 < q_target {
            k += 1;
            z += h;
            let tmp = z * q1 - q0;
            q0 = q1;
            q1 = tmp;
        }
    }
    k
}

/// `J_n(x)` for `0 < x < n` by Miller's backward recurrence: from
/// `(C_{M+1}, C_M) = (0, 1)` the recurrence picks out the minimal solution
/// `J`, with relative contamination by `Y` of about `(J_M Y_n) / (Y_M J_n)`,
/// below `1 / q_k^2 < 2^-130` for `M = n + k` once `q_k` (which grows like
/// `Y_{n+k} / Y_n`) exceeds 10^20. The values are normalized by the larger of
/// `J_0(x)`, `J_1(x)`. The caller has excluded underflowing results with the
/// Debye bound, so `x > 2^-600`.
#[inline(always)]
fn jn_miller_body<const HW: bool>(n_abs: u32, x: f64, sign_out: bool) -> f64 {
    let k = miller_extra_steps(n_abs, x, 1.0e10, 1.0e20);
    // For a tiny x, starting three orders up puts the truncation (x^6) far
    // below the x^2 terms that decide the rounding (see `tiny_final`).
    let tiny = x < pow2(-28);
    let m = n_abs + if tiny { k.max(3) } else { k };

    let inv_x = dd_recip::<HW>(2.0, x);
    let mut a: (f64, f64) = (0.0, 0.0);
    let mut b: (f64, f64) = (1.0, 0.0);
    // Computed C_i = true C_i * 2^-scale (scale at the time of computation).
    let mut scale = 0i32;
    let (mut cn, mut cn_scale) = ((0.0, 0.0), 0i32);
    for i in (1..=m).rev() {
        if b.0.abs() > pow2(256) {
            let r = Rescale::new(b.0);
            a = (r.apply(a.0), r.apply(a.1));
            b = (r.apply(b.0), r.apply(b.1));
            scale += r.e;
        }
        // C_{i-1} = (2i/x) C_i - C_{i+1}.
        let f = dd_mul_f64::<HW>(inv_x, f64::from(i));
        let next = dd_sub(dd_mul::<HW>(b, f), a);
        a = b;
        b = next;
        if i - 1 == n_abs {
            (cn, cn_scale) = (b, scale);
        }
    }
    // b ~ J_0 and a ~ J_1 (with the same scale): J_n = J_0 cn / b * 2^-shift.
    let shift = scale - cn_scale;
    let (seed, den, use_j0) = if tiny {
        // J_0 = 1 - x^2/4 to within x^4/64 < 2^-118 (J_0, the larger, is
        // always the seed used for tiny x).
        let hx = 0.5 * x;
        let z0 = Approx {
            hi: 1.0,
            lo: if x > pow2(-500) { -(hx * hx) } else { 0.0 },
            err: pow2(-100),
        };
        (z0, b, true)
    } else {
        // J_1 is only needed when J_0 is small (then they cannot both be).
        let z0 = j0_approx::<HW>(x);
        if z0.hi.abs() >= 0.25 {
            (z0, b, true)
        } else {
            let w0 = j1_approx::<HW>(x);
            if z0.hi.abs() >= w0.hi.abs() {
                (z0, b, true)
            } else {
                (w0, a, false)
            }
        }
    };
    let ratio = dd_div::<HW>(dd_mul::<HW>(cn, (seed.hi, seed.lo)), den);
    let (hi, lo) = apply_dd_sign(ratio, sign_out);
    // The rounded value for a tiny x, when the noise of `hi + lo` (about
    // 2^-90) leaves the rounding open. J_n(x) = L (1 - x^2 / (4n + 4) + ...)
    // with L = (x/2)^n / n! lies just inside L, by less than 2^-58. Where L
    // is a binary64 value (x^2/8, say) the result rounds from just inside
    // that value, however small x^2 is (without double-rounding subnormals).
    // Elsewhere L is at least 2^-53n from every binary64 value, and the
    // triple-double series settles the side.
    let tiny_final = || match jn_lead_if_binary64(n_abs, x) {
        Some((sig, e_final)) => round_lead_inward(sig, e_final, sign_out),
        None => jn_tiny_td::<HW>(n_abs, x, sign_out),
    };
    // Normal results scale exactly; Ziv's test then applies.
    if shift == 0 || (shift < 900 && hi.abs() >= pow2(shift - 900)) {
        let rel = seed.err / seed.hi.abs() + f64::from(m) * pow2(-96);
        let approx = Approx {
            hi,
            lo,
            err: hi.abs() * rel,
        };
        let r = match ziv_round(approx) {
            Some(r) => r,
            None if tiny => return tiny_final(),
            None => return jn_miller_td::<HW>(n_abs, x, sign_out, use_j0),
        };
        return if shift == 0 { r } else { scalbn(r, -shift) };
    }
    // Deep underflow: single rounding into the subnormal grid.
    if tiny {
        return tiny_final();
    }
    scalbn(hi + lo, -shift.min(2000))
}

/// Triple-double Miller recurrence (~158 bits in all four rounding modes,
/// including under `soft-fma`) used when `jn_miller`'s double-double Ziv test
/// cannot resolve a rounding boundary (e.g. `J_3(-2^-25)`, ~2^-109 from a
/// binary64 value).
#[inline(always)]
fn jn_miller_td_body<const HW: bool>(n_abs: u32, x: f64, sign_out: bool, use_j0: bool) -> f64 {
    // Target 1 / q_k^2 < 10^-52 (~2^-172) to match triple-double precision.
    let m = n_abs + miller_extra_steps(n_abs, x, 1.0e13, 1.0e26);
    let inv_x = td_div_f64::<HW>((2.0, 0.0, 0.0), x);
    let mut a: Td = (0.0, 0.0, 0.0);
    let mut b: Td = (1.0, 0.0, 0.0);
    let mut scale = 0i32;
    let (mut cn, mut cn_scale): (Td, i32) = ((0.0, 0.0, 0.0), 0);
    for i in (1..=m).rev() {
        if b.0.abs() > pow2(256) {
            let r = Rescale::new(b.0);
            a = (r.apply(a.0), r.apply(a.1), r.apply(a.2));
            b = (r.apply(b.0), r.apply(b.1), r.apply(b.2));
            scale += r.e;
        }
        let f = td_mul_f64::<HW>(inv_x, f64::from(i));
        let next = td_sub(td_mul::<HW>(b, f), a);
        a = b;
        b = next;
        if i - 1 == n_abs {
            (cn, cn_scale) = (b, scale);
        }
    }
    let shift = scale - cn_scale;
    let seed = if use_j0 {
        j0_td_3::<HW>(x)
    } else {
        j1_td_3::<HW>(x)
    };
    let den = if use_j0 { b } else { a };
    let ratio = td_div::<HW>(td_mul::<HW>(cn, seed), den);
    let (hi, lo) = apply_dd_sign((ratio.0, ratio.1 + ratio.2), sign_out);
    let r = hi + lo;
    if shift == 0 {
        r
    } else {
        scalbn(r, -shift.min(2000))
    }
}

/// Round a value strictly inside `±(sig * 2^-52) * 2^e_final` (with
/// `2^52 <= sig < 2^53`, `e_final < 0`, by `< 2^-58` relative) in the active
/// rounding mode, with exact subnormal rounding (no double rounding at
/// subnormal midpoints) and target-exact tininess flags.
#[cold]
#[inline(never)]
fn round_lead_inward(sig: u64, e_final: i32, sign_out: bool) -> f64 {
    if e_final >= -1022 {
        let bits = (u64::from(sign_out) << 63)
            | (((1023 + e_final) as u64) << 52)
            | (sig & ((1u64 << 52) - 1));
        let exact = f64::from_bits(bits);
        return round_tiny(exact, -exact);
    }
    let d = -1022 - e_final;
    if d >= 54 {
        return super::underflow(sign_out);
    }
    // |L| = sig * 2^(-1074 - d) with 1 <= d <= 53; |J_n(x)| is strictly just below |L|.
    let q = sig >> d;
    let rem = sig & ((1u64 << d) - 1);
    let half = 1u64 << (d - 1);
    let mode = super::arch::rounding_mode();
    let out = if rem == 0 {
        if mode.rounds_inward(sign_out) {
            q - 1
        } else {
            q
        }
    } else {
        let up =
            mode.rounds_away(sign_out) || (mode == super::arch::Rounding::Nearest && rem > half);
        q + u64::from(up)
    };
    if !cfg!(any(target_arch = "x86", target_arch = "x86_64")) || out < f64::MIN_POSITIVE.to_bits()
    {
        super::utils::raise_underflow();
    } else {
        super::utils::raise_inexact();
    }
    f64::from_bits((u64::from(sign_out) << 63) | out)
}

/// Normalized `(sig, e_final)` with `2^52 <= sig < 2^53` and
/// `(x/2)^n / n! = (sig * 2^-52) * 2^e_final`, if `(x/2)^n / n!` is a binary64
/// value up to its exponent, for a normal `x > 0` and `n >= 2`: with
/// `x = m 2^e`, `m` odd, the odd part of `n!` must divide `m^n` and leave at
/// most 53 bits. That takes every odd prime up to `n` in `m`, and from `n = 10`
/// on `105^n` already exceeds `2^53` times the odd part of `n!`.
#[cold]
#[inline(never)]
fn jn_lead_if_binary64(n: u32, x: f64) -> Option<(u64, i32)> {
    if n >= 10 {
        return None;
    }
    let bits = x.to_bits();
    let sig = (bits & ((1u64 << 52) - 1)) | (1u64 << 52);
    let low_zeros = sig.trailing_zeros();
    let m = u128::from(sig >> low_zeros);
    // x / 2 = m 2^e.
    let e = (bits >> 52) as i32 - 1076 + low_zeros as i32;
    let (mut power, mut factorial) = (1u128, 1u128);
    for k in 1..=u128::from(n) {
        power = power.checked_mul(m)?;
        factorial *= k;
    }
    let twos = factorial.trailing_zeros();
    let odd = factorial >> twos;
    let quotient = power / odd;
    if power % odd != 0 || quotient >= 1 << 53 {
        return None;
    }
    let q64 = quotient as u64;
    let shift_up = q64.leading_zeros() - 11;
    let sig_norm = q64 << shift_up;
    let e_final = e * n as i32 - twos as i32 + (52 - shift_up as i32);
    Some((sig_norm, e_final))
}

/// `J_n(x)` (negated if `negate`) for `2^-600 < x < 2^-28` and `n >= 2`,
/// rounded in the active mode from the series
/// `(x/2)^n / n! (1 - q/(n+1) + q^2/(2 (n+1)(n+2)))`, `q = x^2/4`, in
/// triple-double (the next term is below 2^-170). The power is formed on
/// the significand of `x/2`, so nothing underflows.
#[inline]
fn jn_tiny_td<const HW: bool>(n: u32, x: f64, negate: bool) -> f64 {
    let hx = 0.5 * x;
    let (sig, e) = frexp(hx);
    let mut lead: Td = (1.0, 0.0, 0.0);
    for k in 1..=n {
        lead = td_div_f64::<HW>(td_mul_f64::<HW>(lead, sig), f64::from(k));
    }
    // Below 2^-150 the correction is far under the triple-double's own
    // rounding (and x^2 on its way to underflowing).
    let series = if x > pow2(-150) {
        let q_td = neg_quarter_square_td::<HW>(hx);
        let n1 = f64::from(n + 1);
        let first = td_div_f64::<HW>(q_td, n1);
        let second = q_td.0 * q_td.0 / (2.0 * n1 * (n1 + 1.0));
        td_add((1.0, 0.0, 0.0), td_add(first, (second, 0.0, 0.0)))
    } else {
        (1.0, 0.0, 0.0)
    };
    let v = td_mul::<HW>(lead, series);
    let v = if negate { td_neg(v) } else { v };
    scalbn(v.0 + (v.1 + v.2), e.saturating_mul(n as i32))
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn jn_fma(n: i32, x: f64) -> f64 {
    jn_impl::<true>(n, x)
}

/// Bessel function of the first kind of integer order `n`.
#[inline(never)]
pub fn jn(n: i32, x: f64) -> f64 {
    dispatch_fma!(jn_impl, jn_fma, n, x)
}

#[inline(always)]
fn yn_impl<const HW: bool>(n: i32, x: f64) -> f64 {
    let bits = x.to_bits();
    if !(1..EXP_MASK).contains(&bits) {
        let pos_pole = n < 0 && (n.unsigned_abs() & 1 != 0);
        return y_special(x, bits, pos_pole);
    }
    if n == 0 {
        return y0_impl::<HW>(x);
    }
    let n_abs = n.unsigned_abs();
    let sign_out = n < 0 && (n_abs & 1 != 0);
    if n_abs == 1 {
        return y1_signed_impl::<HW>(x, sign_out);
    }

    let nf = f64::from(n_abs);

    // Y_n(x) ~ -(n-1)!/pi (2/x)^n for small x: |Y_n(x)| > 2^1200 / pi for
    // n >= 2 and x < 2^-600.
    if x < pow2(-600) {
        return super::overflow(!sign_out);
    }

    // O(1) Debye early-overflow check for large n > x:
    // |Y_n(x)| ~ exp(-debye_exponent(n, x)), so < -730 guarantees strict overflow (> 2^1053).
    if n_abs > 64 && x < nf && debye_exponent(nf, x) < -730.0 {
        return super::overflow(!sign_out);
    }

    // Asymptotic O(1) path when x >= 2^302 or (x >= 38 and x > 16*n^2).
    if bits >= 0x52d0_0000_0000_0000 || (x >= 38.0 && x > 16.0 * nf * nf) {
        if let Some(r) = ziv_round(hankel_general::<HW, true>(n_abs, x).neg_if(sign_out)) {
            return r;
        }
        return asymp_slow::<HW>(n_abs, x, sign_out, true);
    }

    // Forward recurrence (numerically stable for Y_n).
    if n_abs < FAST_RECURRENCE_LIMIT {
        let (y0s, y1s) = if x < 2.0 && x >= pow2(-54) {
            // Share the logarithm between both seeds.
            let logs = log_half_x_gamma::<HW>(x);
            (y0_small_with::<HW>(x, logs), y1_small_with::<HW>(x, logs))
        } else if x < 38.0 {
            (y0_approx::<HW>(x), y1_approx::<HW>(x))
        } else {
            hankel01_pair::<HW, true>(x)
        };
        let (a, scale) = recur_up::<HW, true>(y0s, y1s, n_abs, x);
        if let Some(r) = finish_scaled(a.neg_if(sign_out), scale) {
            return r;
        }
    }
    yn_forward_slow::<HW>(n_abs, x, sign_out)
}

#[inline(always)]
fn yn_forward_slow_body<const HW: bool>(n_abs: u32, x: f64, sign_out: bool) -> f64 {
    // Below 2^-54 the fast seeds are already accurate to 2^-98.
    let (y0s, y1s) = if x < pow2(-54) {
        (y0_approx::<HW>(x), y1_approx::<HW>(x))
    } else {
        (Approx::exact(y0_td::<HW>(x)), Approx::exact(y1_td::<HW>(x)))
    };
    let (a, scale) = recur_up::<HW, false>(y0s, y1s, n_abs, x);
    let a = a.neg_if(sign_out);
    let r = a.hi + a.lo;
    if scale == 0 { r } else { scalbn(r, scale) }
}

fma_out_of_line! {
    #[cold]
    fn j0_slow(x: f64) -> f64 = j0_slow_body;
    #[cold]
    fn y0_slow(x: f64) -> f64 = y0_slow_body;
    #[cold]
    fn j1_slow(ax: f64, neg: bool) -> f64 = j1_slow_body;
    #[cold]
    fn y1_special(x: f64, bits: u64, negate: bool) -> f64 = y1_special_body;
    #[cold]
    fn y1_slow(x: f64, negate: bool) -> f64 = y1_slow_body;
    #[cold]
    fn asymp_slow(n_abs: u32, x: f64, sign_out: bool, is_y: bool) -> f64 = asymp_slow_body;
    #[cold]
    fn jn_forward_slow(n_abs: u32, x: f64, sign_out: bool) -> f64 = jn_forward_slow_body;
    #[cold]
    fn yn_forward_slow(n_abs: u32, x: f64, sign_out: bool) -> f64 = yn_forward_slow_body;
    fn jn_miller(n_abs: u32, x: f64, sign_out: bool) -> f64 = jn_miller_body;
    #[cold]
    fn jn_miller_td(n_abs: u32, x: f64, sign_out: bool, use_j0: bool) -> f64 = jn_miller_td_body;
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn yn_fma(n: i32, x: f64) -> f64 {
    yn_impl::<true>(n, x)
}

/// Bessel function of the second kind of integer order `n`.
#[inline(never)]
pub fn yn(n: i32, x: f64) -> f64 {
    dispatch_fma!(yn_impl, yn_fma, n, x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bessel_special_cases() {
        assert_eq!(j0(0.0).to_bits(), 1.0f64.to_bits());
        assert_eq!(j0(-0.0).to_bits(), 1.0f64.to_bits());
        assert_eq!(j0(f64::INFINITY).to_bits(), 0.0f64.to_bits());
        assert_eq!(j0(f64::NEG_INFINITY).to_bits(), 0.0f64.to_bits());
        assert!(j0(f64::NAN).is_nan());
        assert!(j0(f64::MAX).is_finite());

        assert_eq!(j1(0.0).to_bits(), 0.0f64.to_bits());
        assert_eq!(j1(-0.0).to_bits(), (-0.0f64).to_bits());
        assert_eq!(j1(f64::INFINITY).to_bits(), 0.0f64.to_bits());
        assert_eq!(j1(f64::NEG_INFINITY).to_bits(), (-0.0f64).to_bits());
        assert_eq!(jn(3, f64::NEG_INFINITY).to_bits(), (-0.0f64).to_bits());
        assert_eq!(jn(-3, f64::INFINITY).to_bits(), (-0.0f64).to_bits());
        assert_eq!(jn(-4, f64::NEG_INFINITY).to_bits(), 0.0f64.to_bits());
        assert!(j1(f64::NAN).is_nan());
        assert!(j1(f64::MAX).is_finite());

        assert_eq!(y0(0.0), f64::NEG_INFINITY);
        assert_eq!(y0(-0.0), f64::NEG_INFINITY);
        assert!(y0(-1.0).is_nan());
        assert!(y0(f64::NEG_INFINITY).is_nan());
        assert_eq!(y0(f64::INFINITY).to_bits(), 0.0f64.to_bits());
        assert!(y0(f64::NAN).is_nan());
        assert!(y0(f64::from_bits(1)).is_finite());

        assert_eq!(y1(0.0), f64::NEG_INFINITY);
        assert_eq!(y1(-0.0), f64::NEG_INFINITY);
        assert!(y1(-1.0).is_nan());
        assert!(y1(f64::NEG_INFINITY).is_nan());
        assert_eq!(y1(f64::INFINITY).to_bits(), 0.0f64.to_bits());
        assert!(y1(f64::NAN).is_nan());
        assert_eq!(y1(f64::from_bits(1)), f64::NEG_INFINITY);
        assert!(y1(1e-308).is_finite());

        // n = i32::MIN / i32::MAX overflow-safety & O(1) early exit
        assert_eq!(jn(i32::MIN, 0.0).to_bits(), 0.0f64.to_bits());
        assert_eq!(jn(i32::MIN, f64::INFINITY).to_bits(), 0.0f64.to_bits());
        assert_eq!(jn(i32::MIN, 1e-10).to_bits(), 0.0f64.to_bits());
        assert_eq!(jn(i32::MIN, 100.0).to_bits(), 0.0f64.to_bits());
        assert_eq!(jn(i32::MAX, 100.0).to_bits(), 0.0f64.to_bits());
        assert_eq!(yn(i32::MIN, 0.0), f64::NEG_INFINITY);
        assert_eq!(yn(i32::MIN, 100.0), f64::NEG_INFINITY);
        assert_eq!(yn(i32::MAX, 100.0), f64::NEG_INFINITY);
        assert_eq!(yn(-1, 0.0), f64::INFINITY);
        assert_eq!(yn(-2, 0.0), f64::NEG_INFINITY);
        assert_eq!(yn(-3, 0.0), f64::INFINITY);
    }

    /// Inputs that used to be misrounded (understated error bounds for the
    /// small-argument `Y` and the Hankel kernels, an unchecked intermediate
    /// tier), bit for bit against MPFR in every mode; uniform samples of
    /// the ranges where those kernels run; and odd subnormal arguments of
    /// `j1`, whose halving is inexact.
    #[cfg(all(
        feature = "mpfr",
        any(target_os = "linux", target_os = "macos"),
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn j01_y01_correctly_rounded_regressions() {
        use crate::mpfr::Reference;
        use crate::test_rounding::{
            FE_DOWNWARD, FE_TONEAREST, FE_TOWARDZERO, FE_UPWARD, with_rounding_mode,
        };
        use core::hint::black_box;
        use rug::Float;
        use rug::float::Round;

        type Mp = fn(&mut Float, Round) -> core::cmp::Ordering;
        let modes = [
            (FE_TONEAREST, Round::Nearest),
            (FE_DOWNWARD, Round::Down),
            (FE_UPWARD, Round::Up),
            (FE_TOWARDZERO, Round::Zero),
        ];
        let check = |name: &str, f: fn(f64) -> f64, mp: Mp, x: f64| {
            let reference = Reference::unary(x, mp);
            for (mode, round) in modes {
                let got = with_rounding_mode(mode, || f(black_box(x)));
                let want = reference.rounded(round);
                assert_eq!(
                    got.to_bits(),
                    want.to_bits(),
                    "{name}({x:e}) [{:#018x}] mode {mode:#x}: {got:e} != {want:e}",
                    x.to_bits()
                );
            }
        };
        let j0s = [54.14791542049019, 14.930937598114006];
        let j1s = [
            46.278611086173335,
            13.3236870674073,
            57.327525449415106,
            38.47476625679725,
        ];
        let y0s = [1.1020932616154486, 40.32224703088026, 13.361102953130612];
        let y1s = [1.1257196444314588, 41.356918088272614, 14.897424594373453];
        for x in j0s {
            check("j0", j0, Float::j0_round, x);
        }
        for x in j1s {
            check("j1", j1, Float::j1_round, x);
        }
        for x in y0s {
            check("y0", y0, Float::y0_round, x);
        }
        for x in y1s {
            check("y1", y1, Float::y1_round, x);
        }
        for bits in [
            1u64,
            3,
            7,
            0x1001,
            0x000f_ffff_ffff_ffff,
            0x0010_0000_0000_0001,
        ] {
            check("j1", j1, Float::j1_round, f64::from_bits(bits));
            check("j1", j1, Float::j1_round, -f64::from_bits(bits));
        }
        let mut st = 0x2545_f491_4f6c_dd1du64;
        for (lo, hi) in [(0.25, 2.0), (0.9, 1.3), (38.0, 60.0), (60.0, 1e4)] {
            for _ in 0..1500 {
                st ^= st << 13;
                st ^= st >> 7;
                st ^= st << 17;
                let x = lo + (hi - lo) * ((st >> 11) as f64 / (1u64 << 53) as f64);
                check("j0", j0, Float::j0_round, x);
                check("j1", j1, Float::j1_round, x);
                check("y0", y0, Float::y0_round, x);
                check("y1", y1, Float::y1_round, x);
            }
        }
    }

    /// `jn`/`yn` of an order whose `4 n^2` is not representable, in the
    /// Hankel region; and no spurious OVERFLOW from `jn(2, x)` at tiny `x`.
    #[cfg(all(
        feature = "mpfr",
        any(target_os = "linux", target_os = "macos"),
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn jn_yn_large_order_and_tiny_argument_regressions() {
        use crate::math::test_fenv::{INEXACT, UNDERFLOW, with_ieee_flags};
        use crate::mpfr::Reference;

        let mut st = 0x1234_5678_9abc_def1u64;
        for n in [123_456_789i32, 2_000_000_001, i32::MAX, 67_108_865] {
            let nf = f64::from(n);
            for _ in 0..200 {
                st ^= st << 13;
                st ^= st >> 7;
                st ^= st << 17;
                let u = (st >> 11) as f64 / (1u64 << 53) as f64;
                let x = 16.0 * nf * nf * (1.0001 + 3.0 * u);
                let rj = Reference::unary(x, |f, r| f.jn_round(n, r));
                let ry = Reference::unary(x, |f, r| f.yn_round(n, r));
                assert!(rj.within(jn(n, x), 1.0), "jn({n}, {x:e})");
                assert!(ry.within(yn(n, x), 1.0), "yn({n}, {x:e})");
            }
        }
        let x = 7.395713332170479e17;
        let r = Reference::unary(x, |f, r| f.yn_round(123_456_789, r));
        assert!(r.within(yn(123_456_789, x), 1.0));
        for x in [1e-156, 1e-160, 1e-164, 1.1e-154] {
            let (v, flags) = with_ieee_flags(|| jn(2, core::hint::black_box(x)));
            let r = Reference::unary(x, |f, r| f.jn_round(2, r));
            assert!(r.within(v, 1.0), "jn(2, {x:e})");
            assert_eq!(
                flags & !(UNDERFLOW | INEXACT),
                0,
                "jn(2, {x:e}): flags {flags:#x}"
            );
        }
    }

    /// `jn` at small arguments with few significant bits, where the leading
    /// term `(x/2)^n / n!` is often representable and the result lies just
    /// inside it: below one ulp in every rounding mode (a directed mode must
    /// round to the right side), including subnormal results.
    #[cfg(all(
        feature = "mpfr",
        any(target_os = "linux", target_os = "macos"),
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn jn_small_arguments_below_one_ulp_all_modes() {
        use crate::mpfr::Reference;
        use crate::test_rounding::{
            FE_DOWNWARD, FE_TONEAREST, FE_TOWARDZERO, FE_UPWARD, with_rounding_mode,
        };
        use core::hint::black_box;

        let exponents = [
            -1000, -600, -520, -300, -200, -100, -60, -54, -53, -40, -30, -29, -28, -20, -12, -5,
        ];
        for n in [2i32, -2, 3, -3, 4, 5, 7, 10, 25] {
            for e in exponents {
                for k in 1..=64u32 {
                    for sign in [1.0, -1.0] {
                        let x = sign * f64::from(k) * pow2(e);
                        let reference = Reference::unary(x, |f, r| f.jn_round(n, r));
                        for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
                            let got = with_rounding_mode(mode, || jn(black_box(n), black_box(x)));
                            assert!(
                                reference.within(got, 1.0),
                                "jn({n}, {x:e}) mode {mode:#x}: {got:e}"
                            );
                        }
                    }
                }
            }
        }
        // A few ulps off such arguments the leading term misses a binary64
        // value by about 2^-100: the result must not be rounded from inside
        // that value as if the term were exact.
        for n in [2i32, 3, 5] {
            for e in [-60, -100, -200, -400] {
                for lead in [1.0, 1.25, 1.5, 1.75] {
                    for d in (-40i64..=40).step_by(3) {
                        let base = lead * pow2(e);
                        let x = f64::from_bits((base.to_bits() as i64 + d) as u64);
                        let reference = Reference::unary(x, |f, r| f.jn_round(n, r));
                        for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
                            let got = with_rounding_mode(mode, || jn(black_box(n), black_box(x)));
                            assert!(
                                reference.within(got, 1.0),
                                "jn({n}, {:#018x}) mode {mode:#x}: {got:e}",
                                x.to_bits()
                            );
                        }
                    }
                }
            }
        }
    }

    /// The triple-double fallback raises only INEXACT (its divisions used to
    /// be widened into vector divisions whose unused lane raised INVALID and
    /// DIVBYZERO).
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    #[test]
    fn accurate_tier_raises_only_inexact() {
        use crate::math::test_fenv::{INEXACT, with_ieee_flags};
        use core::hint::black_box;

        const HW: bool = cfg!(all(
            not(feature = "soft-fma"),
            any(target_arch = "aarch64", target_feature = "fma")
        ));
        // An argument whose fast evaluation fails the rounding test.
        let x = f64::from_bits(0x4039_6526_2000_0000);
        let (_, flags) = with_ieee_flags(|| y1(black_box(x)));
        assert_eq!(flags, INEXACT);
        for x in [0.3, 1.7, 9.4, 16.5, 25.396, 37.9, 38.5, 77.7, 1e3, 1e17] {
            for f in [j0_td::<HW>, j1_td::<HW>, y0_td::<HW>, y1_td::<HW>] {
                let (_, flags) = with_ieee_flags(|| f(black_box(x)));
                assert_eq!(flags, INEXACT, "x = {x}");
            }
        }
    }

    /// The fast kernels' error bounds (`Approx::err`), which Ziv's test
    /// relies on, hold against MPFR in every rounding mode: the measured
    /// error never exceeds the bound, on uniform samples of every regime
    /// (small-argument `Y`, the tables, and the Hankel expansion).
    #[cfg(all(
        feature = "mpfr",
        any(target_os = "linux", target_os = "macos"),
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn fast_kernel_error_bounds_hold_all_modes() {
        use crate::test_rounding::{
            FE_DOWNWARD, FE_TONEAREST, FE_TOWARDZERO, FE_UPWARD, with_rounding_mode,
        };
        use core::hint::black_box;
        use rug::Float;

        const HW: bool = cfg!(all(
            not(feature = "soft-fma"),
            any(target_arch = "aarch64", target_feature = "fma")
        ));
        type Exact = fn(&Float) -> Float;
        type Kernel = (&'static str, fn(f64) -> Approx, Exact, f64);
        let kernels: [Kernel; 4] = [
            ("j0", j0_approx::<HW>, |x| x.clone().j0(), pow2(-27)),
            ("j1", j1_approx::<HW>, |x| x.clone().j1(), pow2(-27)),
            ("y0", y0_approx::<HW>, |x| x.clone().y0(), pow2(-60)),
            ("y1", y1_approx::<HW>, |x| x.clone().y1(), pow2(-50)),
        ];
        let ranges = [
            (0.0, 0.25),
            (0.25, 2.0),
            (2.0, 38.0),
            (38.0, 48.0),
            (48.0, 1e3),
            (1e3, 1e5),
        ];
        let samples: usize = std::env::var("FASTMATHS_BESSEL_BOUND_SAMPLES")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(1500);
        let mut st = 0x9e37_79b9_7f4a_7c15u64;
        let mut worst = (0.0f64, std::string::String::new());
        for (name, kernel, exact, min_x) in kernels {
            for (lo, hi) in ranges {
                let mut range_worst = 0.0f64;
                for _ in 0..samples {
                    st ^= st << 13;
                    st ^= st >> 7;
                    st ^= st << 17;
                    let u = (st >> 11) as f64 / (1u64 << 53) as f64;
                    // Log-uniform down to the kernel's lower limit in the first range.
                    let x = if lo == 0.0 {
                        hi * (min_x / hi).powf(u)
                    } else {
                        lo + (hi - lo) * u
                    };
                    let reference = exact(&Float::with_val(240, x));
                    for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
                        let a = with_rounding_mode(mode, || kernel(black_box(x)));
                        let got = Float::with_val(240, a.hi) + a.lo;
                        let ratio = Float::with_val(64, (got - &reference).abs() / a.err).to_f64();
                        range_worst = range_worst.max(ratio);
                        if ratio > worst.0 {
                            worst = (ratio, std::format!("{name}({x:e}) mode {mode:#x}"));
                        }
                    }
                }
                std::println!("{name} [{lo}, {hi}): error / bound <= {range_worst:.3}");
            }
        }
        assert!(
            worst.0 <= 1.0,
            "error exceeds its bound by a factor {:.3} at {}",
            worst.0,
            worst.1
        );
    }

    /// j0, j1, y0, y1 are correctly rounded in all four rounding modes (Ziv's
    /// test with an accurate fallback), on log-uniform random inputs and
    /// densely around their first zeros.
    #[cfg(all(
        feature = "mpfr",
        any(target_os = "linux", target_os = "macos"),
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn j01_y01_correctly_rounded_all_modes() {
        use crate::mpfr::Reference;
        use crate::test_rounding::{
            FE_DOWNWARD, FE_TONEAREST, FE_TOWARDZERO, FE_UPWARD, with_rounding_mode,
        };
        use core::hint::black_box;
        use rug::Float;
        use rug::float::Round;

        type Mp = fn(&mut Float, Round) -> core::cmp::Ordering;
        type Case = (&'static str, fn(f64) -> f64, Mp, bool);
        let funcs: [Case; 4] = [
            ("j0", j0, Float::j0_round, true),
            ("j1", j1, Float::j1_round, true),
            ("y0", y0, Float::y0_round, false),
            ("y1", y1, Float::y1_round, false),
        ];
        let modes = [
            (FE_TONEAREST, Round::Nearest),
            (FE_DOWNWARD, Round::Down),
            (FE_UPWARD, Round::Up),
            (FE_TOWARDZERO, Round::Zero),
        ];
        let mut xs = std::vec::Vec::new();
        let mut st = 0x0bad_5eed_1234_5678u64;
        for _ in 0..3000 {
            st ^= st << 13;
            st ^= st >> 7;
            st ^= st << 17;
            let u = (st >> 11) as f64 / (1u64 << 53) as f64;
            xs.push(f64::from_bits(
                ((1023.0 + (u - 0.5) * 2000.0) as u64) << 52 | (st & ((1 << 52) - 1)),
            ));
        }
        // Around zeros of J0, J1, Y0, Y1 (and the table/asymptotic seams).
        for z in [
            0.8935769662791675,
            2.197141326031017,
            2.404825557695773,
            3.831705970207512,
            3.957678419314858,
            5.520078110286311,
            37.99,
            38.0,
            38.01,
            43.21,
            57.33,
        ] {
            let mut v = f64::from_bits(f64::to_bits(z) - 200);
            for _ in 0..400 {
                xs.push(v);
                v = v.next_up();
            }
        }
        let mut bad = std::vec::Vec::new();
        for (name, f, mp, even) in funcs {
            for &x in &xs {
                for &sx in &[x, -x][..if even { 2 } else { 1 }] {
                    let r = Reference::unary(sx, mp);
                    for (mode, round) in modes {
                        let got = with_rounding_mode(mode, || f(black_box(sx)));
                        let want = r.rounded(round);
                        if got.to_bits() != want.to_bits() {
                            bad.push(std::format!(
                                "{name}({sx:e}) mode {mode:#x}: {got:e}, correctly rounded {want:e}"
                            ));
                        }
                    }
                }
            }
        }
        bad.truncate(30);
        assert!(bad.is_empty(), "{}", bad.join("\n"));
    }

    /// jn / yn across orders up to 1000, x from 1e-300 to 1e4 (log-spaced and
    /// straddling the turning point x = n), both signs of n and x, in all four
    /// rounding modes: < 1 ULP against MPFR, and never INVALID or DIVBYZERO.
    #[cfg(all(
        feature = "mpfr",
        any(target_os = "linux", target_os = "macos"),
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn jn_yn_orders_and_turning_points_against_mpfr() {
        use crate::math::test_fenv::{DIVBYZERO, INVALID, with_ieee_flags};
        use crate::mpfr::Reference;
        use crate::test_rounding::{
            FE_DOWNWARD, FE_TONEAREST, FE_TOWARDZERO, FE_UPWARD, with_rounding_mode,
        };
        use core::hint::black_box;
        use rug::float::Round;

        // Within 1 ULP, or (for overflow and underflow) the MPFR result
        // rounded in the same mode, bit for bit.
        let ok = |r: &Reference, got: f64, round: Round| {
            let want = r.rounded(round);
            if !r.rounded(Round::Nearest).is_finite() || want == 0.0 {
                got.to_bits() == want.to_bits()
            } else {
                r.within(got, 1.0)
            }
        };
        let modes = [
            (FE_TONEAREST, Round::Nearest),
            (FE_DOWNWARD, Round::Down),
            (FE_UPWARD, Round::Up),
            (FE_TOWARDZERO, Round::Zero),
        ];
        let mut bad = std::vec::Vec::new();
        for n in [2i32, 3, 5, 10, 31, 64, 65, 100, 300, 1000] {
            let nf = f64::from(n);
            let mut xs = std::vec![
                1e-300, 1e-150, 1e-40, 1e-10, 1e-3, 0.3, 0.999, 1.0, 2.5, 7.0
            ];
            for f in [0.5, 0.9, 0.99, 0.999, 1.0, 1.001, 1.01, 1.1, 2.0, 4.0] {
                xs.push(nf * f);
            }
            xs.push(1e4);
            for &x in &xs {
                for (sn, sx) in [(1, 1.0), (-1, 1.0), (1, -1.0)] {
                    let (nn, xx) = (n * sn, x * sx);
                    let rj = Reference::unary(xx, |f, r| f.jn_round(nn, r));
                    let ry = (xx > 0.0).then(|| Reference::unary(xx, |f, r| f.yn_round(nn, r)));
                    for &(mode, round) in &modes {
                        let (gj, fj) = with_rounding_mode(mode, || {
                            with_ieee_flags(|| jn(black_box(nn), black_box(xx)))
                        });
                        if !ok(&rj, gj, round) || fj & (INVALID | DIVBYZERO) != 0 {
                            bad.push(std::format!(
                                "jn({nn}, {xx:e}) mode {mode:#x}: {gj:e}, {:.3} ULP, flags {fj:#x}",
                                rj.error(gj)
                            ));
                        }
                        if let Some(ry) = &ry {
                            let (gy, fy) = with_rounding_mode(mode, || {
                                with_ieee_flags(|| yn(black_box(nn), black_box(xx)))
                            });
                            if !ok(ry, gy, round) || fy & (INVALID | DIVBYZERO) != 0 {
                                bad.push(std::format!(
                                    "yn({nn}, {xx:e}) mode {mode:#x}: {gy:e}, {:.3} ULP, flags {fy:#x}",
                                    ry.error(gy)
                                ));
                            }
                        }
                    }
                }
            }
        }
        bad.truncate(30);
        assert!(bad.is_empty(), "{}", bad.join("\n"));
    }

    #[cfg(feature = "mpfr")]
    #[test]
    fn bessel_accuracy_against_mpfr() {
        use crate::mpfr::Reference;
        use rug::Float;

        let mut xs = std::vec![
            f64::from_bits(1),
            1e-308,
            1e-300,
            1e-100,
            1e-30,
            1e-10,
            1e-3,
            0.1,
            0.5,
            0.8935769662791675, // Y0 root 1
            1.0,
            2.0,
            2.197141326031017,  // Y1 root 1
            2.404825557695773,  // J0 root 1
            3.8317059702075125, // J1 root 1
            3.957678419314858,  // Y0 root 2
            5.429681040794135,  // Y1 root 2
            5.520078110286311,  // J0 root 2
            7.015586669815619,  // J1 root 2
            8.653727912911013,  // J0 root 3
            15.0,
            23.99999,
            24.0,
            24.00001,
            30.0,
            37.99999,
            38.0,
            38.00001,
            50.0,
            100.0,
            1e4,
            1e8,
            1e16,
            1e50,
            1e150,
            1e300,
            f64::MAX,
        ];
        // Dense sweep around [0.1, 60.0]
        for i in 1..=600 {
            xs.push(f64::from(i) * 0.1);
        }
        // Find exact f64 roots of J0, J1, Y0, Y1 around [40, 60], 100, 1000, 1e6, 1e12, 1e100
        // via 3 Newton steps in 256-bit MPFR so root cancellation is rigorously exercised.
        let find_root =
            |x0: f64, f: fn(&mut Float) -> &mut Float, df: fn(&mut Float) -> &mut Float| {
                let mut r = Float::with_val(256, x0);
                for _ in 0..5 {
                    let mut fv = r.clone();
                    f(&mut fv);
                    let mut dfv = r.clone();
                    df(&mut dfv);
                    r -= fv / dfv;
                }
                r.to_f64()
            };
        let pi = core::f64::consts::PI;
        for &approx in &[
            12.0 * pi + 0.75 * pi, // ~40.05
            14.0 * pi + 0.75 * pi, // ~46.34
            17.0 * pi + 0.75 * pi, // ~55.76
            32.0 * pi + 0.75 * pi, // ~102.88
            320.0 * pi + 0.75 * pi,
            320_000.0 * pi + 0.75 * pi,
        ] {
            let r_j0 = find_root(
                approx,
                |v| {
                    v.j0_mut();
                    v
                },
                |v| {
                    v.j1_mut();
                    *v = -v.clone();
                    v
                },
            );
            let r_y0 = find_root(
                approx + 0.5 * pi,
                |v| {
                    v.y0_mut();
                    v
                },
                |v| {
                    v.y1_mut();
                    *v = -v.clone();
                    v
                },
            );
            let r_j1 = find_root(
                approx + 0.5 * pi,
                |v| {
                    v.j1_mut();
                    v
                },
                |v| {
                    let x = v.clone();
                    let mut a = x.clone();
                    a.j0_mut();
                    let mut b = x.clone();
                    b.j1_mut();
                    *v = a - b / x;
                    v
                },
            );
            let r_y1 = find_root(
                approx,
                |v| {
                    v.y1_mut();
                    v
                },
                |v| {
                    let x = v.clone();
                    let mut a = x.clone();
                    a.y0_mut();
                    let mut b = x.clone();
                    b.y1_mut();
                    *v = a - b / x;
                    v
                },
            );
            for r in [r_j0, r_y0, r_j1, r_y1] {
                xs.extend([r.next_down(), r, r.next_up()]);
            }
        }

        for &x in &xs {
            let r_j0 = Reference::unary(x, Float::j0_round);
            let r_j1 = Reference::unary(x, Float::j1_round);
            let r_y0 = Reference::unary(x, Float::y0_round);
            let r_y1 = Reference::unary(x, Float::y1_round);
            assert!(
                r_j0.within(j0(x), 1.0),
                "j0({x:e}): got {:e}, err {:.4} ULP",
                j0(x),
                r_j0.error(j0(x))
            );
            assert!(
                r_j1.within(j1(x), 1.0),
                "j1({x:e}): got {:e}, err {:.4} ULP",
                j1(x),
                r_j1.error(j1(x))
            );
            assert!(
                r_y0.within(y0(x), 1.0),
                "y0({x:e}): got {:e}, err {:.4} ULP",
                y0(x),
                r_y0.error(y0(x))
            );
            assert!(
                r_y1.within(y1(x), 1.0),
                "y1({x:e}): got {:e}, err {:.4} ULP",
                y1(x),
                r_y1.error(y1(x))
            );
            assert_eq!(j0(-x).to_bits(), j0(x).to_bits(), "j0 even({x:e})");
            assert_eq!(j1(-x).to_bits(), (-j1(x)).to_bits(), "j1 odd({x:e})");
        }

        // jn / yn sweep including turning points x ≈ n and large orders
        // (MPFR's mpfr_jn is slow for huge x, so test large x via exact reference values below).
        for n in [-10, -5, -2, -1, 0, 1, 2, 3, 5, 10, 20, 50, 100, 200] {
            for &x in &[
                0.1, 0.5, 1.0, 2.5, 5.0, 10.0, 25.0, 50.0, 60.0, 100.0, 150.0, 200.0, 1000.0,
            ] {
                let r_jn = Reference::unary(x, |f, r| f.jn_round(n, r));
                let got_jn = jn(n, x);
                assert!(
                    r_jn.within(got_jn, 1.0),
                    "jn({n}, {x:e}): got {got_jn:e}, err {:.4} ULP",
                    r_jn.error(got_jn)
                );
                let r_yn = Reference::unary(x, |f, r| f.yn_round(n, r));
                let got_yn = yn(n, x);
                assert!(
                    r_yn.within(got_yn, 1.0),
                    "yn({n}, {x:e}): got {got_yn:e}, err {:.4} ULP",
                    r_yn.error(got_yn)
                );
            }
        }
        // Huge-x asymptotic jn / yn spot checks (exact 50-digit reference bits).
        assert_eq!(jn(3, 1e10).to_bits(), 0x3ee0_194b_3ff7_3274);
        assert_eq!(jn(10, 3e300).to_bits(), 0xa0a7_d955_736d_51ab);
        assert_eq!(jn(4, 1e100).to_bits(), 0x3572_6045_1e71_1772);
        assert_eq!(yn(3, 1e10).to_bits(), 0x3ec2_400c_371a_3c9a);
        assert_eq!(yn(10, 3e300).to_bits(), 0x20b4_f94e_9967_b0c3);
        assert_eq!(yn(4, 1e100).to_bits(), 0xb586_0b32_89c7_4f16);
        assert_eq!(yn(7, 1e5).to_bits(), 0xbf5c_2cbf_e978_35f5);
        // Large-order Hankel cutoff (n >= 2^25 must not use the n < 2^26 2-term Hankel
        // series, which had a 3.68 ULP error near x ~ 2^61).
        let x_big_n = f64::from_bits(0x43c1_c379_37e0_cc10);
        let r_big = Reference::unary(x_big_n, |f, r| f.jn_round(50_000_000, r));
        let got_big = jn(50_000_000, x_big_n);
        assert!(
            r_big.within(got_big, 1.0),
            "jn(50_000_000, {x_big_n:e}): got {got_big:e}, err {:.4} ULP",
            r_big.error(got_big)
        );
    }

    /// Regression tests for review findings in `bessel.rs`:
    /// - `jn_miller` subnormal midpoint single-rounding (`jn(3, 9 * 2^-357)`),
    /// - `j1` x86 tininess-after-rounding when rounding up to `MIN_POSITIVE`,
    /// - no spurious `FE_UNDERFLOW` in `y0`/`y1`/`j0` near powers of 2 or `[2^-54, 2^-43]`.
    #[cfg(all(
        any(target_os = "linux", target_os = "macos"),
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn bessel_review_regressions() {
        use crate::math::test_fenv::{INEXACT, UNDERFLOW, with_ieee_flags};
        use crate::test_rounding::{
            FE_DOWNWARD, FE_TONEAREST, FE_TOWARDZERO, FE_UPWARD, with_rounding_mode,
        };
        use core::hint::black_box as bb;

        // J_3(-2^-25) = -(0x1.5555555555555 + ~2^-108.9) * 2^-81 sits within 2^-109
        // of an exact binary64 value; triple-double Miller settles all 4 modes
        // even under soft-fma.
        let x_hard = -pow2(-25);
        for (mode, want_bits) in [
            (FE_TONEAREST, 0xbae5_5555_5555_5555u64),
            (FE_UPWARD, 0xbae5_5555_5555_5555),
            (FE_TOWARDZERO, 0xbae5_5555_5555_5555),
            (FE_DOWNWARD, 0xbae5_5555_5555_5556),
        ] {
            with_rounding_mode(mode, || {
                let got = jn(bb(3), bb(x_hard));
                assert_eq!(
                    got.to_bits(),
                    want_bits,
                    "jn(3, -2^-25) mode {mode:#x}: got {:#x}",
                    got.to_bits()
                );
            });
        }

        // Exact lead of J_3(9 * 2^-357) is (9/2)^3 / 6 * 2^-1071 = 243/2 * 2^-1074
        // = 121.5 * MIN_SUBNORMAL; J_3 is strictly below it, so RN must round to 121 (0x79).
        let x_mid = scalbn(9.0, -357);
        for (mode, want_bits) in [
            (FE_TONEAREST, 0x79u64),
            (FE_DOWNWARD, 0x79),
            (FE_TOWARDZERO, 0x79),
            (FE_UPWARD, 0x7a),
        ] {
            with_rounding_mode(mode, || {
                let (got, flags) = with_ieee_flags(|| jn(bb(3), bb(x_mid)));
                assert_eq!(
                    got.to_bits(),
                    want_bits,
                    "jn(3, 9*2^-357) mode {mode:#x}: got {:#x}",
                    got.to_bits()
                );
                assert_eq!(flags, UNDERFLOW | INEXACT, "jn(3, 9*2^-357) mode {mode:#x}");
            });
        }

        // j1(nextdown(2 * MIN_POSITIVE)) = (MIN_POSITIVE - 0.5*sub) * (1 - x^2/8)
        // rounds UP to MIN_POSITIVE in FE_UPWARD: on x86 (tininess after rounding)
        // this must raise INEXACT without UNDERFLOW.
        let x_j1 = f64::from_bits(0x001f_ffff_ffff_ffff);
        with_rounding_mode(FE_UPWARD, || {
            let (got, flags) = with_ieee_flags(|| j1(bb(x_j1)));
            assert_eq!(got.to_bits(), f64::MIN_POSITIVE.to_bits());
            let want_flags = if cfg!(any(target_arch = "x86", target_arch = "x86_64")) {
                INEXACT
            } else {
                UNDERFLOW | INEXACT
            };
            assert_eq!(flags, want_flags, "j1(nextdown(2*MIN_POSITIVE)) FE_UPWARD");
        });

        // No spurious UNDERFLOW in ln_td (near powers of 2) or power series on [2^-54, 2^-43].
        for x in [
            1.0 + 1116.0 * (f64::EPSILON / 2.0),
            2.0 + 1116.0 * f64::EPSILON,
            3.564_856_743_132_338_6e-16,
            1e-15,
            1e-14,
            1e-13,
        ] {
            for (name, f) in [
                ("j0", j0 as fn(f64) -> f64),
                ("j1", j1),
                ("y0", y0),
                ("y1", y1),
            ] {
                let (got, flags) = with_ieee_flags(|| f(bb(x)));
                assert!(got.is_finite(), "{name}({x:e}) not finite");
                assert_eq!(
                    flags & UNDERFLOW,
                    0,
                    "{name}({x:e}) raised spurious UNDERFLOW (flags={flags:#x})"
                );
            }
        }
    }
}
