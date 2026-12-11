//! Bessel functions of the first and second kind: `j0`, `j1`, `jn`, `y0`, `y1`, `yn`.
//!
//! Combines fast Ziv-guarded `f64` paths (for `|x| <= 2` and `|x| >= 38`),
//! double-double arithmetic (`mul_err::<HW>` / `two_sum`), triple-double (~158-bit)
//! cold fallbacks for root cancellation, and the shared `pi / 64` Payne-Hanek range
//! reduction from `trig.rs` (giving `sin`/`cos` of `x - pi/4`, `x - 3*pi/4`, and
//! `x - n*pi/2 - pi/4` directly across the full finite `f64` range).

use super::trig::{reduce_and_sincos_shifted_dd, reduce_ph_frac_td};
use super::utils::{div_by_zero, round_tiny};
use super::{domain_nan, fasttwosum, frexp, ln, mla, mul_err, scalbn, sqrt, two_sum};

const SIGN_BIT: u64 = 0x8000_0000_0000_0000u64;
const EXP_MASK: u64 = 0x7ff0_0000_0000_0000u64;

/// `sqrt(2 / pi)` in triple-double (~159 bits).
const SQRT_2_OVER_PI_TD: Td = (
    f64::from_bits(0x3fe9_8845_33d4_3651),
    f64::from_bits(0xbc8c_bc0d_30eb_fd15),
    f64::from_bits(0xb90c_7402_c7d6_0cfb),
);

/// `pi / 64` in triple-double (~159 bits).
const PI_OVER_64_TD: Td = (
    f64::from_bits(0x3fa9_21fb_5444_2d18),
    f64::from_bits(0x3c41_a626_3314_5c07),
    f64::from_bits(0xb8cf_1976_b7ed_8fbc),
);

/// Euler-Mascheroni constant `gamma` in triple-double (~159 bits).
const EULER_GAMMA_TD: Td = (
    f64::from_bits(0x3fe2_788c_fc6f_b619),
    f64::from_bits(0xbc56_cb90_701f_bfab),
    f64::from_bits(0xb8f3_4a95_e313_3c51),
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
const EULER_GAMMA_DD: (f64, f64) = (EULER_GAMMA_TD.0, EULER_GAMMA_TD.1);
const LN2_DD: (f64, f64) = (LN2_TD.0, LN2_TD.1);

const TWO_POW_500: f64 = f64::from_bits(0x5f30_0000_0000_0000); // 2^500
const TWO_POW_NEG_500: f64 = f64::from_bits(0x20b0_0000_0000_0000); // 2^-500
const TWO_POW_512: f64 = f64::from_bits(0x5ff0_0000_0000_0000); // 2^512
const TWO_POW_NEG_512: f64 = f64::from_bits(0x1ff0_0000_0000_0000); // 2^-512
const TWO_POW_256: f64 = f64::from_bits(0x4ff0_0000_0000_0000); // 2^256
const TWO_POW_NEG_256: f64 = f64::from_bits(0x2ff0_0000_0000_0000); // 2^-256
const TWO_POW_100: f64 = f64::from_bits(0x4630_0000_0000_0000); // 2^100

// ---- Fast-path Taylor coefficients for |x| <= 2 (in t = x^2 / 4 <= 1) ----

const J0_C2: f64 = f64::from_bits(0x3fd0_0000_0000_0000);
const J0_C3: f64 = f64::from_bits(0xbf9c_71c7_1c71_c71c);
const J0_C4: f64 = f64::from_bits(0x3f5c_71c7_1c71_c71c);
const J0_C5: f64 = f64::from_bits(0xbf12_3456_789a_bcdf);
const J0_C6: f64 = f64::from_bits(0x3ec0_2e85_c089_8b71);
const J0_C7: f64 = f64::from_bits(0xbe65_22a4_3f65_486a);
const J0_C8: f64 = f64::from_bits(0x3e05_22a4_3f65_486a);
const J0_C9: f64 = f64::from_bits(0xbda0_b313_289b_e0b9);
const J0_C10: f64 = f64::from_bits(0x3d35_6018_85e6_3e5d);
const J0_C11: f64 = f64::from_bits(0xbcc6_9ca9_cf3b_7f54);
const J0_C12: f64 = f64::from_bits(0x3c54_197a_7f51_54bc);

const J1_C1: f64 = f64::from_bits(0xbfe0_0000_0000_0000);
const J1_C2: f64 = f64::from_bits(0x3fb5_5555_5555_5555);
const J1_C3: f64 = f64::from_bits(0xbf7c_71c7_1c71_c71c);
const J1_C4: f64 = f64::from_bits(0x3f36_c16c_16c1_6c17);
const J1_C5: f64 = f64::from_bits(0xbee8_45c8_a0ce_5129);
const J1_C6: f64 = f64::from_bits(0x3e92_7e4f_b778_9f5c);
const J1_C7: f64 = f64::from_bits(0xbe35_22a4_3f65_486a);
const J1_C8: f64 = f64::from_bits(0x3dd2_c975_8daf_5cd0);
const J1_C9: f64 = f64::from_bits(0xbd6a_b81e_a75f_cdf4);
const J1_C10: f64 = f64::from_bits(0x3cff_1769_7cf1_cf13);
const J1_C11: f64 = f64::from_bits(0xbc8e_2637_bef9_ff1a);

const Y0_H1: f64 = f64::from_bits(0xbff0_0000_0000_0000);
const Y0_H2: f64 = f64::from_bits(0x3fd8_0000_0000_0000);
const Y0_H3: f64 = f64::from_bits(0xbfaa_12f6_84bd_a12f);
const Y0_H4: f64 = f64::from_bits(0x3f6d_a12f_684b_da13);
const Y0_H5: f64 = f64::from_bits(0xbf24_c88d_634a_424b);
const Y0_H6: f64 = f64::from_bits(0x3ed3_d297_0bdb_b137);
const Y0_H7: f64 = f64::from_bits(0xbe7b_6682_a64d_5cf7);
const Y0_H8: f64 = f64::from_bits(0x3e1c_b8ac_ea43_b17d);
const Y0_H9: f64 = f64::from_bits(0xbdb7_9f06_8734_aa1b);
const Y0_H10: f64 = f64::from_bits(0x3d4f_4dcc_2465_f674);
const Y0_H11: f64 = f64::from_bits(0xbce1_1243_67d4_5fb2);
const Y0_H12: f64 = f64::from_bits(0x3c6f_2fc0_7de4_0da8);

const Y1_H0: f64 = f64::from_bits(0x3ff0_0000_0000_0000);
const Y1_H1: f64 = f64::from_bits(0xbff4_0000_0000_0000);
const Y1_H2: f64 = f64::from_bits(0x3fd1_c71c_71c7_1c72);
const Y1_H3: f64 = f64::from_bits(0xbf9b_da12_f684_bda1);
const Y1_H4: f64 = f64::from_bits(0x3f58_d76b_5493_2710);
const Y1_H5: f64 = f64::from_bits(0xbf0c_b8fa_35c0_f11c);
const Y1_H6: f64 = f64::from_bits(0x3eb7_509d_2f88_8715);
const Y1_H7: f64 = f64::from_bits(0xbe5c_0f97_c848_873a);
const Y1_H8: f64 = f64::from_bits(0x3dfa_0d4e_bed6_6059);
const Y1_H9: f64 = f64::from_bits(0xbd93_3b1f_34a8_210f);
const Y1_H10: f64 = f64::from_bits(0x3d27_1eaa_0787_1598);
const Y1_H11: f64 = f64::from_bits(0xbcb7_136a_746d_c4eb);

// Fast Hankel coefficients in powers of w = 1 / (8*x)^2 (for x >= 38).
const H_P0: [f64; 7] = [
    f64::from_bits(0x3ff0_0000_0000_0000),
    f64::from_bits(0xc012_0000_0000_0000),
    f64::from_bits(0x407c_b600_0000_0000),
    f64::from_bits(0xc102_51ee_8000_0000),
    f64::from_bits(0x4198_4bd1_aa98_0000),
    f64::from_bits(0xc23b_8118_d37f_f700),
    f64::from_bits(0x42e7_bc2e_5772_9724),
];
const H_Q0: [f64; 6] = [
    f64::from_bits(0xbff0_0000_0000_0000),
    f64::from_bits(0x4042_c000_0000_0000),
    f64::from_bits(0xc0bd_11e0_0000_0000),
    f64::from_bits(0x414b_a4c5_9800_0000),
    f64::from_bits(0xc1e8_616a_64f6_c000),
    f64::from_bits(0x4291_3aaf_ea4e_5774),
];
const H_P1: [f64; 7] = [
    f64::from_bits(0x3ff0_0000_0000_0000),
    f64::from_bits(0x401e_0000_0000_0000),
    f64::from_bits(0xc082_7500_0000_0000),
    f64::from_bits(0x4105_a6a5_8000_0000),
    f64::from_bits(0xc19b_8920_d268_0000),
    f64::from_bits(0x423e_6643_dc4a_1100),
    f64::from_bits(0xc2e9_cc8b_6a2e_a449),
];
const H_Q1: [f64; 6] = [
    f64::from_bits(0x4008_0000_0000_0000),
    f64::from_bits(0xc04a_4000_0000_0000),
    f64::from_bits(0x40c1_c3d0_0000_0000),
    f64::from_bits(0xc14f_e581_8800_0000),
    f64::from_bits(0x41eb_3fb3_258c_4000),
    f64::from_bits(0xc292_dec0_ab49_9cbc),
];

/// Ziv rounding-boundary check: returns true if every value in `[y - err, y + err]`
/// rounds to `y` under the active IEEE 754 rounding mode.
#[inline(always)]
fn ziv_ok(y: f64, err: f64) -> bool {
    (y + err) == (y - err)
}

// ---- Triple-double arithmetic (~158 bits, cold fallback for root cancellation) ----

type Td = (f64, f64, f64);

/// Exact 3-term sum `a + b = s + e1 + e2` in ALL four IEEE 754 rounding modes
/// (unlike Knuth's `two_sum`, which loses precision in directed rounding when
/// `|b| < ulp(a)` and `a + b` rounds away from `a`).
#[inline(always)]
fn td_two_sum(a: f64, b: f64) -> (f64, f64, f64) {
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
fn td_renorm(a: f64, b: f64, c: f64) -> Td {
    let (s, e1, e1b) = td_two_sum(a, b);
    let (s2, e2, e2b) = td_two_sum(e1, c + e1b);
    let (h, m, mb) = td_two_sum(s, s2);
    let (m, l, _) = td_two_sum(m, e2 + e2b + mb);
    (h, m, l)
}

#[inline(always)]
fn td_add(a: Td, b: Td) -> Td {
    let (s0, e0, e0b) = td_two_sum(a.0, b.0);
    let (s1, e1, e1b) = td_two_sum(a.1, b.1);
    let (s2, _, _) = td_two_sum(a.2, b.2);
    let (t1, e2, e2b) = td_two_sum(s1, e0);
    let t2 = s2 + e1 + e2 + e0b + e1b + e2b;
    td_renorm(s0, t1, t2)
}

#[inline(always)]
fn td_sub(a: Td, b: Td) -> Td {
    td_add(a, (-b.0, -b.1, -b.2))
}

/// Exact `a * b - p` for `p = a * b`, used only in cold triple-double paths so
/// `soft-fma` achieves full ~158-bit precision (unlike `mul_err::<false>`'s 26/27 split).
#[inline(always)]
fn exact_mul_err<const HW: bool>(a: f64, b: f64, p: f64) -> f64 {
    if HW {
        mul_err::<true>(a, b, p)
    } else {
        super::fma(a, b, -p)
    }
}

#[inline(always)]
fn td_mul<const HW: bool>(a: Td, b: Td) -> Td {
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
fn td_mul_f64<const HW: bool>(a: Td, b: f64) -> Td {
    let p0 = a.0 * b;
    let e0 = exact_mul_err::<HW>(a.0, b, p0);
    let p1 = a.1 * b;
    let e1 = exact_mul_err::<HW>(a.1, b, p1);
    let (m, c, cb) = td_two_sum(e0, p1);
    td_renorm(p0, m, c + cb + e1 + a.2 * b)
}

#[inline(always)]
fn td_div_f64<const HW: bool>(a: Td, b: f64) -> Td {
    let q0 = a.0 / b;
    let r1 = td_sub(a, td_mul_f64::<HW>((q0, 0.0, 0.0), b));
    let q1 = r1.0 / b;
    let r2 = td_sub(r1, td_mul_f64::<HW>((q1, 0.0, 0.0), b));
    let q2 = r2.0 / b;
    td_renorm(q0, q1, q2)
}

#[inline(always)]
fn td_div<const HW: bool>(a: Td, b: Td) -> Td {
    let q0 = a.0 / b.0;
    let r1 = td_sub(a, td_mul_f64::<HW>(b, q0));
    let q1 = r1.0 / b.0;
    let r2 = td_sub(r1, td_mul_f64::<HW>(b, q1));
    let q2 = r2.0 / b.0;
    td_renorm(q0, q1, q2)
}

#[inline(always)]
fn td_sqrt<const HW: bool>(x: f64) -> Td {
    let (xs, scale) = if x > TWO_POW_500 {
        (x * TWO_POW_NEG_512, TWO_POW_256)
    } else if x < TWO_POW_NEG_500 {
        (x * TWO_POW_512, TWO_POW_NEG_256)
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

#[cold]
#[inline(never)]
fn sincos_shifted_td<const HW: bool>(x: f64, k_shift: usize) -> (Td, Td) {
    let (k, f_td) = reduce_ph_frac_td(x);
    let k_s = k.wrapping_add(k_shift) & 127;
    // Nearest quadrant (multiples of 32 steps = pi/2).
    let q = ((k_s + 16) >> 5) & 3;
    let rem_k = (((k_s as i32) - (q as i32) * 32 + 64).rem_euclid(128)) - 64;
    let steps = td_add((f64::from(rem_k), 0.0, 0.0), f_td);
    let r = td_mul::<HW>(steps, PI_OVER_64_TD);
    // |r| <= 16.5 * pi/64 < 0.81 -> 18 terms of sin/cos series reach < 2^-165.
    let neg_r2 = {
        let r2 = td_mul::<HW>(r, r);
        (-r2.0, -r2.1, -r2.2)
    };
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
    }
    let neg = |v: Td| (-v.0, -v.1, -v.2);
    match q {
        0 => (s_sum, c_sum),
        1 => (c_sum, neg(s_sum)),
        2 => (neg(s_sum), neg(c_sum)),
        _ => (neg(c_sum), s_sum),
    }
}

#[cold]
#[inline(never)]
fn hankel_pq_td<const HW: bool>(mu: f64, x: f64) -> (Td, Td) {
    let inv_8x = td_div_f64::<HW>((0.125, 0.0, 0.0), x);
    let mut p: Td = (1.0, 0.0, 0.0);
    let mut q: Td = (0.0, 0.0, 0.0);
    let mut term: Td = (1.0, 0.0, 0.0);
    let mut prev_abs = f64::INFINITY;
    let mut m = 1u32;
    while m <= 64 {
        let odd = f64::from(2 * m - 1);
        let num = mu - odd * odd;
        let step = td_div_f64::<HW>(td_mul_f64::<HW>(inv_8x, num), f64::from(m));
        let next = td_mul::<HW>(term, step);
        let next_abs = next.0.abs();
        if next_abs > prev_abs {
            break;
        }
        term = next;
        prev_abs = next_abs;
        let signed = if ((m >> 1) & 1) != 0 {
            (-term.0, -term.1, -term.2)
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

#[cold]
#[inline(never)]
fn asymp_td<const HW: bool, const IS_Y: bool>(mu: f64, k_shift: usize, x: f64) -> (f64, f64) {
    let (sin_t, cos_t) = sincos_shifted_td::<HW>(x, k_shift);
    let amp = td_div::<HW>(SQRT_2_OVER_PI_TD, td_sqrt::<HW>(x));
    let phase = if x >= f64::from_bits(0x4a40_0000_0000_0000) * (1.0 + mu) {
        // x >= 2^165 * (1 + mu): Q = O((1+mu)/x) < 2^-165.
        if IS_Y { sin_t } else { cos_t }
    } else {
        let (p, q) = hankel_pq_td::<HW>(mu, x);
        if IS_Y {
            td_add(td_mul::<HW>(p, sin_t), td_mul::<HW>(q, cos_t))
        } else {
            td_sub(td_mul::<HW>(p, cos_t), td_mul::<HW>(q, sin_t))
        }
    };
    let r = td_mul::<HW>(amp, phase);
    (r.0, r.1 + r.2)
}

#[cold]
#[inline(never)]
fn ln_td<const HW: bool>(x: f64) -> Td {
    let (mut m, mut e) = frexp(x);
    if m < core::f64::consts::FRAC_1_SQRT_2 {
        m *= 2.0;
        e -= 1;
    }
    let num = td_sub((m, 0.0, 0.0), (1.0, 0.0, 0.0));
    let den = td_add((m, 0.0, 0.0), (1.0, 0.0, 0.0));
    let t = td_div::<HW>(num, den);
    let t2 = td_mul::<HW>(t, t);
    let mut sum: Td = (0.0, 0.0, 0.0);
    let mut pow = t;
    for k in (1u32..=45).step_by(2) {
        let term = td_div_f64::<HW>(pow, f64::from(k));
        sum = td_add(sum, term);
        if k < 45 {
            pow = td_mul::<HW>(pow, t2);
        }
    }
    let ln_m = (2.0 * sum.0, 2.0 * sum.1, 2.0 * sum.2);
    td_add(td_mul_f64::<HW>(LN2_TD, f64::from(e)), ln_m)
}

#[cold]
#[inline(never)]
fn j0_series_td<const HW: bool>(x: f64) -> (f64, f64) {
    let hx = 0.5 * x;
    let p = hx * hx;
    let pe = exact_mul_err::<HW>(hx, hx, p);
    let q_td: Td = (-p, -pe, 0.0);
    let mut term: Td = (1.0, 0.0, 0.0);
    let mut sum = term;
    let mut k = 1u32;
    while k < 120 {
        let kf = f64::from(k);
        term = td_mul::<HW>(term, q_td);
        term = td_div_f64::<HW>(term, kf * kf);
        sum = td_add(sum, term);
        if term.0.abs() <= sum.0.abs() * 1e-47 && k > 8 {
            break;
        }
        k += 1;
    }
    (sum.0, sum.1 + sum.2)
}

#[cold]
#[inline(never)]
fn j1_series_td<const HW: bool>(x: f64) -> (f64, f64) {
    let hx = 0.5 * x;
    let p = hx * hx;
    let pe = exact_mul_err::<HW>(hx, hx, p);
    let q_td: Td = (-p, -pe, 0.0);
    let mut term: Td = (hx, 0.0, 0.0);
    let mut sum = term;
    let mut k = 1u32;
    while k < 120 {
        let kf = f64::from(k);
        term = td_mul::<HW>(term, q_td);
        term = td_div_f64::<HW>(term, kf * (kf + 1.0));
        sum = td_add(sum, term);
        if term.0.abs() <= sum.0.abs() * 1e-47 && k > 8 {
            break;
        }
        k += 1;
    }
    (sum.0, sum.1 + sum.2)
}

#[cold]
#[inline(never)]
fn y0_series_td<const HW: bool>(x: f64) -> (f64, f64) {
    let hx = 0.5 * x;
    let p = hx * hx;
    let pe = exact_mul_err::<HW>(hx, hx, p);
    let q_td: Td = (-p, -pe, 0.0);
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
        if h_term.0.abs() <= (j0_sum.0.abs() + h_sum.0.abs()) * 1e-47 && k > 8 {
            break;
        }
        k += 1;
    }
    let log_x = ln_td::<HW>(x);
    let lhg = td_add(td_sub(log_x, LN2_TD), EULER_GAMMA_TD);
    let total = td_sub(td_mul::<HW>(lhg, j0_sum), h_sum);
    let res = td_mul::<HW>(TWO_OVER_PI_TD, total);
    (res.0, res.1 + res.2)
}

#[cold]
#[inline(never)]
fn y1_series_td<const HW: bool>(x: f64) -> (f64, f64) {
    let hx = 0.5 * x;
    let p = hx * hx;
    let pe = exact_mul_err::<HW>(hx, hx, p);
    let q_td: Td = (-p, -pe, 0.0);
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
        if h_term.0.abs() <= (j1_sum.0.abs() + h_sum.0.abs()) * 1e-47 && k > 8 {
            break;
        }
        k += 1;
    }
    let log_x = ln_td::<HW>(x);
    let lhg = td_add(td_sub(log_x, LN2_TD), EULER_GAMMA_TD);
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
    let q1 = a.0 / b.0;
    let r = dd_sub(a, dd_mul_f64::<HW>(b, q1));
    let q2 = r.0 / b.0;
    let r2 = dd_sub(r, dd_mul_f64::<HW>(b, q2));
    let q3 = r2.0 / b.0;
    let (s, e) = two_sum(q1, q2);
    dd_add((s, e), (q3, 0.0))
}

/// Overflow-safe double-double square root across the full positive `f64` range.
#[inline(always)]
fn dd_sqrt<const HW: bool>(x: f64) -> (f64, f64) {
    let (xs, scale) = if x > TWO_POW_500 {
        (x * TWO_POW_NEG_512, TWO_POW_256)
    } else if x < TWO_POW_NEG_500 {
        (x * TWO_POW_512, TWO_POW_NEG_256)
    } else {
        (x, 1.0)
    };
    let s = sqrt(xs);
    let s2 = s * s;
    let rem = (xs - s2) - mul_err::<HW>(s, s, s2);
    let corr = rem / (s + s);
    let (hi, lo) = two_sum(s, corr);
    (hi * scale, lo * scale)
}

/// Full ~105-bit double-double natural logarithm for positive finite `x`.
#[inline(never)]
fn ln_dd_106<const HW: bool>(x: f64) -> (f64, f64) {
    let (mut m, mut e) = frexp(x);
    if m < core::f64::consts::FRAC_1_SQRT_2 {
        m *= 2.0;
        e -= 1;
    }
    let num = two_sum(m, -1.0);
    let den = two_sum(m, 1.0);
    let t = dd_div::<HW>(num, den);
    let t2 = dd_mul::<HW>(t, t);
    let mut sum = (0.0, 0.0);
    let mut pow = t;
    for k in (1u32..=29).step_by(2) {
        let term = dd_div::<HW>(pow, (f64::from(k), 0.0));
        sum = dd_add(sum, term);
        if k < 29 {
            pow = dd_mul::<HW>(pow, t2);
        }
    }
    let ln_m = (2.0 * sum.0, 2.0 * sum.1);
    let e_ln2 = dd_mul_f64::<HW>(LN2_DD, f64::from(e));
    dd_add(e_ln2, ln_m)
}

// ---- Exact power-series kernels in double-double for |x| < 16 ----

#[inline(never)]
fn j0_series_dd<const HW: bool>(x: f64) -> (f64, f64) {
    let hx = 0.5 * x;
    let p = hx * hx;
    let pe = mul_err::<HW>(hx, hx, p);
    let q_dd = (-p, -pe);

    let mut term = (1.0, 0.0);
    let mut sum = term;
    let mut k = 1u32;
    while k < 64 {
        let kf = f64::from(k);
        term = dd_mul::<HW>(term, q_dd);
        term = dd_div::<HW>(term, (kf * kf, 0.0));
        sum = dd_add(sum, term);
        if term.0.abs() <= sum.0.abs() * 1e-31 {
            break;
        }
        k += 1;
    }
    sum
}

#[inline(never)]
fn j1_series_dd<const HW: bool>(x: f64) -> (f64, f64) {
    let hx = 0.5 * x;
    let p = hx * hx;
    let pe = mul_err::<HW>(hx, hx, p);
    let q_dd = (-p, -pe);

    let mut term = (hx, 0.0);
    let mut sum = term;
    let mut k = 1u32;
    while k < 64 {
        let kf = f64::from(k);
        term = dd_mul::<HW>(term, q_dd);
        term = dd_div::<HW>(term, (kf * (kf + 1.0), 0.0));
        sum = dd_add(sum, term);
        if term.0.abs() <= sum.0.abs() * 1e-31 {
            break;
        }
        k += 1;
    }
    sum
}

#[inline(never)]
fn y0_series_dd<const HW: bool>(x: f64) -> (f64, f64) {
    let hx = 0.5 * x;
    let p = hx * hx;
    let pe = mul_err::<HW>(hx, hx, p);
    let q_dd = (-p, -pe);

    let mut term = (1.0, 0.0);
    let mut j0_sum = term;
    let mut h_sum = (0.0, 0.0);
    let mut harm = (0.0, 0.0);
    let mut k = 1u32;
    while k < 64 {
        let kf = f64::from(k);
        harm = dd_add(harm, dd_div::<HW>((1.0, 0.0), (kf, 0.0)));
        term = dd_mul::<HW>(term, q_dd);
        term = dd_div::<HW>(term, (kf * kf, 0.0));
        j0_sum = dd_add(j0_sum, term);
        let h_term = dd_mul::<HW>(term, harm);
        h_sum = dd_add(h_sum, h_term);
        if h_term.0.abs() <= (j0_sum.0.abs() + h_sum.0.abs()) * 1e-31 && k >= 4 {
            break;
        }
        k += 1;
    }

    let log_x = ln_dd_106::<HW>(x);
    let log_half_x_gamma = dd_add(dd_sub(log_x, LN2_DD), EULER_GAMMA_DD);
    let total = dd_sub(dd_mul::<HW>(log_half_x_gamma, j0_sum), h_sum);
    dd_mul::<HW>(TWO_OVER_PI_DD, total)
}

#[inline(never)]
fn y1_series_dd<const HW: bool>(x: f64) -> (f64, f64) {
    let hx = 0.5 * x;
    let p = hx * hx;
    let pe = mul_err::<HW>(hx, hx, p);
    let q_dd = (-p, -pe);

    let mut term = (hx, 0.0);
    let mut j1_sum = term;
    let mut harm_kp1 = (1.0, 0.0);
    let mut h_sum = term;
    let mut k = 1u32;
    while k < 64 {
        let kf = f64::from(k);
        let kp1 = kf + 1.0;
        let harm_k = harm_kp1;
        harm_kp1 = dd_add(harm_kp1, dd_div::<HW>((1.0, 0.0), (kp1, 0.0)));
        term = dd_mul::<HW>(term, q_dd);
        term = dd_div::<HW>(term, (kf * kp1, 0.0));
        j1_sum = dd_add(j1_sum, term);
        let h_term = dd_mul::<HW>(term, dd_add(harm_k, harm_kp1));
        h_sum = dd_add(h_sum, h_term);
        if h_term.0.abs() <= (j1_sum.0.abs() + h_sum.0.abs()) * 1e-31 && k >= 4 {
            break;
        }
        k += 1;
    }

    let log_x = ln_dd_106::<HW>(x);
    let log_half_x_gamma = dd_add(dd_sub(log_x, LN2_DD), EULER_GAMMA_DD);
    let inv_x = dd_div::<HW>((1.0, 0.0), (x, 0.0));
    let half_h = (0.5 * h_sum.0, 0.5 * h_sum.1);
    let total = dd_sub(
        dd_sub(dd_mul::<HW>(log_half_x_gamma, j1_sum), inv_x),
        half_h,
    );
    dd_mul::<HW>(TWO_OVER_PI_DD, total)
}

// ---- Double-double Hankel asymptotic expansion for x >= 38 ----

/// Evaluate Hankel `(P_nu(x), Q_nu(x))` in double-double for arbitrary `mu = 4*nu^2`.
#[inline(always)]
fn hankel_pq_dd_mu<const HW: bool>(mu: f64, x: f64) -> ((f64, f64), (f64, f64)) {
    let inv_8x = dd_div::<HW>((0.125, 0.0), (x, 0.0));
    let mut p = (1.0, 0.0);
    let mut q = (0.0, 0.0);
    let mut term = (1.0, 0.0);
    let mut prev_abs = f64::INFINITY;
    let mut m = 1u32;
    while m <= 48 {
        let odd = f64::from(2 * m - 1);
        let num = mu - odd * odd;
        let step = dd_div::<HW>(dd_mul_f64::<HW>(inv_8x, num), (f64::from(m), 0.0));
        let next = dd_mul::<HW>(term, step);
        let next_abs = next.0.abs();
        if next_abs > prev_abs {
            break;
        }
        term = next;
        prev_abs = next_abs;
        let signed = if ((m >> 1) & 1) != 0 {
            (-term.0, -term.1)
        } else {
            term
        };
        if (m & 1) == 0 {
            p = dd_add(p, signed);
        } else {
            q = dd_add(q, signed);
        }
        if next_abs <= 1e-32 {
            break;
        }
        m += 1;
    }
    (p, q)
}

/// Evaluate `J_nu(x)` or `Y_nu(x)` in double-double for asymptotic `x`,
/// falling back to 158-bit triple-double when `|phase| < 1e-8` (root cancellation).
#[inline(always)]
fn asymp_dd<const HW: bool, const IS_Y: bool>(mu: f64, k_shift: usize, x: f64) -> (f64, f64) {
    let (sin_t, cos_t) = reduce_and_sincos_shifted_dd::<HW>(x, k_shift);
    let amp = dd_div::<HW>(SQRT_2_OVER_PI_DD, dd_sqrt::<HW>(x));
    let phase = if x >= f64::from_bits(0x4700_0000_0000_0000) * (1.0 + mu) {
        if IS_Y { sin_t } else { cos_t }
    } else {
        let (p, q) = hankel_pq_dd_mu::<HW>(mu, x);
        if IS_Y {
            dd_add(dd_mul::<HW>(p, sin_t), dd_mul::<HW>(q, cos_t))
        } else {
            dd_sub(dd_mul::<HW>(p, cos_t), dd_mul::<HW>(q, sin_t))
        }
    };
    if phase.0.abs() < 1e-8 {
        return asymp_td::<HW, IS_Y>(mu, k_shift, x);
    }
    dd_mul::<HW>(amp, phase)
}

#[inline(always)]
fn j0_dd<const HW: bool>(x: f64) -> (f64, f64) {
    if x < 16.0 {
        let r = j0_series_dd::<HW>(x);
        if r.0.abs() < 1e-6 {
            return j0_series_td::<HW>(x);
        }
        r
    } else if x < 38.0 {
        j0_series_td::<HW>(x)
    } else {
        asymp_dd::<HW, false>(0.0, 112, x)
    }
}

#[inline(always)]
fn y0_dd<const HW: bool>(x: f64) -> (f64, f64) {
    if x < 16.0 {
        let r = y0_series_dd::<HW>(x);
        if r.0.abs() < 1e-6 {
            return y0_series_td::<HW>(x);
        }
        r
    } else if x < 38.0 {
        y0_series_td::<HW>(x)
    } else {
        asymp_dd::<HW, true>(0.0, 112, x)
    }
}

#[inline(always)]
fn j1_dd<const HW: bool>(x: f64) -> (f64, f64) {
    if x < 16.0 {
        let r = j1_series_dd::<HW>(x);
        if r.0.abs() < 1e-6 && x > 1e-5 {
            return j1_series_td::<HW>(x);
        }
        r
    } else if x < 38.0 {
        j1_series_td::<HW>(x)
    } else {
        asymp_dd::<HW, false>(4.0, 80, x)
    }
}

#[inline(always)]
fn y1_dd<const HW: bool>(x: f64) -> (f64, f64) {
    if x < 16.0 {
        let r = y1_series_dd::<HW>(x);
        if r.0.abs() < 1e-6 {
            return y1_series_td::<HW>(x);
        }
        r
    } else if x < 38.0 {
        y1_series_td::<HW>(x)
    } else {
        asymp_dd::<HW, true>(4.0, 80, x)
    }
}

// ---- Fast Ziv-guarded f64 paths for |x| <= 2 and |x| >= 38 ----

#[inline(always)]
fn eval_j0_fast_poly<const HW: bool>(t: f64) -> f64 {
    let p = mla::<HW>(t, J0_C12, J0_C11);
    let p = mla::<HW>(t, p, J0_C10);
    let p = mla::<HW>(t, p, J0_C9);
    let p = mla::<HW>(t, p, J0_C8);
    let p = mla::<HW>(t, p, J0_C7);
    let p = mla::<HW>(t, p, J0_C6);
    let p = mla::<HW>(t, p, J0_C5);
    let p = mla::<HW>(t, p, J0_C4);
    let p = mla::<HW>(t, p, J0_C3);
    mla::<HW>(t, p, J0_C2)
}

#[inline(always)]
fn eval_j1_fast_poly<const HW: bool>(t: f64) -> f64 {
    let p = mla::<HW>(t, J1_C11, J1_C10);
    let p = mla::<HW>(t, p, J1_C9);
    let p = mla::<HW>(t, p, J1_C8);
    let p = mla::<HW>(t, p, J1_C7);
    let p = mla::<HW>(t, p, J1_C6);
    let p = mla::<HW>(t, p, J1_C5);
    let p = mla::<HW>(t, p, J1_C4);
    let p = mla::<HW>(t, p, J1_C3);
    let p = mla::<HW>(t, p, J1_C2);
    mla::<HW>(t, p, J1_C1)
}

#[inline(always)]
fn eval_hankel_fast<const HW: bool>(x: f64, cp: &[f64; 7], cq: &[f64; 6]) -> (f64, f64) {
    let inv_8x = 0.125 / x;
    let w = inv_8x * inv_8x;
    let p = mla::<HW>(w, cp[6], cp[5]);
    let p = mla::<HW>(w, p, cp[4]);
    let p = mla::<HW>(w, p, cp[3]);
    let p = mla::<HW>(w, p, cp[2]);
    let p = mla::<HW>(w, p, cp[1]);
    let p = mla::<HW>(w, p, cp[0]);

    let q = mla::<HW>(w, cq[5], cq[4]);
    let q = mla::<HW>(w, q, cq[3]);
    let q = mla::<HW>(w, q, cq[2]);
    let q = mla::<HW>(w, q, cq[1]);
    let q = mla::<HW>(w, q, cq[0]);
    (p, inv_8x * q)
}

#[inline(always)]
fn asymp_fast_try<const HW: bool, const IS_Y: bool>(
    x: f64,
    k_shift: usize,
    cp: &[f64; 7],
    cq: &[f64; 6],
) -> Option<f64> {
    let (sin_t, cos_t) = reduce_and_sincos_shifted_dd::<HW>(x, k_shift);
    let (p, q) = if x >= f64::from_bits(0x4700_0000_0000_0000) {
        (1.0, 0.0)
    } else {
        eval_hankel_fast::<HW>(x, cp, cq)
    };
    let phase = if IS_Y {
        mla::<HW>(p, sin_t.0, q * cos_t.0)
    } else {
        mla::<HW>(p, cos_t.0, -q * sin_t.0)
    };
    let amp = SQRT_2_OVER_PI_DD.0 / sqrt(x);
    let y = amp * phase;
    let mag = amp * (p.abs() + q.abs());
    let err = 1e-13 * mag;
    if ziv_ok(y, err) { Some(y) } else { None }
}

// ---- Public entry points: j0, y0, j1, y1, jn, yn ----

#[inline(always)]
fn j0_impl<const HW: bool>(x: f64) -> f64 {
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
    if ax < 0x3e30_0000_0000_0000 {
        // |x| < 2^-28: J_0(x) = 1 - x^2/4 + ..., strictly below 1.0.
        return round_tiny(1.0, -1.0);
    }
    let ax_f = f64::from_bits(ax);
    if ax <= 0x4000_0000_0000_0000 {
        // |x| <= 2.0: fast Taylor polynomial with Ziv rounding-boundary check.
        let hx = 0.5 * ax_f;
        let t = hx * hx;
        let p = eval_j0_fast_poly::<HW>(t);
        let y = (1.0 - t) + t * t * p;
        if ziv_ok(y, 1e-14) {
            return y;
        }
    } else if ax >= 0x4043_0000_0000_0000 {
        // |x| >= 38.0: fast Hankel asymptotic with Ziv check.
        if let Some(y) = asymp_fast_try::<HW, false>(ax_f, 112, &H_P0, &H_Q0) {
            return y;
        }
    }
    let (hi, lo) = j0_dd::<HW>(ax_f);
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
#[inline]
pub fn j0(x: f64) -> f64 {
    dispatch_fma!(j0_impl, j0_fma, x)
}

#[inline(always)]
fn y0_impl<const HW: bool>(x: f64) -> f64 {
    let bits = x.to_bits();
    let ax = bits & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax == EXP_MASK {
            return if bits >> 63 != 0 { domain_nan(x) } else { 0.0 };
        }
        return x + x;
    }
    if ax == 0 {
        return div_by_zero(-1.0);
    }
    if bits >> 63 != 0 {
        return domain_nan(x);
    }
    if ax < 0x3c90_0000_0000_0000 {
        // x < 2^-54: J_0(x) = 1 + O(x^2), h_sum = O(x^2).
        let log_x = ln_dd_106::<HW>(x);
        let lhg = dd_add(dd_sub(log_x, LN2_DD), EULER_GAMMA_DD);
        let (hi, lo) = dd_mul::<HW>(TWO_OVER_PI_DD, lhg);
        return hi + lo;
    }
    if ax <= 0x4000_0000_0000_0000 {
        // 2^-54 <= x <= 2.0: fast Taylor + ln(x) with Ziv check (catches root at 0.893577).
        let hx = 0.5 * x;
        let t = hx * hx;
        let j0_v = (1.0 - t) + t * t * eval_j0_fast_poly::<HW>(t);
        let hs = mla::<HW>(t, Y0_H12, Y0_H11);
        let hs = mla::<HW>(t, hs, Y0_H10);
        let hs = mla::<HW>(t, hs, Y0_H9);
        let hs = mla::<HW>(t, hs, Y0_H8);
        let hs = mla::<HW>(t, hs, Y0_H7);
        let hs = mla::<HW>(t, hs, Y0_H6);
        let hs = mla::<HW>(t, hs, Y0_H5);
        let hs = mla::<HW>(t, hs, Y0_H4);
        let hs = mla::<HW>(t, hs, Y0_H3);
        let hs = mla::<HW>(t, hs, Y0_H2);
        let hs = t * mla::<HW>(t, hs, Y0_H1);
        let lhg = (ln(x) - LN2_DD.0) + EULER_GAMMA_DD.0;
        let t1 = lhg * j0_v;
        let y = TWO_OVER_PI_DD.0 * (t1 - hs);
        let err = 1e-13 * (t1.abs() + hs.abs() + 1.0);
        if ziv_ok(y, err) {
            return y;
        }
    } else if ax >= 0x4043_0000_0000_0000 {
        if let Some(y) = asymp_fast_try::<HW, true>(x, 112, &H_P0, &H_Q0) {
            return y;
        }
    }
    let (hi, lo) = y0_dd::<HW>(x);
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
#[inline]
pub fn y0(x: f64) -> f64 {
    dispatch_fma!(y0_impl, y0_fma, x)
}

#[inline(always)]
fn j1_impl<const HW: bool>(x: f64) -> f64 {
    let bits = x.to_bits();
    let ax = bits & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax == EXP_MASK {
            return 0.0;
        }
        return x + x;
    }
    if ax == 0 {
        return x;
    }
    if ax < 0x3e30_0000_0000_0000 {
        // |x| < 2^-28: J_1(x) = x/2 * (1 - x^2/8 + ...), magnitude strictly below |x|/2.
        let half = 0.5 * x;
        if half == 0.0 {
            return super::underflow(bits >> 63 != 0);
        }
        return round_tiny(half, -half);
    }
    let neg = bits >> 63 != 0;
    let ax_f = f64::from_bits(ax);
    if ax <= 0x4000_0000_0000_0000 {
        let hx = 0.5 * x;
        let t = hx * hx;
        let y = hx * (1.0 + t * eval_j1_fast_poly::<HW>(t));
        if ziv_ok(y, 1e-14 * hx.abs()) {
            return y;
        }
    } else if ax >= 0x4043_0000_0000_0000 {
        if let Some(y) = asymp_fast_try::<HW, false>(ax_f, 80, &H_P1, &H_Q1) {
            // Re-check Ziv on signed value so directed rounding direction matches.
            let ys = if neg { -y } else { y };
            let err = 1e-13 * (SQRT_2_OVER_PI_DD.0 / sqrt(ax_f));
            if ziv_ok(ys, err) {
                return ys;
            }
        }
    }
    let (hi, lo) = j1_dd::<HW>(ax_f);
    let (hi, lo) = if neg { (-hi, -lo) } else { (hi, lo) };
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
#[inline]
pub fn j1(x: f64) -> f64 {
    dispatch_fma!(j1_impl, j1_fma, x)
}

#[inline(always)]
fn y1_signed_impl<const HW: bool>(x: f64, negate: bool) -> f64 {
    let bits = x.to_bits();
    let ax = bits & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax == EXP_MASK {
            return if bits >> 63 != 0 { domain_nan(x) } else { 0.0 };
        }
        return x + x;
    }
    if ax == 0 {
        return div_by_zero(if negate { 1.0 } else { -1.0 });
    }
    if bits >> 63 != 0 {
        return domain_nan(x);
    }
    if ax < 0x3c90_0000_0000_0000 {
        // x < 2^-54: Y_1(x) = -2/(pi*x) * (1 + O(x^2 ln x)).
        // Scale x by 2^100 so dd_div never overflows split_26 in soft-fma for x ~ 1e-308.
        let xs = x * TWO_POW_100;
        let num = if negate {
            TWO_OVER_PI_DD
        } else {
            (-TWO_OVER_PI_DD.0, -TWO_OVER_PI_DD.1)
        };
        let q = dd_div::<HW>(num, (xs, 0.0));
        let hi_s = q.0 * TWO_POW_100;
        if !hi_s.is_finite() {
            return super::overflow(!negate);
        }
        return hi_s + q.1 * TWO_POW_100;
    }
    if !negate && ax <= 0x4000_0000_0000_0000 {
        let hx = 0.5 * x;
        let t = hx * hx;
        let j1_v = hx * (1.0 + t * eval_j1_fast_poly::<HW>(t));
        let hs = mla::<HW>(t, Y1_H11, Y1_H10);
        let hs = mla::<HW>(t, hs, Y1_H9);
        let hs = mla::<HW>(t, hs, Y1_H8);
        let hs = mla::<HW>(t, hs, Y1_H7);
        let hs = mla::<HW>(t, hs, Y1_H6);
        let hs = mla::<HW>(t, hs, Y1_H5);
        let hs = mla::<HW>(t, hs, Y1_H4);
        let hs = mla::<HW>(t, hs, Y1_H3);
        let hs = mla::<HW>(t, hs, Y1_H2);
        let hs = mla::<HW>(t, hs, Y1_H1);
        let hs = 0.5 * hx * mla::<HW>(t, hs, Y1_H0);
        let lhg = (ln(x) - LN2_DD.0) + EULER_GAMMA_DD.0;
        let t1 = lhg * j1_v;
        let inv_x = 1.0 / x;
        let y = TWO_OVER_PI_DD.0 * ((t1 - inv_x) - hs);
        let err = 1e-13 * (t1.abs() + inv_x + hs.abs());
        if ziv_ok(y, err) {
            return y;
        }
    } else if !negate && ax >= 0x4043_0000_0000_0000 {
        if let Some(y) = asymp_fast_try::<HW, true>(x, 80, &H_P1, &H_Q1) {
            return y;
        }
    }
    let (hi, lo) = y1_dd::<HW>(x);
    let (hi, lo) = if negate { (-hi, -lo) } else { (hi, lo) };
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
#[inline]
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
    nf * (s - ln((1.0 + s) / r))
}

#[inline(always)]
fn apply_dd_sign(v: (f64, f64), neg: bool) -> (f64, f64) {
    if neg { (-v.0, -v.1) } else { v }
}

#[inline(always)]
fn jn_impl<const HW: bool>(n: i32, x: f64) -> f64 {
    let bits = x.to_bits();
    let ax = bits & !SIGN_BIT;
    if ax > EXP_MASK {
        return x + x;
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
    if ax == EXP_MASK {
        return 0.0;
    }
    if ax == 0 {
        return if sign_out { -0.0 } else { 0.0 };
    }

    let ax_f = f64::from_bits(ax);
    let nf = f64::from(n_abs);

    // O(1) Debye early-underflow check for large n > x:
    // J_n(x) < exp(debye_exponent(n, x)), so < -760 guarantees strict subnormal underflow (< 2^-1096).
    if n_abs > 64 && ax_f < nf && debye_exponent(nf, ax_f) < -760.0 {
        return super::underflow(sign_out);
    }

    // Small x < 1: power series in double-double.
    if ax_f < 1.0 {
        let mut term = (1.0, 0.0);
        let half = (0.5 * ax_f, 0.0);
        for i in 1..=n_abs {
            term = dd_mul::<HW>(term, half);
            term = dd_div::<HW>(term, (f64::from(i), 0.0));
            if term.0 == 0.0 {
                return super::underflow(sign_out);
            }
        }
        let mut sum = term;
        let hx = 0.5 * ax_f;
        let q = -hx * hx;
        let qe = -mul_err::<HW>(hx, hx, -q);
        let q_dd = (q, qe);
        let mut k = 1u32;
        while k < 64 {
            let denom = f64::from(k) * (nf + f64::from(k));
            term = dd_mul::<HW>(term, q_dd);
            term = dd_div::<HW>(term, (denom, 0.0));
            sum = dd_add(sum, term);
            if term.0.abs() <= sum.0.abs() * 1e-31 {
                break;
            }
            k += 1;
        }
        let (hi, lo) = apply_dd_sign(sum, sign_out);
        let out = hi + lo;
        if out == 0.0 {
            return super::underflow(sign_out);
        }
        return out;
    }

    // Asymptotic O(1) path when x >= 38 and x >> n^2 (Hankel converges rapidly in <= 32 terms),
    // or x >= 2^302 (leading term exact to >106 bits for all i32 orders).
    if ax >= 0x52d0_0000_0000_0000 || (ax_f >= 38.0 && ax_f > 16.0 * nf * nf) {
        let shift = (128u32.wrapping_sub((32 * (n_abs & 3) + 16) & 127)) as usize;
        let mu = 4.0 * nf * nf;
        let (hi, lo) = apply_dd_sign(asymp_dd::<HW, false>(mu, shift, ax_f), sign_out);
        return hi + lo;
    }

    if nf <= ax_f {
        // Stable forward recurrence in double-double.
        let inv_x = dd_div::<HW>((2.0, 0.0), (ax_f, 0.0));
        let mut a = j0_dd::<HW>(ax_f);
        let mut b = j1_dd::<HW>(ax_f);
        for i in 1..n_abs {
            let factor = dd_mul_f64::<HW>(inv_x, f64::from(i));
            let next = dd_sub(dd_mul::<HW>(b, factor), a);
            a = b;
            b = next;
        }
        let (hi, lo) = apply_dd_sign(b, sign_out);
        hi + lo
    } else {
        // Miller's backward recurrence for n > x in double-double.
        let w = 2.0 * nf / ax_f;
        let h = 2.0 / ax_f;
        let mut z = w + h;
        let mut q0 = w;
        let mut q1 = w * z - 1.0;
        let mut k = 1u32;
        while q1 < 1.0e32 {
            k += 1;
            z += h;
            let tmp = z * q1 - q0;
            q0 = q1;
            q1 = tmp;
        }

        // Continued fraction for J_{n+1}(x) / J_n(x) in double-double.
        let inv_x = dd_div::<HW>((2.0, 0.0), (ax_f, 0.0));
        let mut t = (0.0, 0.0);
        for i in (0..=k).rev() {
            let d = dd_sub(dd_mul_f64::<HW>(inv_x, nf + f64::from(i)), t);
            t = dd_div::<HW>((1.0, 0.0), d);
        }

        let mut a = t;
        let mut b = (1.0, 0.0);
        let mut scale_exp = 0i32;

        for i in (1..n_abs).rev() {
            let factor = dd_mul_f64::<HW>(inv_x, f64::from(i));
            let next = dd_sub(dd_mul::<HW>(b, factor), a);
            a = b;
            b = next;
            if b.0.abs() > TWO_POW_500 {
                a = (a.0 * TWO_POW_NEG_500, a.1 * TWO_POW_NEG_500);
                b = (b.0 * TWO_POW_NEG_500, b.1 * TWO_POW_NEG_500);
                scale_exp += 500;
                if scale_exp > 1200 {
                    return super::underflow(sign_out);
                }
            }
        }
        let z0 = j0_dd::<HW>(ax_f);
        let w0 = j1_dd::<HW>(ax_f);
        let ratio = if z0.0.abs() >= w0.0.abs() {
            dd_div::<HW>(dd_mul::<HW>(t, z0), b)
        } else {
            dd_div::<HW>(dd_mul::<HW>(t, w0), a)
        };
        let (hi, lo) = apply_dd_sign(ratio, sign_out);
        let mut out = if scale_exp != 0 {
            let s_hi = scalbn(hi, -scale_exp);
            let s_lo = scalbn(lo, -scale_exp);
            s_hi + s_lo
        } else {
            hi + lo
        };
        if out == 0.0 {
            out = super::underflow(sign_out);
        }
        out
    }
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
#[inline]
pub fn jn(n: i32, x: f64) -> f64 {
    dispatch_fma!(jn_impl, jn_fma, n, x)
}

#[inline(always)]
fn yn_impl<const HW: bool>(n: i32, x: f64) -> f64 {
    let bits = x.to_bits();
    let ax = bits & !SIGN_BIT;
    if ax > EXP_MASK {
        return x + x;
    }
    if ax == 0 {
        let pos_inf = n < 0 && (n.unsigned_abs() & 1 != 0);
        return div_by_zero(if pos_inf { 1.0 } else { -1.0 });
    }
    if bits >> 63 != 0 {
        return domain_nan(x);
    }
    if ax == EXP_MASK {
        return 0.0;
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

    // O(1) Debye early-overflow check for large n > x:
    // |Y_n(x)| ~ exp(-debye_exponent(n, x)), so < -730 guarantees strict overflow (> 2^1053).
    if n_abs > 64 && x < nf && debye_exponent(nf, x) < -730.0 {
        return super::overflow(!sign_out);
    }

    // Asymptotic O(1) path when x >= 2^302 or (x >= 38 and x > 16*n^2).
    if ax >= 0x52d0_0000_0000_0000 || (x >= 38.0 && x > 16.0 * nf * nf) {
        let shift = (128u32.wrapping_sub((32 * (n_abs & 3) + 16) & 127)) as usize;
        let mu = 4.0 * nf * nf;
        let (hi, lo) = apply_dd_sign(asymp_dd::<HW, true>(mu, shift, x), sign_out);
        return hi + lo;
    }

    // Forward recurrence in double-double (numerically stable for Y_n).
    let inv_x = dd_div::<HW>((2.0, 0.0), (x, 0.0));
    let mut a = y0_dd::<HW>(x);
    let mut b = y1_dd::<HW>(x);
    if !b.0.is_finite() {
        return super::overflow(!sign_out);
    }
    for i in 1..n_abs {
        let prev_neg = b.0 < 0.0;
        let factor = dd_mul_f64::<HW>(inv_x, f64::from(i));
        let next = dd_sub(dd_mul::<HW>(b, factor), a);
        a = b;
        b = next;
        if !b.0.is_finite() {
            return super::overflow(prev_neg ^ sign_out);
        }
    }
    let (hi, lo) = apply_dd_sign(b, sign_out);
    let out = hi + lo;
    if !out.is_finite() {
        return super::overflow(hi < 0.0);
    }
    out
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
#[inline]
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
        assert_eq!(j1(f64::NEG_INFINITY).to_bits(), 0.0f64.to_bits());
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
    }
}
