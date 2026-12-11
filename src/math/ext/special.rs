//! 192-bit `ExtFloat` special functions: `erf`, `erfc`, `lgamma_r`, `tgamma`,
//! and Bessel functions `j0`, `j1`, `jn`, `y0`, `y1`, `yn`.

use super::ExtFloat;
use super::data::{
    EULER_GAMMA, LN_SQRT_2PI, LN2, PI, SQRT_2_OVER_PI, SQRT_PI, STIRLING, TWO_OVER_PI,
};
use super::elem::{exp, ln, reduce_pio2, sincos};

// ---- Error functions ----

/// `erf(x)` for `x > 0` via all-positive series (for `x <= 6.5`) or `1 - erfc(x)`.
pub(crate) fn erf(x: ExtFloat) -> ExtFloat {
    if x.is_zero() {
        return ExtFloat::ZERO;
    }
    let sign = x.sign;
    let ax = x.abs();
    let mut r = if ax.to_f64_approx() <= 6.5 {
        erf_series(ax)
    } else {
        let ec = erfc_cf(ax);
        ExtFloat::ONE.sub(ec)
    };
    r.sign = sign;
    r
}

/// `erfc(x)` for finite `x` (caller handles extreme overflow/underflow).
pub(crate) fn erfc(x: ExtFloat) -> ExtFloat {
    if x.is_zero() {
        return ExtFloat::ONE;
    }
    if x.sign {
        return ExtFloat::TWO.sub(erfc(x.abs()));
    }
    if x.to_f64_approx() <= 6.5 {
        ExtFloat::ONE.sub(erf_series(x))
    } else {
        erfc_cf(x)
    }
}

/// All-positive Taylor series `erf(x) = (2/sqrt(pi)) * exp(-x^2) * sum_{k>=0} (2x^2)^k / (2k+1)!! * x`.
fn erf_series(x: ExtFloat) -> ExtFloat {
    let two_x2 = x.mul(x).ldexp(1);
    let mut term = x;
    let mut sum = x;
    let mut denom = 3u64;
    while denom < 600 {
        term = term.mul(two_x2).div_u64(denom);
        sum = sum.add(term);
        if term.is_zero() || sum.exp - term.exp > 195 {
            break;
        }
        denom += 2;
    }
    let coeff = ExtFloat::TWO.div(SQRT_PI).mul(exp(x.mul(x).neg()));
    coeff.mul(sum)
}

/// Lentz continued fraction for `erfc(x)` (`x > 6.5`):
/// `erfc(x) = exp(-x^2) / sqrt(pi) * 1 / (x + (1/2) / (x + 1 / (x + (3/2) / ...)))`.
fn erfc_cf(x: ExtFloat) -> ExtFloat {
    // Evaluate backwards from depth M = 180 (converges to >190 bits for x > 6.5).
    let mut cf = ExtFloat::ZERO;
    for k in (1u64..=180).rev() {
        // a_k = k / 2
        let a_k = ExtFloat::from_u64(k).ldexp(-1);
        cf = a_k.div(x.add(cf));
    }
    let frac = ExtFloat::ONE.div(x.add(cf));
    let scale = exp(x.mul(x).neg()).div(SQRT_PI);
    scale.mul(frac)
}

// ---- Gamma & lgamma ----

/// Stirling's asymptotic series for `ln(Gamma(z))` with `z >= 32` (error < 2^-196).
fn lgamma_stirling(z: ExtFloat) -> ExtFloat {
    let ln_z = ln(z);
    let main = z.sub(ExtFloat::HALF).mul(ln_z).sub(z).add(LN_SQRT_2PI);
    let inv_z = z.recip();
    let inv_z2 = inv_z.mul(inv_z);
    let mut pow = inv_z;
    let mut corr = ExtFloat::ZERO;
    for &c in &STIRLING {
        let term = c.mul(pow);
        corr = corr.add(term);
        if term.is_zero() || corr.exp - term.exp > 196 {
            break;
        }
        pow = pow.mul(inv_z2);
    }
    main.add(corr)
}

/// Positive `ln(Gamma(x))` for `x > 0`, shifting up to `z >= 32` when `x < 32`.
fn lgamma_pos(x: ExtFloat) -> ExtFloat {
    let xf = x.to_f64_approx();
    if xf >= 32.0 {
        return lgamma_stirling(x);
    }
    // Shift x up to z = x + k >= 32: ln(Gamma(x)) = ln(Gamma(x + k)) - ln(prod_{j=0}^{k-1} (x + j)).
    let k = (32 - (xf as i32)).max(1) as u64;
    let mut prod = ExtFloat::ONE;
    let mut cur = x;
    for _ in 0..k {
        prod = prod.mul(cur);
        cur = cur.add(ExtFloat::ONE);
    }
    lgamma_stirling(cur).sub(ln(prod))
}

/// `lgamma_r(x)` for finite non-pole `x`: returns `(ln|Gamma(x)|, signgam)`.
pub(crate) fn lgamma_r(x: ExtFloat) -> (ExtFloat, i32) {
    if x.exp < -100 {
        // |x| < 2^-100: Gamma(x) = (1/x) * (1 - gamma * x + O(x^2)), avoiding
        // 1 - |x| cancellation in the reflection formula for tiny negative x.
        let s = if x.sign { -1 } else { 1 };
        let v = ln(x.abs()).neg().sub(EULER_GAMMA.mul(x));
        return (v, s);
    }
    if !x.sign {
        return (lgamma_pos(x), 1);
    }
    // Negative non-integer: Gamma(x) = pi / (sin(pi * x) * Gamma(1 - x)).
    // Compute fractional distance from nearest integer so sin(pi * frac) has zero cancellation.
    let fl = x.floor();
    let fl_i = fl.trunc_to_i64();
    let signgam = if (fl_i & 1) != 0 { -1 } else { 1 };
    let frac = x.sub(fl); // in (0, 1)
    // sin(pi * frac) = sin(pi * min(frac, 1 - frac))
    let one_m_frac = ExtFloat::ONE.sub(frac);
    let small = if frac.cmp_abs(one_m_frac) == core::cmp::Ordering::Less {
        frac
    } else {
        one_m_frac
    };
    let (s, _) = sincos(PI.mul(small));
    let ln_pi_over_s = ln(PI.div(s.abs()));
    let lg_1mx = lgamma_pos(ExtFloat::ONE.sub(x));
    (ln_pi_over_s.sub(lg_1mx), signgam)
}

/// `tgamma(x)` for finite non-pole `x`.
pub(crate) fn tgamma(x: ExtFloat) -> ExtFloat {
    if x.exp < -100 {
        return x.recip().sub(EULER_GAMMA);
    }
    let (lg, s) = lgamma_r(x);
    let mut r = exp(lg);
    r.sign = s < 0;
    r
}

// ---- Bessel functions (192-bit ExtFloat) ----

fn j0_series(x: ExtFloat) -> ExtFloat {
    let hx = x.ldexp(-1);
    let q = hx.mul(hx).neg();
    let mut term = ExtFloat::ONE;
    let mut sum = ExtFloat::ONE;
    let mut k = 1u64;
    while k < 200 {
        term = term.mul(q).div_u64(k * k);
        sum = sum.add(term);
        if term.is_zero() || (sum.exp - term.exp > 195 && k > 10) {
            break;
        }
        k += 1;
    }
    sum
}

fn j1_series(x: ExtFloat) -> ExtFloat {
    let hx = x.ldexp(-1);
    let q = hx.mul(hx).neg();
    let mut term = hx;
    let mut sum = hx;
    let mut k = 1u64;
    while k < 200 {
        term = term.mul(q).div_u64(k * (k + 1));
        sum = sum.add(term);
        if term.is_zero() || (sum.exp - term.exp > 195 && k > 10) {
            break;
        }
        k += 1;
    }
    sum
}

fn y0_series(x: ExtFloat) -> ExtFloat {
    let hx = x.ldexp(-1);
    let q = hx.mul(hx).neg();
    let mut term = ExtFloat::ONE;
    let mut j0_sum = ExtFloat::ONE;
    let mut h_sum = ExtFloat::ZERO;
    let mut harm = ExtFloat::ZERO;
    let mut k = 1u64;
    while k < 200 {
        harm = harm.add(ExtFloat::ONE.div_u64(k));
        term = term.mul(q).div_u64(k * k);
        j0_sum = j0_sum.add(term);
        let h_term = term.mul(harm);
        h_sum = h_sum.add(h_term);
        let scale_exp = j0_sum.exp.max(h_sum.exp);
        if h_term.is_zero() || (scale_exp - h_term.exp > 195 && k > 10) {
            break;
        }
        k += 1;
    }
    let lhg = ln(x).sub(LN2).add(EULER_GAMMA);
    TWO_OVER_PI.mul(lhg.mul(j0_sum).sub(h_sum))
}

fn y1_series(x: ExtFloat) -> ExtFloat {
    let hx = x.ldexp(-1);
    let q = hx.mul(hx).neg();
    let mut term = hx;
    let mut j1_sum = hx;
    let mut harm_kp1 = ExtFloat::ONE;
    let mut h_sum = hx;
    let mut k = 1u64;
    while k < 200 {
        let harm_k = harm_kp1;
        harm_kp1 = harm_kp1.add(ExtFloat::ONE.div_u64(k + 1));
        term = term.mul(q).div_u64(k * (k + 1));
        j1_sum = j1_sum.add(term);
        let h_term = term.mul(harm_k.add(harm_kp1));
        h_sum = h_sum.add(h_term);
        let scale_exp = j1_sum.exp.max(h_sum.exp);
        if h_term.is_zero() || (scale_exp - h_term.exp > 195 && k > 10) {
            break;
        }
        k += 1;
    }
    let lhg = ln(x).sub(LN2).add(EULER_GAMMA);
    let total = lhg.mul(j1_sum).sub(x.recip()).sub(h_sum.ldexp(-1));
    TWO_OVER_PI.mul(total)
}

/// Evaluate asymptotic `J_nu(x)` or `Y_nu(x)` for `x >= 48` (and `x > 16 * nu^2`)
/// using 192-bit Hankel series and exact `reduce_pio2` phase reduction.
fn bessel_asymp(nu: u32, is_y: bool, x: ExtFloat) -> ExtFloat {
    let (q_raw, r_raw) = reduce_pio2(x);
    // theta = x - nu*pi/2 - pi/4 = (q_raw - nu) * (pi/2) + (r_raw - pi/4).
    let q_shift = ((q_raw as u32).wrapping_sub(nu)) & 3;
    let r_shift = r_raw.sub(PI.ldexp(-2));
    let (s0, c0) = sincos(r_shift);
    let (sin_t, cos_t) = match q_shift {
        0 => (s0, c0),
        1 => (c0, s0.neg()),
        2 => (s0.neg(), c0.neg()),
        _ => (c0.neg(), s0),
    };

    let amp = SQRT_2_OVER_PI.div(x.sqrt());
    let mu = ExtFloat::from_u64(4u64 * (nu as u64) * (nu as u64));

    let phase = if x.exp > 220 {
        if is_y { sin_t } else { cos_t }
    } else {
        let inv_8x = x.ldexp(3).recip();
        let mut p = ExtFloat::ONE;
        let mut q = ExtFloat::ZERO;
        let mut term = ExtFloat::ONE;
        let mut prev_exp = i32::MAX;
        let mut m = 1u64;
        while m <= 90 {
            let odd = 2 * m - 1;
            let num = mu.sub(ExtFloat::from_u64(odd * odd));
            let next = term.mul(inv_8x).mul(num).div_u64(m);
            if !next.is_zero() && next.exp > prev_exp {
                break;
            }
            term = next;
            prev_exp = if term.is_zero() { i32::MIN } else { term.exp };
            let signed = if ((m >> 1) & 1) != 0 {
                term.neg()
            } else {
                term
            };
            if (m & 1) == 0 {
                p = p.add(signed);
            } else {
                q = q.add(signed);
            }
            if term.is_zero() || term.exp < -195 {
                break;
            }
            m += 1;
        }
        if is_y {
            p.mul(sin_t).add(q.mul(cos_t))
        } else {
            p.mul(cos_t).sub(q.mul(sin_t))
        }
    };
    amp.mul(phase)
}

pub(crate) fn j0(x: ExtFloat) -> ExtFloat {
    let ax = x.abs();
    if ax.to_f64_approx() < 48.0 {
        j0_series(ax)
    } else {
        bessel_asymp(0, false, ax)
    }
}

pub(crate) fn j1(x: ExtFloat) -> ExtFloat {
    let sign = x.sign;
    let ax = x.abs();
    let mut r = if ax.to_f64_approx() < 48.0 {
        j1_series(ax)
    } else {
        bessel_asymp(1, false, ax)
    };
    r.sign ^= sign;
    r
}

pub(crate) fn y0(x: ExtFloat) -> ExtFloat {
    if x.to_f64_approx() < 48.0 {
        y0_series(x)
    } else {
        bessel_asymp(0, true, x)
    }
}

pub(crate) fn y1(x: ExtFloat) -> ExtFloat {
    if x.to_f64_approx() < 48.0 {
        y1_series(x)
    } else {
        bessel_asymp(1, true, x)
    }
}

pub(crate) fn jn(n: i32, x: ExtFloat) -> ExtFloat {
    if n == 0 {
        return j0(x);
    }
    let n_abs = n.unsigned_abs();
    let sign_out = ((n < 0) ^ x.sign) && (n_abs & 1 != 0);
    let ax = x.abs();
    if n_abs == 1 {
        let mut r = j1(ax);
        r.sign ^= sign_out;
        return r;
    }
    let nf = n_abs as f64;
    let xf = ax.to_f64_approx();
    if ax.exp < 0 {
        // |x| < 1: power series in 192-bit ExtFloat.
        let hx = ax.ldexp(-1);
        let mut term = ExtFloat::ONE;
        for i in 1..=n_abs {
            term = term.mul(hx).div_u64(i as u64);
            if term.exp < -17000 {
                let mut z = ExtFloat::ONE.ldexp(-17000);
                z.sign = sign_out;
                return z;
            }
        }
        let q = hx.mul(hx).neg();
        let mut sum = term;
        let mut k = 1u64;
        while k < 120 {
            let denom = k * (n_abs as u64 + k);
            term = term.mul(q).div_u64(denom);
            sum = sum.add(term);
            if term.is_zero() || sum.exp - term.exp > 195 {
                break;
            }
            k += 1;
        }
        sum.sign ^= sign_out;
        return sum;
    }
    if ax.exp >= 302 || (xf >= 48.0 && xf > 16.0 * nf * nf) {
        let mut r = bessel_asymp(n_abs, false, ax);
        r.sign ^= sign_out;
        return r;
    }
    let inv_2x = ExtFloat::TWO.div(ax);
    let mut res = if nf <= xf {
        // Stable forward recurrence.
        let mut a = j0(ax);
        let mut b = j1(ax);
        for i in 1..n_abs {
            let next = b.mul(inv_2x.mul_u64(i as u64)).sub(a);
            a = b;
            b = next;
        }
        b
    } else {
        // Miller's backward recurrence in 192-bit ExtFloat (unbounded exponent -> no rescaling needed!).
        let w = 2.0 * nf / xf;
        let h = 2.0 / xf;
        let mut z = w + h;
        let mut q0 = w;
        let mut q1 = w * z - 1.0;
        let mut k = 1u32;
        while q1 < 1.0e58 && k < 2000 {
            k += 1;
            z += h;
            let tmp = z * q1 - q0;
            q0 = q1;
            q1 = tmp;
        }
        let mut t = ExtFloat::ZERO;
        for i in (0..=k).rev() {
            let d = inv_2x.mul_u64((n_abs as u64) + (i as u64)).sub(t);
            t = d.recip();
        }
        let mut a = t;
        let mut b = ExtFloat::ONE;
        for i in (1..n_abs).rev() {
            let next = b.mul(inv_2x.mul_u64(i as u64)).sub(a);
            a = b;
            b = next;
            if b.exp > 17000 {
                let mut z = ExtFloat::ONE.ldexp(-17000);
                z.sign = sign_out;
                return z;
            }
        }
        let z0 = j0(ax);
        let w0 = j1(ax);
        if z0.cmp_abs(w0) != core::cmp::Ordering::Less {
            t.mul(z0).div(b)
        } else {
            t.mul(w0).div(a)
        }
    };
    res.sign ^= sign_out;
    res
}

pub(crate) fn yn(n: i32, x: ExtFloat) -> ExtFloat {
    if n == 0 {
        return y0(x);
    }
    let n_abs = n.unsigned_abs();
    let sign_out = n < 0 && (n_abs & 1 != 0);
    if n_abs == 1 {
        let mut r = y1(x);
        r.sign ^= sign_out;
        return r;
    }
    let nf = n_abs as f64;
    let xf = x.to_f64_approx();
    if x.exp >= 302 || (xf >= 48.0 && xf > 16.0 * nf * nf) {
        let mut r = bessel_asymp(n_abs, true, x);
        r.sign ^= sign_out;
        return r;
    }
    let inv_2x = ExtFloat::TWO.div(x);
    let mut a = y0(x);
    let mut b = y1(x);
    for i in 1..n_abs {
        let next = b.mul(inv_2x.mul_u64(i as u64)).sub(a);
        a = b;
        b = next;
        if b.exp > 17000 {
            let mut ovf = ExtFloat::ONE.ldexp(17000);
            ovf.sign = b.sign ^ sign_out;
            return ovf;
        }
    }
    b.sign ^= sign_out;
    b
}
