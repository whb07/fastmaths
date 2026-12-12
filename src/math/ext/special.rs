//! Special functions: `erf`, `erfc` (192-bit `ExtFloat`), and `lgamma_r`, `tgamma`,
//! Bessel `j0`, `j1`, `jn`, `y0`, `y1`, `yn`, evaluated in the multi-limb `Mp<N>`
//! arithmetic with a running absolute-error bound. A 192-bit evaluation whose
//! bound is too large relative to the result (near a zero of the function, where
//! the series or recurrences cancel) is redone at 512 bits (Ziv strategy).

use super::ExtFloat;
use super::data::{
    EULER_GAMMA_MP, INV_SQRT_PI, LN_SQRT_2PI_MP, SQRT_2_OVER_PI_MP, STIRLING_MP, TWO_OVER_PI_EXT,
};
use super::elem::exp;
use super::mp::{Mp, ln as mp_ln, pi as mp_pi, reduce_pio2, sincos as mp_sincos};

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
        term = term.mul(two_x2).div_small(denom);
        sum = sum.add(term);
        if term.is_zero() || sum.exp - term.exp > 195 {
            break;
        }
        denom += 2;
    }
    let coeff = INV_SQRT_PI.ldexp(1).mul(exp(two_x2.ldexp(-1).neg()));
    coeff.mul(sum)
}

/// Continued fraction for `erfc(x)` (`x > 6.5`):
/// `erfc(x) = exp(-x^2) / sqrt(pi) * 1 / (x + (1/2) / (x + 1 / (x + (3/2) / ...)))`.
fn erfc_cf(x: ExtFloat) -> ExtFloat {
    // Evaluated from the tail as a ratio p / q, `f -> x + a / f` becoming
    // `(p, q) -> (x p + a q, p)`: one division in all. Depth 180 converges
    // to beyond 190 bits for x > 6.5; from 16 on, 40 levels do (the tail
    // after M levels is below M! / (2 x^2)^M < 2^-200).
    let depth = if x.to_f64_approx() < 16.0 { 180 } else { 40 };
    let (mut p, mut q) = (x, ExtFloat::ONE);
    for k in (1..=depth).rev() {
        // a_k = k / 2
        let a_k = ExtFloat::from_u64(k).ldexp(-1);
        (p, q) = (x.mul(p).add(a_k.mul(q)), p);
    }
    exp(x.mul(x).neg()).mul(INV_SQRT_PI).mul(q).div(p)
}

// ---- Ziv driver ----

/// Whether `v`, with absolute error at most `2^err`, determines a `prec`-bit result.
#[inline]
fn good<const N: usize>(v: &Mp<N>, err: i32, prec: u32) -> bool {
    !v.is_zero() && v.exp - err >= prec as i32 + 12
}

/// Evaluate `$f::<3>` and fall back to `$f::<8>` when its error bound is too large.
macro_rules! ziv {
    ($prec:expr, $f:ident ( $($arg:expr),* )) => {{
        let (v, err) = $f::<3>($($arg),*);
        if good(&v, err, $prec) {
            v.to_ext()
        } else {
            $f::<8>($($arg),*).0.to_ext()
        }
    }};
}

/// [`ziv`] for the Bessel functions of argument `$x`. For more than 64 bits
/// and `33 <= |x| < 48` the power series cancels too many of 192 bits, so
/// the first attempt there uses 256.
macro_rules! ziv_bessel {
    ($prec:expr, $x:expr, $f:ident ( $($arg:expr),* )) => {{
        let ax = $x.abs().to_f64_approx();
        if $prec > 64 && (33.0..48.0).contains(&ax) {
            let (v, err) = $f::<4>($($arg),*);
            if good(&v, err, $prec) {
                v.to_ext()
            } else {
                $f::<8>($($arg),*).0.to_ext()
            }
        } else {
            ziv!($prec, $f($($arg),*))
        }
    }};
}

#[inline]
fn two_over_pi<const N: usize>() -> Mp<N> {
    let mut m = [0u64; N];
    m.copy_from_slice(&TWO_OVER_PI_EXT[..N]);
    Mp {
        sign: false,
        exp: -1,
        m,
    }
}

#[inline]
fn bits<const N: usize>() -> i32 {
    Mp::<N>::BITS
}

/// Ceiling of `log2(n)` for `n >= 1`.
#[inline]
fn clog2(n: u64) -> i32 {
    64 - n.saturating_sub(1).leading_zeros() as i32
}

// ---- Gamma & lgamma ----

/// Stirling series for `ln Gamma(z)`, `z >= 32` (192-bit) or `z >= 128` (wider):
/// returns `(value, error exponent)`.
fn lgamma_stirling<const N: usize>(z: Mp<N>) -> (Mp<N>, i32) {
    let half = Mp::<N>::one().ldexp(-1);
    let lz = mp_ln(z);
    let lead = z.sub(half).mul(lz);
    let main = lead.sub(z).add(Mp::from_limbs(&LN_SQRT_2PI_MP));
    let inv_z = z.recip();
    let inv_z2 = inv_z.mul(inv_z);
    let mut pow = inv_z;
    let mut corr = Mp::<N>::ZERO;
    let ncoef = if N <= 3 { 24 } else { 64 };
    let mut trunc = i32::MIN / 2;
    for (i, c) in STIRLING_MP.iter().take(ncoef).enumerate() {
        let term = Mp::<N>::from_limbs(c).mul(pow);
        corr = corr.add(term);
        if term.is_zero() || corr.exp - term.exp > bits::<N>() + 4 {
            trunc = i32::MIN / 2;
            break;
        }
        trunc = term.exp;
        if i + 1 < ncoef {
            pow = pow.mul(inv_z2);
        }
    }
    let v = main.add(corr);
    let mag = lead.exp.max(z.exp).max(v.exp);
    (v, (mag - bits::<N>() + 8).max(trunc + 1))
}

/// `ln Gamma(x)` for `x > 0`: Stirling at `x + k` minus `ln(x (x+1) ... (x+k-1))`.
fn lgamma_pos<const N: usize>(x: Mp<N>) -> (Mp<N>, i32) {
    let z0: i64 = if N <= 3 { 32 } else { 128 };
    let xi = x.floor_i64_sat();
    if xi >= z0 {
        return lgamma_stirling(x);
    }
    let k = (z0 - xi.max(0)) as u64;
    let one = Mp::<N>::one();
    let mut prod = x;
    let mut cur = x;
    for _ in 1..k {
        cur = cur.add(one);
        prod = prod.mul(cur);
    }
    let z = cur.add(one);
    let (st, e1) = lgamma_stirling(z);
    let lp = mp_ln(prod);
    let v = st.sub(lp);
    let err = e1.max(lp.exp - bits::<N>() + 8 + clog2(k));
    (v, err)
}

/// `(ln|Gamma(x)|, error exponent)` and the sign of `Gamma(x)` for finite nonzero
/// `x` that is not a nonpositive integer.
fn lgamma_r_mp<const N: usize>(x: ExtFloat) -> ((Mp<N>, i32), i32) {
    let xm = Mp::<N>::from_ext(x);
    let euler = Mp::<N>::from_limbs(&EULER_GAMMA_MP);
    if x.exp < -100 {
        let s = if x.sign { -1 } else { 1 };
        let v = mp_ln(xm.abs()).neg().sub(euler.mul(xm));
        return ((v, v.exp - bits::<N>() + 8), s);
    }
    if !x.sign {
        return (lgamma_pos(xm), 1);
    }
    let fl = x.floor();
    let fl_i = fl.trunc_to_i64();
    let signgam = if (fl_i & 1) != 0 { -1 } else { 1 };
    let one = Mp::<N>::one();
    // frac = x - floor(x) in (0, 1) and 1 - frac, the smaller of which goes
    // to the sine. Both are exact for x <= -1. For -1 < x < 0, 1 + x can
    // need more bits than there are (x down to 2^-100 with 113 bits of its
    // own), but 1 - frac = |x| is exact and is the smaller whenever 1 + x
    // is not.
    let (frac, one_m_frac) = if x.exp < 0 {
        let ax = xm.abs();
        (one.sub(ax), ax)
    } else {
        let frac = Mp::<N>::from_ext(x.sub(fl));
        (frac, one.sub(frac))
    };
    let small = if frac.cmp_abs(&one_m_frac) == core::cmp::Ordering::Less {
        frac
    } else {
        one_m_frac
    };
    let pi = mp_pi::<N>();
    let (s, _) = mp_sincos(pi.mul(small));
    let lps = mp_ln(pi.div(s.abs()));
    let (lg, e_lg) = lgamma_pos(one.sub(xm));
    let v = lps.sub(lg);
    let err = e_lg.max(lps.exp - bits::<N>() + 8);
    ((v, err), signgam)
}

#[inline]
fn lgamma_v<const N: usize>(x: ExtFloat) -> (Mp<N>, i32) {
    lgamma_r_mp::<N>(x).0
}

/// `ln|Gamma(x)|` and the sign of `Gamma(x)` (`prec`: target precision in bits).
pub(crate) fn lgamma_r(x: ExtFloat, prec: u32) -> (ExtFloat, i32) {
    let ((v, err), s) = lgamma_r_mp::<3>(x);
    if good(&v, err, prec) {
        return (v.to_ext(), s);
    }
    (lgamma_v::<8>(x).0.to_ext(), s)
}

/// `Gamma(x)` (192-bit; `exp(lgamma)` is well conditioned in relative terms).
pub(crate) fn tgamma(x: ExtFloat) -> ExtFloat {
    if x.exp < -100 {
        let euler = Mp::<3>::from_limbs(&EULER_GAMMA_MP).to_ext();
        return x.recip().sub(euler);
    }
    let ((lg, _), s) = lgamma_r_mp::<3>(x);
    let mut r = exp(lg.to_ext());
    r.sign = s < 0;
    r
}

// ---- Bessel functions ----

/// Power series `J_nu(x) = sum_k (-1)^k (x/2)^(2k+nu) / (k! (k+nu)!)` for `nu <= 1`.
fn j_series<const N: usize>(nu: u64, x: Mp<N>) -> (Mp<N>, i32) {
    let hx = x.ldexp(-1);
    let q = hx.mul(hx).neg();
    let mut term = if nu == 0 { Mp::<N>::one() } else { hx };
    let mut sum = term;
    let mut mx = term.exp;
    let mut k = 1u64;
    loop {
        term = term.mul(q).div_u64(k * (k + nu));
        sum = sum.add(term);
        if !term.is_zero() {
            mx = mx.max(term.exp);
        }
        if term.is_zero() || (sum.exp - term.exp > bits::<N>() + 4 && k > 2) || k > 2000 {
            break;
        }
        k += 1;
    }
    (sum, mx.max(sum.exp) - bits::<N>() + 8 + clog2(k))
}

/// Shared series for `Y_0` / `Y_1` (`nu = 0, 1`).
fn y_series<const N: usize>(nu: u64, x: Mp<N>) -> (Mp<N>, i32) {
    let one = Mp::<N>::one();
    let hx = x.ldexp(-1);
    let q = hx.mul(hx).neg();
    let lhg = mp_ln(hx).add(Mp::from_limbs(&EULER_GAMMA_MP));
    let mut k = 1u64;
    let (v, mx) = if nu == 0 {
        let mut term = one;
        let mut j_sum = one;
        let mut h_sum = Mp::<N>::ZERO;
        let mut harm = Mp::<N>::ZERO;
        let mut mx = 0i32;
        loop {
            harm = harm.add(one.div_u64(k));
            term = term.mul(q).div_u64(k * k);
            j_sum = j_sum.add(term);
            let h_term = term.mul(harm);
            h_sum = h_sum.add(h_term);
            if !term.is_zero() {
                mx = mx.max(term.exp + lhg.exp.max(0)).max(h_term.exp);
            }
            let scale = j_sum.exp.max(h_sum.exp);
            if h_term.is_zero() || (scale - h_term.exp > bits::<N>() + 4 && k > 10) || k > 2000 {
                break;
            }
            k += 1;
        }
        let a = lhg.mul(j_sum);
        (
            two_over_pi::<N>().mul(a.sub(h_sum)),
            mx.max(a.exp).max(h_sum.exp),
        )
    } else {
        let mut term = hx;
        let mut j_sum = hx;
        let mut harm_kp1 = one;
        let mut h_sum = hx;
        let mut mx = hx.exp;
        loop {
            let harm_k = harm_kp1;
            harm_kp1 = harm_kp1.add(one.div_u64(k + 1));
            term = term.mul(q).div_u64(k * (k + 1));
            j_sum = j_sum.add(term);
            let h_term = term.mul(harm_k.add(harm_kp1));
            h_sum = h_sum.add(h_term);
            if !term.is_zero() {
                mx = mx.max(term.exp + lhg.exp.max(0)).max(h_term.exp);
            }
            let scale = j_sum.exp.max(h_sum.exp);
            if h_term.is_zero() || (scale - h_term.exp > bits::<N>() + 4 && k > 10) || k > 2000 {
                break;
            }
            k += 1;
        }
        let a = lhg.mul(j_sum);
        let inv = x.recip();
        let total = a.sub(inv).sub(h_sum.ldexp(-1));
        (
            two_over_pi::<N>().mul(total),
            mx.max(a.exp).max(inv.exp).max(h_sum.exp),
        )
    };
    (v, mx - bits::<N>() + 8 + clog2(k))
}

/// Hankel asymptotic expansion of `J_nu` / `Y_nu` for large `x` (exact
/// Payne-Hanek phase reduction).
fn bessel_asymp<const N: usize>(nu: u32, is_y: bool, x: Mp<N>) -> (Mp<N>, i32) {
    let pi = mp_pi::<N>();
    let (q_raw, r_raw) = reduce_pio2(x);
    let q_shift = (q_raw as u32).wrapping_sub(nu) & 3;
    let r_shift = r_raw.sub(pi.ldexp(-2));
    let (s0, c0) = mp_sincos(r_shift);
    let (sin_t, cos_t) = match q_shift {
        0 => (s0, c0),
        1 => (c0, s0.neg()),
        2 => (s0.neg(), c0.neg()),
        _ => (c0.neg(), s0),
    };
    let amp = Mp::<N>::from_limbs(&SQRT_2_OVER_PI_MP).div(x.sqrt());
    let mut trunc = i32::MIN / 2;
    let phase = if x.exp > bits::<N>() + 8 {
        if is_y { sin_t } else { cos_t }
    } else {
        let nu_m = Mp::<N>::from_u64(nu as u64);
        let mu = nu_m.mul(nu_m).ldexp(2); // 4 nu^2 (exact; no u64 overflow)
        let inv_8x = x.ldexp(3).recip();
        let mut p = Mp::<N>::one();
        let mut q = Mp::<N>::ZERO;
        let mut term = Mp::<N>::one();
        let mut prev_exp = i32::MAX;
        let mut m = 1u64;
        loop {
            let odd = 2 * m - 1;
            let num = mu.sub(Mp::from_u64(odd * odd));
            let next = term.mul(inv_8x).mul(num).div_u64(m);
            if !next.is_zero() && next.exp > prev_exp {
                trunc = prev_exp;
                break;
            }
            term = next;
            if term.is_zero() {
                break;
            }
            prev_exp = term.exp;
            let signed = if (m >> 1) & 1 != 0 { term.neg() } else { term };
            if m & 1 == 0 {
                p = p.add(signed);
            } else {
                q = q.add(signed);
            }
            if term.exp < -(bits::<N>() + 4) {
                break;
            }
            if m >= 400 {
                trunc = term.exp;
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
    let v = amp.mul(phase);
    (v, (amp.exp - bits::<N>() + 8).max(amp.exp + trunc + 1))
}

/// Below this argument the power series is used, above it the asymptotic
/// expansion, whose error is about `e^(-2x)`: 2^-138 from 48, and 2^-277 from
/// 96 for the last tier, which must also resolve arguments next to a zero.
#[inline]
fn asym_threshold<const N: usize>() -> u64 {
    if N <= 4 { 48 } else { 96 }
}

#[inline]
fn below<const N: usize>(x: Mp<N>, t: u64) -> bool {
    x.cmp_abs(&Mp::from_u64(t)) == core::cmp::Ordering::Less
}

fn j0_mp<const N: usize>(x: ExtFloat) -> (Mp<N>, i32) {
    let ax = Mp::<N>::from_ext(x.abs());
    if below(ax, asym_threshold::<N>()) {
        j_series(0, ax)
    } else {
        bessel_asymp(0, false, ax)
    }
}

fn j1_mp<const N: usize>(x: ExtFloat) -> (Mp<N>, i32) {
    let ax = Mp::<N>::from_ext(x.abs());
    let (mut v, e) = if below(ax, asym_threshold::<N>()) {
        j_series(1, ax)
    } else {
        bessel_asymp(1, false, ax)
    };
    v.sign ^= x.sign;
    (v, e)
}

fn y0_mp<const N: usize>(x: ExtFloat) -> (Mp<N>, i32) {
    let xm = Mp::<N>::from_ext(x);
    if below(xm, asym_threshold::<N>()) {
        y_series(0, xm)
    } else {
        bessel_asymp(0, true, xm)
    }
}

fn y1_mp<const N: usize>(x: ExtFloat) -> (Mp<N>, i32) {
    let xm = Mp::<N>::from_ext(x);
    if below(xm, asym_threshold::<N>()) {
        y_series(1, xm)
    } else {
        bessel_asymp(1, true, xm)
    }
}

/// `J_0(x)`.
pub(crate) fn j0(x: ExtFloat, prec: u32) -> ExtFloat {
    ziv_bessel!(prec, x, j0_mp(x))
}

/// `J_1(x)`.
pub(crate) fn j1(x: ExtFloat, prec: u32) -> ExtFloat {
    ziv_bessel!(prec, x, j1_mp(x))
}

/// `Y_0(x)` for `x > 0`.
pub(crate) fn y0(x: ExtFloat, prec: u32) -> ExtFloat {
    ziv_bessel!(prec, x, y0_mp(x))
}

/// `Y_1(x)` for `x > 0`.
pub(crate) fn y1(x: ExtFloat, prec: u32) -> ExtFloat {
    ziv_bessel!(prec, x, y1_mp(x))
}

fn jn_mp<const N: usize>(n: i32, x: ExtFloat) -> (Mp<N>, i32) {
    if n == 0 {
        return j0_mp(x);
    }
    let n_abs = n.unsigned_abs();
    let sign_out = ((n < 0) ^ x.sign) && (n_abs & 1 != 0);
    let ax = Mp::<N>::from_ext(x.abs());
    let ln = clog2(n_abs as u64 + 1);
    let finish = |mut v: Mp<N>, e: i32| {
        v.sign ^= sign_out;
        (v, e)
    };
    if n_abs == 1 {
        let (v, e) = j1_mp::<N>(x.abs());
        return finish(v, e);
    }
    let nf = n_abs as f64;
    let xf = x.abs().to_f64_approx();
    if ax.exp < 0 {
        let hx = ax.ldexp(-1);
        let mut term = Mp::<N>::one();
        for i in 1..=n_abs {
            term = term.mul(hx).div_u64(i as u64);
            if term.exp < -17000 {
                return finish(Mp::<N>::one().ldexp(-17000), -20000);
            }
        }
        let q = hx.mul(hx).neg();
        let mut sum = term;
        let mut k = 1u64;
        while k < 400 {
            term = term.mul(q).div_u64(k * (n_abs as u64 + k));
            sum = sum.add(term);
            if term.is_zero() || sum.exp - term.exp > bits::<N>() + 4 {
                break;
            }
            k += 1;
        }
        return finish(sum, sum.exp - bits::<N>() + 8 + ln);
    }
    if ax.exp >= 302 || (xf >= asym_threshold::<N>() as f64 && xf > 16.0 * nf * nf) {
        let (v, e) = bessel_asymp(n_abs, false, ax);
        return finish(v, e);
    }
    let inv_2x = ax.recip().ldexp(1);
    if nf <= xf {
        let (mut a, ea) = j0_mp::<N>(x.abs());
        let (mut b, eb) = j1_mp::<N>(x.abs());
        let seed = a.exp.max(b.exp);
        let mut mx = seed;
        for i in 1..n_abs {
            let next = b.mul(inv_2x.mul_u64(i as u64)).sub(a);
            a = b;
            b = next;
            mx = mx.max(b.exp);
        }
        return finish(b, recurrence_err::<N>(ea.max(eb), seed, mx, ln));
    }
    // Miller backward recurrence, started from a continued-fraction estimate.
    let w = 2.0 * nf / xf;
    let h = 2.0 / xf;
    let lim = f64::from_bits(((1023 + bits::<N>() + 8) as u64) << 52);
    let mut z = w + h;
    let mut q0 = w;
    let mut q1 = w * z - 1.0;
    // The start index grows like `x^(1/3)` when `n` is just above a large
    // `x` (about 65000 for 512 bits at `x = 2^31`).
    const MAX_START: u32 = 1 << 18;
    let mut k = 1u32;
    while q1 < lim && k < MAX_START {
        k += 1;
        z += h;
        let tmp = z * q1 - q0;
        q0 = q1;
        q1 = tmp;
    }
    let converged = q1 >= lim;
    let mut t = Mp::<N>::ZERO;
    for i in (0..=k).rev() {
        let d = inv_2x.mul_u64(n_abs as u64 + i as u64).sub(t);
        t = d.recip();
    }
    let mut a = t;
    let mut b = Mp::<N>::one();
    for i in (1..n_abs).rev() {
        let next = b.mul(inv_2x.mul_u64(i as u64)).sub(a);
        a = b;
        b = next;
        if b.exp > 17000 {
            return finish(Mp::<N>::one().ldexp(-17000), -20000);
        }
    }
    let (z0, e0) = j0_mp::<N>(x.abs());
    let (w0, e1) = j1_mp::<N>(x.abs());
    let (v, rel) = if z0.cmp_abs(&w0) != core::cmp::Ordering::Less {
        (t.mul(z0).div(b), e0 - z0.exp)
    } else {
        (t.mul(w0).div(a), e1 - w0.exp)
    };
    let err = if converged {
        (v.exp + rel + 2).max(v.exp - bits::<N>() + 10 + clog2(k as u64 + n_abs as u64))
    } else {
        i32::MAX / 2
    };
    finish(v, err)
}

fn yn_mp<const N: usize>(n: i32, x: ExtFloat) -> (Mp<N>, i32) {
    if n == 0 {
        return y0_mp(x);
    }
    let n_abs = n.unsigned_abs();
    let sign_out = n < 0 && (n_abs & 1 != 0);
    let finish = |mut v: Mp<N>, e: i32| {
        v.sign ^= sign_out;
        (v, e)
    };
    if n_abs == 1 {
        let (v, e) = y1_mp::<N>(x);
        return finish(v, e);
    }
    let xm = Mp::<N>::from_ext(x);
    let nf = n_abs as f64;
    let xf = x.to_f64_approx();
    if x.exp >= 302 || (xf >= asym_threshold::<N>() as f64 && xf > 16.0 * nf * nf) {
        let (v, e) = bessel_asymp(n_abs, true, xm);
        return finish(v, e);
    }
    let ln = clog2(n_abs as u64 + 1);
    let inv_2x = xm.recip().ldexp(1);
    let (mut a, ea) = y0_mp::<N>(x);
    let (mut b, eb) = y1_mp::<N>(x);
    let seed = a.exp.max(b.exp);
    let mut mx = seed;
    for i in 1..n_abs {
        let next = b.mul(inv_2x.mul_u64(i as u64)).sub(a);
        a = b;
        b = next;
        mx = mx.max(b.exp);
        if b.exp > 17000 {
            let mut ovf = Mp::<N>::one().ldexp(17000);
            ovf.sign = b.sign;
            return finish(ovf, -20000);
        }
    }
    finish(b, recurrence_err::<N>(ea.max(eb), seed, mx, ln))
}

/// Error exponent of a forward recurrence from two seeds with absolute error
/// `2^seed_err` and magnitude `2^seed`: the recurrence is linear, so the
/// seeds' errors grow no faster than the values (largest magnitude `2^mx`),
/// plus the rounding of the steps themselves.
#[inline]
fn recurrence_err<const N: usize>(seed_err: i32, seed: i32, mx: i32, ln: i32) -> i32 {
    (seed_err + (mx - seed) + ln + 2).max(mx - bits::<N>() + 8 + ln)
}

/// `J_n(x)`.
pub(crate) fn jn(n: i32, x: ExtFloat, prec: u32) -> ExtFloat {
    ziv_bessel!(prec, x, jn_mp(n, x))
}

/// `Y_n(x)` for `x > 0`.
pub(crate) fn yn(n: i32, x: ExtFloat, prec: u32) -> ExtFloat {
    ziv_bessel!(prec, x, yn_mp(n, x))
}
