//! `f32` special functions: `erf`, `erfc`, `lgamma`, `lgamma_r`, `tgamma`,
//! and Bessel functions `j0`, `j1`, `jn`, `y0`, `y1`, `yn`.
//!
//! The unary functions are correctly rounded in all four rounding modes (see
//! [`super::utils::narrow_cr`]); `jn` and `yn` are below 1 ULP.

use super::hard_cases as hc;
use super::kernels::{
    self, BESSEL_BAND, ERF_BAND, ERFC_BAND, ERFC_TAIL_BAND, LGAMMA_BAND, TGAMMA_BAND,
};
use super::utils::quiet;
use super::utils::{
    div_by_zero, domain_nan, f64_toward_zero, fma_dispatch, maybe_near_boundary, narrow, narrow_cr,
    overflow, round_tiny, underflow,
};
use super::{EXP_MASK, SIGN_BIT};
use super::{copysign, signbit};
use crate::math as m64;

/// 38 (bit pattern): the end of the Bessel tables.
const BESSEL_TABLE_END: u32 = 0x4218_0000;

fma_dispatch! {
    /// Error function `erf(x)`.
    pub fn erf(x: f32) -> f32 = erf_impl;
}

#[inline(always)]
fn erf_impl<const HW: bool>(x: f32) -> f32 {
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
    if ax >= 0x4080_0000 {
        // |x| >= 4: 1 - |erf(x)| = erfc(|x|) < 1.6e-8 < 2^-25, strictly inside +-1.
        let one = copysign(1.0, x);
        return round_tiny(one, -one);
    }
    let r = kernels::erf::<HW>(f32::from_bits(ax) as f64);
    let r = f64::from_bits(r.to_bits() | (u64::from(x.to_bits() & SIGN_BIT) << 32));
    if maybe_near_boundary(r, ERF_BAND) {
        return erf_slow(x);
    }
    r as f32
}

#[cold]
#[inline(never)]
fn erf_slow(x: f32) -> f32 {
    narrow_cr(m64::erf(x as f64), x, &hc::ERF)
}

fma_dispatch! {
    /// Complementary error function `erfc(x) = 1 - erf(x)`.
    pub fn erfc(x: f32) -> f32 = erfc_impl;
}

#[inline(always)]
fn erfc_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return quiet(x);
        }
        return if signbit(x) { 2.0 } else { 0.0 };
    }
    if ax == 0 {
        return 1.0;
    }
    if ax < 0x3280_0000 {
        // |x| < 2^-26: erfc(x) = 1 - (2/sqrt(pi)) x + ..., below 1 for x > 0.
        return round_tiny(1.0, -copysign(1.0, x));
    }
    if x <= -4.0 {
        // erfc(x) = 2 - erfc(|x|) with erfc(|x|) < 1.6e-8 < 2^-24: just below 2.
        return round_tiny(2.0, -1.0);
    }
    if x > 11.0 {
        // erfc(11) < 2^-178 < min subnormal f32.
        return underflow(false);
    }
    if x < 2.0 {
        // 1 -+ erf(|x|): at least 2^-7.8, so the subtraction keeps 45 bits.
        let e = kernels::erf::<HW>(f32::from_bits(ax) as f64);
        let r = if signbit(x) { 1.0 + e } else { 1.0 - e };
        if !maybe_near_boundary(r, ERFC_BAND) {
            return r as f32;
        }
    } else if x < 10.1875 {
        let r = kernels::erfc_tail::<HW>(x as f64);
        if !maybe_near_boundary(r, ERFC_TAIL_BAND) {
            return r as f32;
        }
    }
    erfc_slow(x)
}

#[cold]
#[inline(never)]
fn erfc_slow(x: f32) -> f32 {
    narrow_cr(m64::erfc(x as f64), x, &hc::ERFC)
}

/// Natural logarithm of `|Gamma(x)|` and the sign of `Gamma(x)` (`+1` or `-1`),
/// matching glibc `lgammaf_r`.
#[inline]
pub fn lgamma_r(x: f32) -> (f32, i32) {
    let u = x.to_bits();
    let ax = u & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax > EXP_MASK {
            return (quiet(x), 1);
        }
        return (f32::INFINITY, 1);
    }
    if ax == 0 {
        return (div_by_zero(1.0), if signbit(x) { -1 } else { 1 });
    }
    if u == 0x3f80_0000 || u == 0x4000_0000 {
        return (0.0, 1);
    }
    if signbit(x) && is_integer(ax) {
        return (div_by_zero(1.0), 1);
    }
    // Positive x outside (0.96, 1.04) and (1.95, 2.05), where
    // |ln Gamma(x)| is below 2^-6: Stirling's series from 12 on, below it
    // the logarithm of the gamma kernel's value.
    if u < EXP_MASK
        && !(0x3f75_c28f..0x3f85_1eb9).contains(&u)
        && !(0x3ff9_999a..0x4003_3334).contains(&u)
    {
        let r = lgamma_kernel(u);
        if !maybe_near_boundary(r, LGAMMA_BAND) {
            return (r as f32, 1);
        }
    }
    lgamma_r_slow(x)
}

/// 12 (bit pattern): where Stirling's series takes over.
const LGAMMA_STIRLING: u32 = 0x4140_0000;

/// The gamma-logarithm kernels for the positive finite bit pattern `u`, in
/// the form the CPU supports (see `fma_dispatch`).
#[inline(always)]
fn lgamma_kernel(u: u32) -> f64 {
    #[inline(always)]
    fn kernel<const HW: bool>(u: u32) -> f64 {
        if u >= LGAMMA_STIRLING {
            kernels::lgamma_stirling::<HW>(u)
        } else {
            kernels::lgamma::<HW>(f64::from(f32::from_bits(u)))
        }
    }
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2")
    ))]
    {
        #[target_feature(enable = "fma")]
        unsafe fn with_fma(u: u32) -> f64 {
            kernel::<true>(u)
        }
        if crate::math::fma_available() {
            // SAFETY: fma_available() checked that the CPU supports FMA.
            return unsafe { with_fma(u) };
        }
    }
    #[cfg(target_arch = "aarch64")]
    if crate::math::fma_available() {
        return kernel::<true>(u);
    }
    kernel::<false>(u)
}

#[cold]
#[inline(never)]
fn lgamma_r_slow(x: f32) -> (f32, i32) {
    let (v, s) = m64::lgamma_r(x as f64);
    (narrow_cr(v, x, &hc::LGAMMA), s)
}

/// Whether the finite magnitude bits `ax` encode an integer (bit test, no
/// flags even if speculated).
#[inline(always)]
fn is_integer(ax: u32) -> bool {
    let e = (ax >> 23) as i32 - 127;
    if e < 0 {
        return ax == 0;
    }
    e >= 23 || ax & ((1u32 << (23 - e)) - 1) == 0
}

/// Whether the integer magnitude `ax` (from [`is_integer`], `|x| < 2^24`)
/// is odd.
#[inline(always)]
fn is_odd_integer(ax: u32) -> bool {
    let e = (ax >> 23) as i32 - 127;
    if !(0..=23).contains(&e) {
        return false;
    }
    let m = (ax & 0x007f_ffff) | 0x0080_0000;
    (m >> (23 - e)) & 1 != 0
}

/// Natural logarithm of `|Gamma(x)|`.
#[inline]
pub fn lgamma(x: f32) -> f32 {
    lgamma_r(x).0
}

fma_dispatch! {
    /// Gamma function `Gamma(x)`.
    pub fn tgamma(x: f32) -> f32 = tgamma_impl;
}

#[inline(always)]
fn tgamma_impl<const HW: bool>(x: f32) -> f32 {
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
        return div_by_zero(copysign(1.0, x));
    }
    if signbit(x) {
        if is_integer(ax) {
            return domain_nan(x);
        }
        if x < -42.0 {
            // |Gamma(x)| < 2^-150 here; its sign is (-1)^ceil(|x|), i.e.
            // negative when floor(x) is odd. |x| < 2^23 since x is not an
            // integer, so the integer part is exact.
            let floor_mag = ax_floor_plus_one(ax);
            return underflow(is_odd_integer(floor_mag));
        }
    } else if x > 36.0 {
        return overflow(false);
    } else if x < 36.0 && !is_integer(ax) {
        // Gamma of an integer can be exact: those stay on the slow path.
        let r = kernels::tgamma::<HW>(x as f64);
        if !maybe_near_boundary(r, TGAMMA_BAND) {
            return r as f32;
        }
    }
    tgamma_slow(x)
}

#[cold]
#[inline(never)]
fn tgamma_slow(x: f32) -> f32 {
    narrow_cr(m64::tgamma(x as f64), x, &hc::TGAMMA)
}

/// Bits of `trunc(|x|) + 1 = |floor(x)|` for a negative non-integer `x`
/// with `1 <= |x| < 2^23` (integer arithmetic).
#[inline(always)]
fn ax_floor_plus_one(ax: u32) -> u32 {
    let e = (ax >> 23) as i32 - 127;
    let m = (ax & 0x007f_ffff) | 0x0080_0000;
    let int = (m >> (23 - e)) + 1;
    (int as f32).to_bits()
}

// ---- Bessel functions ----

fma_dispatch! {
    /// Bessel function of the first kind of order 0.
    pub fn j0(x: f32) -> f32 = j0_impl;
}

#[inline(always)]
fn j0_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax == EXP_MASK {
            return 0.0;
        }
        return quiet(x);
    }
    if ax == 0 {
        return 1.0;
    }
    if ax < 0x3900_0000 {
        // |x| < 2^-13: J_0(x) = 1 - x^2/4 + ..., strictly below 1.0.
        return round_tiny(1.0, -1.0);
    }
    if ax < BESSEL_TABLE_END {
        let r = m64::bessel::j_table_f64::<HW, false>(f32::from_bits(ax) as f64);
        if !maybe_near_boundary(r, BESSEL_BAND) {
            return r as f32;
        }
    }
    j0_slow(x)
}

#[cold]
#[inline(never)]
fn j0_slow(x: f32) -> f32 {
    narrow_cr(m64::j0(x as f64), x, &hc::J0)
}

fma_dispatch! {
    /// Bessel function of the first kind of order 1.
    pub fn j1(x: f32) -> f32 = j1_impl;
}

#[inline(always)]
fn j1_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax == EXP_MASK {
            // glibc: 1/x, so J_1(-inf) = -0.
            return copysign(0.0, x);
        }
        return quiet(x);
    }
    if ax == 0 {
        return x;
    }
    if ax < 0x3900_0000 {
        // |x| < 2^-13: J_1(x) = (x/2)(1 - x^2/8 + ...). x/2 is exact in f64
        // and the correction is below 2^-29 relative, closer than any f32
        // boundary below |x/2|: one binary64 ulp inward rounds like J_1(x).
        return narrow(f64_toward_zero(x as f64 * 0.5));
    }
    if ax < BESSEL_TABLE_END {
        let r = m64::bessel::j_table_f64::<HW, true>(f32::from_bits(ax) as f64);
        let r = f64::from_bits(r.to_bits() ^ (u64::from(x.to_bits() & SIGN_BIT) << 32));
        if !maybe_near_boundary(r, BESSEL_BAND) {
            return r as f32;
        }
    }
    j1_slow(x)
}

#[cold]
#[inline(never)]
fn j1_slow(x: f32) -> f32 {
    narrow_cr(m64::j1(x as f64), x, &hc::J1)
}

fma_dispatch! {
    /// Bessel function of the second kind of order 0.
    pub fn y0(x: f32) -> f32 = y0_impl;
}

#[inline(always)]
fn y0_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax == EXP_MASK {
            return if signbit(x) { domain_nan(x) } else { 0.0 };
        }
        return quiet(x);
    }
    if ax == 0 {
        return div_by_zero(-1.0);
    }
    if signbit(x) {
        return domain_nan(x);
    }
    // 2 <= x < 38: the table range.
    if ax.wrapping_sub(0x4000_0000) < BESSEL_TABLE_END - 0x4000_0000 {
        let r = m64::bessel::y_table_f64::<HW, false>(x as f64);
        if !maybe_near_boundary(r, BESSEL_BAND) {
            return r as f32;
        }
    }
    y0_slow(x)
}

#[cold]
#[inline(never)]
fn y0_slow(x: f32) -> f32 {
    narrow_cr(m64::y0(x as f64), x, &hc::Y0)
}

fma_dispatch! {
    /// Bessel function of the second kind of order 1.
    pub fn y1(x: f32) -> f32 = y1_impl;
}

#[inline(always)]
fn y1_impl<const HW: bool>(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax == EXP_MASK {
            return if signbit(x) { domain_nan(x) } else { 0.0 };
        }
        return quiet(x);
    }
    if ax == 0 {
        return div_by_zero(-1.0);
    }
    if signbit(x) {
        return domain_nan(x);
    }
    // 2 <= x < 38: the table range.
    if ax.wrapping_sub(0x4000_0000) < BESSEL_TABLE_END - 0x4000_0000 {
        let r = m64::bessel::y_table_f64::<HW, true>(x as f64);
        if !maybe_near_boundary(r, BESSEL_BAND) {
            return r as f32;
        }
    }
    y1_slow(x)
}

#[cold]
#[inline(never)]
fn y1_slow(x: f32) -> f32 {
    narrow_cr(m64::y1(x as f64), x, &hc::Y1)
}

/// Bessel function of the first kind of integer order `n` (< 1 ULP).
#[inline]
pub fn jn(n: i32, x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax > EXP_MASK {
        return quiet(x);
    }
    if n == 0 {
        return j0(x);
    }
    let n_abs = n.unsigned_abs();
    // glibc: J_{-n}(x) = J_n(-x), and J_n(-x) = (-1)^n J_n(x).
    let sign_out = ((n < 0) ^ signbit(x)) && (n_abs & 1 != 0);
    if n_abs == 1 {
        let arg = if sign_out {
            -f32::from_bits(ax)
        } else {
            f32::from_bits(ax)
        };
        return j1(arg);
    }
    if ax == EXP_MASK || ax == 0 {
        return if sign_out { -0.0 } else { 0.0 };
    }
    if n_abs <= BESSEL_N_MAX {
        if let Some(r) = bessel_n_kernel(false, n_abs, f64::from(f32::from_bits(ax))) {
            let r = if sign_out { -r } else { r };
            if !maybe_near_boundary(r, BESSEL_N_BAND) {
                return r as f32;
            }
        }
    }
    narrow(m64::jn(n, x as f64))
}

/// Bessel function of the second kind of integer order `n` (< 1 ULP).
#[inline]
pub fn yn(n: i32, x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax > EXP_MASK {
        return quiet(x);
    }
    if ax == 0 {
        let pos_inf = n < 0 && (n.unsigned_abs() & 1 != 0);
        return div_by_zero(if pos_inf { 1.0 } else { -1.0 });
    }
    if signbit(x) {
        return domain_nan(x);
    }
    if ax == EXP_MASK {
        return 0.0;
    }
    match n {
        0 => y0(x),
        1 => y1(x),
        _ => {
            let n_abs = n.unsigned_abs();
            if n_abs <= BESSEL_N_MAX {
                if let Some(r) = bessel_n_kernel(true, n_abs, f64::from(x)) {
                    let r = if n < 0 && n_abs & 1 != 0 { -r } else { r };
                    if !maybe_near_boundary(r, BESSEL_N_BAND) {
                        return r as f32;
                    }
                }
            }
            narrow(m64::yn(n, x as f64))
        }
    }
}

/// Largest order of the fast `jn` / `yn` paths.
const BESSEL_N_MAX: u32 = 64;
/// Their error in binary64 ulps: a few ulps per recurrence step and term,
/// with at most ten bits cancelled (see [`recurrence_f64`]).
const BESSEL_N_BAND: u64 = 1 << 16;

/// `C_n(x)` by the forward recurrence `C_(k+1) = (2k/x) C_k - C_(k-1)` in
/// binary64 from `C_0`, `C_1`; `None` if the result is more than ten bits
/// below the largest value met (next to a zero of `C_n`, where it has lost
/// that much accuracy).
#[inline(always)]
fn recurrence_f64<const HW: bool>(c0: f64, c1: f64, n: u32, x: f64) -> Option<f64> {
    let two_over_x = 2.0 / x;
    let (mut prev, mut cur) = (c0, c1);
    let mut largest = c0.abs().max(c1.abs());
    for k in 1..n {
        let next = m64::utils::mla::<HW>(f64::from(k) * two_over_x, cur, -prev);
        prev = cur;
        cur = next;
        largest = largest.max(cur.abs());
    }
    (cur.abs() >= largest * f64::from_bits(0x3f50_0000_0000_0000)).then_some(cur)
}

/// `J_n(x)` (`Y_n(x)` if `is_y`) for `2 <= n <= 64` and an `f32` value
/// `x > 0`, where a short binary64 evaluation is good to about 2^-40:
/// - `Y_n` for `2 <= x < 38` and `J_n` for `n <= x < 38`: the forward
///   recurrence (stable there) from the table expansions;
/// - `J_n` for `2^-10 <= x` and `x^2 <= 4 (n + 1)`: the power series
///   `(x/2)^n / n! sum_k (-x^2/4)^k / (k! (n+1)...(n+k))`, whose terms
///   decrease from the first and whose sum stays above 1/4.
#[inline(always)]
fn bessel_n<const HW: bool>(is_y: bool, n: u32, x: f64) -> Option<f64> {
    if is_y {
        if !(2.0..38.0).contains(&x) {
            return None;
        }
        let y0 = m64::bessel::y_table_f64::<HW, false>(x);
        let y1 = m64::bessel::y_table_f64::<HW, true>(x);
        return recurrence_f64::<HW>(y0, y1, n, x);
    }
    let nf = f64::from(n);
    if x >= nf {
        if x >= 38.0 {
            return None;
        }
        let j0 = m64::bessel::j_table_f64::<HW, false>(x);
        let j1 = m64::bessel::j_table_f64::<HW, true>(x);
        return recurrence_f64::<HW>(j0, j1, n, x);
    }
    let q = 0.25 * x * x;
    if x < f64::from_bits(0x3f50_0000_0000_0000) || q > nf + 1.0 {
        return None;
    }
    let (mut term, mut sum, mut k) = (1.0f64, 1.0f64, 1.0f64);
    while term.abs() > f64::from_bits(0x3c70_0000_0000_0000) {
        term *= -q / (k * (nf + k));
        sum += term;
        k += 1.0;
    }
    let half = 0.5 * x;
    let mut lead = 1.0;
    for k in 1..=n {
        lead *= half / f64::from(k);
    }
    Some(lead * sum)
}

/// [`bessel_n`] in the form the CPU supports (see `fma_dispatch`).
#[inline(always)]
fn bessel_n_kernel(is_y: bool, n: u32, x: f64) -> Option<f64> {
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2")
    ))]
    {
        #[target_feature(enable = "fma")]
        unsafe fn with_fma(is_y: bool, n: u32, x: f64) -> Option<f64> {
            bessel_n::<true>(is_y, n, x)
        }
        if crate::math::fma_available() {
            // SAFETY: fma_available() checked that the CPU supports FMA.
            return unsafe { with_fma(is_y, n, x) };
        }
    }
    #[cfg(target_arch = "aarch64")]
    if crate::math::fma_available() {
        return bessel_n::<true>(is_y, n, x);
    }
    bessel_n::<false>(is_y, n, x)
}
