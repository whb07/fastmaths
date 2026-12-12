//! The `libm` routine family for the extended formats, written once over
//! [`Format`] (`F80`: 64-bit significand, `F128`: 113-bit) on the 192-bit
//! [`ExtFloat`] engine. `f80::math` and `f128::math` expose it through
//! [`ext_libm_api`].

use super::super::arch::{Rounding, rounding_mode};
use super::super::utils::{raise_inexact, raise_invalid};
use super::super::{FP_ILOGB0, FP_ILOGBNAN};
use super::{
    ExtFloat, data, elem, exact_cbrt_candidate, exact_int_power, fma_exact, hypot_exact, odd_part,
    special, sqrt_exact,
};
use core::cmp::Ordering;
use core::ops::{Add, Mul, Neg, Sub};

/// An IEEE-style binary format evaluated on [`ExtFloat`]: its encoding
/// (conversions, special values, flag-raising results) and the argument
/// thresholds that depend on its precision and exponent range.
pub(crate) trait Format:
    Copy
    + PartialEq
    + PartialOrd
    + Neg<Output = Self>
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
{
    /// Significand bits.
    const PREC: u32;
    const ZERO: Self;
    const NEG_ZERO: Self;
    const ONE: Self;
    const NEG_ONE: Self;
    const TWO: Self;
    const HALF: Self;
    const INFINITY: Self;
    const NEG_INFINITY: Self;

    /// `|x| < 2^TINY_EXP`: `x^2` is far below half an ulp of `x` and of `1`.
    const TINY_EXP: i32;
    /// `|x| < 2^SMALL_EXP`: `x^3` is below half an ulp of `x`.
    const SMALL_EXP: i32;
    /// Binary exponents below this are under half the least subnormal.
    const EXP_FLOOR: i32;
    /// Arguments below which `exp`, `exp2`, `exp10` and `pow`'s `y ln x`
    /// underflow past half the least subnormal.
    const EXP_UNDERFLOW: f64;
    const EXP2_UNDERFLOW: f64;
    const EXP10_UNDERFLOW: f64;
    const POW_UNDERFLOW: f64;
    /// `|x|` above which `erf(x)` is `1` to beyond the precision.
    const ERF_SATURATE: f64;
    /// `x` above which `erfc(x)` underflows; below `ERFC_SATURATE` it is `2`.
    const ERFC_UNDERFLOW: f64;
    const ERFC_SATURATE: f64;
    /// `x` below which `tgamma(x)` underflows.
    const TGAMMA_UNDERFLOW: f64;

    fn is_nan(self) -> bool;
    /// Signaling NaN (for `F80`, also the unsupported x87 encodings).
    fn is_snan(self) -> bool;
    fn is_infinite(self) -> bool;
    fn is_finite(self) -> bool;
    fn is_zero(self) -> bool;
    fn is_sign_negative(self) -> bool;
    fn abs(self) -> Self;
    fn quiet_nan(self) -> Self;
    fn nan2(a: Self, b: Self) -> Self;
    fn from_i64(v: i64) -> Self;
    /// Exact conversion of a finite value.
    fn to_ext(self) -> ExtFloat;
    /// Rounds in the active rounding mode and raises the flags.
    fn from_ext_rounded(v: ExtFloat, force_inexact: bool) -> Self;
    /// The normal number `(-1)^sign * sig * 2^(exp - (PREC - 1))`, where `sig`
    /// has exactly `PREC` bits and `exp` is in the normal range.
    fn from_parts(sign: bool, exp: i32, sig: u128) -> Self;
    fn overflow(neg: bool) -> Self;
    fn underflow(neg: bool) -> Self;
    fn div_by_zero(neg: bool) -> Self;
    fn domain_nan() -> Self;
    /// The result of converting a NaN, an infinity or an out-of-range value
    /// of the given sign to `i64` (with `INVALID`), as the format's platform
    /// does it.
    fn invalid_i64(negative: bool) -> i64;
    fn fpclassify(self) -> i32;
    fn copysign(self, sign: Self) -> Self;
    fn nextafter(self, toward: Self) -> Self;
}

/// The [`Format`] methods that forward to inherent items of the same name.
macro_rules! format_forwarding {
    ($T:ident) => {
        const ZERO: Self = $T::ZERO;
        const NEG_ZERO: Self = $T::NEG_ZERO;
        const ONE: Self = $T::ONE;
        const NEG_ONE: Self = $T::NEG_ONE;
        const TWO: Self = $T::TWO;
        const HALF: Self = $T::HALF;
        const INFINITY: Self = $T::INFINITY;
        const NEG_INFINITY: Self = $T::NEG_INFINITY;
        #[inline(always)]
        fn is_nan(self) -> bool {
            $T::is_nan(self)
        }
        #[inline(always)]
        fn is_snan(self) -> bool {
            $T::is_snan(self)
        }
        #[inline(always)]
        fn is_infinite(self) -> bool {
            $T::is_infinite(self)
        }
        #[inline(always)]
        fn is_finite(self) -> bool {
            $T::is_finite(self)
        }
        #[inline(always)]
        fn is_zero(self) -> bool {
            $T::is_zero(self)
        }
        #[inline(always)]
        fn is_sign_negative(self) -> bool {
            $T::is_sign_negative(self)
        }
        #[inline(always)]
        fn abs(self) -> Self {
            $T::abs(self)
        }
        #[inline]
        fn quiet_nan(self) -> Self {
            $T::quiet_nan(self)
        }
        #[inline]
        fn nan2(a: Self, b: Self) -> Self {
            $T::nan2(a, b)
        }
        #[inline]
        fn from_i64(v: i64) -> Self {
            $T::from_i64(v)
        }
        #[inline]
        fn to_ext(self) -> $crate::math::ext::ExtFloat {
            $T::to_ext(self)
        }
        #[inline]
        fn from_ext_rounded(v: $crate::math::ext::ExtFloat, force_inexact: bool) -> Self {
            $T::from_ext_rounded(v, force_inexact)
        }
        #[inline]
        fn overflow(neg: bool) -> Self {
            $T::overflow(neg)
        }
        #[inline]
        fn underflow(neg: bool) -> Self {
            $T::underflow(neg)
        }
        #[inline]
        fn div_by_zero(neg: bool) -> Self {
            $T::div_by_zero(neg)
        }
        #[inline]
        fn domain_nan() -> Self {
            $T::domain_nan()
        }
    };
}
pub(crate) use format_forwarding;

/// The `PREC`-bit integer significand of a nonzero `e` converted from `T`.
#[inline(always)]
fn sig<T: Format>(e: ExtFloat) -> u128 {
    e.hi >> (128 - T::PREC)
}

/// The integer `(-1)^e.sign * m * 2^(e.exp - (PREC - 1))`, where `m` is the
/// rounded significand of `e` (at most `2^PREC`, when rounding carried out).
#[inline(always)]
fn pack_int<T: Format>(e: ExtFloat, m: u128) -> T {
    if m >> T::PREC != 0 {
        T::from_parts(e.sign, e.exp + 1, 1u128 << (T::PREC - 1))
    } else {
        T::from_parts(e.sign, e.exp, m)
    }
}

// ---- Classification & bit manipulation ----

#[inline]
pub(crate) fn fpclassify<T: Format>(x: T) -> i32 {
    x.fpclassify()
}

#[inline]
pub(crate) fn copysign<T: Format>(x: T, y: T) -> T {
    x.copysign(y)
}

#[inline]
pub(crate) fn nextafter<T: Format>(x: T, y: T) -> T {
    x.nextafter(y)
}

#[inline]
pub(crate) fn isfinite<T: Format>(x: T) -> bool {
    x.is_finite()
}

#[inline]
pub(crate) fn isinf<T: Format>(x: T) -> bool {
    x.is_infinite()
}

#[inline]
pub(crate) fn isnan<T: Format>(x: T) -> bool {
    x.is_nan()
}

#[inline]
pub(crate) fn signbit<T: Format>(x: T) -> bool {
    x.is_sign_negative()
}

#[inline]
pub(crate) fn fabs<T: Format>(x: T) -> T {
    x.abs()
}

#[inline]
pub(crate) fn fdim<T: Format>(x: T, y: T) -> T {
    if x.is_nan() || y.is_nan() {
        return T::nan2(x, y);
    }
    if x <= y { T::ZERO } else { x - y }
}

#[inline]
pub(crate) fn fmax<T: Format>(x: T, y: T) -> T {
    if x.is_snan() || y.is_snan() || (x.is_nan() && y.is_nan()) {
        return T::nan2(x, y);
    }
    if x.is_nan() {
        return y;
    }
    if y.is_nan() {
        return x;
    }
    if x.is_zero() && y.is_zero() {
        return if x.is_sign_negative() && y.is_sign_negative() {
            T::NEG_ZERO
        } else {
            T::ZERO
        };
    }
    if x > y { x } else { y }
}

#[inline]
pub(crate) fn fmin<T: Format>(x: T, y: T) -> T {
    if x.is_snan() || y.is_snan() || (x.is_nan() && y.is_nan()) {
        return T::nan2(x, y);
    }
    if x.is_nan() {
        return y;
    }
    if y.is_nan() {
        return x;
    }
    if x.is_zero() && y.is_zero() {
        return if x.is_sign_negative() || y.is_sign_negative() {
            T::NEG_ZERO
        } else {
            T::ZERO
        };
    }
    if x < y { x } else { y }
}

// ---- Scaling & decomposition ----

pub(crate) fn frexp<T: Format>(x: T) -> (T, i32) {
    if x.is_nan() {
        return (x.quiet_nan(), 0);
    }
    if x.is_zero() || x.is_infinite() {
        return (x, 0);
    }
    let e = x.to_ext();
    (T::from_parts(e.sign, -1, sig::<T>(e)), e.exp + 1)
}

pub(crate) fn scalbn<T: Format>(x: T, n: i32) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() || n == 0 {
        return x;
    }
    let mut e = x.to_ext();
    let new_exp = (e.exp as i64) + (n as i64);
    if new_exp > 16383 {
        return T::overflow(e.sign);
    }
    if new_exp < T::EXP_FLOOR as i64 {
        return T::underflow(e.sign);
    }
    e.exp = new_exp as i32;
    T::from_ext_rounded(e, false)
}

#[inline]
pub(crate) fn ldexp<T: Format>(x: T, n: i32) -> T {
    scalbn(x, n)
}

#[inline]
pub(crate) fn scalbln<T: Format>(x: T, n: i64) -> T {
    scalbn(x, n.clamp(i32::MIN as i64, i32::MAX as i64) as i32)
}

pub(crate) fn logb<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return T::div_by_zero(true);
    }
    if x.is_infinite() {
        return T::INFINITY;
    }
    T::from_i64(x.to_ext().exp as i64)
}

pub(crate) fn ilogb<T: Format>(x: T) -> i32 {
    if x.is_zero() {
        raise_invalid();
        return FP_ILOGB0;
    }
    if x.is_nan() {
        raise_invalid();
        return FP_ILOGBNAN;
    }
    if x.is_infinite() {
        raise_invalid();
        return i32::MAX;
    }
    x.to_ext().exp
}

pub(crate) fn modf<T: Format>(x: T) -> (T, T) {
    if x.is_nan() {
        let q = x.quiet_nan();
        return (q, q);
    }
    if x.is_infinite() {
        return (copysign(T::ZERO, x), x);
    }
    let i = trunc(x);
    let f = x - i;
    (copysign(f, x), i)
}

// ---- Rounding ----

#[derive(Clone, Copy)]
enum IntRound {
    Trunc,
    Floor,
    Ceil,
    NearestAway,
    NearestEven,
}

fn round_to_int<T: Format>(x: T, mode: IntRound) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let e = x.to_ext();
    if e.exp >= T::PREC as i32 - 1 {
        return x;
    }
    if e.exp < 0 {
        let away = match mode {
            IntRound::Trunc => false,
            IntRound::Floor => e.sign,
            IntRound::Ceil => !e.sign,
            IntRound::NearestAway => e.exp == -1,
            IntRound::NearestEven => e.exp == -1 && sig::<T>(e) > 1u128 << (T::PREC - 1),
        };
        return copysign(if away { T::ONE } else { T::ZERO }, x);
    }
    let frac_bits = T::PREC - 1 - (e.exp as u32);
    let half = 1u128 << (frac_bits - 1);
    let mask = (half << 1) - 1;
    let m = sig::<T>(e);
    let frac = m & mask;
    if frac == 0 {
        return x;
    }
    let base = m & !mask;
    let lsb = 1u128 << frac_bits;
    let away = match mode {
        IntRound::Trunc => false,
        IntRound::Floor => e.sign,
        IntRound::Ceil => !e.sign,
        IntRound::NearestAway => frac >= half,
        IntRound::NearestEven => frac > half || (frac == half && (base & lsb) != 0),
    };
    pack_int::<T>(e, if away { base + lsb } else { base })
}

pub(crate) fn trunc<T: Format>(x: T) -> T {
    round_to_int(x, IntRound::Trunc)
}

pub(crate) fn floor<T: Format>(x: T) -> T {
    round_to_int(x, IntRound::Floor)
}

pub(crate) fn ceil<T: Format>(x: T) -> T {
    round_to_int(x, IntRound::Ceil)
}

pub(crate) fn round<T: Format>(x: T) -> T {
    round_to_int(x, IntRound::NearestAway)
}

#[inline]
pub(crate) fn nearbyint<T: Format>(x: T) -> T {
    round_to_int(
        x,
        match rounding_mode() {
            Rounding::Nearest => IntRound::NearestEven,
            Rounding::Down => IntRound::Floor,
            Rounding::Up => IntRound::Ceil,
            Rounding::TowardZero => IntRound::Trunc,
        },
    )
}

#[inline]
pub(crate) fn rint<T: Format>(x: T) -> T {
    let r = nearbyint(x);
    if x.is_finite() && r != x {
        raise_inexact();
    }
    r
}

fn exact_int_to_i64<T: Format>(r: T) -> Option<i64> {
    if !r.is_finite() {
        return None;
    }
    if r.is_zero() {
        return Some(0);
    }
    let e = r.to_ext();
    if e.exp > 63 {
        return None;
    }
    if e.exp == 63 {
        if e.sign && e.hi == (1u128 << 127) {
            return Some(i64::MIN);
        }
        return None;
    }
    let m = ((e.hi >> 64) as u64) >> (63 - e.exp as u32);
    if e.sign {
        Some((m as i64).wrapping_neg())
    } else {
        Some(m as i64)
    }
}

pub(crate) fn lrint<T: Format>(x: T) -> i64 {
    if !x.is_finite() {
        raise_invalid();
        return T::invalid_i64(x.is_sign_negative());
    }
    let r = nearbyint(x);
    match exact_int_to_i64(r) {
        Some(v) => {
            if r != x {
                raise_inexact();
            }
            v
        }
        None => {
            raise_invalid();
            T::invalid_i64(x.is_sign_negative())
        }
    }
}

#[inline]
pub(crate) fn llrint<T: Format>(x: T) -> i64 {
    lrint(x)
}

pub(crate) fn lround<T: Format>(x: T) -> i64 {
    if !x.is_finite() {
        raise_invalid();
        return T::invalid_i64(x.is_sign_negative());
    }
    let r = round(x);
    match exact_int_to_i64(r) {
        Some(v) => v,
        None => {
            raise_invalid();
            T::invalid_i64(x.is_sign_negative())
        }
    }
}

#[inline]
pub(crate) fn llround<T: Format>(x: T) -> i64 {
    lround(x)
}

// ---- Remainders ----

pub(crate) fn fmod<T: Format>(x: T, y: T) -> T {
    if x.is_nan() || y.is_nan() {
        return T::nan2(x, y);
    }
    if x.is_infinite() || y.is_zero() {
        return T::domain_nan();
    }
    if x.is_zero() || y.is_infinite() {
        return x;
    }
    let ex = x.to_ext();
    let ey = y.to_ext();
    match ex.cmp_abs(ey) {
        Ordering::Less => return x,
        Ordering::Equal => return copysign(T::ZERO, x),
        Ordering::Greater => {}
    }
    // PREC-bit integer significands; `rem << step` stays below 2^127.
    let mut rem = sig::<T>(ex);
    let div = sig::<T>(ey);
    let mut n = ex.exp - ey.exp;
    while n > 0 {
        let step = n.min(127 - T::PREC as i32);
        rem = (rem << step) % div;
        n -= step;
    }
    // Equal exponents: both significands have PREC bits, so one subtraction
    // reduces (after the loop, rem is already below div).
    if rem >= div {
        rem -= div;
    }
    if rem == 0 {
        return copysign(T::ZERO, x);
    }
    // The unit of `rem` is `2^(ey.exp - (PREC - 1))`.
    let r_ext = ExtFloat::from_u128_scaled(ex.sign, rem, ey.exp + 128 - T::PREC as i32);
    T::from_ext_rounded(r_ext, false)
}

pub(crate) fn remquo<T: Format>(x: T, y: T) -> (T, i32) {
    if x.is_nan() || y.is_nan() {
        return (T::nan2(x, y), 0);
    }
    if x.is_infinite() || y.is_zero() {
        return (T::domain_nan(), 0);
    }
    if x.is_zero() || y.is_infinite() {
        return (x, 0);
    }
    let ex = x.to_ext();
    let ey = y.to_ext();
    let mx = sig::<T>(ex);
    let my = sig::<T>(ey);
    let mut rem = mx;
    let mut q_low: u32 = 0;

    if ex.exp >= ey.exp {
        let mut n = ex.exp - ey.exp;
        if n == 0 {
            if rem >= my {
                rem -= my;
                q_low = 1;
            }
        } else {
            while n > 0 {
                let step = n.min(127 - T::PREC as i32);
                let num = rem << step;
                let q = num / my;
                rem = num - q * my;
                q_low = if step >= 3 {
                    (q as u32) & 7
                } else {
                    ((q_low << step).wrapping_add(q as u32)) & 7
                };
                n -= step;
            }
        }
    }

    let mut out_sign = ex.sign;
    let mut final_e = ey.exp;
    if ex.exp < ey.exp {
        if ey.exp - ex.exp == 1 && mx > my {
            rem = (my << 1) - mx;
            final_e = ex.exp;
            q_low = 1;
            out_sign = !out_sign;
        } else {
            return (x, 0);
        }
    } else {
        let two_rem = rem << 1;
        if two_rem > my || (two_rem == my && (q_low & 1) != 0) {
            rem = my - rem;
            q_low = q_low.wrapping_add(1) & 7;
            out_sign = !out_sign;
        }
    }

    let q_signed = if ex.sign ^ ey.sign {
        -(q_low as i32)
    } else {
        q_low as i32
    };
    if rem == 0 {
        return (if out_sign { T::NEG_ZERO } else { T::ZERO }, q_signed);
    }
    let r_ext = ExtFloat::from_u128_scaled(out_sign, rem, final_e + 128 - T::PREC as i32);
    (T::from_ext_rounded(r_ext, false), q_signed)
}

#[inline]
pub(crate) fn remainder<T: Format>(x: T, y: T) -> T {
    remquo(x, y).0
}

// ---- Exact sqrt, fma, cbrt, hypot ----

pub(crate) fn sqrt<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    if x.is_sign_negative() {
        return T::domain_nan();
    }
    if x.is_infinite() {
        return T::INFINITY;
    }
    T::from_ext_rounded(sqrt_exact(x.to_ext()), false)
}

pub(crate) fn fma<T: Format>(a: T, b: T, c: T) -> T {
    if a.is_nan() || b.is_nan() {
        let n = T::nan2(a, b);
        return if c.is_nan() { T::nan2(n, c) } else { n };
    }
    if c.is_nan() {
        // 0 * inf + NaN is an invalid operation (glibc raises INVALID).
        if (a.is_infinite() && b.is_zero()) || (a.is_zero() && b.is_infinite()) {
            raise_invalid();
        }
        return c.quiet_nan();
    }
    if a.is_infinite() || b.is_infinite() || c.is_infinite() {
        if a.is_finite() && b.is_finite() && c.is_infinite() {
            return c;
        }
        return (a * b) + c;
    }
    let neg_p = a.is_sign_negative() ^ b.is_sign_negative();
    if (a.is_zero() || b.is_zero()) && c.is_zero() {
        let neg = if neg_p == c.is_sign_negative() {
            neg_p
        } else {
            rounding_mode() == Rounding::Down
        };
        return if neg { T::NEG_ZERO } else { T::ZERO };
    }
    match fma_exact(a.to_ext(), b.to_ext(), c.to_ext()) {
        Some(s) => T::from_ext_rounded(s, false),
        None => {
            if rounding_mode() == Rounding::Down {
                T::NEG_ZERO
            } else {
                T::ZERO
            }
        }
    }
}

pub(crate) fn cbrt<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let e = x.to_ext();
    let r = e.cbrt();
    if let Some(c) = exact_cbrt_candidate(e, r, T::PREC) {
        return T::from_ext_rounded(c, false);
    }
    T::from_ext_rounded(r, true)
}

pub(crate) fn hypot<T: Format>(x: T, y: T) -> T {
    if x.is_snan() || y.is_snan() {
        return T::nan2(x, y);
    }
    if x.is_infinite() || y.is_infinite() {
        return T::INFINITY;
    }
    if x.is_nan() || y.is_nan() {
        return T::nan2(x, y);
    }
    if x.is_zero() {
        return y.abs();
    }
    if y.is_zero() {
        return x.abs();
    }
    T::from_ext_rounded(hypot_exact(x.to_ext(), y.to_ext()), false)
}

// ---- Elementary functions ----

pub(crate) fn exp<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return T::ONE;
    }
    if x.is_infinite() {
        return if x.is_sign_negative() {
            T::ZERO
        } else {
            T::INFINITY
        };
    }
    let e = x.to_ext();
    let xf = e.to_f64_approx();
    if xf > 11357.0 {
        return T::overflow(false);
    }
    if xf < T::EXP_UNDERFLOW {
        return T::underflow(false);
    }
    if e.exp < T::TINY_EXP {
        return T::from_ext_rounded(ExtFloat::ONE.nudge(e.sign), true);
    }
    T::from_ext_rounded(elem::exp(e), true)
}

pub(crate) fn exp2<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return T::ONE;
    }
    if x.is_infinite() {
        return if x.is_sign_negative() {
            T::ZERO
        } else {
            T::INFINITY
        };
    }
    let e = x.to_ext();
    let xf = e.to_f64_approx();
    if xf >= 16384.0 {
        return T::overflow(false);
    }
    if xf < T::EXP2_UNDERFLOW {
        return T::underflow(false);
    }
    if e.exp < T::TINY_EXP {
        return T::from_ext_rounded(ExtFloat::ONE.nudge(e.sign), true);
    }
    let r = elem::exp2(e);
    T::from_ext_rounded(r, !e.is_int())
}

pub(crate) fn exp10<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return T::ONE;
    }
    if x.is_infinite() {
        return if x.is_sign_negative() {
            T::ZERO
        } else {
            T::INFINITY
        };
    }
    let e = x.to_ext();
    let xf = e.to_f64_approx();
    if xf > 4933.0 {
        return T::overflow(false);
    }
    if xf < T::EXP10_UNDERFLOW {
        return T::underflow(false);
    }
    // Integer exponents: 10^n = 5^n * 2^n formed exactly, then rounded once.
    if (-60.0..=60.0).contains(&xf) && e.is_int() {
        if let Some(r) = exact_int_power(false, 5, 1, xf as i64) {
            return T::from_ext_rounded(r, false);
        }
    }
    if e.exp < T::TINY_EXP {
        // 10^x = 1 + x ln 10 + ...
        return T::from_ext_rounded(ExtFloat::ONE.nudge(e.sign), true);
    }
    T::from_ext_rounded(elem::exp10(e), true)
}

pub(crate) fn expm1<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    if x.is_infinite() {
        return if x.is_sign_negative() {
            T::NEG_ONE
        } else {
            T::INFINITY
        };
    }
    let e = x.to_ext();
    let xf = e.to_f64_approx();
    if xf > 11357.0 {
        return T::overflow(false);
    }
    if xf < T::TINY_EXP as f64 {
        // -1 + tiny positive
        let v = ExtFloat::ONE.neg().nudge(false);
        return T::from_ext_rounded(v, true);
    }
    if e.exp < T::TINY_EXP {
        // expm1(x) = x + x^2/2 > x
        let v = e.nudge(false);
        return T::from_ext_rounded(v, true);
    }
    T::from_ext_rounded(elem::expm1(e), true)
}

pub(crate) fn ln<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return T::div_by_zero(true);
    }
    if x.is_sign_negative() {
        return T::domain_nan();
    }
    if x.is_infinite() {
        return T::INFINITY;
    }
    if x == T::ONE {
        return T::ZERO;
    }
    T::from_ext_rounded(elem::ln(x.to_ext()), true)
}

pub(crate) fn log2<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return T::div_by_zero(true);
    }
    if x.is_sign_negative() {
        return T::domain_nan();
    }
    if x.is_infinite() {
        return T::INFINITY;
    }
    let e = x.to_ext();
    if e.is_pow2() {
        return T::from_i64(e.exp as i64);
    }
    T::from_ext_rounded(elem::log2(e), true)
}

pub(crate) fn log10<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return T::div_by_zero(true);
    }
    if x.is_sign_negative() {
        return T::domain_nan();
    }
    if x.is_infinite() {
        return T::INFINITY;
    }
    if x == T::ONE {
        return T::ZERO;
    }
    let e = x.to_ext();
    // log10(10^k) = k exactly (10^k = 5^k * 2^k).
    let (odd, k) = odd_part(e);
    if (1..=55).contains(&k) && odd == 5u128.pow(k as u32) {
        return T::from_i64(k);
    }
    T::from_ext_rounded(elem::log10(e), true)
}

pub(crate) fn log1p<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    if x == T::NEG_ONE {
        return T::div_by_zero(true);
    }
    if x < T::NEG_ONE {
        return T::domain_nan();
    }
    if x.is_infinite() {
        return T::INFINITY;
    }
    let e = x.to_ext();
    if e.exp < T::TINY_EXP {
        let v = e.nudge(true);
        return T::from_ext_rounded(v, true);
    }
    T::from_ext_rounded(elem::log1p(e), true)
}

pub(crate) fn sin<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_infinite() {
        return T::domain_nan();
    }
    if x.is_zero() {
        return x;
    }
    let e = x.to_ext();
    if e.exp < T::SMALL_EXP {
        // sin(x) = x - x^3/6 (strictly inward)
        let v = e.nudge(!e.sign);
        return T::from_ext_rounded(v, true);
    }
    T::from_ext_rounded(elem::sincos(e).0, true)
}

pub(crate) fn cos<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_infinite() {
        return T::domain_nan();
    }
    if x.is_zero() {
        return T::ONE;
    }
    let e = x.to_ext();
    if e.exp < T::SMALL_EXP {
        let v = ExtFloat::ONE.nudge(true);
        return T::from_ext_rounded(v, true);
    }
    T::from_ext_rounded(elem::sincos(e).1, true)
}

pub(crate) fn tan<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_infinite() {
        return T::domain_nan();
    }
    if x.is_zero() {
        return x;
    }
    let e = x.to_ext();
    if e.exp < T::SMALL_EXP {
        let v = e.nudge(e.sign);
        return T::from_ext_rounded(v, true);
    }
    T::from_ext_rounded(elem::tan(e), true)
}

pub(crate) fn sincos<T: Format>(x: T) -> (T, T) {
    if x.is_nan() {
        let q = x.quiet_nan();
        return (q, q);
    }
    if x.is_infinite() {
        let q = T::domain_nan();
        return (q, q);
    }
    if x.is_zero() {
        return (x, T::ONE);
    }
    let e = x.to_ext();
    if e.exp < T::SMALL_EXP {
        return (
            T::from_ext_rounded(e.nudge(!e.sign), true),
            T::from_ext_rounded(ExtFloat::ONE.nudge(true), true),
        );
    }
    let (s, c) = elem::sincos(e);
    (T::from_ext_rounded(s, true), T::from_ext_rounded(c, true))
}

pub(crate) fn asin<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    let ax = x.abs();
    if ax > T::ONE {
        return T::domain_nan();
    }
    if ax == T::ONE {
        return T::from_ext_rounded(data::PI.ldexp(-1).with_sign(x.is_sign_negative()), true);
    }
    let e = x.to_ext();
    if e.exp < T::SMALL_EXP {
        return T::from_ext_rounded(e.nudge(e.sign), true);
    }
    T::from_ext_rounded(elem::asin(e), true)
}

pub(crate) fn acos<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.abs() > T::ONE {
        return T::domain_nan();
    }
    if x == T::ONE {
        return T::ZERO;
    }
    if x == T::NEG_ONE {
        return T::from_ext_rounded(data::PI, true);
    }
    T::from_ext_rounded(elem::acos(x.to_ext()), true)
}

pub(crate) fn atan<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    if x.is_infinite() {
        return T::from_ext_rounded(data::PI.ldexp(-1).with_sign(x.is_sign_negative()), true);
    }
    let e = x.to_ext();
    if e.exp < T::SMALL_EXP {
        return T::from_ext_rounded(e.nudge(!e.sign), true);
    }
    T::from_ext_rounded(elem::atan(e), true)
}

pub(crate) fn atan2<T: Format>(y: T, x: T) -> T {
    if x.is_nan() || y.is_nan() {
        return T::nan2(x, y);
    }
    let neg_y = y.is_sign_negative();
    let neg_x = x.is_sign_negative();
    if y.is_zero() {
        return if neg_x {
            T::from_ext_rounded(data::PI.with_sign(neg_y), true)
        } else {
            y
        };
    }
    if x.is_zero() {
        return T::from_ext_rounded(data::PI.ldexp(-1).with_sign(neg_y), true);
    }
    if x.is_infinite() {
        if y.is_infinite() {
            let r = if neg_x {
                data::PI.mul_u64(3).ldexp(-2)
            } else {
                data::PI.ldexp(-2)
            };
            return T::from_ext_rounded(r.with_sign(neg_y), true);
        }
        return if neg_x {
            T::from_ext_rounded(data::PI.with_sign(neg_y), true)
        } else {
            copysign(T::ZERO, y)
        };
    }
    if y.is_infinite() {
        return T::from_ext_rounded(data::PI.ldexp(-1).with_sign(neg_y), true);
    }
    let (ye, xe) = (y.to_ext(), x.to_ext());
    if !neg_x && ye.exp - xe.exp < -96 {
        // |q| < 2^-95 => q^2/3 < 2^-191 (below 192-bit precision of elem::atan):
        // atan(q) = q - q^3/3 + ... is strictly inward of the exact quotient.
        let q = ye.div(xe);
        return T::from_ext_rounded(q.nudge(!q.sign), true);
    }
    T::from_ext_rounded(elem::atan2(ye, xe), true)
}

pub(crate) fn sinh<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let e = x.to_ext();
    if e.abs().to_f64_approx() > 11358.0 {
        return T::overflow(e.sign);
    }
    if e.exp < T::SMALL_EXP {
        let v = e.nudge(e.sign);
        return T::from_ext_rounded(v, true);
    }
    T::from_ext_rounded(elem::sinh(e), true)
}

pub(crate) fn cosh<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return T::ONE;
    }
    if x.is_infinite() {
        return T::INFINITY;
    }
    let e = x.to_ext();
    if e.abs().to_f64_approx() > 11358.0 {
        return T::overflow(false);
    }
    if e.exp < T::SMALL_EXP {
        let v = ExtFloat::ONE.nudge(false);
        return T::from_ext_rounded(v, true);
    }
    T::from_ext_rounded(elem::cosh(e), true)
}

pub(crate) fn tanh<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    if x.is_infinite() {
        return copysign(T::ONE, x);
    }
    let e = x.to_ext();
    if e.exp < T::SMALL_EXP {
        let v = e.nudge(!e.sign);
        return T::from_ext_rounded(v, true);
    }
    T::from_ext_rounded(elem::tanh(e), true)
}

pub(crate) fn asinh<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() || x.is_infinite() {
        return x;
    }
    let e = x.to_ext();
    if e.exp < T::SMALL_EXP {
        let v = e.nudge(!e.sign);
        return T::from_ext_rounded(v, true);
    }
    T::from_ext_rounded(elem::asinh(e), true)
}

pub(crate) fn acosh<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x < T::ONE {
        return T::domain_nan();
    }
    if x == T::ONE {
        return T::ZERO;
    }
    if x.is_infinite() {
        return T::INFINITY;
    }
    T::from_ext_rounded(elem::acosh(x.to_ext()), true)
}

pub(crate) fn atanh<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    let ax = x.abs();
    if ax == T::ONE {
        return T::div_by_zero(x.is_sign_negative());
    }
    if ax > T::ONE {
        return T::domain_nan();
    }
    let e = x.to_ext();
    if e.exp < T::SMALL_EXP {
        let v = e.nudge(e.sign);
        return T::from_ext_rounded(v, true);
    }
    T::from_ext_rounded(elem::atanh(e), true)
}

/// Check if finite `y` is an integer, returning `(is_int, is_odd_int)`.
fn classify_int<T: Format>(y: T) -> (bool, bool) {
    let e = y.to_ext();
    if e.is_int() {
        (true, e.trunc_is_odd())
    } else {
        (false, false)
    }
}

pub(crate) fn pow<T: Format>(x: T, y: T) -> T {
    if x.is_snan() {
        return x.quiet_nan();
    }
    if y.is_snan() {
        return y.quiet_nan();
    }
    if y.is_zero() || x == T::ONE {
        return T::ONE;
    }
    if x.is_nan() {
        return x;
    }
    if y.is_nan() {
        return y;
    }
    if y == T::ONE {
        return x;
    }
    if y.is_infinite() {
        let ax = x.abs();
        if ax == T::ONE {
            return T::ONE;
        }
        let gt_one = ax > T::ONE;
        return if gt_one ^ y.is_sign_negative() {
            T::INFINITY
        } else {
            T::ZERO
        };
    }
    let (y_is_int, y_is_odd) = classify_int(y);
    if x.is_zero() {
        let neg_out = x.is_sign_negative() && y_is_odd;
        return if y.is_sign_negative() {
            T::div_by_zero(neg_out)
        } else if neg_out {
            T::NEG_ZERO
        } else {
            T::ZERO
        };
    }
    if x.is_infinite() {
        let neg_out = x.is_sign_negative() && y_is_odd;
        return if y.is_sign_negative() {
            if neg_out { T::NEG_ZERO } else { T::ZERO }
        } else if neg_out {
            T::NEG_INFINITY
        } else {
            T::INFINITY
        };
    }
    let neg_out = if x.is_sign_negative() {
        if !y_is_int {
            return T::domain_nan();
        }
        y_is_odd
    } else {
        false
    };
    let ax = x.abs().to_ext();
    let ye = y.to_ext();
    if ax.is_pow2() && ax.exp == 0 {
        // (-1)^y for an integer y of any size.
        return if neg_out { T::NEG_ONE } else { T::ONE };
    }
    // `2^total_exp`, exact unless it leaves the exponent range.
    let pow2 = |total_exp: i64| {
        if total_exp > 16383 {
            return T::overflow(neg_out);
        }
        if total_exp < T::EXP_FLOOR as i64 {
            return T::underflow(neg_out);
        }
        T::from_ext_rounded(
            ExtFloat::ONE.ldexp(total_exp as i32).with_sign(neg_out),
            false,
        )
    };
    if ax.is_pow2() && y_is_int && ye.exp < 30 {
        return pow2((ax.exp as i64).saturating_mul(ye.trunc_to_i64()));
    }
    // Exact integer powers (`odd^n * 2^(k n)` fits): one correctly rounded result.
    if y_is_int && ye.exp < 62 {
        let (odd, k) = odd_part(ax);
        if let Some(r) = exact_int_power(neg_out, odd, k, ye.trunc_to_i64()) {
            return T::from_ext_rounded(r, false);
        }
    }
    if y == T::HALF {
        return sqrt(x);
    }
    // Exact roots: for `y = m / 2^j` (`m` odd, `j <= 14`: a 2^j-th root of a
    // value in range that is not a power of two has `j <= 6`) and `x` a
    // perfect 2^j-th power, `x^y` is an integer power of the exact root.
    let (ym, yk) = odd_part(ye.abs());
    if (-14..0).contains(&yk) && ym < (1 << 30) {
        let mut root = ax;
        for _ in 0..-yk {
            root = sqrt_exact(root);
            if root.lo != 0 {
                break;
            }
        }
        if root.lo == 0 {
            let n = if ye.sign { -(ym as i64) } else { ym as i64 };
            if root.is_pow2() {
                return pow2((root.exp as i64).saturating_mul(n));
            }
            let (odd, k) = odd_part(root);
            if let Some(r) = exact_int_power(false, odd, k, n) {
                return T::from_ext_rounded(r, false);
            }
        }
    }
    let ln_ax = elem::ln(ax);
    let prod = ye.mul(ln_ax);
    let pf = prod.to_f64_approx();
    if pf > 11360.0 {
        return T::overflow(neg_out);
    }
    if pf < T::POW_UNDERFLOW {
        return T::underflow(neg_out);
    }
    if !prod.is_zero() && prod.exp < T::TINY_EXP {
        return T::from_ext_rounded(ExtFloat::ONE.nudge(prod.sign).with_sign(neg_out), true);
    }
    T::from_ext_rounded(elem::exp(prod).with_sign(neg_out), true)
}

// ---- Special functions & Bessel ----

pub(crate) fn erf<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return x;
    }
    if x.is_infinite() {
        return copysign(T::ONE, x);
    }
    let e = x.to_ext();
    if e.abs().to_f64_approx() > T::ERF_SATURATE {
        return T::from_ext_rounded(ExtFloat::ONE.nudge(true).with_sign(e.sign), true);
    }
    T::from_ext_rounded(special::erf(e), true)
}

pub(crate) fn erfc<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return T::ONE;
    }
    if x.is_infinite() {
        return if x.is_sign_negative() {
            T::TWO
        } else {
            T::ZERO
        };
    }
    let e = x.to_ext();
    if e.exp < T::TINY_EXP {
        // erfc(x) = 1 - 2x / sqrt(pi) + ...
        return T::from_ext_rounded(ExtFloat::ONE.nudge(!e.sign), true);
    }
    let xf = e.to_f64_approx();
    if xf > T::ERFC_UNDERFLOW {
        return T::underflow(false);
    }
    if xf < T::ERFC_SATURATE {
        let v = ExtFloat::TWO.nudge(true);
        return T::from_ext_rounded(v, true);
    }
    T::from_ext_rounded(special::erfc(e), true)
}

pub(crate) fn lgamma_r<T: Format>(x: T) -> (T, i32) {
    if x.is_nan() {
        return (x.quiet_nan(), 1);
    }
    if x.is_infinite() {
        return (T::INFINITY, 1);
    }
    if x.is_zero() {
        return (
            T::div_by_zero(false),
            if x.is_sign_negative() { -1 } else { 1 },
        );
    }
    if x == T::ONE || x == T::TWO {
        return (T::ZERO, 1);
    }
    let e = x.to_ext();
    if e.sign && e.is_int() {
        return (T::div_by_zero(false), 1);
    }
    let (v, s) = special::lgamma_r(e, T::PREC);
    (T::from_ext_rounded(v, true), s)
}

#[inline]
pub(crate) fn lgamma<T: Format>(x: T) -> T {
    lgamma_r(x).0
}

pub(crate) fn tgamma<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return T::div_by_zero(x.is_sign_negative());
    }
    if x.is_infinite() {
        return if x.is_sign_negative() {
            T::domain_nan()
        } else {
            T::INFINITY
        };
    }
    let e = x.to_ext();
    let xf = e.to_f64_approx();
    if e.sign {
        if e.is_int() {
            return T::domain_nan();
        }
        if xf < T::TGAMMA_UNDERFLOW {
            // For negative non-integer x, floor(x) = trunc(x) - 1, so floor(x)
            // is odd iff trunc(x) is even.
            return T::underflow(!e.trunc_is_odd());
        }
    } else if xf > 1756.0 {
        return T::overflow(false);
    }
    // Small integers: (n - 1)! is formed exactly (45! is below 2^192) and
    // rounded once, so the result is correctly rounded and raises INEXACT
    // only when the factorial is not representable in the format.
    if !e.sign && (1.0..=46.0).contains(&xf) && e.is_int() {
        let n = xf as u64;
        let mut p = ExtFloat::ONE;
        for k in 2..n {
            p = p.mul_u64(k);
        }
        return T::from_ext_rounded(p, false);
    }
    T::from_ext_rounded(special::tgamma(e), true)
}

pub(crate) fn j0<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_infinite() {
        return T::ZERO;
    }
    if x.is_zero() {
        return T::ONE;
    }
    let e = x.to_ext();
    if e.exp < T::SMALL_EXP {
        let v = ExtFloat::ONE.nudge(true);
        return T::from_ext_rounded(v, true);
    }
    T::from_ext_rounded(special::j0(e, T::PREC), true)
}

pub(crate) fn j1<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_infinite() {
        // As the binary64 routine (and glibc, which returns 1/x): -0 at -inf.
        return if x.is_sign_negative() {
            T::NEG_ZERO
        } else {
            T::ZERO
        };
    }
    if x.is_zero() {
        return x;
    }
    let e = x.to_ext();
    if e.exp < T::SMALL_EXP {
        let v = e.ldexp(-1).nudge(!e.sign);
        return T::from_ext_rounded(v, true);
    }
    T::from_ext_rounded(special::j1(e, T::PREC), true)
}

pub(crate) fn y0<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return T::div_by_zero(true);
    }
    if x.is_sign_negative() {
        return T::domain_nan();
    }
    if x.is_infinite() {
        return T::ZERO;
    }
    T::from_ext_rounded(special::y0(x.to_ext(), T::PREC), true)
}

pub(crate) fn y1<T: Format>(x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        return T::div_by_zero(true);
    }
    if x.is_sign_negative() {
        return T::domain_nan();
    }
    if x.is_infinite() {
        return T::ZERO;
    }
    T::from_ext_rounded(special::y1(x.to_ext(), T::PREC), true)
}

pub(crate) fn jn<T: Format>(n: i32, x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if n == 0 {
        return j0(x);
    }
    let n_abs = n.unsigned_abs();
    let sign_out = ((n < 0) ^ x.is_sign_negative()) && (n_abs & 1 != 0);
    if n_abs == 1 {
        return j1(if sign_out { -x.abs() } else { x.abs() });
    }
    if x.is_infinite() || x.is_zero() {
        // A (-1)^n-signed zero at both, as the binary64 routine.
        return if sign_out { T::NEG_ZERO } else { T::ZERO };
    }
    T::from_ext_rounded(special::jn(n, x.to_ext(), T::PREC), true)
}

pub(crate) fn yn<T: Format>(n: i32, x: T) -> T {
    if x.is_nan() {
        return x.quiet_nan();
    }
    if x.is_zero() {
        let pos_inf = n < 0 && (n.unsigned_abs() & 1 != 0);
        return T::div_by_zero(!pos_inf);
    }
    if x.is_sign_negative() {
        return T::domain_nan();
    }
    if x.is_infinite() {
        return T::ZERO;
    }
    if n == 0 {
        return y0(x);
    }
    T::from_ext_rounded(special::yn(n, x.to_ext(), T::PREC), true)
}

/// Defines the public routine family of a format as thin wrappers over this
/// module's generic implementations.
macro_rules! ext_libm_api {
    ($T:ident) => {
        /// Classify `x` into `FP_NAN`, `FP_INFINITE`, `FP_ZERO`, `FP_SUBNORMAL`, or `FP_NORMAL`.
        #[inline]
        pub fn fpclassify(x: $T) -> i32 {
            $crate::math::ext::libm::fpclassify(x)
        }

        /// Magnitude of `x` with the sign bit of `y`.
        #[inline]
        pub fn copysign(x: $T, y: $T) -> $T {
            $crate::math::ext::libm::copysign(x, y)
        }

        /// Next representable value after `x` toward `y`.
        #[inline]
        pub fn nextafter(x: $T, y: $T) -> $T {
            $crate::math::ext::libm::nextafter(x, y)
        }

        /// Whether `x` is finite.
        #[inline]
        pub fn isfinite(x: $T) -> bool {
            $crate::math::ext::libm::isfinite(x)
        }

        /// Whether `x` is `±∞`.
        #[inline]
        pub fn isinf(x: $T) -> bool {
            $crate::math::ext::libm::isinf(x)
        }

        /// Whether `x` is NaN (or unsupported x87 encoding).
        #[inline]
        pub fn isnan(x: $T) -> bool {
            $crate::math::ext::libm::isnan(x)
        }

        /// Whether `x` has its sign bit set.
        #[inline]
        pub fn signbit(x: $T) -> bool {
            $crate::math::ext::libm::signbit(x)
        }

        /// Absolute value of `x`.
        #[inline]
        pub fn fabs(x: $T) -> $T {
            $crate::math::ext::libm::fabs(x)
        }

        /// Positive difference `max(x - y, 0.0)`.
        #[inline]
        pub fn fdim(x: $T, y: $T) -> $T {
            $crate::math::ext::libm::fdim(x, y)
        }

        /// Maximum of `x` and `y` (`+0.0 > -0.0`, NaN returns other operand).
        #[inline]
        pub fn fmax(x: $T, y: $T) -> $T {
            $crate::math::ext::libm::fmax(x, y)
        }

        /// Minimum of `x` and `y` (`-0.0 < +0.0`, NaN returns other operand).
        #[inline]
        pub fn fmin(x: $T, y: $T) -> $T {
            $crate::math::ext::libm::fmin(x, y)
        }

        /// Split `x` into normalized `(mantissa in [0.5, 1.0), exponent)`.
        #[inline]
        pub fn frexp(x: $T) -> ($T, i32) {
            $crate::math::ext::libm::frexp(x)
        }

        /// Scale `x` by `2^n` with exact IEEE 754 rounding and flags.
        #[inline]
        pub fn scalbn(x: $T, n: i32) -> $T {
            $crate::math::ext::libm::scalbn(x, n)
        }

        /// Alias for [`scalbn`].
        #[inline]
        pub fn ldexp(x: $T, n: i32) -> $T {
            $crate::math::ext::libm::ldexp(x, n)
        }

        /// Scale `x` by `2^n` (`i64` exponent).
        #[inline]
        pub fn scalbln(x: $T, n: i64) -> $T {
            $crate::math::ext::libm::scalbln(x, n)
        }

        /// Unbiased base-2 exponent of `x` as the format.
        #[inline]
        pub fn logb(x: $T) -> $T {
            $crate::math::ext::libm::logb(x)
        }

        /// Unbiased base-2 exponent of `x` as `i32`.
        #[inline]
        pub fn ilogb(x: $T) -> i32 {
            $crate::math::ext::libm::ilogb(x)
        }

        /// Split `x` into `(fractional, integral)` parts.
        #[inline]
        pub fn modf(x: $T) -> ($T, $T) {
            $crate::math::ext::libm::modf(x)
        }

        /// Truncate `x` toward zero to an integer (exact, no `INEXACT`).
        #[inline]
        pub fn trunc(x: $T) -> $T {
            $crate::math::ext::libm::trunc(x)
        }

        /// Largest integer not greater than `x` (exact, no `INEXACT`).
        #[inline]
        pub fn floor(x: $T) -> $T {
            $crate::math::ext::libm::floor(x)
        }

        /// Smallest integer not less than `x` (exact, no `INEXACT`).
        #[inline]
        pub fn ceil(x: $T) -> $T {
            $crate::math::ext::libm::ceil(x)
        }

        /// Nearest integer to `x`, ties away from zero (no `INEXACT`).
        #[inline]
        pub fn round(x: $T) -> $T {
            $crate::math::ext::libm::round(x)
        }

        /// Round `x` to an integer in the active rounding mode without raising `INEXACT`.
        #[inline]
        pub fn nearbyint(x: $T) -> $T {
            $crate::math::ext::libm::nearbyint(x)
        }

        /// Round `x` to an integer in the active rounding mode, raising `INEXACT` if changed.
        #[inline]
        pub fn rint(x: $T) -> $T {
            $crate::math::ext::libm::rint(x)
        }

        /// Round `x` to `i64` using the active rounding mode.
        #[inline]
        pub fn lrint(x: $T) -> i64 {
            $crate::math::ext::libm::lrint(x)
        }

        /// Alias for [`lrint`].
        #[inline]
        pub fn llrint(x: $T) -> i64 {
            $crate::math::ext::libm::llrint(x)
        }

        /// Round `x` to nearest `i64` (ties away from zero, no `INEXACT`).
        #[inline]
        pub fn lround(x: $T) -> i64 {
            $crate::math::ext::libm::lround(x)
        }

        /// Alias for [`lround`].
        #[inline]
        pub fn llround(x: $T) -> i64 {
            $crate::math::ext::libm::llround(x)
        }

        /// Exact IEEE 754 `fmod` on the format.
        #[inline]
        pub fn fmod(x: $T, y: $T) -> $T {
            $crate::math::ext::libm::fmod(x, y)
        }

        /// Exact IEEE 754 `remquo` on the format.
        #[inline]
        pub fn remquo(x: $T, y: $T) -> ($T, i32) {
            $crate::math::ext::libm::remquo(x, y)
        }

        /// Exact IEEE 754 `remainder` on the format.
        #[inline]
        pub fn remainder(x: $T, y: $T) -> $T {
            $crate::math::ext::libm::remainder(x, y)
        }

        /// Correctly rounded square root (exact integer square root with an exact
        /// remainder test; no `INEXACT` for exact results).
        #[inline]
        pub fn sqrt(x: $T) -> $T {
            $crate::math::ext::libm::sqrt(x)
        }

        /// Correctly rounded fused multiply-add `a * b + c` (exact product and sum,
        /// one rounding).
        #[inline]
        pub fn fma(a: $T, b: $T, c: $T) -> $T {
            $crate::math::ext::libm::fma(a, b, c)
        }

        /// Cube root `x^(1/3)` (exact cubes are returned exactly, without `INEXACT`).
        #[inline]
        pub fn cbrt(x: $T) -> $T {
            $crate::math::ext::libm::cbrt(x)
        }

        /// Euclidean norm `sqrt(x^2 + y^2)` without spurious overflow/underflow (exact
        /// sum of squares and exact integer square root: correctly rounded).
        #[inline]
        pub fn hypot(x: $T, y: $T) -> $T {
            $crate::math::ext::libm::hypot(x, y)
        }

        /// Natural exponential `e^x`.
        #[inline]
        pub fn exp(x: $T) -> $T {
            $crate::math::ext::libm::exp(x)
        }

        /// Base-2 exponential `2^x`.
        #[inline]
        pub fn exp2(x: $T) -> $T {
            $crate::math::ext::libm::exp2(x)
        }

        /// Base-10 exponential `10^x`.
        #[inline]
        pub fn exp10(x: $T) -> $T {
            $crate::math::ext::libm::exp10(x)
        }

        /// `e^x - 1`.
        #[inline]
        pub fn expm1(x: $T) -> $T {
            $crate::math::ext::libm::expm1(x)
        }

        /// Natural logarithm `ln(x)`.
        #[inline]
        pub fn ln(x: $T) -> $T {
            $crate::math::ext::libm::ln(x)
        }

        /// Base-2 logarithm `log2(x)`.
        #[inline]
        pub fn log2(x: $T) -> $T {
            $crate::math::ext::libm::log2(x)
        }

        /// Base-10 logarithm `log10(x)`.
        #[inline]
        pub fn log10(x: $T) -> $T {
            $crate::math::ext::libm::log10(x)
        }

        /// `ln(1 + x)`.
        #[inline]
        pub fn log1p(x: $T) -> $T {
            $crate::math::ext::libm::log1p(x)
        }

        /// Sine `sin(x)`.
        #[inline]
        pub fn sin(x: $T) -> $T {
            $crate::math::ext::libm::sin(x)
        }

        /// Cosine `cos(x)`.
        #[inline]
        pub fn cos(x: $T) -> $T {
            $crate::math::ext::libm::cos(x)
        }

        /// Tangent `tan(x)`.
        #[inline]
        pub fn tan(x: $T) -> $T {
            $crate::math::ext::libm::tan(x)
        }

        /// Simultaneous `(sin(x), cos(x))`.
        #[inline]
        pub fn sincos(x: $T) -> ($T, $T) {
            $crate::math::ext::libm::sincos(x)
        }

        /// Arcsine `asin(x)`.
        #[inline]
        pub fn asin(x: $T) -> $T {
            $crate::math::ext::libm::asin(x)
        }

        /// Arccosine `acos(x)`.
        #[inline]
        pub fn acos(x: $T) -> $T {
            $crate::math::ext::libm::acos(x)
        }

        /// Arctangent `atan(x)`.
        #[inline]
        pub fn atan(x: $T) -> $T {
            $crate::math::ext::libm::atan(x)
        }

        /// Four-quadrant arctangent `atan2(y, x)`.
        #[inline]
        pub fn atan2(y: $T, x: $T) -> $T {
            $crate::math::ext::libm::atan2(y, x)
        }

        /// Hyperbolic sine `sinh(x)`.
        #[inline]
        pub fn sinh(x: $T) -> $T {
            $crate::math::ext::libm::sinh(x)
        }

        /// Hyperbolic cosine `cosh(x)`.
        #[inline]
        pub fn cosh(x: $T) -> $T {
            $crate::math::ext::libm::cosh(x)
        }

        /// Hyperbolic tangent `tanh(x)`.
        #[inline]
        pub fn tanh(x: $T) -> $T {
            $crate::math::ext::libm::tanh(x)
        }

        /// Inverse hyperbolic sine `asinh(x)`.
        #[inline]
        pub fn asinh(x: $T) -> $T {
            $crate::math::ext::libm::asinh(x)
        }

        /// Inverse hyperbolic cosine `acosh(x)`.
        #[inline]
        pub fn acosh(x: $T) -> $T {
            $crate::math::ext::libm::acosh(x)
        }

        /// Inverse hyperbolic tangent `atanh(x)`.
        #[inline]
        pub fn atanh(x: $T) -> $T {
            $crate::math::ext::libm::atanh(x)
        }

        /// Power function `x^y`.
        #[inline]
        pub fn pow(x: $T, y: $T) -> $T {
            $crate::math::ext::libm::pow(x, y)
        }

        /// Error function `erf(x)`.
        #[inline]
        pub fn erf(x: $T) -> $T {
            $crate::math::ext::libm::erf(x)
        }

        /// Complementary error function `erfc(x)`.
        #[inline]
        pub fn erfc(x: $T) -> $T {
            $crate::math::ext::libm::erfc(x)
        }

        /// Natural logarithm of `|Gamma(x)|` and sign of `Gamma(x)`.
        #[inline]
        pub fn lgamma_r(x: $T) -> ($T, i32) {
            $crate::math::ext::libm::lgamma_r(x)
        }

        /// Natural logarithm of `|Gamma(x)|`.
        #[inline]
        pub fn lgamma(x: $T) -> $T {
            $crate::math::ext::libm::lgamma(x)
        }

        /// Gamma function `Gamma(x)`.
        #[inline]
        pub fn tgamma(x: $T) -> $T {
            $crate::math::ext::libm::tgamma(x)
        }

        /// Bessel function `J_0(x)`.
        #[inline]
        pub fn j0(x: $T) -> $T {
            $crate::math::ext::libm::j0(x)
        }

        /// Bessel function `J_1(x)`.
        #[inline]
        pub fn j1(x: $T) -> $T {
            $crate::math::ext::libm::j1(x)
        }

        /// Bessel function `Y_0(x)`.
        #[inline]
        pub fn y0(x: $T) -> $T {
            $crate::math::ext::libm::y0(x)
        }

        /// Bessel function `Y_1(x)`.
        #[inline]
        pub fn y1(x: $T) -> $T {
            $crate::math::ext::libm::y1(x)
        }

        /// Bessel function `J_n(x)`.
        #[inline]
        pub fn jn(n: i32, x: $T) -> $T {
            $crate::math::ext::libm::jn(n, x)
        }

        /// Bessel function `Y_n(x)`.
        #[inline]
        pub fn yn(n: i32, x: $T) -> $T {
            $crate::math::ext::libm::yn(n, x)
        }
    };
}
pub(crate) use ext_libm_api;
