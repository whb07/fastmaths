//! Test helpers shared by the `f80` / `f128` test suites: IEEE flag access,
//! rounding-mode lists, and MPFR reference rounding to an arbitrary binary format.

#![allow(dead_code, clippy::type_complexity)]

#[cfg(all(
    any(target_os = "linux", target_os = "macos"),
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
mod fenv {
    unsafe extern "C" {
        fn feclearexcept(flags: i32) -> i32;
        fn fetestexcept(flags: i32) -> i32;
    }

    pub(crate) const FE_INVALID: i32 = 1;
    #[cfg(target_arch = "x86_64")]
    pub(crate) const FE_DIVBYZERO: i32 = 4;
    #[cfg(target_arch = "x86_64")]
    pub(crate) const FE_OVERFLOW: i32 = 8;
    #[cfg(target_arch = "x86_64")]
    pub(crate) const FE_UNDERFLOW: i32 = 16;
    #[cfg(target_arch = "x86_64")]
    pub(crate) const FE_INEXACT: i32 = 32;
    #[cfg(target_arch = "x86_64")]
    pub(crate) const FE_ALL: i32 = 0x3d;
    #[cfg(target_arch = "aarch64")]
    pub(crate) const FE_DIVBYZERO: i32 = 2;
    #[cfg(target_arch = "aarch64")]
    pub(crate) const FE_OVERFLOW: i32 = 4;
    #[cfg(target_arch = "aarch64")]
    pub(crate) const FE_UNDERFLOW: i32 = 8;
    #[cfg(target_arch = "aarch64")]
    pub(crate) const FE_INEXACT: i32 = 16;
    #[cfg(target_arch = "aarch64")]
    pub(crate) const FE_ALL: i32 = 0x1f;

    /// Run `f` in rounding mode `mode` and return its result and the raised flags.
    pub(crate) fn with_flags<T>(mode: i32, f: impl FnOnce() -> T) -> (T, i32) {
        crate::test_rounding::with_rounding_mode(mode, || unsafe {
            assert_eq!(feclearexcept(FE_ALL), 0);
            let r = core::hint::black_box(f());
            (r, fetestexcept(FE_ALL))
        })
    }

    pub(crate) use crate::test_rounding::{FE_DOWNWARD, FE_TONEAREST, FE_TOWARDZERO, FE_UPWARD};

    /// All four rounding modes.
    pub(crate) const MODES: [i32; 4] = [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO];
}

#[cfg(all(
    any(target_os = "linux", target_os = "macos"),
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
pub(crate) use fenv::*;

/// Small deterministic xorshift generator for reproducible fuzzing.
pub(crate) struct XorShift(pub u64);

impl XorShift {
    pub(crate) fn next(&mut self) -> u64 {
        let mut s = self.0;
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        self.0 = s;
        s
    }

    /// Random significand bits with long runs of ones/zeros (stress for sticky bits).
    pub(crate) fn pattern(&mut self) -> u128 {
        let r = ((self.next() as u128) << 64) | self.next() as u128;
        match self.next() % 6 {
            0 => r,
            1 => r | ((1u128 << (self.next() % 100)) - 1),
            2 => r & !((1u128 << (self.next() % 120)) - 1),
            3 => r & 0xff,
            4 => !0u128 << (self.next() % 110),
            _ => (r >> (self.next() % 120)) ^ (!0u128 >> 20),
        }
    }
}

#[cfg(feature = "mpfr")]
pub(crate) mod mpfr {
    use super::super::libm::{self, Format};
    use core::cmp::Ordering;
    use core::fmt::Debug;
    use core::ops::Div;
    use rug::float::Round;
    use rug::ops::{AssignRound, PowAssignRound};
    use rug::{Assign, Float, Integer};

    pub(crate) const REF_PREC: u32 = 1200;
    pub(crate) const TEST_PREC: u32 = 256;

    #[cfg(all(
        any(target_os = "linux", target_os = "macos"),
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    pub(crate) fn round_of(mode: i32) -> Round {
        match mode {
            m if m == super::FE_DOWNWARD => Round::Down,
            m if m == super::FE_UPWARD => Round::Up,
            m if m == super::FE_TOWARDZERO => Round::Zero,
            _ => Round::Nearest,
        }
    }

    /// Exact conversion of any `Format` value (finite, zero, or infinite) to a `prec`-bit `Float`.
    pub(crate) fn format_to_mpfr<T: Format>(x: T, prec: u32) -> Float {
        if x.is_zero() {
            let z = Float::with_val(prec, 0);
            return if x.is_sign_negative() { -z } else { z };
        }
        if x.is_infinite() {
            return Float::with_val(
                prec,
                if x.is_sign_negative() {
                    rug::float::Special::NegInfinity
                } else {
                    rug::float::Special::Infinity
                },
            );
        }
        let e = x.to_ext();
        let m = e.hi >> (128 - T::PREC);
        let mut f = Float::with_val(prec, Integer::from(m));
        f <<= e.exp - (T::PREC as i32 - 1);
        if e.sign { -f } else { f }
    }

    /// ULP distance of `got` from `exact` in format `T`.
    pub(crate) fn format_ulp_err<T: Format>(got: T, exact: &Float) -> f64 {
        if !got.is_finite() || !exact.is_finite() {
            return if (got.is_infinite()
                && exact.is_infinite()
                && got.is_sign_negative() == exact.is_sign_negative())
                || (got.is_nan() && exact.is_nan())
            {
                0.0
            } else {
                f64::INFINITY
            };
        }
        if exact.is_zero() {
            return if got.is_zero() && got.is_sign_negative() == exact.is_sign_negative() {
                0.0
            } else {
                f64::INFINITY
            };
        }
        let exp = (exact.get_exp().unwrap_or(-16381) - 1).max(-16382) - (T::PREC as i32 - 1);
        let gf = format_to_mpfr(got, TEST_PREC);
        let diff = Float::with_val(TEST_PREC, exact - gf);
        (diff.abs() >> exp).to_f64()
    }

    /// Assert `got` matches `exact` within `lim` ULPs (handling overflow/underflow into `T`).
    pub(crate) fn check_format_val<T: Format + Debug>(
        name: &str,
        ctx: impl core::fmt::Display,
        got: T,
        exact: &Float,
        lim: f64,
    ) {
        if exact.is_finite() && !exact.is_zero() {
            let e = exact.get_exp().unwrap_or(0) - 1;
            if e > 16383 {
                assert!(
                    got.is_infinite() && got.is_sign_negative() == exact.is_sign_negative(),
                    "{name}({ctx}) expected inf, got {got:?}"
                );
                return;
            }
            if e < -16382 - T::PREC as i32 {
                assert!(
                    got.is_zero() && got.is_sign_negative() == exact.is_sign_negative(),
                    "{name}({ctx}) expected 0, got {got:?}"
                );
                return;
            }
        }
        let err = format_ulp_err(got, exact);
        assert!(err < lim, "{name}({ctx}): got {got:?}, err {err:.4} ULP");
    }

    /// Shared sweep of every unary, Bessel, gamma, and binary routine for `T` against 256-bit MPFR.
    pub(crate) fn check_all_routines<T>(xs: &[T], bvals: &[T], pi: T)
    where
        T: Format + Div<Output = T> + From<f64> + Debug,
    {
        type UnaryFn<T> = (&'static str, fn(T) -> T, fn(&mut Float, Round) -> Ordering);
        let unary: [UnaryFn<T>; 28] = [
            ("exp", libm::exp, Float::exp_round),
            ("exp2", libm::exp2, Float::exp2_round),
            ("exp10", libm::exp10, Float::exp10_round),
            ("expm1", libm::expm1, Float::exp_m1_round),
            ("ln", libm::ln, Float::ln_round),
            ("log2", libm::log2, Float::log2_round),
            ("log10", libm::log10, Float::log10_round),
            ("log1p", libm::log1p, Float::ln_1p_round),
            ("sin", libm::sin, Float::sin_round),
            ("cos", libm::cos, Float::cos_round),
            ("tan", libm::tan, Float::tan_round),
            ("asin", libm::asin, Float::asin_round),
            ("acos", libm::acos, Float::acos_round),
            ("atan", libm::atan, Float::atan_round),
            ("sinh", libm::sinh, Float::sinh_round),
            ("cosh", libm::cosh, Float::cosh_round),
            ("tanh", libm::tanh, Float::tanh_round),
            ("asinh", libm::asinh, Float::asinh_round),
            ("acosh", libm::acosh, Float::acosh_round),
            ("atanh", libm::atanh, Float::atanh_round),
            ("sqrt", libm::sqrt, Float::sqrt_round),
            ("cbrt", libm::cbrt, Float::cbrt_round),
            ("erf", libm::erf, Float::erf_round),
            ("erfc", libm::erfc, Float::erfc_round),
            ("tgamma", libm::tgamma, Float::gamma_round),
            ("j0", libm::j0, Float::j0_round),
            ("j1", libm::j1, Float::j1_round),
            ("y0", libm::y0, Float::y0_round),
        ];

        for (name, f, op) in unary {
            for &x in xs {
                for sx in [x, -x] {
                    if matches!(name, "j0" | "j1" | "y0" | "tgamma") && sx.to_ext().exp > 500 {
                        continue;
                    }
                    let got = f(sx);
                    let mut v = format_to_mpfr(sx, TEST_PREC);
                    op(&mut v, Round::Nearest);
                    check_format_val(name, format_args!("{sx:?}"), got, &v, 1.0);
                }
            }
        }

        for &xf in &[0.1, 0.5, 1.5, 5.5, 25.0, 60.0] {
            let x = T::from(xf);
            let mut vy1 = format_to_mpfr(x, TEST_PREC);
            vy1.y1_round(Round::Nearest);
            assert!(format_ulp_err(libm::y1(x), &vy1) < 1.0, "y1({x:?})");

            for sx in [x, -x] {
                let (lv, ls) = libm::lgamma_r(sx);
                let mut vlg = format_to_mpfr(sx, TEST_PREC);
                let (ord, _) = vlg.ln_abs_gamma_round(Round::Nearest);
                assert!(format_ulp_err(lv, &vlg) < 1.0, "lgamma_r({sx:?})");
                if sx != T::from(-25.0) && sx != T::from(-60.0) {
                    assert_eq!(ls, if ord == Ordering::Less { -1 } else { 1 });
                }
            }

            for n in [-3, -1, 0, 1, 2, 7] {
                let mut vjn = format_to_mpfr(x, TEST_PREC);
                vjn.jn_round(n, Round::Nearest);
                assert!(format_ulp_err(libm::jn(n, x), &vjn) < 1.0, "jn({n}, {x:?})");
                let mut vyn = format_to_mpfr(x, TEST_PREC);
                vyn.yn_round(n, Round::Nearest);
                assert!(format_ulp_err(libm::yn(n, x), &vyn) < 1.0, "yn({n}, {x:?})");
            }
        }

        let fpi = format_to_mpfr(pi, TEST_PREC);
        for &a in bvals {
            let fa = format_to_mpfr(a, TEST_PREC);
            for &b in bvals {
                let fb = format_to_mpfr(b, TEST_PREC);
                assert!(format_ulp_err(a + b, &Float::with_val(TEST_PREC, &fa + &fb)) <= 0.5);
                assert!(format_ulp_err(a - b, &Float::with_val(TEST_PREC, &fa - &fb)) <= 0.5);
                assert!(format_ulp_err(a * b, &Float::with_val(TEST_PREC, &fa * &fb)) <= 0.5);
                assert!(format_ulp_err(a / b, &Float::with_val(TEST_PREC, &fa / &fb)) <= 0.5);
                let mut vh = fa.clone();
                vh.hypot_round(&fb, Round::Nearest);
                assert!(format_ulp_err(libm::hypot(a, b), &vh) <= 0.5);
                let mut vat = fa.clone();
                vat.atan2_round(&fb, Round::Nearest);
                assert!(format_ulp_err(libm::atan2(a, b), &vat) < 1.0);
                if a > T::ZERO {
                    let mut vp = fa.clone();
                    vp.pow_assign_round(&fb, Round::Nearest);
                    assert!(format_ulp_err(libm::pow(a, b), &vp) < 1.0);
                }
                let mut vfma = fa.clone();
                vfma.mul_add_round(&fb, &fpi, Round::Nearest);
                assert!(format_ulp_err(libm::fma(a, b, pi), &vfma) <= 0.5);
            }
        }
    }

    #[cfg(all(
        any(target_os = "linux", target_os = "macos"),
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    pub(crate) fn check_directed_rounding<T>()
    where
        T: Format + Div<Output = T> + From<f64> + Debug,
    {
        let x = T::from(1.3);
        let y = T::from(2.7);
        let fx = format_to_mpfr(x, TEST_PREC);
        let exact_q = Float::with_val(TEST_PREC, &fx / format_to_mpfr(y, TEST_PREC));
        for mode in super::MODES {
            let round = round_of(mode);
            let (got_exp, _) = super::with_flags(mode, || libm::exp(x));
            let mut ref_exp = Float::with_val(T::PREC, &fx);
            ref_exp.exp_round(round);
            assert_eq!(
                format_ulp_err(got_exp, &ref_exp),
                0.0,
                "exp directed mode {mode:#x}"
            );
            let (got_div, _) = super::with_flags(mode, || x / y);
            let mut q = Float::new(T::PREC);
            q.assign_round(&exact_q, round);
            assert_eq!(
                format_ulp_err(got_div, &q),
                0.0,
                "div directed mode {mode:#x}"
            );
        }
    }

    /// Proptest body shared by `f80` and `f128`, reusing one scratch `Float` to avoid alloc churn.
    pub(crate) fn check_proptest_case<T>(x: T, y: T)
    where
        T: Format + Div<Output = T> + Debug,
    {
        let fx = format_to_mpfr(x, TEST_PREC);
        let fy = format_to_mpfr(y, TEST_PREC);
        let mut v = Float::new(TEST_PREC);
        let ctx = format_args!("{x:?}, {y:?}");
        v.assign(&fx + &fy);
        check_format_val("add", ctx, x + y, &v, 0.501);
        v.assign(&fx * &fy);
        check_format_val("mul", ctx, x * y, &v, 0.501);
        if !y.is_zero() {
            v.assign(&fx / &fy);
            check_format_val("div", ctx, x / y, &v, 0.501);
        }
        v.assign(&fx);
        v.exp_round(Round::Nearest);
        check_format_val("exp", ctx, libm::exp(x), &v, 1.0);
        v.assign(&fx);
        v.ln_round(Round::Nearest);
        check_format_val("ln", ctx, libm::ln(x), &v, 1.0);
        v.assign(&fx);
        v.sin_round(Round::Nearest);
        check_format_val("sin", ctx, libm::sin(x), &v, 1.0);
        v.assign(&fx);
        v.cos_round(Round::Nearest);
        check_format_val("cos", ctx, libm::cos(x), &v, 1.0);
        v.assign(&fx);
        v.atan_round(Round::Nearest);
        check_format_val("atan", ctx, libm::atan(x), &v, 1.0);
        v.assign(&fx);
        v.sqrt_round(Round::Nearest);
        check_format_val("sqrt", ctx, libm::sqrt(x), &v, 0.501);
        v.assign(&fx);
        v.cbrt_round(Round::Nearest);
        check_format_val("cbrt", ctx, libm::cbrt(x), &v, 1.0);
    }

    /// Exact `a + b` (precision grows with the exponent gap, so nothing is lost).
    pub(crate) fn exact_add(a: &Float, b: &Float) -> Float {
        let (Some(ea), Some(eb)) = (a.get_exp(), b.get_exp()) else {
            return Float::with_val(REF_PREC.max(a.prec()).max(b.prec()), a + b);
        };
        let p = a.prec().max(b.prec()) + ea.abs_diff(eb) + 8;
        Float::with_val(p, a + b)
    }

    /// Correctly round `v` to a binary format with `prec` significand bits and
    /// exponent range `[emin, emax]` (gradual underflow, IEEE overflow rules).
    /// Returns `None` for a NaN, otherwise `(negative, kind)` where `kind` is
    /// `Err(())` for infinity or `Ok((integer significand, quantum exponent))`
    /// with value `sig * 2^q` (`sig == 0` for zero).
    pub(crate) fn round_to_format(
        v: &Float,
        prec: u32,
        emin: i32,
        emax: i32,
        round: Round,
    ) -> Option<(bool, Result<(u128, i32), ()>)> {
        if v.is_nan() {
            return None;
        }
        let neg = v.is_sign_negative();
        if v.is_infinite() {
            return Some((neg, Err(())));
        }
        if v.is_zero() {
            return Some((neg, Ok((0, emin - (prec as i32 - 1)))));
        }
        let e = v.get_exp().unwrap() - 1;
        let q = e.max(emin) - (prec as i32 - 1);
        let scaled = Float::with_val(v.prec(), v >> q);
        let (n, _) = scaled.to_integer_round(round).unwrap();
        let mut sig: u128 = Integer::from(n.abs_ref()).to_u128().unwrap();
        let mut q = q;
        if sig >> prec != 0 {
            sig >>= 1;
            q += 1;
        }
        let max_q = emax - (prec as i32 - 1);
        if q > max_q {
            let to_max = match round {
                Round::Zero => true,
                Round::Down => !neg,
                Round::Up => neg,
                _ => false,
            };
            return Some((
                neg,
                if to_max {
                    Ok(((1u128 << prec) - 1, max_q))
                } else {
                    Err(())
                },
            ));
        }
        Some((neg, Ok((sig, q))))
    }
}
