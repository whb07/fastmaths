//! Tests for `fastmaths::f128` (IEEE 754 `binary128`): ABI layout, exact arithmetic,
//! rounding, remainders, and MPFR `prec = 113` verification across all 4 rounding modes.

use super::*;

#[test]
fn f128_abi_layout_and_exact_identities() {
    assert_eq!(core::mem::size_of::<F128>(), 16);
    assert_eq!(core::mem::align_of::<F128>(), 16);

    let x = F128::PI;
    assert_eq!(F128::from_le_bytes(x.to_le_bytes()).to_bits(), x.to_bits());
    assert_eq!(F128::from_f64(1.5).to_f64(), 1.5);
    assert_eq!(sqrt(F128::from_u64(4)), F128::TWO);
    assert_eq!(cbrt(F128::from_u64(27)), F128::from_u64(3));
    assert_eq!(
        hypot(F128::from_u64(3), F128::from_u64(4)),
        F128::from_u64(5)
    );
    assert_eq!(
        fma(F128::from_u64(2), F128::from_u64(3), F128::from_u64(4)),
        F128::from_u64(10)
    );
    assert_eq!(fmod(F128::from_f64(5.5), F128::TWO), F128::from_f64(1.5));
    assert_eq!(remquo(F128::from_u64(3), F128::TWO), (F128::NEG_ONE, 2));
    assert_eq!(fpclassify(F128::MIN_SUBNORMAL), FP_SUBNORMAL);
    assert_eq!(ilogb(F128::MIN_SUBNORMAL), -16494);
    assert_eq!(nextafter(F128::ZERO, F128::ONE), F128::MIN_SUBNORMAL);
    assert_eq!(nextafter(F128::MAX, F128::INFINITY), F128::INFINITY);
}

/// A `hypot` whose root is within a few units of a power of two (its square
/// root estimate used to wrap around and the correction to step 2^127
/// times); `j1` and `jn` as signed zeros at infinity, like the `f64`
/// routines; and a negative non-integer whose floor has 2^63 as its low 64
/// bits (the parity test used to overflow in a debug build).
#[test]
fn f128_review_regressions() {
    assert_eq!(hypot(F128::MAX, scalbn(F128::MAX, -56)), F128::INFINITY);
    assert_eq!(j1(F128::NEG_INFINITY).to_bits(), F128::NEG_ZERO.to_bits());
    assert_eq!(j1(F128::INFINITY).to_bits(), F128::ZERO.to_bits());
    assert_eq!(
        jn(3, F128::NEG_INFINITY).to_bits(),
        F128::NEG_ZERO.to_bits()
    );
    assert_eq!(jn(-3, F128::INFINITY).to_bits(), F128::NEG_ZERO.to_bits());
    assert_eq!(jn(2, F128::NEG_INFINITY).to_bits(), F128::ZERO.to_bits());
    // -(3 * 2^63 - 1/2): floor(x) = -3 * 2^63 is even, so Gamma(x) > 0.
    let x = F128::from_bits((1 << 127) | ((16383 + 64) << 112) | (u128::from(u64::MAX) << 47));
    assert_eq!(tgamma(x).to_bits(), F128::ZERO.to_bits());
    assert_eq!(lgamma_r(x).1, 1);
}

#[cfg(feature = "mpfr")]
mod mpfr_f128 {
    use super::*;
    use core::cmp::Ordering;
    use rug::float::Round;
    use rug::ops::{AssignRound, PowAssignRound};
    use rug::{Float, Integer};

    const REF_PREC: u32 = 256;

    fn f128_to_mpfr(x: F128) -> Float {
        if x.is_zero() {
            let mut z = Float::with_val(REF_PREC, 0);
            if x.is_sign_negative() {
                z = -z;
            }
            return z;
        }
        if x.is_infinite() {
            return Float::with_val(
                REF_PREC,
                if x.is_sign_negative() {
                    rug::float::Special::NegInfinity
                } else {
                    rug::float::Special::Infinity
                },
            );
        }
        let e = x.to_ext();
        let m = e.hi >> 15; // 113-bit integer
        let mut f = Float::with_val(REF_PREC, Integer::from(m));
        f <<= e.exp - 112;
        if e.sign {
            f = -f;
        }
        f
    }

    fn ulp_err_f128(got: F128, exact: &Float) -> f64 {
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
        let exp = (exact.get_exp().unwrap_or(-16381) - 1).max(-16382) - 112;
        let gf = f128_to_mpfr(got);
        let diff = Float::with_val(REF_PREC, exact - gf);
        (diff.abs() >> exp).to_f64()
    }

    #[test]
    fn f128_all_routines_match_mpfr_within_1_ulp() {
        let xs: [F128; 17] = [
            F128::MIN_SUBNORMAL,
            F128::MIN_POSITIVE,
            F128::from_f64(1e-20),
            F128::from_f64(1e-5),
            F128::from_f64(0.1),
            F128::from_f64(0.5),
            F128::from_f64(1.0),
            F128::from_f64(1.5),
            F128::PI,
            F128::from_f64(10.0),
            F128::from_f64(50.0),
            F128::from_f64(100.0),
            F128::from_f64(1e20),
            F128::from_bits(0x5000_921f_b544_42d1_8469_898c_c517_01b8), // ~pi * 2^4096
            F128::MAX,
            F128::from_bits(0x3fff_0000_0000_0000_0000_0000_0000_0001), // 1 + 2^-112
            F128::ZERO,
        ];

        type UnaryFn = (
            &'static str,
            fn(F128) -> F128,
            fn(&mut Float, Round) -> Ordering,
        );
        let unary: [UnaryFn; 28] = [
            ("exp", exp, Float::exp_round),
            ("exp2", exp2, Float::exp2_round),
            ("exp10", exp10, Float::exp10_round),
            ("expm1", expm1, Float::exp_m1_round),
            ("ln", ln, Float::ln_round),
            ("log2", log2, Float::log2_round),
            ("log10", log10, Float::log10_round),
            ("log1p", log1p, Float::ln_1p_round),
            ("sin", sin, Float::sin_round),
            ("cos", cos, Float::cos_round),
            ("tan", tan, Float::tan_round),
            ("asin", asin, Float::asin_round),
            ("acos", acos, Float::acos_round),
            ("atan", atan, Float::atan_round),
            ("sinh", sinh, Float::sinh_round),
            ("cosh", cosh, Float::cosh_round),
            ("tanh", tanh, Float::tanh_round),
            ("asinh", asinh, Float::asinh_round),
            ("acosh", acosh, Float::acosh_round),
            ("atanh", atanh, Float::atanh_round),
            ("sqrt", sqrt, Float::sqrt_round),
            ("cbrt", cbrt, Float::cbrt_round),
            ("erf", erf, Float::erf_round),
            ("erfc", erfc, Float::erfc_round),
            ("tgamma", tgamma, Float::gamma_round),
            ("j0", j0, Float::j0_round),
            ("j1", j1, Float::j1_round),
            ("y0", y0, Float::y0_round),
        ];

        for (name, f, op) in unary {
            for &x in &xs {
                for sx in [x, -x] {
                    if matches!(name, "j0" | "j1" | "y0" | "tgamma") && sx.to_ext().exp > 500 {
                        continue;
                    }
                    let got = f(sx);
                    let mut v = f128_to_mpfr(sx);
                    op(&mut v, Round::Nearest);
                    if v.is_finite() && !v.is_zero() {
                        let e = v.get_exp().unwrap_or(0) - 1;
                        if e > 16383 {
                            assert!(
                                got.is_infinite() && got.is_sign_negative() == v.is_sign_negative(),
                                "{name}({sx:?}) expected inf, got {got:?}"
                            );
                            continue;
                        }
                        if e < -16495 {
                            assert!(
                                got.is_zero() && got.is_sign_negative() == v.is_sign_negative(),
                                "{name}({sx:?}) expected 0, got {got:?}"
                            );
                            continue;
                        }
                    }
                    let err = ulp_err_f128(got, &v);
                    assert!(err < 1.0, "{name}({sx:?}): got {got:?}, err {err:.4} ULP");
                }
            }
        }

        // y1, lgamma_r, jn, yn, +, -, *, /, fma, hypot, atan2, pow
        for &x in &[
            F128::from_f64(0.1),
            F128::from_f64(0.5),
            F128::from_f64(1.5),
            F128::from_f64(5.5),
            F128::from_f64(25.0),
            F128::from_f64(60.0),
        ] {
            let mut vy1 = f128_to_mpfr(x);
            vy1.y1_round(Round::Nearest);
            assert!(ulp_err_f128(y1(x), &vy1) < 1.0, "y1({x:?})");
            let (lv, ls) = lgamma_r(x);
            let mut vlg = f128_to_mpfr(x);
            let (ord, _) = vlg.ln_abs_gamma_round(Round::Nearest);
            assert!(ulp_err_f128(lv, &vlg) < 1.0, "lgamma_r({x:?})");
            assert_eq!(ls, if ord == Ordering::Less { -1 } else { 1 });

            for n in [-3, -1, 0, 1, 2, 7] {
                let mut vjn = f128_to_mpfr(x);
                vjn.jn_round(n, Round::Nearest);
                assert!(ulp_err_f128(jn(n, x), &vjn) < 1.0, "jn({n}, {x:?})");
                let mut vyn = f128_to_mpfr(x);
                vyn.yn_round(n, Round::Nearest);
                assert!(ulp_err_f128(yn(n, x), &vyn) < 1.0, "yn({n}, {x:?})");
            }
        }

        let bvals = [
            F128::from_f64(0.3),
            F128::from_f64(1.7),
            F128::PI,
            F128::from_f64(-2.5),
            F128::from_bits(0x3fff_0000_0000_0000_0000_0000_0000_0001),
        ];
        for &a in &bvals {
            for &b in &bvals {
                let fa = f128_to_mpfr(a);
                let fb = f128_to_mpfr(b);
                assert!(ulp_err_f128(a + b, &Float::with_val(REF_PREC, &fa + &fb)) <= 0.5);
                assert!(ulp_err_f128(a - b, &Float::with_val(REF_PREC, &fa - &fb)) <= 0.5);
                assert!(ulp_err_f128(a * b, &Float::with_val(REF_PREC, &fa * &fb)) <= 0.5);
                assert!(ulp_err_f128(a / b, &Float::with_val(REF_PREC, &fa / &fb)) <= 0.5);
                let mut vh = fa.clone();
                vh.hypot_round(&fb, Round::Nearest);
                assert!(ulp_err_f128(hypot(a, b), &vh) < 1.0);
                let mut vat = fa.clone();
                vat.atan2_round(&fb, Round::Nearest);
                assert!(ulp_err_f128(atan2(a, b), &vat) < 1.0);
                if a > F128::ZERO {
                    let mut vp = fa.clone();
                    vp.pow_assign_round(&fb, Round::Nearest);
                    assert!(ulp_err_f128(pow(a, b), &vp) < 1.0);
                }
                let mut vfma = fa.clone();
                vfma.mul_add_round(&fb, &f128_to_mpfr(F128::PI), Round::Nearest);
                assert!(ulp_err_f128(fma(a, b, F128::PI), &vfma) <= 0.5);
            }
        }
    }

    #[cfg(all(
        any(target_os = "linux", target_os = "macos"),
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    /// `lgamma` and `tgamma` just below zero, where `1 + x` does not fit the
    /// working precision: the distance to the pole is `|x|` itself.
    #[test]
    fn f128_gamma_just_below_zero() {
        for e in 70..=110u128 {
            for low in [
                0u128,
                1,
                0x1234_5678_9abc_def0_1234_5678_9abc,
                (1 << 112) - 1,
            ] {
                let x = F128::from_bits((1 << 127) | ((16383 - e) << 112) | low);
                let mut lg = f128_to_mpfr(x);
                lg.ln_abs_gamma_round(Round::Nearest);
                let mut tg = f128_to_mpfr(x);
                tg.gamma_round(Round::Nearest);
                assert!(ulp_err_f128(lgamma(x), &lg) < 1.0, "lgamma({x:?})");
                assert!(ulp_err_f128(tgamma(x), &tg) < 1.0, "tgamma({x:?})");
            }
        }
    }

    #[test]
    fn f128_directed_rounding_modes() {
        use crate::test_rounding::{
            FE_DOWNWARD, FE_TONEAREST, FE_TOWARDZERO, FE_UPWARD, with_rounding_mode,
        };
        let x = F128::from_f64(1.3);
        let y = F128::from_f64(2.7);
        for (mode, round) in [
            (FE_TONEAREST, Round::Nearest),
            (FE_DOWNWARD, Round::Down),
            (FE_UPWARD, Round::Up),
            (FE_TOWARDZERO, Round::Zero),
        ] {
            let got_exp = with_rounding_mode(mode, || exp(x));
            let mut ref_exp = Float::with_val(113, f128_to_mpfr(x));
            ref_exp.exp_round(round);
            assert!(
                ulp_err_f128(got_exp, &ref_exp) == 0.0,
                "f128::exp directed mode {mode:#x}"
            );
            let got_div = with_rounding_mode(mode, || x / y);
            let exact_q = Float::with_val(REF_PREC, f128_to_mpfr(x) / f128_to_mpfr(y));
            let mut q113 = Float::new(113);
            q113.assign_round(&exact_q, round);
            assert!(
                ulp_err_f128(got_div, &q113) == 0.0,
                "f128::div directed mode {mode:#x}"
            );
        }
    }

    use proptest::prelude::*;

    fn f128_finite_strategy() -> impl Strategy<Value = F128> {
        prop_oneof![
            4 => (-50.0f64..50.0f64, any::<u64>()).prop_map(|(x, lo)| {
                let b = F128::from_f64(x);
                if b.is_zero() {
                    b
                } else {
                    F128::from_bits(b.to_bits() | ((lo as u128) & ((1u128 << 60) - 1)))
                }
            }),
            2 => (any::<u128>(), -16382i32..=16383i32, any::<bool>()).prop_map(|(m, e, neg)| {
                let sign = if neg { 1u128 << 127 } else { 0 };
                F128::from_bits(sign | (((e + 16383) as u128) << 112) | (m & ((1u128 << 112) - 1)))
            }),
            1 => (1u128..=(1u128 << 112) - 1, any::<bool>()).prop_map(|(m, neg)| {
                F128::from_bits((if neg { 1u128 << 127 } else { 0 }) | m)
            }),
        ]
    }

    proptest! {
        #[test]
        fn ptest_f128_arith_and_elem(x in f128_finite_strategy(), y in f128_finite_strategy()) {
            let fx = f128_to_mpfr(x);
            let fy = f128_to_mpfr(y);
            let check_val = |name: &str, got: F128, exact: &Float, lim: f64| {
                if exact.is_finite() && !exact.is_zero() {
                    let e = exact.get_exp().unwrap_or(0) - 1;
                    if e > 16383 {
                        assert!(got.is_infinite() && got.is_sign_negative() == exact.is_sign_negative(), "{name}: expected inf");
                        return;
                    }
                    if e < -16495 {
                        assert!(got.is_zero() && got.is_sign_negative() == exact.is_sign_negative(), "{name}: expected 0");
                        return;
                    }
                }
                let err = ulp_err_f128(got, exact);
                assert!(err < lim, "{name}({x:?}, {y:?}): got {got:?}, err {err:.4} ULP");
            };
            check_val("add", x + y, &Float::with_val(REF_PREC, &fx + &fy), 0.501);
            check_val("mul", x * y, &Float::with_val(REF_PREC, &fx * &fy), 0.501);
            if !y.is_zero() {
                check_val("div", x / y, &Float::with_val(REF_PREC, &fx / &fy), 0.501);
            }
            let mut v = fx.clone(); v.exp_round(Round::Nearest);
            check_val("exp", exp(x), &v, 1.0);
            let mut v = fx.clone(); v.ln_round(Round::Nearest);
            check_val("ln", ln(x), &v, 1.0);
            let mut v = fx.clone(); v.sin_round(Round::Nearest);
            check_val("sin", sin(x), &v, 1.0);
            let mut v = fx.clone(); v.cos_round(Round::Nearest);
            check_val("cos", cos(x), &v, 1.0);
            let mut v = fx.clone(); v.atan_round(Round::Nearest);
            check_val("atan", atan(x), &v, 1.0);
            let mut v = fx.clone(); v.sqrt_round(Round::Nearest);
            check_val("sqrt", sqrt(x), &v, 0.501);
            let mut v = fx.clone(); v.cbrt_round(Round::Nearest);
            check_val("cbrt", cbrt(x), &v, 1.0);
        }
    }
}
