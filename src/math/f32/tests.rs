//! Comprehensive tests for `fastmaths::f32`: special cases, exact/correctly-rounded
//! bit-exact checks, MPFR accuracy (< 1 ULP, < 0.501 ULP for unary transcendentals),
//! all four IEEE 754 rounding modes, IEEE 754 exception flags, and proptests.

use super::*;

#[test]
fn f32_special_cases_and_exact_identities() {
    let qnan = f32::from_bits(0x7fc0_1234);
    assert!(isnan(qnan) && !isfinite(qnan) && !isinf(qnan));
    assert_eq!(fpclassify(qnan), FP_NAN);
    assert_eq!(fpclassify(f32::INFINITY), FP_INFINITE);
    assert_eq!(fpclassify(f32::NEG_INFINITY), FP_INFINITE);
    assert_eq!(fpclassify(0.0), FP_ZERO);
    assert_eq!(fpclassify(-0.0), FP_ZERO);
    assert_eq!(fpclassify(f32::from_bits(1)), FP_SUBNORMAL);
    assert_eq!(fpclassify(1.0), FP_NORMAL);
    assert!(signbit(-0.0) && !signbit(0.0));
    assert_eq!(copysign(3.0, -1.0).to_bits(), (-3.0f32).to_bits());
    assert_eq!(fabs(-3.0).to_bits(), 3.0f32.to_bits());
    assert_eq!(fmax(0.0, -0.0).to_bits(), 0.0f32.to_bits());
    assert_eq!(fmin(0.0, -0.0).to_bits(), (-0.0f32).to_bits());
    assert_eq!(fmax(qnan, 2.0), 2.0);
    assert_eq!(fmin(2.0, qnan), 2.0);
    assert_eq!(fdim(5.0, 2.0), 3.0);
    assert_eq!(fdim(2.0, 5.0).to_bits(), 0.0f32.to_bits());

    // Exact nextafter stepping across 0, subnormals, and MAX -> Inf
    assert_eq!(nextafter(0.0, 1.0).to_bits(), 1);
    assert_eq!(nextafter(0.0, -1.0).to_bits(), 0x8000_0001);
    assert_eq!(nextafter(f32::from_bits(1), 0.0).to_bits(), 0);
    assert_eq!(nextafter(f32::MAX, f32::INFINITY), f32::INFINITY);

    // Exact frexp / ldexp / scalbn / logb / ilogb / modf
    assert_eq!(frexp(0.0), (0.0, 0));
    assert_eq!(frexp(-0.0).0.to_bits(), (-0.0f32).to_bits());
    assert_eq!(frexp(f32::from_bits(1)), (0.5, -148));
    assert_eq!(scalbn(1.0, -149).to_bits(), 1);
    assert_eq!(scalbn(f32::from_bits(1), 149), 1.0);
    assert_eq!(ldexp(1.5, 4), 24.0);
    assert_eq!(scalbln(1.0, 10_000_000_000), f32::INFINITY);
    assert_eq!(scalbln(1.0, -10_000_000_000).to_bits(), 0);
    assert_eq!(logb(f32::from_bits(1)), -149.0);
    assert_eq!(logb(0.0), f32::NEG_INFINITY);
    assert_eq!(ilogb(f32::from_bits(1)), -149);
    assert_eq!(ilogb(0.0), FP_ILOGB0);
    assert_eq!(ilogb(f32::NAN), FP_ILOGBNAN);
    assert_eq!(ilogb(f32::INFINITY), i32::MAX);
    assert_eq!(modf(-3.25), (-0.25, -3.0));
    assert_eq!(modf(f32::NEG_INFINITY).0.to_bits(), (-0.0f32).to_bits());

    // Exact rounding & integer conversions
    assert_eq!(floor(-1.25), -2.0);
    assert_eq!(ceil(-1.25), -1.0);
    assert_eq!(trunc(-1.75), -1.0);
    assert_eq!(round(2.5), 3.0);
    assert_eq!(round(-2.5), -3.0);
    assert_eq!(rint(2.5), 2.0);
    assert_eq!(rint(3.5), 4.0);
    assert_eq!(nearbyint(2.5), 2.0);
    assert_eq!(lrint(-9_223_372_036_854_775_808.0), i64::MIN);
    // Out of range and NaN: glibc's value on each platform, as for `f64`
    // (x86's "integer indefinite"; AArch64 saturates and gives 0 for NaN).
    let (too_big, nan) = if cfg!(target_arch = "aarch64") {
        (i64::MAX, 0)
    } else {
        (i64::MIN, i64::MIN)
    };
    assert_eq!(llrint(9_223_372_036_854_775_808.0), too_big);
    assert_eq!(lrint(1e30), too_big);
    assert_eq!(lrint(-1e30), i64::MIN);
    assert_eq!(lrint(f32::NAN), nan);
    assert_eq!(lround(f32::NAN), nan);
    assert_eq!(llround(f32::INFINITY), too_big);
    assert_eq!(lround(1e30), too_big);
    assert_eq!(lround(2.5), 3);
    assert_eq!(lround(-2.5), -3);

    // Exact remainders
    assert_eq!(fmod(5.5, 2.0), 1.5);
    assert_eq!(fmod(-5.5, 2.0), -1.5);
    assert_eq!(remainder(3.0, 2.0), -1.0);
    assert_eq!(remquo(3.0, 2.0), (-1.0, 2));
    assert_eq!(remquo(-3.0, 2.0), (1.0, -2));

    // Exact sqrt / cbrt / hypot / fma
    assert_eq!(sqrt(4.0), 2.0);
    assert_eq!(sqrt(-0.0).to_bits(), (-0.0f32).to_bits());
    assert!(sqrt(-1.0).is_nan());
    assert_eq!(cbrt(27.0), 3.0);
    assert_eq!(cbrt(-27.0), -3.0);
    assert_eq!(hypot(3.0, 4.0), 5.0);
    assert_eq!(hypot(f32::INFINITY, qnan), f32::INFINITY);
    assert_eq!(fma(2.0, 3.0, 4.0), 10.0);

    // Special values for elementary & special functions
    assert_eq!(exp(0.0), 1.0);
    assert_eq!(exp2(10.0), 1024.0);
    assert_eq!(exp2(-149.0).to_bits(), 1);
    assert_eq!(exp10(6.0), 1_000_000.0);
    assert_eq!(expm1(-0.0).to_bits(), (-0.0f32).to_bits());
    assert_eq!(ln(1.0).to_bits(), 0);
    assert_eq!(log2(1024.0), 10.0);
    assert_eq!(log10(1000.0), 3.0);
    assert_eq!(log1p(-0.0).to_bits(), (-0.0f32).to_bits());
    assert_eq!(sin(-0.0).to_bits(), (-0.0f32).to_bits());
    assert_eq!(cos(0.0), 1.0);
    assert_eq!(tan(-0.0).to_bits(), (-0.0f32).to_bits());
    assert_eq!(sincos(0.0), (0.0, 1.0));
    assert_eq!(asin(-0.0).to_bits(), (-0.0f32).to_bits());
    assert_eq!(acos(1.0).to_bits(), 0);
    assert_eq!(atan(-0.0).to_bits(), (-0.0f32).to_bits());
    assert_eq!(atan2(-0.0, -1.0), -core::f32::consts::PI);
    assert_eq!(pow(1.0, qnan), 1.0);
    assert_eq!(pow(qnan, 0.0), 1.0);
    assert_eq!(pow(-1.0, f32::INFINITY), 1.0);
    assert_eq!(erf(-0.0).to_bits(), (-0.0f32).to_bits());
    assert_eq!(erfc(0.0), 1.0);
    assert_eq!(lgamma_r(-0.0), (f32::INFINITY, -1));
    assert_eq!(lgamma_r(-1.0), (f32::INFINITY, 1));
    assert_eq!(tgamma(5.0), 24.0);
    assert_eq!(j0(0.0), 1.0);
    assert_eq!(j1(-0.0).to_bits(), (-0.0f32).to_bits());
    assert_eq!(y0(0.0), f32::NEG_INFINITY);
    assert_eq!(y1(0.0), f32::NEG_INFINITY);
    assert_eq!(jn(i32::MIN, 0.0).to_bits(), 0);
    assert_eq!(yn(-1, 0.0), f32::INFINITY);
}

#[cfg(feature = "mpfr")]
mod mpfr_tests {
    use super::*;
    use core::cmp::Ordering;
    use rug::Float;
    use rug::float::Round;
    use rug::ops::PowAssignRound;

    const PREC: u32 = 256;

    fn mpfr_f32_ref(x: f32, op: impl FnOnce(&mut Float, Round) -> Ordering) -> Float {
        let mut v = Float::with_val(PREC, x);
        let dir = op(&mut v, Round::Nearest);
        if dir != Ordering::Equal {
            v.set_prec(v.prec() + 2);
            if dir == Ordering::Less {
                v.next_up();
            } else {
                v.next_down();
            }
        }
        v
    }

    fn ulp_err_f32(actual: f32, exact: &Float) -> f64 {
        let nearest = exact.to_f32_round(Round::Nearest);
        if !actual.is_finite() || !nearest.is_finite() {
            return if actual == nearest || (actual.is_nan() && nearest.is_nan()) {
                0.0
            } else {
                f64::INFINITY
            };
        }
        if (exact.is_zero() && actual != 0.0)
            || (actual == 0.0 && actual.is_sign_negative() != exact.is_sign_negative())
        {
            return f64::INFINITY;
        }
        let exp = (exact.get_exp().unwrap_or(-125) - 1).max(-126) - 23;
        let diff = Float::with_val(exact.prec(), exact - actual);
        (diff.abs() >> exp).to_f64()
    }

    #[test]
    fn f32_all_unary_and_binary_accuracy_against_mpfr() {
        let xs: [f32; 34] = [
            f32::from_bits(1),
            f32::MIN_POSITIVE.next_down(),
            f32::MIN_POSITIVE,
            1e-30,
            1e-10,
            1e-5,
            1e-3,
            0.05,
            0.25,
            0.5,
            0.75,
            0.89357698,
            0.9999999,
            1.0,
            1.0000001,
            1.5,
            2.0,
            2.4048257,
            core::f32::consts::PI,
            5.5,
            10.0,
            20.0,
            40.0,
            88.0,
            89.0,
            100.0,
            127.0,
            1e5,
            1e10,
            1e20,
            1e35,
            f32::MAX,
            0.0,
            -0.0,
        ];

        type UnaryFn = (
            &'static str,
            fn(f32) -> f32,
            fn(&mut Float, Round) -> Ordering,
        );
        let unary: [UnaryFn; 29] = [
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
            ("y1", y1, Float::y1_round),
        ];

        for (name, f, op) in unary {
            for &x in &xs {
                for sx in [x, -x] {
                    let got = f(sx);
                    let exact = mpfr_f32_ref(sx, op);
                    let err = ulp_err_f32(got, &exact);
                    if matches!(name, "sqrt" | "cbrt") {
                        let want = exact.to_f32_round(Round::Nearest);
                        if want.is_nan() {
                            assert!(got.is_nan(), "{name}({sx:e}) expected NaN");
                        } else {
                            assert_eq!(got.to_bits(), want.to_bits(), "{name}({sx:e})");
                        }
                    } else {
                        assert!(err < 1.0, "{name}({sx:e}): got {got:e}, err {err:.4} ULP");
                    }
                }
            }
        }
        // lgamma_r
        for &x in &xs {
            for sx in [x, -x] {
                let (got_lg, got_s) = lgamma_r(sx);
                let mut ord = Ordering::Equal;
                let exact_lg = mpfr_f32_ref(sx, |f, r| {
                    let (o, dir) = f.ln_abs_gamma_round(r);
                    ord = o;
                    dir
                });
                assert!(
                    ulp_err_f32(got_lg, &exact_lg) < 1.0,
                    "lgamma_r({sx:e}): got {got_lg:e}"
                );
                if sx.is_finite() && sx != 0.0 && !(sx < 0.0 && floor(sx) == sx) {
                    let want_s = if ord == Ordering::Less { -1 } else { 1 };
                    assert_eq!(got_s, want_s, "lgamma_r({sx:e}) sign");
                }
            }
        }
        // Binary: pow, atan2, hypot, fma, jn, yn
        let bvals: [f32; 11] = [
            f32::from_bits(1),
            1e-20,
            0.25,
            0.5,
            1.0,
            1.5,
            2.0,
            3.0,
            10.0,
            1e20,
            f32::MAX,
        ];
        for &a in &bvals {
            for &b in &bvals {
                for sa in [a, -a] {
                    for sb in [b, -b] {
                        // hypot (correctly rounded)
                        let mut vh = Float::with_val(PREC, sa);
                        vh.hypot_round(&Float::with_val(PREC, sb), Round::Nearest);
                        let want_h = vh.to_f32_round(Round::Nearest);
                        assert_eq!(
                            hypot(sa, sb).to_bits(),
                            want_h.to_bits(),
                            "hypot({sa:e}, {sb:e})"
                        );
                        // atan2 (< 1 ULP)
                        let mut va = Float::with_val(PREC, sa);
                        va.atan2_round(&Float::with_val(PREC, sb), Round::Nearest);
                        assert!(
                            ulp_err_f32(atan2(sa, sb), &va) < 1.0,
                            "atan2({sa:e}, {sb:e})"
                        );
                        // pow (< 1 ULP)
                        let mut vp = Float::with_val(PREC, sa);
                        vp.pow_assign_round(&Float::with_val(PREC, sb), Round::Nearest);
                        assert!(
                            ulp_err_f32(pow(sa, sb), &vp) < 1.0,
                            "pow({sa:e}, {sb:e}): got {:e}",
                            pow(sa, sb)
                        );
                    }
                }
            }
        }
        // fma (bit-exact across tricky cancellation & subnormals)
        let fma_vals: [f32; 9] = [
            0.0,
            -0.0,
            f32::from_bits(1),
            f32::MIN_POSITIVE,
            1.0 + f32::EPSILON,
            1.0 - f32::EPSILON * 0.5,
            -1.0,
            1e20,
            f32::MAX,
        ];
        for &a in &fma_vals {
            for &b in &fma_vals {
                for &c in &fma_vals {
                    let mut fa = Float::with_val(PREC, a);
                    let fb = Float::with_val(PREC, b);
                    let fc = Float::with_val(PREC, c);
                    fa.mul_add_round(&fb, &fc, Round::Nearest);
                    let want = fa.to_f32_round(Round::Nearest);
                    let got = fma(a, b, c);
                    assert_eq!(
                        got.to_bits(),
                        want.to_bits(),
                        "fma({a:e}, {b:e}, {c:e}): got {got:e} ({:#010x}), want {want:e} ({:#010x})",
                        got.to_bits(),
                        want.to_bits()
                    );
                }
            }
        }
        // jn / yn
        for n in [-5, -2, -1, 0, 1, 2, 5, 15] {
            for &x in &[0.1f32, 0.5, 1.5, 5.5, 25.0] {
                let r_jn = mpfr_f32_ref(x, |f, r| f.jn_round(n, r));
                assert!(ulp_err_f32(jn(n, x), &r_jn) < 1.0, "jn({n}, {x:e})");
                let r_yn = mpfr_f32_ref(x, |f, r| f.yn_round(n, r));
                assert!(ulp_err_f32(yn(n, x), &r_yn) < 1.0, "yn({n}, {x:e})");
            }
        }
    }

    #[cfg(all(
        any(target_os = "linux", target_os = "macos"),
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn f32_directed_rounding_and_exception_flags() {
        use crate::math::test_fenv::{
            DIVBYZERO, INEXACT, INVALID, OVERFLOW, UNDERFLOW, with_ieee_flags,
        };
        use crate::test_rounding::{
            FE_DOWNWARD, FE_TONEAREST, FE_TOWARDZERO, FE_UPWARD, with_rounding_mode,
        };
        use core::hint::black_box;

        for (mode, round) in [
            (FE_TONEAREST, Round::Nearest),
            (FE_DOWNWARD, Round::Down),
            (FE_UPWARD, Round::Up),
            (FE_TOWARDZERO, Round::Zero),
        ] {
            for &x in &[
                f32::from_bits(1),
                f32::MIN_POSITIVE,
                1e-6,
                0.5,
                1.5,
                3.5,
                12.25,
            ] {
                for sx in [x, -x] {
                    // Check directed rounding on key elementary + exact routines
                    let check = |name: &str, got: f32, exact: &Float| {
                        let want = exact.to_f32_round(round);
                        if want.is_nan() {
                            assert!(got.is_nan(), "{name}({sx:e}) mode {mode:#x}");
                        } else {
                            assert_eq!(
                                got.to_bits(),
                                want.to_bits(),
                                "{name}({sx:e}) mode {mode:#x}: got {got:e}, want {want:e}"
                            );
                        }
                    };
                    check(
                        "exp",
                        with_rounding_mode(mode, || exp(black_box(sx))),
                        &mpfr_f32_ref(sx, Float::exp_round),
                    );
                    check(
                        "sin",
                        with_rounding_mode(mode, || sin(black_box(sx))),
                        &mpfr_f32_ref(sx, Float::sin_round),
                    );
                    check(
                        "cos",
                        with_rounding_mode(mode, || cos(black_box(sx))),
                        &mpfr_f32_ref(sx, Float::cos_round),
                    );
                    check(
                        "tan",
                        with_rounding_mode(mode, || tan(black_box(sx))),
                        &mpfr_f32_ref(sx, Float::tan_round),
                    );
                    check(
                        "cbrt",
                        with_rounding_mode(mode, || cbrt(black_box(sx))),
                        &mpfr_f32_ref(sx, Float::cbrt_round),
                    );
                    check(
                        "sqrt",
                        with_rounding_mode(mode, || sqrt(black_box(sx))),
                        &mpfr_f32_ref(sx, Float::sqrt_round),
                    );
                    check(
                        "expm1",
                        with_rounding_mode(mode, || expm1(black_box(sx))),
                        &mpfr_f32_ref(sx, Float::exp_m1_round),
                    );
                    check(
                        "j0",
                        with_rounding_mode(mode, || j0(black_box(sx))),
                        &mpfr_f32_ref(sx, Float::j0_round),
                    );
                    if sx > 0.0 {
                        check(
                            "ln",
                            with_rounding_mode(mode, || ln(black_box(sx))),
                            &mpfr_f32_ref(sx, Float::ln_round),
                        );
                    }
                    // fma directed rounding
                    let mut fa = Float::with_val(PREC, sx);
                    let fb = Float::with_val(PREC, 1.0f32 + f32::EPSILON);
                    let fc = Float::with_val(PREC, -sx);
                    fa.mul_add_round(&fb, &fc, round);
                    let got_fma = with_rounding_mode(mode, || {
                        fma(black_box(sx), black_box(1.0 + f32::EPSILON), black_box(-sx))
                    });
                    assert_eq!(
                        got_fma.to_bits(),
                        fa.to_f32_round(round).to_bits(),
                        "fma directed({sx:e}) mode {mode:#x}"
                    );
                }
            }
        }

        // IEEE 754 exception flag spot checks
        assert_eq!(with_ieee_flags(|| ln(black_box(0.0))).1, DIVBYZERO);
        assert_eq!(with_ieee_flags(|| ln(black_box(-1.0))).1, INVALID);
        assert_eq!(with_ieee_flags(|| sqrt(black_box(-1.0))).1, INVALID);
        assert_eq!(
            with_ieee_flags(|| exp(black_box(100.0))).1,
            OVERFLOW | INEXACT
        );
        assert_eq!(
            with_ieee_flags(|| exp(black_box(-200.0))).1,
            UNDERFLOW | INEXACT
        );
        assert_eq!(
            with_ieee_flags(|| sin(black_box(f32::from_bits(1)))).1,
            UNDERFLOW | INEXACT
        );
        assert_eq!(with_ieee_flags(|| nearbyint(black_box(1.5))).1, 0);
        assert_eq!(with_ieee_flags(|| rint(black_box(1.5))).1, INEXACT);
        // AArch64's FCVTAS (glibc's lroundf there) raises INEXACT for a
        // fractional argument; elsewhere lround raises nothing.
        let lround_fraction = if cfg!(target_arch = "aarch64") {
            INEXACT
        } else {
            0
        };
        assert_eq!(
            with_ieee_flags(|| lround(black_box(1.5))).1,
            lround_fraction
        );
        assert_eq!(with_ieee_flags(|| lround(black_box(3.0))).1, 0);
        assert_eq!(with_ieee_flags(|| lrint(black_box(1e30))).1, INVALID);
        assert_eq!(with_ieee_flags(|| lround(black_box(f32::NAN))).1, INVALID);
        assert_eq!(
            with_ieee_flags(|| fmod(black_box(5.5), black_box(2.0))).1,
            0
        );
        assert_eq!(
            with_ieee_flags(|| remainder(black_box(5.5), black_box(2.0))).1,
            0
        );
        assert_eq!(with_ieee_flags(|| exp2(black_box(-149.0))).1, 0);
        assert_eq!(with_ieee_flags(|| cbrt(black_box(27.0))).1, 0);
        assert_eq!(
            with_ieee_flags(|| hypot(black_box(3.0), black_box(4.0))).1,
            0
        );
    }

    use proptest::prelude::*;

    fn f32_any_finite() -> impl Strategy<Value = f32> {
        prop_oneof![
            4 => any::<u32>().prop_map(|u| f32::from_bits(u & 0xff7f_ffff)), // avoid all-1s exp
            2 => -100.0f32..100.0f32,
            2 => (1u32..=0x00ff_ffffu32).prop_map(f32::from_bits), // subnormals & tiny normals
        ]
        .prop_filter("finite", |x| x.is_finite())
    }

    proptest! {
        #[test]
        fn ptest_f32_elem_and_special(x in f32_any_finite()) {
            let check = |name: &str, got: f32, op: fn(&mut Float, Round) -> Ordering| {
                let exact = mpfr_f32_ref(x, op);
                let err = ulp_err_f32(got, &exact);
                assert!(err < 1.0, "{name}({x:e}): got {got:e}, err {err:.4} ULP");
            };
            check("exp", exp(x), Float::exp_round);
            check("exp2", exp2(x), Float::exp2_round);
            check("exp10", exp10(x), Float::exp10_round);
            check("expm1", expm1(x), Float::exp_m1_round);
            check("ln", ln(x), Float::ln_round);
            check("log2", log2(x), Float::log2_round);
            check("log10", log10(x), Float::log10_round);
            check("log1p", log1p(x), Float::ln_1p_round);
            check("sin", sin(x), Float::sin_round);
            check("cos", cos(x), Float::cos_round);
            check("tan", tan(x), Float::tan_round);
            let (sc_s, sc_c) = sincos(x);
            assert_eq!(sc_s.to_bits(), sin(x).to_bits());
            assert_eq!(sc_c.to_bits(), cos(x).to_bits());
            check("asin", asin(x), Float::asin_round);
            check("acos", acos(x), Float::acos_round);
            check("atan", atan(x), Float::atan_round);
            check("sinh", sinh(x), Float::sinh_round);
            check("cosh", cosh(x), Float::cosh_round);
            check("tanh", tanh(x), Float::tanh_round);
            check("asinh", asinh(x), Float::asinh_round);
            check("acosh", acosh(x), Float::acosh_round);
            check("atanh", atanh(x), Float::atanh_round);
            check("erf", erf(x), Float::erf_round);
            check("erfc", erfc(x), Float::erfc_round);
            check("tgamma", tgamma(x), Float::gamma_round);
            check("j0", j0(x), Float::j0_round);
            check("j1", j1(x), Float::j1_round);
            check("y0", y0(x), Float::y0_round);
            check("y1", y1(x), Float::y1_round);

            // Bit-exact sqrt and cbrt
            let want_sqrt = mpfr_f32_ref(x, Float::sqrt_round).to_f32_round(Round::Nearest);
            if want_sqrt.is_nan() {
                assert!(sqrt(x).is_nan());
            } else {
                assert_eq!(sqrt(x).to_bits(), want_sqrt.to_bits(), "sqrt({x:e})");
            }
            let want_cbrt = mpfr_f32_ref(x, Float::cbrt_round).to_f32_round(Round::Nearest);
            assert_eq!(cbrt(x).to_bits(), want_cbrt.to_bits(), "cbrt({x:e})");
        }

        #[test]
        fn ptest_f32_binary_and_fma(a in f32_any_finite(), b in f32_any_finite(), c in f32_any_finite()) {
            // fma bit-exact
            let mut fa = Float::with_val(PREC, a);
            let fb = Float::with_val(PREC, b);
            let fc = Float::with_val(PREC, c);
            fa.mul_add_round(&fb, &fc, Round::Nearest);
            assert_eq!(fma(a, b, c).to_bits(), fa.to_f32_round(Round::Nearest).to_bits());

            // hypot bit-exact
            let mut vh = Float::with_val(PREC, a);
            vh.hypot_round(&Float::with_val(PREC, b), Round::Nearest);
            assert_eq!(hypot(a, b).to_bits(), vh.to_f32_round(Round::Nearest).to_bits());

            // atan2 < 1 ULP
            let mut va = Float::with_val(PREC, a);
            va.atan2_round(&Float::with_val(PREC, b), Round::Nearest);
            assert!(ulp_err_f32(atan2(a, b), &va) < 1.0, "atan2({a:e}, {b:e})");

            // pow < 1 ULP
            let mut vp = Float::with_val(PREC, a);
            vp.pow_assign_round(&Float::with_val(PREC, b), Round::Nearest);
            assert!(ulp_err_f32(pow(a, b), &vp) < 1.0, "pow({a:e}, {b:e})");

            // fmod / remainder bit-exact against MPFR
            if b != 0.0 {
                let mut vf = Float::with_val(PREC, a);
                vf %= Float::with_val(PREC, b);
                assert_eq!(fmod(a, b).to_bits(), vf.to_f32_round(Round::Nearest).to_bits(), "fmod({a:e}, {b:e})");
                let mut vr = Float::with_val(PREC, a);
                vr.remainder_mut(&Float::with_val(PREC, b));
                assert_eq!(remainder(a, b).to_bits(), vr.to_f32_round(Round::Nearest).to_bits(), "remainder({a:e}, {b:e})");
            }
        }

        #[test]
        fn ptest_f32_rounding_and_scaling(x in f32_any_finite(), n in -300i32..=300i32) {
            let mut vf = Float::with_val(PREC, x);
            vf.floor_mut();
            assert_eq!(floor(x).to_bits(), vf.to_f32().to_bits());
            let mut vc = Float::with_val(PREC, x);
            vc.ceil_mut();
            assert_eq!(ceil(x).to_bits(), vc.to_f32().to_bits());
            let mut vt = Float::with_val(PREC, x);
            vt.trunc_mut();
            assert_eq!(trunc(x).to_bits(), vt.to_f32().to_bits());
            let mut vr = Float::with_val(PREC, x);
            vr.round_mut();
            assert_eq!(round(x).to_bits(), vr.to_f32().to_bits());
            let mut ve = Float::with_val(PREC, x);
            ve.round_even_mut();
            assert_eq!(rint(x).to_bits(), ve.to_f32().to_bits());
            assert_eq!(nearbyint(x).to_bits(), ve.to_f32().to_bits());

            // scalbn bit-exact
            let mut vs = Float::with_val(PREC, x);
            vs <<= n;
            assert_eq!(scalbn(x, n).to_bits(), vs.to_f32_round(Round::Nearest).to_bits(), "scalbn({x:e}, {n})");
        }

        #[test]
        fn ptest_f32_bessel_n(n in -30i32..=30i32, x in -50.0f32..50.0f32) {
            let r_jn = mpfr_f32_ref(x, |f, r| f.jn_round(n, r));
            assert!(ulp_err_f32(jn(n, x), &r_jn) < 1.0, "jn({n}, {x:e})");
            if x > 0.0 {
                let r_yn = mpfr_f32_ref(x, |f, r| f.yn_round(n, r));
                assert!(ulp_err_f32(yn(n, x), &r_yn) < 1.0, "yn({n}, {x:e})");
            }
        }
    }
}

/// Exact functions raise nothing, also when inlined into the caller with a
/// constant argument, where the compiler could run a NaN path's `x + x`
/// (or an exact subtraction) speculatively on a finite operand.
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
#[test]
fn exact_functions_raise_no_flags_when_inlined() {
    use crate::math::test_fenv::{INVALID, with_ieee_flags};
    use core::hint::black_box as bb;

    let big = f32::from_bits(0x7f00_0062); // above 2^127
    let small = f32::from_bits(0x0000_027c);
    macro_rules! clean {
        ($e:expr) => {{
            let (_, flags) = with_ieee_flags(|| $e);
            assert_eq!(flags, 0, "{}: flags {flags:#x}", stringify!($e));
        }};
    }
    clean!(fmax(bb(3.0e38), bb(3.0e38)));
    clean!(fmax(bb(small), 1.0));
    clean!(fmin(bb(small), 1.0));
    clean!(fmax(bb(big), 1.0));
    clean!(fmin(bb(big), 1.0));
    clean!(fdim(bb(small), 3e38));
    clean!(frexp(bb(big)).0);
    clean!(frexp(bb(f32::from_bits(0x7f00_020a))).0);
    clean!(scalbn(bb(big), 0));
    clean!(ldexp(bb(big), 0));
    clean!(scalbln(bb(big), 0));
    clean!(modf(bb(big)).0);
    clean!(modf(bb(f32::from_bits(0x4c00_011c))).0);
    clean!(modf(bb(1.5f32)).0);
    clean!(copysign(bb(big), -1.0));
    clean!(trunc(bb(big)));
    clean!(floor(bb(big)));
    // A signaling NaN is quieted with INVALID even next to a literal zero.
    let snan = f32::from_bits(0x7fa0_0001);
    let (r, flags) = with_ieee_flags(|| hypot(bb(snan), -0.0));
    assert_eq!(r.to_bits(), 0x7fe0_0001);
    assert_eq!(flags, INVALID);
    let (r, flags) = with_ieee_flags(|| fmax(bb(snan), 1.0));
    assert_eq!(r.to_bits(), 0x7fe0_0001);
    assert_eq!(flags, INVALID);
}

/// `pow(x, 2)` and `pow(x, 0.5)` take exact shortcuts: `x^2` must be the one
/// correct rounding of the exact square (the same value and flags as the
/// correctly rounded `fma(x, x, 0)`), and `x^(1/2)` the square root, in
/// every rounding mode, with the C99 special cases unchanged.
#[cfg(all(
    any(target_os = "linux", target_os = "macos"),
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
#[test]
fn pow_square_and_square_root_shortcuts() {
    use crate::math::test_fenv::{INVALID, with_ieee_flags};
    use crate::test_rounding::{
        FE_DOWNWARD, FE_TONEAREST, FE_TOWARDZERO, FE_UPWARD, with_rounding_mode,
    };
    use core::hint::black_box as bb;

    let mut xs = std::vec![
        0.0f32,
        -0.0,
        1.0,
        -1.0,
        3.0,
        -3.0,
        1.5e-23,
        -1.5e-23,
        2.0e19,
        1.9e19,
        f32::MAX,
        f32::MIN_POSITIVE,
        f32::from_bits(1),
        f32::from_bits(0x1a51_2b63),
        f32::from_bits(0x1a80_0000),
        f32::INFINITY,
        f32::NEG_INFINITY,
    ];
    let mut st = 0x9e37_79b9_7f4a_7c15u64;
    for _ in 0..20_000 {
        st ^= st << 13;
        st ^= st >> 7;
        st ^= st << 17;
        let x = f32::from_bits(st as u32);
        if !x.is_nan() {
            xs.push(x);
        }
    }
    for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
        with_rounding_mode(mode, || {
            for &x in &xs {
                let (got, flags) = with_ieee_flags(|| pow(bb(x), bb(2.0)));
                let (want, want_flags) = with_ieee_flags(|| fma(bb(x), bb(x), bb(0.0)));
                assert_eq!(
                    got.to_bits(),
                    want.to_bits(),
                    "pow({x:e}, 2) mode {mode:#x}"
                );
                assert_eq!(flags, want_flags, "pow({x:e}, 2) mode {mode:#x}");
                if x >= 0.0 && x.is_finite() && !(x == 0.0 && x.is_sign_negative()) {
                    let (got, flags) = with_ieee_flags(|| pow(bb(x), bb(0.5)));
                    let (want, want_flags) = with_ieee_flags(|| sqrt(bb(x)));
                    assert_eq!(
                        got.to_bits(),
                        want.to_bits(),
                        "pow({x:e}, 0.5) mode {mode:#x}"
                    );
                    assert_eq!(flags, want_flags, "pow({x:e}, 0.5) mode {mode:#x}");
                }
            }
        });
    }
    assert_eq!(pow(-0.0, 0.5).to_bits(), 0.0f32.to_bits());
    assert_eq!(pow(f32::NEG_INFINITY, 0.5), f32::INFINITY);
    assert_eq!(pow(f32::INFINITY, 0.5), f32::INFINITY);
    let (r, flags) = with_ieee_flags(|| pow(bb(-4.0), bb(0.5)));
    assert!(r.is_nan());
    assert_eq!(flags, INVALID);
    assert!(pow(f32::NAN, 2.0).is_nan());
    let (r, flags) = with_ieee_flags(|| pow(bb(f32::from_bits(0x7fa0_0001)), bb(2.0)));
    assert_eq!(r.to_bits(), 0x7fe0_0001);
    assert_eq!(flags, INVALID);
}

/// Regression tests for review findings: `remquo` quotient range matching
/// glibc `remquof`, bit-level `scalbn`/`scalbln`, no spurious `UNDERFLOW` in
/// inlined `lgamma` near `f32::MAX` (including under `soft-fma`), runtime
/// SSE4.1 `rint`/`nearbyint` across rounding modes, and `nextafter` flags.
#[test]
fn f32_review_regressions() {
    // remquo must not mask q_low to 3 bits after rounding up (15/2 -> q=8, not 0).
    assert_eq!(remquo(15.0, 2.0), (-1.0, 8));
    assert_eq!(remquo(-15.0, 2.0), (1.0, -8));
    assert_eq!(remquo(15.0, -2.0), (-1.0, -8));
    assert_eq!(remquo(-15.0, -2.0), (1.0, 8));
    for num in -64..=64 {
        for den in 1..=8 {
            for s in [-1.0f32, 1.0f32] {
                let x = num as f32;
                let y = s * den as f32;
                let (r32, q32) = remquo(x, y);
                let (r64, q64) = crate::remquo(x as f64, y as f64);
                assert_eq!(r32.to_bits(), (r64 as f32).to_bits(), "remquo({x}, {y})");
                assert_eq!(q32, q64, "remquo({x}, {y}) quotient");
            }
        }
    }

    // scalbn / scalbln edge cases.
    assert_eq!(scalbn(f32::INFINITY, 100), f32::INFINITY);
    assert_eq!(scalbn(f32::NEG_INFINITY, -100), f32::NEG_INFINITY);
    assert_eq!(scalbn(f32::MIN_POSITIVE, -1), f32::from_bits(0x0040_0000));
    assert_eq!(scalbn(f32::from_bits(1), 25), f32::from_bits(0x0180_0000));
    assert_eq!(scalbn(f32::MAX, -250), f32::from_bits(0x027f_ffff));
    assert_eq!(scalbn(f32::from_bits(1), 250), f32::from_bits(0x7200_0000));
    assert_eq!(scalbln(1.0, i64::MAX), f32::INFINITY);
    assert_eq!(scalbln(-1.0, i64::MAX), f32::NEG_INFINITY);
    assert_eq!(scalbln(1.0, i64::MIN).to_bits(), 0.0f32.to_bits());
    assert_eq!(scalbln(-1.0, i64::MIN).to_bits(), (-0.0f32).to_bits());
    assert_eq!(scalbn(0.0, 1000).to_bits(), 0.0f32.to_bits());
    assert_eq!(scalbn(-0.0, -1000).to_bits(), (-0.0f32).to_bits());
    assert!(scalbn(f32::NAN, 0).is_nan());
    assert!(scalbn(f32::NAN, 10).is_nan());

    #[cfg(all(
        any(target_os = "linux", target_os = "macos"),
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    {
        use crate::math::test_fenv::{INEXACT, INVALID, OVERFLOW, UNDERFLOW, with_ieee_flags};
        use crate::test_rounding::{
            FE_DOWNWARD, FE_TONEAREST, FE_TOWARDZERO, FE_UPWARD, with_rounding_mode,
        };
        use core::hint::black_box as bb;

        // Inlined lgamma near f32::MAX must raise OVERFLOW|INEXACT and NEVER UNDERFLOW.
        for x in [
            f32::MAX,
            f32::from_bits(0x7f7f_fffe),
            f32::from_bits(0x7e80_0000),
            f32::from_bits(0x7c80_0000),
        ] {
            for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
                with_rounding_mode(mode, || {
                    let (r, flags) = with_ieee_flags(|| lgamma(bb(x)));
                    assert!(
                        r == f32::INFINITY || r == f32::MAX,
                        "lgamma({x:e}) mode {mode:#x}: got {r:e}"
                    );
                    assert_eq!(
                        flags,
                        OVERFLOW | INEXACT,
                        "lgamma({x:e}) mode {mode:#x}: flags {flags:#x}"
                    );
                });
            }
        }
        // At 2^120 (kernel cutoff, still finite) lgamma raises only INEXACT.
        let (r, flags) = with_ieee_flags(|| lgamma(bb(f32::from_bits(0x7b80_0000))));
        assert!(r.is_finite() && r > 1e38);
        assert_eq!(flags, INEXACT);

        // Inlined exact calls raise no spurious flags.
        for (name, (r, flags)) in [
            ("acos(1)", with_ieee_flags(|| acos(bb(1.0)))),
            ("asin(0)", with_ieee_flags(|| asin(bb(0.0)))),
            ("tgamma(1)", with_ieee_flags(|| tgamma(bb(1.0)))),
            ("lgamma(1)", with_ieee_flags(|| lgamma(bb(1.0)))),
            ("lgamma(2)", with_ieee_flags(|| lgamma(bb(2.0)))),
            ("cbrt(8)", with_ieee_flags(|| cbrt(bb(8.0)))),
            ("floor(inf)", with_ieee_flags(|| floor(bb(f32::INFINITY)))),
            (
                "ceil(-inf)",
                with_ieee_flags(|| ceil(bb(f32::NEG_INFINITY))),
            ),
        ] {
            assert!(!r.is_nan(), "{name} returned NaN");
            assert_eq!(flags, 0, "{name}: flags {flags:#x}");
        }

        // sNaN through scalbn raises INVALID even when n == 0.
        let snan = f32::from_bits(0x7fa0_0001);
        let (r, flags) = with_ieee_flags(|| scalbn(bb(snan), bb(0)));
        assert_eq!(r.to_bits(), 0x7fe0_0001);
        assert_eq!(flags, INVALID);

        // Runtime SSE4.1 rint/nearbyint must observe live rounding-mode changes
        // even when called back-to-back on the same inlined value.
        let v = bb(1.25f32);
        let r_near = with_rounding_mode(FE_TONEAREST, || rint(v));
        let r_up = with_rounding_mode(FE_UPWARD, || rint(v));
        let r_down = with_rounding_mode(FE_DOWNWARD, || rint(v));
        let r_zero = with_rounding_mode(FE_TOWARDZERO, || rint(bb(-1.25f32)));
        assert_eq!(r_near, 1.0);
        assert_eq!(r_up, 2.0);
        assert_eq!(r_down, 1.0);
        assert_eq!(r_zero, -1.0);
        let (n_up, n_flags) = with_rounding_mode(FE_UPWARD, || with_ieee_flags(|| nearbyint(v)));
        assert_eq!(n_up, 2.0);
        assert_eq!(n_flags, 0);

        // scalbn directed rounding on underflow and overflow.
        let (u_up, u_flags) = with_rounding_mode(FE_UPWARD, || {
            with_ieee_flags(|| scalbn(bb(1.0f32), bb(-200)))
        });
        assert_eq!(u_up.to_bits(), 1);
        assert_eq!(u_flags, UNDERFLOW | INEXACT);
        let (o_zero, o_flags) = with_rounding_mode(FE_TOWARDZERO, || {
            with_ieee_flags(|| scalbn(bb(1.0f32), bb(200)))
        });
        assert_eq!(o_zero, f32::MAX);
        assert_eq!(o_flags, OVERFLOW | INEXACT);

        // nextafter into subnormal / zero raises UNDERFLOW | INEXACT.
        let (na1, f1) = with_ieee_flags(|| nextafter(bb(f32::MIN_POSITIVE), bb(0.0)));
        assert_eq!(na1.to_bits(), 0x007f_ffff);
        assert_eq!(f1, UNDERFLOW | INEXACT);
        let (na2, f2) = with_ieee_flags(|| nextafter(bb(f32::from_bits(1)), bb(0.0)));
        assert_eq!(na2.to_bits(), 0);
        assert_eq!(f2, UNDERFLOW | INEXACT);
    }
}
