//! Tests for `fastmaths::f80` (80-bit x87 extended precision): ABI layout,
//! x87 non-canonical encodings, exact arithmetic, rounding, remainders,
//! and MPFR `prec = 64` verification across all 4 IEEE 754 rounding modes.

use super::*;

#[test]
fn f80_abi_layout_and_x87_noncanonical_encodings() {
    assert_eq!(core::mem::size_of::<F80>(), 16);
    assert_eq!(core::mem::align_of::<F80>(), 16);

    // Roundtrip 10-byte payload
    let x = F80::PI;
    assert_eq!(F80::from_le_bytes(x.to_le_bytes()).to_bits(), x.to_bits());

    // Pseudo-denormal: exp == 0, int_bit == 1 -> treated as finite 2^-16382 * (mant / 2^63)
    let pseudo_denorm = F80::from_bits(0x8000_0000_0000_0000, 0x0000);
    assert!(pseudo_denorm.is_finite());
    assert_eq!(fpclassify(pseudo_denorm), FP_SUBNORMAL);
    assert_eq!(pseudo_denorm, F80::MIN_POSITIVE);
    assert_eq!(ilogb(pseudo_denorm), -16382);

    // Unnormal: 0 < exp < 0x7fff, int_bit == 0 -> unsupported -> NaN
    let unnormal = F80::from_bits(0x4000_0000_0000_0000, 0x3fff);
    assert!(unnormal.is_nan());
    assert_eq!(fpclassify(unnormal), FP_NAN);
    assert!((unnormal + F80::ONE).is_nan());

    // Pseudo-infinity: exp == 0x7fff, int_bit == 0, frac == 0 -> unsupported -> NaN
    let pseudo_inf = F80::from_bits(0, 0x7fff);
    assert!(pseudo_inf.is_nan());
    assert!(!pseudo_inf.is_infinite());

    // Pseudo-NaN: exp == 0x7fff, int_bit == 0, frac != 0 -> unsupported -> NaN
    let pseudo_nan = F80::from_bits(0x4000_0000_0000_0001, 0x7fff);
    assert!(pseudo_nan.is_nan());

    // Exact arithmetic & conversions
    assert_eq!(F80::from_f64(1.5).to_f64(), 1.5);
    assert_eq!(
        F80::from_i64(-1234567890123456789).to_bits(),
        (F80::from_i64(0) - F80::from_u64(1234567890123456789)).to_bits()
    );
    assert_eq!(sqrt(F80::from_u64(4)), F80::TWO);
    assert_eq!(cbrt(F80::from_u64(27)), F80::from_u64(3));
    assert_eq!(hypot(F80::from_u64(3), F80::from_u64(4)), F80::from_u64(5));
    assert_eq!(
        fma(F80::from_u64(2), F80::from_u64(3), F80::from_u64(4)),
        F80::from_u64(10)
    );
    assert_eq!(fmod(F80::from_f64(5.5), F80::TWO), F80::from_f64(1.5));
    assert_eq!(remquo(F80::from_u64(3), F80::TWO), (F80::NEG_ONE, 2));
    assert_eq!(
        tgamma(F80::from_u64(21)),
        F80::from_u64(2_432_902_008_176_640_000)
    ); // 20! exact!
}

/// A `hypot` whose root is within a few units of a power of two (its square
/// root estimate used to wrap around and the correction to step 2^127
/// times); `j1` and `jn` as signed zeros at infinity, like the `f64`
/// routines; and a negative non-integer whose floor is -2^63 (the parity
/// test used to overflow in a debug build).
#[test]
fn f80_review_regressions() {
    let r = hypot(
        F80::from_bits(0xffff_ffff_ffff_ffff, 0x3fff),
        F80::from_bits(0xb504_f333_f9de_6484, 0x3fe0),
    );
    assert_eq!(r.to_bits(), (0x8000_0000_0000_0000, 0x4000));
    assert_eq!(j1(F80::NEG_INFINITY).to_bits(), F80::NEG_ZERO.to_bits());
    assert_eq!(j1(F80::INFINITY).to_bits(), F80::ZERO.to_bits());
    assert_eq!(jn(3, F80::NEG_INFINITY).to_bits(), F80::NEG_ZERO.to_bits());
    assert_eq!(jn(-3, F80::INFINITY).to_bits(), F80::NEG_ZERO.to_bits());
    assert_eq!(jn(2, F80::NEG_INFINITY).to_bits(), F80::ZERO.to_bits());
    // -(2^63 - 1/2): floor(x) = -2^63 is even, so Gamma(x) > 0.
    let x = F80::from_bits(0xffff_ffff_ffff_ffff, 0xc03d);
    assert_eq!(tgamma(x).to_bits(), F80::ZERO.to_bits());
    assert_eq!(lgamma_r(x).1, 1);
}

#[cfg(feature = "mpfr")]
mod mpfr_f80 {
    use super::*;
    use core::cmp::Ordering;
    use rug::float::Round;
    use rug::ops::{AssignRound, PowAssignRound};
    use rug::{Float, Integer};

    const REF_PREC: u32 = 256;

    /// Convert finite `F80` to exact `rug::Float` (64+ bits).
    fn f80_to_mpfr(x: F80) -> Float {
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
        let m = (e.hi >> 64) as u64;
        let mut f = Float::with_val(REF_PREC, Integer::from(m));
        f <<= e.exp - 63;
        if e.sign {
            f = -f;
        }
        f
    }

    fn ulp_err_f80(got: F80, exact: &Float) -> f64 {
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
        let exp = (exact.get_exp().unwrap_or(-16381) - 1).max(-16382) - 63;
        let gf = f80_to_mpfr(got);
        let diff = Float::with_val(REF_PREC, exact - gf);
        (diff.abs() >> exp).to_f64()
    }

    #[test]
    fn f80_all_routines_match_mpfr_within_1_ulp() {
        let xs: [F80; 18] = [
            F80::MIN_SUBNORMAL,
            F80::MIN_POSITIVE,
            F80::from_f64(1e-20),
            F80::from_f64(1e-5),
            F80::from_f64(0.1),
            F80::from_f64(0.5),
            F80::from_f64(0.8935769662791675),
            F80::from_f64(1.0),
            F80::from_f64(1.5),
            F80::from_f64(2.404825557695773),
            F80::PI,
            F80::from_f64(10.0),
            F80::from_f64(50.0),
            F80::from_f64(100.0),
            F80::from_f64(1e20),
            F80::from_bits(0xc90f_daa2_2168_c235, 0x5000), // ~pi * 2^4096 (huge trig Payne-Hanek!)
            F80::from_bits(0xffff_ffff_ffff_ffff, 0x7ffe), // F80::MAX (~1.18e4932)
            F80::ZERO,
        ];

        type UnaryFn = (
            &'static str,
            fn(F80) -> F80,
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
                    // Skip MPFR-slow Bessel/tgamma on 1e4932 (tested separately)
                    if matches!(name, "j0" | "j1" | "y0" | "tgamma") && sx.to_ext().exp > 500 {
                        continue;
                    }
                    let got = f(sx);
                    let mut v = f80_to_mpfr(sx);
                    op(&mut v, Round::Nearest);
                    // Handle overflow/underflow into F80 range
                    if v.is_finite() && !v.is_zero() {
                        let e = v.get_exp().unwrap_or(0) - 1;
                        if e > 16383 {
                            assert!(
                                got.is_infinite() && got.is_sign_negative() == v.is_sign_negative(),
                                "{name}({sx:?}) expected inf, got {got:?}"
                            );
                            continue;
                        }
                        if e < -16446 {
                            assert!(
                                got.is_zero() && got.is_sign_negative() == v.is_sign_negative(),
                                "{name}({sx:?}) expected 0, got {got:?}"
                            );
                            continue;
                        }
                    }
                    let err = ulp_err_f80(got, &v);
                    assert!(err < 1.0, "{name}({sx:?}): got {got:?}, err {err:.4} ULP");
                }
            }
        }

        // y1, lgamma_r, jn, yn, pow, atan2, hypot, fma, +, -, *, /
        for &x in &[
            F80::from_f64(0.1),
            F80::from_f64(0.5),
            F80::from_f64(1.5),
            F80::from_f64(5.5),
            F80::from_f64(25.0),
            F80::from_f64(60.0),
        ] {
            let mut vy1 = f80_to_mpfr(x);
            vy1.y1_round(Round::Nearest);
            assert!(ulp_err_f80(y1(x), &vy1) < 1.0, "y1({x:?})");

            for sx in [x, -x] {
                let (lv, ls) = lgamma_r(sx);
                let mut vlg = f80_to_mpfr(sx);
                let (ord, _) = vlg.ln_abs_gamma_round(Round::Nearest);
                assert!(ulp_err_f80(lv, &vlg) < 1.0, "lgamma_r({sx:?})");
                if sx != F80::from_f64(-25.0) && sx != F80::from_f64(-60.0) {
                    assert_eq!(ls, if ord == Ordering::Less { -1 } else { 1 });
                }
            }

            for n in [-3, -1, 0, 1, 2, 7] {
                let mut vjn = f80_to_mpfr(x);
                vjn.jn_round(n, Round::Nearest);
                assert!(ulp_err_f80(jn(n, x), &vjn) < 1.0, "jn({n}, {x:?})");
                let mut vyn = f80_to_mpfr(x);
                vyn.yn_round(n, Round::Nearest);
                assert!(ulp_err_f80(yn(n, x), &vyn) < 1.0, "yn({n}, {x:?})");
            }
        }

        // Binary: +, -, *, /, pow, atan2, hypot, fma
        let bvals = [
            F80::from_f64(0.3),
            F80::from_f64(1.7),
            F80::PI,
            F80::from_f64(-2.5),
            F80::from_bits(0x8000_0000_0000_0001, 0x3fff),
        ];
        for &a in &bvals {
            for &b in &bvals {
                let fa = f80_to_mpfr(a);
                let fb = f80_to_mpfr(b);
                assert!(ulp_err_f80(a + b, &Float::with_val(REF_PREC, &fa + &fb)) <= 0.5);
                assert!(ulp_err_f80(a - b, &Float::with_val(REF_PREC, &fa - &fb)) <= 0.5);
                assert!(ulp_err_f80(a * b, &Float::with_val(REF_PREC, &fa * &fb)) <= 0.5);
                assert!(ulp_err_f80(a / b, &Float::with_val(REF_PREC, &fa / &fb)) <= 0.5);
                let mut vh = fa.clone();
                vh.hypot_round(&fb, Round::Nearest);
                assert!(ulp_err_f80(hypot(a, b), &vh) <= 0.5);
                let mut vat = fa.clone();
                vat.atan2_round(&fb, Round::Nearest);
                assert!(ulp_err_f80(atan2(a, b), &vat) < 1.0);
                if a > F80::ZERO {
                    let mut vp = fa.clone();
                    vp.pow_assign_round(&fb, Round::Nearest);
                    assert!(ulp_err_f80(pow(a, b), &vp) < 1.0);
                }
                let mut vfma = fa.clone();
                vfma.mul_add_round(&fb, &f80_to_mpfr(F80::PI), Round::Nearest);
                assert!(ulp_err_f80(fma(a, b, F80::PI), &vfma) <= 0.5);
            }
        }
    }

    #[cfg(all(
        any(target_os = "linux", target_os = "macos"),
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn f80_directed_rounding_modes() {
        use crate::test_rounding::{
            FE_DOWNWARD, FE_TONEAREST, FE_TOWARDZERO, FE_UPWARD, with_rounding_mode,
        };
        let x = F80::from_f64(1.3);
        let y = F80::from_f64(2.7);
        for (mode, round) in [
            (FE_TONEAREST, Round::Nearest),
            (FE_DOWNWARD, Round::Down),
            (FE_UPWARD, Round::Up),
            (FE_TOWARDZERO, Round::Zero),
        ] {
            let got_exp = with_rounding_mode(mode, || exp(x));
            let mut ref_exp = Float::with_val(64, f80_to_mpfr(x));
            ref_exp.exp_round(round);
            assert!(
                ulp_err_f80(got_exp, &ref_exp) == 0.0,
                "f80::exp directed mode {mode:#x}"
            );
            let got_div = with_rounding_mode(mode, || x / y);
            let mut ref_div = Float::with_val(64, f80_to_mpfr(x));
            ref_div /= f80_to_mpfr(y);
            // Compute exact 64-bit rounded quotient via 256-bit then to 64-bit in `round`:
            let exact_q = Float::with_val(REF_PREC, f80_to_mpfr(x) / f80_to_mpfr(y));
            let mut q64 = Float::new(64);
            q64.assign_round(&exact_q, round);
            assert!(
                ulp_err_f80(got_div, &q64) == 0.0,
                "f80::div directed mode {mode:#x}"
            );
            let _ = ref_div;
        }
    }

    use proptest::prelude::*;

    fn f80_finite_strategy() -> impl Strategy<Value = F80> {
        prop_oneof![
            4 => (-50.0f64..50.0f64, any::<u16>()).prop_map(|(x, lo)| {
                let b = F80::from_f64(x);
                if b.is_zero() {
                    b
                } else {
                    F80::from_bits(b.mantissa() | (lo as u64), b.sign_exp())
                }
            }),
            2 => (any::<u64>(), -16382i32..=16383i32, any::<bool>()).prop_map(|(m, e, neg)| {
                let sign = if neg { 0x8000u16 } else { 0 };
                F80::from_bits(m | (1u64 << 63), sign | ((e + 16383) as u16))
            }),
            1 => (1u64..=0x7fff_ffff_ffff_ffffu64, any::<bool>()).prop_map(|(m, neg)| {
                F80::from_bits(m, if neg { 0x8000 } else { 0 })
            }),
        ]
    }

    proptest! {
        #[test]
        fn ptest_f80_arith_and_elem(x in f80_finite_strategy(), y in f80_finite_strategy()) {
            let fx = f80_to_mpfr(x);
            let fy = f80_to_mpfr(y);
            let check_val = |name: &str, got: F80, exact: &Float, lim: f64| {
                if exact.is_finite() && !exact.is_zero() {
                    let e = exact.get_exp().unwrap_or(0) - 1;
                    if e > 16383 {
                        assert!(got.is_infinite() && got.is_sign_negative() == exact.is_sign_negative(), "{name}: expected inf");
                        return;
                    }
                    if e < -16446 {
                        assert!(got.is_zero() && got.is_sign_negative() == exact.is_sign_negative(), "{name}: expected 0");
                        return;
                    }
                }
                let err = ulp_err_f80(got, exact);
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
