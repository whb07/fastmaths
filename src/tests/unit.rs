//! Deterministic special-case, reference, worst-case, and symmetry unit tests.
use super::*;

/// Correctly rounded results (MPFR) at inputs where the previous
/// fdlibm-based asin/acos/atan/expm1, atan2 and the FMA hypot kernel
/// were off by one ULP step, plus range-boundary values.
#[test]
fn invtrig_expm1_hypot_correctly_rounded_vectors() {
    type Unary = (fn(f64) -> f64, &'static str, f64, f64);
    type Binary = (fn(f64, f64) -> f64, &'static str, f64, f64, f64);
    let unary: [Unary; 12] = [
        (fastmaths::expm1, "expm1", 1.0, 1.718_281_828_459_045_3),
        (
            fastmaths::expm1,
            "expm1",
            -0.214_498_955_505_644_9,
            -0.193_054_345_418_358_5,
        ),
        (
            fastmaths::expm1,
            "expm1",
            709.7,
            1.654_984_027_680_264_4e308,
        ),
        (fastmaths::expm1, "expm1", -38.0, -1.0),
        (
            fastmaths::asin,
            "asin",
            0.215_050_876_495_699_76,
            0.216_743_924_922_395_94,
        ),
        (
            fastmaths::asin,
            "asin",
            -0.973_882_145_912_617_9,
            -1.341_744_616_444_679_3,
        ),
        (
            fastmaths::asin,
            "asin",
            0.963_639_984_846_939_9,
            1.300_305_962_206_147_7,
        ),
        (
            fastmaths::acos,
            "acos",
            0.134_650_298_976_784_5,
            1.435_735_787_754_107_3,
        ),
        (
            fastmaths::acos,
            "acos",
            -0.529_610_821_242_913_6,
            2.128_938_019_433_110_5,
        ),
        (
            fastmaths::acos,
            "acos",
            0.177_090_606_521_286_72,
            1.392_766_782_686_042,
        ),
        (
            fastmaths::atan,
            "atan",
            14.263_187_002_981_184,
            1.500_800_307_075_328,
        ),
        (
            fastmaths::atan,
            "atan",
            -1e300,
            -core::f64::consts::FRAC_PI_2,
        ),
    ];
    for (f, name, x, want) in unary {
        assert_eq!(f(x).to_bits(), want.to_bits(), "{name}({x:?})");
    }
    let binary: [Binary; 3] = [
        (
            fastmaths::atan2,
            "atan2",
            0.75,
            4.676_068_979_005_564,
            0.159_036_608_509_495_77,
        ),
        (
            fastmaths::atan2,
            "atan2",
            -84_566.702_291_749_3,
            287_943.732_513_478_7,
            -0.285_659_419_954_704_95,
        ),
        (
            fastmaths::hypot,
            "hypot",
            710.0,
            -110.508_309_038_145_11,
            718.548_597_080_580_3,
        ),
    ];
    for (f, name, x, y, want) in binary {
        assert_eq!(f(x, y).to_bits(), want.to_bits(), "{name}({x:?}, {y:?})");
    }
    // Range edges: exact values and signs.
    assert_eq!(fastmaths::asin(1.0), core::f64::consts::FRAC_PI_2);
    assert_eq!(fastmaths::asin(-0.0).to_bits(), (-0.0f64).to_bits());
    assert_eq!(fastmaths::acos(1.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(fastmaths::acos(-1.0), core::f64::consts::PI);
    assert!(fastmaths::asin(1.0 + f64::EPSILON).is_nan());
    assert!(fastmaths::acos(f64::NAN).is_nan());
    assert!(fastmaths::atan(f64::NAN).is_nan());
    assert_eq!(fastmaths::expm1(-0.0).to_bits(), (-0.0f64).to_bits());
    assert_eq!(fastmaths::expm1(f64::NEG_INFINITY), -1.0);
    assert_eq!(fastmaths::expm1(710.0), f64::INFINITY);
}

#[test]
fn exp_special_cases() {
    let nan = f64::NAN;
    let pos_inf = f64::INFINITY;
    let neg_inf = f64::NEG_INFINITY;

    assert!(fastmaths::exp(nan).is_nan());
    assert_eq!(fastmaths::exp(pos_inf), f64::INFINITY);
    assert_eq!(fastmaths::exp(neg_inf), 0.0);
    assert_eq!(fastmaths::exp(0.0).to_bits(), 1.0f64.to_bits());
    assert_eq!(fastmaths::exp(-0.0).to_bits(), 1.0f64.to_bits());
}

#[test]
fn exp_matches_std_ulps() {
    let inputs = exp_inputs();

    for &x in &inputs {
        let actual = fastmaths::exp(x);
        let context = format!("exp({x})");
        assert_ulp_eq_exp(actual, x, MAX_ULP_TOL, &context);
    }
}

#[test]
fn ln_special_cases() {
    let nan = f64::NAN;
    let pos_inf = f64::INFINITY;

    assert!(fastmaths::ln(nan).is_nan());
    assert_eq!(fastmaths::ln(pos_inf), f64::INFINITY);
    assert_eq!(fastmaths::ln(0.0), f64::NEG_INFINITY);
    assert_eq!(fastmaths::ln(-0.0), (-0.0f64).ln());
    assert!(fastmaths::ln(-1.0).is_nan());
}

#[test]
fn ln_matches_reference_ulps() {
    let inputs = ln_inputs();

    for &x in &inputs {
        let expected = ln_reference(x);
        let actual = fastmaths::ln(x);
        let context = format!("ln({x})");
        assert_ulp_eq(actual, expected, MAX_ULP_TOL, &context);
    }
}

#[test]
fn log1p_special_cases() {
    assert!(fastmaths::log1p(f64::NAN).is_nan());
    assert_eq!(fastmaths::log1p(f64::INFINITY), f64::INFINITY);
    assert_eq!(fastmaths::log1p(0.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(fastmaths::log1p(-0.0).to_bits(), (-0.0f64).to_bits());
    assert_eq!(fastmaths::log1p(-1.0), f64::NEG_INFINITY);
    assert!(fastmaths::log1p(-1.5).is_nan());
}

#[test]
fn log1p_matches_reference_ulps() {
    for &x in &log1p_inputs() {
        let expected = log1p_reference(x);
        let actual = fastmaths::log1p(x);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("log1p({x})"));
    }
}

#[test]
fn rounding_special_cases() {
    assert!(fastmaths::floor(f64::NAN).is_nan());
    assert!(fastmaths::ceil(f64::NAN).is_nan());
    assert!(fastmaths::trunc(f64::NAN).is_nan());
    assert!(fastmaths::round(f64::NAN).is_nan());
    assert!(fastmaths::rint(f64::NAN).is_nan());
    assert!(fastmaths::nearbyint(f64::NAN).is_nan());

    assert_eq!(fastmaths::floor(f64::INFINITY), f64::INFINITY);
    assert_eq!(fastmaths::ceil(f64::INFINITY), f64::INFINITY);
    assert_eq!(fastmaths::trunc(f64::INFINITY), f64::INFINITY);
    assert_eq!(fastmaths::round(f64::INFINITY), f64::INFINITY);
    assert_eq!(fastmaths::rint(f64::INFINITY), f64::INFINITY);
    assert_eq!(fastmaths::nearbyint(f64::INFINITY), f64::INFINITY);

    assert_eq!(fastmaths::floor(f64::NEG_INFINITY), f64::NEG_INFINITY);
    assert_eq!(fastmaths::ceil(f64::NEG_INFINITY), f64::NEG_INFINITY);
    assert_eq!(fastmaths::trunc(f64::NEG_INFINITY), f64::NEG_INFINITY);
    assert_eq!(fastmaths::round(f64::NEG_INFINITY), f64::NEG_INFINITY);
    assert_eq!(fastmaths::rint(f64::NEG_INFINITY), f64::NEG_INFINITY);
    assert_eq!(fastmaths::nearbyint(f64::NEG_INFINITY), f64::NEG_INFINITY);

    assert_eq!(fastmaths::trunc(-0.0).to_bits(), (-0.0_f64).to_bits());
    assert_eq!(fastmaths::ceil(-0.3).to_bits(), (-0.0_f64).to_bits());
    assert_eq!(fastmaths::round(-0.3).to_bits(), (-0.0_f64).to_bits());
    assert_eq!(fastmaths::rint(-0.3).to_bits(), (-0.0_f64).to_bits());
}

#[test]
fn rounding_matches_reference_bits() {
    type Case = (&'static str, fn(f64) -> f64, fn(f64) -> f64);
    let cases: [Case; 6] = [
        ("floor", fastmaths::floor, floor_reference),
        ("ceil", fastmaths::ceil, ceil_reference),
        ("trunc", fastmaths::trunc, trunc_reference),
        ("round", fastmaths::round, round_reference),
        ("rint", fastmaths::rint, rint_reference),
        ("nearbyint", fastmaths::nearbyint, nearbyint_reference),
    ];
    for &x in &rounding_inputs() {
        for (name, f, reference) in cases {
            assert_bits_eq(f(x), reference(x), &format!("{name}({x:e})"));
        }
    }
}

#[test]
fn int_rounding_matches_reference() {
    for &x in &rounding_inputs() {
        assert_eq!(fastmaths::lrint(x), lrint_reference(x), "lrint({x})");
        assert_eq!(fastmaths::llrint(x), llrint_reference(x), "llrint({x})");
        assert_eq!(fastmaths::lround(x), lround_reference(x), "lround({x})");
        assert_eq!(fastmaths::llround(x), llround_reference(x), "llround({x})");
    }
}

#[test]
fn copysign_fabs_special_cases() {
    assert_eq!(fastmaths::fabs(-0.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(
        fastmaths::copysign(1.0, -0.0).to_bits(),
        (-1.0f64).to_bits()
    );
    assert!(fastmaths::fabs(f64::NAN).is_nan());
}

#[test]
fn copysign_fabs_matches_reference() {
    let inputs = [
        (1.0, 1.0),
        (1.0, -1.0),
        (-1.0, 1.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (-0.0, 1.0),
        (1e-300, -1.0),
        (-1e-300, 1.0),
        (1e6, -1e6),
    ];
    for &(x, y) in &inputs {
        let actual = fastmaths::copysign(x, y);
        let expected = copysign_reference(x, y);
        assert_eq!(
            actual.to_bits(),
            expected.to_bits(),
            "copysign({x}, {y}) expected {expected}, got {actual}"
        );
    }
    for &(x, _) in &inputs {
        let actual = fastmaths::fabs(x);
        let expected = fabs_reference(x);
        if expected.is_nan() {
            assert!(actual.is_nan(), "fabs({x}) expected NaN");
        } else {
            assert_eq!(
                actual.to_bits(),
                expected.to_bits(),
                "fabs({x}) expected {expected}, got {actual}"
            );
        }
    }
}

#[test]
fn fma_matches_reference_bits() {
    for &(x, y, z) in &fma_inputs() {
        let actual = fastmaths::fma(x, y, z);
        let expected = fma_reference(x, y, z);
        assert_bits_eq(actual, expected, &format!("fma({x}, {y}, {z})"));
    }
}

#[test]
fn scaling_special_cases() {
    let (m, e) = fastmaths::frexp(0.0);
    assert_eq!(m.to_bits(), 0.0f64.to_bits());
    assert_eq!(e, 0);
    let (m, e) = fastmaths::frexp(f64::INFINITY);
    assert_eq!(m, f64::INFINITY);
    assert_eq!(e, 0);
    assert_eq!(fastmaths::ldexp(f64::INFINITY, 5), f64::INFINITY);
    assert_eq!(fastmaths::scalbn(f64::INFINITY, -5), f64::INFINITY);
}

#[test]
fn scaling_matches_reference_bits() {
    for &x in &scaling_inputs() {
        let (m_a, e_a) = fastmaths::frexp(x);
        let (m_e, e_e) = frexp_reference(x);
        assert_bits_eq(m_a, m_e, &format!("frexp({x}) mantissa"));
        assert_eq!(e_a, e_e, "frexp({x}) exponent");
    }
    for &(x, n) in &scalbn_inputs() {
        let actual = fastmaths::scalbn(x, n);
        let expected = scalbn_reference(x, n);
        assert_bits_eq(actual, expected, &format!("scalbn({x},{n})"));
        let actual = fastmaths::ldexp(x, n);
        let expected = ldexp_reference(x, n);
        assert_bits_eq(actual, expected, &format!("ldexp({x},{n})"));
    }
    for &(x, n) in &scalbln_inputs() {
        let actual = fastmaths::scalbln(x, n);
        let expected = scalbln_reference(x, n);
        assert_bits_eq(actual, expected, &format!("scalbln({x},{n})"));
    }
}

#[test]
fn remquo_matches_reference_bits() {
    for &(x, y) in &remquo_inputs() {
        let (actual_r, actual_q) = fastmaths::remquo(x, y);
        let (expected_r, expected_q) = remquo_reference(x, y);
        assert_bits_eq(actual_r, expected_r, &format!("remquo({x}, {y})"));
        assert_eq!(actual_q, expected_q, "remquo({x}, {y}) quotient");
    }
    // glibc's quotient is 8 (not 0) when the rounded quotient is a
    // nonzero multiple of 8 reached by rounding up.
    for (x, y, r, q) in [
        (-23762.75, 374.0, 173.25, -8),
        (15.5, 2.0, -0.5, 8),
        (-15.5, -2.0, 0.5, 8),
        (7.5, 1.0, -0.5, 8),
        (8.5, 1.0, 0.5, 0),
        (9.0, 1.0, 0.0, 1),
        (-2.0, 2.0, -0.0, -1),
    ] {
        let (got_r, got_q) = fastmaths::remquo(x, y);
        assert_bits_eq(got_r, r, &format!("remquo({x}, {y})"));
        assert_eq!(got_q, q, "remquo({x}, {y}) quotient");
        assert_eq!(remquo_reference(x, y), (r, q), "reference remquo({x}, {y})");
    }
}

#[test]
fn exp2_special_cases() {
    assert!(fastmaths::exp2(f64::NAN).is_nan());
    assert_eq!(fastmaths::exp2(f64::INFINITY), f64::INFINITY);
    assert_eq!(fastmaths::exp2(f64::NEG_INFINITY), 0.0);
    assert_eq!(fastmaths::exp2(0.0).to_bits(), 1.0f64.to_bits());
    assert_eq!(fastmaths::exp2(-0.0).to_bits(), 1.0f64.to_bits());
}

#[test]
fn exp2_matches_reference_ulps() {
    for &x in &exp2_inputs() {
        let actual = fastmaths::exp2(x);
        let expected = exp2_reference(x);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("exp2({x})"));
    }
}

#[test]
fn expm1_special_cases() {
    assert!(fastmaths::expm1(f64::NAN).is_nan());
    assert_eq!(fastmaths::expm1(f64::INFINITY), f64::INFINITY);
    assert_eq!(fastmaths::expm1(f64::NEG_INFINITY), -1.0);
    assert_eq!(fastmaths::expm1(0.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(fastmaths::expm1(-0.0).to_bits(), (-0.0f64).to_bits());
}

#[test]
fn expm1_matches_reference_ulps() {
    for &x in &expm1_inputs() {
        let actual = fastmaths::expm1(x);
        let expected = expm1_reference(x);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("expm1({x})"));
    }
}

#[test]
fn expm1_regression_for_sinh_case_seed() {
    let x = 1.7335082797141748_f64;
    let actual = fastmaths::expm1(x);
    let expected = expm1_reference(x);
    assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("expm1({x})"));
}

#[test]
fn log2_log10_special_cases() {
    assert!(fastmaths::log2(f64::NAN).is_nan());
    assert!(fastmaths::log10(f64::NAN).is_nan());
    assert_eq!(fastmaths::log2(f64::INFINITY), f64::INFINITY);
    assert_eq!(fastmaths::log10(f64::INFINITY), f64::INFINITY);
    assert_eq!(fastmaths::log2(0.0), f64::NEG_INFINITY);
    assert_eq!(fastmaths::log10(0.0), f64::NEG_INFINITY);
    assert!(fastmaths::log2(-1.0).is_nan());
    assert!(fastmaths::log10(-1.0).is_nan());
}

#[test]
fn log2_log10_matches_reference_ulps() {
    for &x in &ln_inputs() {
        let actual = fastmaths::log2(x);
        let expected = log2_reference(x);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("log2({x})"));

        let actual = fastmaths::log10(x);
        let expected = log10_reference(x);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("log10({x})"));
    }
}

#[test]
fn log10_regression_case_seed() {
    for x in [1.017_091_338_276_825_4, 0.749_999_999_999_997] {
        let actual = fastmaths::log10(x);
        let expected = log10_reference(x);
        assert_ulp_eq(
            actual,
            expected,
            DERIVED_ULP_TOL,
            &format_case("log10", x, "seed"),
        );
    }
}

#[test]
fn tan_special_cases() {
    assert!(fastmaths::tan(f64::NAN).is_nan());
    assert!(fastmaths::tan(f64::INFINITY).is_nan());
    assert!(fastmaths::tan(f64::NEG_INFINITY).is_nan());
}

#[test]
fn tan_matches_reference_ulps() {
    for &x in &tan_inputs() {
        let actual = fastmaths::tan(x);
        let expected = tan_reference(x);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("tan({x})"));
    }
}

/// Reported inputs (large-argument reduction, a panic report, a
/// downstream j0 crate, sincos' tiny-|x| cos) and their correctly rounded
/// results: sin, cos, tan and the matching half of sincos must return
/// them exactly (with MPFR the stored results are checked too).
#[test]
fn trig_report_vectors_match_correctly_rounded() {
    // (function, x, correctly rounded result), as bits.
    let cases: [(&str, u64, u64); 12] = [
        ("cos", 0x5dce_24ef_c842_0203, 0xbfc1_edf4_1cc6_461c),
        ("tan", 0x550a_8e76_3949_1c7d, 0x4005_1e37_0d75_bf1e),
        ("tan", 0xc3cb_6953_516f_f6b6, 0xc01f_23fa_3e2f_082a),
        ("tan", 0x7660_ee38_91ca_8622, 0x3fe8_23b5_18a4_fb85),
        ("sin", 1e100f64.to_bits(), 0xbfd8_5c5e_5b92_9359),
        ("sin", 0x4113_2ce9_0b32_173e, 0xbff0_0000_0000_0000),
        ("cos", 0xc0fe_2d0a_dd56_84a0, 0xbfe1_4f34_8fed_47b7),
        ("tan", 0x3fec_8afe_2727_5484, 0x3ff3_d54e_1e32_c6dc),
        ("sin", 0x7fec_071b_22fb_bafa, 0x3fe6_9ff0_8359_8c45),
        ("cos", 0x7fec_071b_22fb_bafa, 0xbfe6_a14c_446c_c932),
        ("cos", 0x3e4f_ffff_ffff_ffff, 0x3fef_ffff_ffff_ffff),
        ("cos", 0x3e48_0000_0000_0000, 0x3fef_ffff_ffff_ffff),
    ];
    let mut bad = Vec::new();
    for (name, xb, wb) in cases {
        let x = f64::from_bits(xb);
        let (got, half) = match name {
            "sin" => (fastmaths::sin(x), Some(fastmaths::sincos(x).0)),
            "cos" => (fastmaths::cos(x), Some(fastmaths::sincos(x).1)),
            _ => (fastmaths::tan(x), None),
        };
        for (label, v) in [(name, Some(got)), ("sincos", half)] {
            if let Some(v) = v.filter(|v| v.to_bits() != wb) {
                bad.push(format!(
                    "{label} ({name}) at {xb:#018x}: {:#018x}, want {wb:#018x}",
                    v.to_bits()
                ));
            }
        }
        #[cfg(feature = "mpfr")]
        {
            let mp = match name {
                "sin" => mpfr_sin(x),
                "cos" => mpfr_cos(x),
                _ => mpfr_tan(x),
            };
            assert_eq!(
                mp.rounded(Round::Nearest).to_bits(),
                wb,
                "{name}({xb:#018x}): stored result"
            );
        }
    }
    assert!(bad.is_empty(), "trig report vectors:\n{}", bad.join("\n"));
}

/// Exact results raise no exception flags (glibc raises none for these;
/// it does raise INEXACT for some other exact cases, e.g. cbrt(27) or
/// pow(2, 10), which fastmaths may match).
#[cfg(target_arch = "x86_64")]
#[test]
fn exact_results_raise_no_flags() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;
    type Case = (&'static str, f64, f64, fn(f64, f64) -> f64, f64);
    let cases: [Case; 56] = [
        ("sqrt", 4.0, 0.0, |x, _| fastmaths::sqrt(x), 2.0),
        ("exp", 0.0, 0.0, |x, _| fastmaths::exp(x), 1.0),
        ("exp2", 10.0, 0.0, |x, _| fastmaths::exp2(x), 1024.0),
        ("exp2", -3.0, 0.0, |x, _| fastmaths::exp2(x), 0.125),
        ("expm1", 0.0, 0.0, |x, _| fastmaths::expm1(x), 0.0),
        ("ln", 1.0, 0.0, |x, _| fastmaths::ln(x), 0.0),
        ("log10", 1.0, 0.0, |x, _| fastmaths::log10(x), 0.0),
        ("log1p", 0.0, 0.0, |x, _| fastmaths::log1p(x), 0.0),
        ("sin", 0.0, 0.0, |x, _| fastmaths::sin(x), 0.0),
        ("cos", 0.0, 0.0, |x, _| fastmaths::cos(x), 1.0),
        ("tan", 0.0, 0.0, |x, _| fastmaths::tan(x), 0.0),
        ("asin", 0.0, 0.0, |x, _| fastmaths::asin(x), 0.0),
        ("acos", 1.0, 0.0, |x, _| fastmaths::acos(x), 0.0),
        ("atan", 0.0, 0.0, |x, _| fastmaths::atan(x), 0.0),
        ("sinh", 0.0, 0.0, |x, _| fastmaths::sinh(x), 0.0),
        ("cosh", 0.0, 0.0, |x, _| fastmaths::cosh(x), 1.0),
        ("tanh", 0.0, 0.0, |x, _| fastmaths::tanh(x), 0.0),
        ("asinh", 0.0, 0.0, |x, _| fastmaths::asinh(x), 0.0),
        ("acosh", 1.0, 0.0, |x, _| fastmaths::acosh(x), 0.0),
        ("atanh", 0.0, 0.0, |x, _| fastmaths::atanh(x), 0.0),
        ("erf", 0.0, 0.0, |x, _| fastmaths::erf(x), 0.0),
        ("erfc", 0.0, 0.0, |x, _| fastmaths::erfc(x), 1.0),
        ("tgamma", 1.0, 0.0, |x, _| fastmaths::tgamma(x), 1.0),
        ("lgamma", 1.0, 0.0, |x, _| fastmaths::lgamma(x), 0.0),
        ("lgamma", 2.0, 0.0, |x, _| fastmaths::lgamma(x), 0.0),
        ("pow", 7.0, 0.0, fastmaths::pow, 1.0),
        ("hypot", 3.0, 4.0, fastmaths::hypot, 5.0),
        ("hypot", 5.0, 12.0, fastmaths::hypot, 13.0),
        ("atan2", 0.0, 1.0, fastmaths::atan2, 0.0),
        ("fmod", 7.5, 2.0, fastmaths::fmod, 1.5),
        ("remainder", 7.5, 2.0, fastmaths::remainder, -0.5),
        ("fma", 2.0, 3.0, |x, y| fastmaths::fma(x, y, 4.0), 10.0),
        ("fma", 0.5, -0.25, |x, y| fastmaths::fma(x, y, 0.125), 0.0),
        ("frexp", 8.0, 0.0, |x, _| fastmaths::frexp(x).0, 0.5),
        (
            "frexp.exp",
            8.0,
            0.0,
            |x, _| f64::from(fastmaths::frexp(x).1),
            4.0,
        ),
        ("frexp", pow2(-1070), 0.0, |x, _| fastmaths::frexp(x).0, 0.5),
        ("ldexp", 0.75, 0.0, |x, _| fastmaths::ldexp(x, 3), 6.0),
        ("ldexp", 1.0, 0.0, |x, _| fastmaths::ldexp(x, -1074), 5e-324),
        ("scalbn", 1.5, 0.0, |x, _| fastmaths::scalbn(x, -2), 0.375),
        (
            "scalbln",
            1.5,
            0.0,
            |x, _| fastmaths::scalbln(x, 10),
            1536.0,
        ),
        ("modf", 2.5, 0.0, |x, _| fastmaths::modf(x).0, 0.5),
        ("modf.int", 2.5, 0.0, |x, _| fastmaths::modf(x).1, 2.0),
        ("remquo", 7.5, 2.0, |x, y| fastmaths::remquo(x, y).0, -0.5),
        (
            "remquo.quo",
            7.5,
            2.0,
            |x, y| f64::from(fastmaths::remquo(x, y).1),
            4.0,
        ),
        (
            "ilogb",
            8.0,
            0.0,
            |x, _| f64::from(fastmaths::ilogb(x)),
            3.0,
        ),
        (
            "ilogb",
            5e-324,
            0.0,
            |x, _| f64::from(fastmaths::ilogb(x)),
            -1074.0,
        ),
        ("lrint", 3.0, 0.0, |x, _| fastmaths::lrint(x) as f64, 3.0),
        (
            "llrint",
            -4.0,
            0.0,
            |x, _| fastmaths::llrint(x) as f64,
            -4.0,
        ),
        ("lround", 2.5, 0.0, |x, _| fastmaths::lround(x) as f64, 3.0),
        (
            "llround",
            -2.5,
            0.0,
            |x, _| fastmaths::llround(x) as f64,
            -3.0,
        ),
        ("lround", 7.0, 0.0, |x, _| fastmaths::lround(x) as f64, 7.0),
        ("copysign", 1.5, -0.0, fastmaths::copysign, -1.5),
        ("fabs", -2.0, 0.0, |x, _| fastmaths::fabs(x), 2.0),
        ("sincos.sin", 0.0, 0.0, |x, _| fastmaths::sincos(x).0, 0.0),
        ("sincos.cos", 0.0, 0.0, |x, _| fastmaths::sincos(x).1, 1.0),
        ("sincos", -0.0, 0.0, |x, _| fastmaths::sincos(x).1, 1.0),
    ];
    for (name, x, y, f, want) in cases {
        let (got, flags) = with_ieee_flags(|| f(black_box(x), black_box(y)));
        assert_eq!(got, want, "{name}({x}, {y})");
        assert_eq!(flags, 0, "{name}({x}, {y}) raised {flags:#x}");
    }
}

/// Monotonic functions never step backwards between adjacent inputs, and
/// odd/even functions are exactly symmetric, checked around every power
/// of two, the implementations' branch points and random points (where a
/// switch of table, polynomial or path most easily breaks either).
#[test]
fn monotonic_and_symmetric() {
    let step = |x: f64, k: i64| f64::from_bits((x.to_bits() as i64 + k) as u64);
    // (name, f, domain lo, hi, +1 increasing / -1 decreasing / 0 not
    // monotonic, odd/even)
    type Case = (&'static str, fn(f64) -> f64, f64, f64, i32, Option<bool>);
    let cases: [Case; 33] = [
        ("exp", fastmaths::exp, -745.0, 709.0, 1, None),
        ("exp2", fastmaths::exp2, -1074.0, 1023.0, 1, None),
        ("exp10", fastmaths::exp10, -323.0, 308.0, 1, None),
        ("expm1", fastmaths::expm1, -50.0, 709.0, 1, None),
        ("ln", fastmaths::ln, 1e-300, 1e300, 1, None),
        ("log2", fastmaths::log2, 1e-300, 1e300, 1, None),
        ("log10", fastmaths::log10, 1e-300, 1e300, 1, None),
        ("log1p", fastmaths::log1p, -0.999, 1e300, 1, None),
        ("sin", fastmaths::sin, -1.57, 1.57, 1, Some(true)),
        ("cos", fastmaths::cos, 0.0, 3.1, -1, Some(false)),
        ("tan", fastmaths::tan, -1.57, 1.57, 1, Some(true)),
        ("sincos.sin", TRIG_FNS[3].1, -1.57, 1.57, 1, Some(true)),
        ("sincos.cos", TRIG_FNS[4].1, 0.0, 3.1, -1, Some(false)),
        // Symmetry over the whole range.
        ("sin", fastmaths::sin, 0.0, f64::MAX, 0, Some(true)),
        ("cos", fastmaths::cos, 0.0, f64::MAX, 0, Some(false)),
        ("tan", fastmaths::tan, 0.0, f64::MAX, 0, Some(true)),
        ("sincos.sin", TRIG_FNS[3].1, 0.0, f64::MAX, 0, Some(true)),
        ("sincos.cos", TRIG_FNS[4].1, 0.0, f64::MAX, 0, Some(false)),
        ("asin", fastmaths::asin, -1.0, 1.0, 1, Some(true)),
        ("acos", fastmaths::acos, -1.0, 1.0, -1, None),
        ("atan", fastmaths::atan, -1e300, 1e300, 1, Some(true)),
        ("sinh", fastmaths::sinh, -709.0, 709.0, 1, Some(true)),
        ("cosh", fastmaths::cosh, 0.0, 709.0, 1, Some(false)),
        ("tanh", fastmaths::tanh, -30.0, 30.0, 1, Some(true)),
        ("asinh", fastmaths::asinh, -1e300, 1e300, 1, Some(true)),
        ("acosh", fastmaths::acosh, 1.0, 1e300, 1, None),
        ("atanh", fastmaths::atanh, -1.0, 1.0, 1, Some(true)),
        ("erf", fastmaths::erf, -7.0, 7.0, 1, Some(true)),
        ("erfc", fastmaths::erfc, -7.0, 28.0, -1, None),
        ("cbrt", fastmaths::cbrt, -1e300, 1e300, 1, Some(true)),
        ("sqrt", fastmaths::sqrt, 0.0, 1e300, 1, None),
        // Gamma increases right of its minimum at 1.4616...
        (
            "tgamma",
            fastmaths::tgamma,
            1.4616321449683623,
            171.0,
            1,
            None,
        ),
        (
            "lgamma",
            fastmaths::lgamma,
            1.4616321449683623,
            1e300,
            1,
            None,
        ),
    ];
    let mut centers: Vec<f64> = (-60..=12).map(|e| 2f64.powi(e)).collect();
    // Branch points: table and polynomial switches, path thresholds.
    centers.extend([
        0.126,
        0.855_469,
        0.25,
        0.75,
        1.0 / 128.0,
        1.0 / 64.0,
        128.0,
        38.816,
        0.414_213_562,
        0.292_893_219,
        19.061_546_540,
        0.921_875,
        0.843_75,
        1.25,
        2.857,
        5.9,
        6.0,
        27.2,
        0.984_375,
        core::f64::consts::LN_2,
        2.426_265,
        3.0,
        22.0,
        709.78,
        708.39,
        744.4,
        2f64.powi(66),
        1e6,
        1e12,
        1e20,
        1e100,
        1e300,
        f64::MAX,
    ]);
    let mut state = 0x6d6f_6e6f_746f_6e65u64;
    for _ in 0..100 {
        centers.push(rand_f64_unit(&mut state) * 40.0);
    }
    let points: Vec<f64> = centers.iter().flat_map(|&c| [c, -c]).collect();
    let mut bad = Vec::new();
    for (name, f, lo, hi, dir, parity) in cases {
        for &c in &points {
            for k in -64..64 {
                if dir == 0 {
                    break;
                }
                let (a, b) = (step(c, k), step(c, k + 1));
                if !(lo <= a && a < b && b <= hi) {
                    continue;
                }
                let (fa, fb) = (f(a), f(b));
                if fa.is_nan() || fb.is_nan() || (dir > 0 && fb < fa) || (dir < 0 && fb > fa) {
                    bad.push(format!("{name}: f({a:e}) = {fa:e}, f({b:e}) = {fb:e}"));
                }
            }
            if let Some(odd) = parity {
                let x = c.abs();
                if x == 0.0 || x > hi {
                    continue;
                }
                let (p, m) = (f(x), f(-x));
                let want = if odd { (-p).to_bits() } else { p.to_bits() };
                if m.to_bits() != want {
                    bad.push(format!("{name}: f({x:e}) = {p:e}, f(-x) = {m:e}"));
                }
            }
        }
    }
    bad.truncate(20);
    assert!(bad.is_empty(), "monotonicity/symmetry:\n{}", bad.join("\n"));
}

/// The hardest-to-round inputs known for each function (CORE-MATH's
/// worst-case lists; see worst_cases.rs). The correctly rounded functions
/// must return the correctly rounded result exactly; the others at most
/// one step from it, and (with MPFR) within their worst-case true error.
/// sin and cos are also checked through sincos. In the directed rounding
/// modes (with MPFR) every function stays within its directed bound.
#[test]
fn worst_case_inputs() {
    let eval = |name: &str, x: f64, y: f64| -> f64 {
        match name {
            "cbrt" => fastmaths::cbrt(x),
            "asin" => fastmaths::asin(x),
            "acos" => fastmaths::acos(x),
            "atan" => fastmaths::atan(x),
            "atan2" => fastmaths::atan2(x, y),
            "expm1" => fastmaths::expm1(x),
            "hypot" => fastmaths::hypot(x, y),
            "tanh" => fastmaths::tanh(x),
            "atanh" => fastmaths::atanh(x),
            "erf" => fastmaths::erf(x),
            "erfc" => fastmaths::erfc(x),
            "exp" => fastmaths::exp(x),
            "exp2" => fastmaths::exp2(x),
            "exp10" => fastmaths::exp10(x),
            "log" => fastmaths::ln(x),
            "log2" => fastmaths::log2(x),
            "log10" => fastmaths::log10(x),
            "log1p" => fastmaths::log1p(x),
            "sinh" => fastmaths::sinh(x),
            "cosh" => fastmaths::cosh(x),
            "asinh" => fastmaths::asinh(x),
            "acosh" => fastmaths::acosh(x),
            "lgamma" => fastmaths::lgamma(x),
            "tgamma" => fastmaths::tgamma(x),
            "pow" => fastmaths::pow(x, y),
            "sin" => fastmaths::sin(x),
            "cos" => fastmaths::cos(x),
            "tan" => fastmaths::tan(x),
            "sincos.sin" => fastmaths::sincos(x).0,
            "sincos.cos" => fastmaths::sincos(x).1,
            _ => panic!("no function {name}"),
        }
    };
    #[cfg(feature = "mpfr")]
    let mpfr = |name: &str, x: f64, y: f64| -> Reference {
        match name {
            "cbrt" => mpfr_cbrt(x),
            "asin" => mpfr_asin(x),
            "acos" => mpfr_acos(x),
            "atan" => mpfr_atan(x),
            "atan2" => mpfr_atan2(x, y),
            "expm1" => mpfr_expm1(x),
            "hypot" => mpfr_hypot(x, y),
            "tanh" => mpfr_tanh(x),
            "atanh" => mpfr_atanh(x),
            "erf" => mpfr_erf(x),
            "erfc" => mpfr_erfc(x),
            "exp" => mpfr_exp(x),
            "exp2" => mpfr_exp2(x),
            "exp10" => mpfr_exp10(x),
            "log" => mpfr_ln(x),
            "log2" => mpfr_log2(x),
            "log10" => mpfr_log10(x),
            "log1p" => mpfr_log1p(x),
            "sinh" => mpfr_sinh(x),
            "cosh" => mpfr_cosh(x),
            "asinh" => mpfr_asinh(x),
            "acosh" => mpfr_acosh(x),
            "lgamma" => mpfr_lgamma(x),
            "tgamma" => mpfr_tgamma(x),
            "pow" => mpfr_pow(x, y),
            _ => mpfr_trig(name, x),
        }
    };
    let mut bad = Vec::new();
    for &(name, xb, yb, wb) in crate::worst_cases::WORST_CASES {
        let (x, y, want) = (f64::from_bits(xb), f64::from_bits(yb), f64::from_bits(wb));
        let names: &[&str] = match name {
            "sin" => &["sin", "sincos.sin"],
            "cos" => &["cos", "sincos.cos"],
            _ => &[name],
        };
        for &name in names {
            let got = eval(name, x, y);
            let steps = ulp_steps_between(got, want);
            let exact = matches!(name, "cbrt" | "erf" | "erfc");
            if steps > u128::from(!exact) {
                bad.push(format!(
                    "{name}({x:e}, {y:e}) = {got:e}, correctly rounded {want:e}"
                ));
            }
            #[cfg(feature = "mpfr")]
            {
                let mp = mpfr(name, x, y);
                assert_eq!(
                    mp.rounded(Round::Nearest).to_bits(),
                    wb,
                    "{name}({x:e}, {y:e}): stored result"
                );
                // Worst-case true errors over the full CORE-MATH lists:
                // about 1/2 ULP (correctly rounded but for the hardest
                // cases) except for these.
                let bound = match name {
                    "acosh" => 0.52,
                    _ => 0.502,
                };
                if !mp.within(got, bound) {
                    let err = mp.error(got);
                    bad.push(format!(
                        "{name}({x:e}, {y:e}): error {err:.4} ULP > {bound}"
                    ));
                }
                #[cfg(all(
                    any(target_os = "linux", target_os = "macos"),
                    any(target_arch = "x86_64", target_arch = "aarch64")
                ))]
                for &(mode, round) in &MPFR_MODES[1..] {
                    use core::hint::black_box;
                    let got = with_rounding_mode(mode, || eval(name, black_box(x), black_box(y)));
                    if name == "cbrt" {
                        assert_bits_eq(
                            got,
                            mp.rounded(round),
                            &format!("cbrt({x:e}) mode {mode:#x}"),
                        );
                    }
                    let bound = directed_bound(name);
                    if !mp.within(got, bound) {
                        let err = mp.error(got);
                        bad.push(format!(
                            "{name}({x:e}, {y:e}) in mode {mode:#x}: {got:e}, error {err:.4} ULP > {bound}"
                        ));
                    }
                }
            }
        }
    }
    bad.truncate(30);
    assert!(bad.is_empty(), "worst cases:\n{}", bad.join("\n"));
}

/// A NaN argument comes back as that NaN, quieted: payload and sign kept
/// (what glibc returns), and a signaling NaN never passed through as is
/// (bit operations aside). With two NaN arguments the result is one of
/// them, quieted.
#[test]
fn nan_arguments_propagate_quieted() {
    use core::hint::black_box;
    const QUIET: u64 = 0x0008_0000_0000_0000;
    let nans = [
        0x7ff8_0000_0000_1234u64,
        0xfff8_0000_0000_1234,
        0x7ff0_0000_0000_1234,
        0xfff0_0000_0000_1234,
    ];
    let other = 0x7ff8_0000_0000_9999u64;
    type Unary = (&'static str, fn(f64) -> f64);
    type Binary = (&'static str, fn(f64, f64) -> f64);
    let unary: [Unary; 34] = [
        ("acos", fastmaths::acos),
        ("acosh", fastmaths::acosh),
        ("asin", fastmaths::asin),
        ("asinh", fastmaths::asinh),
        ("atan", fastmaths::atan),
        ("atanh", fastmaths::atanh),
        ("cbrt", fastmaths::cbrt),
        ("ceil", fastmaths::ceil),
        ("cos", fastmaths::cos),
        ("cosh", fastmaths::cosh),
        ("erf", fastmaths::erf),
        ("erfc", fastmaths::erfc),
        ("exp", fastmaths::exp),
        ("exp10", fastmaths::exp10),
        ("exp2", fastmaths::exp2),
        ("expm1", fastmaths::expm1),
        ("fabs", |x| fastmaths::copysign(fastmaths::fabs(x), x)),
        ("floor", fastmaths::floor),
        ("lgamma", fastmaths::lgamma),
        ("ln", fastmaths::ln),
        ("log10", fastmaths::log10),
        ("log1p", fastmaths::log1p),
        ("log2", fastmaths::log2),
        ("logb", fastmaths::logb),
        ("nearbyint", fastmaths::nearbyint),
        ("rint", fastmaths::rint),
        ("round", fastmaths::round),
        ("sin", fastmaths::sin),
        ("sinh", fastmaths::sinh),
        ("sqrt", fastmaths::sqrt),
        ("tan", fastmaths::tan),
        ("tanh", fastmaths::tanh),
        ("tgamma", fastmaths::tgamma),
        ("trunc", fastmaths::trunc),
    ];
    let binary: [Binary; 7] = [
        ("atan2", fastmaths::atan2),
        ("fdim", fastmaths::fdim),
        ("fmod", fastmaths::fmod),
        ("hypot", fastmaths::hypot),
        ("nextafter", fastmaths::nextafter),
        ("pow", fastmaths::pow),
        ("remainder", fastmaths::remainder),
    ];
    let mut bad = Vec::new();
    // wasm leaves NaN payloads of arithmetic results unspecified (an
    // engine may return the canonical NaN): only a quiet NaN is required.
    let payloads = !cfg!(target_family = "wasm");
    let mut check = |name: &str, args: String, got: f64, want: &[u64]| {
        let quiet_nan = got.to_bits() & 0x7ff8_0000_0000_0000 == 0x7ff8_0000_0000_0000;
        let ok = if payloads {
            want.contains(&got.to_bits())
        } else {
            quiet_nan || want.contains(&got.to_bits())
        };
        if !ok {
            bad.push(format!("{name}({args}) = {:#x}", got.to_bits()));
        }
    };
    for &b in &nans {
        let x = f64::from_bits(b);
        let q = b | QUIET;
        for (name, f) in unary {
            // fabs, a bit operation, may pass a signaling NaN through
            // unchanged. The fabs entry restores the sign, which fabs
            // itself clears.
            let want: &[u64] = if name == "fabs" { &[q, b] } else { &[q] };
            check(name, format!("{b:#x}"), f(black_box(x)), want);
        }
        // fmax/fmin return the other argument for a quiet NaN, but a
        // signaling NaN in either position gives a quiet NaN (glibc).
        if b & QUIET == 0 {
            let y = f64::from_bits(other);
            for (name, f) in [
                ("fmax", fastmaths::fmax as fn(f64, f64) -> f64),
                ("fmin", fastmaths::fmin),
            ] {
                check(name, format!("{b:#x}, 2"), f(black_box(x), 2.0), &[q]);
                check(name, format!("2, {b:#x}"), f(2.0, black_box(x)), &[q]);
                check(
                    name,
                    format!("{b:#x}, nan"),
                    f(black_box(x), y),
                    &[q, other],
                );
                check(
                    name,
                    format!("nan, {b:#x}"),
                    f(y, black_box(x)),
                    &[q, other],
                );
            }
        }
        for (name, f) in binary {
            let y = f64::from_bits(other);
            check(name, format!("{b:#x}, 2"), f(black_box(x), 2.0), &[q]);
            check(name, format!("2, {b:#x}"), f(2.0, black_box(x)), &[q]);
            check(
                name,
                format!("{b:#x}, nan"),
                f(black_box(x), y),
                &[q, other],
            );
            check(
                name,
                format!("nan, {b:#x}"),
                f(y, black_box(x)),
                &[q, other],
            );
        }
        for (i, args) in [(x, 2.0, 3.0), (2.0, x, 3.0), (2.0, 3.0, x)]
            .iter()
            .enumerate()
        {
            let got = fastmaths::fma(black_box(args.0), args.1, args.2);
            check("fma", format!("{b:#x} at {i}"), got, &[q]);
        }
        check(
            "ldexp",
            format!("{b:#x}, 3"),
            fastmaths::ldexp(black_box(x), 3),
            &[q],
        );
        check(
            "ldexp",
            format!("{b:#x}, 0"),
            fastmaths::ldexp(black_box(x), 0),
            &[q],
        );
        check(
            "scalbn",
            format!("{b:#x}, 3"),
            fastmaths::scalbn(black_box(x), 3),
            &[q],
        );
        check(
            "scalbn",
            format!("{b:#x}, 0"),
            fastmaths::scalbn(black_box(x), 0),
            &[q],
        );
        check(
            "scalbln",
            format!("{b:#x}, 3"),
            fastmaths::scalbln(black_box(x), 3),
            &[q],
        );
        check(
            "scalbln",
            format!("{b:#x}, 0"),
            fastmaths::scalbln(black_box(x), 0),
            &[q],
        );
        check(
            "frexp",
            format!("{b:#x}"),
            fastmaths::frexp(black_box(x)).0,
            &[q],
        );
        let (fr, ip) = fastmaths::modf(black_box(x));
        check("modf.frac", format!("{b:#x}"), fr, &[q]);
        check("modf.int", format!("{b:#x}"), ip, &[q]);
        let (sn, cs) = fastmaths::sincos(black_box(x));
        check("sincos.sin", format!("{b:#x}"), sn, &[q]);
        check("sincos.cos", format!("{b:#x}"), cs, &[q]);
        check(
            "remquo",
            format!("{b:#x}, 2"),
            fastmaths::remquo(black_box(x), 2.0).0,
            &[q],
        );
        check(
            "remquo",
            format!("2, {b:#x}"),
            fastmaths::remquo(2.0, black_box(x)).0,
            &[q],
        );
    }
    assert!(bad.is_empty(), "NaN not propagated:\n{}", bad.join("\n"));
}

#[test]
fn asin_acos_special_cases() {
    assert!(fastmaths::asin(f64::NAN).is_nan());
    assert!(fastmaths::acos(f64::NAN).is_nan());
    assert_eq!(fastmaths::asin(1.0), FRAC_PI_2);
    assert_eq!(fastmaths::asin(-1.0), -FRAC_PI_2);
    assert_eq!(fastmaths::acos(1.0), 0.0);
    assert_eq!(fastmaths::acos(-1.0), PI);
    assert!(fastmaths::asin(1.1).is_nan());
    assert!(fastmaths::acos(-1.1).is_nan());
}

#[test]
fn asin_acos_matches_reference_ulps() {
    for &x in &asin_inputs() {
        let actual = fastmaths::asin(x);
        let expected = asin_reference(x);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("asin({x})"));

        let actual = fastmaths::acos(x);
        let expected = acos_reference(x);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("acos({x})"));
    }
}

#[test]
fn atan_matches_reference_ulps() {
    for &x in &atan_inputs() {
        let actual = fastmaths::atan(x);
        let expected = atan_reference(x);
        assert_ulp_eq(actual, expected, MAX_ULP_TOL, &format!("atan({x})"));
    }
}

#[test]
fn atan2_matches_reference_ulps() {
    for &(y, x) in &atan2_inputs() {
        let actual = fastmaths::atan2(y, x);
        let expected = atan2_reference(y, x);
        assert_ulp_eq(actual, expected, MAX_ULP_TOL, &format!("atan2({y},{x})"));
    }
}

#[test]
fn sinh_cosh_tanh_special_cases() {
    assert!(fastmaths::sinh(f64::NAN).is_nan());
    assert!(fastmaths::cosh(f64::NAN).is_nan());
    assert!(fastmaths::tanh(f64::NAN).is_nan());

    assert_eq!(fastmaths::sinh(f64::INFINITY), f64::INFINITY);
    assert_eq!(fastmaths::sinh(f64::NEG_INFINITY), f64::NEG_INFINITY);
    assert_eq!(fastmaths::cosh(f64::INFINITY), f64::INFINITY);
    assert_eq!(fastmaths::cosh(f64::NEG_INFINITY), f64::INFINITY);
    assert_eq!(fastmaths::tanh(f64::INFINITY), 1.0);
    assert_eq!(fastmaths::tanh(f64::NEG_INFINITY), -1.0);
}

#[test]
fn sinh_cosh_tanh_matches_reference_ulps() {
    for &x in &sinh_inputs() {
        let actual = fastmaths::sinh(x);
        let expected = sinh_reference(x);
        assert_ulp_eq(
            actual,
            expected,
            DERIVED_ULP_TOL,
            &format_case("sinh", x, "unit"),
        );
    }
    for &x in &cosh_inputs() {
        let actual = fastmaths::cosh(x);
        let expected = cosh_reference(x);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("cosh({x})"));
    }
    for &x in &tanh_inputs() {
        let actual = fastmaths::tanh(x);
        let expected = tanh_reference(x);
        assert_ulp_eq(actual, expected, TANH_ULP_TOL, &format!("tanh({x})"));
    }
}

#[test]
fn asinh_acosh_atanh_special_cases() {
    assert!(fastmaths::asinh(f64::NAN).is_nan());
    assert!(fastmaths::acosh(f64::NAN).is_nan());
    assert!(fastmaths::atanh(f64::NAN).is_nan());
    assert_eq!(fastmaths::asinh(f64::INFINITY), f64::INFINITY);
    assert_eq!(fastmaths::asinh(f64::NEG_INFINITY), f64::NEG_INFINITY);
    assert_eq!(fastmaths::acosh(f64::INFINITY), f64::INFINITY);
    assert_eq!(fastmaths::atanh(0.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(fastmaths::atanh(-0.0).to_bits(), (-0.0f64).to_bits());
    assert!(fastmaths::acosh(0.5).is_nan());
    assert!(fastmaths::atanh(1.0).is_infinite());
    assert!(fastmaths::atanh(-1.0).is_infinite());
}

/// Inputs once found (by the MPFR proptests) more than 1 ULP off, for
/// sinh at ±x (|x| < 1 rounding, the 1 <= |x| < 22 path), acosh and
/// atanh; and sinh near its overflow threshold (where exp(|x|)
/// overflows), pinned to the correctly rounded value because glibc, the
/// reference without MPFR, is 1.9 ULP off there.
#[test]
fn sinh_acosh_atanh_regression_inputs() {
    type Case = (&'static str, fn(f64) -> f64, fn(f64) -> ApproxRef, f64, f64);
    let mut cases: Vec<Case> = Vec::new();
    for x in [
        0.869_703_472_662_915_1,
        0.061_777_105_376_598_64,
        0.769_934_998_162_594_3,
        0.778_255_941_990_223_4,
        0.815_019_628_039_047,
        0.864_055_146_073_296_8,
        1.408_992_436_517_082,
        2.085_450_924_161_386_8,
        0.739_807_896_039_041_7,
        0.864_874_533_616_754_7,
        0.839_264_735_768_179_8,
        0.723_199_985_761_056,
    ] {
        for x in [x, -x] {
            cases.push(("sinh", fastmaths::sinh, sinh_reference, x, DERIVED_ULP_TOL));
        }
    }
    for x in [1.122_663_056_394_517_7, 1.839_999_999_999_999_9] {
        cases.push((
            "acosh",
            fastmaths::acosh,
            acosh_reference,
            x,
            DERIVED_ULP_TOL,
        ));
    }
    cases.push((
        "atanh",
        fastmaths::atanh,
        atanh_reference,
        -0.478_970_436_523_661_3,
        ATANH_ULP_TOL,
    ));
    for (name, f, reference, x, tol) in cases {
        assert_ulp_eq(f(x), reference(x), tol, &format_case(name, x, "regression"));
    }
    let x = -710.475_860_073_934_f64;
    assert_eq!(
        fastmaths::sinh(x).to_bits(),
        0xffef_ffff_fffe_a13b,
        "{}",
        format_case("sinh", x, "regression")
    );
}

#[test]
fn asinh_acosh_atanh_matches_reference_ulps() {
    for &x in &asinh_inputs() {
        let actual = fastmaths::asinh(x);
        let expected = asinh_reference(x);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("asinh({x})"));
    }
    for &x in &acosh_inputs() {
        let actual = fastmaths::acosh(x);
        let expected = acosh_reference(x);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("acosh({x})"));
    }
    for &x in &atanh_inputs() {
        let actual = fastmaths::atanh(x);
        let expected = atanh_reference(x);
        assert_ulp_eq(actual, expected, ATANH_ULP_TOL, &format!("atanh({x})"));
    }
}

#[test]
fn erf_erfc_special_cases() {
    assert!(fastmaths::erf(f64::NAN).is_nan());
    assert!(fastmaths::erfc(f64::NAN).is_nan());
    assert_eq!(fastmaths::erf(f64::INFINITY), 1.0);
    assert_eq!(fastmaths::erf(f64::NEG_INFINITY), -1.0);
    assert_eq!(fastmaths::erfc(f64::INFINITY), 0.0);
    assert_eq!(fastmaths::erfc(f64::NEG_INFINITY), 2.0);
}

#[cfg(feature = "mpfr")]
#[test]
fn erf_erfc_matches_reference_ulps() {
    for &x in &erf_inputs() {
        let actual = fastmaths::erf(x);
        let expected = erf_reference(x);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("erf({x})"));
    }
    for &x in &erfc_inputs() {
        let actual = fastmaths::erfc(x);
        let expected = erfc_reference(x);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("erfc({x})"));
    }
}

#[test]
fn exp10_special_cases() {
    assert!(fastmaths::exp10(f64::NAN).is_nan());
    assert_eq!(fastmaths::exp10(f64::INFINITY), f64::INFINITY);
    assert_eq!(fastmaths::exp10(f64::NEG_INFINITY), 0.0);
    assert_eq!(fastmaths::exp10(0.0).to_bits(), 1.0f64.to_bits());
    assert_eq!(fastmaths::exp10(-0.0).to_bits(), 1.0f64.to_bits());
}

#[test]
fn exp10_matches_reference_ulps() {
    for &x in &exp10_inputs() {
        let actual = fastmaths::exp10(x);
        let expected = exp10_reference(x);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("exp10({x})"));
    }
}

#[test]
fn lgamma_tgamma_special_cases() {
    assert!(fastmaths::lgamma(f64::NAN).is_nan());
    assert_eq!(fastmaths::lgamma(f64::INFINITY), f64::INFINITY);
    assert_eq!(fastmaths::lgamma(0.0), f64::INFINITY);
    assert_eq!(fastmaths::lgamma(-0.0), f64::INFINITY);
    assert_eq!(fastmaths::lgamma(-1.0), f64::INFINITY);
    assert_eq!(fastmaths::lgamma(-2.0), f64::INFINITY);

    assert!(fastmaths::tgamma(f64::NAN).is_nan());
    assert_eq!(fastmaths::tgamma(f64::INFINITY), f64::INFINITY);
    assert_eq!(fastmaths::tgamma(1.0), 1.0);
    assert_eq!(fastmaths::tgamma(2.0), 1.0);
    // sqrt(pi), correctly rounded.
    assert_eq!(fastmaths::tgamma(0.5).to_bits(), 0x3ffc_5bf8_91b4_ef6b);
    assert_eq!(fastmaths::tgamma(0.0), f64::INFINITY);
    assert_eq!(fastmaths::tgamma(-0.0), f64::NEG_INFINITY);
    assert!(fastmaths::tgamma(-1.0).is_nan());
    assert!(fastmaths::tgamma(-2.0).is_nan());
}

#[cfg(feature = "mpfr")]
#[test]
fn lgamma_tgamma_matches_reference_ulps() {
    let inputs = gamma_test_inputs();
    for &x in &inputs {
        let actual = fastmaths::lgamma(x);
        let expected = lgamma_reference(x);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("lgamma({x})"));
    }
    for &x in &inputs {
        let actual = fastmaths::tgamma(x);
        let expected = tgamma_reference(x);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("tgamma({x})"));
    }
}

#[test]
fn logb_ilogb_special_cases() {
    assert!(fastmaths::logb(f64::NAN).is_nan());
    assert_eq!(fastmaths::logb(0.0), f64::NEG_INFINITY);
    assert_eq!(fastmaths::logb(f64::INFINITY), f64::INFINITY);
    // glibc's FP_ILOGB0 / FP_ILOGBNAN are target-specific.
    #[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
    let (ilogb0, ilogbnan) = (i32::MIN, i32::MIN);
    #[cfg(not(any(target_arch = "x86_64", target_arch = "x86")))]
    let (ilogb0, ilogbnan) = (-i32::MAX, i32::MAX);
    assert_eq!(fastmaths::ilogb(0.0), ilogb0);
    assert_eq!(fastmaths::ilogb(-0.0), ilogb0);
    assert_eq!(fastmaths::ilogb(f64::INFINITY), i32::MAX);
    assert_eq!(fastmaths::ilogb(f64::NEG_INFINITY), i32::MAX);
    assert_eq!(fastmaths::ilogb(f64::NAN), ilogbnan);
}

#[test]
fn logb_ilogb_matches_reference_ulps() {
    for &x in &logb_inputs() {
        let actual = fastmaths::logb(x);
        let expected = logb_reference(x);
        assert_bits_eq(actual, expected, &format!("logb({x})"));
    }
    for &x in &ilogb_inputs() {
        let actual = fastmaths::ilogb(x);
        let expected = ilogb_reference(x);
        assert_eq!(
            actual, expected,
            "ilogb({x}) expected {expected}, got {actual}"
        );
    }
}

#[test]
fn modf_special_cases() {
    let (frac, int) = fastmaths::modf(f64::INFINITY);
    assert_eq!(int, f64::INFINITY);
    assert_eq!(frac.to_bits(), 0.0f64.to_bits());
    let (frac, int) = fastmaths::modf(f64::NEG_INFINITY);
    assert_eq!(int, f64::NEG_INFINITY);
    assert_eq!(frac.to_bits(), (-0.0f64).to_bits());
    let (frac, int) = fastmaths::modf(f64::NAN);
    assert!(frac.is_nan());
    assert!(int.is_nan());
}

#[test]
fn modf_matches_reference_ulps() {
    for &x in &modf_inputs() {
        let (frac, int) = fastmaths::modf(x);
        let (frac_e, int_e) = modf_reference(x);
        assert_bits_eq(frac, frac_e, &format!("modf frac({x})"));
        assert_bits_eq(int, int_e, &format!("modf int({x})"));
    }
}

#[test]
fn fdim_fmax_fmin_special_cases() {
    assert!(fastmaths::fdim(f64::NAN, 1.0).is_nan());
    assert_eq!(fastmaths::fmax(0.0, -0.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(fastmaths::fmin(0.0, -0.0).to_bits(), (-0.0f64).to_bits());
}

#[test]
fn fdim_fmax_fmin_matches_reference_bits() {
    for &(x, y) in &fdim_inputs() {
        let actual = fastmaths::fdim(x, y);
        let expected = fdim_reference(x, y);
        assert_bits_eq(actual, expected, &format!("fdim({x},{y})"));
    }
    let fmax_fmin = fmax_fmin_inputs();
    for &(x, y) in &fmax_fmin {
        let actual = fastmaths::fmax(x, y);
        let expected = fmax_reference(x, y);
        assert_bits_eq(actual, expected, &format!("fmax({x},{y})"));
    }
    for &(x, y) in &fmax_fmin {
        let actual = fastmaths::fmin(x, y);
        let expected = fmin_reference(x, y);
        assert_bits_eq(actual, expected, &format!("fmin({x},{y})"));
    }
}

#[test]
fn nextafter_special_cases() {
    assert!(fastmaths::nextafter(f64::NAN, 1.0).is_nan());
    assert!(fastmaths::nextafter(1.0, f64::NAN).is_nan());
    assert_eq!(fastmaths::nextafter(1.0, 1.0), 1.0);
}

#[test]
fn nextafter_matches_reference_ulps() {
    for &(x, y) in &nextafter_inputs() {
        let actual = fastmaths::nextafter(x, y);
        let expected = nextafter_reference(x, y);
        if actual.is_nan() {
            assert!(expected.is_nan(), "nextafter({x},{y}) expected NaN");
        } else {
            assert_eq!(
                actual.to_bits(),
                expected.to_bits(),
                "nextafter({x},{y}) expected {expected:?}, got {actual:?}"
            );
        }
    }
}

#[test]
fn hypot_matches_reference_ulps() {
    for &(x, y) in &hypot_inputs() {
        let actual = fastmaths::hypot(x, y);
        let expected = hypot_reference(x, y);
        assert_ulp_eq(
            actual,
            expected,
            DERIVED_ULP_TOL,
            &format!("hypot({x},{y})"),
        );
    }
}

#[test]
fn fmod_special_cases() {
    assert!(fastmaths::fmod(f64::NAN, 1.0).is_nan());
    assert!(fastmaths::fmod(1.0, f64::NAN).is_nan());
    assert!(fastmaths::fmod(f64::INFINITY, 1.0).is_nan());
    assert!(fastmaths::fmod(1.0, 0.0).is_nan());
    assert_eq!(fastmaths::fmod(0.0, 1.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(fastmaths::fmod(-0.0, 1.0).to_bits(), (-0.0f64).to_bits());
}

#[test]
fn fmod_matches_reference_ulps() {
    for &(x, y) in &fmod_inputs() {
        let actual = fastmaths::fmod(x, y);
        let expected = fmod_reference(x, y);
        assert_bits_eq(actual, expected, &format!("fmod({x},{y})"));
    }
}

#[test]
fn remainder_special_cases() {
    assert!(fastmaths::remainder(f64::NAN, 1.0).is_nan());
    assert!(fastmaths::remainder(1.0, f64::NAN).is_nan());
    assert!(fastmaths::remainder(f64::INFINITY, 1.0).is_nan());
    assert!(fastmaths::remainder(1.0, 0.0).is_nan());
    assert_eq!(fastmaths::remainder(0.0, 1.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(
        fastmaths::remainder(-0.0, 1.0).to_bits(),
        (-0.0f64).to_bits()
    );
    assert_eq!(fastmaths::remainder(1.0, f64::INFINITY), 1.0);
    // x for any finite x and infinite y, the largest values included.
    for xb in [0x7fef_ffff_ffff_ffffu64, 0xffe8_0000_0000_0000] {
        for y in [f64::INFINITY, f64::NEG_INFINITY] {
            let got = fastmaths::remainder(f64::from_bits(xb), y);
            assert_eq!(got.to_bits(), xb, "remainder({xb:#x}, {y})");
        }
    }
}

#[test]
fn remainder_matches_reference_ulps() {
    for &(x, y) in &remainder_inputs() {
        let actual = fastmaths::remainder(x, y);
        let expected = remainder_reference(x, y);
        assert_bits_eq(actual, expected, &format!("remainder({x},{y})"));
    }
}

#[test]
fn pow_matches_reference_ulps() {
    for &(x, y) in &pow_inputs() {
        let actual = fastmaths::pow(x, y);
        let expected = pow_reference(x, y);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("pow({x},{y})"));
    }
}

#[test]
fn pow_regression_negative_tiny_base_negative_odd_int_exp_overflow() {
    let x = -5.048_709_793_414_476e-29_f64;
    let y = -11.0_f64;
    let actual = fastmaths::pow(x, y);
    let expected = pow_reference(x, y);
    assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("pow({x},{y})"));
}

#[test]
fn sqrt_matches_reference_ulps() {
    for &x in &sqrt_inputs() {
        let actual = fastmaths::sqrt(x);
        let expected = sqrt_reference(x);
        assert_bits_eq(actual, expected, &format!("sqrt({x})"));
    }
}

#[test]
fn cbrt_matches_reference_ulps() {
    for &x in &cbrt_inputs() {
        let actual = fastmaths::cbrt(x);
        let expected = cbrt_reference(x);
        assert_cbrt(actual, expected, &format!("cbrt({x})"));
    }
}

#[test]
fn sin_cos_special_cases() {
    let nan = f64::NAN;
    let pos_inf = f64::INFINITY;
    let neg_inf = f64::NEG_INFINITY;

    assert!(fastmaths::sin(nan).is_nan());
    assert!(fastmaths::cos(nan).is_nan());
    assert!(fastmaths::sin(pos_inf).is_nan());
    assert!(fastmaths::cos(pos_inf).is_nan());
    assert!(fastmaths::sin(neg_inf).is_nan());
    assert!(fastmaths::cos(neg_inf).is_nan());

    let neg_zero = -0.0f64;
    assert_eq!(fastmaths::sin(neg_zero).to_bits(), neg_zero.to_bits());
    assert_eq!(fastmaths::cos(neg_zero).to_bits(), 1.0f64.to_bits());
}

#[test]
fn sin_cos_known_angles() {
    let inputs = [
        0.0,
        FRAC_PI_6,
        FRAC_PI_4,
        PI / 3.0,
        FRAC_PI_2,
        PI,
        2.0 * PI,
        TAU,
        -FRAC_PI_2,
        -PI,
    ];

    for &x in &inputs {
        let sin_expected = sin_reference(x);
        let cos_expected = cos_reference(x);
        let sin_actual = fastmaths::sin(x);
        let cos_actual = fastmaths::cos(x);
        assert_ulp_eq(sin_actual, sin_expected, MAX_ULP_TOL, &format!("sin({x})"));
        assert_ulp_eq(cos_actual, cos_expected, MAX_ULP_TOL, &format!("cos({x})"));
    }
}

#[test]
fn sin_cos_matches_reference_ulps() {
    let inputs = trig_inputs();

    for &x in &inputs {
        let sin_expected = sin_reference(x);
        let cos_expected = cos_reference(x);
        let sin_actual = fastmaths::sin(x);
        let cos_actual = fastmaths::cos(x);
        assert_ulp_eq(sin_actual, sin_expected, MAX_ULP_TOL, &format!("sin({x})"));
        assert_ulp_eq(cos_actual, cos_expected, MAX_ULP_TOL, &format!("cos({x})"));
    }
}

#[test]
fn sincos_matches_reference_ulps() {
    let inputs = trig_inputs();

    for &x in &inputs {
        let (sin_actual, cos_actual) = fastmaths::sincos(x);
        let sin_expected = sin_reference(x);
        let cos_expected = cos_reference(x);
        assert_ulp_eq(
            sin_actual,
            sin_expected,
            MAX_ULP_TOL,
            &format!("sincos sin({x})"),
        );
        assert_ulp_eq(
            cos_actual,
            cos_expected,
            MAX_ULP_TOL,
            &format!("sincos cos({x})"),
        );
    }
}

// ---- exact references, classification, sincos ----

/// The bit-level references (used without the mpfr feature) agree with
/// MPFR's (frexp, ldexp/scalbn/scalbln, logb, ilogb, modf, remquo).
#[cfg(feature = "mpfr")]
#[test]
fn exact_bit_references_match_mpfr() {
    let mut state = 0x6269_7472_6566_7321u64;
    let mut xs = vec![
        0.0,
        -0.0,
        f64::MAX,
        -f64::MAX,
        f64::from_bits(1),
        f64::MIN_POSITIVE,
    ];
    for _ in 0..4000 {
        let r = rand_u64(&mut state);
        // Any finite value, either sign.
        xs.push(f64::from_bits(
            r & !(0x7ffu64 << 52) | ((r >> 7) % 0x7ff) << 52,
        ));
    }
    for &x in &xs {
        let (m, e) = frexp_bits(x);
        let (mm, me) = mpfr_frexp_f64(x);
        assert_bits_eq(m, mm, &format!("frexp_bits({x:e})"));
        if x != 0.0 {
            assert_eq!(e, me, "frexp_bits({x:e}) exponent");
        }
        assert_bits_eq(logb_bits(x), mpfr_logb_f64(x), &format!("logb_bits({x:e})"));
        assert_eq!(ilogb_bits(x), mpfr_ilogb_i32(x), "ilogb_bits({x:e})");
        let (f, i) = modf_bits(x);
        let (mf, mi) = mpfr_modf_f64(x);
        assert_bits_eq(f, mf, &format!("modf_bits({x:e}) frac"));
        assert_bits_eq(i, mi, &format!("modf_bits({x:e}) int"));
        let n = (rand_u64(&mut state) % 4400) as i64 - 2200;
        assert_bits_eq(
            ldexp_bits(x, n),
            mpfr_scalbln_f64(x, n),
            &format!("ldexp_bits({x:e}, {n})"),
        );
        let y = xs[(rand_u64(&mut state) % xs.len() as u64) as usize];
        for (x, y) in [(x, y), (x, y * 1e-5), (x, 3.0), (x * 1e-300, y)] {
            let (r, q) = remquo_bits(x, y);
            let (mr, mq) = remquo_reference(x, y);
            assert_bits_eq(r, mr, &format!("remquo_bits({x:e}, {y:e})"));
            assert_eq!(q, mq, "remquo_bits({x:e}, {y:e}) quotient");
        }
    }
}

/// fpclassify, isfinite, isinf, isnan and signbit against a direct
/// reading of the bits: special values, every exponent and random
/// patterns (NaN payloads, subnormals).
#[test]
fn classification_matches_bits() {
    assert_eq!(
        [
            fastmaths::FP_NAN,
            fastmaths::FP_INFINITE,
            fastmaths::FP_ZERO,
            fastmaths::FP_SUBNORMAL,
            fastmaths::FP_NORMAL
        ],
        [0, 1, 2, 3, 4],
        "glibc's FP_* values"
    );
    let mut bits = vec![
        0u64,
        1,
        0x000f_ffff_ffff_ffff,
        0x0010_0000_0000_0000,
        0x3ff0_0000_0000_0000,
        0x7fef_ffff_ffff_ffff,
        0x7ff0_0000_0000_0000,
        0x7ff0_0000_0000_0001,
        0x7ff4_0000_0000_0000,
        0x7ff8_0000_0000_0000,
        0x7fff_ffff_ffff_ffff,
    ];
    for e in 0..=0x7ffu64 {
        bits.push(e << 52);
        bits.push(e << 52 | 0x0008_0000_0000_0001);
    }
    let mut state = 0x636c_6173_7369_6679u64;
    for _ in 0..20000 {
        bits.push(rand_u64(&mut state));
    }
    for b in bits {
        for b in [b & !(1u64 << 63), b | (1u64 << 63)] {
            let x = f64::from_bits(b);
            let (exp, mant) = ((b >> 52) & 0x7ff, b & 0x000f_ffff_ffff_ffff);
            let class = match (exp, mant) {
                (0x7ff, 0) => fastmaths::FP_INFINITE,
                (0x7ff, _) => fastmaths::FP_NAN,
                (0, 0) => fastmaths::FP_ZERO,
                (0, _) => fastmaths::FP_SUBNORMAL,
                _ => fastmaths::FP_NORMAL,
            };
            assert_eq!(fastmaths::fpclassify(x), class, "fpclassify({b:#018x})");
            assert_eq!(fastmaths::isfinite(x), exp != 0x7ff, "isfinite({b:#018x})");
            assert_eq!(
                fastmaths::isinf(x),
                exp == 0x7ff && mant == 0,
                "isinf({b:#018x})"
            );
            assert_eq!(
                fastmaths::isnan(x),
                exp == 0x7ff && mant != 0,
                "isnan({b:#018x})"
            );
            assert_eq!(fastmaths::signbit(x), b >> 63 == 1, "signbit({b:#018x})");
        }
    }
}

/// sincos(x) returns exactly (sin(x), cos(x)): every exponent, tiny |x|
/// (densely in [2^-28, 2^-25], where cos(x) is just below 1), around
/// multiples of pi/2, huge |x|, and the special values.
#[test]
fn sincos_matches_sin_and_cos_bitwise() {
    let mut xs = vec![
        0.0,
        -0.0,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NAN,
        f64::MAX,
        f64::from_bits(1),
        f64::from_bits(0x3e4f_ffff_ffff_ffff),
        f64::from_bits(0x3e48_0000_0000_0000),
    ];
    let mut state = 0x7369_6e63_6f73_0001u64;
    for _ in 0..20000 {
        let r = rand_u64(&mut state);
        xs.push(f64::from_bits(
            r & !(0x7ffu64 << 52) | ((r >> 7) % 0x7ff) << 52,
        ));
    }
    for _ in 0..20000 {
        // Log-uniform in [2^-28, 2^-25].
        let u = rand_f64_unit(&mut state);
        xs.push(pow2(-28) * 8f64.powf(u));
    }
    for k in 1..2000 {
        let base = f64::from(k) * FRAC_PI_2;
        xs.extend([base, base.next_up(), base.next_down()]);
    }
    let mut bad = Vec::new();
    for &x in &xs {
        for x in [x, -x] {
            let (s, c) = fastmaths::sincos(x);
            let (ws, wc) = (fastmaths::sin(x), fastmaths::cos(x));
            let same = |a: f64, b: f64| a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan());
            if !same(s, ws) || !same(c, wc) {
                bad.push(format!(
                    "sincos({:#018x}) = ({:#018x}, {:#018x}), sin/cos ({:#018x}, {:#018x})",
                    x.to_bits(),
                    s.to_bits(),
                    c.to_bits(),
                    ws.to_bits(),
                    wc.to_bits()
                ));
            }
        }
    }
    bad.truncate(20);
    assert!(bad.is_empty(), "sincos != (sin, cos):\n{}", bad.join("\n"));
}

// ---- regressions: special values and exactness ----

/// pow(-1, y) is 1 for every even integer y, and all |y| >= 2^53 are
/// even.
#[test]
fn pow_minus_one_huge_even_exponent() {
    for y in [1e19, -1e19, 1e300, -1e300, pow2(53), f64::MAX, -f64::MAX] {
        assert_eq!(
            fastmaths::pow(-1.0, y).to_bits(),
            1f64.to_bits(),
            "pow(-1, {y:e})"
        );
    }
}

/// lrint and llrint out of range give glibc's value (x86's "integer
/// indefinite" i64::MIN; Arm saturates): 2^63 is out of range, -2^63 in.
#[test]
fn lrint_at_the_i64_range_edges() {
    let two63 = pow2(63);
    #[cfg(not(any(target_arch = "aarch64", target_arch = "arm")))]
    let above = i64::MIN;
    #[cfg(any(target_arch = "aarch64", target_arch = "arm"))]
    let above = i64::MAX;
    assert_eq!(clamp_f64_to_i64(two63), above);
    type ToInt = (&'static str, fn(f64) -> i64);
    let fns: [ToInt; 4] = [
        ("lrint", fastmaths::lrint),
        ("llrint", fastmaths::llrint),
        ("lround", fastmaths::lround),
        ("llround", fastmaths::llround),
    ];
    for (name, f) in fns {
        assert_eq!(f(two63), above, "{name}(2^63)");
        assert_eq!(f(-two63), i64::MIN, "{name}(-2^63)");
        assert_eq!(f(two63.next_down()), i64::MAX - 1023, "{name}(2^63 - 1024)");
        assert_eq!(
            f(-two63.next_down()),
            -(i64::MAX - 1023),
            "{name}(-2^63 + 1024)"
        );
    }
}

/// tgamma just below its overflow threshold: within 0.51 ULP of MPFR
/// (round-to-nearest) and no INVALID (x86_64).
#[cfg(feature = "mpfr")]
#[test]
fn tgamma_near_overflow() {
    let (lo, hi) = (0x4065_73fa_e460_08f0u64, 0x4065_73fa_e561_f647u64);
    let mut xs = vec![lo, hi, 0x4065_73fa_e55e_594f];
    let mut state = 0x7467_616d_6d61_0001u64;
    for _ in 0..2000 {
        xs.push(lo + rand_u64(&mut state) % (hi - lo + 1));
    }
    for xb in xs {
        let x = f64::from_bits(xb);
        let want = mpfr_tgamma(x);
        #[cfg(target_arch = "x86_64")]
        let (got, flags) =
            crate::math::test_fenv::with_ieee_flags(|| fastmaths::tgamma(core::hint::black_box(x)));
        #[cfg(not(target_arch = "x86_64"))]
        let (got, flags) = (fastmaths::tgamma(x), 0);
        let err = want.error(got);
        assert!(err <= 0.51, "tgamma({xb:#x}) = {got:e}: error {err:.4} ULP");
        assert_eq!(flags & 1, 0, "tgamma({xb:#x}) raised INVALID");
    }
}

/// hypot(±inf, NaN): +inf for a quiet NaN (C's rule), NaN for a
/// signaling NaN (raising INVALID on x86_64), in either position.
#[test]
fn hypot_infinity_and_nan() {
    use core::hint::black_box;
    let qnan = f64::from_bits(0x7ff8_0000_0000_0001);
    let snan = f64::from_bits(0x7ff0_0000_0000_0001);
    for inf in [f64::INFINITY, f64::NEG_INFINITY] {
        for (x, y) in [(inf, qnan), (qnan, inf)] {
            assert_eq!(
                fastmaths::hypot(black_box(x), y),
                f64::INFINITY,
                "hypot({x}, qNaN)"
            );
        }
        for (x, y) in [(inf, snan), (snan, inf)] {
            #[cfg(target_arch = "x86_64")]
            let (got, flags) =
                crate::math::test_fenv::with_ieee_flags(|| fastmaths::hypot(black_box(x), y));
            #[cfg(not(target_arch = "x86_64"))]
            let (got, flags) = (fastmaths::hypot(black_box(x), y), 1);
            assert!(got.is_nan(), "hypot({x:e}, {y:e}) = {got}");
            assert_eq!(flags & 1, 1, "hypot({x:e}, {y:e}) did not raise INVALID");
        }
    }
}

/// fma(0, inf, qNaN) and fma(inf, 0, qNaN) give the quiet NaN without
/// INVALID, as hardware FMA does (the soft-fma path included).
#[cfg(target_arch = "x86_64")]
#[test]
fn fma_zero_times_inf_plus_quiet_nan_raises_no_invalid() {
    use core::hint::black_box;
    let qnan = f64::from_bits(0x7ff8_0000_0000_0001);
    for (x, y) in [
        (0.0, f64::INFINITY),
        (f64::INFINITY, 0.0),
        (-0.0, f64::NEG_INFINITY),
    ] {
        let (got, flags) = crate::math::test_fenv::with_ieee_flags(|| {
            fastmaths::fma(black_box(x), black_box(y), black_box(qnan))
        });
        assert!(got.is_nan(), "fma({x}, {y}, qNaN) = {got}");
        assert_eq!(flags & 1, 0, "fma({x}, {y}, qNaN) raised INVALID");
    }
}

#[test]
fn ilogb_constants_are_public_and_match_results() {
    assert_eq!(fastmaths::ilogb(0.0), fastmaths::FP_ILOGB0);
    assert_eq!(fastmaths::ilogb(-0.0), fastmaths::FP_ILOGB0);
    assert_eq!(fastmaths::ilogb(f64::NAN), fastmaths::FP_ILOGBNAN);
}
