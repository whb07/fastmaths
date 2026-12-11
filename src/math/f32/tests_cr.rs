//! Correct-rounding, flag, and regression tests for `fastmaths::f32`.

use super::*;
use crate::math::f32::sqrt_fma;

/// Inputs sampled over all 2^32 bit patterns plus every hard case.
fn sample_bits(stride: u32) -> impl Iterator<Item = u32> {
    (0..=u32::MAX / stride).map(move |i| i.wrapping_mul(stride) ^ (i >> 3))
}

#[test]
fn sqrt_portable_matches_correct_rounding_sampled() {
    // Odd and even exponents, subnormals, and powers of two.
    for x in [
        2.0f32,
        3.0,
        0.5,
        8.0,
        9.0,
        1e-40,
        f32::from_bits(1),
        f32::MAX,
        1.0,
        4.0,
    ] {
        let want = sqrt(x);
        assert_eq!(
            sqrt_fma::sqrt_portable(x).to_bits(),
            want.to_bits(),
            "sqrt_portable({x:e})"
        );
    }
    for bits in sample_bits(4099) {
        let x = f32::from_bits(bits);
        let got = sqrt_fma::sqrt_portable(x);
        let want = sqrt(x);
        assert!(
            got.to_bits() == want.to_bits() || (got.is_nan() && want.is_nan()),
            "sqrt_portable({x:e} / {bits:#010x}) = {got:e}, want {want:e}"
        );
    }
}

/// Every input of the software square root (forced, whatever the target)
/// against the hardware one; run with `--ignored`.
#[test]
#[ignore]
fn sqrt_portable_exhaustive() {
    let threads = 16u32;
    std::thread::scope(|s| {
        for t in 0..threads {
            s.spawn(move || {
                let mut bits = t;
                loop {
                    let x = f32::from_bits(bits);
                    let got = sqrt_fma::sqrt_portable(x);
                    let want = sqrt(x);
                    assert!(
                        got.to_bits() == want.to_bits() || (got.is_nan() && want.is_nan()),
                        "sqrt_portable({x:e} / {bits:#010x})"
                    );
                    match bits.checked_add(threads) {
                        Some(b) => bits = b,
                        None => break,
                    }
                }
            });
        }
    });
}

#[test]
fn bessel_signed_zero_at_infinity_matches_glibc() {
    assert_eq!(j1(f32::NEG_INFINITY).to_bits(), (-0.0f32).to_bits());
    assert_eq!(j1(f32::INFINITY).to_bits(), 0.0f32.to_bits());
    assert_eq!(jn(1, f32::NEG_INFINITY).to_bits(), (-0.0f32).to_bits());
    assert_eq!(jn(-1, f32::INFINITY).to_bits(), (-0.0f32).to_bits());
    assert_eq!(jn(3, f32::NEG_INFINITY).to_bits(), (-0.0f32).to_bits());
    assert_eq!(jn(-3, f32::INFINITY).to_bits(), (-0.0f32).to_bits());
    assert_eq!(jn(2, f32::NEG_INFINITY).to_bits(), 0.0f32.to_bits());
    assert_eq!(jn(3, f32::INFINITY).to_bits(), 0.0f32.to_bits());
    assert_eq!(j0(f32::NEG_INFINITY).to_bits(), 0.0f32.to_bits());
    // The f64 functions agree.
    assert_eq!(
        crate::math::j1(f64::NEG_INFINITY).to_bits(),
        (-0.0f64).to_bits()
    );
}

#[test]
fn tanh_and_erf_tails_stay_inside_unit_interval() {
    for x in [10.5f32, 20.0, 1e30, f32::MAX] {
        assert_eq!(tanh(x), 1.0);
        assert_eq!(tanh(-x), -1.0);
    }
    for x in [4.0f32, 5.0, 1e30] {
        assert_eq!(erf(x), 1.0);
        assert_eq!(erf(-x), -1.0);
    }
    assert_eq!(erfc(1e-30), 1.0);
    assert_eq!(erfc(-4.5), 2.0);
}

#[cfg(all(
    feature = "mpfr",
    any(target_os = "linux", target_os = "macos"),
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
mod modes {
    use super::*;
    use crate::math::f32::utils;
    use crate::math::test_fenv::{
        DIVBYZERO, INEXACT, INVALID, OVERFLOW, UNDERFLOW, with_ieee_flags,
    };
    use crate::test_rounding::{
        FE_DOWNWARD, FE_TONEAREST, FE_TOWARDZERO, FE_UPWARD, with_rounding_mode,
    };
    use core::cmp::Ordering;
    use core::hint::black_box;
    use rug::Float;
    use rug::float::Round;
    use std::{vec, vec::Vec};

    const MODES: [(i32, Round); 4] = [
        (FE_TONEAREST, Round::Nearest),
        (FE_DOWNWARD, Round::Down),
        (FE_UPWARD, Round::Up),
        (FE_TOWARDZERO, Round::Zero),
    ];

    type Op = fn(&mut Float, Round) -> Ordering;
    type F1 = fn(f32) -> f32;
    type Case = (&'static str, F1, Op);

    /// Exact value (nudged when inexact so any later rounding is correct)
    /// and whether it is exact.
    fn exact1(x: f32, op: Op) -> (Float, bool) {
        let mut v = Float::with_val(320, x);
        let dir = op(&mut v, Round::Nearest);
        nudge(v, dir)
    }

    fn nudge(mut v: Float, dir: Ordering) -> (Float, bool) {
        if dir != Ordering::Equal {
            v.set_prec(v.prec() + 2);
            if dir == Ordering::Less {
                v.next_up();
            } else {
                v.next_down();
            }
        }
        (v, dir == Ordering::Equal)
    }

    /// Error in ULPs, or 0 when `got` is the correct rounding of `v` in the
    /// active mode `round` (e.g. a directed overflow or underflow).
    fn ulp_err_mode(got: f32, v: &Float, round: Round) -> f64 {
        let want = v.to_f32_round(round);
        if got.to_bits() == want.to_bits() {
            return 0.0;
        }
        ulp_err(got, v)
    }

    fn ulp_err(got: f32, v: &Float) -> f64 {
        if got.is_nan() || v.is_nan() {
            return if got.is_nan() && v.is_nan() {
                0.0
            } else {
                f64::INFINITY
            };
        }
        let nearest = v.to_f32_round(Round::Nearest);
        if got.is_infinite() || nearest.is_infinite() {
            return if got == nearest { 0.0 } else { f64::INFINITY };
        }
        let e = (v.get_exp().unwrap_or(-125) - 1).max(-126) - 23;
        let d = Float::with_val(400, v - got);
        (d.abs() >> e).to_f64()
    }

    /// Bit-exact correct rounding and INEXACT parity of a unary function in
    /// all four modes.
    fn check_cr(name: &str, f: fn(f32) -> f32, op: Op, x: f32) {
        if name == "j1" && x == f32::NEG_INFINITY {
            return; // glibc's -0 (MPFR gives +0); see bessel_signed_zero_at_infinity_matches_glibc
        }
        let (v, is_exact) = exact1(x, op);
        for (mode, round) in MODES {
            let (got, flags) = with_rounding_mode(mode, || with_ieee_flags(|| f(black_box(x))));
            let want = v.to_f32_round(round);
            assert!(
                got.to_bits() == want.to_bits() || (got.is_nan() && want.is_nan()),
                "{name}({x:e} / {:#010x}) mode {mode:#x}: got {got:e} [{:#010x}], want {want:e} [{:#010x}]",
                x.to_bits(),
                got.to_bits(),
                want.to_bits()
            );
            let overflows = v.to_f32_round(Round::Nearest).is_infinite();
            // sin, cos, tan of |x| < 2^-12 in round-to-nearest return x (or 1)
            // without INEXACT, like glibc and the f64 routines.
            let glibc_tiny = matches!(name, "sin" | "cos" | "tan" | "sincos.0" | "sincos.1")
                && (x.to_bits() & 0x7fff_ffff) < 0x3980_0000
                && mode == FE_TONEAREST;
            if want.is_finite() && !overflows && !glibc_tiny {
                let representable = is_exact && v == want;
                assert_eq!(
                    flags & INEXACT != 0,
                    !representable,
                    "{name}({x:e}) mode {mode:#x}: flags {flags:#x}"
                );
                assert_eq!(
                    flags & (INVALID | DIVBYZERO),
                    0,
                    "{name}({x:e}) flags {flags:#x}"
                );
            }
        }
    }

    fn lgamma0(x: f32) -> f32 {
        lgamma_r(x).0
    }
    fn sincos_s(x: f32) -> f32 {
        sincos(x).0
    }
    fn sincos_c(x: f32) -> f32 {
        sincos(x).1
    }

    fn unary_cases() -> Vec<Case> {
        vec![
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
            ("sincos.0", sincos_s, Float::sin_round),
            ("sincos.1", sincos_c, Float::cos_round),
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
            ("erf", erf, Float::erf_round),
            ("erfc", erfc, Float::erfc_round),
            ("tgamma", tgamma, Float::gamma_round),
            ("lgamma", lgamma0, |f, r| f.ln_abs_gamma_round(r).1),
            ("j0", j0, Float::j0_round),
            ("j1", j1, Float::j1_round),
            ("y0", y0, Float::y0_round),
            ("y1", y1, Float::y1_round),
            ("cbrt", cbrt, Float::cbrt_round),
            ("sqrt", sqrt, Float::sqrt_round),
        ]
    }

    /// Inputs: special and boundary values, tiny/huge magnitudes, the
    /// cutoffs of every special-case path, and a pseudo-random sweep.
    fn unary_inputs() -> Vec<f32> {
        let mut xs: Vec<f32> = vec![
            0.0,
            f32::from_bits(1),
            f32::from_bits(3),
            f32::from_bits(0x007f_ffff),
            f32::MIN_POSITIVE,
            f32::from_bits(0x0080_0001),
            1e-30,
            1.45e-8,
            1e-8,
            2.98e-8,
            f32::from_bits(0x3200_0000),
            f32::from_bits(0x3280_0000),
            f32::from_bits(0x3300_0000),
            f32::from_bits(0x3900_0000),
            f32::from_bits(0x397f_ffff),
            f32::from_bits(0x3980_0000),
            0.1,
            0.5,
            0.75,
            1.0,
            1.5,
            2.0,
            2.4048257,
            3.0,
            3.9999998,
            4.0,
            10.0,
            10.000001,
            11.0,
            17.5,
            18.0,
            20.0,
            36.0,
            42.5,
            88.0,
            88.72283,
            88.72284,
            89.0,
            90.0,
            100.0,
            103.9,
            104.0,
            126.0,
            127.99999,
            128.0,
            149.5,
            150.0,
            1e6,
            1048575.9,
            1048576.0,
            1e10,
            1e30,
            f32::MAX,
            f32::INFINITY,
            f32::NAN,
        ];
        xs.extend((1..=10).map(|k| 10f32.powi(k)));
        let mut s = 0x2545_f491_4f6c_dd1du64;
        for i in 0..4000 {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            let v = match i % 4 {
                0 => f32::from_bits(s as u32 & 0x7fff_ffff),
                1 => (s >> 40) as f32 / (1u64 << 24) as f32 * 12.0,
                2 => (s >> 40) as f32 / (1u64 << 24) as f32 * 200.0,
                _ => (s >> 40) as f32 / (1u64 << 24) as f32,
            };
            xs.push(v);
        }
        let all: Vec<f32> = xs.iter().flat_map(|&x| [x, -x]).collect();
        all
    }

    /// Every unary function, all four modes: bit-exact correct rounding and
    /// INEXACT parity on special, cutoff, and random inputs.
    #[test]
    fn f32_unary_correctly_rounded_all_modes() {
        let xs = unary_inputs();
        for (name, f, op) in unary_cases() {
            for &x in &xs {
                check_cr(name, f, op, x);
            }
        }
    }

    /// Every tabulated hard case (inputs within 4 binary64 ulps of an `f32`
    /// rounding boundary), in all four modes and for both signs.
    #[test]
    fn f32_hard_cases_correctly_rounded_all_modes() {
        use crate::math::f32::hard_cases as hc;
        let tables: [(&str, F1, Op, &utils::HardCases); 28] = [
            ("exp", exp, Float::exp_round, &hc::EXP),
            ("exp2", exp2, Float::exp2_round, &hc::EXP2),
            ("exp10", exp10, Float::exp10_round, &hc::EXP10),
            ("expm1", expm1, Float::exp_m1_round, &hc::EXPM1),
            ("ln", ln, Float::ln_round, &hc::LN),
            ("log2", log2, Float::log2_round, &hc::LOG2),
            ("log10", log10, Float::log10_round, &hc::LOG10),
            ("log1p", log1p, Float::ln_1p_round, &hc::LOG1P),
            ("sin", sin, Float::sin_round, &hc::SIN),
            ("cos", cos, Float::cos_round, &hc::COS),
            ("tan", tan, Float::tan_round, &hc::TAN),
            ("asin", asin, Float::asin_round, &hc::ASIN),
            ("acos", acos, Float::acos_round, &hc::ACOS),
            ("atan", atan, Float::atan_round, &hc::ATAN),
            ("sinh", sinh, Float::sinh_round, &hc::SINH),
            ("cosh", cosh, Float::cosh_round, &hc::COSH),
            ("tanh", tanh, Float::tanh_round, &hc::TANH),
            ("asinh", asinh, Float::asinh_round, &hc::ASINH),
            ("acosh", acosh, Float::acosh_round, &hc::ACOSH),
            ("atanh", atanh, Float::atanh_round, &hc::ATANH),
            ("erf", erf, Float::erf_round, &hc::ERF),
            ("erfc", erfc, Float::erfc_round, &hc::ERFC),
            ("tgamma", tgamma, Float::gamma_round, &hc::TGAMMA),
            (
                "lgamma",
                lgamma0,
                |f, r| f.ln_abs_gamma_round(r).1,
                &hc::LGAMMA,
            ),
            ("j0", j0, Float::j0_round, &hc::J0),
            ("j1", j1, Float::j1_round, &hc::J1),
            ("y0", y0, Float::y0_round, &hc::Y0),
            ("y1", y1, Float::y1_round, &hc::Y1),
        ];
        for (name, f, op, table) in tables {
            for &key in table.keys {
                let x = f32::from_bits(key);
                check_cr(name, f, op, x);
                if !matches!(table.symmetry, utils::Symmetry::None) {
                    check_cr(name, f, op, -x);
                }
            }
        }
        // sincos shares the sin and cos tables.
        for &key in hc::SIN.keys.iter().chain(hc::COS.keys) {
            let x = f32::from_bits(key);
            check_cr("sincos.0", sincos_s, Float::sin_round, x);
            check_cr("sincos.1", sincos_c, Float::cos_round, -x);
        }
    }

    /// Regressions for defects found in review.
    #[test]
    fn f32_review_regressions() {
        // tanh(|x| > 10) and erfc(|x| < 2^-26) nudged outward in directed modes.
        for x in [20.0f32, -20.0, 11.0, -11.0, 1e30, -1e30] {
            check_cr("tanh", tanh, Float::tanh_round, x);
        }
        for x in [1e-8f32, -1e-8, 1e-30, -1e-30, -4.0, -4.5, -20.0] {
            check_cr("erfc", erfc, Float::erfc_round, x);
        }
        for x in [4.0f32, 4.5, 6.0, 1e30] {
            check_cr("erf", erf, Float::erf_round, x);
            check_cr("erf", erf, Float::erf_round, -x);
        }
        // j1 on odd subnormals: x/2 was rounded before the tiny correction.
        for bits in (1u32..200).chain([0x007f_ffff, 0x0080_0001, 0x0100_0001]) {
            check_cr("j1", j1, Float::j1_round, f32::from_bits(bits));
            check_cr("j1", j1, Float::j1_round, -f32::from_bits(bits));
        }
        // exp10 tiny cutoff was 2^-26 (too large for negative x).
        for x in [-1.45e-8f32, -1.4e-8, -1.3e-8, 1.45e-8, -1.49e-8] {
            check_cr("exp10", exp10, Float::exp10_round, x);
        }
        // Former round-to-nearest double roundings.
        for (name, f, op, bits) in [
            (
                "exp2",
                exp2 as fn(f32) -> f32,
                Float::exp2_round as Op,
                0x3b42_9d37u32,
            ),
            ("ln", ln, Float::ln_round, 0x4117_8feb),
            ("log1p", log1p, Float::ln_1p_round, 0x3efd_81ad),
            ("sin", sin, Float::sin_round, 0x4619_9998),
            ("cos", cos, Float::cos_round, 0x5f18_b878),
            ("acos", acos, Float::acos_round, 0x3982_6222),
            ("atan", atan, Float::atan_round, 0x3d8d_6b23),
            ("sinh", sinh, Float::sinh_round, 0x3a12_85ff),
            ("asinh", asinh, Float::asinh_round, 0x4bdd_65a5),
            ("acosh", acosh, Float::acosh_round, 0x6558_90d3),
            ("j0", j0, Float::j0_round, 0x4b91_040f),
        ] {
            check_cr(name, f, op, f32::from_bits(bits));
        }
    }

    /// Software `fma` (forced) against the hardware instruction in all modes,
    /// including NaN/infinite operands (no spurious flags).
    #[test]
    fn fma_soft_matches_hardware_all_modes() {
        let nan = f32::NAN;
        let snan = f32::from_bits(0x7fa0_0000);
        let inf = f32::INFINITY;
        let mut cases = vec![
            (1.1f32, 1.1f32, nan),
            (1e30, 1e30, nan),
            (1e-30, 1e-30, nan),
            (1e30, 1e30, inf),
            (1e30, 1e30, -inf),
            (1.1, 1.1, snan),
            (inf, 0.0, nan),
            (inf, 2.0, -inf),
            (inf, 1e-30, 1.0),
            (nan, 1e30, 1e30),
            (snan, 1.0, nan),
            (0.0, 0.0, -0.0),
            (-0.0, 0.0, 0.0),
            (1.0, 1.0, -1.0),
            (f32::MAX, 2.0, -f32::MAX),
            (f32::MIN_POSITIVE, 0.5, 0.0),
            (f32::from_bits(1), 0.5, 0.0),
        ];
        let mut s = 0x1234_5678_9abc_def1u64;
        for i in 0..200_000 {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            let mk = |bits: u32, e: u32| f32::from_bits((bits & 0x807f_ffff) | (e << 23));
            let ea = 60 + (s as u32 % 140);
            let eb = 60 + ((s >> 8) as u32 % 140);
            let ec = ((ea + eb) as i32 - 127 + ((s >> 16) as i32 % 60) - 30).clamp(0, 254) as u32;
            let a = mk((s >> 32) as u32, ea);
            let b = mk((s >> 7) as u32, eb);
            let c = if i % 3 == 0 {
                -((a as f64 * b as f64) as f32)
            } else {
                mk((s >> 24) as u32, ec)
            };
            cases.push((a, b, c));
        }
        for (a, b, c) in cases {
            for (mode, _) in MODES {
                let (want, wf) = with_rounding_mode(mode, || {
                    with_ieee_flags(|| fma(black_box(a), black_box(b), black_box(c)))
                });
                let (got, gf) = with_rounding_mode(mode, || {
                    with_ieee_flags(|| {
                        sqrt_fma::fma_soft_f32(black_box(a), black_box(b), black_box(c))
                    })
                });
                assert!(
                    got.to_bits() == want.to_bits() || (got.is_nan() && want.is_nan()),
                    "fma_soft({a:e}, {b:e}, {c:e}) mode {mode:#x}: {got:e} vs {want:e}"
                );
                // IEEE 754-2008 7.2 leaves INVALID for inf * 0 + qNaN to the
                // implementation (aarch64 raises it, x86 FMA may not).
                let inf_times_zero = (a.is_infinite() && b == 0.0) || (a == 0.0 && b.is_infinite());
                if inf_times_zero && c.is_nan() {
                    assert_eq!(
                        gf & !INVALID,
                        wf & !INVALID,
                        "fma_soft({a:e}, {b:e}, {c:e}) flags"
                    );
                    continue;
                }
                assert_eq!(gf, wf, "fma_soft({a:e}, {b:e}, {c:e}) mode {mode:#x} flags");
            }
        }
    }

    /// The software square root (forced) in every mode, with flags.
    #[test]
    fn sqrt_portable_matches_hardware_all_modes() {
        for bits in super::sample_bits(65_537) {
            let x = f32::from_bits(bits);
            for (mode, _) in MODES {
                let (want, wf) =
                    with_rounding_mode(mode, || with_ieee_flags(|| sqrt(black_box(x))));
                let (got, gf) = with_rounding_mode(mode, || {
                    with_ieee_flags(|| sqrt_fma::sqrt_portable(black_box(x)))
                });
                assert!(
                    got.to_bits() == want.to_bits() || (got.is_nan() && want.is_nan()),
                    "sqrt_portable({x:e}) mode {mode:#x}"
                );
                assert_eq!(gf, wf, "sqrt_portable({x:e}) mode {mode:#x} flags");
            }
        }
    }

    /// Binary functions below 1 ULP in all modes (`hypot` bit-exact).
    #[test]
    fn f32_binary_all_modes() {
        let mut s = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        for i in 0..20_000 {
            let r = next();
            let x = match i % 3 {
                0 => f32::from_bits(r as u32 & 0x7fff_ffff),
                1 => (r >> 40) as f32 / (1u64 << 24) as f32 * 20.0,
                _ => (r >> 40) as f32 / (1u64 << 24) as f32 * 2.0,
            };
            let y = match i % 5 {
                0 => f32::from_bits((r >> 32) as u32),
                1 => ((r >> 8) & 0xffff) as f32 / 4096.0 - 8.0,
                2 => ((r >> 8) & 31) as f32 - 15.0,
                3 => f32::from_bits(x.to_bits().wrapping_add((r >> 50) as u32 % 64)),
                _ => ((r >> 8) & 0xff) as f32 / 64.0,
            };
            let (vh, hex) = {
                let mut v = Float::with_val(2000, x);
                let d = v.hypot_round(&Float::with_val(24, y), Round::Nearest);
                nudge(v, d)
            };
            let mut vp = Float::with_val(320, x);
            let dp = vp.pow_assign_round_wrapper(y);
            let (vp, _) = nudge(vp, dp);
            let mut va = Float::with_val(320, y);
            let da = va.atan2_round(&Float::with_val(24, x), Round::Nearest);
            let (va, _) = nudge(va, da);
            for (mode, round) in MODES {
                let (h, hf) = with_rounding_mode(mode, || {
                    with_ieee_flags(|| hypot(black_box(x), black_box(y)))
                });
                let want = vh.to_f32_round(round);
                assert!(
                    h.to_bits() == want.to_bits() || (h.is_nan() && want.is_nan()),
                    "hypot({x:e}, {y:e}) mode {mode:#x}: {h:e} vs {want:e}"
                );
                if want.is_finite() {
                    assert_eq!(hf & INEXACT != 0, !hex, "hypot({x:e}, {y:e}) flags {hf:#x}");
                }
                let p = with_rounding_mode(mode, || pow(black_box(x), black_box(y)));
                let want = vp.to_f32_round(round);
                assert!(
                    p.to_bits() == want.to_bits() || (p.is_nan() && want.is_nan()),
                    "pow({x:e}, {y:e}) mode {mode:#x}: {p:e} vs {want:e}"
                );
                let a = with_rounding_mode(mode, || atan2(black_box(y), black_box(x)));
                assert!(
                    ulp_err_mode(a, &va, round) < 1.0,
                    "atan2({y:e}, {x:e}) mode {mode:#x}: {a:e}"
                );
            }
        }
    }

    /// `pow` on inputs whose exact power is an `f32` midpoint or
    /// representable, or within a few binary64 ulps of a rounding boundary
    /// (found by search), in all four modes and with INEXACT parity.
    #[test]
    fn f32_pow_near_boundaries_all_modes() {
        let mut cases: Vec<(f32, f32)> = vec![
            (1.0 + 1.0 / 4096.0, 2.0), // (1 + 2^-12)^2 is a midpoint
            (4097.0, 2.0),
            (3.0, 15.0),
            (3.0, -3.0),
            (0.5, 149.5),
            (2.0, -149.0),
            (2.0, -150.0),
            (-3.0, 3.0),
            (-1.5, 21.0),
        ];
        for y in [3.0f32, 5.0, -3.0, 1.5, 0.75, 2.5] {
            for k in 1..20_000u32 {
                for base in [1.0f32, 1.5, 0.75] {
                    let x = base + k as f32 * f32::EPSILON * base;
                    let mut v = Float::with_val(400, x);
                    let d = v.pow_assign_round_wrapper(y);
                    let (v, is_exact) = nudge(v, d);
                    let z = v.to_f64_round(Round::Zero);
                    let ro = if is_exact || z.to_bits() & 1 == 1 {
                        z
                    } else {
                        f64::from_bits(z.to_bits() + 1)
                    };
                    if utils::near_boundary(ro, 8) {
                        cases.push((x, y));
                    }
                }
            }
        }
        // Integer cubes with 25 significant bits are exact midpoints, and
        // with fewer bits exact results.
        cases.extend((200..420).map(|k| (k as f32, 3.0f32)));
        cases.extend((200..420).map(|k| (1.0 / k as f32, -3.0f32)));
        for (x, y) in cases {
            let mut v = Float::with_val(400, x);
            let d = v.pow_assign_round_wrapper(y);
            let (v, is_exact) = nudge(v, d);
            for (mode, round) in MODES {
                let (p, fl) = with_rounding_mode(mode, || {
                    with_ieee_flags(|| pow(black_box(x), black_box(y)))
                });
                let want = v.to_f32_round(round);
                assert_eq!(
                    p.to_bits(),
                    want.to_bits(),
                    "pow({x:e}, {y:e}) mode {mode:#x}"
                );
                if want.is_finite() && want != 0.0 {
                    assert_eq!(
                        fl & INEXACT != 0,
                        !(is_exact && v == want),
                        "pow({x:e}, {y:e}) mode {mode:#x} flags {fl:#x}"
                    );
                }
            }
        }
    }

    trait PowWrapper {
        fn pow_assign_round_wrapper(&mut self, y: f32) -> Ordering;
    }
    impl PowWrapper for Float {
        fn pow_assign_round_wrapper(&mut self, y: f32) -> Ordering {
            use rug::ops::PowAssignRound;
            self.pow_assign_round(&Float::with_val(24, y), Round::Nearest)
        }
    }

    /// `jn`/`yn` below 1 ULP in all modes.
    #[test]
    fn f32_bessel_n_all_modes() {
        for n in [-7, -2, -1, 2, 3, 10, 40] {
            for &x in &[1e-20f32, 0.1, 0.5, 1.5, 2.4048257, 5.5, 25.0, 100.0, 1e4] {
                for sx in [x, -x] {
                    let (vj, _) = {
                        let mut v = Float::with_val(320, sx);
                        let d = v.jn_round(n, Round::Nearest);
                        nudge(v, d)
                    };
                    for (mode, round) in MODES {
                        let g = with_rounding_mode(mode, || jn(n, black_box(sx)));
                        assert!(
                            ulp_err_mode(g, &vj, round) < 1.0,
                            "jn({n}, {sx:e}) mode {mode:#x}: {g:e}"
                        );
                    }
                    if sx > 0.0 {
                        let (vy, _) = {
                            let mut v = Float::with_val(320, sx);
                            let d = v.yn_round(n, Round::Nearest);
                            nudge(v, d)
                        };
                        for (mode, round) in MODES {
                            let g = with_rounding_mode(mode, || yn(n, black_box(sx)));
                            assert!(
                                ulp_err_mode(g, &vy, round) < 1.0,
                                "yn({n}, {sx:e}) mode {mode:#x}: {g:e}"
                            );
                        }
                    }
                }
            }
        }
    }

    /// `jn`/`yn` below 1 ULP in all modes over the ranges of their fast
    /// binary64 paths (orders up to 64, `x < 38`): random arguments, ones
    /// with few significant bits (whose results sit next to `f32` values),
    /// and the neighbourhoods of zeros, where the recurrences cancel.
    #[test]
    fn f32_bessel_n_fast_paths_all_modes() {
        let mut st = 0x243f_6a88_85a3_08d3u64;
        let mut next = || {
            st ^= st << 13;
            st ^= st >> 7;
            st ^= st << 17;
            st
        };
        let mut cases: Vec<(i32, f32)> = Vec::new();
        for _ in 0..6000 {
            let r = next();
            let n = 2 + (r % 63) as i32;
            let n = if r & (1 << 40) != 0 { -n } else { n };
            let u = (next() >> 40) as f32 / (1u64 << 24) as f32;
            let x = match (r >> 8) % 4 {
                0 => 38.0 * u,
                1 => (n.unsigned_abs() as f32) * (0.5 + u),
                2 => 2.0 * ((n.unsigned_abs() + 1) as f32).sqrt() * u,
                _ => ((r >> 20) % 2400) as f32 / 64.0,
            };
            cases.push((n, x));
        }
        // Around zeros of J_n and Y_n for small orders.
        for (n, z) in [
            (2, 5.135_622f32),
            (2, 8.417_244),
            (3, 6.380_162),
            (5, 8.771_484),
            (5, 12.338_604),
            (2, 3.384_242),
            (2, 6.793_807),
            (3, 4.527_025),
            (5, 6.747_184),
            (5, 10.597_177),
        ] {
            for d in -40i32..=40 {
                cases.push((n, f32::from_bits((z.to_bits() as i32 + d) as u32)));
            }
        }
        for (n, x) in cases {
            if x <= 0.0 {
                continue;
            }
            for sx in [x, -x] {
                let (vj, _) = {
                    let mut v = Float::with_val(320, sx);
                    let d = v.jn_round(n, Round::Nearest);
                    nudge(v, d)
                };
                for (mode, round) in MODES {
                    let g = with_rounding_mode(mode, || jn(n, black_box(sx)));
                    assert!(
                        ulp_err_mode(g, &vj, round) < 1.0,
                        "jn({n}, {sx:e}) mode {mode:#x}: {g:e}"
                    );
                }
            }
            let (vy, _) = {
                let mut v = Float::with_val(320, x);
                let d = v.yn_round(n, Round::Nearest);
                nudge(v, d)
            };
            for (mode, round) in MODES {
                let g = with_rounding_mode(mode, || yn(n, black_box(x)));
                assert!(
                    ulp_err_mode(g, &vy, round) < 1.0,
                    "yn({n}, {x:e}) mode {mode:#x}: {g:e}"
                );
            }
        }
    }

    /// Exact results raise no flag in any mode; error cases raise only their
    /// own flag (also guarding against speculated arithmetic).
    #[test]
    fn f32_exact_results_and_error_flags() {
        let mut exact: Vec<(&str, f32)> = Vec::new();
        for (mode, _) in MODES {
            let run = |f: &dyn Fn() -> f32| with_rounding_mode(mode, || with_ieee_flags(f));
            for k in -149i32..128 {
                let p = f32::from_bits(if k >= -126 {
                    ((k + 127) as u32) << 23
                } else {
                    1u32 << (k + 149)
                });
                let (v, fl) = run(&|| exp2(black_box(k as f32)));
                assert_eq!(
                    (v.to_bits(), fl),
                    (p.to_bits(), 0),
                    "exp2({k}) mode {mode:#x}"
                );
                let (v, fl) = run(&|| log2(black_box(p)));
                assert_eq!((v, fl), (k as f32, 0), "log2(2^{k}) mode {mode:#x}");
            }
            let mut p = 1.0f32;
            for k in 0..=10 {
                let (v, fl) = run(&|| exp10(black_box(k as f32)));
                assert_eq!((v, fl), (p, 0), "exp10({k}) mode {mode:#x}");
                let (v, fl) = run(&|| log10(black_box(p)));
                assert_eq!((v.to_bits(), fl), ((k as f32).to_bits(), 0), "log10(1e{k})");
                p *= 10.0;
            }
            for (name, v, fl) in [
                (
                    "exp(0)",
                    run(&|| exp(black_box(0.0))).0,
                    run(&|| exp(black_box(0.0))).1,
                ),
                (
                    "ln(1)",
                    run(&|| ln(black_box(1.0))).0,
                    run(&|| ln(black_box(1.0))).1,
                ),
                (
                    "pow(3,2)",
                    run(&|| pow(black_box(3.0), black_box(2.0))).0,
                    run(&|| pow(black_box(3.0), black_box(2.0))).1,
                ),
                (
                    "pow(4,0.5)",
                    run(&|| pow(black_box(4.0), black_box(0.5))).0,
                    run(&|| pow(black_box(4.0), black_box(0.5))).1,
                ),
                (
                    "pow(2^64,1/64)",
                    run(&|| pow(black_box(1.8446744e19), black_box(0.015625))).0,
                    run(&|| pow(black_box(1.8446744e19), black_box(0.015625))).1,
                ),
                (
                    "pow(2,-149)",
                    run(&|| pow(black_box(2.0), black_box(-149.0))).0,
                    run(&|| pow(black_box(2.0), black_box(-149.0))).1,
                ),
                (
                    "tgamma(5)",
                    run(&|| tgamma(black_box(5.0))).0,
                    run(&|| tgamma(black_box(5.0))).1,
                ),
                (
                    "sqrt(4)",
                    run(&|| sqrt(black_box(4.0))).0,
                    run(&|| sqrt(black_box(4.0))).1,
                ),
                (
                    "cbrt(27)",
                    run(&|| cbrt(black_box(27.0))).0,
                    run(&|| cbrt(black_box(27.0))).1,
                ),
                (
                    "hypot(3,4)",
                    run(&|| hypot(black_box(3.0), black_box(4.0))).0,
                    run(&|| hypot(black_box(3.0), black_box(4.0))).1,
                ),
                (
                    "cos(0)",
                    run(&|| cos(black_box(0.0))).0,
                    run(&|| cos(black_box(0.0))).1,
                ),
            ] {
                assert_eq!(fl, 0, "{name} mode {mode:#x} raised {fl:#x} (= {v:e})");
                exact.push((name, v));
            }
        }
        assert!(exact.iter().all(|&(_, v)| v.is_finite()));

        let qnan = f32::NAN;
        let snan = f32::from_bits(0x7fa0_0000);
        let unary: [(&str, F1); 12] = [
            ("exp", exp),
            ("exp2", exp2),
            ("exp10", exp10),
            ("ln", ln),
            ("log2", log2),
            ("log10", log10),
            ("sin", sin),
            ("cos", cos),
            ("tan", tan),
            ("erf", erf),
            ("tgamma", tgamma),
            ("j1", j1),
        ];
        for (name, f) in unary {
            let (v, fl) = with_ieee_flags(|| f(black_box(qnan)));
            assert!(v.is_nan() && fl == 0, "{name}(qNaN) flags {fl:#x}");
            let (v, fl) = with_ieee_flags(|| f(black_box(snan)));
            assert!(v.is_nan() && fl == INVALID, "{name}(sNaN) flags {fl:#x}");
        }
        for (name, f, x) in [
            ("ln", ln as fn(f32) -> f32, -3.0f32),
            ("log2", log2, -3.0),
            ("log10", log10, -3.0),
            ("sin", sin, f32::INFINITY),
            ("cos", cos, f32::NEG_INFINITY),
            ("tan", tan, f32::INFINITY),
            ("tgamma", tgamma, -3.0),
            ("y0", y0, -1.5),
        ] {
            let (v, fl) = with_ieee_flags(|| f(black_box(x)));
            assert!(v.is_nan() && fl == INVALID, "{name}({x:e}) flags {fl:#x}");
        }
        assert_eq!(with_ieee_flags(|| ln(black_box(0.0))).1, DIVBYZERO);
        assert_eq!(with_ieee_flags(|| log10(black_box(-0.0))).1, DIVBYZERO);
        assert_eq!(
            with_ieee_flags(|| exp10(black_box(40.0))).1,
            OVERFLOW | INEXACT
        );
        assert_eq!(
            with_ieee_flags(|| tgamma(black_box(-50.5))).1,
            UNDERFLOW | INEXACT
        );
        assert_eq!(
            with_ieee_flags(|| pow(black_box(f32::NAN), black_box(2.5))).1,
            0
        );
        assert_eq!(with_ieee_flags(|| lrint(black_box(f32::NAN))).1, INVALID);
        assert_eq!(with_ieee_flags(|| lrint(black_box(1e30))).1, INVALID);
        assert_eq!(with_ieee_flags(|| lrint(black_box(2.5))), (2, INEXACT));
    }

    /// Tiny arguments follow the `f64` functions' tininess convention: the
    /// flags of `f32` `f(FLT_MIN)` match those of `f64` `f(DBL_MIN)` (and
    /// likewise for the next value up and the least subnormal).
    #[test]
    fn f32_tiny_flags_follow_f64_convention() {
        type Pair = (&'static str, fn(f32) -> f32, fn(f64) -> f64);
        let pairs: [Pair; 12] = [
            ("sin", sin, crate::math::sin),
            ("tan", tan, crate::math::tan),
            ("atan", atan, crate::math::atan),
            ("asin", asin, crate::math::asin),
            ("sinh", sinh, crate::math::sinh),
            ("tanh", tanh, crate::math::tanh),
            ("asinh", asinh, crate::math::asinh),
            ("atanh", atanh, crate::math::atanh),
            ("expm1", expm1, crate::math::expm1),
            ("log1p", log1p, crate::math::log1p),
            ("erf", erf, crate::math::erf),
            ("j1", j1, crate::math::j1),
        ];
        for (name, f, g) in pairs {
            for (x32, x64) in [
                (f32::MIN_POSITIVE, f64::MIN_POSITIVE),
                (
                    f32::from_bits(0x0080_0001),
                    f64::from_bits(0x0010_0000_0000_0001),
                ),
                (f32::from_bits(1), f64::from_bits(1)),
            ] {
                for sign in [1.0f32, -1.0] {
                    for (mode, _) in MODES {
                        let (_, f32_flags) = with_rounding_mode(mode, || {
                            with_ieee_flags(|| f(black_box(x32 * sign)))
                        });
                        let (_, f64_flags) = with_rounding_mode(mode, || {
                            with_ieee_flags(|| g(black_box(x64 * f64::from(sign))))
                        });
                        assert_eq!(
                            f32_flags & (UNDERFLOW | INEXACT),
                            f64_flags & (UNDERFLOW | INEXACT),
                            "{name}({:e}) mode {mode:#x}",
                            x32 * sign
                        );
                    }
                }
            }
        }
    }
}
