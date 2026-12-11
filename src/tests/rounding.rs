//! Directed-rounding and IEEE 754 exception-flag tests (Linux and macOS, x86_64/aarch64).
use super::*;
#[cfg(feature = "mpfr")]
use rug::ops::Pow;

#[cfg(feature = "mpfr")]
#[test]
fn asin_acos_round_near_directed_boundaries() {
    use rug::float::Round;

    let mut inputs = vec![
        0x3fdf_ffff_ffff_ffff,
        0x3fe0_0000_0000_0000,
        0x3fe1_e000_0000_001a,
        0x3fe2_6727_7dd9_4714,
        0x3fed_a04a_13fa_aad4,
        0x3fef_ffff_ffff_ffff,
    ];
    for j in 0..64 {
        let midpoint = 1.0 - (f64::from(j) + 0.5) / 128.0;
        let bits = midpoint.to_bits();
        inputs.extend([bits - 1, bits, bits + 1]);
    }

    for bits in inputs {
        for x in [f64::from_bits(bits), -f64::from_bits(bits)] {
            let a = Float::with_val(MPFR_PREC, x).asin();
            let b = Float::with_val(MPFR_PREC, x).acos();
            for (mode, round) in [
                (FE_TONEAREST, Round::Nearest),
                (FE_DOWNWARD, Round::Down),
                (FE_UPWARD, Round::Up),
                (FE_TOWARDZERO, Round::Zero),
            ] {
                let (asin, acos) = with_rounding_mode(mode, || {
                    let x = core::hint::black_box(x);
                    (fastmaths::asin(x), fastmaths::acos(x))
                });
                assert_eq!(
                    asin.to_bits(),
                    a.to_f64_round(round).to_bits(),
                    "asin({x}) in rounding mode {mode:#x}"
                );
                assert_eq!(
                    acos.to_bits(),
                    b.to_f64_round(round).to_bits(),
                    "acos({x}) in rounding mode {mode:#x}"
                );
            }
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn log1p_rounds_across_reduction_boundaries() {
    use rug::float::Round;

    for center in [-0.5f64, -0.3125, -0.0625, 0.0625, 0.375, 0.5, 1.0] {
        for offset in -4..=4 {
            let x = f64::from_bits(center.to_bits().wrapping_add_signed(offset));
            let expected = Float::with_val(MPFR_PREC, x).ln_1p();
            for (mode, round) in [
                (FE_DOWNWARD, Round::Down),
                (FE_UPWARD, Round::Up),
                (FE_TOWARDZERO, Round::Zero),
            ] {
                let actual =
                    with_rounding_mode(mode, || fastmaths::log1p(core::hint::black_box(x)));
                assert_eq!(
                    actual.to_bits(),
                    expected.to_f64_round(round).to_bits(),
                    "log1p({x}) in rounding mode {mode:#x}"
                );
            }
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn expm1_rounds_tiny_inputs_and_raises_flags() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;
    use rug::float::Round;

    #[cfg(target_arch = "x86_64")]
    let (underflow, inexact) = (1 << 4, 1 << 5);
    #[cfg(target_arch = "aarch64")]
    let (underflow, inexact) = (1 << 3, 1 << 4);
    for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
        let round = match mode {
            FE_DOWNWARD => Round::Down,
            FE_UPWARD => Round::Up,
            FE_TOWARDZERO => Round::Zero,
            _ => Round::Nearest,
        };
        for x in [
            0.0,
            f64::from_bits(1),
            f64::MIN_POSITIVE.next_down(),
            f64::MIN_POSITIVE,
            f64::MIN_POSITIVE.next_up(),
            f64::from_bits(0x3c8f_ffff_ffff_ffff),
        ] {
            for x in [x, -x] {
                let mut reference = Float::with_val(MPFR_PREC, x);
                // Directed evaluation keeps the sign of the correction
                // even when its magnitude is below the MPFR precision.
                reference.exp_m1_round(round);
                let expected = reference.to_f64_round(round);
                let (actual, flags) =
                    with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::expm1(black_box(x))));
                let expected_flags = if x == 0.0 {
                    0
                } else if x.abs() < f64::MIN_POSITIVE
                    || (x == -f64::MIN_POSITIVE
                        && (cfg!(target_arch = "aarch64")
                            || matches!(mode, FE_UPWARD | FE_TOWARDZERO)))
                {
                    underflow | inexact
                } else {
                    inexact
                };
                assert_eq!(
                    actual.to_bits(),
                    expected.to_bits(),
                    "{x:e}, mode {mode:#x}"
                );
                assert_eq!(flags, expected_flags, "{x:e}, mode {mode:#x}");
            }
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn expm1_rounds_at_boundaries_and_hard_inputs() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;
    use rug::float::Round;

    #[cfg(target_arch = "x86_64")]
    let inexact = 1 << 5;
    #[cfg(target_arch = "aarch64")]
    let inexact = 1 << 4;
    let boundaries = (2..=256)
        .flat_map(|k| {
            let center = f64::from(k) / 256.0;
            [
                center,
                center - 1.0 / 512.0,
                center - 1.0 / 67_108_864.0,
                center + 0.5 / 67_108_864.0,
                center + 1.0 / 67_108_864.0,
            ]
        })
        .flat_map(|x| [x.next_down(), x, x.next_up()])
        .flat_map(|x| [x, -x]);
    // These inputs rounded to the wrong adjacent value in a directed
    // mode with the previous compensated exponential.
    let hard_cases = [
        0x3f74_ff68_7de8_6607,
        0x3f90_9cea_4445_c337,
        0xbfdb_1783_4273_0794,
        0xbfa0_dd12_7efb_70ca,
    ]
    .map(f64::from_bits);
    let wide_boundaries = [
        -54.0 * core::f64::consts::LN_2,
        -16.0,
        -1.0,
        1.0,
        53.0 * core::f64::consts::LN_2,
        709.78,
    ]
    .into_iter()
    .flat_map(|x| [x.next_down(), x, x.next_up()]);
    for x in boundaries.chain(hard_cases).chain(wide_boundaries) {
        let reference = Float::with_val(MPFR_PREC, x).exp_m1();
        for (mode, round) in [
            (FE_TONEAREST, Round::Nearest),
            (FE_DOWNWARD, Round::Down),
            (FE_UPWARD, Round::Up),
            (FE_TOWARDZERO, Round::Zero),
        ] {
            let (actual, flags) =
                with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::expm1(black_box(x))));
            let expected = reference.to_f64_round(round);
            assert_eq!(actual.to_bits(), expected.to_bits(), "{x:e}, {mode:#x}");
            assert_eq!(flags, inexact, "{x:e}, {mode:#x}");
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn logarithms_round_close_to_directed_boundaries() {
    use core::hint::black_box;
    use rug::float::Round;

    type Case = (fn(f64) -> f64, fn(Float) -> Float, u64);
    let cases: [Case; 8] = [
        (fastmaths::ln, Float::ln, 0x3fee_4ee0_9aed_65ac),
        (fastmaths::log2, Float::log2, 0x3fe8_f826_fb09_41ac),
        (fastmaths::log10, Float::log10, 0x400a_3364_156f_6824),
        // The normalized encoding of 2^-1023 has zero bits.
        (fastmaths::ln, Float::ln, 0x0008_0000_0000_0000),
        (fastmaths::log1p, Float::ln_1p, 0x3fb4_7e1a_d1db_6890),
        (fastmaths::log1p, Float::ln_1p, 0xbfea_0320_3a1a_23b0),
        // 1 + x can round to 1 in the tiny-input path.
        (fastmaths::log1p, Float::ln_1p, 0x3c90_0000_0000_0000),
        (fastmaths::log1p, Float::ln_1p, 0xbc90_0000_0000_0000),
    ];
    for (candidate, reference, bits) in cases {
        let x = f64::from_bits(bits);
        let want = reference(Float::with_val(MPFR_PREC, x));
        for (mode, round) in [
            (FE_DOWNWARD, Round::Down),
            (FE_UPWARD, Round::Up),
            (FE_TOWARDZERO, Round::Zero),
        ] {
            let got = with_rounding_mode(mode, || candidate(black_box(x)));
            assert_eq!(
                got.to_bits(),
                want.to_f64_round(round).to_bits(),
                "x={bits:#018x}, mode {mode:#x}",
            );
        }
    }
}

/// Reported trig inputs in the directed rounding modes (huge arguments,
/// near multiples of pi/2, a panic report): sin, cos, tan and both
/// halves of sincos strictly honor the active IEEE 754 rounding mode
/// (matching MPFR's directed-rounded value bit-for-bit, and at most one
/// step from the round-to-nearest result).
#[test]
fn trig_directed_rounding_regressions() {
    use core::hint::black_box;
    let inputs: [u64; 17] = [
        19.0f64.to_bits(),
        83.0f64.to_bits(),
        5.0f64.to_bits(),
        0x4113_2ce9_0b32_173e,
        0xc0fe_2d0a_dd56_84a0,
        0x3fec_8afe_2727_5484,
        0x614e_0845_0b39_fb1b,
        0x44ce_b50f_3e93_8157,
        0x6146_c2b7_e768_4e47,
        0x41eb_d4f5_e841_2d82,
        0x4223_aad7_8014_1c7c,
        0x417b_951f_1572_eba5,
        0x416b_951f_1572_eba5,
        0x7506_ac5b_262c_a1ff,
        // Its doublings: 53 to 55 bits of cancellation, below the old
        // threshold of the 320-bit reduction.
        0x7516_ac5b_262c_a1ff,
        0x7526_ac5b_262c_a1ff,
        0x7536_ac5b_262c_a1ff,
    ];
    let modes = [FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO];
    let mut bad = Vec::new();
    for xb in inputs {
        for x in [f64::from_bits(xb), -f64::from_bits(xb)] {
            for (name, f) in TRIG_FNS {
                let near = f(black_box(x));
                #[cfg(feature = "mpfr")]
                let want = mpfr_trig(name, x);
                for mode in modes {
                    let got = with_rounding_mode(mode, || f(black_box(x)));
                    if ulp_steps_between(got, near) > 1 {
                        bad.push(format!(
                            "{name}({x:e}) in mode {mode:#x}: {got:e}, nearest {near:e}"
                        ));
                    }
                    #[cfg(feature = "mpfr")]
                    {
                        let round = match mode {
                            FE_DOWNWARD => rug::float::Round::Down,
                            FE_UPWARD => rug::float::Round::Up,
                            _ => rug::float::Round::Zero,
                        };
                        let expected = want.rounded(round);
                        if got.to_bits() != expected.to_bits() {
                            let err = want.error(got);
                            bad.push(format!(
                                "{name}({x:e}) in mode {mode:#x}: got {got:e}, expected {expected:e}, error {err:.4} ULP"
                            ));
                        }
                    }
                }
            }
        }
    }
    // Results reported wrong, correctly rounded in the given mode (one
    // step off is allowed).
    for (xb, mode, wb) in [
        (
            0x614e_0845_0b39_fb1bu64,
            FE_DOWNWARD,
            0x3fef_ffa2_9ff8_9070u64,
        ),
        (0x44ce_b50f_3e93_8157, FE_UPWARD, 0xbfef_ff82_b879_fcc3),
    ] {
        let x = f64::from_bits(xb);
        let want = f64::from_bits(wb);
        for (name, f) in TRIG_FNS.iter().filter(|(n, _)| n.ends_with("sin")) {
            let got = with_rounding_mode(mode, || f(black_box(x)));
            if ulp_steps_between(got, want) > 1 {
                bad.push(format!(
                    "{name}({x:e}) in mode {mode:#x}: {got:e}, correctly rounded {want:e}"
                ));
            }
        }
        #[cfg(feature = "mpfr")]
        {
            let round = match mode {
                FE_DOWNWARD => rug::float::Round::Down,
                _ => rug::float::Round::Up,
            };
            let mut v = Float::with_val(MPFR_PREC, x);
            v.sin_mut();
            assert_eq!(v.to_f64_round(round).to_bits(), wb, "sin({xb:#x}) stored");
        }
    }
    unsafe {
        assert_eq!(fegetround(), FE_TONEAREST, "rounding mode was not restored");
    }
    assert!(bad.is_empty(), "directed trig:\n{}", bad.join("\n"));
}

/// Sample each distribution in all three directed modes. Correctly
/// rounded functions and exceptional results must match the mode's bits.
#[cfg(feature = "mpfr")]
#[test]
fn directed_rounding_all_functions_against_mpfr() {
    use core::hint::black_box;
    // (lo, hi, log-uniform, both signs)
    type Dist = (f64, f64, bool, bool);
    type Unary = (
        &'static str,
        fn(f64) -> f64,
        fn(f64) -> Reference,
        Dist,
        f64,
    );
    const N: usize = 1500;
    let unary: [Unary; 41] = [
        // name, f, MPFR reference, inputs, bound (// glibc's max error in
        // these modes, where above 1). Unmarked bounds of 1.0 hold.
        (
            "exp",
            fastmaths::exp,
            mpfr_exp,
            (-745.0, 709.7, false, false),
            1.0,
        ), // glibc 1.18
        (
            "exp2",
            fastmaths::exp2,
            mpfr_exp2,
            (-1074.0, 1023.9, false, false),
            1.0,
        ), // glibc 1.21
        (
            "exp10",
            fastmaths::exp10,
            mpfr_exp10,
            (-323.0, 308.2, false, false),
            1.0,
        ), // glibc 1.13
        (
            "expm1",
            fastmaths::expm1,
            mpfr_expm1,
            (1e-20, 709.0, true, true),
            1.0,
        ),
        (
            "expm1",
            fastmaths::expm1,
            mpfr_expm1,
            (-50.0, 2.0, false, false),
            1.0,
        ),
        (
            "ln",
            fastmaths::ln,
            mpfr_ln,
            (1e-307, 1e308, true, false),
            1.0,
        ), // glibc 1.00
        (
            "log2",
            fastmaths::log2,
            mpfr_log2,
            (1e-307, 1e308, true, false),
            1.0,
        ),
        (
            "log10",
            fastmaths::log10,
            mpfr_log10,
            (1e-307, 1e308, true, false),
            1.0,
        ),
        (
            "log1p",
            fastmaths::log1p,
            mpfr_log1p,
            (1e-20, 1e300, true, false),
            1.0,
        ), // glibc 1.16
        (
            "log1p",
            fastmaths::log1p,
            mpfr_log1p,
            (-0.999, 0.0, false, false),
            1.0,
        ), // glibc 1.16
        ("ln", fastmaths::ln, mpfr_ln, (0.3, 3.0, false, false), 1.0), // near 1
        (
            "log2",
            fastmaths::log2,
            mpfr_log2,
            (0.3, 3.0, false, false),
            1.0,
        ), // near 1
        (
            "log10",
            fastmaths::log10,
            mpfr_log10,
            (0.3, 3.0, false, false),
            1.0,
        ), // near 1
        (
            "log1p",
            fastmaths::log1p,
            mpfr_log1p,
            (-0.07, 0.07, false, false),
            1.0,
        ), // near 1
        (
            "sin",
            fastmaths::sin,
            mpfr_sin,
            (1e-10, 1e6, true, true),
            1.0,
        ),
        (
            "cos",
            fastmaths::cos,
            mpfr_cos,
            (1e-10, 1e6, true, true),
            1.0,
        ),
        (
            "tan",
            fastmaths::tan,
            mpfr_tan,
            (1e-10, 1e6, true, true),
            1.0,
        ),
        // The whole range (huge arguments need the long reduction).
        (
            "sin",
            fastmaths::sin,
            mpfr_sin,
            (1e-10, 1.7e308, true, true),
            1.0,
        ),
        (
            "cos",
            fastmaths::cos,
            mpfr_cos,
            (1e-10, 1.7e308, true, true),
            1.0,
        ),
        (
            "tan",
            fastmaths::tan,
            mpfr_tan,
            (1e-10, 1.7e308, true, true),
            1.0,
        ),
        (
            "sincos.sin",
            |x| fastmaths::sincos(x).0,
            mpfr_sin,
            (1e-10, 1.7e308, true, true),
            1.0,
        ),
        (
            "sincos.cos",
            |x| fastmaths::sincos(x).1,
            mpfr_cos,
            (1e-10, 1.7e308, true, true),
            1.0,
        ),
        (
            "asin",
            fastmaths::asin,
            mpfr_asin,
            (-1.0, 1.0, false, false),
            1.0,
        ),
        (
            "acos",
            fastmaths::acos,
            mpfr_acos,
            (-1.0, 1.0, false, false),
            1.0,
        ),
        (
            "atan",
            fastmaths::atan,
            mpfr_atan,
            (1e-20, 1e20, true, true),
            1.0,
        ),
        (
            "sinh",
            fastmaths::sinh,
            mpfr_sinh,
            (1e-10, 709.0, true, true),
            1.0,
        ), // glibc 2.70
        (
            "cosh",
            fastmaths::cosh,
            mpfr_cosh,
            (1e-10, 709.0, true, true),
            1.0,
        ), // glibc 2.11
        (
            "tanh",
            fastmaths::tanh,
            mpfr_tanh,
            (1e-20, 20.0, true, true),
            1.0,
        ),
        (
            "asinh",
            fastmaths::asinh,
            mpfr_asinh,
            (1e-20, 1e300, true, true),
            1.0,
        ),
        (
            "acosh",
            fastmaths::acosh,
            mpfr_acosh,
            (1.0, 1e300, true, false),
            1.0,
        ),
        (
            "atanh",
            fastmaths::atanh,
            mpfr_atanh,
            (-1.0, 1.0, false, false),
            1.0,
        ), // glibc 2.75
        (
            "erf",
            fastmaths::erf,
            mpfr_erf,
            (1e-20, 6.0, true, true),
            1.0,
        ),
        (
            "erfc",
            fastmaths::erfc,
            mpfr_erfc,
            (-6.0, 27.0, false, false),
            1.0,
        ),
        (
            "cbrt",
            fastmaths::cbrt,
            mpfr_cbrt,
            (1e-300, 1e300, true, true),
            1.0,
        ),
        (
            "sqrt",
            fastmaths::sqrt,
            mpfr_sqrt,
            (1e-300, 1e300, true, false),
            1.0,
        ),
        (
            "lgamma",
            fastmaths::lgamma,
            mpfr_lgamma,
            (-50.0, 100.0, false, false),
            1.0,
        ),
        (
            "tgamma",
            fastmaths::tgamma,
            mpfr_tgamma,
            (-184.0, 171.62, false, false),
            1.0,
        ), // glibc 4.53
        (
            "atan2",
            |x| fastmaths::atan2(x, 0.75),
            |x| mpfr_atan2(x, 0.75),
            (1e-20, 1e20, true, true),
            1.0,
        ),
        (
            "hypot",
            |x| fastmaths::hypot(x, 3.5),
            |x| mpfr_hypot(x, 3.5),
            (1e-20, 1e20, true, true),
            1.0,
        ), // glibc 1.00
        (
            "pow",
            |y| fastmaths::pow(2.75, y),
            |y| mpfr_pow(2.75, y),
            (-600.0, 600.0, false, false),
            1.0,
        ), // glibc 1.21
        (
            "pow",
            |x| fastmaths::pow(x, -3.3),
            |x| mpfr_pow(x, -3.3),
            (1e-80, 1e80, true, false),
            1.0,
        ), // glibc 1.21
    ];
    let mut state = 0x5eed_d1ec_7ed0_0001u64;
    let mut draw = |(lo, hi, log, signed): Dist| {
        let u = rand_f64_unit(&mut state);
        let v = if log {
            (lo.ln() + u * (hi.ln() - lo.ln())).exp()
        } else {
            lo + u * (hi - lo)
        };
        if signed && rand_f64_unit(&mut state) < 0.5 {
            -v
        } else {
            v
        }
    };
    for (name, f, mp, dist, bound) in unary {
        for _ in 0..N {
            let x = draw(dist);
            let want = mp(x);

            for &(mode, round) in &MPFR_MODES[1..] {
                let got = with_rounding_mode(mode, || f(black_box(x)));
                let directed = want.rounded(round);
                if !directed.is_finite()
                    || !want.rounded(Round::Nearest).is_finite()
                    || CR_DIRECTED.contains(&name)
                {
                    assert_bits_eq(got, directed, &format!("{name}({x:e}), mode {mode:#x}"));
                    continue;
                }
                // (A NaN result counts as an infinite error.)
                assert!(
                    want.within(got, bound),
                    "{name}({x:e}) mode {mode:#x}: {:.17} ULP",
                    want.error(got)
                );
            }
        }
    }
}

#[test]
fn lgamma_reflection_keeps_the_rounded_product() {
    // MPFR values for a cancellation in the reflection formula.
    let x = f64::from_bits(0xc004_3bd8_75e0_ed80);
    let down = 0xbfb5_9b44_485f_5237;
    let up = 0xbfb5_9b44_485f_5236;
    for (mode, want) in [
        (FE_TONEAREST, down),
        (FE_DOWNWARD, down),
        (FE_UPWARD, up),
        (FE_TOWARDZERO, up),
    ] {
        let got = with_rounding_mode(mode, || fastmaths::lgamma(core::hint::black_box(x)));
        assert_eq!(got.to_bits(), want, "lgamma({x:e}) mode {mode:#x}");
    }
}

#[test]
fn asin_rounds_with_its_sign() {
    // The rounded-down and nearest MPFR results match for these
    // inputs. Cover the tiny, direct polynomial, and half-angle paths.
    for (x, bits) in [
        (f64::from_bits(1), 1),
        (f64::EPSILON, f64::EPSILON.to_bits()),
        (0.25, 0x3fd0_2be9_ce0b_87cd),
        (0.75, 0x3feb_2353_15c6_80dc),
    ] {
        let lo = f64::from_bits(bits);
        let hi = lo.next_up();
        for (mode, pos, neg) in [
            (FE_TONEAREST, lo, -lo),
            (FE_DOWNWARD, lo, -hi),
            (FE_UPWARD, hi, -lo),
            (FE_TOWARDZERO, lo, -lo),
        ] {
            for (x, want) in [(x, pos), (-x, neg)] {
                let got = with_rounding_mode(mode, || fastmaths::asin(core::hint::black_box(x)));
                assert_eq!(got.to_bits(), want.to_bits(), "asin({x:e}) mode {mode:#x}");
            }
        }
    }
}

#[test]
fn acos_rounds_pi_and_half_pi_in_the_active_mode() {
    for (x, nearest) in [(-1.0, PI), (-0.0, FRAC_PI_2), (0.0, FRAC_PI_2)] {
        for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
            let want = if mode == FE_UPWARD {
                nearest.next_up()
            } else {
                nearest
            };
            let got = with_rounding_mode(mode, || fastmaths::acos(core::hint::black_box(x)));
            assert_eq!(got.to_bits(), want.to_bits(), "acos({x:e}) mode {mode:#x}");
        }
    }
}

#[test]
fn atan_and_atan2_round_signed_angles() {
    use core::f64::consts::FRAC_PI_4;
    use core::hint::black_box;

    for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
        for (sign, away) in [(1.0, mode == FE_UPWARD), (-1.0, mode == FE_DOWNWARD)] {
            let want = |lo: f64| (if away { lo.next_up() } else { lo }).copysign(sign);
            for (x, lo) in [
                (1.0, FRAC_PI_4),
                (f64::MAX, FRAC_PI_2),
                (f64::INFINITY, FRAC_PI_2),
            ] {
                let x = x.copysign(sign);
                let got = with_rounding_mode(mode, || fastmaths::atan(black_box(x)));
                assert_eq!(
                    got.to_bits(),
                    want(lo).to_bits(),
                    "atan({x:e}) mode {mode:#x}"
                );
            }
            for (y, x, lo) in [
                (1.0, 1.0, FRAC_PI_4),
                (f64::INFINITY, f64::INFINITY, FRAC_PI_4),
                (f64::INFINITY, f64::NEG_INFINITY, 3.0 * FRAC_PI_4),
                (1.0, 0.0, FRAC_PI_2),
                (1e60, 1.0, FRAC_PI_2),
                (0.0, -0.0, PI),
                (0.0, -1.0, PI),
                (1e-60, -1.0, PI),
            ] {
                let y = y.copysign(sign);
                let got = with_rounding_mode(mode, || fastmaths::atan2(black_box(y), black_box(x)));
                assert_eq!(
                    got.to_bits(),
                    want(lo).to_bits(),
                    "atan2({y:e}, {x:e}) mode {mode:#x}"
                );
            }
        }
    }
}

/// Functions whose result depends on the rounding mode by definition, or
/// must not: rint, nearbyint, lrint and llrint round in the current
/// direction (nearbyint without raising INEXACT); sqrt and fma are
/// correctly rounded in it (compared with the hardware's); exact
/// operations give the same bits in every mode.
#[test]
fn rounding_mode_semantics() {
    use core::hint::black_box;
    let mut xs = vec![
        0.5,
        1.5,
        2.5,
        -0.5,
        -1.5,
        -2.5,
        0.3,
        -0.3,
        1.2,
        -1.2,
        3.7,
        -3.7,
        1e-300,
        -1e-300,
        4_503_599_627_370_495.5,
        -4_503_599_627_370_495.5,
        2.0f64.powi(52),
        1e300,
        0.0,
        -0.0,
    ];
    let mut state = 0x0bad_5eed_0000_0001u64;
    for _ in 0..2000 {
        xs.push(rand_range(&mut state, -1e6, 1e6));
        xs.push(rand_range(&mut state, -4.0, 4.0));
    }
    type ModeRef = (i32, fn(f64) -> f64);
    let modes: [ModeRef; 4] = [
        (FE_TONEAREST, f64::round_ties_even),
        (FE_DOWNWARD, f64::floor),
        (FE_UPWARD, f64::ceil),
        (FE_TOWARDZERO, f64::trunc),
    ];
    for (mode, want) in modes {
        let expected: Vec<f64> = xs.iter().map(|&x| want(x)).collect();
        with_rounding_mode(mode, || {
            for (&x, &w) in xs.iter().zip(&expected) {
                let r = fastmaths::rint(black_box(x));
                let n = fastmaths::nearbyint(black_box(x));
                let l = fastmaths::lrint(black_box(x));
                let ll = fastmaths::llrint(black_box(x));
                assert_eq!(r.to_bits(), w.to_bits(), "rint({x:e}) in mode {mode:#x}");
                assert_eq!(
                    n.to_bits(),
                    w.to_bits(),
                    "nearbyint({x:e}) in mode {mode:#x}"
                );
                // (Out of range the result is unspecified: glibc's is checked
                // elsewhere.)
                if w.abs() < 9.2e18 {
                    assert_eq!(l, w as i64, "lrint({x:e}) in mode {mode:#x}");
                    assert_eq!(ll, w as i64, "llrint({x:e}) in mode {mode:#x}");
                }
                #[cfg(target_arch = "x86_64")]
                {
                    let (_, flags) = crate::math::test_fenv::with_ieee_flags(|| {
                        fastmaths::nearbyint(black_box(x))
                    });
                    assert_eq!(
                        flags, 0,
                        "nearbyint({x:e}) raised {flags:#x} in mode {mode:#x}"
                    );
                }
            }
        });
    }
    type ExactOp = (&'static str, fn(f64, f64) -> f64);
    let exact_ops: [ExactOp; 11] = [
        ("fmod", |x, y| fastmaths::fmod(black_box(x), y)),
        ("remainder", |x, y| fastmaths::remainder(black_box(x), y)),
        ("remquo", |x, y| fastmaths::remquo(black_box(x), y).0),
        ("ldexp", |x, _| fastmaths::ldexp(black_box(x), 3)),
        ("frexp", |x, _| fastmaths::frexp(black_box(x)).0),
        ("modf", |x, _| fastmaths::modf(black_box(x)).0),
        ("nextafter", |x, y| fastmaths::nextafter(black_box(x), y)),
        ("floor", |x, _| fastmaths::floor(black_box(x))),
        ("ceil", |x, _| fastmaths::ceil(black_box(x))),
        ("trunc", |x, _| fastmaths::trunc(black_box(x))),
        ("round", |x, _| fastmaths::round(black_box(x))),
    ];
    let triples: Vec<(f64, f64, f64)> = (0..xs.len() - 2)
        .map(|i| (xs[i], xs[i + 1] + 0.75, xs[i + 2] * 1e-3))
        .collect();
    let near_exact: Vec<[u64; 11]> = triples
        .iter()
        .map(|&(x, y, _)| exact_ops.map(|(_, f)| f(x, y).to_bits()))
        .collect();
    for mode in DIRECTED_MODES {
        with_rounding_mode(mode, || {
            for (&(x, y, z), near) in triples.iter().zip(&near_exact) {
                for ((name, f), &want) in exact_ops.iter().zip(near) {
                    let got = f(x, y).to_bits();
                    assert_eq!(got, want, "{name}({x:e}, {y:e}) in mode {mode:#x}");
                }
                let a = x.abs() + 1e-3;
                let s = fastmaths::sqrt(black_box(a));
                let f = fastmaths::fma(black_box(x), y, z);
                let hs = black_box(a).sqrt();
                let hf = black_box(x).mul_add(y, z);
                assert_eq!(s.to_bits(), hs.to_bits(), "sqrt({x:e}) in mode {mode:#x}");
                assert_eq!(
                    f.to_bits(),
                    hf.to_bits(),
                    "fma({x:e}, {y:e}, {z:e}) in mode {mode:#x}"
                );
            }
        });
    }
}

/// The control-register rounding-mode reader (used where no instruction
/// rounds in the current mode, e.g. cbrt's hard cases) and the bit-level
/// nearbyint built on it, which x86 reaches only without SSE4.1.
#[test]
fn rounding_mode_reader_and_bit_level_nearbyint() {
    use crate::math::{Rounding, nearbyint_bits, rounding_mode};
    use core::hint::black_box;
    let modes = [
        (FE_TONEAREST, Rounding::Nearest, 2.0, -2.0, 4.0),
        (FE_DOWNWARD, Rounding::Down, 2.0, -3.0, 3.0),
        (FE_UPWARD, Rounding::Up, 3.0, -2.0, 4.0),
        (FE_TOWARDZERO, Rounding::TowardZero, 2.0, -2.0, 3.0),
    ];
    for (mode, want, a, b, c) in modes {
        let (got, ra, rb, rc, z) = with_rounding_mode(mode, || {
            (
                rounding_mode(),
                nearbyint_bits(black_box(2.5)),
                nearbyint_bits(black_box(-2.5)),
                nearbyint_bits(black_box(3.5)),
                nearbyint_bits(black_box(-0.25)),
            )
        });
        assert_eq!(got, want, "rounding_mode() in mode {mode:#x}");
        assert_eq!((ra, rb, rc), (a, b, c), "nearbyint_bits in mode {mode:#x}");
        let zw = if mode == FE_DOWNWARD { -1.0f64 } else { -0.0 };
        assert_eq!(
            z.to_bits(),
            zw.to_bits(),
            "nearbyint_bits(-0.25) in mode {mode:#x}"
        );
    }
}

/// True error below 1 ULP in the directed rounding modes (MPFR), where
/// asin and acos reached 1.02 ULP and tanh 2 to 3 ULP for tiny |x|: rounding the table-point selection
/// up or down could pick a point 1/64 away, beyond the polynomial's
/// range. Inputs around the table edges at |x| = 1/2 (both paths) and
/// 3/4, and the small arguments of expm1 and atan.
#[cfg(all(feature = "mpfr", target_arch = "x86_64"))]
#[test]
fn directed_rounding_true_error_below_one_ulp() {
    use core::hint::black_box;
    type Case = (fn(f64) -> f64, fn(f64) -> Reference, &'static str, f64);
    let cases: [Case; 9] = [
        (fastmaths::asin, mpfr_asin, "asin", 0.5),
        (fastmaths::asin, mpfr_asin, "asin", 0.75),
        (fastmaths::acos, mpfr_acos, "acos", 0.5),
        (fastmaths::acos, mpfr_acos, "acos", 0.75),
        (fastmaths::expm1, mpfr_expm1, "expm1", 1.0e-10),
        (fastmaths::atan, mpfr_atan, "atan", 1.0e-8),
        // tanh: the tiny path (x (1 + x) once rounded up two steps, up
        // to three below 2^-960) and the top of the series path.
        (fastmaths::tanh, mpfr_tanh, "tanh", 1.5e-17),
        (fastmaths::tanh, mpfr_tanh, "tanh", 1.03e-289),
        (fastmaths::tanh, mpfr_tanh, "tanh", 0.2377),
    ];
    for (f, mp, name, center) in cases {
        for k in -400i64..=400 {
            for x in [center, -center] {
                let x = f64::from_bits((x.to_bits() as i64 + k) as u64);
                let want = mp(x);
                for mode in DIRECTED_MODES {
                    let got = with_rounding_mode(mode, || f(black_box(x)));
                    assert!(
                        want.within(got, 1.0),
                        "{name}({x:e}) in mode {mode:#x}: {got:e}, error {:.4} ULP",
                        want.error(got)
                    );
                }
            }
        }
    }
}

/// In the directed rounding modes the result may differ from the
/// round-to-nearest one (correctly rounded for these functions) by at
/// most one step. The table-index and reduction-count tricks in atan,
/// atan2 and expm1 once picked a far-off point there for small
/// arguments, losing up to all bits (expm1(2^-54) was ~7e13 ULP off).
#[test]
fn directed_rounding_within_one_step_of_nearest() {
    use core::hint::black_box;
    type Unary = (fn(f64) -> f64, &'static str);
    type Binary = (fn(f64, f64) -> f64, &'static str);
    let unary: [Unary; 5] = [
        (fastmaths::expm1, "expm1"),
        (fastmaths::atan, "atan"),
        (fastmaths::asin, "asin"),
        (fastmaths::acos, "acos"),
        (fastmaths::tanh, "tanh"),
    ];
    let binary: [Binary; 2] = [(fastmaths::atan2, "atan2"), (fastmaths::hypot, "hypot")];
    // |x| from 2^-70 to 2^6 in half binades, both signs, plus the
    // reported inputs and the edges of the expm1 and atan reductions.
    let mut xs = vec![
        f64::from_bits(0x3c90_0000_0000_0000), // 2^-54
        7.450_580_596_924_005e-9,
        0.002_707_606_174_060_057,
        0.001_953_125,
        0.007_812_5,
        0.015_625,
        0.984_375,
    ];
    for b in -140..=12 {
        xs.push(1.37 * 2f64.powf(f64::from(b) / 2.0));
    }
    let xs: Vec<f64> = xs.iter().flat_map(|&x| [x, -x]).collect();
    let steps = |a: f64, b: f64| {
        let key = |v: f64| {
            let u = v.to_bits() as i64;
            if u < 0 { i64::MIN - u } else { u }
        };
        (i128::from(key(a)) - i128::from(key(b))).unsigned_abs()
    };
    for mode in [FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
        for (f, name) in unary {
            for &x in &xs {
                if (name == "asin" || name == "acos") && x.abs() > 1.0 {
                    continue;
                }
                let near = f(black_box(x));
                let got = with_rounding_mode(mode, || f(black_box(x)));
                assert!(
                    steps(got, near) <= 1,
                    "{name}({x:e}) in mode {mode:#x}: {got:e}, nearest {near:e}"
                );
            }
        }
        for (f, name) in binary {
            for &x in &xs {
                for k in [1.25, -3.5, 7.0e-3, 1.0e60] {
                    let (y, x) = (x, x.abs() * k);
                    let near = f(black_box(y), black_box(x));
                    let got = with_rounding_mode(mode, || f(black_box(y), black_box(x)));
                    assert!(
                        steps(got, near) <= 1,
                        "{name}({y:e}, {x:e}) in mode {mode:#x}: {got:e}, nearest {near:e}"
                    );
                }
            }
        }
    }

    // asin(+-1) = +-pi/2 rounded in the current mode (pi/2 is just above
    // FRAC_PI_2). A constant tiny addend rounded -pi/2 the wrong way.
    let pio2 = core::f64::consts::FRAC_PI_2;
    let above = pio2.next_up();
    for (mode, pos, neg) in [
        (FE_DOWNWARD, pio2, -above),
        (FE_UPWARD, above, -pio2),
        (FE_TOWARDZERO, pio2, -pio2),
    ] {
        let (p, n) = with_rounding_mode(mode, || {
            (
                fastmaths::asin(black_box(1.0)),
                fastmaths::asin(black_box(-1.0)),
            )
        });
        assert_eq!(p, pos, "asin(1) in mode {mode:#x}");
        assert_eq!(n, neg, "asin(-1) in mode {mode:#x}");
    }
}

#[test]
fn asin_sinh_and_atanh_raise_flags_for_tiny_inputs() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;

    #[cfg(target_arch = "x86_64")]
    let (underflow, inexact) = (1 << 4, 1 << 5);
    #[cfg(target_arch = "aarch64")]
    let (underflow, inexact) = (1 << 3, 1 << 4);

    for (name, f) in [
        ("asin", fastmaths::asin as fn(f64) -> f64),
        ("sinh", fastmaths::sinh),
        ("atanh", fastmaths::atanh),
    ] {
        for magnitude in [
            0.0,
            f64::from_bits(1),
            f64::MIN_POSITIVE.next_down(),
            f64::MIN_POSITIVE,
            f64::MIN_POSITIVE.next_up(),
            f64::from_bits(0x3e2f_ffff_ffff_ffff),
        ] {
            for x in [magnitude, -magnitude] {
                for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
                    let away = magnitude != 0.0
                        && ((mode == FE_UPWARD && x > 0.0) || (mode == FE_DOWNWARD && x < 0.0));
                    let expected_flags = if magnitude == 0.0 {
                        0
                    } else if magnitude < f64::MIN_POSITIVE {
                        underflow | inexact
                    } else {
                        inexact
                    };
                    let (actual, flags) =
                        with_rounding_mode(mode, || with_ieee_flags(|| f(black_box(x))));
                    assert_eq!(
                        actual.to_bits(),
                        x.to_bits() + u64::from(away),
                        "{name}({x:e}), mode {mode:#x}"
                    );
                    assert_eq!(flags, expected_flags, "{name}({x:e}), mode {mode:#x}");
                }
            }
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn atan_asinh_and_cosh_round_tiny_inputs_and_raise_flags() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;
    use rug::float::Round;

    #[cfg(target_arch = "x86_64")]
    let (underflow, inexact) = (1 << 4, 1 << 5);
    #[cfg(target_arch = "aarch64")]
    let (underflow, inexact) = (1 << 3, 1 << 4);
    let functions = [
        (
            "atan",
            fastmaths::atan as fn(f64) -> f64,
            Float::atan_round as fn(&mut Float, Round) -> _,
        ),
        ("asinh", fastmaths::asinh, Float::asinh_round),
        ("cosh", fastmaths::cosh, Float::cosh_round),
    ];
    for magnitude in [
        0.0,
        f64::from_bits(1),
        f64::MIN_POSITIVE.next_down(),
        f64::MIN_POSITIVE,
        f64::MIN_POSITIVE.next_up(),
        f64::from_bits(0x3c7f_ffff_ffff_ffff),
    ] {
        for x in [magnitude, -magnitude] {
            for (mode, round) in [
                (FE_TONEAREST, Round::Nearest),
                (FE_DOWNWARD, Round::Down),
                (FE_UPWARD, Round::Up),
                (FE_TOWARDZERO, Round::Zero),
            ] {
                for (name, f, reference) in functions {
                    let mut expected = Float::with_val(MPFR_PREC, x);
                    reference(&mut expected, round);
                    let expected = expected.to_f64_round(round);
                    let expected_flags = if x == 0.0 {
                        0
                    } else if name != "cosh"
                        && (magnitude < f64::MIN_POSITIVE
                            || (magnitude == f64::MIN_POSITIVE
                                && (expected.abs() < f64::MIN_POSITIVE
                                    || cfg!(target_arch = "aarch64"))))
                    {
                        underflow | inexact
                    } else {
                        inexact
                    };
                    let (actual, flags) =
                        with_rounding_mode(mode, || with_ieee_flags(|| f(black_box(x))));
                    assert_eq!(
                        actual.to_bits(),
                        expected.to_bits(),
                        "{name}({x:e}), mode {mode:#x}"
                    );
                    assert_eq!(flags, expected_flags, "{name}({x:e}), mode {mode:#x}");
                }
            }
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn asinh_rounds_with_its_sign_in_every_mode() {
    use core::hint::black_box;
    use rug::float::Round;

    for x in [-0.125, -0.5, -0.99, -1.0, -100.0, -1e200] {
        let reference = Float::with_val(MPFR_PREC, x).asinh();
        for (mode, round) in [
            (FE_TONEAREST, Round::Nearest),
            (FE_DOWNWARD, Round::Down),
            (FE_UPWARD, Round::Up),
            (FE_TOWARDZERO, Round::Zero),
        ] {
            let actual = with_rounding_mode(mode, || fastmaths::asinh(black_box(x)));
            assert_eq!(
                actual.to_bits(),
                reference.to_f64_round(round).to_bits(),
                "asinh({x:e}), mode {mode:#x}"
            );
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn log1p_and_expm1_round_at_the_tininess_boundary() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;
    use rug::float::Round;

    #[cfg(target_arch = "x86_64")]
    let (underflow, inexact) = (1 << 4, 1 << 5);
    #[cfg(target_arch = "aarch64")]
    let (underflow, inexact) = (1 << 3, 1 << 4);

    let functions = [
        (
            "log1p",
            fastmaths::log1p as fn(f64) -> f64,
            Float::ln_1p as fn(Float) -> Float,
        ),
        ("expm1", fastmaths::expm1, Float::exp_m1),
    ];
    for magnitude in [
        0.0,
        f64::from_bits(1),
        f64::MIN_POSITIVE.next_down(),
        f64::MIN_POSITIVE,
        f64::MIN_POSITIVE.next_up(),
    ] {
        for x in [magnitude, -magnitude] {
            for (name, f, mpfr) in functions {
                let reference = mpfr(Float::with_val(1200, x));
                for (mode, round) in [
                    (FE_TONEAREST, Round::Nearest),
                    (FE_DOWNWARD, Round::Down),
                    (FE_UPWARD, Round::Up),
                    (FE_TOWARDZERO, Round::Zero),
                ] {
                    #[cfg(target_arch = "x86_64")]
                    let tiny =
                        Float::with_val_round(53, &reference, round).0.abs() < f64::MIN_POSITIVE;
                    #[cfg(target_arch = "aarch64")]
                    let tiny = reference.clone().abs() < f64::MIN_POSITIVE;
                    let expected_flags = if x == 0.0 {
                        0
                    } else {
                        inexact | if tiny { underflow } else { 0 }
                    };
                    let (actual, flags) =
                        with_rounding_mode(mode, || with_ieee_flags(|| f(black_box(x))));
                    assert_eq!(
                        actual.to_bits(),
                        reference.to_f64_round(round).to_bits(),
                        "{name}({x:e}), mode {mode:#x}"
                    );
                    assert_eq!(flags, expected_flags, "{name}({x:e}), mode {mode:#x}");
                }
            }
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn asinh_resolves_directed_rounding_boundaries() {
    use core::hint::black_box;
    use rug::float::Round;

    let mut inputs = vec![
        0x3f8c_1565_2e3b_64fa,
        0x3fe2_8a4f_5d27_b0f7,
        0x3ff9_9907_9205_552b,
        0x4009_1c2b_9622_3958,
        4.0f64.next_down().to_bits(),
        4.0f64.to_bits(),
        4.0f64.next_up().to_bits(),
        8.0f64.to_bits(),
        (4_294_967_296.0f64).next_down().to_bits(),
        4_294_967_296.0f64.to_bits(),
        0x4570_1a67_eb0a_5be4,
    ];
    for k in 8..=128 {
        let x = f64::from(k) * (1.0 / 32.0);
        inputs.extend([x.next_down().to_bits(), x.to_bits(), x.next_up().to_bits()]);
    }
    for bits in inputs {
        let magnitude = f64::from_bits(bits);
        for x in [magnitude, -magnitude] {
            let reference = Float::with_val(MPFR_PREC, x).asinh();
            for (mode, round) in [
                (FE_DOWNWARD, Round::Down),
                (FE_UPWARD, Round::Up),
                (FE_TOWARDZERO, Round::Zero),
            ] {
                let actual = with_rounding_mode(mode, || fastmaths::asinh(black_box(x)));
                assert_eq!(
                    actual.to_bits(),
                    reference.to_f64_round(round).to_bits(),
                    "asinh({x:e}), mode {mode:#x}"
                );
            }
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn atan2_rounds_tiny_quotients_once() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;
    use rug::float::Round;

    #[cfg(target_arch = "x86_64")]
    let (underflow, inexact) = (1 << 4, 1 << 5);
    #[cfg(target_arch = "aarch64")]
    let (underflow, inexact) = (1 << 3, 1 << 4);

    let large = 3.0 * 2f64.powi(70);
    for (magnitude, x) in [
        (5.551_115_123_125_783e-17, 5.551_115_123_125_782e43),
        (1.0, large),
        (3.0, large),
        (f64::from_bits(1), 2.0),
        (f64::from_bits(3), 2.0),
        (f64::from_bits(0x001f_ffff_ffff_ffff), 2.0),
        (f64::MIN_POSITIVE.next_down(), 1.0),
        (f64::MIN_POSITIVE, 1.0),
        (f64::MIN_POSITIVE.next_up(), 1.0),
    ] {
        for y in [magnitude, -magnitude] {
            // Resolve the cubic correction even at half the least subnormal.
            let reference = Float::with_val(2400, y).atan2(&Float::with_val(2400, x));
            for (mode, round) in [
                (FE_TONEAREST, Round::Nearest),
                (FE_DOWNWARD, Round::Down),
                (FE_UPWARD, Round::Up),
                (FE_TOWARDZERO, Round::Zero),
            ] {
                let expected = reference.to_f64_round(round);
                #[cfg(target_arch = "x86_64")]
                let tiny = Float::with_val_round(53, &reference, round).0.abs() < f64::MIN_POSITIVE;
                #[cfg(target_arch = "aarch64")]
                let tiny = reference.clone().abs() < f64::MIN_POSITIVE;
                let expected_flags = inexact | if tiny { underflow } else { 0 };
                let (actual, flags) = with_rounding_mode(mode, || {
                    with_ieee_flags(|| fastmaths::atan2(black_box(y), black_box(x)))
                });
                assert_eq!(
                    actual.to_bits(),
                    expected.to_bits(),
                    "atan2({y:e}, {x:e}), mode {mode:#x}"
                );
                assert_eq!(flags, expected_flags, "atan2({y:e}, {x:e}), mode {mode:#x}");
            }
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn tanh_rounds_signed_results_in_every_mode() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;
    use rug::float::Round;

    #[cfg(target_arch = "x86_64")]
    let (underflow, inexact) = (1 << 4, 1 << 5);
    #[cfg(target_arch = "aarch64")]
    let (underflow, inexact) = (1 << 3, 1 << 4);

    let saturation = f64::from_bits(0x4033_0fc1_931f_09ca);
    for magnitude in [
        1000.0,
        saturation.next_down(),
        saturation,
        f64::from_bits(0x3fda_aafa_9406_7678),
        f64::from_bits(0x3fd2_cf53_8833_87fc),
        f64::from_bits(0x3fcd_3822_a39a_36c4),
        f64::from_bits(0x3fcd_a8a1_7aae_83e0),
        f64::from_bits(0x3fcc_985a_882f_dee0),
        f64::from_bits(0x3fcc_885f_7321_79e2),
        f64::MIN_POSITIVE.next_up(),
        f64::MIN_POSITIVE,
        f64::MIN_POSITIVE.next_down(),
        f64::from_bits(1),
        0.0,
        f64::INFINITY,
    ] {
        for x in [magnitude, -magnitude] {
            for (mode, round) in [
                (FE_TONEAREST, Round::Nearest),
                (FE_DOWNWARD, Round::Down),
                (FE_UPWARD, Round::Up),
                (FE_TOWARDZERO, Round::Zero),
            ] {
                let mut reference = Float::with_val(MPFR_PREC, x);
                reference.tanh_round(round);
                let expected = reference.to_f64_round(round);
                let (actual, flags) =
                    with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::tanh(black_box(x))));
                let expected_flags = if magnitude == 0.0 || magnitude.is_infinite() {
                    0
                } else if magnitude < f64::MIN_POSITIVE
                    || (magnitude == f64::MIN_POSITIVE
                        && (expected.abs() < f64::MIN_POSITIVE || cfg!(target_arch = "aarch64")))
                {
                    underflow | inexact
                } else {
                    inexact
                };
                assert_eq!(
                    actual.to_bits(),
                    expected.to_bits(),
                    "{x:e}, mode {mode:#x}"
                );
                assert_eq!(flags, expected_flags, "{x:e}, mode {mode:#x}");
            }
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn erf_erfc_round_at_polynomial_bins() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;
    use rug::float::Round;

    #[cfg(target_arch = "x86_64")]
    let inexact = 1 << 5;
    #[cfg(target_arch = "aarch64")]
    let inexact = 1 << 4;

    let modes = [
        (FE_TONEAREST, Round::Nearest),
        (FE_DOWNWARD, Round::Down),
        (FE_UPWARD, Round::Up),
        (FE_TOWARDZERO, Round::Zero),
    ];
    // The polynomial uses 1/16-wide bins starting at 1/16. The
    // uncompensated tail is zero at the center and largest at the edges.
    for i in 2..=189 {
        let center = (f64::from(i) / 32.0).to_bits();
        for offset in -2..=2 {
            let x = f64::from_bits(center.wrapping_add_signed(offset));
            for x in [x, -x] {
                let exact = Float::with_val(MPFR_PREC, x);
                let erf = exact.clone().erf();
                let erfc = exact.erfc();
                for (mode, round) in modes {
                    let ((got_erf, erf_flags), (got_erfc, erfc_flags)) =
                        with_rounding_mode(mode, || {
                            (
                                with_ieee_flags(|| fastmaths::erf(black_box(x))),
                                with_ieee_flags(|| fastmaths::erfc(black_box(x))),
                            )
                        });
                    assert_eq!(erf_flags, inexact, "erf({x}) in mode {mode:#x}");
                    assert_eq!(erfc_flags, inexact, "erfc({x}) in mode {mode:#x}");
                    assert_eq!(
                        got_erf.to_bits(),
                        erf.to_f64_round(round).to_bits(),
                        "erf({x}) in rounding mode {mode:#x}"
                    );
                    assert_eq!(
                        got_erfc.to_bits(),
                        erfc.to_f64_round(round).to_bits(),
                        "erfc({x}) in rounding mode {mode:#x}"
                    );
                }
            }
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn erfc_rounds_near_asymptotic_boundaries() {
    use rug::float::Round;

    let boundaries = [
        0x3ffb_59ff_b450_828cu64, // accurate asymptotic threshold
        0x4007_1378_6d9c_7c09,    // former fast asymptotic threshold
        0x4007_8d47_fabd_22a7,    // midpoint in the exp reduction grid
        0x400a_41a4_1a41_a41b,    // asymptotic polynomial interval
        0x400a_a449_9161_cd47,    // wrap of the exp table index
        0x400e_9131_abf0_b768,    // asymptotic polynomial interval
        0x4012_7350_b881_2736,    // asymptotic polynomial interval
        0x4017_afb4_8dc9_6626,    // asymptotic polynomial interval
        0x4021_778a_191b_d685,    // asymptotic polynomial interval
        0x4024_a42b_163f_7a7d,    // hard rounding case
        0x4032_d6b0_99f5_5ea1,    // midpoint for a large negative exp argument
        25.0f64.to_bits(),        // separate-product cutoff
        0x4039_d975_52aa_68fa,    // wrap near the upper end of the fast path
        0x4039_db1b_b14e_15ca,    // upper end of the fast asymptotic path
        0x403a_8b12_fc6e_4892,    // normal to subnormal
        0x403a_8f7b_fbd1_5495,    // hard subnormal rounding case
        0x403b_39dc_41e4_8bfd,    // round-to-nearest underflow to zero
    ];
    let grid_bins = (2.0f64.to_bits() >> 47)..=(0x4039_db1b_b14e_15cau64 >> 47);
    // Edges and midpoints of the direct polynomial bins.
    let direct_bins = (16..=512)
        .map(|i| (f64::from(i) / 256.0).to_bits())
        .chain((128..=256).map(|i| (f64::from(i) / 64.0).to_bits()))
        .chain((512..=1280).map(|i| (f64::from(i) / 128.0).to_bits()));
    for center in boundaries
        .into_iter()
        .chain(grid_bins.map(|bin| bin << 47))
        .chain(direct_bins)
    {
        for offset in -2..=2 {
            let x = f64::from_bits(center.wrapping_add_signed(offset));
            let exact = Float::with_val(MPFR_PREC, x).erfc();
            for (mode, round) in [
                (FE_TONEAREST, Round::Nearest),
                (FE_DOWNWARD, Round::Down),
                (FE_UPWARD, Round::Up),
                (FE_TOWARDZERO, Round::Zero),
            ] {
                let got = with_rounding_mode(mode, || fastmaths::erfc(core::hint::black_box(x)));
                assert_eq!(
                    got.to_bits(),
                    exact.to_f64_round(round).to_bits(),
                    "erfc({x}) in rounding mode {mode:#x}"
                );
            }
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[test]
fn erfc_raises_underflow_only_for_tiny_results() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;

    for (bits, expected) in [
        (0x4039_d995_1ddf_7fb3, 0x20),
        (0x4039_db13_d61f_33f8, 0x20),
        (0x403a_8f7b_fbd1_5495, 0x30),
    ] {
        let x = f64::from_bits(bits);
        for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
            let (_, flags) =
                with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::erfc(black_box(x))));
            assert_eq!(flags, expected, "erfc({x}) in rounding mode {mode:#x}");
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[test]
fn logarithm_power_and_gamma_poles_raise_expected_flags() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;

    type Unary = fn(f64) -> f64;
    type PoleCase = (f64, f64, u32);
    let inf = f64::INFINITY;
    let invalid = 1;
    let divzero = 4;
    let cases: [(&str, Unary, &[PoleCase]); 6] = [
        (
            "ln",
            fastmaths::ln,
            &[(0.0, -inf, divzero), (-0.0, -inf, divzero)],
        ),
        (
            "log2",
            fastmaths::log2,
            &[(0.0, -inf, divzero), (-0.0, -inf, divzero)],
        ),
        (
            "log10",
            fastmaths::log10,
            &[(0.0, -inf, divzero), (-0.0, -inf, divzero)],
        ),
        (
            "log1p",
            fastmaths::log1p,
            &[(-1.0, -inf, divzero), (-0.0, -0.0, 0)],
        ),
        (
            "lgamma",
            fastmaths::lgamma,
            &[
                (-f64::MAX, inf, divzero),
                (-2.0, inf, divzero),
                (0.0, inf, divzero),
                (-0.0, inf, divzero),
                (-inf, inf, 0),
            ],
        ),
        (
            "tgamma",
            fastmaths::tgamma,
            &[
                (0.0, inf, divzero),
                (-0.0, -inf, divzero),
                (-2.0, f64::NAN, invalid),
                (-inf, f64::NAN, invalid),
            ],
        ),
    ];
    for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
        for (name, f, inputs) in cases {
            for &(x, expected, expected_flags) in inputs {
                let (got, flags) = with_rounding_mode(mode, || with_ieee_flags(|| f(black_box(x))));
                assert_bits_eq(got, expected, &format!("{name}({x}) in mode {mode:#x}"));
                assert_eq!(flags, expected_flags, "{name}({x}) in mode {mode:#x}");
            }
        }
        for (x, y, expected, expected_flags) in [
            (-0.0, -3.0, -inf, divzero),
            (-0.0, -4.0, inf, divzero),
            (0.0, -3.0, inf, divzero),
            (-0.0, -0.5, inf, divzero),
            (-0.0, -inf, inf, 0),
            (-0.0, 3.0, -0.0, 0),
        ] {
            let (got, flags) = with_rounding_mode(mode, || {
                with_ieee_flags(|| fastmaths::pow(black_box(x), black_box(y)))
            });
            assert_bits_eq(got, expected, &format!("pow({x}, {y}) in mode {mode:#x}"));
            assert_eq!(flags, expected_flags, "pow({x}, {y}) in mode {mode:#x}");
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn lgamma_rounds_near_overflow() {
    use core::hint::black_box;
    use rug::float::Round;

    for bits in 0x7f57_54d9_278b_51a5..=0x7f57_54d9_278b_51a9 {
        let x = f64::from_bits(bits);
        let reference = Float::with_val(MPFR_PREC, x).ln_gamma();
        for (mode, round) in [
            (FE_TONEAREST, Round::Nearest),
            (FE_DOWNWARD, Round::Down),
            (FE_UPWARD, Round::Up),
            (FE_TOWARDZERO, Round::Zero),
        ] {
            let got = with_rounding_mode(mode, || {
                let calculate = || fastmaths::lgamma(black_box(x));
                #[cfg(target_arch = "x86_64")]
                {
                    let (result, flags) = crate::math::test_fenv::with_ieee_flags(calculate);
                    let expected = if bits >= 0x7f57_54d9_278b_51a8 {
                        0x28
                    } else {
                        0x20
                    };
                    assert_eq!(flags, expected, "lgamma({x:e}) in mode {mode:#x}");
                    result
                }
                #[cfg(target_arch = "aarch64")]
                calculate()
            });
            assert_eq!(
                got.to_bits(),
                reference.to_f64_round(round).to_bits(),
                "lgamma({x:e}) in mode {mode:#x}"
            );
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[test]
fn logb_ilogb_raise_expected_flags() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;

    const INVALID: u32 = 1;
    const DIVBYZERO: u32 = 4;
    let inf = f64::INFINITY;
    let qnan = f64::from_bits(0xfff8_0000_0000_0123);
    let snan = f64::from_bits(0xfff0_0000_0000_0123);
    for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
        for (x, log, log_flags, ilog, ilog_flags) in [
            (0.0, -inf, DIVBYZERO, i32::MIN, INVALID),
            (-0.0, -inf, DIVBYZERO, i32::MIN, INVALID),
            (inf, inf, 0, i32::MAX, INVALID),
            (-inf, inf, 0, i32::MAX, INVALID),
            (qnan, qnan, 0, i32::MIN, INVALID),
            (snan, qnan, INVALID, i32::MIN, INVALID),
            (f64::from_bits(1), -1074.0, 0, -1074, 0),
            (-f64::MIN_POSITIVE, -1022.0, 0, -1022, 0),
            (1.0, 0.0, 0, 0, 0),
            (f64::MAX, 1023.0, 0, 1023, 0),
        ] {
            let (got, flags) =
                with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::logb(black_box(x))));
            assert_eq!(
                got.to_bits(),
                log.to_bits(),
                "logb({x:e}) in mode {mode:#x}"
            );
            assert_eq!(flags, log_flags, "logb({x:e}) in mode {mode:#x}");
            let (got, flags) =
                with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::ilogb(black_box(x))));
            assert_eq!(got, ilog, "ilogb({x:e}) in mode {mode:#x}");
            assert_eq!(flags, ilog_flags, "ilogb({x:e}) in mode {mode:#x}");
        }
    }
}

#[test]
fn integer_rounding_raises_expected_flags() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;

    const INVALID: u32 = 1;
    #[cfg(target_arch = "x86_64")]
    const INEXACT: u32 = 32;
    #[cfg(target_arch = "aarch64")]
    const INEXACT: u32 = 16;
    type ToInt = fn(f64) -> i64;
    let fns: [(&str, ToInt, bool); 4] = [
        ("lrint", fastmaths::lrint, false),
        ("llrint", fastmaths::llrint, false),
        ("lround", fastmaths::lround, true),
        ("llround", fastmaths::llround, true),
    ];
    let two63 = pow2(63);
    for (i, mode) in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO]
        .into_iter()
        .enumerate()
    {
        for (name, f, ties_away) in fns {
            let run = |x| with_rounding_mode(mode, || with_ieee_flags(|| f(black_box(x))));
            for (x, rounded, away) in [
                (f64::from_bits(1), [0, 0, 1, 0], 0),
                (-f64::from_bits(1), [0, -1, 0, 0], 0),
                (0.5f64.next_down(), [0, 0, 1, 0], 0),
                (-0.5, [0, -1, 0, 0], -1),
                (2.5, [2, 2, 3, 2], 3),
                (-2.5, [-2, -3, -2, -2], -3),
            ] {
                let expected = if ties_away { away } else { rounded[i] };
                let flags = if ties_away && cfg!(target_arch = "x86_64") {
                    0
                } else {
                    INEXACT
                };
                assert_eq!(run(x), (expected, flags), "{name}({x:e}) in mode {mode:#x}");
            }
            for x in [0.0, -0.0, -two63, two63.next_down()] {
                assert_eq!(run(x), (x as i64, 0), "{name}({x:e}) in mode {mode:#x}");
            }
            for x in [
                two63,
                (-two63).next_down(),
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::NAN,
                f64::from_bits(0x7ff0_0000_0000_0042),
            ] {
                let expected = clamp_f64_to_i64(x);
                assert_eq!(
                    run(x),
                    (expected, INVALID),
                    "{name}({x:e}) in mode {mode:#x}"
                );
            }
        }
    }
}

/// cbrt of an exact cube n^3 2^3k is exactly n 2^k in every rounding
/// mode, with no IEEE exceptions (checked on x86_64).
#[test]
fn cbrt_of_exact_cubes_is_exact_in_every_mode() {
    use core::hint::black_box;
    for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
        let bad = with_rounding_mode(mode, || {
            let mut bad = Vec::new();
            for k in [-358, -340, -100, -1, 0, 1, 7, 100, 300] {
                for n in 1u32..4096 {
                    let root = f64::from(n) * pow2(k);
                    // n^3 < 2^36: exact, and so is the scaling.
                    let cube = u64::from(n).pow(3) as f64 * pow2(3 * k);
                    for (x, want) in [(cube, root), (-cube, -root)] {
                        #[cfg(target_arch = "x86_64")]
                        let (got, flags) = crate::math::test_fenv::with_ieee_flags(|| {
                            fastmaths::cbrt(black_box(x))
                        });
                        #[cfg(not(target_arch = "x86_64"))]
                        let (got, flags) = (fastmaths::cbrt(black_box(x)), 0);
                        if got.to_bits() != want.to_bits() || flags != 0 {
                            bad.push((x, got, flags));
                        }
                    }
                }
            }
            bad
        });
        let mut bad: Vec<String> = bad
            .iter()
            .map(|(x, got, flags)| format!("cbrt({x:e}) = {got:e} (flags {flags:#x})"))
            .collect();
        bad.truncate(20);
        assert!(bad.is_empty(), "mode {mode:#x}:\n{}", bad.join("\n"));
    }
    // The smallest subnormal: 2^-1074 = (2^-358)^3.
    let got = with_rounding_mode(FE_DOWNWARD, || {
        fastmaths::cbrt(black_box(f64::from_bits(1)))
    });
    assert_eq!(got, pow2(-358));
}

/// log2(2^k) is exactly k, raising no flags (x86_64), in every rounding
/// mode for every k in [-1074, 1023] (log2(1) = +0); log10(1) and ln(1)
/// are +0 too.
#[test]
fn logs_of_exact_powers_in_every_mode() {
    use core::hint::black_box;
    for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
        let bad = with_rounding_mode(mode, || {
            let mut bad = Vec::new();
            for k in -1074..=1023 {
                let x = pow2(k);
                #[cfg(target_arch = "x86_64")]
                let (got, flags) =
                    crate::math::test_fenv::with_ieee_flags(|| fastmaths::log2(black_box(x)));
                #[cfg(not(target_arch = "x86_64"))]
                let (got, flags) = (fastmaths::log2(black_box(x)), 0);
                if got.to_bits() != f64::from(k).to_bits() || flags != 0 {
                    bad.push((k, got, flags));
                }
            }
            bad
        });
        let mut bad: Vec<String> = bad
            .iter()
            .map(|(k, got, fl)| format!("log2(2^{k}) = {got:e} (flags {fl:#x})"))
            .collect();
        bad.truncate(20);
        assert!(bad.is_empty(), "mode {mode:#x}:\n{}", bad.join("\n"));
        let (l10, ln) = with_rounding_mode(mode, || {
            (
                fastmaths::log10(black_box(1.0)),
                fastmaths::ln(black_box(1.0)),
            )
        });
        assert_eq!(l10.to_bits(), 0, "log10(1) in mode {mode:#x}");
        assert_eq!(ln.to_bits(), 0, "ln(1) in mode {mode:#x}");
    }
}

#[test]
fn exact_decimal_powers_in_every_mode() {
    use core::hint::black_box;
    for n in 0..=22 {
        let power = 10u128.pow(n) as f64;
        let n = f64::from(n);
        for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
            with_rounding_mode(mode, || {
                for (name, f, arg, expected) in [
                    ("exp10", fastmaths::exp10 as fn(f64) -> f64, n, power),
                    ("log10", fastmaths::log10, power, n),
                ] {
                    #[cfg(target_arch = "x86_64")]
                    let (got, flags) =
                        crate::math::test_fenv::with_ieee_flags(|| f(black_box(arg)));
                    #[cfg(not(target_arch = "x86_64"))]
                    let (got, flags) = (f(black_box(arg)), 0);
                    assert_eq!(
                        got.to_bits(),
                        expected.to_bits(),
                        "{name}({arg:e}) in {mode:#x}"
                    );
                    assert_eq!(flags, 0, "{name}({arg:e}) in {mode:#x}");
                }
            });
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn directed_rounding_at_exponential_range_boundaries() {
    use core::hint::black_box;
    use rug::float::Round;

    type Case = (
        &'static str,
        fn(f64) -> f64,
        fn(Float) -> Float,
        &'static [f64],
    );
    let cases: [Case; 3] = [
        (
            "exp",
            fastmaths::exp,
            Float::exp,
            &[
                -745.133_219_101_941_1,
                -708.396_418_532_264_1,
                -600.0,
                -core::f64::consts::LN_2,
                core::f64::consts::LN_2,
                600.0,
                709.782_712_893_384,
            ],
        ),
        (
            "exp2",
            fastmaths::exp2,
            Float::exp2,
            &[-1075.0, -1074.0, -1022.0, -1.0, 1.0, 1024.0],
        ),
        (
            "exp10",
            fastmaths::exp10,
            Float::exp10,
            &[
                -350.0,
                -323.306_215_343_115_8,
                -307.652_655_568_588_8,
                1.0,
                22.0,
                308.254_715_559_916_75,
            ],
        ),
    ];
    for (name, function, reference, centers) in cases {
        for &center in centers {
            for offset in -32..=32 {
                let x = f64::from_bits(center.to_bits().wrapping_add_signed(offset));
                let expected = reference(Float::with_val(MPFR_PREC, x));
                for (mode, round) in [
                    (FE_DOWNWARD, Round::Down),
                    (FE_UPWARD, Round::Up),
                    (FE_TOWARDZERO, Round::Zero),
                ] {
                    let actual = with_rounding_mode(mode, || function(black_box(x)));
                    assert_eq!(
                        actual.to_bits(),
                        expected.to_f64_round(round).to_bits(),
                        "{name}({x:e}) in {mode:#x}"
                    );
                }
            }
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn directed_rounding_preserves_hyperbolic_signs_and_tiny_results() {
    use core::hint::black_box;
    use rug::float::Round;

    let tiny = pow2(-60);
    for (mode, round) in [
        (FE_DOWNWARD, Round::Down),
        (FE_UPWARD, Round::Up),
        (FE_TOWARDZERO, Round::Zero),
    ] {
        for x in [-710.0, -25.0, -2.0, -tiny, tiny] {
            let want = Float::with_val(MPFR_PREC, x).sinh().to_f64_round(round);
            let got = with_rounding_mode(mode, || fastmaths::sinh(black_box(x)));
            assert_eq!(got.to_bits(), want.to_bits(), "sinh({x:e}) in {mode:#x}");
        }
        let want = Float::with_val(MPFR_PREC, tiny).cosh().to_f64_round(round);
        let got = with_rounding_mode(mode, || fastmaths::cosh(black_box(tiny)));
        assert_eq!(got.to_bits(), want.to_bits(), "cosh({tiny:e}) in {mode:#x}");
    }
}

/// Results beyond the range round in the current mode: an overflow to
/// ±DBL_MAX where the mode rounds toward zero, else ±inf; a nonzero
/// result below the subnormals to ±2^-1074 where it rounds away from
/// zero, else ±0 (and -2^-1075 exactly, a tie, to -0 in nearest).
#[test]
fn overflow_and_underflow_round_in_the_current_mode() {
    use core::hint::black_box;
    let tiny = f64::from_bits(1);
    let want = |mode: i32, negative: bool, overflow: bool| -> f64 {
        // Toward zero for this sign?
        let to_zero = mode == FE_TOWARDZERO
            || (mode == FE_DOWNWARD && !negative)
            || (mode == FE_UPWARD && negative);
        let v = match (overflow, to_zero, mode == FE_TONEAREST) {
            (true, true, _) => f64::MAX,
            (true, false, _) => f64::INFINITY,
            (false, false, false) => tiny,
            (false, _, _) => 0.0,
        };
        if negative { -v } else { v }
    };
    type Case = (&'static str, fn(f64, f64) -> f64, f64, f64, bool, bool);
    let cases: [Case; 25] = [
        ("exp", |x, _| fastmaths::exp(x), 709.79, 0.0, false, true),
        ("exp", |x, _| fastmaths::exp(x), 1000.0, 0.0, false, true),
        ("exp2", |x, _| fastmaths::exp2(x), 1100.0, 0.0, false, true),
        ("exp10", |x, _| fastmaths::exp10(x), 400.0, 0.0, false, true),
        (
            "expm1",
            |x, _| fastmaths::expm1(x),
            1000.0,
            0.0,
            false,
            true,
        ),
        ("pow", fastmaths::pow, 10.0, 400.0, false, true),
        ("pow", fastmaths::pow, -2.0, 1025.0, true, true),
        ("sinh", |x, _| fastmaths::sinh(x), 711.0, 0.0, false, true),
        ("sinh", |x, _| fastmaths::sinh(x), -711.0, 0.0, true, true),
        ("cosh", |x, _| fastmaths::cosh(x), 1e10, 0.0, false, true),
        ("cosh", |x, _| fastmaths::cosh(x), -711.0, 0.0, false, true),
        (
            "tgamma",
            |x, _| fastmaths::tgamma(x),
            172.0,
            0.0,
            false,
            true,
        ),
        (
            "lgamma",
            |x, _| fastmaths::lgamma(x),
            1e306,
            0.0,
            false,
            true,
        ),
        (
            "scalbln",
            |x, _| fastmaths::scalbln(x, 2_147_483_648),
            1.0,
            0.0,
            false,
            true,
        ),
        (
            "scalbln",
            |x, _| fastmaths::scalbln(x, 2_147_483_648),
            -1.0,
            0.0,
            true,
            true,
        ),
        ("exp", |x, _| fastmaths::exp(x), -1000.0, 0.0, false, false),
        (
            "exp2",
            |x, _| fastmaths::exp2(x),
            -1100.0,
            0.0,
            false,
            false,
        ),
        (
            "exp10",
            |x, _| fastmaths::exp10(x),
            -400.0,
            0.0,
            false,
            false,
        ),
        ("pow", fastmaths::pow, 10.0, -400.0, false, false),
        ("pow", fastmaths::pow, -2.0, -1075.0, true, false),
        (
            "tgamma",
            |x, _| fastmaths::tgamma(x),
            -185.5,
            0.0,
            false,
            false,
        ),
        (
            "tgamma",
            |x, _| fastmaths::tgamma(x),
            -184.5,
            0.0,
            true,
            false,
        ),
        (
            "scalbln",
            |x, _| fastmaths::scalbln(x, -2_147_483_649),
            1.0,
            0.0,
            false,
            false,
        ),
        (
            "scalbln",
            |x, _| fastmaths::scalbln(x, -2_147_483_649),
            -1.0,
            0.0,
            true,
            false,
        ),
        (
            "ldexp",
            |x, _| fastmaths::ldexp(x, -1076),
            1.0,
            0.0,
            false,
            false,
        ),
    ];
    let mut bad = Vec::new();
    for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
        for (name, f, x, y, negative, overflow) in cases {
            let got = with_rounding_mode(mode, || f(black_box(x), black_box(y)));
            let w = want(mode, negative, overflow);
            if got.to_bits() != w.to_bits() {
                bad.push(format!(
                    "{name}({x:e}, {y:e}) in mode {mode:#x}: {got:e}, want {w:e}"
                ));
            }
        }
        // expm1 of a large negative x: -1 + tiny.
        let got = with_rounding_mode(mode, || fastmaths::expm1(black_box(-1000.0)));
        let w = if mode == FE_UPWARD || mode == FE_TOWARDZERO {
            f64::from_bits(0xbfef_ffff_ffff_ffff)
        } else {
            -1.0
        };
        if got.to_bits() != w.to_bits() {
            bad.push(format!(
                "expm1(-1000) in mode {mode:#x}: {got:e}, want {w:e}"
            ));
        }
    }
    assert!(bad.is_empty(), "out-of-range results:\n{}", bad.join("\n"));
}

/// sinh on (0.8, 1) in the directed modes, where the result was 1.4 ULP
/// off. Check the true error against MPFR.
#[cfg(feature = "mpfr")]
#[test]
fn sinh_directed_rounding_below_one() {
    use core::hint::black_box;
    let mut xs = vec![
        (f64::from_bits(0xbfe9_b134_d16d_f990), Some(FE_TOWARDZERO)),
        (f64::from_bits(0x3feb_871e_b5fd_8c9e), Some(FE_DOWNWARD)),
        (f64::from_bits(0x3fec_1472_5d4f_3c01), Some(FE_UPWARD)),
    ];
    let mut state = 0x7369_6e68_0000_0001u64;
    for _ in 0..1500 {
        let x = rand_range(&mut state, 0.8, 1.0);
        xs.push((if rand_u64(&mut state) & 1 == 0 { x } else { -x }, None));
    }
    let mut bad = Vec::new();
    for (x, only) in xs {
        let want = mpfr_sinh(x);
        for mode in DIRECTED_MODES {
            if only.is_some_and(|m| m != mode) {
                continue;
            }
            let got = with_rounding_mode(mode, || fastmaths::sinh(black_box(x)));
            if !want.within(got, 1.0) {
                let err = want.error(got);
                bad.push(format!("sinh({x:e}) in mode {mode:#x}: error {err:.4} ULP"));
            }
        }
    }
    bad.truncate(20);
    assert!(bad.is_empty(), "sinh directed:\n{}", bad.join("\n"));
}

#[test]
fn cosh_rounds_close_to_a_directed_boundary() {
    // MPFR. The double-double approximation alone picked the second
    // successor for FE_UPWARD.
    let x = f64::from_bits(0x3fd6_b358_90f4_1749);
    let lo = 0x3ff1_045e_e0ac_481f;
    let hi = 0x3ff1_045e_e0ac_4820;
    for (mode, want) in [
        (FE_TONEAREST, hi),
        (FE_DOWNWARD, lo),
        (FE_UPWARD, hi),
        (FE_TOWARDZERO, lo),
    ] {
        let got = with_rounding_mode(mode, || fastmaths::cosh(core::hint::black_box(x)));
        assert_eq!(got.to_bits(), want, "cosh({x:e}) mode {mode:#x}");
    }
}

#[test]
fn atanh_rounds_with_its_sign() {
    // The directed MPFR neighbors for a negative input in the log path.
    let x = f64::from_bits(0xbfd8_4496_4f3f_fdd8);
    let down = 0xbfd9_8aff_f897_10d1;
    let up = 0xbfd9_8aff_f897_10d0;
    for (mode, want) in [
        (FE_TONEAREST, up),
        (FE_DOWNWARD, down),
        (FE_UPWARD, up),
        (FE_TOWARDZERO, up),
    ] {
        let got = with_rounding_mode(mode, || fastmaths::atanh(core::hint::black_box(x)));
        assert_eq!(got.to_bits(), want, "atanh({x:e}) mode {mode:#x}");
    }
}

#[test]
fn tgamma_half_rounds_sqrt_pi_in_the_current_mode() {
    let modes = [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO];
    let lower = 0x3ffc_5bf8_91b4_ef6a;
    let upper = 0x3ffc_5bf8_91b4_ef6b;
    for (mode, want) in modes.into_iter().zip([upper, lower, upper, lower]) {
        let run = || fastmaths::tgamma(core::hint::black_box(0.5));
        #[cfg(target_arch = "x86_64")]
        let (got, flags) =
            with_rounding_mode(mode, || crate::math::test_fenv::with_ieee_flags(run));
        #[cfg(target_arch = "aarch64")]
        let got = with_rounding_mode(mode, run);
        assert_eq!(got.to_bits(), want, "rounding mode {mode:#x}");
        #[cfg(target_arch = "x86_64")]
        assert_eq!(flags, 32, "rounding mode {mode:#x}");
    }
}

#[test]
fn tgamma_reflection_rounds_at_underflow() {
    use core::hint::black_box;

    let modes = [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO];
    let sign = (-0.0f64).to_bits();
    for (x, expected) in [
        (-178.125, [sign, sign | 1, sign, sign]),
        (-182.25, [sign, sign | 1, sign, sign]),
        (-183.75, [0, 0, 1, 0]),
    ] {
        for (mode, want) in modes.into_iter().zip(expected) {
            let run = || fastmaths::tgamma(black_box(x));
            #[cfg(target_arch = "x86_64")]
            let (got, flags) =
                with_rounding_mode(mode, || crate::math::test_fenv::with_ieee_flags(run));
            #[cfg(target_arch = "aarch64")]
            let got = with_rounding_mode(mode, run);
            assert_eq!(got.to_bits(), want, "tgamma({x:e}) mode {mode:#x}");
            #[cfg(target_arch = "x86_64")]
            assert_eq!(flags, 16 | 32, "tgamma({x:e}) mode {mode:#x}");
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn tgamma_rounds_close_to_directed_boundaries() {
    use core::hint::black_box;
    use rug::float::Round;

    for bits in [
        0x4039_d8b0_2157_2d70,
        0x4051_cfff_ffff_ff8b,
        0xc065_3757_61f8_a509,
        0xc064_aace_640a_2297,
        0xc066_2bb0_e9d6_0b4c,
        0xb920_0000_0000_0000,
        0x3910_0000_0000_0000,
        0x3900_0000_0000_0000,
        0xb900_0000_0000_0000,
    ] {
        let x = f64::from_bits(bits);
        let want = Float::with_val(MPFR_PREC, x).gamma();
        for (mode, round) in [
            (FE_DOWNWARD, Round::Down),
            (FE_UPWARD, Round::Up),
            (FE_TOWARDZERO, Round::Zero),
        ] {
            let got = with_rounding_mode(mode, || fastmaths::tgamma(black_box(x)));
            assert_eq!(
                got.to_bits(),
                want.to_f64_round(round).to_bits(),
                "tgamma({x:e}), mode {mode:#x}",
            );
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn pow_rounds_close_to_directed_boundaries() {
    use core::hint::black_box;
    use rug::float::Round;

    for (xb, yb) in [
        (0xbfff_d422_ec4c_59e9, 0xc083_d800_0000_0000),
        (0x3fe0_ff96_8b3d_f12a, 0x4091_6c00_dba5_05e6),
        (0x3fde_b8cf_78f8_5bf4, 0x4050_f566_920d_2e76),
    ] {
        let x = f64::from_bits(xb);
        let y = f64::from_bits(yb);
        let want = Float::with_val(MPFR_PREC, x).pow(y);
        for (mode, round) in [
            (FE_DOWNWARD, Round::Down),
            (FE_UPWARD, Round::Up),
            (FE_TOWARDZERO, Round::Zero),
        ] {
            let got = with_rounding_mode(mode, || fastmaths::pow(black_box(x), black_box(y)));
            assert_eq!(
                got.to_bits(),
                want.to_f64_round(round).to_bits(),
                "pow({xb:#018x}, {yb:#018x}), mode {mode:#x}",
            );
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[test]
fn pow_raises_range_flags_in_every_mode() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;

    let modes = [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO];
    let tiny = f64::from_bits(1);
    let max = f64::MAX;
    let inf = f64::INFINITY;
    let overflow = 8 | 32;
    let underflow = 16 | 32;
    for (x, y, expected, flags) in [
        (2.0, 1024.0, [inf, max, inf, max], overflow),
        (-2.0, 1025.0, [-inf, -inf, -max, -max], overflow),
        (2.0, -1075.0, [0.0, 0.0, tiny, 0.0], underflow),
        (-2.0, -1075.0, [-0.0, -tiny, -0.0, -0.0], underflow),
        (2.0, -1074.0, [tiny; 4], 0),
    ] {
        for (mode, want) in modes.into_iter().zip(expected) {
            let (got, observed) = with_rounding_mode(mode, || {
                with_ieee_flags(|| fastmaths::pow(black_box(x), black_box(y)))
            });
            assert_eq!(
                got.to_bits(),
                want.to_bits(),
                "pow({x}, {y}) mode {mode:#x}"
            );
            assert_eq!(observed, flags, "pow({x}, {y}) mode {mode:#x}");
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn tanh_directed_rounding_audit_regressions() {
    use core::hint::black_box;
    use rug::float::Round;

    // Audit F2 reproducer: ~2^-14 in FE_UPWARD previously erred by 1.500 ULP.
    let repro = f64::from_bits(0x3f10_001c_ca98_fec4);
    for x in [repro, -repro] {
        let want = Float::with_val(MPFR_PREC, x).tanh();
        for (mode, round) in [
            (FE_TONEAREST, Round::Nearest),
            (FE_DOWNWARD, Round::Down),
            (FE_UPWARD, Round::Up),
            (FE_TOWARDZERO, Round::Zero),
        ] {
            let got = with_rounding_mode(mode, || fastmaths::tanh(black_box(x)));
            assert_eq!(
                got.to_bits(),
                want.to_f64_round(round).to_bits(),
                "tanh({:#018x}) mode {mode:#x}",
                x.to_bits()
            );
        }
    }

    // Sweep both tiny/medium series region [2^-55, 2^-13) and exp-reduction
    // region [0.25, 19.06) in all 4 rounding modes against MPFR.
    let mut xs = vec![
        pow2(-55),
        pow2(-27).next_down(),
        pow2(-27),
        pow2(-27).next_up(),
        pow2(-13).next_down(),
        pow2(-13),
        pow2(-13).next_up(),
        0.25f64.next_down(),
        0.25,
        0.25f64.next_up(),
        0.5,
        1.0,
        19.06,
    ];
    let mut state = 0x7461_6e68_f200_0001u64;
    for _ in 0..800 {
        let u = rand_f64_unit(&mut state);
        xs.push(pow2(-55) * pow2(42).powf(u));
        let v = rand_f64_unit(&mut state);
        xs.push(0.25 + v * 18.85);
    }
    for mag in xs {
        for x in [mag, -mag] {
            let want = mpfr_tanh(x);
            for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
                let got = with_rounding_mode(mode, || fastmaths::tanh(black_box(x)));
                assert!(
                    want.within(got, 1.0),
                    "tanh({:#018x}) mode {mode:#x}: err {:.4} ULP",
                    x.to_bits(),
                    want.error(got)
                );
            }
        }
    }
}

#[test]
fn exp2_and_exp10_subnormal_underflow_flags() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;

    #[cfg(target_arch = "x86_64")]
    let (underflow, inexact) = (1 << 4, 1 << 5);
    #[cfg(target_arch = "aarch64")]
    let (underflow, inexact) = (1 << 3, 1 << 4);

    for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
        for x in [-1023.0, -1074.0] {
            let (got, flags) =
                with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::exp2(black_box(x))));
            assert_eq!(got, pow2(x as i32), "exp2({x}) mode {mode:#x}");
            assert_eq!(flags, 0, "exp2({x}) mode {mode:#x} exact flags");
        }
        for x in [-1023.5, -1_074.999_999_999_999_8, -1100.0] {
            let (_, flags) =
                with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::exp2(black_box(x))));
            assert_eq!(
                flags,
                underflow | inexact,
                "exp2({x:e}) mode {mode:#x} flags"
            );
        }
        for x in [
            -310.0,
            f64::from_bits(0xc074_39b7_46e3_6b52), // just above RN threshold 2^-1075
            f64::from_bits(0xc074_39b7_46e3_6b53), // largest f64 with 10^x < 2^-1075
            -330.0,
            -349.0,
        ] {
            let (_, flags) =
                with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::exp10(black_box(x))));
            assert_eq!(
                flags,
                underflow | inexact,
                "exp10({x:e}) mode {mode:#x} flags"
            );
        }
    }
}

#[test]
fn constant_folded_directed_rounding_asin_and_erf() {
    use crate::math::test_fenv::with_ieee_flags;

    #[cfg(target_arch = "x86_64")]
    let inexact = 1 << 5;
    #[cfg(target_arch = "aarch64")]
    let inexact = 1 << 4;

    // Deliberately pass literal constants WITHOUT black_box to catch
    // compile-time constant folding of rounding-sensitive expressions.
    let pio2_lo = FRAC_PI_2;
    let pio2_hi = FRAC_PI_2.next_up();
    let one_lo = 1.0f64.next_down();
    for (mode, asin_pos, asin_neg, erf_pos, erf_neg) in [
        (FE_TONEAREST, pio2_lo, -pio2_lo, 1.0, -1.0),
        (FE_DOWNWARD, pio2_lo, -pio2_hi, one_lo, -1.0),
        (FE_UPWARD, pio2_hi, -pio2_lo, 1.0, -one_lo),
        (FE_TOWARDZERO, pio2_lo, -pio2_lo, one_lo, -one_lo),
    ] {
        let (ap, f1) = with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::asin(1.0)));
        let (an, f2) = with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::asin(-1.0)));
        let (ep, f3) = with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::erf(10.0)));
        let (en, f4) = with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::erf(-10.0)));
        assert_eq!(ap.to_bits(), asin_pos.to_bits(), "asin(1.0) mode {mode:#x}");
        assert_eq!(
            an.to_bits(),
            asin_neg.to_bits(),
            "asin(-1.0) mode {mode:#x}"
        );
        assert_eq!(ep.to_bits(), erf_pos.to_bits(), "erf(10.0) mode {mode:#x}");
        assert_eq!(en.to_bits(), erf_neg.to_bits(), "erf(-10.0) mode {mode:#x}");
        assert_eq!(f1, inexact, "asin(1.0) flags mode {mode:#x}");
        assert_eq!(f2, inexact, "asin(-1.0) flags mode {mode:#x}");
        assert_eq!(f3, inexact, "erf(10.0) flags mode {mode:#x}");
        assert_eq!(f4, inexact, "erf(-10.0) flags mode {mode:#x}");
    }
}

/// glibc returns `sin(x) = tan(x) = x` and `cos(x) = 1` for tiny normal `x`
/// in round-to-nearest without raising any flag; so must we (the rounding
/// mode is read without arithmetic that would raise INEXACT).
#[test]
fn trig_tiny_normal_raises_no_flags_to_nearest() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;

    for x in [
        1e-300,
        -1e-300,
        1e-20,
        -1e-20,
        f64::MIN_POSITIVE,
        1e-9,
        -1e-9,
    ] {
        let (s, fs) = with_ieee_flags(|| fastmaths::sin(black_box(x)));
        let (t, ft) = with_ieee_flags(|| fastmaths::tan(black_box(x)));
        let ((ss, sc), fsc) = with_ieee_flags(|| fastmaths::sincos(black_box(x)));
        assert_eq!((s.to_bits(), fs), (x.to_bits(), 0), "sin({x:e})");
        assert_eq!((t.to_bits(), ft), (x.to_bits(), 0), "tan({x:e})");
        assert_eq!((ss.to_bits(), fsc), (x.to_bits(), 0), "sincos({x:e}).0");
        assert_eq!(sc, 1.0, "sincos({x:e}).1");
        if x.abs() < 1e-8 {
            let (c, fc) = with_ieee_flags(|| fastmaths::cos(black_box(x)));
            assert_eq!((c, fc), (1.0, 0), "cos({x:e})");
        }
    }
}

#[test]
fn trig_subnormal_raises_underflow_and_inexact() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;

    #[cfg(target_arch = "x86_64")]
    let (underflow, inexact) = (1 << 4, 1 << 5);
    #[cfg(target_arch = "aarch64")]
    let (underflow, inexact) = (1 << 3, 1 << 4);

    let subs = [
        f64::from_bits(1),
        -f64::from_bits(1),
        f64::from_bits(0x000f_ffff_ffff_ffff),
        -f64::from_bits(0x000f_ffff_ffff_ffff),
    ];
    for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
        for z in [0.0, -0.0] {
            let (s, fs) =
                with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::sin(black_box(z))));
            let (t, ft) =
                with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::tan(black_box(z))));
            let ((sc_s, sc_c), fsc) =
                with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::sincos(black_box(z))));
            assert_eq!(s.to_bits(), z.to_bits());
            assert_eq!(t.to_bits(), z.to_bits());
            assert_eq!(sc_s.to_bits(), z.to_bits());
            assert_eq!(sc_c.to_bits(), 1.0f64.to_bits());
            assert_eq!(fs, 0);
            assert_eq!(ft, 0);
            assert_eq!(fsc, 0);
        }
        for x in subs {
            let (s, fs) =
                with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::sin(black_box(x))));
            let (t, ft) =
                with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::tan(black_box(x))));
            let ((sc_s, sc_c), fsc) =
                with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::sincos(black_box(x))));
            let exp_s = match (mode, x > 0.0) {
                (FE_DOWNWARD, true) | (FE_TOWARDZERO, true) => x.next_down(),
                (FE_UPWARD, false) | (FE_TOWARDZERO, false) => x.next_up(),
                _ => x,
            };
            let exp_t = match (mode, x > 0.0) {
                (FE_UPWARD, true) => x.next_up(),
                (FE_DOWNWARD, false) => x.next_down(),
                _ => x,
            };
            let exp_c = match mode {
                FE_DOWNWARD | FE_TOWARDZERO => 1.0f64.next_down(),
                _ => 1.0,
            };
            assert_eq!(s.to_bits(), exp_s.to_bits(), "sin({x:e}) mode {mode:#x}");
            assert_eq!(t.to_bits(), exp_t.to_bits(), "tan({x:e}) mode {mode:#x}");
            assert_eq!(
                sc_s.to_bits(),
                exp_s.to_bits(),
                "sincos.0({x:e}) mode {mode:#x}"
            );
            assert_eq!(
                sc_c.to_bits(),
                exp_c.to_bits(),
                "sincos.1({x:e}) mode {mode:#x}"
            );
            assert_eq!(fs, underflow | inexact, "sin({x:e}) flags mode {mode:#x}");
            assert_eq!(ft, underflow | inexact, "tan({x:e}) flags mode {mode:#x}");
            assert_eq!(
                fsc,
                underflow | inexact,
                "sincos({x:e}) flags mode {mode:#x}"
            );
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn directed_rounding_fdim_and_remquo() {
    use core::hint::black_box;
    use rug::float::Round;

    let fdim_cases = [
        (1.0, 2.0),
        (2.0, 1.0),
        (1.0, f64::from_bits(1)),
        (f64::MAX, -f64::MAX),
        (-f64::MAX, f64::MAX),
        (5.3, 2.1),
        (-2.1, -5.3),
        (1e-308, -1e-308),
        (0.0, -0.0),
        (-0.0, 0.0),
    ];
    for (mode, round) in [
        (FE_TONEAREST, Round::Nearest),
        (FE_DOWNWARD, Round::Down),
        (FE_UPWARD, Round::Up),
        (FE_TOWARDZERO, Round::Zero),
    ] {
        for &(x, y) in &fdim_cases {
            let got = with_rounding_mode(mode, || fastmaths::fdim(black_box(x), black_box(y)));
            let expected = if x > y {
                let mut diff = Float::with_val(2400, x);
                diff -= Float::with_val(2400, y);
                diff.to_f64_round(round)
            } else {
                0.0
            };
            assert_eq!(
                got.to_bits(),
                expected.to_bits(),
                "fdim({x:e}, {y:e}) mode {mode:#x}"
            );
        }
        for &(x, y) in &remquo_inputs() {
            if !x.is_finite() || !y.is_finite() || y == 0.0 {
                continue;
            }
            let (got_r, got_q) =
                with_rounding_mode(mode, || fastmaths::remquo(black_box(x), black_box(y)));
            let (exp_r, exp_q) = remquo_reference(x, y);
            assert_bits_eq(
                got_r,
                exp_r,
                &format!("remquo({x:e}, {y:e}) mode {mode:#x}"),
            );
            assert_eq!(got_q, exp_q, "remquo({x:e}, {y:e}) quotient mode {mode:#x}");
        }
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn directed_rounding_and_flags_bessel_and_lgamma_r() {
    use crate::math::test_fenv::{
        DIVBYZERO, INEXACT, INVALID, OVERFLOW, UNDERFLOW, with_ieee_flags,
    };
    use core::hint::black_box;

    let xs = [
        1e-30,
        1e-10,
        0.5,
        0.8935769662791675,
        1.5,
        2.197141326031017,
        2.404825557695773,
        5.5,
        25.0,
        42.0,
        100.5,
        1e8,
        f64::MAX,
    ];
    type Case = (&'static str, fn(f64) -> f64, fn(f64) -> Reference, bool);
    let funcs: [Case; 4] = [
        ("j0", fastmaths::j0, mpfr_j0, true),
        ("j1", fastmaths::j1, mpfr_j1, true),
        ("y0", fastmaths::y0, mpfr_y0, false),
        ("y1", fastmaths::y1, mpfr_y1, false),
    ];
    for &(mode, round) in &MPFR_MODES {
        for (name, f, mp, both_signs) in funcs {
            for &x in &xs {
                for &sx in &[x, -x][..if both_signs { 2 } else { 1 }] {
                    let got = with_rounding_mode(mode, || f(black_box(sx)));
                    let want = mp(sx).rounded(round);
                    assert_eq!(
                        got.to_bits(),
                        want.to_bits(),
                        "{name}({sx:e}) mode {mode:#x}"
                    );
                }
            }
        }
        for n in [-5, -1, 0, 1, 2, 7] {
            for &x in &[0.3, 1.5, 5.5, 12.0] {
                for sx in [x, -x] {
                    let got = with_rounding_mode(mode, || fastmaths::jn(n, black_box(sx)));
                    let want = mpfr_jn(n, sx).rounded(round);
                    assert_eq!(
                        got.to_bits(),
                        want.to_bits(),
                        "jn({n}, {sx:e}) mode {mode:#x}"
                    );
                }
                let got = with_rounding_mode(mode, || fastmaths::yn(n, black_box(x)));
                let want = mpfr_yn(n, x).rounded(round);
                assert_eq!(
                    got.to_bits(),
                    want.to_bits(),
                    "yn({n}, {x:e}) mode {mode:#x}"
                );
            }
        }
        // lgamma_r directed rounding + signgam
        for &x in &[-5.5, -2.5, -1.5, -0.5, 0.5, 1.5, 3.5, 12.25] {
            let (got_v, got_s) = with_rounding_mode(mode, || fastmaths::lgamma_r(black_box(x)));
            let mut f = Float::with_val(MPFR_PREC, x);
            let (sign_ord, dir) = f.ln_abs_gamma_round(round);
            let exp_v = Reference::new(f, dir).rounded(round);
            let exp_s = if sign_ord == core::cmp::Ordering::Less {
                -1
            } else {
                1
            };
            assert_eq!(got_s, exp_s, "lgamma_r({x:e}) sign mode {mode:#x}");
            assert_eq!(
                got_v.to_bits(),
                exp_v.to_bits(),
                "lgamma_r({x:e}) value mode {mode:#x}"
            );
        }
    }

    // IEEE 754 exception flags for Bessel and lgamma_r
    let (_, fy0_0) = with_ieee_flags(|| fastmaths::y0(black_box(0.0)));
    assert_eq!(fy0_0, DIVBYZERO, "y0(0.0)");
    let (_, fy1_0) = with_ieee_flags(|| fastmaths::y1(black_box(0.0)));
    assert_eq!(fy1_0, DIVBYZERO, "y1(0.0)");
    let (_, fyn_0) = with_ieee_flags(|| fastmaths::yn(-3, black_box(0.0)));
    assert_eq!(fyn_0, DIVBYZERO, "yn(-3, 0.0)");
    let (_, fy0_neg) = with_ieee_flags(|| fastmaths::y0(black_box(-1.0)));
    assert_eq!(fy0_neg, INVALID, "y0(-1.0)");
    let (_, fy1_neg) = with_ieee_flags(|| fastmaths::y1(black_box(-1.0)));
    assert_eq!(fy1_neg, INVALID, "y1(-1.0)");
    let (_, fyn_neg) = with_ieee_flags(|| fastmaths::yn(2, black_box(-1.0)));
    assert_eq!(fyn_neg, INVALID, "yn(2, -1.0)");
    let (_, fy1_ovf) = with_ieee_flags(|| fastmaths::y1(black_box(f64::from_bits(1))));
    assert_eq!(fy1_ovf, OVERFLOW | INEXACT, "y1(min_subnormal)");
    let (_, fjn_unf) = with_ieee_flags(|| fastmaths::jn(1000, black_box(1.0)));
    assert_eq!(fjn_unf, UNDERFLOW | INEXACT, "jn(1000, 1.0)");
    // Subnormal and tiny arguments: only the underflow (or overflow for yn)
    // flags, never INVALID or a spurious OVERFLOW/UNDERFLOW.
    for x in [1e-310, -1e-310, f64::from_bits(1), 4.043174611952195e-174] {
        for n in [-7, -4, 2, 3, 65] {
            let (_, f) = with_ieee_flags(|| fastmaths::jn(black_box(n), black_box(x)));
            assert_eq!(f, UNDERFLOW | INEXACT, "jn({n}, {x:e})");
            if x > 0.0 {
                let (_, f) = with_ieee_flags(|| fastmaths::yn(black_box(n), black_box(x)));
                assert_eq!(f, OVERFLOW | INEXACT, "yn({n}, {x:e})");
            }
        }
    }
    // Normal results from every kernel raise INEXACT only.
    for x in [
        1e-20,
        0.5,
        2.0,
        2.5,
        5.5,
        37.99,
        38.0,
        100.0,
        1e155,
        1e300,
        f64::MAX,
    ] {
        for (name, f) in [
            ("j0", fastmaths::j0 as fn(f64) -> f64),
            ("j1", fastmaths::j1),
            ("y0", fastmaths::y0),
            ("y1", fastmaths::y1),
        ] {
            let (_, fl) = with_ieee_flags(|| f(black_box(x)));
            assert_eq!(fl, INEXACT, "{name}({x:e})");
        }
    }
    let (_, fj0_0) = with_ieee_flags(|| fastmaths::j0(black_box(0.0)));
    assert_eq!(fj0_0, 0, "j0(0.0)");
    let (_, fj1_0) = with_ieee_flags(|| fastmaths::j1(black_box(-0.0)));
    assert_eq!(fj1_0, 0, "j1(-0.0)");
    let ((lv, ls), flg_neg0) = with_ieee_flags(|| fastmaths::lgamma_r(black_box(-0.0)));
    assert_eq!(lv, f64::INFINITY);
    assert_eq!(ls, -1);
    assert_eq!(flg_neg0, DIVBYZERO, "lgamma_r(-0.0)");
}
