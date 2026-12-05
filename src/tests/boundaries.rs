//! MPFR regressions around output rounding boundaries.
use super::*;

#[test]
fn oracle_resolves_binades_cutoffs_and_fma_midpoints() {
    let x = pow2(-200);
    let cos = mpfr_cos(x);
    assert!(!cos.within(1.0f64.next_up(), 1.0));
    assert!(cos.error(1.0f64.next_up()) >= 2.0);
    let sinh = mpfr_sinh(x);
    // sinh(x) is just above x. At the upper neighbour the error rounds
    // to 1.0 as f64 but is strictly less. Move off the binade boundary
    // to check a distance just over 1 on the other side as well.
    assert!(sinh.within(x.next_up(), 1.0));
    let x = 1.5 * x;
    assert!(!mpfr_sinh(x).within(x.next_down(), 1.0));
    assert!(!Reference::from(1.5).within(1.5f64.next_up(), 1.0));
    assert!(!mpfr_exp(0.0).within(f64::NAN, 1.0));
    assert!(mpfr_exp(710.0).within(f64::INFINITY, 1.0));
    assert!(!mpfr_exp(710.0).within(f64::MAX, 1.0));
    assert!(!mpfr_sin(-0.0).within(0.0, 1.0));

    // The exact product is a binary64 midpoint. The tiny addend
    // breaks the tie below the 256th bit of the product.
    let hi = 1.5f64.next_up();
    for (z, expected) in [(-pow2(-1000), hi), (pow2(-1000), hi.next_up())] {
        assert_eq!(mpfr_fma_f64(1.5, 1.0 + f64::EPSILON, z), expected);
        assert_eq!(
            fastmaths::fma(1.5, 1.0 + f64::EPSILON, core::hint::black_box(z)),
            expected
        );
    }
}

#[cfg(all(
    target_os = "linux",
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
#[test]
fn atan2_near_representable_angles_in_all_quadrants() {
    use core::hint::black_box;
    // The last continued-fraction convergent of tan(target) whose
    // numerator and denominator are exactly representable binary64
    // integers. Its angle can be within 2^-100 of the target.
    fn legs(target: f64) -> (f64, f64) {
        let ratio = Float::with_val(MPFR_PREC, target)
            .tan()
            .to_rational()
            .unwrap();
        let (mut n, mut d) = ratio.into_numer_denom();
        let (mut p0, mut p1) = (0u128, 1u128);
        let (mut q0, mut q1) = (1u128, 0u128);
        while d != 0 {
            let (a, rem) = n.div_rem(d.clone());
            let Some(a) = a.to_u64() else { break };
            let p = u128::from(a) * p1 + p0;
            let q = u128::from(a) * q1 + q0;
            if p.max(q) > 1 << 53 {
                break;
            }
            (p0, p1) = (p1, p);
            (q0, q1) = (q1, q);
            (n, d) = (d, rem);
        }
        (p1 as f64, q1 as f64)
    }
    let angles = (1..=512).map(|k| f64::from(k) / 1024.0);
    for (y, x) in angles.map(legs).chain([(253669785601.0, 32469071955840.0)]) {
        for (y, x) in [(y, x), (x, y)] {
            for x in [x, -x] {
                for y in [y, -y] {
                    let reference = mpfr_atan2(y, x);
                    for (mode, round) in MPFR_MODES {
                        let got = with_rounding_mode(mode, || {
                            fastmaths::atan2(black_box(y), black_box(x))
                        });
                        assert!(
                            reference.within(got, 1.0),
                            "atan2({y}, {x}) mode {mode:#x}: {got:e}"
                        );
                        if mode != FE_TONEAREST {
                            assert_eq!(
                                got.to_bits(),
                                reference.rounded(round).to_bits(),
                                "atan2({y}, {x}) mode {mode:#x}"
                            );
                        }
                    }
                }
            }
        }
    }
}

#[cfg(all(
    target_os = "linux",
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
const MPFR_MODES: [(i32, Round); 4] = [
    (FE_TONEAREST, Round::Nearest),
    (FE_DOWNWARD, Round::Down),
    (FE_UPWARD, Round::Up),
    (FE_TOWARDZERO, Round::Zero),
];

#[cfg(all(
    target_os = "linux",
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
#[test]
fn pow_and_hypot_near_output_boundaries() {
    use core::hint::black_box;
    for base in [0.75, 1.0f64.next_down(), 1.0f64.next_up(), 1.5, 2.0, 3.0] {
        let log = Float::with_val(MPFR_PREC, base).log2();
        for exponent in [-1075, -1074, -1022, -1, 1, 1023, 1024] {
            let center = (Float::with_val(MPFR_PREC, exponent) / &log).to_f64();
            for y in [center.next_down(), center, center.next_up()] {
                let reference = mpfr_pow(base, y);
                for (mode, round) in MPFR_MODES {
                    let got =
                        with_rounding_mode(mode, || fastmaths::pow(black_box(base), black_box(y)));
                    let want = reference.rounded(round);
                    if !want.is_finite()
                        || !reference.rounded(Round::Nearest).is_finite()
                        || want == 0.0
                    {
                        assert_bits_eq(got, want, "pow range boundary");
                    } else {
                        assert!(
                            reference.within(got, 1.0),
                            "pow({base}, {y}) mode {mode:#x}"
                        );
                    }
                }
            }
        }
    }
    // j^2 + (j^2/2)^2 is one below the next square. Perturb the
    // longer leg on either side and also test the scaled kernels.
    for j in (2..=256).step_by(2).map(|n| (1u64 << 26) - n) {
        for offset in [-1.0, 0.0, 1.0] {
            for scale in [pow2(-1060), 1.0, pow2(950)] {
                let x = ((j * j / 2) as f64 + offset) * scale;
                let y = j as f64 * scale;
                let reference = mpfr_hypot(x, y);
                for (mode, _) in MPFR_MODES {
                    let got =
                        with_rounding_mode(mode, || fastmaths::hypot(black_box(x), black_box(y)));
                    assert!(
                        reference.within(got, 1.0),
                        "hypot({x:e}, {y:e}) mode {mode:#x}"
                    );
                }
            }
        }
    }
}

#[cfg(all(
    target_os = "linux",
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
#[test]
fn erf_tiny_rounds_at_quarter_grid_boundaries() {
    // Denominators of close rational approximations to 8/sqrt(pi).
    // Check neighbouring significands and both subnormal and normal bins.
    for m in [
        1u64,
        3_414_567_582_477_941,
        7_664_218_932_031_503,
        (1 << 52) - 1,
    ] {
        for delta in -1..=1 {
            for scale in [pow2(-1074), pow2(-1060), pow2(-116)] {
                let x = m.wrapping_add_signed(delta) as f64 * scale;
                for x in [x, -x] {
                    let reference = mpfr_erf(x);
                    for (mode, round) in MPFR_MODES {
                        let got =
                            with_rounding_mode(mode, || fastmaths::erf(core::hint::black_box(x)));
                        assert_bits_eq(
                            got,
                            reference.rounded(round),
                            &format!("erf({x:e}) mode {mode:#x}"),
                        );
                    }
                }
            }
        }
    }
}

#[cfg(all(
    target_os = "linux",
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
#[test]
fn unary_functions_cross_output_binades() {
    use core::cmp::Ordering;
    use core::hint::black_box;
    type Case = (
        &'static str,
        fn(f64) -> f64,
        fn(Float) -> Float,
        fn(&mut Float, Round) -> Ordering,
    );
    // Invert each output boundary at high precision and visit binary64
    // neighbours of its preimage. Nearest-mode midpoint lists exercise
    // a different set of inputs.
    let cases: &[Case] = &[
        ("exp", fastmaths::exp, Float::ln, Float::exp_round),
        ("exp2", fastmaths::exp2, Float::log2, Float::exp2_round),
        ("exp10", fastmaths::exp10, Float::log10, Float::exp10_round),
        ("expm1", fastmaths::expm1, Float::ln_1p, Float::exp_m1_round),
        ("ln", fastmaths::ln, Float::exp, Float::ln_round),
        ("log2", fastmaths::log2, Float::exp2, Float::log2_round),
        ("log10", fastmaths::log10, Float::exp10, Float::log10_round),
        ("log1p", fastmaths::log1p, Float::exp_m1, Float::ln_1p_round),
        ("sinh", fastmaths::sinh, Float::asinh, Float::sinh_round),
        ("cosh", fastmaths::cosh, Float::acosh, Float::cosh_round),
        ("tanh", fastmaths::tanh, Float::atanh, Float::tanh_round),
        ("asinh", fastmaths::asinh, Float::sinh, Float::asinh_round),
        ("acosh", fastmaths::acosh, Float::cosh, Float::acosh_round),
        ("atanh", fastmaths::atanh, Float::tanh, Float::atanh_round),
    ];
    for &(name, f, inverse, op) in cases {
        for e in [
            -1074, -1022, -200, -61, -53, -8, -2, -1, 0, 1, 4, 8, 9, 1023,
        ] {
            for target in [pow2(e), -pow2(e)] {
                let center = inverse(Float::with_val(MPFR_PREC, target)).to_f64();
                if !center.is_finite() {
                    continue;
                }
                for x in [center.next_down(), center, center.next_up()] {
                    let r = Reference::unary(x, op);
                    for (mode, round) in MPFR_MODES {
                        let got = with_rounding_mode(mode, || f(black_box(x)));
                        let want = r.rounded(round);
                        if !want.is_finite()
                            || !r.rounded(Round::Nearest).is_finite()
                            || want == 0.0
                        {
                            assert_bits_eq(got, want, &format!("{name}({x:e}) mode {mode:#x}"));
                        } else {
                            assert!(
                                r.within(got, 1.0),
                                "{name}({x:e}) mode {mode:#x}: got {got:e}, expected {want:e}, error {:.17}",
                                r.error(got)
                            );
                        }
                    }
                }
            }
        }
    }
}

#[cfg(all(
    target_os = "linux",
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
#[test]
fn gamma_at_kernel_transitions_reflection_zeros_and_poles() {
    use core::hint::black_box;
    for center in [f64::from_bits(0x20104bau64 << 37), pow2(20)] {
        for offset in -32..=32 {
            let x = f64::from_bits(center.to_bits().wrapping_add_signed(offset));
            let reference = mpfr_lgamma(x);
            for (mode, round) in MPFR_MODES {
                let got = with_rounding_mode(mode, || fastmaths::lgamma(black_box(x)));
                assert_bits_eq(
                    got,
                    reference.rounded(round),
                    &format!("lgamma({x:e}) mode {mode:#x}"),
                );
            }
        }
    }
    for n in 2..=18 {
        let pole = -f64::from(n);
        for offset in [-0.5, 0.5] {
            let mut negative = pole + offset;
            if mpfr_lgamma(negative).rounded(Round::Nearest) >= 0.0 {
                continue;
            }
            let mut positive = pole;
            while negative.to_bits().abs_diff(positive.to_bits()) > 1 {
                let mid = f64::from_bits(positive.to_bits().midpoint(negative.to_bits()));
                if mpfr_lgamma(mid).rounded(Round::Nearest) < 0.0 {
                    negative = mid;
                } else {
                    positive = mid;
                }
            }
            for center in [positive, pole] {
                for x in [center.next_down(), center.next_up()] {
                    if x == pole {
                        continue;
                    }
                    for (name, function, reference) in [
                        (
                            "lgamma",
                            fastmaths::lgamma as fn(f64) -> f64,
                            mpfr_lgamma(x),
                        ),
                        ("tgamma", fastmaths::tgamma, mpfr_tgamma(x)),
                    ] {
                        for (mode, _) in MPFR_MODES {
                            let got = with_rounding_mode(mode, || function(black_box(x)));
                            assert!(
                                reference.within(got, 1.0),
                                "{name}({x:e}) mode {mode:#x}, {got:e}"
                            );
                        }
                    }
                }
            }
        }
    }
}
