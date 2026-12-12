//! Regression tests shared by `f80` and `f128`, each of which includes this
//! file as its `tests_exact` module with `FX` naming its own type (see their
//! `tests_format` modules for the encoding-specific helpers and tests):
//! correctly rounded arithmetic (bit-exact against MPFR in all four rounding
//! modes, including sticky-bit / alignment stress cases), IEEE exception
//! flags (no spurious `INEXACT`, per-architecture tininess, `INVALID`),
//! special functions near their zeros, and directed-mode transcendental
//! accuracy.

#![allow(clippy::type_complexity)]

use super::tests_format::{FX, PREC, default_nan, signaling_nan};
#[cfg(feature = "mpfr")]
use super::tests_format::{boundary_cases, encode, make};
use super::*;
use crate::math::ext::test_support::{
    FE_DIVBYZERO, FE_DOWNWARD, FE_INEXACT, FE_INVALID, FE_OVERFLOW, FE_TONEAREST, FE_UNDERFLOW,
    FE_UPWARD, MODES, with_flags,
};

/// Move `k` representable steps from `x`.
#[cfg(feature = "mpfr")]
fn step(mut x: FX, k: i64) -> FX {
    let target = if k > 0 {
        FX::INFINITY
    } else {
        FX::NEG_INFINITY
    };
    for _ in 0..k.unsigned_abs() {
        x = nextafter(x, target);
    }
    x
}

#[cfg(feature = "mpfr")]
fn to_mpfr(x: FX) -> rug::Float {
    crate::math::ext::test_support::mpfr::format_to_mpfr(
        x,
        crate::math::ext::test_support::mpfr::REF_PREC,
    )
}

fn same(a: FX, b: FX) -> bool {
    a.to_bits() == b.to_bits()
}

/// Exact results must be exact in every rounding mode and raise no flag at all.
#[test]
fn exact_results_raise_no_flags() {
    fn n(v: i64) -> FX {
        FX::from_i64(v)
    }
    let cases: [(&str, fn() -> FX, FX); 23] = [
        ("sqrt(9)", || sqrt(FX::from_u64(9)), n(3)),
        (
            "sqrt(2^-40)",
            || sqrt(scalbn(FX::ONE, -40)),
            scalbn(FX::ONE, -20),
        ),
        ("cbrt(27)", || cbrt(FX::from_u64(27)), n(3)),
        (
            "cbrt(-0.125)",
            || cbrt(FX::from_f64(-0.125)),
            FX::from_f64(-0.5),
        ),
        (
            "hypot(3,4)",
            || hypot(FX::from_u64(3), FX::from_u64(4)),
            n(5),
        ),
        (
            "hypot(5,12)*2^-500",
            || hypot(scalbn(n(5), -500), scalbn(n(12), -500)),
            scalbn(n(13), -500),
        ),
        ("pow(3,2)", || pow(n(3), FX::TWO), n(9)),
        ("pow(10,3)", || pow(n(10), n(3)), n(1000)),
        ("pow(-3,3)", || pow(n(-3), n(3)), n(-27)),
        ("pow(2,-3)", || pow(FX::TWO, n(-3)), FX::from_f64(0.125)),
        // Exact roots of perfect powers, and (-1)^y for a huge even y.
        ("pow(9,1.5)", || pow(n(9), FX::from_f64(1.5)), n(27)),
        ("pow(625,0.25)", || pow(n(625), FX::from_f64(0.25)), n(5)),
        (
            "pow(6.25,1.5)",
            || pow(FX::from_f64(6.25), FX::from_f64(1.5)),
            FX::from_f64(15.625),
        ),
        (
            "pow(16,-0.75)",
            || pow(n(16), FX::from_f64(-0.75)),
            FX::from_f64(0.125),
        ),
        (
            "pow(2^64,1/64)",
            || pow(scalbn(FX::ONE, 64), scalbn(FX::ONE, -6)),
            FX::TWO,
        ),
        (
            "pow(-1,2^200)",
            || pow(FX::NEG_ONE, scalbn(FX::ONE, 200)),
            FX::ONE,
        ),
        (
            "pow(-1,2^62+1)",
            || pow(FX::NEG_ONE, n((1 << 62) + 1)),
            n(-1),
        ),
        ("log10(1000)", || log10(n(1000)), n(3)),
        ("exp10(3)", || exp10(n(3)), n(1000)),
        ("log2(8)", || log2(n(8)), n(3)),
        ("fma(2,3,4)", || fma(FX::TWO, n(3), n(4)), n(10)),
        ("6/3", || n(6) / n(3), FX::TWO),
        (
            "1.5+2.25",
            || FX::from_f64(1.5) + FX::from_f64(2.25),
            FX::from_f64(3.75),
        ),
    ];
    for mode in MODES {
        for (name, f, expected) in cases {
            let (got, flags) = with_flags(mode, f);
            assert!(
                same(got, expected),
                "{name} mode {mode:#x}: {got:?} != {expected:?}"
            );
            assert_eq!(flags, 0, "{name} mode {mode:#x}: spurious flags {flags:#x}");
        }
    }
}

#[test]
fn inexact_and_invalid_flags() {
    let (_, f) = with_flags(FE_TONEAREST, || sqrt(FX::TWO));
    assert_eq!(f, FE_INEXACT);
    let (_, f) = with_flags(FE_TONEAREST, || FX::ONE / FX::from_u64(3));
    assert_eq!(f, FE_INEXACT);
    let (_, f) = with_flags(FE_TONEAREST, || cbrt(FX::TWO));
    assert_eq!(f, FE_INEXACT);
    let (_, f) = with_flags(FE_TONEAREST, || pow(FX::from_u64(3), FX::from_f64(0.5)));
    assert_eq!(f, FE_INEXACT);
    let invalid: [(&str, fn() -> FX); 6] = [
        ("sqrt(-1)", || sqrt(FX::NEG_ONE)),
        ("0/0", || FX::ZERO / FX::ZERO),
        ("inf-inf", || FX::INFINITY - FX::INFINITY),
        ("0*inf", || FX::ZERO * FX::INFINITY),
        ("fma(0,inf,nan)", || fma(FX::ZERO, FX::INFINITY, FX::NAN)),
        ("ln(-1)", || ln(FX::NEG_ONE)),
    ];
    for (name, f) in invalid {
        let (r, fl) = with_flags(FE_TONEAREST, f);
        assert!(r.is_nan(), "{name}");
        assert_eq!(fl, FE_INVALID, "{name}: flags {fl:#x}");
        if name != "fma(0,inf,nan)" {
            assert!(same(r, default_nan()), "{name}: default NaN");
        }
    }
    let (r, fl) = with_flags(FE_TONEAREST, || FX::ONE / FX::ZERO);
    assert!(r.is_infinite() && fl == FE_DIVBYZERO);
    let (r, fl) = with_flags(FE_TONEAREST, || FX::MAX * FX::TWO);
    assert!(r.is_infinite() && fl == FE_OVERFLOW | FE_INEXACT);
}

/// Exact cancellation gives `-0` only when rounding downward.
#[test]
fn signed_zero_on_exact_cancellation() {
    let x = FX::from_f64(1.75);
    for mode in MODES {
        let neg = mode == FE_DOWNWARD;
        let (r, _) = with_flags(mode, || x - x);
        assert!(
            r.is_zero() && r.is_sign_negative() == neg,
            "x-x mode {mode:#x}"
        );
        let (r, _) = with_flags(mode, || fma(x, x, -(x * x)));
        assert!(
            r.is_zero() && r.is_sign_negative() == neg,
            "fma mode {mode:#x}"
        );
    }
}

/// x86 detects tininess after rounding (to full precision with an unbounded
/// exponent), AArch64 before rounding.
#[test]
fn underflow_tininess_per_arch() {
    let min = FX::MIN_POSITIVE;
    let p = PREC as i32;
    // min * (1 - 2^-p): exactly representable with unbounded exponent -> tiny on
    // both architectures; rounds (ties-to-even) to `min`.
    let (r, f) = with_flags(FE_TONEAREST, || {
        fma(
            scalbn(FX::ONE, -16382 - 32),
            -scalbn(FX::ONE, -(p - 32)),
            min,
        )
    });
    assert!(same(r, min));
    assert_eq!(f, FE_UNDERFLOW | FE_INEXACT);
    // min * (1 - 2^-(p+2)): rounds to `min` even with an unbounded exponent, so it
    // is not tiny after rounding (x86) but tiny before rounding (AArch64).
    let (r, f) = with_flags(FE_TONEAREST, || {
        fma(
            scalbn(FX::ONE, -16382 - 34),
            -scalbn(FX::ONE, -(p - 32)),
            min,
        )
    });
    assert!(same(r, min));
    let expect = if cfg!(target_arch = "x86_64") {
        FE_INEXACT
    } else {
        FE_UNDERFLOW | FE_INEXACT
    };
    assert_eq!(f, expect);
    // Exact subnormal results raise nothing.
    let (_, f) = with_flags(FE_TONEAREST, || FX::MIN_SUBNORMAL * FX::TWO);
    assert_eq!(f, 0);
}

#[cfg(feature = "mpfr")]
mod mpfr_exact {
    use super::*;
    use crate::math::ext::test_support::XorShift;
    use crate::math::ext::test_support::mpfr::{REF_PREC, exact_add, round_of, round_to_format};
    use rug::Float;

    fn reference(v: &Float, mode: i32) -> FX {
        match round_to_format(v, PREC, -16382, 16383, round_of(mode)) {
            None => FX::NAN,
            Some((neg, r)) => encode(neg, r),
        }
    }

    fn check2(
        name: &str,
        x: FX,
        y: FX,
        fx: &Float,
        fy: &Float,
        op: fn(FX, FX) -> FX,
        r: fn(&Float, &Float) -> Float,
    ) {
        let exact = r(fx, fy);
        for mode in MODES {
            let (got, _) = with_flags(mode, || op(x, y));
            let want = if exact.is_zero() {
                // Exact cancellation: -0 only when rounding downward.
                if mode == FE_DOWNWARD {
                    FX::NEG_ZERO
                } else {
                    FX::ZERO
                }
            } else {
                reference(&exact, mode)
            };
            assert!(
                same(got, want),
                "{name}({x:?}, {y:?}) mode {mode:#x}: got {got:?}, want {want:?}"
            );
        }
    }

    fn check_all(x: FX, y: FX, z: FX) {
        let fx = to_mpfr(x);
        let fy = to_mpfr(y);
        let fz = to_mpfr(z);
        check2("add", x, y, &fx, &fy, |a, b| a + b, exact_add);
        check2(
            "sub",
            x,
            y,
            &fx,
            &fy,
            |a, b| a - b,
            |a, b| exact_add(a, &Float::with_val(b.prec(), -b)),
        );
        check2(
            "mul",
            x,
            y,
            &fx,
            &fy,
            |a, b| a * b,
            |a, b| Float::with_val(REF_PREC, a * b),
        );
        if !y.is_zero() {
            check2(
                "div",
                x,
                y,
                &fx,
                &fy,
                |a, b| a / b,
                |a, b| Float::with_val(REF_PREC, a / b),
            );
        }
        let exact = exact_add(&Float::with_val(REF_PREC, &fx * &fy), &fz);
        for mode in MODES {
            let (got, _) = with_flags(mode, || fma(x, y, z));
            let want = if exact.is_zero() {
                // Exact zero sum: sign by IEEE 754 rules.
                let pneg = x.is_sign_negative() ^ y.is_sign_negative();
                let neg = if (x.is_zero() || y.is_zero())
                    && z.is_zero()
                    && pneg == z.is_sign_negative()
                {
                    pneg
                } else {
                    mode == FE_DOWNWARD
                };
                if neg { FX::NEG_ZERO } else { FX::ZERO }
            } else {
                reference(&exact, mode)
            };
            assert!(
                same(got, want),
                "fma({x:?}, {y:?}, {z:?}) mode {mode:#x}: got {got:?}, want {want:?}"
            );
        }
        let ax = x.abs();
        let mut s = fx.abs();
        s.sqrt_mut();
        for mode in MODES {
            let (got, _) = with_flags(mode, || sqrt(ax));
            let want = reference(&s, mode);
            assert!(
                same(got, want),
                "sqrt({ax:?}) mode {mode:#x}: got {got:?}, want {want:?}"
            );
        }
    }

    /// Alignment / sticky-bit stress: an operand 100..200 binades below another,
    /// including the 192..194 gap that a 192-bit intermediate used to lose.
    #[test]
    fn arith_alignment_stress_bit_exact() {
        let one = FX::ONE;
        for d in 60..=230 {
            let t = scalbn(one, -d);
            for &(a, b) in &[(one, t), (one, -t), (FX::from_f64(1.5), t), (-one, t)] {
                check_all(a, b, b);
                check_all(b, a, a);
            }
        }
        // Cases that used to be double rounded at 192 bits, and square roots
        // next to a rounding boundary.
        for (a, b, c) in boundary_cases() {
            check_all(a, b, c);
        }
    }

    /// Random structured operands (long runs of 0/1 bits, wide and narrow exponent
    /// gaps, subnormals, near-overflow) vs MPFR in all four rounding modes.
    #[test]
    fn arith_random_bit_exact() {
        let mut rng = XorShift(0x9e37_79b9_7f4a_7c15);
        for i in 0..1500 {
            let ex = (rng.next() % 64) as i32 - 32;
            let gap = match i % 4 {
                0 => (rng.next() % 4) as i32,
                1 => (rng.next() % 240) as i32,
                2 => (rng.next() % 40) as i32 + 100,
                _ => (rng.next() % 32000) as i32 - 16000,
            };
            let x = make(rng.next() & 1 != 0, ex, rng.pattern());
            let y = make(rng.next() & 1 != 0, ex - gap, rng.pattern());
            let z = make(
                rng.next() & 1 != 0,
                2 * ex - gap - (rng.next() % 200) as i32 + 100,
                rng.pattern(),
            );
            check_all(x, y, z);
        }
        // Subnormal and overflow boundaries.
        let mut rng = XorShift(0x1234_5678_9abc_def1);
        for _ in 0..300 {
            let x = make(
                rng.next() & 1 != 0,
                -16382 + (rng.next() % 8) as i32,
                rng.pattern(),
            );
            let y = make(
                rng.next() & 1 != 0,
                -((rng.next() % 130) as i32),
                rng.pattern(),
            );
            let z = make(
                rng.next() & 1 != 0,
                -16390 - (rng.next() % 120) as i32,
                rng.pattern(),
            );
            check_all(x, y, z);
            let big = make(false, 16383 - (rng.next() % 3) as i32, rng.pattern());
            check_all(
                big,
                make(false, (rng.next() % 3) as i32, rng.pattern()),
                big,
            );
        }
    }

    fn ulp_err(got: FX, exact: &Float) -> f64 {
        if exact.is_zero() || !exact.is_finite() || !got.is_finite() {
            return if got.is_nan() == exact.is_nan() && (got.is_infinite() == exact.is_infinite()) {
                0.0
            } else {
                f64::INFINITY
            };
        }
        let e = (exact.get_exp().unwrap() - 1).max(-16382) - (PREC as i32 - 1);
        let d = Float::with_val(REF_PREC, exact - to_mpfr(got));
        Float::with_val(REF_PREC, d.abs() >> e).to_f64()
    }

    /// Root of `f` near `guess` (secant iteration at 400 bits).
    fn root(guess: f64, f: &dyn Fn(&Float) -> Float) -> Float {
        let mut a = Float::with_val(400, guess);
        let mut b = Float::with_val(400, guess * (1.0 + 1e-6));
        for _ in 0..60 {
            let fa = f(&a);
            let fb = f(&b);
            let den = Float::with_val(400, &fb - &fa);
            if den.is_zero() {
                break;
            }
            let c = Float::with_val(
                400,
                &b - Float::with_val(400, &fb * Float::with_val(400, &b - &a)) / den,
            );
            a = b;
            b = c;
        }
        b
    }

    fn check_near(name: &str, z: &Float, f: &dyn Fn(FX) -> FX, r: &dyn Fn(&Float) -> Float) {
        let center = reference(z, FE_TONEAREST);
        for k in -2i64..=2 {
            let x = step(center, k);
            let exact = r(&to_mpfr(x));
            for mode in MODES {
                let (got, _) = with_flags(mode, || f(x));
                let err = ulp_err(got, &exact);
                assert!(err < 1.0, "{name}({x:?}) mode {mode:#x}: {err:.4} ULP");
            }
        }
    }

    /// Bessel functions at the representable arguments nearest their zeros
    /// (power-series and asymptotic regimes) must stay below 1 ULP.
    #[test]
    fn bessel_near_zeros() {
        let j0r = |x: &Float| Float::with_val(REF_PREC, x.j0_ref());
        let j1r = |x: &Float| Float::with_val(REF_PREC, x.j1_ref());
        let y0r = |x: &Float| Float::with_val(REF_PREC, x.y0_ref());
        let y1r = |x: &Float| Float::with_val(REF_PREC, x.y1_ref());
        let fams: [(&str, fn(FX) -> FX, &dyn Fn(&Float) -> Float, [f64; 10]); 4] = [
            (
                "j0",
                j0,
                &j0r,
                [
                    2.4048, 5.5201, 8.6537, 11.7915, 40.0584, 50.0990, 80.8976, 87.1806, 93.4637,
                    99.8487,
                ],
            ),
            (
                "j1",
                j1,
                &j1r,
                [
                    3.8317, 7.0156, 10.1735, 13.3237, 41.6171, 51.6633, 79.3205, 85.6040, 95.0292,
                    101.4224,
                ],
            ),
            (
                "y0",
                y0,
                &y0r,
                [
                    0.8936, 3.9577, 7.0861, 10.2223, 42.4120, 51.2834, 79.3268, 85.6099, 95.0345,
                    100.6305,
                ],
            ),
            (
                "y1",
                y1,
                &y1r,
                [
                    2.1971, 5.4297, 8.5960, 11.7492, 43.9862, 52.8505, 80.8914, 87.1749, 93.4583,
                    99.0566,
                ],
            ),
        ];
        for (name, f, r, guesses) in fams {
            for g in guesses {
                let z = root(g, r);
                check_near(name, &z, &|x| f(x), r);
            }
        }
        // Order 2 between 64 and 80: beyond `16 n^2`, where the asymptotic
        // expansion is not yet accurate enough for the last tier.
        for (n, g) in [
            (2, 5.1356),
            (5, 8.7715),
            (7, 25.0),
            (20, 25.4171),
            (2, 65.1593),
            (2, 68.3022),
            (2, 71.4450),
            (2, 74.5877),
            (3, 150.3),
        ] {
            let jr = move |x: &Float| Float::with_val(REF_PREC, x.jn_ref(n));
            let z = root(g, &jr);
            check_near("jn", &z, &|x| jn(n, x), &jr);
            let jneg = move |x: &Float| Float::with_val(REF_PREC, x.jn_ref(-n));
            check_near("jn(-n)", &z, &|x| jn(-n, x), &jneg);
        }
        for (n, g) in [
            (2, 3.3842),
            (5, 7.2725),
            (3, 30.0),
            (2, 66.7307),
            (2, 69.8736),
            (2, 73.0164),
        ] {
            let yr = move |x: &Float| Float::with_val(REF_PREC, x.yn_ref(n));
            let z = root(g, &yr);
            check_near("yn", &z, &|x| yn(n, x), &yr);
        }
    }

    /// `lgamma` next to its zeros at 1, 2 and on the negative axis.
    #[test]
    fn lgamma_near_zeros() {
        let lg = |x: &Float| {
            let mut v = Float::with_val(REF_PREC, x);
            v.ln_abs_gamma_mut();
            v
        };
        let f = |x: FX| lgamma_r(x).0;
        for z in [1.0f64, 2.0] {
            check_near("lgamma", &Float::with_val(REF_PREC, z), &f, &lg);
        }
        for g in [
            -2.4570247382208006,
            -2.7476826467274127,
            -3.1435808883499798,
            -3.9552942848585979,
            -4.0390081553,
        ] {
            let z = root(g, &lg);
            check_near("lgamma", &z, &f, &lg);
        }
    }

    /// Transcendental functions stay below 1 ULP in every rounding mode.
    #[test]
    fn transcendentals_directed_modes() {
        type Ref = fn(&Float) -> Float;
        let unary: [(&str, fn(FX) -> FX, Ref, f64, f64); 26] = [
            (
                "exp",
                exp,
                |x| Float::with_val(REF_PREC, x.exp_ref()),
                -100.0,
                100.0,
            ),
            (
                "exp2",
                exp2,
                |x| Float::with_val(REF_PREC, x.exp2_ref()),
                -100.0,
                100.0,
            ),
            (
                "exp10",
                exp10,
                |x| Float::with_val(REF_PREC, x.exp10_ref()),
                -30.0,
                30.0,
            ),
            (
                "expm1",
                expm1,
                |x| Float::with_val(REF_PREC, x.exp_m1_ref()),
                -2.0,
                2.0,
            ),
            (
                "ln",
                ln,
                |x| Float::with_val(REF_PREC, x.ln_ref()),
                0.01,
                1000.0,
            ),
            (
                "log2",
                log2,
                |x| Float::with_val(REF_PREC, x.log2_ref()),
                0.01,
                1000.0,
            ),
            (
                "log10",
                log10,
                |x| Float::with_val(REF_PREC, x.log10_ref()),
                0.01,
                1000.0,
            ),
            (
                "log1p",
                log1p,
                |x| Float::with_val(REF_PREC, x.ln_1p_ref()),
                -0.9,
                10.0,
            ),
            (
                "sin",
                sin,
                |x| Float::with_val(REF_PREC, x.sin_ref()),
                -100.0,
                100.0,
            ),
            (
                "cos",
                cos,
                |x| Float::with_val(REF_PREC, x.cos_ref()),
                -100.0,
                100.0,
            ),
            (
                "tan",
                tan,
                |x| Float::with_val(REF_PREC, x.tan_ref()),
                -100.0,
                100.0,
            ),
            (
                "asin",
                asin,
                |x| Float::with_val(REF_PREC, x.asin_ref()),
                -0.99,
                0.99,
            ),
            (
                "acos",
                acos,
                |x| Float::with_val(REF_PREC, x.acos_ref()),
                -0.99,
                0.99,
            ),
            (
                "atan",
                atan,
                |x| Float::with_val(REF_PREC, x.atan_ref()),
                -50.0,
                50.0,
            ),
            (
                "sinh",
                sinh,
                |x| Float::with_val(REF_PREC, x.sinh_ref()),
                -50.0,
                50.0,
            ),
            (
                "cosh",
                cosh,
                |x| Float::with_val(REF_PREC, x.cosh_ref()),
                -50.0,
                50.0,
            ),
            (
                "tanh",
                tanh,
                |x| Float::with_val(REF_PREC, x.tanh_ref()),
                -20.0,
                20.0,
            ),
            (
                "asinh",
                asinh,
                |x| Float::with_val(REF_PREC, x.asinh_ref()),
                -50.0,
                50.0,
            ),
            (
                "acosh",
                acosh,
                |x| Float::with_val(REF_PREC, x.acosh_ref()),
                1.0,
                50.0,
            ),
            (
                "atanh",
                atanh,
                |x| Float::with_val(REF_PREC, x.atanh_ref()),
                -0.99,
                0.99,
            ),
            (
                "cbrt",
                cbrt,
                |x| Float::with_val(REF_PREC, x.cbrt_ref()),
                -100.0,
                100.0,
            ),
            (
                "erf",
                erf,
                |x| Float::with_val(REF_PREC, x.erf_ref()),
                -6.0,
                6.0,
            ),
            (
                "erfc",
                erfc,
                |x| Float::with_val(REF_PREC, x.erfc_ref()),
                -5.0,
                30.0,
            ),
            (
                "tgamma",
                tgamma,
                |x| Float::with_val(REF_PREC, x.gamma_ref()),
                -20.0,
                40.0,
            ),
            (
                "j0",
                j0,
                |x| Float::with_val(REF_PREC, x.j0_ref()),
                -60.0,
                60.0,
            ),
            (
                "y1",
                y1,
                |x| Float::with_val(REF_PREC, x.y1_ref()),
                0.1,
                60.0,
            ),
        ];
        let mut rng = XorShift(0xdead_beef_cafe_f00d);
        for (name, f, r, lo, hi) in unary {
            for _ in 0..24 {
                let u = (rng.next() >> 11) as f64 / (1u64 << 53) as f64;
                let x =
                    FX::from_f64(lo + (hi - lo) * u) + scalbn(FX::from_u64(rng.next() >> 1), -100);
                let exact = r(&to_mpfr(x));
                for mode in MODES {
                    let (got, _) = with_flags(mode, || f(x));
                    let err = ulp_err(got, &exact);
                    assert!(
                        err < 1.0,
                        "{name}({x:?}) mode {mode:#x}: got {got:?}, {err:.4} ULP"
                    );
                }
            }
        }
        for _ in 0..24 {
            let x = FX::from_f64((rng.next() % 1000) as f64 / 37.0 + 0.01);
            let y = FX::from_f64((rng.next() % 2000) as f64 / 53.0 - 19.0);
            let exact = Float::with_val(REF_PREC, rug::ops::Pow::pow(to_mpfr(x), &to_mpfr(y)));
            let at = Float::with_val(REF_PREC, to_mpfr(y).atan2_ref(&to_mpfr(x)));
            for mode in MODES {
                let (got, _) = with_flags(mode, || pow(x, y));
                assert!(
                    ulp_err(got, &exact) < 1.0,
                    "pow({x:?}, {y:?}) mode {mode:#x}"
                );
                let (got, _) = with_flags(mode, || atan2(y, x));
                assert!(
                    ulp_err(got, &at) < 1.0,
                    "atan2({y:?}, {x:?}) mode {mode:#x}"
                );
            }
        }
    }
}

/// Extreme orders on the asymptotic path must not overflow (`4 n^2` with `n = 2^31`).
#[test]
fn bessel_extreme_order() {
    let x = scalbn(FX::ONE, 80);
    assert!(jn(i32::MIN, x).is_finite());
    assert!(yn(i32::MIN, x).is_finite());
    assert!(jn(i32::MAX, x).is_finite());
}

/// A signaling NaN in either operand of `remquo`/`remainder` raises `INVALID`.
#[test]
fn remquo_signaling_nan_second_operand() {
    let snan = signaling_nan();
    let (r, flags) = with_flags(FE_TONEAREST, || remquo(FX::NAN, snan));
    assert!(r.0.is_nan() && r.1 == 0);
    assert_eq!(flags, FE_INVALID);
    let (r, flags) = with_flags(FE_TONEAREST, || remainder(FX::ONE, snan));
    assert!(r.is_nan());
    assert_eq!(flags, FE_INVALID);
    let (r, flags) = with_flags(FE_TONEAREST, || remquo(FX::NAN, FX::ONE));
    assert!(r.0.is_nan());
    assert_eq!(flags, 0);
}

/// `atan2(y, x)` of a subnormal quotient underflows and rounds inward, like `atan`.
#[test]
fn atan2_tiny_result_underflows() {
    let y = FX::MIN_SUBNORMAL + FX::MIN_SUBNORMAL + FX::MIN_SUBNORMAL;
    for mode in MODES {
        let (r, flags) = with_flags(mode, || atan2(y, FX::ONE));
        let (a, aflags) = with_flags(mode, || atan(y));
        assert!(same(r, a), "mode {mode:#x}: {r:?} != {a:?}");
        assert_eq!(flags, aflags, "mode {mode:#x}");
        assert_eq!(flags, FE_UNDERFLOW | FE_INEXACT, "mode {mode:#x}");
    }
}

/// Tiny arguments: `1 +- tiny` must round by the sign of the tiny term in the
/// directed modes.
#[test]
fn tiny_arguments_round_by_direction() {
    let t = scalbn(FX::ONE, -300);
    let below = nextafter(FX::ONE, FX::ZERO);
    let above = nextafter(FX::ONE, FX::TWO);
    let cases: [(&str, fn(FX) -> FX, bool); 4] = [
        ("exp", exp, true),
        ("exp2", exp2, true),
        ("exp10", exp10, true),
        ("erfc", erfc, false),
    ];
    for (name, f, increasing) in cases {
        for (x, up) in [(t, increasing), (-t, !increasing)] {
            let (lo, hi) = if up {
                (FX::ONE, above)
            } else {
                (below, FX::ONE)
            };
            let (r, flags) = with_flags(FE_DOWNWARD, || f(x));
            assert!(same(r, lo), "{name}({x:?}) down: {r:?}");
            assert_eq!(flags, FE_INEXACT);
            let (r, _) = with_flags(FE_UPWARD, || f(x));
            assert!(same(r, hi), "{name}({x:?}) up: {r:?}");
            let (r, _) = with_flags(FE_TONEAREST, || f(x));
            assert!(same(r, FX::ONE), "{name}({x:?}) nearest: {r:?}");
        }
    }
}

/// `tanh` of a large argument is just inside `+-1`: the directed modes that
/// round inward must return the neighbour of 1, not 1.
#[test]
fn tanh_saturated_rounds_by_direction() {
    let below = nextafter(FX::ONE, FX::ZERO);
    for v in [40.0, 67.5, 70.0, 100.0, 127.9, 128.0, 5000.0] {
        let x = FX::from_f64(v);
        for (mode, want) in [
            (FE_TONEAREST, FX::ONE),
            (FE_UPWARD, FX::ONE),
            (FE_DOWNWARD, below),
        ] {
            let (r, flags) = with_flags(mode, || tanh(x));
            assert!(same(r, want), "tanh({v}) mode {mode:#x}: {r:?}");
            assert_eq!(flags, FE_INEXACT);
            let (r, _) = with_flags(mode, || tanh(-x));
            let want_neg = if mode == FE_UPWARD { -below } else { -FX::ONE };
            assert!(same(r, want_neg), "tanh(-{v}) mode {mode:#x}: {r:?}");
        }
    }
}

/// Review regressions shared by `F80` and `F128`:
/// - `sub` must not flip the sign of a NaN second operand,
/// - `fmax`/`fmin`/`hypot` with two NaNs (including sNaN) must honor `nan2` and `INVALID`,
/// - `pow(2, +-2^-200)` and `tgamma(+-2^-192 / +-2^-200)` must round by direction,
/// - `atan2` on small quotients around `2^-40` and `2^-70`.
#[test]
fn ext_review_regressions() {
    // 1.0 - (+NaN) must keep +NaN's sign bit.
    let (r, flags) = with_flags(FE_TONEAREST, || FX::ONE - FX::NAN);
    assert!(same(r, FX::NAN), "1 - NaN = {r:?}");
    assert_eq!(flags, 0);

    // Two-NaN / sNaN handling in fmax, fmin, hypot.
    let snan = signaling_nan();
    for (name, f) in [
        ("fmax", fmax as fn(FX, FX) -> FX),
        ("fmin", fmin),
        ("hypot", hypot),
    ] {
        let (r, flags) = with_flags(FE_TONEAREST, || f(FX::NAN, snan));
        assert!(r.is_nan(), "{name}(qNaN, sNaN) = {r:?}");
        assert_eq!(flags, FE_INVALID, "{name}(qNaN, sNaN) flags");
        let (r, flags) = with_flags(FE_TONEAREST, || f(snan, FX::NAN));
        assert!(r.is_nan(), "{name}(sNaN, qNaN) = {r:?}");
        assert_eq!(flags, FE_INVALID, "{name}(sNaN, qNaN) flags");
        let (r, flags) = with_flags(FE_TONEAREST, || f(FX::NAN, FX::NAN));
        assert!(r.is_nan(), "{name}(qNaN, qNaN) = {r:?}");
        assert_eq!(flags, 0, "{name}(qNaN, qNaN) flags");
    }

    // pow(2, +-2^-200) must round away from 1 in the appropriate directed mode.
    let tiny = scalbn(FX::ONE, -200);
    let below = nextafter(FX::ONE, FX::ZERO);
    let above = nextafter(FX::ONE, FX::TWO);
    let (r, flags) = with_flags(FE_UPWARD, || pow(FX::TWO, tiny));
    assert!(same(r, above), "pow(2, 2^-200) UP = {r:?}");
    assert_eq!(flags, FE_INEXACT);
    let (r, flags) = with_flags(FE_DOWNWARD, || pow(FX::TWO, tiny));
    assert!(same(r, FX::ONE), "pow(2, 2^-200) DOWN = {r:?}");
    assert_eq!(flags, FE_INEXACT);
    let (r, flags) = with_flags(FE_DOWNWARD, || pow(FX::TWO, -tiny));
    assert!(same(r, below), "pow(2, -2^-200) DOWN = {r:?}");
    assert_eq!(flags, FE_INEXACT);
    let (r, flags) = with_flags(FE_UPWARD, || pow(FX::TWO, -tiny));
    assert!(same(r, FX::ONE), "pow(2, -2^-200) UP = {r:?}");
    assert_eq!(flags, FE_INEXACT);

    // tgamma(+-2^-k) = +-2^k - gamma (strictly less than +-2^k for both signs).
    for k in [192, 200] {
        let xp = scalbn(FX::ONE, -k);
        let inv_p = scalbn(FX::ONE, k);
        let inv_p_below = nextafter(inv_p, FX::ZERO);
        let (r, flags) = with_flags(FE_DOWNWARD, || tgamma(xp));
        assert!(same(r, inv_p_below), "tgamma(2^-{k}) DOWN = {r:?}");
        assert_eq!(flags, FE_INEXACT);
        let (r, _) = with_flags(FE_UPWARD, || tgamma(xp));
        assert!(same(r, inv_p), "tgamma(2^-{k}) UP = {r:?}");

        let inv_n = -inv_p;
        let inv_n_below = nextafter(inv_n, FX::NEG_INFINITY);
        let (r, flags) = with_flags(FE_DOWNWARD, || tgamma(-xp));
        assert!(same(r, inv_n_below), "tgamma(-2^-{k}) DOWN = {r:?}");
        assert_eq!(flags, FE_INEXACT);
        let (r, _) = with_flags(FE_UPWARD, || tgamma(-xp));
        assert!(same(r, inv_n), "tgamma(-2^-{k}) UP = {r:?}");
    }
}
