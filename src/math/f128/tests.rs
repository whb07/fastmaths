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

    // F128::to_f32 must single-round (no double rounding via f64):
    // 1 + 2^-24 - 2^-55 rounds up to 1 + 2^-24 in f64 (which would round to
    // 1 + 2^-23 in f32), whereas single rounding directly to f32 gives 1.0.
    let just_below_mid = F128::ONE + scalbn(F128::ONE, -24) - scalbn(F128::ONE, -55);
    assert_eq!(just_below_mid.to_f32().to_bits(), 1.0f32.to_bits());
    let just_above_mid = F128::ONE + scalbn(F128::ONE, -24) + scalbn(F128::ONE, -100);
    assert_eq!(
        just_above_mid.to_f32().to_bits(),
        (1.0f32 + f32::EPSILON).to_bits()
    );
    assert_eq!(F128::NEG_ZERO.to_f32().to_bits(), (-0.0f32).to_bits());
    assert_eq!(F128::INFINITY.to_f32(), f32::INFINITY);
    assert_eq!(F128::NEG_INFINITY.to_f32(), f32::NEG_INFINITY);
    assert_eq!(scalbn(F128::ONE, -149).to_f32().to_bits(), 1);
    assert_eq!(scalbn(F128::ONE, 200).to_f32(), f32::INFINITY);
    let qnan_payload = F128::from_bits(F128::NAN.to_bits() | (0x12345u128 << 89));
    assert_eq!(qnan_payload.to_f32().to_bits(), 0x7fc1_2345);

    // Trait & const ergonomics: Default, Rem, *Assign, From, const from_i64/from_u64, predicates.
    const C_I64: F128 = F128::from_i64(-42);
    const C_U64: F128 = F128::from_u64(42);
    assert_eq!(C_I64 + C_U64, F128::default());
    assert!(F128::ZERO.is_sign_positive() && !F128::NEG_ZERO.is_sign_positive());
    assert!(F128::ONE.is_normal() && !F128::MIN_SUBNORMAL.is_normal());
    assert!(F128::MIN_SUBNORMAL.is_subnormal() && !F128::ZERO.is_subnormal());
    let mut v = F128::from(5.5f64);
    v %= F128::from(2i32);
    assert_eq!(v, F128::from(1.5f32));
    v += F128::from(2u32);
    v -= F128::from(1i64);
    v *= F128::from(4u64);
    v /= F128::TWO;
    assert_eq!(v, F128::from_u64(5));
}

#[cfg(feature = "mpfr")]
mod mpfr_f128 {
    use super::*;
    use crate::math::ext::test_support::mpfr::{
        TEST_PREC, check_all_routines, check_proptest_case, format_to_mpfr, format_ulp_err,
    };
    use proptest::prelude::*;
    use rug::float::Round;

    fn f128_to_mpfr(x: F128) -> rug::Float {
        format_to_mpfr(x, TEST_PREC)
    }

    fn ulp_err_f128(got: F128, exact: &rug::Float) -> f64 {
        format_ulp_err(got, exact)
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
        let bvals = [
            F128::from_f64(0.3),
            F128::from_f64(1.7),
            F128::PI,
            F128::from_f64(-2.5),
            F128::from_bits(0x3fff_0000_0000_0000_0000_0000_0000_0001),
        ];
        check_all_routines(&xs, &bvals, F128::PI);
    }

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

    /// Regression tests for review findings in `ext`/`f128`:
    /// - `bessel_asymp` skipping cutoff for extreme `nu` (`jn(i32::MAX, ~2^201)`),
    /// - 384-bit Payne-Hanek cancellation near `F128::PI` and multiples,
    /// - `erfc` crossover lowered to `4.5`,
    /// - `atan2` small-quotient accuracy (`2^-40` and `2^-70`).
    #[test]
    fn f128_mpfr_review_regressions() {
        // Extreme-order Bessel asymptotic (was 3.6M ULP before nu_bits cutoff fix).
        let x_bessel = F128::from_bits(0x40c8_8000_0000_0000_0007_6868_fe19_3566);
        let mut r_jn = f128_to_mpfr(x_bessel);
        r_jn.jn_round(i32::MAX, Round::Nearest);
        let err = ulp_err_f128(jn(i32::MAX, x_bessel), &r_jn);
        assert!(
            err < 1.0,
            "f128::jn(i32::MAX, {x_bessel:?}): err {err:.4} ULP"
        );

        // Heavy cancellation near pi and multiples of pi/2 (exercises 384-bit Payne-Hanek).
        for x in [
            F128::PI,
            nextafter(F128::PI, F128::ZERO),
            nextafter(F128::PI, F128::INFINITY),
            scalbn(F128::PI, -1),
            scalbn(F128::PI, 20),
            scalbn(F128::PI, 100),
            F128::from_bits(0x4001_921f_b544_42d1_8469_898c_c517_01b8), // 2*pi
        ] {
            let mut rs = f128_to_mpfr(x);
            rs.sin_round(Round::Nearest);
            assert!(ulp_err_f128(sin(x), &rs) < 1.0, "sin({x:?})");
            let mut rc = f128_to_mpfr(x);
            rc.cos_round(Round::Nearest);
            assert!(ulp_err_f128(cos(x), &rc) < 1.0, "cos({x:?})");
            let mut rt = f128_to_mpfr(x);
            rt.tan_round(Round::Nearest);
            assert!(ulp_err_f128(tan(x), &rt) < 1.0, "tan({x:?})");
        }

        // erfc around the lowered 4.5 crossover (4.4 .. 6.6).
        for i in 44..=66 {
            let x = F128::from_f64(i as f64 * 0.1);
            let mut re = f128_to_mpfr(x);
            re.erfc_round(Round::Nearest);
            let err = ulp_err_f128(erfc(x), &re);
            assert!(err < 1.0, "erfc({x:?}): err {err:.4} ULP");
        }

        // atan2 small-quotient accuracy (previously hit premature SMALL_EXP nudge at -61).
        for shift in [-40, -61, -70, -95, -97] {
            let y = scalbn(F128::ONE, shift);
            let mut ra = f128_to_mpfr(y);
            ra.atan2_round(&f128_to_mpfr(F128::ONE), Round::Nearest);
            let err = ulp_err_f128(atan2(y, F128::ONE), &ra);
            assert!(err < 1.0, "atan2(2^{shift}, 1): err {err:.4} ULP");
        }
    }

    #[cfg(all(
        any(target_os = "linux", target_os = "macos"),
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn f128_directed_rounding_modes() {
        crate::math::ext::test_support::mpfr::check_directed_rounding::<F128>();
    }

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
            check_proptest_case(x, y);
        }
    }
}
