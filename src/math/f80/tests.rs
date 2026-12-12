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

    // Pseudo-denormal: exp == 0, int_bit == 1 -> finite 2^-16382 * (mant / 2^63),
    // classified as `FP_NORMAL` by glibc `__fpclassifyl`.
    let pseudo_denorm = F80::from_bits(0x8000_0000_0000_0000, 0x0000);
    assert!(pseudo_denorm.is_finite());
    assert!(pseudo_denorm.is_normal());
    assert!(!pseudo_denorm.is_subnormal());
    assert_eq!(fpclassify(pseudo_denorm), FP_NORMAL);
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

    // TGAMMA_UNDERFLOW boundary: just below -1765.0 has even floor (-1766), so
    // Gamma(x) > 0 and is still a nonzero positive subnormal in F80.
    let x_sub = nextafter(F80::from_f64(-1765.0), F80::NEG_INFINITY);
    let g_sub = tgamma(x_sub);
    assert!(
        g_sub.is_subnormal() && g_sub.is_sign_positive(),
        "tgamma({x_sub:?}) = {g_sub:?}"
    );

    // Trait & const ergonomics: Default, Rem, *Assign, From, const from_i64/from_u64, predicates.
    const C_I64: F80 = F80::from_i64(-42);
    const C_U64: F80 = F80::from_u64(42);
    assert_eq!(C_I64 + C_U64, F80::default());
    assert!(F80::ZERO.is_sign_positive() && !F80::NEG_ZERO.is_sign_positive());
    assert!(F80::ONE.is_normal() && !F80::MIN_SUBNORMAL.is_normal());
    assert!(F80::MIN_SUBNORMAL.is_subnormal() && !F80::ZERO.is_subnormal());
    let mut v = F80::from(5.5f64);
    v %= F80::from(2i32);
    assert_eq!(v, F80::from(1.5f32));
    v += F80::from(2u32);
    v -= F80::from(1i64);
    v *= F80::from(4u64);
    v /= F80::TWO;
    assert_eq!(v, F80::from_u64(5));
}

#[cfg(feature = "mpfr")]
mod mpfr_f80 {
    use super::*;
    use crate::math::ext::test_support::mpfr::{check_all_routines, check_proptest_case};
    use proptest::prelude::*;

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
        let bvals = [
            F80::from_f64(0.3),
            F80::from_f64(1.7),
            F80::PI,
            F80::from_f64(-2.5),
            F80::from_bits(0x8000_0000_0000_0001, 0x3fff),
        ];
        check_all_routines(&xs, &bvals, F80::PI);
    }

    #[cfg(all(
        any(target_os = "linux", target_os = "macos"),
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn f80_directed_rounding_modes() {
        crate::math::ext::test_support::mpfr::check_directed_rounding::<F80>();
    }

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
            check_proptest_case(x, y);
        }
    }
}
