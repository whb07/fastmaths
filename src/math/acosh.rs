//! acosh(x) implementation.
//!
//! acosh(x) = ln(x + sqrt(x^2 - 1)) with x^2 - 1 formed exactly as a
//! double-double (no cancellation loss near 1), the argument kept as a
//! double-double (near 1 as 1 + u) and the logarithm taken of it, so the
//! result is rounded essentially once. Within 2^-20 of 1, use a short
//! series in x - 1. For x >= 4, evaluate ln(2x) plus a series in 1/x².
//! For x >= 2^32, acosh(x) = ln(2x) - 1/(4x^2) - ... is
//! ln(2x) to within 2^-18 ULP. Directed results close to a rounding
//! boundary use a fixed-point evaluation.

use super::log::{ln_dd, ln_inverse_hyperbolic_large, ln_sum_with_sqrt_corr};
use super::{LN2_HI, LN2_LO, mul_err, residual, sqrt, two_sum};

/// Inverse hyperbolic cosine; NaN for x < 1.
#[inline]
pub fn acosh(x: f64) -> f64 {
    dispatch_fma!(acosh_impl, acosh_fma, x)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn acosh_fma(x: f64) -> f64 {
    acosh_impl::<true>(x)
}

#[inline(always)]
fn acosh_impl<const HW: bool>(x: f64) -> f64 {
    if x.is_nan() {
        return x + x;
    }
    if x < 1.0 {
        return super::domain_nan(x);
    }
    let e = ((x.to_bits() >> 52) & 0x7ff) as i32;
    let (h, l) = if e >= 0x3ff + 32 {
        if e == 0x7ff {
            return x;
        }
        let (lh, ll) = ln_dd::<HW>(x);
        let (sh, se) = two_sum(lh, LN2_HI);
        (sh, se + (ll + LN2_LO))
    } else if x >= 4.0 {
        ln_inverse_hyperbolic_large::<HW, true>(x)
    } else if x < NEAR1 {
        if x == 1.0 {
            return 0.0;
        }
        acosh_near1::<HW>(x - 1.0)
    } else {
        let zh = x * x;
        let zl = mul_err::<HW>(x, x, zh);
        let (wh, we) = two_sum(zh, -1.0);
        // s = sqrt(wh), err = w - s^2 (exact), so sqrt(w) = s + err / (2s).
        // (When rounding upward, wh can be ulp(1) above x^2 - 1; for
        // x >= NEAR1 that is below 2^-33 of it and the first-order
        // correction still holds to 2^-69.)
        let s = sqrt(wh);
        let err = residual::<HW>(s, s, wh) + (we + zl);
        if x < 2.0 {
            // Argument 1 + u with u = (x - 1) + s; x - 1 is exact here.
            let (uh, ue) = two_sum(x - 1.0, s);
            let (ah, ae) = two_sum(1.0, uh);
            ln_sum_with_sqrt_corr::<HW>(ah, ae + ue, s, err)
        } else {
            let (ah, ae) = two_sum(x, s);
            ln_sum_with_sqrt_corr::<HW>(ah, ae, s, err)
        }
    };
    super::log_precision::finish_acosh(x, h, l)
}

/// 1 + 2^-20: below it, acosh(1 + d) by its series in d.
const NEAR1: f64 = f64::from_bits(0x3ff0_0001_0000_0000);
const C1: f64 = -1.0 / 12.0;
const C2: f64 = 3.0 / 160.0;

/// acosh(1 + d) = sqrt(2d) (1 - d/12 + 3d^2/160 - 5d^3/896 + ...) for
/// 0 <= d < 2^-20, where the omitted terms are below 2^-67 relative. sqrt(2d)
/// is s + (2d - s^2) / (2s) with the residual exact, and the sum is rounded
/// once.
#[cold]
#[inline(never)]
fn acosh_near1<const HW: bool>(d: f64) -> (f64, f64) {
    let t = 2.0 * d;
    let s = sqrt(t);
    let corr = residual::<HW>(s, s, t) / (s + s);
    (s, corr + s * (d * (C1 + d * C2)))
}

#[cfg(all(
    test,
    target_os = "linux",
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
mod directed_tests {
    use super::acosh;
    use core::hint::black_box;

    unsafe extern "C" {
        fn fesetround(round: i32) -> i32;
    }
    // to nearest, downward, upward, toward zero (glibc's <fenv.h> values)
    #[cfg(target_arch = "x86_64")]
    const MODES: [i32; 4] = [0, 0x400, 0x800, 0xc00];
    #[cfg(target_arch = "aarch64")]
    const MODES: [i32; 4] = [0, 0x80_0000, 0x40_0000, 0xc0_0000];

    fn in_mode(mode: i32, x: f64) -> f64 {
        unsafe { fesetround(mode) };
        let r = black_box(acosh(black_box(x)));
        unsafe { fesetround(MODES[0]) };
        r
    }

    /// Near 1 the directed results bracket the nearest one, an ULP apart.
    /// (x^2 - 1 from x^2 rounded upward was up to 2^-52 off, which made
    /// acosh(1 + 2^-52) 2% too large rounding upward.)
    #[test]
    fn acosh_near_one_directed() {
        for k in [
            1u64,
            2,
            3,
            1000,
            1 << 20,
            (1 << 32) - 1,
            1 << 32,
            (1 << 32) + 1,
            1 << 40,
            1 << 50,
        ] {
            let x = 1.0 + k as f64 * f64::EPSILON;
            let [near, down, up, zero] = MODES.map(|m| in_mode(m, x));
            assert!(
                down <= near && near <= up,
                "acosh({x:e}): {down:e} {near:e} {up:e}"
            );
            assert!(
                up == down || up == down.next_up(),
                "acosh({x:e}): {down:e} {up:e}"
            );
            assert_eq!(zero, down, "acosh({x:e})");
        }
        for mode in MODES {
            assert_eq!(in_mode(mode, 1.0).to_bits(), 0, "acosh(1) is +0");
        }
    }

    #[test]
    fn acosh_raises_invalid_outside_its_domain() {
        use crate::math::test_fenv::with_ieee_flags;

        for x in [
            f64::NEG_INFINITY,
            -1.0,
            -0.0,
            0.0,
            f64::from_bits(1),
            1.0f64.next_down(),
        ] {
            let (actual, flags) = with_ieee_flags(|| acosh(black_box(x)));
            assert!(actual.is_nan(), "acosh({x:e})");
            assert_eq!(flags, 1, "acosh({x:e}) should raise INVALID");
        }
        for (x, expected) in [(1.0, 0.0f64), (f64::INFINITY, f64::INFINITY)] {
            let (actual, flags) = with_ieee_flags(|| acosh(black_box(x)));
            assert_eq!(actual.to_bits(), expected.to_bits(), "acosh({x:e})");
            assert_eq!(flags, 0, "acosh({x:e})");
        }
    }

    #[cfg(feature = "mpfr")]
    #[test]
    fn acosh_resolves_directed_rounding_boundaries() {
        use rug::{Float, float::Round};

        for x in [
            1.0f64.next_up(),
            super::NEAR1.next_down(),
            super::NEAR1,
            f64::from_bits(0x3ff0_0185_b999_71a8),
            f64::from_bits(0x3ff6_5e30_b421_1299),
            f64::from_bits(0x4000_f685_cffc_6205),
            4.0f64.next_down(),
            4.0,
            4.0f64.next_up(),
            8.0,
            (4_294_967_296.0f64).next_down(),
            4_294_967_296.0,
            f64::from_bits(0x4209_6029_ef42_14c9),
            f64::MAX,
        ] {
            let reference = Float::with_val(256, x).acosh();
            for (mode, round) in
                MODES
                    .into_iter()
                    .skip(1)
                    .zip([Round::Down, Round::Up, Round::Zero])
            {
                assert_eq!(
                    in_mode(mode, x).to_bits(),
                    reference.to_f64_round(round).to_bits(),
                    "acosh({x:e}) in mode {mode:#x}"
                );
            }
        }
    }
}
