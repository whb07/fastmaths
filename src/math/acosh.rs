//! acosh(x) implementation.
//!
//! acosh(x) = ln(x + sqrt(x^2 - 1)) with x^2 - 1 formed exactly as a
//! double-double (no cancellation loss near 1), the argument kept as a
//! double-double (near 1 as 1 + u) and the logarithm taken of it, so the
//! result is rounded essentially once. Within 2^-20 of 1, a short series in
//! x - 1 instead; for x >= 2^32, acosh(x) = ln(2x) - 1/(4x^2) - ... is
//! ln(2x) to within 2^-18 ULP. (From 2^26, the omitted 1/(4x^2) reached
//! 0.011 ULP, enough to misround in the directed modes.)

use super::log::{ln_dd, ln_sum_with_sqrt_corr};
use super::{LN2_HI, LN2_LO, mul_err, residual, sqrt, two_sum};

/// Inverse hyperbolic cosine; NaN for x < 1.
#[inline]
pub fn acosh(x: f64) -> f64 {
    dispatch_fma!(acosh_impl, acosh_fma, x)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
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
        return f64::NAN;
    }
    let e = ((x.to_bits() >> 52) & 0x7ff) as i32;
    let (h, l) = if e >= 0x3ff + 32 {
        if e == 0x7ff {
            return x;
        }
        let (lh, ll) = ln_dd::<HW>(x);
        let (sh, se) = two_sum(lh, LN2_HI);
        (sh, se + (ll + LN2_LO))
    } else {
        if x < NEAR1 {
            return acosh_near1::<HW>(x - 1.0);
        }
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
    h + l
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
fn acosh_near1<const HW: bool>(d: f64) -> f64 {
    if d == 0.0 {
        return 0.0; // x == 1, +0 in every rounding mode
    }
    let t = 2.0 * d;
    let s = sqrt(t);
    let corr = residual::<HW>(s, s, t) / (s + s);
    s + (corr + s * (d * (C1 + d * C2)))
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
}
