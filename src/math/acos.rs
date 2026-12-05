//! acos(x) implementation.
//!
//! Uses asin's double-double core: acos(x) = pi/2 - asin(x) for |x| < 1/2,
//! and acos(x) = 2 asin(s) or pi - 2 asin(s) with s = sqrt((1 - |x|) / 2)
//! for x >= 1/2 or x <= -1/2. The additions of pi/2 and pi are also in
//! double-double, so the result is rounded essentially once.

use super::asin::{asin_half_angle_dd, asin_small_dd};
use super::{PIO2_HI, PIO2_LO, fasttwosum, mla};

const PI_HI: f64 = core::f64::consts::PI;
const PI_LO: f64 = 1.224_646_799_147_353_207_2e-16;
static TINY: f64 = f64::from_bits(0x3870_0000_0000_0000); // 2^-120

/// Arccosine, in [0, pi]; NaN for |x| > 1.
#[inline]
pub fn acos(x: f64) -> f64 {
    dispatch_fma!(acos_impl, acos_fma, x)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
unsafe fn acos_fma(x: f64) -> f64 {
    acos_impl::<true>(x)
}

#[inline(always)]
fn acos_impl<const HW: bool>(x: f64) -> f64 {
    let ux = x.to_bits();
    let ax = f64::from_bits(ux & 0x7fff_ffff_ffff_ffff);
    let ix = (ax.to_bits() >> 32) as u32;

    if ix >= 0x3ff0_0000 {
        if ax == 1.0 {
            return if x < 0.0 { round_pi(PI_HI) } else { 0.0 };
        }
        // NaN (returned quieted, payload kept) or |x| > 1 (INVALID).
        return super::domain_nan(x);
    }
    if ix <= 0x3c60_0000 {
        // |x| <= 2^-57: acos(x) = pi/2 - x rounds to pi/2.
        return round_pi(PIO2_HI);
    }

    if ax < 0.5 {
        // pi/2 - asin(x), asin(x) = sign(x) asin(|x|): asin(|x|) < 1/2 <
        // pi/2, so the fast two-sum is exact.
        let (h, l) = asin_small_dd::<HW>(ax);
        let (h, l) = if ux >> 63 == 0 { (-h, -l) } else { (h, l) };
        let mut e = 0.0;
        let r = fasttwosum(PIO2_HI, h, &mut e);
        return r + (e + (PIO2_LO + l));
    }
    // 2 asin(s) for x > 0, pi - 2 asin(s) for x < 0 (2 asin(s) <= pi/3, so
    // the fast two-sum is exact). A branch-free select of 0 or pi measured
    // slower than this branch, as in atan2.
    let (h, l) = asin_half_angle_dd::<HW>(ax);
    if ux >> 63 == 0 {
        return 2.0 * h + 2.0 * l;
    }
    let mut e = 0.0;
    let r = fasttwosum(PI_HI, -2.0 * h, &mut e);
    r + (e + mla::<HW>(-2.0, l, PI_LO))
}

#[cold]
#[inline(never)]
fn round_pi(hi: f64) -> f64 {
    // The result is between hi and its midpoint to the next double.
    // SAFETY: reading a valid static. Keep the addition from folding so
    // it uses the active rounding mode and raises INEXACT.
    hi + unsafe { core::ptr::read_volatile(&TINY) }
}
