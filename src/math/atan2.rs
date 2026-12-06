//! atan2(y,x) implementation.
//!
//! Handles quadrants, signed zeros, and infinities explicitly, then reduces to
//! atan(|y|/|x|) using atan's double-double core. Matches glibc sign/edge
//! behavior.

use super::arch::{Rounding, rounding_mode};
use super::atan::atan_frac_dd;
use super::utils::{raise_underflow, round_constant_away, round_tiny};
use super::{PIO2_HI, fasttwosum};

const PI: f64 = core::f64::consts::PI;
const PI_LO: f64 = 1.224_646_799_147_353_207_2e-16;
const PIO4: f64 = core::f64::consts::FRAC_PI_4;
/// Biased exponent of 2^-900.
const TOP_M900: i32 = 0x07b;

/// Round atan(y / x) for x > 0 and |y / x| < 2^-64.
#[inline(always)]
fn atan2_tiny_ratio(y: f64, x: f64, ey: i32, ex: i32) -> f64 {
    const FRACTION: u64 = (1 << 52) - 1;
    let y_bits = y.to_bits();
    let numerator = (y_bits & FRACTION) | (u64::from(ey != 0) << 52);
    let denominator = (x.to_bits() & FRACTION) | (1 << 52);
    let denominator_twos = denominator.trailing_zeros();
    let odd_denominator = denominator >> denominator_twos;
    let significand = numerator / odd_denominator;

    // The relative correction is below 2^-128. A quotient of two 53-bit
    // significands can differ from a rounding boundary by less than that
    // only if it lands exactly on the boundary. Such quotients are dyadic.
    if significand * odd_denominator == numerator {
        let numerator_twos = significand.trailing_zeros();
        let exponent = ey.max(1) - ex + numerator_twos as i32 - denominator_twos as i32;
        if exponent >= -1074 {
            let quotient = y / x;
            return round_tiny(quotient, -quotient);
        }
        if exponent == -1075 && rounding_mode() == Rounding::Nearest {
            // At a subnormal midpoint the correction breaks the tie toward
            // zero. The odd significand is in units of half a subnormal.
            raise_underflow();
            let magnitude = (significand >> numerator_twos) >> 1;
            return f64::from_bits((y_bits & (1 << 63)) | magnitude);
        }
    }
    y / x
}

/// Arctangent of y/x using the signs of both to pick the quadrant, in [-pi, pi] (C99 Annex F special cases).
#[inline]
pub fn atan2(y: f64, x: f64) -> f64 {
    if y.is_nan() || x.is_nan() {
        // A NaN argument, quieted.
        return x + y;
    }

    if x.is_infinite() {
        if y.is_infinite() {
            let angle = if x.is_sign_positive() {
                PIO4
            } else {
                3.0 * PIO4
            };
            return round_constant_away(angle.copysign(y));
        }
        return if x.is_sign_positive() {
            0.0_f64.copysign(y)
        } else {
            round_constant_away(PI.copysign(y))
        };
    }

    if y.is_infinite() {
        return round_constant_away(PIO2_HI.copysign(y));
    }

    if x == 0.0 {
        if y == 0.0 {
            if x.is_sign_negative() {
                return round_constant_away(PI.copysign(y));
            }
            return y;
        }
        return round_constant_away(PIO2_HI.copysign(y));
    }

    if y == 0.0 {
        if x.is_sign_positive() {
            return y;
        }
        return round_constant_away(PI.copysign(y));
    }

    // Common case: exponents within 64 of each other and |y| >= 2^-900. Then
    // 2^-65 < |y/x| < 2^65, so neither the quotient nor its correction terms
    // can overflow or underflow, and the plain code below is safe.
    let ey = ((y.to_bits() >> 52) & 0x7ff) as i32;
    let ex = ((x.to_bits() >> 52) & 0x7ff) as i32;
    if (ey - ex).unsigned_abs() > 64 || ey < TOP_M900 {
        return atan2_unusual(y, x, ey, ex);
    }

    dispatch_fma!(atan2_common, atan2_common_fma, y, x, ex)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn atan2_common_fma(y: f64, x: f64, ex: i32) -> f64 {
    atan2_common::<true>(y, x, ex)
}

/// atan2 for nonzero finite y, x with exponents within 64 of each other and
/// |y| >= 2^-900; `ex` is x's biased exponent.
#[inline(always)]
fn atan2_common<const HW: bool>(y: f64, x: f64, ex: i32) -> f64 {
    // atan2 is invariant under scaling both operands by a power of two:
    // scale (exactly, on the bits) so |x| is in [1, 2) and |y| in
    // [2^-64, 2^66). Then theta = atan(|y| / |x|) in double-double, with the
    // quadrant shift by pi also in double-double, rounded once at the end.
    // (Rounding atan(y/x) to a double first and then adding pi reached
    // 1.26 ULP for x < 0.)
    let shift = ((ex - 0x3ff) as i64) << 52;
    let ay = f64::from_bits((y.to_bits() & 0x7fff_ffff_ffff_ffff).wrapping_sub(shift as u64));
    let ax = f64::from_bits((x.to_bits() & 0x7fff_ffff_ffff_ffff).wrapping_sub(shift as u64));
    let (h, l) = if ay <= ax {
        atan_frac_dd::<HW>(ay, 0.0, ax, 0.0, ay / ax, false)
    } else {
        atan_frac_dd::<HW>(ax, 0.0, ay, 0.0, ax / ay, true)
    };
    // pi - theta for x < 0. (A branch-free select of 0 or pi measured
    // slower here, even with random signs.)
    if x.is_sign_positive() {
        super::arc_precision::finish_atan(y, x, h, l)
    } else {
        let mut e = 0.0;
        let sh = fasttwosum(PI, -h, &mut e);
        super::arc_precision::finish_atan(y, x, sh, e + (PI_LO - l))
    }
}

/// atan2 for far-apart exponents or tiny y, avoiding intermediate overflow
/// and underflow (which raised spurious flags) and returning the correctly
/// rounded +-pi/2 or +-pi where the quotient's contribution vanishes.
#[cold]
#[inline(never)]
fn atan2_unusual(y: f64, x: f64, ey: i32, ex: i32) -> f64 {
    // With |y/x| > 2^62 the result is +-pi/2, and with |y/x| < 2^-62 and
    // x < 0 it is +-pi: the neglected terms (about |x/y| or |y/x|, plus the
    // ~6e-17 / ~1.2e-16 tails of pi/2 and pi) leave the magnitude above
    // the nearest double and below the next midpoint.
    if ey - ex > 64 {
        return round_constant_away(PIO2_HI.copysign(y));
    }
    if ex - ey > 64 && x.is_sign_negative() {
        return round_constant_away(PI.copysign(y));
    }

    if ex - ey > 64 {
        return atan2_tiny_ratio(y, x, ey, ex);
    }
    // Exponents within 64 but |y| < 2^-900: atan2 is invariant under scaling
    // both operands, so scale by 2^600 (exactly, on the bits, so nothing can
    // overflow even if speculated) into the common path's range. The scaled
    // |y| >= 2^-474, so this branch is not reached again.
    atan2(scale_up_600(y), scale_up_600(x))
}

/// `v * 2^600` for |v| < 2^400, computed exactly on the bits.
#[inline(always)]
fn scale_up_600(v: f64) -> f64 {
    let bits = v.to_bits();
    if bits & 0x7ff0_0000_0000_0000 == 0 {
        if bits << 1 == 0 {
            return v;
        }
        // Subnormal: normalize (times 2^54), then the remaining 2^546.
        return f64::from_bits(super::subnormal_times_2p54_bits(bits) + (546u64 << 52));
    }
    f64::from_bits(bits + (600u64 << 52))
}
