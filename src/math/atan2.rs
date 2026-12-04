//! atan2(y,x) implementation.
//!
//! Handles quadrants, signed zeros, and infinities explicitly, then reduces to
//! atan(|y|/|x|) using atan's double-double core. Matches glibc sign/edge
//! behavior.

use super::atan::atan_frac_dd;
use super::{PIO2_HI, atan, fasttwosum, fma_internal};

const PI: f64 = core::f64::consts::PI;
const PI_LO: f64 = 1.224_646_799_147_353_207_2e-16;
const PIO4: f64 = core::f64::consts::FRAC_PI_4;
const TWO_POW_M900: f64 = f64::from_bits(0x07b0_0000_0000_0000);
/// Biased exponent of 2^-900.
const TOP_M900: i32 = 0x07b;
const TWO_POW_M500: f64 = f64::from_bits(0x20b0_0000_0000_0000);
const TWO_POW_M600: f64 = f64::from_bits(0x1a70_0000_0000_0000);

/// `n / d` as a double-double, guarded against spurious over/underflow for
/// far-apart or tiny operands (the unusual path of `atan2`).
#[inline(always)]
fn div_hi_lo_careful(n: f64, d: f64) -> (f64, f64) {
    let r0 = n / d;
    if !r0.is_finite() {
        return (r0, 0.0);
    }
    if r0.abs() < TWO_POW_M900 {
        // The low part would underflow (spurious UNDERFLOW for a normal
        // result). It cannot affect rounding here: atan(r) = r to far below
        // half an ULP, and y / x is never exactly a rounding midpoint.
        return (r0, 0.0);
    }
    if n.is_subnormal() || d.is_subnormal() {
        return (r0, 0.0);
    }
    if n.abs() < TWO_POW_M900 {
        // n - r0 * d is ~2^-53 * |n| and would underflow. Form it with n and
        // r0 scaled up by 2^600 (exact exponent adjustments: both are normal,
        // and r0 < 2^424 since |d| >= 2^-1022), then scale the quotient back;
        // r_lo ~ 2^-53 * r0 >= 2^-953 stays normal.
        let n_s = f64::from_bits(n.to_bits() + (600u64 << 52));
        let r_s = f64::from_bits(r0.to_bits() + (600u64 << 52));
        let err_s = fma_internal(-r_s, d, n_s);
        return (r0, (err_s / d) * TWO_POW_M600);
    }
    let err = fma_internal(-r0, d, n);
    (r0, err / d)
}

#[inline(always)]
fn atan_with_correction_careful(r: f64, r_lo: f64) -> f64 {
    let z = atan(r);
    if !r.is_finite() {
        return z;
    }
    if r_lo == 0.0 {
        return z;
    }
    // For |r| < 2^-500, r * r would underflow (spurious UNDERFLOW) while
    // 1 + r^2 rounds to 1 anyway. Select the operand, not the result: LLVM
    // may evaluate both arms of a select, so `if tiny { 1.0 } else { 1.0 +
    // r * r }` still computed r * r.
    let rr = if r.abs() < TWO_POW_M500 { 0.0 } else { r };
    let denom = 1.0 + rr * rr;
    z + r_lo / denom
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
            return if x.is_sign_positive() {
                if y.is_sign_negative() { -PIO4 } else { PIO4 }
            } else if y.is_sign_negative() {
                -3.0 * PIO4
            } else {
                3.0 * PIO4
            };
        }
        return if x.is_sign_positive() {
            0.0_f64.copysign(y)
        } else if y.is_sign_negative() {
            -PI
        } else {
            PI
        };
    }

    if y.is_infinite() {
        return if y.is_sign_negative() {
            -PIO2_HI
        } else {
            PIO2_HI
        };
    }

    if x == 0.0 {
        if y == 0.0 {
            if x.is_sign_negative() {
                return if y.is_sign_negative() { -PI } else { PI };
            }
            return y;
        }
        return if y.is_sign_negative() {
            -PIO2_HI
        } else {
            PIO2_HI
        };
    }

    if y == 0.0 {
        if x.is_sign_positive() {
            return y;
        }
        return if y.is_sign_negative() { -PI } else { PI };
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

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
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
    let r = if x.is_sign_positive() {
        h + l
    } else {
        let mut e = 0.0;
        let sh = fasttwosum(PI, -h, &mut e);
        sh + (e + (PI_LO - l))
    };
    if y.is_sign_negative() { -r } else { r }
}

/// atan2 for far-apart exponents or tiny y, avoiding intermediate overflow
/// and underflow (which raised spurious flags) and returning the correctly
/// rounded +-pi/2 or +-pi where the quotient's contribution vanishes.
#[cold]
#[inline(never)]
fn atan2_unusual(y: f64, x: f64, ey: i32, ex: i32) -> f64 {
    // With |y/x| > 2^62 the result is +-pi/2, and with |y/x| < 2^-62 and
    // x < 0 it is +-pi: the neglected terms (about |x/y| or |y/x|, plus the
    // ~6e-17 / ~1.2e-16 tails of pi/2 and pi) stay below half an ULP.
    if ey - ex > 64 {
        return if y.is_sign_negative() {
            -PIO2_HI
        } else {
            PIO2_HI
        };
    }
    if ex - ey > 64 && x.is_sign_negative() {
        return if y.is_sign_negative() { -PI } else { PI };
    }

    if ex - ey > 64 {
        // x > 0 here, and |y/x| < 2^-62: atan2 = atan(y/x) ~ y/x.
        let (r, r_lo) = div_hi_lo_careful(y, x);
        return atan_with_correction_careful(r, r_lo);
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
