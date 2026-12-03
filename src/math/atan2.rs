//! atan2(y,x) implementation.
//!
//! Handles quadrants, signed zeros, and infinities explicitly, then reduces to
//! atan(y/x) using the atan polynomial core. Matches glibc sign/edge behavior.

use super::atan::{AT, ATANHI, ATANLO};
use super::{PIO2_HI, atan, fma_internal, two_sum};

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

#[inline]
pub fn atan2(y: f64, x: f64) -> f64 {
    if y.is_nan() || x.is_nan() {
        return f64::NAN;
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

    // y / x as a double-double, atan of it as a double-double, and the
    // quadrant shift by pi also in double-double, rounded once at the end.
    // (Rounding atan(y/x) to a double first and then adding pi reached
    // 1.26 ULP for x < 0.)
    let rh = y / x;
    let rl = fma_internal(-rh, x, y) / x;
    let (zh, zl) = atan_dd(rh, rl);
    if x.is_sign_positive() {
        return zh + zl;
    }
    let (ph, pl) = if y.is_sign_negative() {
        (-PI, -PI_LO)
    } else {
        (PI, PI_LO)
    };
    let (sh, se) = two_sum(ph, zh);
    sh + (se + (pl + zl))
}

/// atan(rh + rl) as a double-double, for 2^-66 < |rh| < 2^66 with |rl| at
/// most half an ULP of rh. Same reduction and polynomial as `atan`, but the
/// reduced argument t = (a - c) / (1 + c a) and the final sum c' + t - t S
/// are kept in double-double; only the small t * S term is single precision.
#[inline(always)]
fn atan_dd(rh: f64, rl: f64) -> (f64, f64) {
    let neg = rh.is_sign_negative();
    let (ah, al) = if neg { (-rh, -rl) } else { (rh, rl) };
    let ix = (ah.to_bits() >> 32) as u32;

    // Reduced argument (th, tl) and interval id (-1: no reduction).
    let (id, th, tl) = if ix < 0x3fdc_0000 {
        // |r| < 7/16
        (-1, ah, al)
    } else if ix < 0x4003_8000 {
        // 7/16 <= |r| < 39/16: t = (a - c) / (1 + c a). a - c is exact
        // (Sterbenz: c/2 <= a <= 2c on each interval).
        let (id, c) = if ix < 0x3fe6_0000 {
            (0, 0.5)
        } else if ix < 0x3ff3_0000 {
            (1, 1.0)
        } else {
            (2, 1.5)
        };
        let nh = ah - c;
        let pc = c * ah;
        let pc_err = fma_internal(c, ah, -pc);
        let (dh, de) = two_sum(1.0, pc);
        let dl = de + pc_err + c * al;
        let th = nh / dh;
        let tl = (fma_internal(-th, dh, nh) + al - th * dl) / dh;
        (id, th, tl)
    } else {
        // |r| >= 39/16: t = -1 / a.
        let q = 1.0 / ah;
        let ql = (fma_internal(-q, ah, 1.0) - q * al) * q;
        (3, -q, -ql)
    };

    let z = th * th;
    let w = z * z;
    let s1 = z * (AT[0] + w * (AT[2] + w * (AT[4] + w * (AT[6] + w * (AT[8] + w * AT[10])))));
    let s2 = w * (AT[1] + w * (AT[3] + w * (AT[5] + w * (AT[7] + w * AT[9]))));
    // atan(t) = t - t * S with |S| < 0.07.
    let tail = tl - th * (s1 + s2);
    let (h, l) = if id < 0 {
        two_sum(th, tail)
    } else {
        let (sh, se) = two_sum(ATANHI[id as usize], th);
        (sh, se + (ATANLO[id as usize] + tail))
    };
    if neg { (-h, -l) } else { (h, l) }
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
