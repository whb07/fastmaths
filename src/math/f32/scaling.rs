//! `f32` scaling and decomposition: `frexp`, `ldexp`, `scalbn`, `scalbln`, `logb`, `ilogb`, `modf`.

use super::copysign;
use super::utils::quiet;
use super::utils::{div_by_zero, keep, opaque, overflow, raise_invalid, underflow};
use super::{EXP_MASK, MANT_MASK, SIGN_BIT};

/// glibc-compatible `FP_ILOGB0` and `FP_ILOGBNAN` constants.
pub use super::super::{FP_ILOGB0, FP_ILOGBNAN};

/// Split `x` into normalized mantissa `m` in `[0.5, 1.0)` and base-2 exponent `e`
/// so `x = m * 2^e`.
#[inline]
pub fn frexp(x: f32) -> (f32, i32) {
    let mut u = x.to_bits();
    let ax = u & !SIGN_BIT;
    if ax == 0 || ax >= EXP_MASK {
        return (if ax > EXP_MASK { quiet(x) } else { x }, 0);
    }
    let mut e = (ax >> 23) as i32;
    if e == 0 {
        // Subnormal: normalize via integer shift (no FP flags).
        let s = (ax.leading_zeros() as i32) - 8;
        let m = (ax << s) & MANT_MASK;
        u = (u & SIGN_BIT) | m | (126u32 << 23);
        return (f32::from_bits(u), 1 - 126 - s);
    }
    e -= 126;
    u = (u & (SIGN_BIT | MANT_MASK)) | (126u32 << 23);
    (f32::from_bits(u), e)
}

/// Scale `x` by `2^n` with exact IEEE 754 rounding and flags.
#[inline]
pub fn scalbn(mut x: f32, mut n: i32) -> f32 {
    let u = x.to_bits();
    let ax = u & !SIGN_BIT;
    if ax == 0 || ax >= EXP_MASK {
        return if ax > EXP_MASK { quiet(x) } else { x };
    }
    if n == 0 {
        return x;
    }
    const TWO_POW_127: f32 = f32::from_bits(0x7f00_0000); // 2^127
    const TWO_POW_NEG_126: f32 = f32::from_bits(0x0080_0000); // 2^-126
    const TWO_POW_24: f32 = f32::from_bits(0x4b80_0000); // 2^24

    if n > 127 {
        x = opaque(x) * TWO_POW_127;
        n -= 127;
        if n > 127 {
            x = opaque(x) * TWO_POW_127;
            n -= 127;
            if n > 127 {
                n = 127;
            }
        }
    } else if n < -126 {
        // Scale in steps without double-rounding by keeping an intermediate factor above subnormal.
        x = opaque(x) * (TWO_POW_NEG_126 * TWO_POW_24); // 2^-102
        n += 102;
        if n < -126 {
            x = opaque(x) * (TWO_POW_NEG_126 * TWO_POW_24);
            n += 102;
            if n < -126 {
                // Guaranteed underflow below 2^-150; clamp to -126 so final multiply underflows cleanly.
                if n < -150 {
                    return underflow((u >> 31) != 0);
                }
                x = opaque(x) * (TWO_POW_NEG_126 * TWO_POW_24);
                n += 102;
            }
        }
    }
    let scale = f32::from_bits(((127 + n) as u32) << 23);
    let r = keep(opaque(x) * scale);
    if !r.is_finite() {
        return overflow((u >> 31) != 0);
    }
    r
}

/// Alias for [`scalbn`].
#[inline]
pub fn ldexp(x: f32, n: i32) -> f32 {
    scalbn(x, n)
}

/// Scale `x` by `2^n` where `n` is `i64`.
#[inline]
pub fn scalbln(x: f32, n: i64) -> f32 {
    let clamped = n.clamp(i32::MIN as i64, i32::MAX as i64) as i32;
    scalbn(x, clamped)
}

/// Unbiased base-2 exponent of `x` as `f32`.
#[inline]
pub fn logb(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax == 0 {
        return div_by_zero(-1.0);
    }
    if ax >= EXP_MASK {
        return if ax == EXP_MASK {
            f32::INFINITY
        } else {
            quiet(x)
        };
    }
    let e = (ax >> 23) as i32;
    if e == 0 {
        let s = (ax.leading_zeros() as i32) - 8;
        (-126 - s) as f32
    } else {
        (e - 127) as f32
    }
}

/// Unbiased base-2 exponent of `x` as `i32` (matches glibc `FP_ILOGB0`/`FP_ILOGBNAN` and raises `INVALID` on 0/Inf/NaN).
#[inline]
pub fn ilogb(x: f32) -> i32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax == 0 {
        raise_invalid();
        return FP_ILOGB0;
    }
    if ax >= EXP_MASK {
        raise_invalid();
        return if ax == EXP_MASK {
            i32::MAX
        } else {
            FP_ILOGBNAN
        };
    }
    let e = (ax >> 23) as i32;
    if e == 0 {
        let s = (ax.leading_zeros() as i32) - 8;
        -126 - s
    } else {
        e - 127
    }
}

/// Split `x` into `(fractional, integral)` parts, both with the sign of `x`.
#[inline]
pub fn modf(x: f32) -> (f32, f32) {
    let u = x.to_bits();
    let ax = u & !SIGN_BIT;
    if ax >= EXP_MASK {
        if ax == EXP_MASK {
            return (copysign(0.0, x), x);
        }
        let q = quiet(x);
        return (q, q);
    }
    let e = ((ax >> 23) as i32) - 127;
    if e < 0 {
        return (x, copysign(0.0, x));
    }
    if e >= 23 {
        return (copysign(0.0, x), x);
    }
    let mask = (1u32 << (23 - e)) - 1;
    if (u & mask) == 0 {
        return (copysign(0.0, x), x);
    }
    let i = f32::from_bits(u & !mask);
    // Exact; the volatile read keeps the subtraction on this path (run
    // speculatively on other inputs it could raise INEXACT).
    (opaque(x) - i, i)
}
