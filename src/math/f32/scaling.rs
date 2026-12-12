//! `f32` scaling and decomposition: `frexp`, `ldexp`, `scalbn`, `scalbln`, `logb`, `ilogb`, `modf`.

use super::copysign;
use super::utils::{
    div_by_zero, keep, opaque, overflow, quiet, quiet_if_nan, raise_invalid, underflow,
};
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
        return (quiet_if_nan(x), 0);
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
pub fn scalbn(x: f32, n: i32) -> f32 {
    const TWOM25: f32 = f32::from_bits(0x3300_0000); // 2^-25

    if n == 0 {
        return quiet_if_nan(x);
    }

    let mut ix = x.to_bits();
    let ax = ix & !SIGN_BIT;
    let mut k = (ax >> 23) as i32;
    if k == 0 {
        if ax == 0 {
            return x;
        }
        // Normalize subnormal on the bits so no FP operation can raise spurious flags.
        let s = (ax.leading_zeros() as i32) - 8;
        ix = (ix & SIGN_BIT) | ((ax << s) & MANT_MASK);
        k = 1 - s;
    } else if k == 0xff {
        return quiet_if_nan(x);
    }

    let k = i64::from(k) + i64::from(n);
    if k > 0xfe {
        return overflow((ix >> 31) != 0);
    }
    if k > 0 {
        return f32::from_bits((ix & (SIGN_BIT | MANT_MASK)) | ((k as u32) << 23));
    }
    if k <= -25 {
        return underflow((ix >> 31) != 0);
    }
    let res_bits = (ix & (SIGN_BIT | MANT_MASK)) | (((k + 25) as u32) << 23);
    keep(opaque(f32::from_bits(res_bits)) * TWOM25)
}

/// Alias for [`scalbn`].
#[inline]
pub fn ldexp(x: f32, n: i32) -> f32 {
    scalbn(x, n)
}

/// Scale `x` by `2^n` where `n` is `i64`.
#[inline]
pub fn scalbln(x: f32, n: i64) -> f32 {
    scalbn(x, n.clamp(-512, 512) as i32)
}

/// Unbiased base-2 exponent of a finite nonzero `f32` magnitude `ax`.
#[inline(always)]
fn unbiased_exp(ax: u32) -> i32 {
    let e = (ax >> 23) as i32;
    if e == 0 {
        -126 - ((ax.leading_zeros() as i32) - 8)
    } else {
        e - 127
    }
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
    unbiased_exp(ax) as f32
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
    unbiased_exp(ax)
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
