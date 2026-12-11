//! Scaling helpers: frexp/ldexp/scalbn/scalbln.
//!
//! Implements exponent extraction and adjustment via IEEE-754 bit fields.
//! Subnormals are normalized on the bits (`subnormal_times_2p54_bits`), so no
//! floating-point operation can raise a spurious exception.

use super::utils::quiet_nan;
use super::{overflow, subnormal_times_2p54_bits, underflow};

/// (m, e) with x = m 2^e and 0.5 <= |m| < 1 (m = x for 0, inf and NaN).
#[inline(always)]
pub fn frexp(x: f64) -> (f64, i32) {
    let ux = x.to_bits();
    let e = ((ux >> 52) & 0x7ff) as i32;
    if e == 0 {
        if x == 0.0 {
            return (x, 0);
        }
        let uy = subnormal_times_2p54_bits(ux);
        let ey = ((uy >> 52) & 0x7ff) as i32;
        let exp = ey - 1022 - 54;
        let mant = (uy & 0x800f_ffff_ffff_ffffu64) | (0x3feu64 << 52);
        return (f64::from_bits(mant), exp);
    }
    if e == 0x7ff {
        // Quiets a NaN (inf is returned as is).
        return (if x.is_nan() { quiet_nan(x) } else { x }, 0);
    }
    let exp = e - 1022;
    let mant = (ux & 0x800f_ffff_ffff_ffffu64) | (0x3feu64 << 52);
    (f64::from_bits(mant), exp)
}

/// x 2^n.
///
/// Follows the SunPro `fdlibm` `s_scalbn` algorithm:
/// Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
/// Developed at SunPro, a Sun Microsystems, Inc. business.
/// Permission to use, copy, modify, and distribute this software is freely
/// granted, provided that this notice is preserved. See `THIRD_PARTY_NOTICES`.
#[inline(always)]
pub fn scalbn(x: f64, n: i32) -> f64 {
    const TWOM54: f64 = f64::from_bits(0x3c90_0000_0000_0000);

    if n == 0 {
        return if x.is_nan() { quiet_nan(x) } else { x };
    }

    let mut ix = x.to_bits();
    let mut k = ((ix >> 52) & 0x7ff) as i32;
    if k == 0 {
        if (ix & 0x000f_ffff_ffff_ffff) == 0 {
            return x;
        }
        ix = subnormal_times_2p54_bits(ix);
        k = ((ix >> 52) & 0x7ff) as i32 - 54;
    }
    if k == 0x7ff {
        return if x.is_nan() { quiet_nan(x) } else { x };
    }

    let k = i64::from(k) + i64::from(n);
    if k > 0x7fe {
        return overflow(x.is_sign_negative());
    }
    if k > 0 {
        return f64::from_bits((ix & 0x800f_ffff_ffff_ffffu64) | ((k as u64) << 52));
    }
    if k <= -54 {
        return underflow(x.is_sign_negative());
    }
    let res_bits = (ix & 0x800f_ffff_ffff_ffffu64) | (((k + 54) as u64) << 52);
    f64::from_bits(res_bits) * TWOM54
}

/// x 2^n.
#[inline(always)]
pub fn ldexp(x: f64, n: i32) -> f64 {
    scalbn(x, n)
}

/// x 2^n.
#[inline(always)]
pub fn scalbln(x: f64, n: i64) -> f64 {
    // Beyond +-4096 every finite nonzero x overflows or underflows, so a
    // clamped n gives the same result, rounded in the current mode.
    scalbn(x, n.clamp(-4096, 4096) as i32)
}

#[cfg(test)]
mod tests {
    use super::scalbn;

    #[test]
    fn test_scalbn() {
        let values = [
            (1.0, 1),
            (1.0, -1),
            (1.0, 10),
            (1.0, -10),
            (core::f64::consts::PI, 5),
            (core::f64::consts::PI, -5),
            (1e-300, 10),
            (1e-300, -10),
        ];
        for &(x, n) in &values {
            let actual = scalbn(x, n);
            let expected = x * 2.0f64.powi(n);
            let diff = (actual - expected).abs();
            if expected != 0.0 {
                assert!(
                    diff / expected.abs() < 1e-15,
                    "scalbn({x}, {n}) failed: got {actual}, expected {expected}"
                );
            } else {
                assert_eq!(actual, 0.0);
            }
        }
    }
}

#[cfg(all(test, any(target_arch = "x86_64", target_arch = "aarch64")))]
mod inlined_flag_tests {
    use super::{frexp, scalbn};
    use crate::math::test_fenv::{INVALID, with_ieee_flags};
    use crate::math::{
        ceil, fdim, floor, fmax, fmin, logb, modf, nearbyint, nextafter, rint, round, trunc,
    };
    use core::hint::black_box as bb;

    /// The exact functions raise nothing for finite arguments, also when
    /// inlined with a constant argument: a NaN path's `x + x` or `x + y`
    /// must not run speculatively (it would raise OVERFLOW or INEXACT).
    #[test]
    fn exact_functions_raise_no_flags_when_inlined() {
        macro_rules! clean {
            ($e:expr) => {{
                let (_, flags) = with_ieee_flags(|| $e);
                assert_eq!(flags, 0, "{}: flags {flags:#x}", stringify!($e));
            }};
        }
        for bits in [
            0x7fe0_0000_0000_0123u64,
            0x7fef_ffff_ffff_ffff,
            0x4340_0000_0000_0001,
            0x0000_0000_0000_027c,
            0x3ff8_0000_0000_0000,
        ] {
            let x = f64::from_bits(bits);
            clean!(frexp(bb(x)).0);
            clean!(scalbn(bb(x), 0));
            clean!(modf(bb(x)).0);
            clean!(modf(bb(-x)).1);
            clean!(floor(bb(x)));
            clean!(ceil(bb(-x)));
            clean!(trunc(bb(x)));
            clean!(round(bb(x)));
            clean!(nearbyint(bb(x)));
            clean!(logb(bb(x)));
            clean!(fmax(bb(x), 1.0));
            clean!(fmin(bb(x), 1.0));
            clean!(fmax(bb(x), bb(x)));
            clean!(fdim(bb(1.0), bb(x).abs().max(1.0)));
            clean!(nextafter(bb(x), bb(x)));
        }
        clean!(rint(bb(f64::MAX)));
        clean!(fdim(bb(5e-324), 1e308));
        // A signaling NaN is still quieted, with INVALID.
        let snan = f64::from_bits(0x7ff0_0000_0000_0001);
        for f in [floor, ceil, trunc, round, rint, nearbyint, logb] {
            let (r, flags) = with_ieee_flags(|| f(bb(snan)));
            assert_eq!(r.to_bits(), 0x7ff8_0000_0000_0001);
            assert_eq!(flags, INVALID);
        }
        let (r, flags) = with_ieee_flags(|| fmax(bb(snan), 1.0));
        assert_eq!(r.to_bits(), 0x7ff8_0000_0000_0001);
        assert_eq!(flags, INVALID);
    }
}
