//! Scaling helpers: frexp/ldexp/scalbn/scalbln.
//!
//! Implements exponent extraction and adjustment via IEEE-754 bit fields.
//! Subnormals are normalized on the bits (`subnormal_times_2p54_bits`), so no
//! floating-point operation can raise a spurious exception.

use super::{f64_from_bits, f64_to_bits, scalbn_internal};

/// (m, e) with x = m 2^e and 0.5 <= |m| < 1 (m = x for 0, inf and NaN).
#[inline(always)]
pub fn frexp(x: f64) -> (f64, i32) {
    let ux = f64_to_bits(x);
    let e = ((ux >> 52) & 0x7ff) as i32;
    if e == 0 {
        if x == 0.0 {
            return (x, 0);
        }
        let uy = super::subnormal_times_2p54_bits(ux);
        let ey = ((uy >> 52) & 0x7ff) as i32;
        let exp = ey - 1022 - 54;
        let mant = (uy & 0x800f_ffff_ffff_ffffu64) | (0x3feu64 << 52);
        return (f64_from_bits(mant), exp);
    }
    if e == 0x7ff {
        // x + x quiets a NaN (inf is returned as is).
        return (x + x, 0);
    }
    let exp = e - 1022;
    let mant = (ux & 0x800f_ffff_ffff_ffffu64) | (0x3feu64 << 52);
    (f64_from_bits(mant), exp)
}

/// x 2^n.
#[inline(always)]
pub fn ldexp(x: f64, n: i32) -> f64 {
    scalbn_internal(x, n)
}

/// x 2^n.
#[inline(always)]
pub fn scalbn_public(x: f64, n: i32) -> f64 {
    scalbn_internal(x, n)
}

/// x 2^n.
#[inline(always)]
pub fn scalbln(x: f64, n: i64) -> f64 {
    if !x.is_finite() || x == 0.0 {
        // x + x quiets a NaN and is exact for inf and +-0.
        return x + x;
    }
    // Beyond +-4096 every finite nonzero x overflows or underflows, so a
    // clamped n gives the same result, rounded in the current mode.
    scalbn_internal(x, n.clamp(-4096, 4096) as i32)
}
