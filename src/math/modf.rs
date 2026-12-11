//! modf(x) implementation.
//!
//! Splits x into integral and fractional parts by clearing mantissa bits based
//! on exponent. Preserves sign of zero and handles NaN/Inf explicitly.

const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;

/// (fractional part, integral part) of x, both with the sign of x.
#[inline(always)]
pub fn modf(x: f64) -> (f64, f64) {
    let ux = x.to_bits();
    let e = ((ux >> 52) & 0x7ff) as i32;

    if e < 1023 {
        return (x, f64::from_bits(ux & SIGN_MASK));
    }

    if e >= 1023 + 52 {
        if (ux & !SIGN_MASK) > 0x7ff0_0000_0000_0000u64 {
            // NaN, quieted, in both parts.
            let q = super::utils::quiet_nan(x);
            return (q, q);
        }
        return (f64::from_bits(ux & SIGN_MASK), x);
    }

    let frac_bits = 52 - (e - 1023) as u32;
    let mask = (1u64 << frac_bits) - 1;
    if (ux & mask) == 0 {
        let frac = f64::from_bits(ux & SIGN_MASK);
        return (frac, x);
    }
    let int_bits = ux & !mask;
    let int = f64::from_bits(int_bits);
    // Exact; the volatile read keeps the subtraction on this path (run
    // speculatively on other inputs it could raise INEXACT).
    let frac = super::utils::opaque(x) - int;
    (frac, int)
}
