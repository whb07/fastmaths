//! acosh(x) implementation.
//!
//! acosh(x) = ln(x + sqrt(x^2 - 1)) with x^2 - 1 formed exactly as a
//! double-double (no cancellation loss near 1), the argument kept as a
//! double-double (near 1 as 1 + u) and the logarithm taken of it, so the
//! result is rounded essentially once. For x >= 2^26, acosh(x) = ln(2x) to
//! well below an ULP.

use super::log::{ln_dd, ln_sum_with_sqrt_corr};
use super::{LN2_HI, LN2_LO, fma_internal, sqrt, two_sum};

#[inline(always)]
pub fn acosh(x: f64) -> f64 {
    if x.is_nan() {
        return x + x;
    }
    if x < 1.0 {
        return f64::NAN;
    }
    let e = ((x.to_bits() >> 52) & 0x7ff) as i32;
    let (h, l) = if e >= 0x3ff + 26 {
        if e == 0x7ff {
            return x;
        }
        let (lh, ll) = ln_dd(x);
        let (sh, se) = two_sum(lh, LN2_HI);
        (sh, se + (ll + LN2_LO))
    } else {
        let zh = x * x;
        let zl = fma_internal(x, x, -zh);
        let (wh, we) = two_sum(zh, -1.0);
        let wl = we + zl;
        if wh == 0.0 {
            return 0.0; // x == 1
        }
        // s = sqrt(wh), err = w - s^2 (exact), so sqrt(w) = s + err / (2s).
        let s = sqrt(wh);
        let err = fma_internal(-s, s, wh) + wl;
        if x < 2.0 {
            // Argument 1 + u with u = (x - 1) + s; x - 1 is exact here.
            let (uh, ue) = two_sum(x - 1.0, s);
            let (ah, ae) = two_sum(1.0, uh);
            ln_sum_with_sqrt_corr(ah, ae + ue, s, err)
        } else {
            let (ah, ae) = two_sum(x, s);
            ln_sum_with_sqrt_corr(ah, ae, s, err)
        }
    };
    h + l
}
