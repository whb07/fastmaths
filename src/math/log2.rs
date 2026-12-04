//! log2(x) implementation.
//!
//! Computes log2 as the double-double ln(x) times a double-double log2(e),
//! rounded once (ln(x) * LOG2_E rounded twice and reached 1.35 ULP).

use super::{fma_t, log::ln_dd};

const LOG2E_HI: f64 = f64::from_bits(0x3ff7_1547_652b_82fe);
const LOG2E_LO: f64 = f64::from_bits(0x3c77_77d0_ffda_0d24);

#[inline]
pub fn log2(x: f64) -> f64 {
    dispatch_fma!(log2_impl, log2_fma, x)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
unsafe fn log2_fma(x: f64) -> f64 {
    log2_impl::<true>(x)
}

#[inline]
fn log2_impl<const HW: bool>(x: f64) -> f64 {
    // One integer test for +-0, negatives, +inf and NaN (bits - 1 wraps for
    // +0, and every other special value is >= +inf's pattern minus one).
    if x.to_bits().wrapping_sub(1) >= 0x7ff0_0000_0000_0000 - 1 {
        return log2_special(x);
    }

    let (h, l) = ln_dd::<HW>(x);
    let p = h * LOG2E_HI;
    let e = fma_t::<HW>(h, LOG2E_HI, -p) + (h * LOG2E_LO + l * LOG2E_HI);
    p + e
}

#[cold]
#[inline(never)]
fn log2_special(x: f64) -> f64 {
    if x.is_nan() {
        return x + x;
    }
    if x == 0.0 {
        return f64::NEG_INFINITY;
    }
    if x < 0.0 {
        // NaN, raising INVALID.
        return super::domain_nan(x);
    }
    f64::INFINITY
}
