//! log2(x) implementation.
//!
//! Computes log2 as the double-double ln(x) times a double-double log2(e),
//! rounded once (ln(x) * LOG2_E rounded twice and reached 1.35 ULP).

use super::{fma_internal, log::ln_dd};

const LOG2E_HI: f64 = f64::from_bits(0x3ff7_1547_652b_82fe);
const LOG2E_LO: f64 = f64::from_bits(0x3c77_77d0_ffda_0d24);

#[inline]
pub fn log2(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }
    if x == 0.0 {
        return f64::NEG_INFINITY;
    }
    if x < 0.0 {
        return f64::NAN;
    }
    if x.is_infinite() {
        return f64::INFINITY;
    }

    let (h, l) = ln_dd(x);
    let p = h * LOG2E_HI;
    let e = fma_internal(h, LOG2E_HI, -p) + (h * LOG2E_LO + l * LOG2E_HI);
    p + e
}
