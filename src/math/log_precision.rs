//! Directed rounding for the logarithms of positive binary64 values.

use super::arch::{Rounding, rounding_mode};
use super::fixed::{Base, Fixed, LN2};
use super::utils::rounds_to_nearest;

const INV_LN2: [u64; 4] = [
    0xd6ae_f551_bad2_b4b1,
    0x7d0f_fda0_d23a_7d11,
    0x7154_7652_b82f_e177,
    1,
];
const INV_LN10: [u64; 4] = [
    0x1f71_a301_22e4_d101,
    0x9aad_d557_d699_ee19,
    0x6f2d_ec54_9b94_38ca,
    0,
];

/// Round an approximate double-double logarithm. The bits describe a
/// positive value, with a sign-extended exponent for normalized subnormals.
/// Callers exclude exact results before the INEXACT-raising mode probe.
#[inline(always)]
pub(super) fn finish_log(ix: u64, hi: f64, lo: f64, base: Base) -> f64 {
    if rounds_to_nearest() {
        return hi + lo;
    }
    log_near_boundary(ix, hi, lo, base)
}

#[cold]
#[inline(never)]
fn log_near_boundary(ix: u64, hi: f64, lo: f64, base: Base) -> f64 {
    let error = hi.abs() * f64::from_bits(0x3c60_0000_0000_0000); // 2^-57
    let lower = hi + (lo - error);
    let upper = hi + (lo + error);
    if lower == upper {
        return lower;
    }
    let k = ((ix as i64) >> 52) as i32 - 1023;
    let fraction = ix & ((1u64 << 52) - 1);
    let negative = k < 0;
    let up = rounding_mode()
        == if negative {
            Rounding::Down
        } else {
            Rounding::Up
        };
    let (lo, hi) = log_interval::<3>(fraction, k, up, base);
    let bits = if lo == hi {
        lo
    } else {
        let (lo, hi) = log_interval::<4>(fraction, k, up, base);
        // When the narrower interval still crosses a representable value,
        // return that boundary as the faithful rounding.
        if up { lo } else { hi }
    };
    f64::from_bits(bits | (u64::from(negative) << 63))
}

fn log_interval<const M: usize>(fraction: u64, k: i32, up: bool, base: Base) -> (u64, u64) {
    // x = 2^k m, with 1 <= m < 2. ln(m) = 2 atanh((m-1)/(m+1)).
    let r =
        Fixed::<M>::shifted(fraction, Fixed::<M>::FRAC).div_word(u128::from((1 << 53) + fraction));
    let square = r.mul(r);
    let mut term = r;
    let mut series = term;
    for n in (3..=151).step_by(2) {
        term = term.mul(square);
        if term.0 == [0; M] {
            break;
        }
        series = series.add(term.div_word(n));
    }
    let ln_m = series.add(series);
    let k_ln2 = Fixed::<M>::shifted(u64::from(k.unsigned_abs()), Fixed::<M>::FRAC)
        .mul(Fixed::from_log(&LN2));
    let log = if k < 0 {
        k_ln2.sub(ln_m).0
    } else {
        k_ln2.add(ln_m)
    };
    let log = match base {
        Base::Two => log.mul(Fixed::from_log(&INV_LN2)),
        Base::Natural => log,
        Base::Ten => log.mul(Fixed::from_log(&INV_LN10)),
    };

    // |r| <= 1/3 limits propagation of Taylor-term truncation to a
    // geometric series. The errors from ln(2) and the reciprocal base
    // logarithm grow by factors at most 1074 and 745, respectively.
    let error = Fixed::<M>::shifted(8192, 0);
    (
        log.sub(error).0.rounded_bits(0, up),
        log.add(error).rounded_bits(0, up),
    )
}
