//! Resolve inverse trigonometric results close to a rounding boundary.

use super::arch::{Rounding, rounding_mode};
use super::fixed::Fixed;
use super::utils::rounds_to_nearest;

const RELATIVE_ERROR: f64 = f64::from_bits(0x3c00_0000_0000_0000); // 2^-63

// floor(pi * 2^192), least significant word first.
const PI: [u64; 4] = [
    0xa409_3822_299f_31d0,
    0x1319_8a2e_0370_7344,
    0x243f_6a88_85a3_08d3,
    3,
];

/// Round the double-double approximation in the active mode. The directed
/// modes use an interval to check for rounding boundaries. The table's tail
/// is below 2^-66 in g(w), and its contribution plus arithmetic errors is
/// bounded by 2^-63 times the final magnitude.
#[inline(always)]
pub(super) fn finish<const ACOS: bool, const RN: bool>(x: f64, hi: f64, lo: f64) -> f64 {
    if RN {
        return hi + lo;
    }
    finish_interval::<ACOS>(x, hi, lo, RELATIVE_ERROR)
}

#[inline(always)]
fn finish_interval<const ACOS: bool>(x: f64, hi: f64, lo: f64, relative_error: f64) -> f64 {
    let error = hi.abs() * relative_error;
    let lower = hi + (lo - error);
    let upper = hi + (lo + error);
    if lower == upper {
        return lower;
    }
    round_slow::<ACOS>(x)
}

// The half-angle reduction finds the nearest table point with integer
// arithmetic, so it can share the kernel across rounding modes.
#[inline(always)]
pub(super) fn finish_half_angle<const ACOS: bool, const HW: bool>(x: f64, hi: f64, lo: f64) -> f64 {
    if rounds_to_nearest() {
        hi + lo
    } else {
        // The approximate reciprocal contributes less than 2^-63
        // relative to 2 asin(s). The subtraction in asin can amplify
        // that error by at most two. Allow for the polynomial and
        // arithmetic errors as well.
        let relative_error = if HW && cfg!(target_arch = "x86_64") {
            f64::from_bits(0x3c20_0000_0000_0000) // 2^-61
        } else {
            RELATIVE_ERROR
        };
        finish_interval::<ACOS>(x, hi, lo, relative_error)
    }
}

#[cold]
#[inline(never)]
fn round_slow<const ACOS: bool>(x: f64) -> f64 {
    let negative = !ACOS && x.is_sign_negative();
    let mode = rounding_mode();
    let up = mode
        == if negative {
            Rounding::Down
        } else {
            Rounding::Up
        };
    let (lo, hi) = interval::<ACOS, 3>(x, up);
    let bits = if lo == hi {
        lo
    } else {
        let (lo, hi) = interval::<ACOS, 4>(x, up);
        // If the tighter bounds still straddle a boundary, the endpoint
        // nearest that boundary is a faithful rounding.
        if up { lo } else { hi }
    };
    f64::from_bits(bits | (u64::from(negative) << 63))
}

fn interval<const ACOS: bool, const M: usize>(x: f64, up: bool) -> (u64, u64) {
    let a = x.abs();
    let half_angle = a >= 0.5;
    let (s, z) = if half_angle {
        let z = Fixed::<M>::from_float((1.0 - a) * 0.5);
        (sqrt(z), z)
    } else {
        let s = Fixed::<M>::from_float(a);
        (s, s.mul(s))
    };
    let mut angle = s.mul(asin_factor(z));
    if half_angle {
        angle = angle.add(angle);
    }
    let pi = Fixed::<M>::from_192(&PI);
    let value = match (ACOS, half_angle, x.is_sign_negative()) {
        (false, true, _) | (true, false, false) => pi.shr(1).sub(angle).0,
        (true, false, true) => pi.shr(1).add(angle),
        (true, true, true) => pi.sub(angle).0,
        _ => angle,
    };

    // z <= 1/4 damps error in each Taylor term by at least a factor of four.
    // Each recurrence step loses under three units before damping. Allow
    // for their sum, truncation of z and its square root, the scaled
    // final product, and the truncation of pi.
    let error = Fixed::<M>::shifted(1024, 0);
    (
        value.sub(error).0.rounded_bits(0, up),
        value.add(error).rounded_bits(0, up),
    )
}

/// asin(sqrt(z)) / sqrt(z) by its convergent series on [0, 1/4].
fn asin_factor<const M: usize>(z: Fixed<M>) -> Fixed<M> {
    let mut term = Fixed::shifted(1, Fixed::<M>::FRAC);
    let mut sum = term;
    for k in 1..=(Fixed::<M>::FRAC / 2) as u64 {
        let even = 2 * k;
        let numerator = Fixed::shifted((even - 1) * (even - 1), Fixed::<M>::FRAC);
        term = term
            .mul(z)
            .mul(numerator)
            .div_word(u128::from(even * (even + 1)));
        if term.0 == [0; M] {
            break;
        }
        sum = sum.add(term);
    }
    sum
}

/// Floor the square root of z at the fixed-point precision. The digit-by-
/// digit root reads pairs of bits from z * 2^(2 FRAC), padding with zeros.
fn sqrt<const M: usize>(z: Fixed<M>) -> Fixed<M> {
    let mut root = Fixed([0; M]);
    let mut remainder = root;
    let one = Fixed::shifted(1, 0);
    for digit in (0..Fixed::<M>::FRAC).rev() {
        remainder = remainder.add(remainder);
        remainder = remainder.add(remainder);
        let bit = 2 * digit - Fixed::<M>::FRAC;
        if bit >= 0 {
            remainder.0[0] |= (z.0[bit as usize / 64] >> (bit % 64)) & 3;
        }
        root = root.add(root);
        let trial = root.add(root).add(one);
        let (difference, borrow) = remainder.sub(trial);
        if !borrow {
            remainder = difference;
            root.0[0] |= 1;
        }
    }
    root
}
