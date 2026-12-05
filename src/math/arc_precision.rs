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

/// Finish a positive angle hi + lo with the sign of y. In directed modes
/// a residual on the wrong side of a representable angle can cost a full
/// ULP, or two across a power of two. Resolve those intervals from the inputs.
#[inline(always)]
pub(super) fn finish_atan(y: f64, x: f64, hi: f64, lo: f64) -> f64 {
    let sign = y.to_bits() & (1 << 63);
    if rounds_to_nearest() {
        return super::utils::signed_sum(hi, lo, sign);
    }
    atan_directed(y, x, hi, lo)
}

#[cold]
#[inline(never)]
fn atan_directed(y: f64, x: f64, hi: f64, lo: f64) -> f64 {
    let sign = y.to_bits() & (1 << 63);
    // Directed table selection leaves |t| <= 1/64. The omitted atan
    // term is <= |t|^11/11, and coefficient rounding contributes less
    // than 2^-53 |t|^3. The zero table point uses |t| <= 1/128.
    // Allow 2^-60 relative including reduction and quadrant arithmetic.
    let eps = hi * f64::from_bits(0x3c30_0000_0000_0000);
    let lower = super::utils::signed_sum(hi, lo - eps, sign);
    let upper = super::utils::signed_sum(hi, lo + eps, sign);
    if lower == upper {
        return lower;
    }

    // Normalize the two magnitudes as integer significands. The callers
    // already handled subnormals, axes, and extreme exponent differences.
    type F = Fixed<4>;
    let a = y.abs().to_bits();
    let b = x.abs().to_bits();
    let small = a.min(b);
    let large = a.max(b);
    let gap = ((large >> 52) - (small >> 52)) as i32;
    let significand = |bits: u64| (bits & ((1 << 52) - 1)) | (1 << 52);
    let p = significand(small);
    let q = significand(large);
    // For p/q > 1/2, atan(r) = pi/4 - atan((1-r)/(1+r)).
    // The aligned sum and difference are exact integers of at most 55 bits.
    let near_one = gap <= 1 && 2 * p > q << gap;
    let ratio = if near_one {
        let q = q << gap;
        F::shifted(q - p, F::FRAC).div_word(u128::from(q + p))
    } else {
        F::shifted(p, F::FRAC - gap).div_word(u128::from(q))
    };
    let square = ratio.mul(ratio);
    let mut power = ratio;
    let mut angle = ratio;
    for k in 1u128.. {
        power = power.mul(square);
        let term = power.div_word(2 * k + 1);
        if term.0 == [0; 4] {
            break;
        }
        angle = if k % 2 == 1 {
            angle.sub(term).0
        } else {
            angle.add(term)
        };
    }
    let pi = F::from_192(&PI);
    if near_one {
        angle = pi.shr(2).sub(angle).0;
    }
    if a > b {
        angle = pi.shr(1).sub(angle).0;
    }
    if x.is_sign_negative() {
        angle = pi.sub(angle).0;
    }
    // |r| <= 1/2 damps errors in consecutive powers by at least four.
    // Fewer than 100 terms each lose < 4 fixed-point units, including
    // the division. Allow also for truncating the ratio, pi and the tail.
    let error = F::shifted(1024, 0);
    let up = rounding_mode()
        == if sign == 0 {
            Rounding::Up
        } else {
            Rounding::Down
        };
    // If the bounds straddle one rounding boundary, return that boundary.
    let bound = if up {
        angle.sub(error).0
    } else {
        angle.add(error)
    };
    f64::from_bits(sign | bound.rounded_bits(0, up))
}
