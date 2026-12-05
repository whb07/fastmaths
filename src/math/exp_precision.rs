//! Fixed-point argument reduction and Taylor series for difficult exp inputs.

use super::arch::{Rounding, rounding_mode};
use super::utils::raise_underflow;

const SIGNIFICAND_MASK: u64 = (1 << 52) - 1;
const LOG2_E: f64 = core::f64::consts::LOG2_E;

// floor(ln(2) * 2^192), least significant word first.
const LN2: [u64; 3] = [
    0x40f3_4326_7298_b62d,
    0xc9e3_b398_03f2_f6af,
    0xb172_17f7_d1cf_79ab,
];

/// Unsigned fixed point with one integer word and M - 1 fractional words.
#[derive(Clone, Copy)]
struct Fixed<const M: usize>([u64; M]);

impl<const M: usize> Fixed<M> {
    const FRAC: i32 = (M as i32 - 1) * 64;

    fn shifted(value: u64, shift: i32) -> Self {
        let mut words = [0; M];
        let word = shift as usize / 64;
        let bits = shift as usize % 64;
        words[word] = value << bits;
        if bits != 0 {
            words[word + 1] = value >> (64 - bits);
        }
        Self(words)
    }

    fn add(self, other: Self) -> Self {
        let mut words = [0; M];
        let mut carry = 0;
        for (i, word) in words.iter_mut().enumerate() {
            let sum = u128::from(self.0[i]) + u128::from(other.0[i]) + carry;
            *word = sum as u64;
            carry = sum >> 64;
        }
        Self(words)
    }

    fn sub(self, other: Self) -> (Self, bool) {
        let mut words = [0; M];
        let mut borrow = false;
        for (i, word) in words.iter_mut().enumerate() {
            let (diff, b1) = self.0[i].overflowing_sub(other.0[i]);
            let (diff, b2) = diff.overflowing_sub(u64::from(borrow));
            *word = diff;
            borrow = b1 | b2;
        }
        (Self(words), borrow)
    }

    fn mul(self, other: Self) -> Self {
        let mut product = [0; 8];
        for (i, a) in self.0.into_iter().enumerate() {
            let mut carry = 0;
            for (j, b) in other.0.into_iter().enumerate() {
                let sum = u128::from(a) * u128::from(b) + u128::from(product[i + j]) + carry;
                product[i + j] = sum as u64;
                carry = sum >> 64;
            }
            product[i + M] = carry as u64;
        }
        let mut words = [0; M];
        words.copy_from_slice(&product[M - 1..2 * M - 1]);
        Self(words)
    }

    fn div_word(self, divisor: u128) -> Self {
        let mut words = [0; M];
        let mut remainder = 0;
        for i in (0..M).rev() {
            let numerator = (remainder << 64) | u128::from(self.0[i]);
            words[i] = (numerator / divisor) as u64;
            remainder = numerator % divisor;
        }
        Self(words)
    }

    fn rounded_bits(self, scale: i32, up: bool) -> u64 {
        let top = if self.0[M - 1] > 0 { M - 1 } else { M - 2 };
        let exponent =
            scale + (top as i32 * 64 + 63) - self.0[top].leading_zeros() as i32 - Self::FRAC;
        if exponent >= 1024 {
            return if up {
                f64::INFINITY.to_bits()
            } else {
                f64::MAX.to_bits()
            };
        }
        let shift = (Self::FRAC + exponent.max(-1022) - 52 - scale) as usize;
        let word = shift / 64;
        let bits = shift % 64;
        let mut significand = self.0[word] >> bits;
        if bits != 0 && word + 1 < M {
            significand |= self.0[word + 1] << (64 - bits);
        }
        let biased = (exponent + 1023).max(0) as u64;
        let result = (biased << 52) | (significand & SIGNIFICAND_MASK);
        let remainder =
            self.0[word] & ((1 << bits) - 1) != 0 || self.0[..word].iter().any(|&w| w != 0);
        result + u64::from(up && remainder)
    }
}

/// An interval for the directed rounding of exp(x), computed at 128 or
/// 192 fractional bits. The caller has already checked the input range.
fn exp_interval<const M: usize>(x: f64, k: i32, up: bool) -> (u64, u64) {
    let abs = x.abs().to_bits();
    let exponent = (abs >> 52) as i32 - 1023;
    let mantissa = (abs & SIGNIFICAND_MASK) | (1 << 52);
    let input = Fixed::<M>::shifted(mantissa, Fixed::<M>::FRAC + exponent - 52);
    let mut ln2 = [0; M];
    ln2[..M - 1].copy_from_slice(&LN2[4 - M..]);
    let scale = Fixed::<M>::shifted(u64::from(k.unsigned_abs()), Fixed::<M>::FRAC);
    let offset = Fixed(ln2).mul(scale);
    let (reduced, borrow) = input.sub(offset);
    let reduced = if borrow { offset.sub(input).0 } else { reduced };
    let negative = x.is_sign_negative() ^ borrow;

    let mut term = Fixed::<M>::shifted(1, Fixed::<M>::FRAC);
    let mut sum = term;
    for n in 1..=80 {
        term = term.mul(reduced).div_word(n);
        if term.0 == [0; M] {
            break;
        }
        sum = if negative && n % 2 == 1 {
            sum.sub(term).0
        } else {
            sum.add(term)
        };
    }
    // |r| < 0.7, |k| <= 1075. Truncating ln(2) changes exp(r) by less than
    // 2170 fixed-point units. Each of at most 80 Taylor terms incurs less
    // than 4 more units including propagated truncation, with a remainder
    // below 4 units after the last term.
    let error = Fixed::<M>::shifted(8192, 0);
    (
        sum.sub(error).0.rounded_bits(k, up),
        sum.add(error).rounded_bits(k, up),
    )
}

#[cold]
#[inline(never)]
pub(super) fn exp_precise(x: f64) -> f64 {
    let k = (x * LOG2_E) as i32;
    let up = rounding_mode() == Rounding::Up;
    let (lo, hi) = exp_interval::<3>(x, k, up);
    let bits = if lo == hi {
        lo
    } else {
        let (lo, hi) = exp_interval::<4>(x, k, up);
        // If the tight interval still straddles a representable value, that
        // boundary is within the interval and is the faithful result.
        if up { lo } else { hi }
    };
    if bits < f64::MIN_POSITIVE.to_bits() {
        raise_underflow();
    }
    f64::from_bits(bits)
}
