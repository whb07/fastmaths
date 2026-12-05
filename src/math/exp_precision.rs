//! Directed rounding for the exponential functions.

use super::arch::{Rounding, rounding_mode};
use super::exp::exp_dd;
use super::utils::{mla, mul_err, raise_underflow};

const SIGNIFICAND_MASK: u64 = (1 << 52) - 1;

// floor(ln(base) * 2^192), least significant word first.
const LN2: [u64; 4] = [
    0x40f3_4326_7298_b62d,
    0xc9e3_b398_03f2_f6af,
    0xb172_17f7_d1cf_79ab,
    0,
];
const LN10: [u64; 4] = [
    0x8a3f_b3e7_6977_e43a,
    0xa95b_58ae_0b4c_28a3,
    0x4d76_3776_aaa2_b05b,
    2,
];

#[derive(Clone, Copy)]
pub(super) enum Base {
    Two,
    Natural,
    Ten,
}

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

    fn from_float(x: f64) -> Self {
        let abs = x.abs().to_bits();
        let exponent = (abs >> 52) as i32 - 1023;
        let mantissa = (abs & SIGNIFICAND_MASK) | (1 << 52);
        Self::shifted(mantissa, Self::FRAC + exponent - 52)
    }

    fn from_log(log: &[u64; 4]) -> Self {
        let mut words = [0; M];
        words.copy_from_slice(&log[4 - M..]);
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

    fn shr(self, shift: usize) -> Self {
        let word = shift / 64;
        let bits = shift % 64;
        let mut words = [0; M];
        for (i, slot) in words.iter_mut().enumerate().take(M.saturating_sub(word)) {
            *slot = self.0[i + word] >> bits;
            if bits != 0 && i + word + 1 < M {
                *slot |= self.0[i + word + 1] << (64 - bits);
            }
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
        if exponent < -1074 {
            return u64::from(up);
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

/// An interval for the directed rounding of base^x, computed at 128 or
/// 192 fractional bits. The caller has already checked the input range.
fn exp_interval<const M: usize>(x: f64, k: i32, up: bool, base: Base) -> (u64, u64) {
    let ln2 = Fixed::<M>::from_log(&LN2);
    let (reduced, negative) = if matches!(base, Base::Two) {
        // x and k differ by less than one, so x - k is exact.
        let r = x - f64::from(k);
        (Fixed::from_float(r).mul(ln2), r.is_sign_negative())
    } else {
        let mut input = Fixed::from_float(x);
        if matches!(base, Base::Ten) {
            input = input.mul(Fixed::from_log(&LN10));
        }
        let scale = Fixed::shifted(u64::from(k.unsigned_abs()), Fixed::<M>::FRAC);
        let offset = ln2.mul(scale);
        let (diff, borrow) = input.sub(offset);
        let reduced = if borrow { offset.sub(input).0 } else { diff };
        (reduced, x.is_sign_negative() ^ borrow)
    };

    let sum = exp_series(reduced, negative);
    // |r| < 0.7, |k| <= 1163, |x| <= 350 for base 10. Truncating the
    // logarithms changes exp(r) by less than 3100 fixed-point units.
    // Each of at most 80 Taylor terms incurs less
    // than 4 more units including propagated truncation, with a remainder
    // below 4 units after the last term.
    let error = Fixed::<M>::shifted(8192, 0);
    (
        sum.sub(error).0.rounded_bits(k, up),
        sum.add(error).rounded_bits(k, up),
    )
}

fn exp_series<const M: usize>(reduced: Fixed<M>, negative: bool) -> Fixed<M> {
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
    sum
}

fn hyperbolic_interval<const M: usize, const COSH: bool>(ax: f64, k: i32, up: bool) -> (u64, u64) {
    let input = Fixed::<M>::from_float(ax);
    let scale = Fixed::shifted(k as u64, Fixed::<M>::FRAC);
    let offset = Fixed::from_log(&LN2).mul(scale);
    let (diff, borrow) = input.sub(offset);
    let reduced = if borrow { offset.sub(input).0 } else { diff };
    // With ax = k ln(2) + r, combine e^r and 2^(-2k) e^-r,
    // then scale their sum or difference by 2^(k-1).
    let pos = exp_series(reduced, borrow);
    let neg = exp_series(reduced, !borrow).shr(2 * k as usize);
    let sum = if COSH { pos.add(neg) } else { pos.sub(neg).0 };
    // Each exponential has the same error bound as exp_interval. Aligning
    // the smaller term adds at most one unit of truncation.
    let error = Fixed::<M>::shifted(32768, 0);
    (
        sum.sub(error).0.rounded_bits(k - 1, up),
        sum.add(error).rounded_bits(k - 1, up),
    )
}

/// Round sinh/cosh in a directed mode. Use fixed point when the
/// double-double interval crosses a representable value. The caller
/// handles tiny inputs and range errors.
#[cold]
#[inline(never)]
pub(super) fn hyperbolic_directed<const COSH: bool>(x: f64, hi: f64, lo: f64) -> f64 {
    let error = hi.abs() * f64::from_bits(0x3c60_0000_0000_0000); // 2^-57
    let lower = hi + (lo - error);
    let upper = hi + (lo + error);
    if lower == upper {
        return lower;
    }
    let negative = !COSH && x.is_sign_negative();
    let up = rounding_mode()
        == if negative {
            Rounding::Down
        } else {
            Rounding::Up
        };
    let ax = x.abs();
    let k = (ax * core::f64::consts::LOG2_E) as i32;
    let (lo, hi) = hyperbolic_interval::<3, COSH>(ax, k, up);
    let bits = if lo == hi {
        lo
    } else {
        let (lo, hi) = hyperbolic_interval::<4, COSH>(ax, k, up);
        if up { lo } else { hi }
    };
    f64::from_bits(bits | (u64::from(negative) << 63))
}

/// Directed rounding for finite arguments with inexact results in the
/// range covered by the kernels. Exact powers and range errors are handled
/// by the caller, before the rounding-mode probe raises INEXACT.
#[cold]
#[inline(never)]
pub(super) fn exp_directed<const HW: bool>(x: f64, base: Base) -> f64 {
    let (hi, lo) = match base {
        Base::Two => (
            core::f64::consts::LN_2,
            f64::from_bits(0x3c7a_bc9e_3b39_803f),
        ),
        Base::Natural => (1.0, 0.0),
        Base::Ten => (
            core::f64::consts::LN_10,
            f64::from_bits(0xbcaf_48ad_494e_a3e9),
        ),
    };
    let arg = x * hi;
    if arg.abs() < 600.0 {
        let tail = mul_err::<HW>(x, hi, arg) + x * lo;
        let (hi, lo) = exp_dd::<HW>(arg);
        // exp(arg + tail) = exp(arg) * (1 + tail + O(tail^2)). Even when
        // |arg| is near 600, the quadratic term is smaller than 2^-85.
        let lo = mla::<HW>(hi, tail, lo);
        let error = hi * f64::from_bits(0x3c50_0000_0000_0000); // 2^-58
        let lower = hi + (lo - error);
        let upper = hi + (lo + error);
        if lower == upper {
            return lower;
        }
    }
    let k = match base {
        Base::Two => x,
        Base::Natural => x * core::f64::consts::LOG2_E,
        Base::Ten => x * core::f64::consts::LOG2_10,
    } as i32;
    let up = rounding_mode() == Rounding::Up;
    let (lo, hi) = exp_interval::<3>(x, k, up, base);
    let bits = if lo == hi {
        lo
    } else {
        let (lo, hi) = exp_interval::<4>(x, k, up, base);
        // If the tight interval still straddles a representable value, that
        // boundary is within the interval and is the faithful result.
        if up { lo } else { hi }
    };
    if bits < f64::MIN_POSITIVE.to_bits() {
        raise_underflow();
    }
    f64::from_bits(bits)
}
