//! Unsigned fixed-point arithmetic for directed transcendental rounding.

const SIGNIFICAND_MASK: u64 = (1 << 52) - 1;

// floor(ln(base) * 2^192), least significant word first.
pub(super) const LN2: [u64; 4] = [
    0x40f3_4326_7298_b62d,
    0xc9e3_b398_03f2_f6af,
    0xb172_17f7_d1cf_79ab,
    0,
];
pub(super) const LN10: [u64; 4] = [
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
pub(super) struct Fixed<const M: usize>(pub(super) [u64; M]);

impl<const M: usize> Fixed<M> {
    pub(super) const FRAC: i32 = (M as i32 - 1) * 64;

    pub(super) fn shifted(value: u64, shift: i32) -> Self {
        let mut words = [0; M];
        let word = shift as usize / 64;
        let bits = shift as usize % 64;
        words[word] = value << bits;
        if bits != 0 {
            let upper = value >> (64 - bits);
            if upper != 0 {
                words[word + 1] = upper;
            }
        }
        Self(words)
    }

    pub(super) fn from_float(x: f64) -> Self {
        Self::from_scaled_float(x, 0)
    }

    /// Magnitude of a normal float scaled by 2^scale, truncated if necessary.
    pub(super) fn from_scaled_float(x: f64, scale: i32) -> Self {
        let abs = x.abs().to_bits();
        let exponent = (abs >> 52) as i32 - 1023;
        let mantissa = (abs & SIGNIFICAND_MASK) | (1 << 52);
        let shift = Self::FRAC + exponent + scale - 52;
        if shift >= 0 {
            Self::shifted(mantissa, shift)
        } else {
            Self::shifted(mantissa.checked_shr(shift.unsigned_abs()).unwrap_or(0), 0)
        }
    }

    /// Truncate a constant with 192 fractional bits to the working precision.
    pub(super) fn from_192(value: &[u64; 4]) -> Self {
        let mut words = [0; M];
        words.copy_from_slice(&value[4 - M..]);
        Self(words)
    }

    pub(super) fn add(self, other: Self) -> Self {
        let mut words = [0; M];
        let mut carry = 0;
        for (i, word) in words.iter_mut().enumerate() {
            let sum = u128::from(self.0[i]) + u128::from(other.0[i]) + carry;
            *word = sum as u64;
            carry = sum >> 64;
        }
        Self(words)
    }

    pub(super) fn sub(self, other: Self) -> (Self, bool) {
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

    pub(super) fn abs_diff(self, other: Self) -> (Self, bool) {
        let (diff, borrow) = self.sub(other);
        if borrow {
            (other.sub(self).0, true)
        } else {
            (diff, false)
        }
    }

    pub(super) fn mul(self, other: Self) -> Self {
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

    pub(super) fn div_word(self, divisor: u128) -> Self {
        let mut words = [0; M];
        let mut remainder = 0;
        for i in (0..M).rev() {
            let numerator = (remainder << 64) | u128::from(self.0[i]);
            words[i] = (numerator / divisor) as u64;
            remainder = numerator % divisor;
        }
        Self(words)
    }

    pub(super) fn shr(self, shift: usize) -> Self {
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

    pub(super) fn rounded_bits(self, scale: i32, up: bool) -> u64 {
        let Some(top) = self.0.iter().rposition(|&w| w != 0) else {
            return 0;
        };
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
        let shift = Self::FRAC + exponent.max(-1022) - 52 - scale;
        let (significand, remainder) = if shift >= 0 {
            let shift = shift as usize;
            let word = shift / 64;
            let bits = shift % 64;
            let mut sig = self.0[word] >> bits;
            if bits != 0 && word + 1 < M {
                sig |= self.0[word + 1] << (64 - bits);
            }
            let rem =
                self.0[word] & ((1u64 << bits) - 1) != 0 || self.0[..word].iter().any(|&w| w != 0);
            (sig, rem)
        } else {
            (self.0[0] << (-shift as u32), false)
        };
        let biased = (exponent + 1023).max(0) as u64;
        let result = (biased << 52) | (significand & SIGNIFICAND_MASK);
        result + u64::from(up && remainder)
    }

    /// Round to binary64 bits in either round-to-nearest-even (`nearest`) or
    /// directed (`up`) mode at scale 0.
    pub(super) fn rounded_bits_mode(self, nearest: bool, up: bool) -> u64 {
        let lo = self.rounded_bits(0, up);
        if !nearest {
            return lo;
        }
        let midpoint = Self::from_float(f64::from_bits(lo))
            .add(Self::from_float(f64::from_bits(lo + 1)))
            .shr(1);
        let (delta, below) = self.sub(midpoint);
        lo + u64::from(!below && (delta.0 != [0; M] || lo & 1 != 0))
    }
}
