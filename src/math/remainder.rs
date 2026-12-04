//! remainder(x,y) implementation.
//!
//! IEEE remainder (quotient rounded to nearest, ties to even), exact: fmod's
//! integer reduction of |x| modulo 2|y|, then at most one subtraction of |y|.

use super::fmod::{into_sig_exp, reduction};

const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;
const EXP_MASK: u64 = 0x7ff0_0000_0000_0000u64;
const SIG_BITS: u32 = 52;

/// x - n y with n the integer nearest x / y (ties to even), exactly.
///
/// On the significands as integers: |x| mod 2|y| gives both |x| mod |y| and
/// the parity of the quotient (whether it is at least |y|), so the choice
/// between r and r - |y| and the conversion back are done once, in integer
/// arithmetic.
#[inline(always)]
pub fn remainder(x: f64, y: f64) -> f64 {
    let hx = x.to_bits();
    let hy = y.to_bits();
    let sx = hx & SIGN_MASK;

    let ax_bits = hx & !SIGN_MASK;
    let ay_bits = hy & !SIGN_MASK;

    if ax_bits >= EXP_MASK || ay_bits > EXP_MASK || ay_bits == 0 {
        // A NaN argument (quieted), or x infinite or y zero (NaN, INVALID).
        return super::domain_nan2(x, y);
    }

    // |x| <= |y| / 2: the remainder is x (2|x| on the bits).
    let ax2_bits = if ax_bits < (1u64 << 52) {
        ax_bits << 1
    } else {
        ax_bits + (1u64 << 52)
    };
    // (y = +-inf: for |x| > 2^1023, 2|x| on the bits exceeds inf's bits.)
    if ax2_bits <= ay_bits || ay_bits == EXP_MASK {
        return x;
    }

    let (num, ex) = into_sig_exp(ax_bits);
    let (div, ey) = into_sig_exp(ay_bits);
    if ex < ey {
        // |y| / 2 < |x| < |y|: n = +-1 and |x| - |y| is exact (Sterbenz).
        let r = f64::from_bits(ax_bits) - f64::from_bits(ay_bits);
        return f64::from_bits(r.to_bits() ^ sx);
    }
    // |x| mod 2|y|, in units of |y|'s significand ULP.
    let r2 = reduction(num, ex - ey, div << 1);
    let (r, odd) = if r2 >= div {
        (r2 - div, true)
    } else {
        (r2, false)
    };
    // |r| <= |y| / 2, the exact half rounding n to even.
    let twice = r << 1;
    let (m, flip) = if twice > div || (twice == div && odd) {
        (div - r, SIGN_MASK)
    } else {
        (r, 0)
    };
    if m == 0 {
        return f64::from_bits(sx);
    }
    let ilog = 63 - m.leading_zeros();
    let shift = ey.min(SIG_BITS - ilog);
    let bits = (m << shift) + (((ey - shift) as u64) << SIG_BITS);
    f64::from_bits((sx ^ flip) | bits)
}

#[cfg(test)]
mod tests {
    use super::remainder;

    #[test]
    fn remainder_small_x_returns_x() {
        let sub = f64::from_bits(1);
        assert_eq!(remainder(0.0, sub).to_bits(), 0.0f64.to_bits());
        assert_eq!(remainder(-0.0, sub).to_bits(), (-0.0f64).to_bits());
        assert_eq!(remainder(sub, 3.0 * sub), sub);
        assert_eq!(remainder(2.0 * sub, 3.0 * sub), -sub);
        assert_eq!(remainder(1.0, 2.0), 1.0);
        assert_eq!(remainder(1.0, 4.0), 1.0);
        assert_eq!(remainder(3.0, 2.0), -1.0);
        assert_eq!(remainder(f64::MAX, f64::MAX), 0.0);
        assert_eq!(remainder(f64::MAX, -f64::MAX), 0.0);
        assert_eq!(remainder(f64::MAX / 2.0, f64::MAX), f64::MAX / 2.0);
    }
}
