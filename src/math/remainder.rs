//! remainder(x,y) implementation.
//!
//! Implements IEEE-754 remainder with ties-to-even quotient selection. Internally
//! uses remquo-style reduction to compute both remainder and rounding direction.

use super::fmod;

const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;
const EXP_MASK: u64 = 0x7ff0_0000_0000_0000u64;
const MAX_HALF: u64 = 0x7fe0_0000_0000_0000u64;

#[inline(always)]
pub fn remainder(x: f64, y: f64) -> f64 {
    let hx = x.to_bits();
    let hy = y.to_bits();
    let sx = hx >> 63;

    let ax_bits = hx & !SIGN_MASK;
    let ay_bits = hy & !SIGN_MASK;

    if ax_bits >= EXP_MASK || ay_bits > EXP_MASK || ay_bits == 0 {
        // A NaN argument (quieted), or x infinite or y zero (NaN, INVALID).
        return super::domain_nan2(x, y);
    }

    // |x| <= |y|/2: the remainder is x. Compare 2|x| with |y| on the bits:
    // `ay * 0.5` is inexact for odd subnormal y (spurious UNDERFLOW and
    // INEXACT). Doubling a subnormal shifts its bits left (carrying into the
    // exponent correctly); doubling a normal adds 1 to the exponent, which
    // for the largest exponent gives an inf/NaN pattern that still compares
    // greater than any finite |y|.
    let ax2_bits = if ax_bits < (1u64 << 52) {
        ax_bits << 1
    } else {
        ax_bits + (1u64 << 52)
    };
    if ax2_bits <= ay_bits {
        return x;
    }
    let ay = y.abs();
    let mut r = if ay_bits < MAX_HALF {
        let t = fmod(x, y + y).abs();
        if t + t > ay {
            let mut v = t - ay;
            if v + v >= ay {
                v -= ay;
            } else if v == 0.0 {
                v = 0.0;
            }
            v
        } else {
            t
        }
    } else {
        let mut v = x.abs();
        let y_half = ay * 0.5;
        if v > y_half {
            v -= ay;
            if v >= y_half {
                v -= ay;
            } else if v == 0.0 {
                v = 0.0;
            }
        }
        v
    };

    if sx != 0 {
        r = -r;
    }
    r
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
