//! fmod(x,y) implementation.
//!
//! Exact, in integer arithmetic: the significand of |x| shifted by the
//! exponent gap, reduced modulo |y|'s (`%` and, on x86_64, 128/64-bit `div`
//! for large gaps), or a float x / y when y is a power of two.

use super::trunc;

const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;
const EXP_MASK: u64 = 0x7ff0_0000_0000_0000u64;
const IMPLICIT_BIT: u64 = 0x0010_0000_0000_0000u64;
const MANT_MASK: u64 = 0x000f_ffff_ffff_ffffu64;
const SIG_BITS: u32 = 52;

#[inline(always)]
pub(super) fn into_sig_exp(bits: u64) -> (u64, u32) {
    let bits = bits & !SIGN_MASK;
    let sat = bits.saturating_sub(IMPLICIT_BIT);
    (bits - (sat & EXP_MASK), (sat >> SIG_BITS) as u32)
}

/// Pack a nonzero remainder significand `m < 2^53` with exponent `ey` into
/// unsigned IEEE-754 bits, normalizing or encoding as a subnormal as needed.
#[inline(always)]
pub(super) fn pack_sig_exp(m: u64, ey: u32) -> u64 {
    let ilog = 63 - m.leading_zeros();
    let shift = ey.min(SIG_BITS - ilog);
    (m << shift) + (((ey - shift) as u64) << SIG_BITS)
}

#[inline(always)]
pub(super) fn reduction(mut x: u64, mut e: u32, y: u64) -> u64 {
    if x >= y {
        x %= y;
    }
    if e <= 8 {
        for _ in 0..e {
            x <<= 1;
            if x >= y {
                x -= y;
            }
        }
        return x;
    }
    // x < y from here on, so each (x << s) % y has a 64-bit quotient.
    while e > 63 {
        x = shl_mod(x, 63, y);
        e -= 63;
    }
    if e > 0 {
        x = shl_mod(x, e, y);
    }
    x
}

/// `(x << s) % y` for `x < y`, `s <= 63`: one hardware 128/64 `div` on
/// x86_64 (instead of the `__umodti3` library call), u128 elsewhere.
#[inline(always)]
fn shl_mod(x: u64, s: u32, y: u64) -> u64 {
    #[cfg(target_arch = "x86_64")]
    {
        // SAFETY: `x < y`, `y != 0`, and `s <= 63 <= 64`.
        unsafe { super::remquo::div_shifted_wide(x, s, y).1 }
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        (((x as u128) << s) % (y as u128)) as u64
    }
}

/// Remainder of x / y with the quotient truncated toward zero (sign of x), exact.
#[inline(always)]
pub fn fmod(x: f64, y: f64) -> f64 {
    let sx = x.to_bits() & SIGN_MASK;
    let ux = x.to_bits() & !SIGN_MASK;
    let uy = y.to_bits() & !SIGN_MASK;

    let x_nan_or_inf = (ux & EXP_MASK) == EXP_MASK;
    let y_nan_or_zero = (uy.wrapping_sub(1) & EXP_MASK) == EXP_MASK;
    if x_nan_or_inf || y_nan_or_zero {
        // A NaN argument (quieted), or x infinite or y zero (NaN, INVALID).
        return super::domain_nan2(x, y);
    }

    if ux < uy {
        return x;
    }

    // Power-of-two divisor: x / y is exact unless it overflows, so only take
    // this path when the exponent gap is at most 51 (|q| < 2^52). Checking the
    // gap before dividing avoids spurious OVERFLOW|INEXACT when the gap is
    // >= 1024 (e.g. fmod(DBL_MAX, DBL_MIN)). ux >= uy here, so no underflow.
    if (uy & MANT_MASK) == 0 && (ux >> SIG_BITS) - (uy >> SIG_BITS) < 52 {
        let q = x / y;
        let q_trunc = trunc(q);
        let r = x - q_trunc * y;
        if r == 0.0 {
            return f64::from_bits(sx);
        }
        return r;
    }

    let (num, ex) = into_sig_exp(ux);
    let (div, ey) = into_sig_exp(uy);
    let e = ex - ey;
    let rem = if ex > 0 && ey > 0 && e <= 1 {
        let mut r = num;
        if r >= div {
            r -= div;
        }
        if e == 1 {
            r <<= 1;
            if r >= div {
                r -= div;
            }
        }
        r
    } else {
        reduction(num, e, div)
    };

    if rem == 0 {
        return f64::from_bits(sx);
    }

    f64::from_bits(sx + pack_sig_exp(rem, ey))
}

#[cfg(all(test, target_arch = "x86_64"))]
mod tests {
    use super::fmod;
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;

    /// Runs fmod with cleared status flags and returns (result, raised IEEE flags).
    fn fmod_with_flags(x: f64, y: f64) -> (f64, u32) {
        with_ieee_flags(|| fmod(black_box(x), black_box(y)))
    }

    #[test]
    fn fmod_raises_no_flags_for_huge_exponent_gap_pow2_divisor() {
        let tiny = f64::MIN_POSITIVE;
        let cases = [
            (f64::MAX, tiny),
            (-f64::MAX, tiny),
            (f64::MAX, -tiny),
            (1e300, f64::from_bits((1023 - 1000) << 52)), // 2^-1000
            (f64::from_bits((1023 + 1023) << 52), 0.5),   // gap 1024
            (f64::from_bits((1023 + 1022) << 52), 0.5),   // gap 1023
            (f64::from_bits(((1023 + 51) << 52) | 1), 1.0), // gap 51, fast path
            (f64::from_bits(((1023 + 52) << 52) | 1), 1.0), // gap 52, slow path
            (10.5, 2.0),
            (f64::MAX, 3.0),
        ];
        for (x, y) in cases {
            let (r, raised) = fmod_with_flags(x, y);
            assert_eq!(
                raised, 0,
                "fmod({x:e}, {y:e}) = {r:e} raised MXCSR flags {raised:#08b}"
            );
        }
    }

    #[test]
    fn fmod_huge_exponent_gap_pow2_divisor_values() {
        assert_eq!(
            fmod(f64::MAX, f64::MIN_POSITIVE).to_bits(),
            0.0f64.to_bits()
        );
        assert_eq!(
            fmod(-f64::MAX, f64::MIN_POSITIVE).to_bits(),
            (-0.0f64).to_bits()
        );
        assert_eq!(
            fmod(f64::MAX, -f64::MIN_POSITIVE).to_bits(),
            0.0f64.to_bits()
        );
        assert_eq!(fmod(10.5, 2.0), 0.5);
        assert_eq!(fmod(f64::MAX, 3.0), 2.0);
        // gap 51 vs 52 boundary: x = 2^k + ulp(x), with ulp(x) = 2^(k-52).
        // At gap 52, ulp(x) == y, so x is always a multiple of y.
        assert_eq!(fmod(f64::from_bits(((1023 + 51) << 52) | 1), 1.0), 0.5);
        assert_eq!(
            fmod(f64::from_bits(((1023 + 52) << 52) | 1), 1.0).to_bits(),
            0.0f64.to_bits()
        );
    }
}
