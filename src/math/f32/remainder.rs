//! Exact IEEE 754 `f32` remainders: `fmod`, `remainder`, `remquo`.

use super::utils::domain_nan2;
use super::{EXP_MASK, MANT_MASK, SIGN_BIT};

/// Decompose a finite nonzero `f32` magnitude into `(biased_exp, significand)`
/// with `significand` normalized to `[2^23, 2^24)`.
#[inline(always)]
fn unpack(a: u32) -> (i32, u32) {
    if (a >> 23) == 0 {
        let s = a.leading_zeros() as i32 - 8;
        (1 - s, a << s)
    } else {
        ((a >> 23) as i32, (a & MANT_MASK) | (1u32 << 23))
    }
}

/// Normalize and pack a nonzero remainder significand `m` (`< 2^24`) at biased
/// exponent `e` with sign bit `sign`.
#[inline(always)]
fn pack(sign: u32, mut e: i32, mut m: u32) -> f32 {
    let s = m.leading_zeros() as i32 - 8;
    if s > 0 {
        m <<= s;
        e -= s;
    }
    if e > 0 {
        f32::from_bits(sign | ((e as u32) << 23) | (m & MANT_MASK))
    } else {
        f32::from_bits(sign | (m >> (1 - e)))
    }
}

/// Floating-point remainder of `x / y` truncated toward zero (exact, no `INEXACT`).
#[inline]
pub fn fmod(x: f32, y: f32) -> f32 {
    let ux = x.to_bits();
    let uy = y.to_bits();
    let sx = ux & SIGN_BIT;
    let ax = ux & !SIGN_BIT;
    let ay = uy & !SIGN_BIT;

    if ax >= EXP_MASK || ay > EXP_MASK || ay == 0 {
        return domain_nan2(x, y);
    }
    if ax <= ay {
        if ax == ay {
            return f32::from_bits(sx);
        }
        return x;
    }

    let (ex, mx) = unpack(ax);
    let (ey, my) = unpack(ay);

    // Bitwise binary long division on 24-bit significands (fits in u64 with headroom).
    let mut rem = mx as u64;
    let div = my as u64;
    let mut n = ex - ey;
    while n > 0 {
        let step = n.min(39);
        rem = (rem << step) % div;
        n -= step;
    }
    // Equal exponents: both significands are in [2^23, 2^24), so one
    // subtraction reduces (after the loop, rem is already below div).
    if rem >= div {
        rem -= div;
    }
    if rem == 0 {
        return f32::from_bits(sx);
    }
    pack(sx, ey, rem as u32)
}

/// IEEE 754 remainder and low 3 quotient bits (with sign of `x / y`), matching glibc `remquof`.
#[inline]
pub fn remquo(x: f32, y: f32) -> (f32, i32) {
    let ux = x.to_bits();
    let uy = y.to_bits();
    let sx = ux & SIGN_BIT;
    let sy = uy & SIGN_BIT;
    let ax = ux & !SIGN_BIT;
    let ay = uy & !SIGN_BIT;

    if ax >= EXP_MASK || ay > EXP_MASK || ay == 0 {
        return (domain_nan2(x, y), 0);
    }
    if ax == 0 || ay == EXP_MASK {
        return (x, 0);
    }

    let (ex, mx) = unpack(ax);
    let (ey, my) = unpack(ay);

    let div = my as u64;
    let mut rem = mx as u64;
    let mut q_low: u32 = 0;

    if ex >= ey {
        let mut rem_bits = ex - ey;
        if rem_bits == 0 {
            if rem >= div {
                rem -= div;
                q_low = 1;
            }
        } else {
            while rem_bits > 0 {
                let step = rem_bits.min(39);
                let num = rem << step;
                let q = num / div;
                rem = num % div;
                q_low = if step >= 3 {
                    (q as u32) & 7
                } else {
                    ((q_low << step).wrapping_add(q as u32)) & 7
                };
                rem_bits -= step;
            }
        }
    }

    // Compare 2 * rem vs div (at exponent ey, or shifted if ex < ey).
    let mut out_sign = sx;
    let mut final_e = ey;
    if ex < ey {
        // |x| < |y|; |x| > |y|/2 iff ey - ex == 1 and mx > my (if ==, q=0 is even).
        if ey - ex == 1 && mx > my {
            rem = (div << 1) - (mx as u64);
            final_e = ex;
            q_low = 1;
            out_sign ^= SIGN_BIT;
        } else {
            return (x, 0);
        }
    } else {
        let two_rem = rem << 1;
        if two_rem > div || (two_rem == div && (q_low & 1) != 0) {
            rem = div - rem;
            q_low = q_low.wrapping_add(1);
            out_sign ^= SIGN_BIT;
        }
    }

    let q_signed = if (sx ^ sy) != 0 {
        -(q_low as i32)
    } else {
        q_low as i32
    };

    if rem == 0 {
        return (f32::from_bits(out_sign), q_signed);
    }

    (pack(out_sign, final_e, rem as u32), q_signed)
}

/// IEEE 754 remainder of `x / y` rounded to nearest even integer quotient (exact, no `INEXACT`).
#[inline]
pub fn remainder(x: f32, y: f32) -> f32 {
    remquo(x, y).0
}
