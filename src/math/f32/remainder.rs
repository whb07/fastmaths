//! Exact IEEE 754 `f32` remainders: `fmod`, `remainder`, `remquo`.

use super::utils::domain_nan2;
use super::{EXP_MASK, MANT_MASK, SIGN_BIT};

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

    let (mut ex, mut mx) = if (ax >> 23) == 0 {
        let s = ax.leading_zeros() as i32 - 8;
        (1 - s, ax << s)
    } else {
        ((ax >> 23) as i32, (ax & MANT_MASK) | (1u32 << 23))
    };
    let (ey, my) = if (ay >> 23) == 0 {
        let s = ay.leading_zeros() as i32 - 8;
        (1 - s, ay << s)
    } else {
        ((ay >> 23) as i32, (ay & MANT_MASK) | (1u32 << 23))
    };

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
    mx = rem as u32;
    ex = ey;
    // Normalize mx to have bit 23 set.
    let s = mx.leading_zeros() as i32 - 8;
    if s > 0 {
        mx <<= s;
        ex -= s;
    }
    if ex > 0 {
        f32::from_bits(sx | ((ex as u32) << 23) | (mx & MANT_MASK))
    } else {
        let shift = 1 - ex;
        f32::from_bits(sx | (mx >> shift))
    }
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
    if ax == 0 {
        return (x, 0);
    }
    if ay == EXP_MASK {
        return (x, 0);
    }

    let (ex, mx) = if (ax >> 23) == 0 {
        let s = ax.leading_zeros() as i32 - 8;
        (1 - s, ax << s)
    } else {
        ((ax >> 23) as i32, (ax & MANT_MASK) | (1u32 << 23))
    };
    let (ey, my) = if (ay >> 23) == 0 {
        let s = ay.leading_zeros() as i32 - 8;
        (1 - s, ay << s)
    } else {
        ((ay >> 23) as i32, (ay & MANT_MASK) | (1u32 << 23))
    };

    let div = my as u64;
    let mut rem = mx as u64;
    let mut q_low: u32 = 0;

    if ex >= ey {
        let mut rem_bits = ex - ey;
        if rem_bits == 0 {
            let q0 = rem / div;
            rem %= div;
            q_low = (q0 as u32) & 7;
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
        // |x| < |y|; compare |x| with |y|/2.
        let shift = ey - ex;
        let cmp = if shift == 1 {
            // 2 * mx * 2^(ex - 1) vs my * 2^(ey - 1) => mx vs my
            mx.cmp(&my)
        } else {
            core::cmp::Ordering::Less
        };
        if cmp == core::cmp::Ordering::Greater {
            // |x| > |y|/2 -> subtract |y| (q = 1, sign flips).
            rem = (div << 1) - (mx as u64);
            final_e = ex;
            q_low = 1;
            out_sign ^= SIGN_BIT;
        } else {
            // |x| <= |y|/2 (and if ==, q=0 is even so stay at x).
            return (x, 0);
        }
    } else {
        let two_rem = rem << 1;
        if two_rem > div || (two_rem == div && (q_low & 1) != 0) {
            rem = div - rem;
            q_low = q_low.wrapping_add(1) & 7;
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

    let mut m = rem as u32;
    let mut e = final_e;
    let s = m.leading_zeros() as i32 - 8;
    if s > 0 {
        m <<= s;
        e -= s;
    }
    let r = if e > 0 {
        f32::from_bits(out_sign | ((e as u32) << 23) | (m & MANT_MASK))
    } else {
        f32::from_bits(out_sign | (m >> (1 - e)))
    };
    (r, q_signed)
}

/// IEEE 754 remainder of `x / y` rounded to nearest even integer quotient (exact, no `INEXACT`).
#[inline]
pub fn remainder(x: f32, y: f32) -> f32 {
    remquo(x, y).0
}
