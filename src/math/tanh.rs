//! tanh(x) from its odd Taylor series or a compensated exponential quotient.
//!
//! - |x| < 2^-55: x (1 - 2^-60), rounded like x - x^3/3 in every mode.
//! - |x| < 2^-13: x - x^3/3 + 2x^5/15.
//! - |x| < 1/4: x + x^3 y(x^2), with y's leading coefficient and the product
//!   x^3 y in double-double, so the result is rounded essentially once
//!   (no exponential or division).
//! - |x| < 19.06: 1 - 2 / (e^(2|x|) + 1), with e^(2|x|) + 1 and the quotient
//!   in double-double.
//! - beyond: the result is between ±1 and its midpoint toward zero.

use super::arch::{Rounding, rounding_mode};
use super::exp_precision::exp_series;
use super::expm1::exp_add_dd;
use super::fixed::Fixed;
use super::utils::{mul_err_approx, raise_underflow, signed_sum, square_err_approx};
use super::{copysign, fasttwosum, mla, residual};

const TINY_BITS: u64 = 0x3c80_0000_0000_0000; // 2^-55
const SMALL_BITS: u64 = 0x3f20_0000_0000_0000; // 2^-13
// First binary64 input whose tanh rounds to 1 in round-to-nearest.
const SATURATION_BITS: u64 = 0x4033_0fc1_931f_09ca;
const SIGN_MASK: u64 = 1 << 63;
const INF_BITS: u64 = 0x7ff0_0000_0000_0000;
const TWO60: f64 = f64::from_bits(0x43b0_0000_0000_0000);
const TWO_M60: f64 = f64::from_bits(0x3c30_0000_0000_0000);

// Taylor coefficients a_n of x^(2n-1), tanh(x) = x + x^3 (a_2 + a_3 z + ...)
// with z = x^2. The first two coefficients are double-double. Through a_13
// the omitted terms are below 2^-66 of the result for |x| < 1/4.
const A2_HI: f64 = f64::from_bits(0xbfd5_5555_5555_5555); // -1/3
const A2_LO: f64 = f64::from_bits(0xbc75_5555_5555_5555);
const A3: f64 = f64::from_bits(0x3fc1_1111_1111_1111); // 2/15
const A3_LO: f64 = f64::from_bits(0x3c41_1111_1111_1111); // residual of 2/15
const A4: f64 = f64::from_bits(0xbfab_a1ba_1ba1_ba1c); // -17/315
const A5: f64 = f64::from_bits(0x3f96_64f4_882c_10fa);
const A6: f64 = f64::from_bits(0xbf82_26e3_55e6_c23d);
const A7: f64 = f64::from_bits(0x3f6d_6d3d_0e15_7de0);
const A8: f64 = f64::from_bits(0xbf57_da36_452b_75e3);
const A9: f64 = f64::from_bits(0x3f43_5582_4803_6744);
const A10: f64 = f64::from_bits(0xbf2f_57d7_734d_1664);
const A11: f64 = f64::from_bits(0x3f19_67e1_8afc_afad);
const A12: f64 = f64::from_bits(0xbf04_97d8_eea2_5259);
const A13: f64 = f64::from_bits(0x3ef0_b132_d39a_6050);

/// Hyperbolic tangent, correctly rounded except in rare hard cases.
#[inline(always)]
pub fn tanh(x: f64) -> f64 {
    dispatch_fma!(tanh_impl, tanh_fma, x)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
#[inline]
unsafe fn tanh_fma(x: f64) -> f64 {
    tanh_impl::<true>(x)
}

#[inline(always)]
fn tanh_impl<const HW: bool>(x: f64) -> f64 {
    let ax_bits = x.to_bits() & !SIGN_MASK;
    if ax_bits.wrapping_sub(SMALL_BITS) >= SATURATION_BITS - SMALL_BITS {
        if ax_bits < SMALL_BITS {
            if ax_bits < TINY_BITS {
                if ax_bits == 0 {
                    return x;
                }
                // In the scaled calculation the final result can be
                // exact, so explicitly raise the flags for tiny results.
                if ax_bits < f64::MIN_POSITIVE.to_bits()
                    || (ax_bits == f64::MIN_POSITIVE.to_bits()
                        && (!cfg!(any(target_arch = "x86", target_arch = "x86_64"))
                            || matches!(
                                (x.is_sign_negative(), rounding_mode()),
                                (_, Rounding::TowardZero)
                                    | (false, Rounding::Down)
                                    | (true, Rounding::Up)
                            )))
                {
                    raise_underflow();
                }
                // tanh(x) = x - x^3/3 lies strictly between x and its
                // neighbour towards zero, and so does x (1 - 2^-60): rounded
                // once (the scalings are exact for a normal result) it is
                // correct in every rounding mode, where x (1 + x) could
                // round up two steps; scaling up first keeps the product
                // from underflowing.
                return (x * TWO60 - x) * TWO_M60;
            }
            // At |x| <= 2^-13 the omitted O(x^7) term is below 2^-82 |x|, and
            // the correction is so small relative to x that a separate
            // rounding of its product (without FMA) does not matter.
            let z = x * x;
            return mla::<HW>(x * z, mla::<HW>(z, 2.0 / 15.0, -1.0 / 3.0), x);
        }
        return if ax_bits > INF_BITS {
            x + x
        } else if ax_bits == INF_BITS {
            copysign(1.0, x)
        } else {
            static OFFSET: f64 = f64::from_bits(0x3c80_0000_0000_0000); // 2^-55
            // SAFETY: reading a valid static. The subtraction must round
            // in the current mode and raise INEXACT for a finite input.
            let offset = unsafe { core::ptr::read_volatile(&OFFSET) };
            copysign(1.0, x) - copysign(offset, x)
        };
    }

    let ax = f64::from_bits(ax_bits);
    if ax < 0.25 {
        return tanh_series::<HW>(x);
    }
    // 1 - 2 / (e^(2|x|) + 1) with the denominator from exp's double-double
    // core and the quotient corrected by its residual.
    let (h, l) = exp_add_dd::<HW, 0>(2.0 * ax, 1.0);
    let inv = 1.0 / h;
    let q = -2.0 * inv;
    let rem = if HW {
        residual::<HW>(q, h, -2.0)
    } else {
        let product = q * h;
        (-2.0 - product) - mul_err_approx::<false>(q, h, product)
    };
    // The denominator's low part contains the cubic exponential term,
    // so |l/h| can approach 2^-25. Applying the residual with 1/h alone
    // can miss several ULPs. Use (1/h)(1 - l/h) to include the quadratic
    // correction, with remaining relative error of order |l/h|^3.
    let corrected_inverse = inv * mla::<HW>(-l, inv, 1.0);
    let ql = (rem - q * l) * corrected_inverse;
    let mut e = 0.0;
    let r = fasttwosum(1.0, q, &mut e);
    signed_sum(r, e + ql, x.to_bits() & SIGN_MASK)
}

/// tanh(x) for 2^-13 <= |x| < 1/4: x + x^3 y(z), z = x^2, with y, x^3 (with
/// z's rounding error), their product and its sum with x in double-double.
#[inline(always)]
fn tanh_series<const HW: bool>(x: f64) -> f64 {
    let zh = x * x;
    let zl = square_err_approx::<HW>(x, zh);
    // R(z) = a_4 + a_5 z + ... + a_13 z^9 (Estrin).
    let z2 = zh * zh;
    let z4 = z2 * z2;
    let z8 = z4 * z4;
    let r03 = mla::<HW>(z2, mla::<HW>(zh, A7, A6), mla::<HW>(zh, A5, A4));
    let r47 = mla::<HW>(z2, mla::<HW>(zh, A11, A10), mla::<HW>(zh, A9, A8));
    let r = mla::<HW>(z8, mla::<HW>(zh, A13, A12), mla::<HW>(z4, r47, r03));
    // y = a_2 + a_3 z + z^2 R: the first two terms in double-double (z's
    // rounding error included), z^2 R (below 1/1900 of y) in double. a_3 z
    // in double reached 7e-4 ULP of error, enough to step past 1 ULP when
    // rounding upward. |a_2| > |a_3 z|, so the fast two-sum is exact.
    let ph = A3 * zh;
    let pl = mla::<HW>(
        A3_LO,
        zh,
        mla::<HW>(A3, zl, mul_err_approx::<HW>(A3, zh, ph)),
    );
    let mut e = 0.0;
    let yh = fasttwosum(A2_HI, ph, &mut e);
    let yl = e + (A2_LO + (pl + z2 * r));
    // x^3 = ah + al.
    let ah = x * zh;
    let al = mla::<HW>(x, zl, mul_err_approx::<HW>(x, zh, ah));
    // t = x^3 y, and x + t (|x| > |t|).
    let th = ah * yh;
    let tl = mla::<HW>(ah, yl, mla::<HW>(al, yh, mul_err_approx::<HW>(ah, yh, th)));
    let mut e2 = 0.0;
    let s = fasttwosum(x, th, &mut e2);
    let low = e2 + tl;
    // |z| <= 1/16. The rounded higher-order polynomial is weighted by
    // z^3 relative to x, and additions to yl are weighted by z. Allow
    // 2^-63 relative error for their roundoff and the Taylor remainder.
    let error = x.abs() * f64::from_bits(0x3c00_0000_0000_0000);
    let lower = s + (low - error);
    if lower == s + (low + error) {
        return lower;
    }
    tanh_series_accurate(x)
}

#[cold]
#[inline(never)]
fn tanh_series_accurate(x: f64) -> f64 {
    let negative = x.is_sign_negative();
    let mode = rounding_mode();
    let nearest = mode == Rounding::Nearest;
    let up = matches!(
        (negative, mode),
        (false, Rounding::Up) | (true, Rounding::Down)
    );
    let (lo, hi) = tanh_series_interval::<3>(x.abs(), nearest, up);
    let bits = if lo == hi {
        lo
    } else {
        let (lo, hi) = tanh_series_interval::<4>(x.abs(), nearest, up);
        // If a directed boundary still intersects the interval, that
        // boundary itself is a faithful result.
        if up { lo } else { hi }
    };
    f64::from_bits(bits | (x.to_bits() & SIGN_MASK))
}

fn tanh_series_interval<const M: usize>(x: f64, nearest: bool, up: bool) -> (u64, u64) {
    let one = Fixed::<M>::shifted(1, Fixed::<M>::FRAC);
    let exp = exp_series(Fixed::from_float(2.0 * x), true);
    // With z = (1 - exp(-2x))/2 < 1/5, tanh(x) = z / (1 - z).
    let z = one.sub(exp).0.shr(1);
    let mut term = z;
    let mut sum = z;
    for _ in 2..=96 {
        term = term.mul(z);
        if term.0 == [0; M] {
            break;
        }
        sum = sum.add(term);
    }
    // The exponential series costs fewer than 4 units per term. The
    // quotient amplifies errors in z by at most (1 - z)^-2 < 2, and the
    // geometric terms cost fewer than 2 units each. After 96 terms the
    // tail is below one unit even with 192 fractional bits.
    let error = Fixed::<M>::shifted(4096, 0);
    let round = |value: Fixed<M>| {
        let lo = value.rounded_bits(0, up);
        if !nearest {
            return lo;
        }
        let midpoint = Fixed::from_float(f64::from_bits(lo))
            .add(Fixed::from_float(f64::from_bits(lo + 1)))
            .shr(1);
        let (delta, below) = value.sub(midpoint);
        lo + u64::from(!below && (delta.0 != [0; M] || lo & 1 != 0))
    };
    (round(sum.sub(error).0), round(sum.add(error)))
}

#[cfg(test)]
mod tests {
    use super::tanh;

    #[test]
    fn tanh_rounding_regressions_match_mpfr() {
        let cases = [
            (f64::from_bits(0x3faf_22a3_bd41_1404), 0x3faf_18d4_3868_dff6),
            (0.99999999, 0x3fe8_5efa_b2d3_be3eu64),
            (0.3575106547513281, 0x3fd5_f407_eeed_5d04u64),
            (f64::from_bits(0x3fd3_92b1_20da_2700), 0x3fd2_fc1a_db39_cc05),
            (f64::from_bits(0x3ff0_f2b9_b762_73f0), 0x3fe9_21d5_8a6e_d3ab),
            (f64::from_bits(0x400d_508c_791a_19e8), 0x3fef_f540_7259_df6f),
            (f64::from_bits(0x4033_0fc1_931f_09c9), 0x3fef_ffff_ffff_ffff),
            (f64::from_bits(0x4033_0fc1_931f_09ca), 0x3ff0_0000_0000_0000),
        ];
        for (x, bits) in cases {
            assert_eq!(tanh(x).to_bits(), bits, "tanh({x})");
            assert_eq!(tanh(-x).to_bits(), bits | (1 << 63), "tanh(-{x})");
        }
    }
}
