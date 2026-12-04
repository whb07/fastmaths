//! tanh(x) from its odd Taylor series or a compensated exponential quotient.
//!
//! - |x| < 2^-55: x (1 - 2^-60), rounded like x - x^3/3 in every mode.
//! - |x| < 2^-13: x - x^3/3 + 2x^5/15.
//! - |x| < 1/4: x + x^3 y(x^2), with y's leading coefficient and the product
//!   x^3 y in double-double, so the result is rounded essentially once
//!   (no exponential or division).
//! - |x| < 19.06: 1 - 2 / (e^(2|x|) + 1), with e^(2|x|) + 1 and the quotient
//!   in double-double.
//! - beyond: the result rounds to +-1.

use super::expm1::exp_add_dd;
use super::{copysign, fasttwosum, mla, mul_err, residual};

const TINY_BITS: u64 = 0x3c80_0000_0000_0000; // 2^-55
const SMALL_BITS: u64 = 0x3f20_0000_0000_0000; // 2^-13
// First binary64 input whose tanh rounds to 1 in round-to-nearest.
const SATURATION_BITS: u64 = 0x4033_0fc1_931f_09ca;
const SIGN_MASK: u64 = 1 << 63;
const INF_BITS: u64 = 0x7ff0_0000_0000_0000;
const TWO60: f64 = f64::from_bits(0x43b0_0000_0000_0000);
const TWO_M60: f64 = f64::from_bits(0x3c30_0000_0000_0000);

// Taylor coefficients a_n of x^(2n-1), tanh(x) = x + x^3 (a_2 + a_3 z + ...)
// with z = x^2 (correctly rounded; a_2 = -1/3 as a double-double). Through
// a_13 the omitted terms are below 2^-66 of the result for |x| < 1/4.
const A2_HI: f64 = f64::from_bits(0xbfd5_5555_5555_5555); // -1/3
const A2_LO: f64 = f64::from_bits(0xbc75_5555_5555_5555);
const A3: f64 = f64::from_bits(0x3fc1_1111_1111_1111); // 2/15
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
        } else {
            copysign(1.0, x)
        };
    }

    let ax = f64::from_bits(ax_bits);
    if ax < 0.25 {
        return tanh_series::<HW>(x);
    }
    // 1 - 2 / (e^(2|x|) + 1) with the denominator from exp's double-double
    // core and the quotient corrected by its residual.
    let (h, l) = exp_add_dd::<HW, 0>(2.0 * ax, 1.0);
    let mut lo = 0.0;
    let hi = fasttwosum(h, l, &mut lo);
    let inv = 1.0 / hi;
    let q = -2.0 * inv;
    let ql = (residual::<HW>(q, hi, -2.0) - q * lo) * inv;
    let mut e = 0.0;
    let r = fasttwosum(1.0, q, &mut e);
    copysign(r + (e + ql), x)
}

/// tanh(x) for 2^-13 <= |x| < 1/4: x + x^3 y(z), z = x^2, with y, x^3 (with
/// z's rounding error), their product and its sum with x in double-double.
#[inline(always)]
fn tanh_series<const HW: bool>(x: f64) -> f64 {
    let zh = x * x;
    let zl = mul_err::<HW>(x, x, zh);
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
    let pl = mla::<HW>(A3, zl, mul_err::<HW>(A3, zh, ph));
    let mut e = 0.0;
    let yh = fasttwosum(A2_HI, ph, &mut e);
    let yl = e + (A2_LO + (pl + z2 * r));
    // x^3 = ah + al.
    let ah = x * zh;
    let al = mla::<HW>(x, zl, mul_err::<HW>(x, zh, ah));
    // t = x^3 y, and x + t (|x| > |t|).
    let th = ah * yh;
    let tl = mla::<HW>(ah, yl, mla::<HW>(al, yh, mul_err::<HW>(ah, yh, th)));
    let mut e2 = 0.0;
    let s = fasttwosum(x, th, &mut e2);
    s + (e2 + tl)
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
