//! cbrt(x) implementation.
//!
//! Splits exponent by 3, uses a polynomial for the mantissa, and refines with
//! Newton iterations. This mirrors glibc/core-math style for accuracy and speed.

use super::scalbn_internal;

const CBRT2: f64 = 1.259_921_049_894_873_164_8; // 2^(1/3)
const SQR_CBRT2: f64 = 1.587_401_051_968_199_474_8; // 2^(2/3)
const TWO_POW_1022: f64 = f64::from_bits(0x7fd0_0000_0000_0000);
const FACTOR: [f64; 5] = [1.0 / SQR_CBRT2, 1.0 / CBRT2, 1.0, CBRT2, SQR_CBRT2];

#[inline]
fn frexp(mut x: f64) -> (f64, i32) {
    let mut ux = x.to_bits();
    let mut exp = ((ux >> 52) & 0x7ff) as i32;
    if exp == 0 {
        if x == 0.0 {
            return (x, 0);
        }
        x *= f64::from_bits(0x4350_0000_0000_0000u64); // 2^54
        ux = x.to_bits();
        exp = ((ux >> 52) & 0x7ff) as i32 - 54;
    }
    let exp_out = exp - 1022;
    let mant = f64::from_bits((ux & 0x000f_ffff_ffff_ffffu64) | (1022u64 << 52));
    (mant, exp_out)
}

#[inline(always)]
fn div_rem_3(x: i32) -> (i32, i32) {
    // Truncating division by 3 via reciprocal multiply.
    let sign = x >> 31;
    let ux = ((x ^ sign) as u32).wrapping_sub(sign as u32);
    let uq = ((ux as u64 * 0xaaaa_aaab_u64) >> 33) as i32;
    let q = (uq ^ sign) - sign;
    let r = x - q * 3;
    (q, r)
}

#[inline]
pub fn cbrt(x: f64) -> f64 {
    if x.is_nan() || x.is_infinite() || x == 0.0 {
        return x;
    }

    let ax = x.abs();
    let (xm, xe) = frexp(ax);

    let u = 0.354_895_765_043_919_86
        + xm * (1.508_191_937_815_849
            + xm * (-2.114_994_941_673_712_9
                + xm * (2.446_931_225_635_344_3
                    + xm * (-1.834_692_774_836_130_9
                        + xm * (0.784_932_344_976_639_3 - 0.145_263_899_385_486_38 * xm)))));

    let (q, r) = div_rem_3(xe);
    let idx = (2 + r) as usize;
    let t2 = u * u * u;
    let ym = u * (t2 + 2.0 * xm) / (2.0 * t2 + xm) * FACTOR[idx];

    let mut y = scalbn_internal(ym, q);
    if x.is_sign_negative() {
        y = -y;
    }

    if ax >= TWO_POW_1022 {
        // y^3 can overflow here (y may round just above cbrt(DBL_MAX)), which
        // turned the correction into -inf. Take the same Newton step on
        // (x/8, y/2) and double it: power-of-two scaling is exact at this
        // magnitude, so the result is what the unscaled step would give.
        let h = 0.5 * y;
        let h2 = h * h;
        y += 2.0 * ((0.125 * x - h2 * h) / (3.0 * h2));
        return y;
    }
    let y2 = y * y;
    if y2 != 0.0 && y2.is_finite() {
        let y3 = y2 * y;
        y += (x - y3) / (3.0 * y2);
    }
    y
}

#[cfg(test)]
mod tests {
    use super::cbrt;

    #[test]
    fn cbrt_near_dbl_max_is_finite_and_signed() {
        // cbrt(DBL_MAX) = 5.643803094122362e102 (correctly rounded, MPFR).
        let expected = f64::from_bits(0x5544_28a2_f98d_728b);
        assert_eq!(cbrt(f64::MAX), expected);
        assert_eq!(cbrt(-f64::MAX), -expected);
        let mut x = f64::MAX;
        for _ in 0..64 {
            let y = cbrt(x);
            assert!(y.is_finite() && y > 0.0, "cbrt({x:e}) = {y:e}");
            assert_eq!(cbrt(-x), -y, "cbrt(-{x:e})");
            x = f64::from_bits(x.to_bits() - 1);
        }
    }
}
