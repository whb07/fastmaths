//! Fixed-point gamma near a directed rounding boundary.

use super::arch::{Rounding, rounding_mode};
use super::exp_precision::exp_series;
use super::fixed::{Fixed, LN2};
use super::log_precision::log_series;
use super::utils::raise_underflow;

type Value = Fixed<4>;
const FRAC: i32 = Value::FRAC;

// floor(2^192 * ln(sqrt(2 pi))) and floor(2^192 * |B_2n/(2n(2n-1))|).
const LOG_SQRT_TWO_PI: [u64; 4] = [
    0xcfb0_8f8d_1345_8b4d,
    0x94bc_9001_4419_2023,
    0xeb3f_8e43_25f5_a534,
    0,
];
#[rustfmt::skip]
const STIRLING: [[u64; 4]; 20] = [
    [0x5555555555555555, 0x5555555555555555, 0x1555555555555555, 0x0000000000000000],
    [0xb60b60b60b60b60b, 0x0b60b60b60b60b60, 0x00b60b60b60b60b6, 0x0000000000000000],
    [0x3403403403403403, 0x0340340340340340, 0x0034034034034034, 0x0000000000000000],
    [0x2702702702702702, 0x0270270270270270, 0x0027027027027027, 0x0000000000000000],
    [0x8c7f91ab87539c03, 0xae1d4e700dca8f15, 0x00372a3c5631fe46, 0x0000000000000000],
    [0x7daac36664f1f207, 0x07daac36664f1f20, 0x007daac36664f1f2, 0x0000000000000000],
    [0xa41a41a41a41a41a, 0x1a41a41a41a41a41, 0x01a41a41a41a41a4, 0x0000000000000000],
    [0x90a1b2c3d4e5f708, 0x08192a3b4c5d6e7f, 0x0790a1b2c3d4e5f7, 0x0000000000000000],
    [0xf430edfd2c703c0c, 0x30edfd2c703c0cff, 0x2dfd2c703c0cfff4, 0x0000000000000000],
    [0x9162983e954e0447, 0xdb9ce625987d4c0e, 0x6476701181f39edb, 0x0000000000000001],
    [0xea72219167002d3a, 0xa9c886459c00b4e9, 0x672219167002d3a7, 0x000000000000000d],
    [0x4a9292e6660d55b3, 0x712eb9e07ca39db4, 0xd9292e6660d55b3f, 0x000000000000009c],
    [0x740da740da740da7, 0xa740da740da740da, 0x1a740da740da740d, 0x0000000000000891],
    [0x2e2fd250842c8d54, 0xec24b48ff1b394d9, 0xc570e255bf59ff6e, 0x0000000000008d0c],
    [0x698234d582b96093, 0xfdc4469ccaedcb00, 0x44d3708d1c219ee4, 0x00000000000a8d10],
    [0x169abbc406169abb, 0xbbc406169abbc406, 0x8a169abbc406169a, 0x0000000000e8844d],
    [0x33b79890cede6243, 0x433b79890cede624, 0x6433b79890cede62, 0x0000000016d29a0f],
    [0xfc1e87e3cc19adfa, 0x25d858d36a2301e4, 0xc8cddaba98093571, 0x0000000288a233b3],
    [0xa85c40939a85c409, 0x5c40939a85c40939, 0x00939a85c40939a8, 0x00000050dde6f275],
    [0x42a243581714af64, 0x642a243581714af6, 0x4642a243581714af, 0x00000b4005bde03d],
];

/// Directed gamma after the fast interval crossed a representable value.
/// The caller excludes poles, |x| < 2^-110, positive exact factorials and
/// the extreme range cases.
#[cold]
#[inline(never)]
pub(super) fn gamma_directed(x: f64) -> f64 {
    let one = Value::shifted(1, FRAC);

    // Gamma(x) = Gamma(y)/product(x+i), with y >= 64. Keep the product
    // normalized to preserve its precision near poles and subnormals.
    let mut y = Value::from_float(x);
    let mut y_negative = x.is_sign_negative();
    let mut product = one;
    let mut product_exponent = 0;
    let mut negative = false;
    while y_negative || y.0[3] < 64 {
        let (mantissa, exponent) = normalize(y);
        product = product.mul(mantissa);
        product_exponent += exponent;
        if product.0[3] >= 2 {
            product = product.shr(1);
            product_exponent += 1;
        }
        if y_negative {
            negative = !negative;
            let (next, borrow) = y.sub(one);
            y = if borrow { one.sub(y).0 } else { next };
            y_negative = !borrow;
        } else {
            y = y.add(one);
        }
    }

    let ln2 = Fixed(LN2);
    let (ym, ye) = normalize(y);
    let lny = log_mantissa(ym).add(ln2.mul(Value::shifted(ye as u64, FRAC)));
    let inv_y = reciprocal(ym).shr(ye as usize);
    let square = inv_y.mul(inv_y);
    let mut correction = Fixed([0; 4]);
    for &coefficient in STIRLING.iter().rev() {
        correction = Fixed(coefficient).sub(square.mul(correction)).0;
    }
    // The positive-real remainder is bounded by the first omitted term
    // (DLMF 5.11(ii)), below 2^-197 at y >= 64.
    let log_gamma = y
        .sub(one.shr(1))
        .0
        .mul(lny)
        .sub(y)
        .0
        .add(Fixed(LOG_SQRT_TWO_PI))
        .add(inv_y.mul(correction));

    let log_product_scale = ln2.mul(Value::shifted(
        u64::from(product_exponent.unsigned_abs()),
        FRAC,
    ));
    let log_product_mantissa = log_mantissa(product);
    let (log, log_negative) = if product_exponent < 0 {
        (
            log_gamma.add(log_product_scale.sub(log_product_mantissa).0),
            false,
        )
    } else {
        let log_product = log_product_scale.add(log_product_mantissa);
        let (difference, borrow) = log_gamma.sub(log_product);
        (
            if borrow {
                log_product.sub(log_gamma).0
            } else {
                difference
            },
            borrow,
        )
    };

    // Reduce the absolute logarithm by an integer multiple of ln(2).
    let log_high = (log.0[3] << 48) | (log.0[2] >> 16);
    let k = (log_high / (LN2[2] >> 16)) as i32;
    let offset = ln2.mul(Value::shifted(k as u64, FRAC));
    let (reduced, borrow) = log.sub(offset);
    let reduced = if borrow { offset.sub(log).0 } else { reduced };
    let exp = exp_series(reduced, log_negative ^ borrow);
    let k = if log_negative { -k } else { k };
    let up = rounding_mode()
        == if negative {
            Rounding::Down
        } else {
            Rounding::Up
        };

    // Each of at most 248 products adds at most two units of relative
    // truncation error. The log series propagates errors geometrically
    // (r^2 <= 1/9), and ln(y)'s error is multiplied by y < 172. Allow
    // 2^24 units for their combined error and the reduced exponential.
    // If the interval crosses a representable value, round to that boundary.
    let error = Value::shifted(1 << 24, 0);
    let bound = if up { exp.sub(error).0 } else { exp.add(error) };
    let bits = bound.rounded_bits(k, up);
    if bits == f64::INFINITY.to_bits() || bound.rounded_bits(k, true) == f64::INFINITY.to_bits() {
        return super::overflow(negative);
    }
    if bits < f64::MIN_POSITIVE.to_bits()
        || (!cfg!(any(target_arch = "x86", target_arch = "x86_64"))
            && up
            && bits == f64::MIN_POSITIVE.to_bits())
    {
        raise_underflow();
    }
    f64::from_bits(bits | (u64::from(negative) << 63))
}

/// Split a positive value into a mantissa in [1, 2) and a binary exponent.
fn normalize(x: Value) -> (Value, i32) {
    let top = x.0.iter().rposition(|&word| word != 0).unwrap();
    let exponent = 64 * top as i32 + 63 - x.0[top].leading_zeros() as i32 - FRAC;
    if exponent >= 0 {
        return (x.shr(exponent as usize), exponent);
    }
    let shift = exponent.unsigned_abs() as usize;
    let (whole, bits) = (shift / 64, shift % 64);
    let mut words = [0; 4];
    for (i, word) in words.iter_mut().enumerate().skip(whole) {
        let source = i - whole;
        *word = x.0[source] << bits;
        if bits != 0 && source != 0 {
            *word |= x.0[source - 1] >> (64 - bits);
        }
    }
    (Fixed(words), exponent)
}

/// Reciprocal of a mantissa in [1, 2) by Newton iteration.
fn reciprocal(x: Value) -> Value {
    let two = Value::shifted(2, FRAC);
    let mut r = Value::shifted(1, FRAC - 1);
    for _ in 0..8 {
        r = r.mul(two.sub(x.mul(r)).0);
    }
    r
}

fn log_mantissa(x: Value) -> Value {
    let one = Value::shifted(1, FRAC);
    let r = x.sub(one).0.mul(reciprocal(x.add(one).shr(1))).shr(1);
    log_series(r)
}
