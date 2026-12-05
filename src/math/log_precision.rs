//! Directed rounding for binary64 logarithms and inverse hyperbolic functions.

use super::arch::{Rounding, rounding_mode};
use super::fixed::{Base, Fixed, LN2};
use super::utils::rounds_to_nearest;

const INV_LN2: [u64; 4] = [
    0xd6ae_f551_bad2_b4b1,
    0x7d0f_fda0_d23a_7d11,
    0x7154_7652_b82f_e177,
    1,
];
const INV_LN10: [u64; 4] = [
    0x1f71_a301_22e4_d101,
    0x9aad_d557_d699_ee19,
    0x6f2d_ec54_9b94_38ca,
    0,
];

/// Round an approximate double-double logarithm. The bits describe a
/// positive value, with a sign-extended exponent for normalized subnormals.
/// Callers exclude exact results before the INEXACT-raising mode probe.
#[inline(always)]
pub(super) fn finish_log(ix: u64, hi: f64, lo: f64, base: Base) -> f64 {
    if rounds_to_nearest() {
        return hi + lo;
    }
    log_near_boundary(LogInput::Encoded(ix, base), hi, lo)
}

/// Round an inexact finite log1p, with |x| >= 2^-54.
#[inline(always)]
pub(super) fn finish_log1p(x: f64, hi: f64, lo: f64) -> f64 {
    if rounds_to_nearest() {
        return hi + lo;
    }
    log1p_directed(x, hi, lo)
}

#[inline(always)]
pub(super) fn log1p_directed(x: f64, hi: f64, lo: f64) -> f64 {
    log_near_boundary(LogInput::OnePlus(x), hi, lo)
}

#[inline(always)]
pub(super) fn atanh_directed(x: f64, hi: f64, lo: f64) -> f64 {
    log_near_boundary(LogInput::Atanh(x), hi, lo)
}

#[inline(always)]
pub(super) fn asinh_directed(x: f64, hi: f64, lo: f64) -> f64 {
    log_near_boundary(LogInput::Asinh(x), hi, lo)
}

/// Round a finite acosh result for x > 1.
#[inline(always)]
pub(super) fn finish_acosh(x: f64, hi: f64, lo: f64) -> f64 {
    if rounds_to_nearest() {
        return hi + lo;
    }
    log_near_boundary(LogInput::Acosh(x), hi, lo)
}

#[derive(Clone, Copy)]
enum LogInput {
    Encoded(u64, Base),
    OnePlus(f64),
    Atanh(f64),
    Asinh(f64),
    Acosh(f64),
}

#[cold]
#[inline(never)]
fn log_near_boundary(input: LogInput, hi: f64, lo: f64) -> f64 {
    let error = hi.abs() * f64::from_bits(0x3c60_0000_0000_0000); // 2^-57
    let lower = hi + (lo - error);
    let upper = hi + (lo + error);
    if lower == upper {
        return lower;
    }
    let negative = match input {
        LogInput::Encoded(ix, _) => (ix as i64) < (1.0f64.to_bits() as i64),
        LogInput::OnePlus(x) | LogInput::Atanh(x) | LogInput::Asinh(x) => x.is_sign_negative(),
        LogInput::Acosh(_) => false,
    };
    let up = rounding_mode()
        == if negative {
            Rounding::Down
        } else {
            Rounding::Up
        };
    let (lo, hi) = log_interval::<3>(input, up);
    let bits = if lo == hi {
        lo
    } else {
        let (lo, hi) = log_interval::<4>(input, up);
        // When the narrower interval still crosses a representable value,
        // return that boundary as the faithful rounding.
        if up { lo } else { hi }
    };
    f64::from_bits(bits | (u64::from(negative) << 63))
}

fn log_interval<const M: usize>(input: LogInput, up: bool) -> (u64, u64) {
    let log = match input {
        LogInput::Encoded(ix, base) => {
            let log = log_magnitude::<M>(ix);
            match base {
                Base::Two => log.mul(Fixed::from_192(&INV_LN2)),
                Base::Natural => log,
                Base::Ten => log.mul(Fixed::from_192(&INV_LN10)),
            }
        }
        LogInput::OnePlus(x) => log1p_magnitude::<M>(x),
        // atanh(x) = (ln(1 + x) - ln(1 - x))/2. The logarithms
        // have opposite signs, so add their magnitudes.
        LogInput::Atanh(x) => log1p_magnitude::<M>(x).add(log1p_magnitude::<M>(-x)).shr(1),
        LogInput::Asinh(x) => inverse_hyperbolic_magnitude::<M, false>(x.abs()),
        LogInput::Acosh(x) => inverse_hyperbolic_magnitude::<M, true>(x),
    };

    // |r| <= 1/3 limits propagation of Taylor-term truncation to a
    // geometric series. The errors from ln(2) and the reciprocal base
    // logarithm grow by factors at most 1074 and 745, respectively.
    // The series for the small logarithm correction and the fixed-point
    // square root contribute fewer than 32 fixed-point units combined.
    let error = Fixed::<M>::shifted(8192, 0);
    (
        log.sub(error).0.rounded_bits(0, up),
        log.add(error).rounded_bits(0, up),
    )
}

/// Magnitude of ln(x). The encoding extends the exponent for subnormals.
pub(super) fn log_magnitude<const M: usize>(ix: u64) -> Fixed<M> {
    let k = ((ix as i64) >> 52) as i32 - 1023;
    let fraction = ix & ((1u64 << 52) - 1);
    // x = 2^k m, with 1 <= m < 2. ln(m) = 2 atanh((m-1)/(m+1)).
    let r =
        Fixed::<M>::shifted(fraction, Fixed::<M>::FRAC).div_word(u128::from((1 << 53) + fraction));
    let ln_m = log_series(r);
    let k_ln2 = Fixed::<M>::shifted(u64::from(k.unsigned_abs()), Fixed::<M>::FRAC)
        .mul(Fixed::from_192(&LN2));
    if k < 0 {
        k_ln2.sub(ln_m).0
    } else {
        k_ln2.add(ln_m)
    }
}

/// 2 atanh(r) for a reduced logarithm argument with 0 <= r <= 1/3.
pub(super) fn log_series<const M: usize>(r: Fixed<M>) -> Fixed<M> {
    let square = r.mul(r);
    let mut term = r;
    let mut series = term;
    for n in (3..=151).step_by(2) {
        term = term.mul(square);
        if term.0 == [0; M] {
            break;
        }
        series = series.add(term.div_word(n));
    }
    series.add(series)
}

fn log1p_magnitude<const M: usize>(x: f64) -> Fixed<M> {
    let h = if x < super::log1p::TWO_53 { 1.0 + x } else { x };
    let ix = h.to_bits();
    let log = log_magnitude(ix);
    if x <= -0.5 {
        return log; // 1 + x is exact by Sterbenz's lemma.
    }

    // Scale by 2^(52-k) so h is the integer significand. Form the
    // residual of 1 + x, and divide by that significand to get l/h.
    let k = (ix >> 52) as i32 - 1023;
    let scale = 52 - k;
    let significand = (ix & ((1u64 << 52) - 1)) | (1u64 << 52);
    let one = Fixed::<M>::from_scaled_float(1.0, scale);
    let (delta, negative) = if x >= super::log1p::TWO_53 {
        (one, false)
    } else {
        let scaled = Fixed::<M>::from_scaled_float(x, scale);
        let exact = if x < 0.0 {
            one.sub(scaled).0
        } else {
            one.add(scaled)
        };
        let rounded = Fixed::<M>::shifted(significand, Fixed::<M>::FRAC);
        let (delta, negative) = exact.sub(rounded);
        (
            if negative {
                rounded.sub(exact).0
            } else {
                delta
            },
            negative,
        )
    };

    // ln(1 + l/h) through the cubic term. |l/h| <= 2^-52 makes the
    // omitted fourth and higher terms smaller than one fixed-point unit.
    let r = delta.div_word(u128::from(significand));
    let correction = small_log1p_magnitude(r, negative);
    if negative == (x < 0.0) {
        log.add(correction)
    } else {
        log.sub(correction).0
    }
}

fn small_log1p_magnitude<const M: usize>(r: Fixed<M>, negative: bool) -> Fixed<M> {
    let r2 = r.mul(r);
    let even = r2.shr(1);
    let odd = r.add(r2.mul(r).div_word(3));
    if negative {
        odd.add(even)
    } else {
        odd.sub(even).0
    }
}

/// ln(x + sqrt(x^2 ± 1)), with x positive and x > 1 for acosh.
fn inverse_hyperbolic_magnitude<const M: usize, const ACOSH: bool>(x: f64) -> Fixed<M> {
    // Normalize by 2^k so both terms inside the logarithm fit in fixed point.
    let k = (((x.to_bits() >> 52) as i32) - 1023).max(0);
    let scaled_bits = x.to_bits() - ((k as u64) << 52);
    let scaled = Fixed::<M>::from_float(f64::from_bits(scaled_bits));
    let root = if ACOSH && k == 0 {
        // x^2 - 1 = (x - 1)(x + 1). Normalize the small factor by an
        // even exponent so the square-root seed stays in [1, 4).
        let d = x - 1.0;
        let shift = ((1024 - (d.to_bits() >> 52) as i32) / 2) as usize;
        let ds = Fixed::<M>::from_scaled_float(d, (2 * shift) as i32);
        let sum = scaled.add(Fixed::shifted(1, Fixed::<M>::FRAC));
        sqrt_fixed(ds.mul(sum)).shr(shift)
    } else if 2 * k > Fixed::<M>::FRAC {
        // The contribution of 2^-2k to the root is below one fixed-point unit.
        scaled
    } else {
        let squared = scaled.mul(scaled);
        let correction = Fixed::shifted(1, Fixed::<M>::FRAC - 2 * k);
        let square = if ACOSH {
            squared.sub(correction).0
        } else {
            squared.add(correction)
        };
        sqrt_fixed(square)
    };
    let arg = scaled.add(root);
    let hi_bits = arg.rounded_bits(0, false);
    let hi = Fixed::from_float(f64::from_bits(hi_bits));
    let log = log_magnitude(hi_bits + ((k as u64) << 52));
    let r = divide_by_float(arg.sub(hi).0, hi_bits, 0);
    log.add(small_log1p_magnitude(r, false))
}

/// Refine a binary64 root using a fixed divisor. Each residual correction
/// gains about 50 bits since the seed differs from the root by less than
/// 2^-50 relative. The last correction's truncation is at fixed precision.
fn sqrt_fixed<const M: usize>(square: Fixed<M>) -> Fixed<M> {
    let seed = super::sqrt(f64::from_bits(square.rounded_bits(0, false)));
    let mut root = Fixed::<M>::from_float(seed);
    for _ in 0..M {
        let squared = root.mul(root);
        let (delta, negative) = square.sub(squared);
        let residual = if negative {
            squared.sub(square).0
        } else {
            delta
        };
        let correction = divide_by_float(residual, seed.to_bits(), 1);
        root = if negative {
            root.sub(correction).0
        } else {
            root.add(correction)
        };
    }
    root
}

/// Divide by 2^scale times a positive binary64 value in [1/2, 8).
fn divide_by_float<const M: usize>(value: Fixed<M>, bits: u64, scale: i32) -> Fixed<M> {
    let exponent = (bits >> 52) as i32 - 1023;
    let significand = (bits & ((1 << 52) - 1)) | (1 << 52);
    let factor = Fixed::shifted(1, Fixed::<M>::FRAC + 52 - exponent - scale);
    value.mul(factor).div_word(u128::from(significand))
}
