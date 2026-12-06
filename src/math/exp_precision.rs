//! Directed rounding for the exponential functions.

use super::arch::{Rounding, rounding_mode};
use super::exp::exp_dd;
use super::fixed::{Base, Fixed, LN2, LN10};
use super::utils::{mla, mul_err, raise_underflow};

/// An interval for the directed rounding of base^x, computed at 128 or
/// 192 fractional bits. The caller has already checked the input range.
fn exp_interval<const M: usize>(x: f64, k: i32, up: bool, base: Base) -> (u64, u64) {
    let ln2 = Fixed::<M>::from_192(&LN2);
    let (reduced, negative) = if matches!(base, Base::Two) {
        // x and k differ by less than one, so x - k is exact.
        let r = x - f64::from(k);
        (Fixed::from_float(r).mul(ln2), r.is_sign_negative())
    } else {
        let mut input = Fixed::from_float(x);
        if matches!(base, Base::Ten) {
            input = input.mul(Fixed::from_192(&LN10));
        }
        let scale = Fixed::shifted(u64::from(k.unsigned_abs()), Fixed::<M>::FRAC);
        let offset = ln2.mul(scale);
        let (diff, borrow) = input.sub(offset);
        let reduced = if borrow { offset.sub(input).0 } else { diff };
        (reduced, x.is_sign_negative() ^ borrow)
    };

    let sum = exp_series(reduced, negative);
    // |r| < 0.7, |k| <= 1163, |x| <= 350 for base 10. Truncating the
    // logarithms changes exp(r) by less than 3100 fixed-point units.
    // Each of at most 80 Taylor terms incurs less
    // than 4 more units including propagated truncation, with a remainder
    // below 4 units after the last term.
    let error = Fixed::<M>::shifted(8192, 0);
    (
        sum.sub(error).0.rounded_bits(k, up),
        sum.add(error).rounded_bits(k, up),
    )
}

pub(super) fn exp_series<const M: usize>(reduced: Fixed<M>, negative: bool) -> Fixed<M> {
    let mut term = Fixed::<M>::shifted(1, Fixed::<M>::FRAC);
    let mut sum = term;
    for n in 1..=80 {
        term = term.mul(reduced).div_word(n);
        if term.0 == [0; M] {
            break;
        }
        sum = if negative && n % 2 == 1 {
            sum.sub(term).0
        } else {
            sum.add(term)
        };
    }
    sum
}

fn hyperbolic_interval<const M: usize, const COSH: bool>(ax: f64, k: i32, up: bool) -> (u64, u64) {
    let input = Fixed::<M>::from_float(ax);
    let scale = Fixed::shifted(k as u64, Fixed::<M>::FRAC);
    let offset = Fixed::from_192(&LN2).mul(scale);
    let (diff, borrow) = input.sub(offset);
    let reduced = if borrow { offset.sub(input).0 } else { diff };
    // With ax = k ln(2) + r, combine e^r and 2^(-2k) e^-r,
    // then scale their sum or difference by 2^(k-1).
    let pos = exp_series(reduced, borrow);
    let neg = exp_series(reduced, !borrow).shr(2 * k as usize);
    let sum = if COSH { pos.add(neg) } else { pos.sub(neg).0 };
    // Each exponential has the same error bound as exp_interval. Aligning
    // the smaller term adds at most one unit of truncation.
    let error = Fixed::<M>::shifted(32768, 0);
    (
        sum.sub(error).0.rounded_bits(k - 1, up),
        sum.add(error).rounded_bits(k - 1, up),
    )
}

/// Round sinh/cosh in a directed mode. Use fixed point when the
/// double-double interval crosses a representable value. The caller
/// handles tiny inputs and range errors.
#[cold]
#[inline(never)]
pub(super) fn hyperbolic_directed<const COSH: bool>(x: f64, hi: f64, lo: f64) -> f64 {
    let error = hi.abs() * f64::from_bits(0x3c60_0000_0000_0000); // 2^-57
    let lower = hi + (lo - error);
    let upper = hi + (lo + error);
    if lower == upper {
        return lower;
    }
    let negative = !COSH && x.is_sign_negative();
    let up = rounding_mode()
        == if negative {
            Rounding::Down
        } else {
            Rounding::Up
        };
    let ax = x.abs();
    let k = (ax * core::f64::consts::LOG2_E) as i32;
    let (lo, hi) = hyperbolic_interval::<3, COSH>(ax, k, up);
    let bits = if lo == hi {
        lo
    } else {
        let (lo, hi) = hyperbolic_interval::<4, COSH>(ax, k, up);
        if up { lo } else { hi }
    };
    f64::from_bits(bits | (u64::from(negative) << 63))
}

/// Directed rounding for finite arguments with inexact results in the
/// range covered by the kernels. Exact powers and range errors are handled
/// by the caller, before the rounding-mode probe raises INEXACT.
#[cold]
#[inline(never)]
pub(super) fn exp_directed<const HW: bool>(x: f64, base: Base) -> f64 {
    let (hi, lo) = match base {
        Base::Two => (
            core::f64::consts::LN_2,
            f64::from_bits(0x3c7a_bc9e_3b39_803f),
        ),
        Base::Natural => (1.0, 0.0),
        Base::Ten => (
            core::f64::consts::LN_10,
            f64::from_bits(0xbcaf_48ad_494e_a3e9),
        ),
    };
    let arg = x * hi;
    if arg.abs() < 600.0 {
        let tail = mul_err::<HW>(x, hi, arg) + x * lo;
        let (hi, lo) = exp_dd::<HW>(arg);
        // exp(arg + tail) = exp(arg) * (1 + tail + O(tail^2)). Even when
        // |arg| is near 600, the quadratic term is smaller than 2^-85.
        let lo = mla::<HW>(hi, tail, lo);
        let error = hi * f64::from_bits(0x3c50_0000_0000_0000); // 2^-58
        let lower = hi + (lo - error);
        let upper = hi + (lo + error);
        if lower == upper {
            return lower;
        }
    }
    let k = match base {
        Base::Two => x,
        Base::Natural => x * core::f64::consts::LOG2_E,
        Base::Ten => x * core::f64::consts::LOG2_10,
    } as i32;
    let up = rounding_mode() == Rounding::Up;
    let (lo, hi) = exp_interval::<3>(x, k, up, base);
    let bits = if lo == hi {
        lo
    } else {
        let (lo, hi) = exp_interval::<4>(x, k, up, base);
        // If the tight interval still straddles a representable value, that
        // boundary is within the interval and is the faithful result.
        if up { lo } else { hi }
    };
    if bits < f64::MIN_POSITIVE.to_bits()
        || (!cfg!(any(target_arch = "x86", target_arch = "x86_64"))
            && up
            && bits == f64::MIN_POSITIVE.to_bits())
    {
        raise_underflow();
    }
    f64::from_bits(bits)
}

/// Directed pow for a finite inexact result or a range error. Exact powers
/// and exponents outside [2^-65, 2^63) in magnitude are handled by pow.
#[cold]
#[inline(never)]
pub(super) fn pow_directed<const HW: bool>(
    ix: u64,
    y: f64,
    arg_hi: f64,
    arg_lo: f64,
    negative: bool,
) -> f64 {
    // The generic product splits both factors. Its coarse high part can
    // leave a tail of order 2^-27 times x, too large to linearize exp.
    let x = arg_hi + arg_lo;
    let tail = (arg_hi - x) + arg_lo;
    if x > 711.0 {
        return super::overflow(negative);
    }
    if x < -747.0 {
        return super::underflow(negative);
    }
    if x.abs() < 600.0 {
        let (hi, lo) = exp_dd::<HW>(x);
        let lo = mla::<HW>(hi, tail, lo);
        // Cover the error in y ln(|base|) and the reduced exponential.
        let error = hi
            * (x.abs() * f64::from_bits(0x3c30_0000_0000_0000)
                + f64::from_bits(0x3c70_0000_0000_0000));
        let (hi, lo) = if negative { (-hi, -lo) } else { (hi, lo) };
        let lower = hi + (lo - error);
        let upper = hi + (lo + error);
        if lower == upper {
            return lower;
        }
    }
    let k = (x * core::f64::consts::LOG2_E) as i32;
    let up = rounding_mode()
        == if negative {
            Rounding::Down
        } else {
            Rounding::Up
        };
    let (lo, hi, _) = pow_interval::<3>(ix, y, k, up);
    let (bits, overflow) = if lo == hi {
        lo
    } else {
        let (lo, hi, middle) = pow_interval::<4>(ix, y, k, up);
        if lo.0 == hi.0 {
            // The value is resolved. Compare the middle of the interval
            // with the overflow threshold if only the flag is ambiguous.
            middle
        } else if up {
            lo
        } else {
            hi
        }
    };
    if overflow {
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

// Binary64 magnitude bits and whether rounding overflows.
type PowerRounding = (u64, bool);

fn pow_interval<const M: usize>(
    ix: u64,
    y: f64,
    k: i32,
    up: bool,
) -> (PowerRounding, PowerRounding, PowerRounding) {
    let log = super::log_precision::log_magnitude::<M>(ix);
    let abs_x = log.mul(Fixed::from_float(y));
    let ln2 = Fixed::from_192(&LN2);
    let offset = ln2.mul(Fixed::shifted(
        u64::from(k.unsigned_abs()),
        Fixed::<M>::FRAC,
    ));
    let (diff, borrow) = abs_x.sub(offset);
    let reduced = if borrow { offset.sub(abs_x).0 } else { diff };
    let negative = (ix as i64) < (1.0f64.to_bits() as i64);
    let sum = exp_series(reduced, negative ^ y.is_sign_negative() ^ borrow);
    // The error in ln is below 8192 fixed-point units. Multiplication by
    // |y| amplifies it. The argument reduction and Taylor evaluation allow
    // for the additional errors, with exp(|r|) < 2.01.
    let y_exponent = ((y.abs().to_bits() >> 52) as i32 - 1023).max(0);
    let error = Fixed::shifted(1, y_exponent + 17);
    let lo = sum.sub(error).0.rounded_bits(k, up);
    let hi = sum.add(error).rounded_bits(k, up);
    let mid = sum.rounded_bits(k, up);
    if k < 1023 {
        return ((lo, false), (hi, false), (mid, false));
    }

    // For a finite overflow result, compare the logarithmic argument to
    // 1024 ln(2). For an exact power such as 2^1024, the truncated ln(2)
    // cancels on both sides. Comparing exp's series to 2^1024 could miss
    // the flag because the series itself truncates.
    let threshold = ln2.mul(Fixed::shifted(1024, Fixed::<M>::FRAC));
    let overflows = |bits: u64, argument: Fixed<M>| {
        bits == f64::INFINITY.to_bits() || !argument.sub(threshold).1
    };
    (
        (lo, overflows(lo, abs_x.sub(error).0)),
        (hi, overflows(hi, abs_x.add(error))),
        (mid, overflows(mid, abs_x)),
    )
}
