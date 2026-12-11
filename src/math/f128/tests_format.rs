//! Encoding-specific helpers and tests for the `F128` test suite; the shared
//! tests are in `ext/tests_exact.rs`.

use super::*;
use crate::math::ext::test_support::{FE_INVALID, FE_TONEAREST, with_flags};

/// The format under test in the shared tests.
pub(super) type FX = F128;
/// Its precision in bits.
pub(super) const PREC: u32 = 113;

#[cfg(feature = "mpfr")]
const FRAC: u128 = (1u128 << 112) - 1;

/// The NaN an invalid operation returns.
pub(super) fn default_nan() -> F128 {
    F128::NAN
}

/// A signaling NaN.
pub(super) fn signaling_nan() -> F128 {
    F128::from_bits((0x7fff_u128 << 112) | 9)
}

/// Value with unbiased exponent `exp` (gradual underflow below `-16382`) and
/// fraction bits from `pattern`.
#[cfg(feature = "mpfr")]
pub(super) fn make(neg: bool, exp: i32, pattern: u128) -> F128 {
    let sign = if neg { 1u128 << 127 } else { 0 };
    let exp = exp.min(16383);
    if exp >= -16382 {
        return F128::from_bits(sign | (((exp + 16383) as u128) << 112) | (pattern & FRAC));
    }
    let sh = (-16382 - exp) as u32;
    let sig = ((1u128 << 112) | (pattern & FRAC)) >> sh.min(112);
    F128::from_bits(sign | sig.max(1))
}

#[cfg(feature = "mpfr")]
pub(super) fn encode(neg: bool, r: Result<(u128, i32), ()>) -> F128 {
    let sign = if neg { 1u128 << 127 } else { 0 };
    match r {
        Err(()) => F128::from_bits(sign | (0x7fff_u128 << 112)),
        Ok((sig, _)) if sig < (1u128 << 112) => F128::from_bits(sign | sig),
        Ok((sig, q)) => F128::from_bits(sign | (((q + 112 + 16383) as u128) << 112) | (sig & FRAC)),
    }
}

/// Operand triples for `+ - * /`, `sqrt` and `fma` that used to be double
/// rounded at 192 bits, and square-root arguments next to a rounding boundary.
#[cfg(feature = "mpfr")]
pub(super) fn boundary_cases() -> std::vec::Vec<(F128, F128, F128)> {
    let one = F128::ONE;
    let mut cases = std::vec::Vec::new();
    // Double rounding at 192 bits used to break these (add, sub, fma(a, b, 0)).
    let mut sig: u128 = (1u128 << 100) | (((1u128 << 79) - 1) << 20);
    let b = F128::from_bits(((16383 - 100) as u128) << 112 | (sig & FRAC));
    cases.push((one, b, b));
    sig = (1u128 << 80) | ((1u128 << 79) - 1);
    let b2 = F128::from_bits(((16383 - 81) as u128) << 112 | (sig & FRAC));
    cases.push((one, -b2, b2));
    let a = F128::from_bits((16383u128 << 112) | 1);
    let bsig = (1u128 << 112) + (1u128 << 111) - (1u128 << 32);
    let b3 = F128::from_bits((16383u128 << 112) | (bsig & FRAC));
    cases.push((a, b3, F128::ZERO));
    cases.push((a, b3, scalbn(one, -230)));
    // Square roots next to a rounding boundary.
    for bits in [
        0x3ffe_ffff_ffff_ffff_ffff_ffff_ffff_ffffu128,
        0x3fff_0000_0000_0000_0000_0000_0000_0001,
        0x4001_0000_0000_0000_0000_0000_0000_0076,
        0x3fff_ffff_ffff_ffff_ffff_ffff_ffff_ffff,
        0x7ffe_ffff_ffff_ffff_ffff_ffff_ffff_ffff,
        0x0000_0000_0000_0000_0000_0000_0000_0001,
        0x0000_ffff_ffff_ffff_ffff_ffff_ffff_ffff,
    ] {
        let x = F128::from_bits(bits);
        cases.push((x, x, x));
    }
    cases
}

/// AArch64 / soft-fp NaN propagation: a signaling NaN wins (quieted, INVALID),
/// otherwise the first NaN operand.
#[test]
fn f128_nan_propagation() {
    let q = F128::from_bits(F128::NAN.to_bits() | 7);
    let s = F128::from_bits((0x7fff_u128 << 112) | 9);
    let (r, f) = with_flags(FE_TONEAREST, || q + s);
    assert_eq!(r.to_bits(), s.to_bits() | (1u128 << 111));
    assert_eq!(f, FE_INVALID);
    let (r, f) = with_flags(FE_TONEAREST, || {
        q * F128::from_bits(F128::NAN.to_bits() | 3)
    });
    assert_eq!(r.to_bits(), q.to_bits());
    assert_eq!(f, 0);
}

/// glibc's AArch64 `lrintl`/`lroundl` saturate by sign for values out of
/// range, infinities and NaNs (by the NaN's sign bit), raising `INVALID`.
#[test]
fn f128_lrint_lround_out_of_range_saturate() {
    let big = scalbn(F128::ONE, 100);
    let cases = [
        (big, i64::MAX),
        (-big, i64::MIN),
        (F128::INFINITY, i64::MAX),
        (F128::NEG_INFINITY, i64::MIN),
        (F128::NAN, i64::MAX),
        (-F128::NAN, i64::MIN),
    ];
    for (x, want) in cases {
        for f in [lrint, llrint, lround, llround] {
            let (got, flags) = with_flags(FE_TONEAREST, || f(x));
            assert_eq!(got, want, "{x:?}");
            assert_eq!(flags, FE_INVALID, "{x:?}");
        }
    }
}
