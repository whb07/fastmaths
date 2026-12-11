//! Encoding-specific helpers and tests for the `F80` test suite; the shared
//! tests are in `ext/tests_exact.rs`.

use super::*;
use crate::math::ext::test_support::{FE_INVALID, FE_TONEAREST, with_flags};

/// The format under test in the shared tests.
pub(super) type FX = F80;
/// Its precision in bits.
pub(super) const PREC: u32 = 64;

/// The NaN an invalid operation returns (the x87 default NaN is negative).
pub(super) fn default_nan() -> F80 {
    F80::from_bits(0xc000_0000_0000_0000, 0xffff)
}

/// A signaling NaN.
pub(super) fn signaling_nan() -> F80 {
    F80::from_bits(0x8000_0000_0000_0005, 0x7fff)
}

/// Value with unbiased exponent `exp` (gradual underflow below `-16382`) and
/// fraction bits from `pattern`.
#[cfg(feature = "mpfr")]
pub(super) fn make(neg: bool, exp: i32, pattern: u128) -> F80 {
    let sign = if neg { 0x8000u16 } else { 0 };
    let exp = exp.min(16383);
    let m = (1u64 << 63) | (pattern as u64 & 0x7fff_ffff_ffff_ffff);
    if exp >= -16382 {
        return F80::from_bits(m, sign | (exp + 16383) as u16);
    }
    let sh = (-16382 - exp) as u32;
    F80::from_bits((m >> sh.min(63)).max(1), sign)
}

#[cfg(feature = "mpfr")]
pub(super) fn encode(neg: bool, r: Result<(u128, i32), ()>) -> F80 {
    let sign = if neg { 0x8000u16 } else { 0 };
    match r {
        Err(()) => F80::from_bits(1u64 << 63, sign | 0x7fff),
        Ok((sig, _)) if sig < (1u128 << 63) => F80::from_bits(sig as u64, sign),
        Ok((sig, q)) => F80::from_bits(sig as u64, sign | (q + 63 + 16383) as u16),
    }
}

/// Operand triples for `+ - * /`, `sqrt` and `fma` that used to be double
/// rounded at 192 bits, and square-root arguments next to a rounding boundary.
#[cfg(feature = "mpfr")]
pub(super) fn boundary_cases() -> std::vec::Vec<(F80, F80, F80)> {
    let one = F80::ONE;
    let mut cases = std::vec::Vec::new();
    // fma(1 + 2^-63, 1.5, -2^-192) used to be double rounded at 192 bits.
    let a = F80::from_bits((1u64 << 63) | 1, 16383);
    cases.push((a, F80::from_f64(1.5), -scalbn(one, -192)));
    cases.push((a, F80::from_f64(1.5), F80::ZERO));
    for (m, e) in [
        (u64::MAX, 0x3ffe_u16),
        ((1u64 << 63) | 1, 0x3fff),
        (u64::MAX, 0x3fff),
        (u64::MAX, 0x7ffe),
        (1, 0),
        ((1u64 << 63) - 1, 0),
    ] {
        let x = F80::from_bits(m, e);
        cases.push((x, x, x));
    }
    cases
}

/// x87 NaN propagation: unsupported encodings give the negative default NaN; with
/// two quiet NaNs the larger significand wins; signaling NaNs are quieted with INVALID.
#[test]
fn f80_x87_nan_propagation() {
    let qa = F80::from_bits(0xc000_0000_0000_0001, 0x7fff);
    let qb = F80::from_bits(0xc000_0000_0000_0100, 0xffff);
    let (r, f) = with_flags(FE_TONEAREST, || qa + qb);
    assert_eq!(r.to_bits(), qb.to_bits());
    assert_eq!(f, 0);
    let s = F80::from_bits(0x8000_0000_0000_0005, 0x7fff);
    let (r, f) = with_flags(FE_TONEAREST, || s * F80::ONE);
    assert_eq!(r.to_bits(), (0xc000_0000_0000_0005, 0x7fff));
    assert_eq!(f, FE_INVALID);
    let unnormal = F80::from_bits(0x4000_0000_0000_0000, 0x3fff);
    let (r, f) = with_flags(FE_TONEAREST, || unnormal - F80::ONE);
    assert_eq!(r.to_bits(), (0xc000_0000_0000_0000, 0xffff));
    assert_eq!(f, FE_INVALID);
}

/// x87 conversions give the "integer indefinite" for every value out of range.
#[test]
fn f80_lrint_lround_out_of_range() {
    let big = scalbn(F80::ONE, 100);
    for x in [big, -big, F80::INFINITY, F80::NEG_INFINITY, F80::NAN] {
        for f in [lrint, llrint, lround, llround] {
            let (got, flags) = with_flags(FE_TONEAREST, || f(x));
            assert_eq!(got, i64::MIN, "{x:?}");
            assert_eq!(flags, FE_INVALID, "{x:?}");
        }
    }
}
