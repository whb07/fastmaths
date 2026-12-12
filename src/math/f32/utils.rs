//! Shared `f32` exception-flag, rounding, and narrowing helpers.
//!
//! # Correct rounding by narrowing
//!
//! Most `f32` routines evaluate an approximation `r` of the exact result `t`
//! in `f64` and narrow it with one hardware conversion, which rounds in the
//! active mode and raises the IEEE flags (INEXACT, UNDERFLOW with the
//! target's tininess rule, OVERFLOW). The narrowed value equals the
//! correctly rounded `t` unless an `f32` rounding boundary (a representable
//! value, which matters for the directed modes, or a midpoint, which matters
//! for round-to-nearest) lies between `r` and `t`. [`near_boundary`] detects
//! every `r` within `band` binary64 ulps of such a boundary, so when the
//! error of `r` is below `band` ulps, an `r` outside the band narrows
//! correctly in every rounding mode. The rare `r` inside the band take a
//! cold path that looks the input up in an MPFR-generated table of hard
//! cases (see `hard_cases.rs`), which stores the round-to-odd binary64 value
//! of `t`; narrowing that value is correct in every mode and raises the same
//! flags as narrowing `t`.

use super::super::arch::rounding_mode;

/// The quiet NaN for a NaN `x` (`x + x`, raising INVALID if `x` is
/// signaling). Out of line: inlined into a caller, the addition could be
/// hoisted out of its branch and run on a finite `x`, raising OVERFLOW or
/// INEXACT in a function that must raise nothing.
#[cold]
#[inline(never)]
pub(super) fn quiet(x: f32) -> f32 {
    x + x
}

/// [`quiet`] for two operands at least one of which is a NaN (`x + y`).
#[cold]
#[inline(never)]
pub(super) fn quiet2(x: f32, y: f32) -> f32 {
    x + y
}

#[inline(always)]
pub(super) fn opaque(x: f32) -> f32 {
    // SAFETY: reading from a valid local prevents constant folding / speculation.
    unsafe { core::ptr::read_volatile(&x) }
}

#[inline(always)]
pub(super) fn keep(x: f32) -> f32 {
    // SAFETY: volatile write preserves observable FP exception side effects.
    let mut sink = 0.0f32;
    unsafe { core::ptr::write_volatile(&mut sink, x) };
    x
}

/// Quiet `NaN` with `INVALID` raised for finite or infinite `x`; a `NaN` `x`
/// comes back quieted (raising `INVALID` only if signaling).
#[allow(clippy::eq_op)]
#[cold]
#[inline(never)]
pub(super) fn domain_nan(x: f32) -> f32 {
    let x = opaque(x);
    keep((x - x) / (x - x))
}

/// Two-argument domain `NaN` (e.g. `fmod`, `remainder`): raises `INVALID` for
/// infinite `x` or zero `y`, and returns any `NaN` argument quieted.
#[allow(clippy::eq_op)]
#[cold]
#[inline(never)]
pub(super) fn domain_nan2(x: f32, y: f32) -> f32 {
    let (x, y) = (opaque(x), opaque(y));
    keep((x * y) / (x * y))
}

/// Divide a finite nonzero `f32` by zero, preserving sign and raising `DIVBYZERO`.
#[cold]
#[inline(never)]
pub(super) fn div_by_zero(x: f32) -> f32 {
    keep(x / opaque(0.0f32))
}

const OVERFLOW_SCALE: f32 = f32::from_bits(0x7d00_0000); // 2^123
const UNDERFLOW_SCALE: f32 = f32::from_bits(0x0280_0000); // 2^-122

#[inline(always)]
fn range_product(scale: f32, negative: bool) -> f32 {
    let x = opaque(scale);
    keep((if negative { -x } else { x }) * scale)
}

/// Overflowing `f32` result rounded in the active mode, raising `OVERFLOW | INEXACT`.
#[cold]
#[inline(never)]
pub(super) fn overflow(negative: bool) -> f32 {
    range_product(OVERFLOW_SCALE, negative)
}

/// Underflowing `f32` result rounded in the active mode, raising `UNDERFLOW | INEXACT`.
#[cold]
#[inline(never)]
pub(super) fn underflow(negative: bool) -> f32 {
    range_product(UNDERFLOW_SCALE, negative)
}

// Flag-only helpers: the binary64 ones raise the same flags.
pub(super) use crate::math::utils::{raise_inexact, raise_invalid, raise_underflow};

/// Round a result less than half an `f32` ULP from `x` in the direction of
/// `delta` (same tininess convention as the `f64` crate's `round_tiny`).
/// `delta` has magnitude `|x|` (or `1.0` when `|x| = 1`, `2.0`) and the sign
/// of the tiny term that separates the exact result from `x`.
#[cold]
#[inline(never)]
pub(super) fn round_tiny(x: f32, delta: f32) -> f32 {
    let ax = x.to_bits() & !(1u32 << 31);
    if ax == 0 {
        return x;
    }
    // A subnormal x stays tiny. An inward correction at the least normal
    // value is tiny before rounding (non-x86); on x86 (tininess after
    // rounding) it stays tiny only in a mode that rounds inward.
    if ax < f32::MIN_POSITIVE.to_bits()
        || (ax == f32::MIN_POSITIVE.to_bits()
            && x.is_sign_negative() != delta.is_sign_negative()
            && (!cfg!(any(target_arch = "x86", target_arch = "x86_64"))
                || rounding_mode().rounds_inward(x.is_sign_negative())))
    {
        raise_underflow();
    }
    const SCALE: f32 = f32::from_bits(0x5000_0000); // 2^33
    (opaque(x) * SCALE + delta) * (1.0f32 / SCALE)
}

/// Narrow an `f64` value with exact rounding in the active IEEE 754 mode,
/// raising `OVERFLOW`/`UNDERFLOW`/`INEXACT` via hardware `fcvt`/`cvtsd2ss`.
#[inline(always)]
pub(super) fn narrow(y: f64) -> f32 {
    let y = super::super::utils::opaque(y);
    keep(y as f32)
}

/// The binary64 value `r` (nonnegative, or of the sign of `x` already) with
/// the sign bit of `x` set in.
#[inline(always)]
pub(super) fn with_sign_of(r: f64, x: f32) -> f64 {
    // A sign-bit copy in the floating-point domain: going through the
    // integer registers would put two transfers on the result's path.
    r.copysign(f64::from(x))
}

/// Defines the function `$name` as `$imp::<HW>`, where `HW` says
/// whether hardware FMA may be used: known at compile time on AArch64 and in
/// x86 builds with the `fma` target feature, otherwise detected at run time
/// (through a `#[target_feature(enable = "fma")]` wrapper), as for the `f64`
/// routines (`dispatch_fma`).
macro_rules! fma_dispatch {
    ($(#[$meta:meta])* $vis:vis fn $name:ident($($arg:ident: $ty:ty),*) -> $ret:ty = $imp:ident;) => {
        $(#[$meta])*
        #[inline]
        $vis fn $name($($arg: $ty),*) -> $ret {
            #[cfg(any(
                target_arch = "x86_64",
                all(target_arch = "x86", target_feature = "sse2")
            ))]
            {
                #[target_feature(enable = "fma")]
                unsafe fn with_fma($($arg: $ty),*) -> $ret {
                    $imp::<true>($($arg),*)
                }
                if crate::math::fma_available() {
                    // SAFETY: fma_available() checked that the CPU supports FMA.
                    return unsafe { with_fma($($arg),*) };
                }
            }
            #[cfg(target_arch = "aarch64")]
            if crate::math::fma_available() {
                return $imp::<true>($($arg),*);
            }
            $imp::<false>($($arg),*)
        }
    };
}
pub(super) use fma_dispatch;

/// Default band, in binary64 ulps, for results of the crate's `f64` routines
/// (error below one ulp in every rounding mode).
pub(super) const F64_BAND: u64 = 2;

/// Cheap necessary condition for [`near_boundary`]: the low 28 bits of `r`
/// are within `band` of zero. For |r| >= 2^-126 the `f32` rounding
/// boundaries are 2^28 binary64 ulps apart; below, the boundaries (multiples
/// of 2^-150) are a subset of those positions, so this test alone rules out
/// almost every `r`.
#[inline(always)]
pub(super) fn maybe_near_boundary(r: f64, band: u64) -> bool {
    (r.to_bits().wrapping_add(band) & 0x0fff_ffff) <= 2 * band
}

/// Whether `r` lies within `band` binary64 ulps of an `f32` rounding boundary
/// (a representable `f32` or a midpoint between two). Integer-only, so it
/// raises no flags. Values that overflow `f32` may report either answer.
#[inline(always)]
pub(super) fn near_boundary(r: f64, band: u64) -> bool {
    if !maybe_near_boundary(r, band) {
        return false;
    }
    let a = r.to_bits() & !(1u64 << 63);
    a >= 0x3810_0000_0000_0000 || near_boundary_tiny(a, band)
}

/// [`near_boundary`] for results below the least normal `f32`, where the
/// boundaries are the multiples of 2^-150.
#[cold]
#[inline(never)]
fn near_boundary_tiny(a: u64, band: u64) -> bool {
    let biased = (a >> 52) as i32;
    if biased == 0 {
        return false; // zero (exact) or an f64 subnormal, far below 2^-150
    }
    // Binary64 ulps between multiples of 2^-150: 2^(-150 - (e - 52)).
    let shift = -98 - (biased - 1023);
    if shift > 53 {
        return false; // |r| < 2^-151: far from 0 and from 2^-150
    }
    let m = (a & ((1u64 << 52) - 1)) | (1u64 << 52);
    let low = m & ((1u64 << shift) - 1);
    low <= band || (1u64 << shift) - low <= band
}

/// Symmetry of a function, used to store only nonnegative hard cases.
#[derive(Clone, Copy)]
pub(super) enum Symmetry {
    /// No symmetry: keys are full `f32` bit patterns.
    None,
    /// `f(-x) = -f(x)`: keys are `|x|`, the value takes the sign of `x`.
    Odd,
    /// `f(-x) = f(x)`: keys are `|x|`.
    Even,
}

/// Inputs whose exact result is within a few binary64 ulps of an `f32`
/// rounding boundary, with the round-to-odd binary64 value of the result.
pub(super) struct HardCases {
    pub(super) symmetry: Symmetry,
    /// Sorted input bit patterns.
    pub(super) keys: &'static [u32],
    /// Round-to-odd binary64 bits of the exact result, parallel to `keys`.
    pub(super) values: &'static [u64],
}

/// Narrow `r ≈ f(x)` (error below [`F64_BAND`] binary64 ulps), correctly
/// rounded in every mode.
#[inline(always)]
pub(super) fn narrow_cr(r: f64, x: f32, table: &'static HardCases) -> f32 {
    if maybe_near_boundary(r, F64_BAND) {
        return narrow_hard(r, x, table);
    }
    r as f32
}

/// Possible band hit: narrow the tabulated round-to-odd value when `x` is a
/// hard case, otherwise `r` (whose error is then smaller than its distance
/// from every boundary). A tail call, so callers need no stack frame for it.
#[cold]
#[inline(never)]
pub(super) fn narrow_hard(r: f64, x: f32, table: &'static HardCases) -> f32 {
    if !near_boundary(r, F64_BAND) {
        return r as f32;
    }
    match lookup(x, table) {
        Some(t) => narrow(t),
        None => narrow(r),
    }
}

/// The tabulated round-to-odd value of `f(x)`, if `x` is a hard case.
#[inline]
pub(super) fn lookup(x: f32, table: &'static HardCases) -> Option<f64> {
    let bits = x.to_bits();
    let key = match table.symmetry {
        Symmetry::None => bits,
        Symmetry::Odd | Symmetry::Even => bits & 0x7fff_ffff,
    };
    let i = table.keys.binary_search(&key).ok()?;
    let v = table.values[i];
    let negate = matches!(table.symmetry, Symmetry::Odd) && (bits >> 31) != 0;
    Some(f64::from_bits(v ^ (u64::from(negate) << 63)))
}

/// `r` moved one binary64 ulp toward zero: for an `r` that is exact and
/// whose true correction is a tiny inward term, the result lies strictly
/// between the two, so narrowing it rounds like the exact value.
#[inline(always)]
pub(super) fn f64_toward_zero(r: f64) -> f64 {
    f64::from_bits(r.to_bits() - 1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn near_boundary_detects_representable_values_and_midpoints() {
        let one = 1.0f64.to_bits();
        let mid = 1.0f64 + f64::from_bits(0x3e70_0000_0000_0000); // 1 + 2^-24
        for d in 0..=2u64 {
            assert!(near_boundary(f64::from_bits(one + d), 2));
            assert!(near_boundary(f64::from_bits(one - d), 2));
            assert!(near_boundary(f64::from_bits(mid.to_bits() + d), 2));
            assert!(near_boundary(f64::from_bits(mid.to_bits() - d), 2));
        }
        assert!(!near_boundary(f64::from_bits(one + 3), 2));
        assert!(!near_boundary(f64::from_bits(mid.to_bits() - 3), 2));
        // Subnormal f32 range: 3 * 2^-150 is a midpoint, 2^-149 representable.
        let sub_mid = 3.0 * f64::from_bits(0x3690_0000_0000_0000); // 3 * 2^-150
        assert!(near_boundary(sub_mid, 2));
        assert!(near_boundary(f64::from_bits(sub_mid.to_bits() + 2), 2));
        assert!(!near_boundary(f64::from_bits(sub_mid.to_bits() + 3), 2));
        let half_min = f64::from_bits(0x3690_0000_0000_0000); // 2^-150
        assert!(near_boundary(f64::from_bits(half_min.to_bits() - 1), 2));
        assert!(!near_boundary(half_min * 0.75, 2));
        assert!(!near_boundary(0.0, 2));
    }
}
