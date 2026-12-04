//! IEEE-754 rounding utilities (rint/nearbyint/round/trunc/ceil/floor and integer variants).
//!
//! Uses the classic 2^52 "add-sub" trick and bit masks for fast rounding
//! with correct ties-to-even behavior. Integer forms clamp and handle NaN/Inf
//! per glibc semantics.

use super::arch::{Rounding, rounding_mode};
#[cfg(not(all(
    any(target_arch = "x86_64", target_arch = "x86"),
    target_feature = "sse4.1"
)))]
use super::floor_f64;
use super::{copysign, f64_from_bits, f64_to_bits};

const TOINT: f64 = 4503599627370496.0; // 2^52
const TWO63: f64 = 9_223_372_036_854_775_808.0;

#[inline(always)]
fn trunc_bits(x: f64) -> f64 {
    let ux = f64_to_bits(x);
    let e = ((ux >> 52) & 0x7ff) as i32 - 1023;
    if e < 0 {
        return copysign(0.0, x);
    }
    if e >= 52 {
        return x;
    }
    let mask = (1u64 << (52 - e)) - 1;
    if (ux & mask) == 0 {
        return x;
    }
    f64_from_bits(ux & !mask)
}

// trunc/floor/ceil: one SSE4.1 `roundsd` (fixed rounding direction, no
// INEXACT), as glibc does when SSE4.1 is available; bit-level otherwise.

/// x rounded toward zero to an integer.
#[inline(always)]
pub fn trunc(x: f64) -> f64 {
    #[cfg(all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    ))]
    {
        roundsd::<{ ROUND_TO_ZERO | ROUND_NO_EXC }>(x)
    }
    #[cfg(not(all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    )))]
    {
        if !x.is_finite() {
            return x + x; // inf, or NaN quieted
        }
        trunc_bits(x)
    }
}

/// Largest integer not greater than x.
#[inline(always)]
pub fn floor(x: f64) -> f64 {
    #[cfg(all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    ))]
    {
        roundsd::<{ ROUND_DOWN | ROUND_NO_EXC }>(x)
    }
    #[cfg(not(all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    )))]
    {
        floor_f64(x)
    }
}

/// Smallest integer not less than x.
#[inline(always)]
pub fn ceil(x: f64) -> f64 {
    #[cfg(all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    ))]
    {
        roundsd::<{ ROUND_UP | ROUND_NO_EXC }>(x)
    }
    #[cfg(not(all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    )))]
    {
        if !x.is_finite() {
            return x + x; // inf, or NaN quieted
        }
        let t = trunc_bits(x);
        if x > t { t + 1.0 } else { t }
    }
}

/// x rounded to the nearest integer, halfway cases away from zero.
#[inline(always)]
pub fn round(x: f64) -> f64 {
    let ax = x.abs();
    if ax < TOINT {
        let t = trunc_bits(x);
        let frac = x - t;
        let afrac = frac.abs();
        let mut y = if afrac < 0.5 { t } else { t + copysign(1.0, x) };
        if y == 0.0 {
            y = copysign(0.0, x);
        }
        return y;
    }
    // Already an integer or inf, returned as is; a NaN, quieted. (Not
    // x + 0.0: LLVM folds that to x, not counting the quieting.)
    if x.is_nan() { x + x } else { x }
}

/// x rounded to an integer in the current rounding mode.
#[inline(always)]
pub fn rint(x: f64) -> f64 {
    let ax = x.abs();
    if ax < TOINT {
        let t = x + copysign(TOINT, x);
        let t = t - copysign(TOINT, x);
        if t == 0.0 {
            return copysign(0.0, x);
        }
        return t;
    }
    // Already an integer or inf, returned as is; a NaN, quieted. (Not
    // x + 0.0: LLVM folds that to x, not counting the quieting.)
    if x.is_nan() { x + x } else { x }
}

/// Round to an integer in the current rounding mode without raising INEXACT
/// (C requires this of nearbyint, unlike rint). Uses SSE4.1 `roundsd` when
/// available; the fallback works on the bits, with the rounding mode read
/// from the control register.
#[inline(always)]
pub fn nearbyint(x: f64) -> f64 {
    #[cfg(all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    ))]
    {
        // roundsd in the current rounding mode with the precision exception
        // suppressed is exactly nearbyint (and also honors the rounding mode).
        roundsd::<{ ROUND_CUR_DIRECTION | ROUND_NO_EXC }>(x)
    }
    #[cfg(all(
        any(target_arch = "x86_64", target_arch = "x86"),
        not(target_feature = "sse4.1")
    ))]
    {
        // Every CPU with FMA, and most since 2008, has SSE4.1: reading the
        // rounding mode for the bit-level fallback is far slower.
        if super::arch::sse41_detected() {
            // SAFETY: SSE4.1 is available.
            return unsafe { nearbyint_sse41(x) };
        }
        nearbyint_bits(x)
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "x86")))]
    {
        nearbyint_bits(x)
    }
}

/// `roundsd` in the current rounding mode without INEXACT, for builds that
/// detect SSE4.1 at run time.
#[cfg(all(
    any(target_arch = "x86_64", target_arch = "x86"),
    not(target_feature = "sse4.1")
))]
#[target_feature(enable = "sse4.1")]
unsafe fn nearbyint_sse41(x: f64) -> f64 {
    #[cfg(target_arch = "x86")]
    use core::arch::x86::{_mm_cvtsd_f64, _mm_round_sd, _mm_set_sd};
    #[cfg(target_arch = "x86_64")]
    use core::arch::x86_64::{_mm_cvtsd_f64, _mm_round_sd, _mm_set_sd};
    // 4: the current rounding direction (MXCSR); 8: no precision exception.
    let v = _mm_set_sd(x);
    _mm_cvtsd_f64(_mm_round_sd::<12>(v, v))
}

#[cfg(all(
    any(target_arch = "x86_64", target_arch = "x86"),
    target_feature = "sse4.1"
))]
const ROUND_TO_ZERO: i32 = 3;
#[cfg(all(
    any(target_arch = "x86_64", target_arch = "x86"),
    target_feature = "sse4.1"
))]
const ROUND_DOWN: i32 = 1;
#[cfg(all(
    any(target_arch = "x86_64", target_arch = "x86"),
    target_feature = "sse4.1"
))]
const ROUND_UP: i32 = 2;
#[cfg(all(
    any(target_arch = "x86_64", target_arch = "x86"),
    target_feature = "sse4.1"
))]
const ROUND_CUR_DIRECTION: i32 = 4;
#[cfg(all(
    any(target_arch = "x86_64", target_arch = "x86"),
    target_feature = "sse4.1"
))]
const ROUND_NO_EXC: i32 = 8;

/// SSE4.1 `roundsd` with an immediate rounding control.
#[cfg(all(
    any(target_arch = "x86_64", target_arch = "x86"),
    target_feature = "sse4.1"
))]
#[inline(always)]
pub(super) fn roundsd<const MODE: i32>(x: f64) -> f64 {
    #[cfg(target_arch = "x86")]
    use core::arch::x86::{_mm_cvtsd_f64, _mm_round_sd, _mm_set_sd};
    #[cfg(target_arch = "x86_64")]
    use core::arch::x86_64::{_mm_cvtsd_f64, _mm_round_sd, _mm_set_sd};
    // SAFETY: SSE2 and SSE4.1 are enabled at compile time (see the cfg).
    #[allow(unused_unsafe)]
    unsafe {
        let v = _mm_set_sd(x);
        _mm_cvtsd_f64(_mm_round_sd::<MODE>(v, v))
    }
}

/// nearbyint in integer arithmetic on the bits, for targets without SSE4.1.
#[cfg_attr(
    all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    ),
    allow(dead_code)
)]
#[inline(always)]
pub(crate) fn nearbyint_bits(x: f64) -> f64 {
    let ux = f64_to_bits(x);
    let e = ((ux >> 52) & 0x7ff) as i32 - 1023;
    if e >= 52 || ux << 1 == 0 {
        // Already an integer (or +-0), or inf/NaN: x + x quiets a NaN.
        return if e == 1024 { x + x } else { x };
    }
    // x = (q + rem / 2^f) with the integer part q and the fraction rem,
    // compared with half = 2^(f - 1). For 0 < |x| < 1/2 only rem < half
    // matters: q = 0, rem = 1, half = 2.
    let (q, rem, half) = if e < -1 {
        (0, 1, 2)
    } else {
        // 1/2 <= |x| < 2^52: f = 52 - e fraction bits (1..=53).
        let f = (52 - e) as u32;
        let m = (ux & 0x000f_ffff_ffff_ffff) | (1u64 << 52);
        (m >> f, m & ((1u64 << f) - 1), 1u64 << (f - 1))
    };
    let neg = ux >> 63 != 0;
    let up = match rounding_mode() {
        Rounding::Nearest => rem > half || (rem == half && (q & 1) != 0),
        Rounding::TowardZero => false,
        Rounding::Up => rem != 0 && !neg,
        Rounding::Down => rem != 0 && neg,
    };
    // q + 1 <= 2^52, so the conversion is exact; the sign is kept for 0.
    copysign((q + up as u64) as f64, x)
}

#[inline(always)]
fn clamp_i64(x: f64) -> i64 {
    #[cfg(any(target_arch = "aarch64", target_arch = "arm"))]
    {
        if x.is_nan() {
            return 0;
        }
        if x.is_infinite() {
            return if x.is_sign_negative() {
                i64::MIN
            } else {
                i64::MAX
            };
        }
        if x >= TWO63 {
            return i64::MAX;
        }
        if x < -TWO63 {
            return i64::MIN;
        }
        x as i64
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "arm")))]
    {
        if !x.is_finite() {
            return i64::MIN;
        }
        // i64::MAX as f64 is 2^63, itself out of range.
        if x >= TWO63 || x < -TWO63 {
            i64::MIN
        } else {
            x as i64
        }
    }
}

/// x rounded to an integer in the current rounding mode, as i64 (C `long` on LP64).
#[inline(always)]
pub fn lrint(x: f64) -> i64 {
    clamp_i64(rint(x))
}

/// x rounded to an integer in the current rounding mode, as i64.
#[inline(always)]
pub fn llrint(x: f64) -> i64 {
    clamp_i64(rint(x))
}

/// Round half away from zero to an integer.
///
/// Rounds with the exact [`round`] first and only then converts, so an
/// integral value is converted (no INEXACT), and inputs just below a half,
/// such as 0.49999999999999994, are not rounded up by an `x + 0.5` step.
#[inline(always)]
pub fn lround(x: f64) -> i64 {
    #[cfg(all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    ))]
    {
        // 2^63 as f64; the representable range of i64 is [-2^63, 2^63).
        const TWO_POW_63: f64 = 9_223_372_036_854_775_808.0;
        // Truncate (no INEXACT), convert the integral value exactly, then
        // step away from zero in integer arithmetic if the exact remainder is
        // at least one half. The step only happens for |x| < 2^52, so it
        // cannot overflow; NaN and out-of-range values give the x86 "integer
        // indefinite" i64::MIN, as glibc does.
        let t = roundsd::<{ ROUND_TO_ZERO | ROUND_NO_EXC }>(x);
        // Also catches NaN, which no range contains.
        if !(-TWO_POW_63..TWO_POW_63).contains(&t) {
            return i64::MIN;
        }
        let d = x - t; // exact
        (t as i64) + (d >= 0.5) as i64 - (d <= -0.5) as i64
    }
    #[cfg(not(all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    )))]
    lround_via_round(x)
}

#[cfg_attr(
    all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    ),
    allow(dead_code)
)]
#[inline(always)]
fn lround_via_round(x: f64) -> i64 {
    const TWO_POW_63: f64 = 9_223_372_036_854_775_808.0;
    if x.is_nan() {
        #[cfg(any(target_arch = "aarch64", target_arch = "arm"))]
        return 0;
        #[cfg(not(any(target_arch = "aarch64", target_arch = "arm")))]
        return i64::MIN;
    }
    let r = round(x);
    if r >= TWO_POW_63 || r < -TWO_POW_63 {
        // Out of range (including +-inf): glibc returns the saturated value
        // on Arm and the x86 "integer indefinite" value i64::MIN otherwise.
        #[cfg(any(target_arch = "aarch64", target_arch = "arm"))]
        return if r.is_sign_negative() {
            i64::MIN
        } else {
            i64::MAX
        };
        #[cfg(not(any(target_arch = "aarch64", target_arch = "arm")))]
        return i64::MIN;
    }
    r as i64
}

/// x rounded to the nearest integer (halfway away from zero), as i64.
#[inline(always)]
pub fn llround(x: f64) -> i64 {
    lround(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nearbyint_rounds_half_to_even() {
        let cases = [
            (0.5, 0.0),
            (1.5, 2.0),
            (2.5, 2.0),
            (-2.5, -2.0),
            (-0.5, -0.0),
            (0.49999999999999994, 0.0),
            (0.5000000000000001, 1.0),
            (4503599627370495.5, 4503599627370496.0),
            (4503599627370494.5, 4503599627370494.0),
            (-1e300, -1e300),
            (5e-324, 0.0),
            (-5e-324, -0.0),
            (f64::INFINITY, f64::INFINITY),
        ];
        for (x, expected) in cases {
            assert_eq!(
                nearbyint(x).to_bits(),
                f64::to_bits(expected),
                "nearbyint({x:e})"
            );
            assert_eq!(
                nearbyint(x).to_bits(),
                rint(x).to_bits(),
                "nearbyint({x:e}) vs rint"
            );
        }
        assert!(nearbyint(f64::NAN).is_nan());
    }

    #[test]
    fn lround_does_not_round_up_just_below_half() {
        for x in [
            0.49999999999999994,
            -0.49999999999999994,
            2.5,
            -2.5,
            1e18,
            -7.5,
        ] {
            assert_eq!(
                lround(x),
                lround_via_round(x),
                "lround({x:e}) implementations"
            );
        }
        assert_eq!(lround(0.49999999999999994), 0);
        assert_eq!(lround(-0.49999999999999994), 0);
        assert_eq!(lround(0.5), 1);
        assert_eq!(lround(-0.5), -1);
        assert_eq!(lround(2.5), 3);
        assert_eq!(lround(-2.5), -3);
        assert_eq!(lround(4503599627370495.5), 4503599627370496);
        assert_eq!(lround(-9.223372036854775808e18), i64::MIN);
        #[cfg(not(any(target_arch = "aarch64", target_arch = "arm")))]
        {
            assert_eq!(lround(9.223372036854775808e18), i64::MIN);
            assert_eq!(lround(f64::INFINITY), i64::MIN);
            assert_eq!(lround(f64::NAN), i64::MIN);
        }
    }
}
