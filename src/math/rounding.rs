//! IEEE-754 rounding utilities (rint/nearbyint/round/trunc/ceil/floor and integer variants).
//!
//! Uses the classic 2^52 "add-sub" trick and bit masks for fast rounding
//! with correct ties-to-even behavior. Integer forms clamp and handle NaN/Inf
//! per glibc semantics.

use super::arch::{Rounding, rounding_mode};
use super::copysign;
use super::utils::quiet_nan;

#[cfg(not(target_arch = "aarch64"))]
const TOINT: f64 = 4503599627370496.0; // 2^52
#[cfg(any(
    all(test, target_arch = "aarch64"),
    not(any(target_arch = "x86_64", target_arch = "aarch64"))
))]
const TWO63: f64 = 9_223_372_036_854_775_808.0;

#[cfg(not(target_arch = "aarch64"))]
#[inline(always)]
fn trunc_bits(x: f64) -> f64 {
    let ux = x.to_bits();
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
    f64::from_bits(ux & !mask)
}

#[cfg(any(
    test,
    not(any(
        all(
            any(target_arch = "x86_64", target_arch = "x86"),
            target_feature = "sse4.1"
        ),
        target_arch = "aarch64"
    ))
))]
#[inline(always)]
fn floor_f64(x: f64) -> f64 {
    let u = x.to_bits();
    let sx = u >> 63;
    let e = ((u >> 52) & 0x7ff) as i32;
    if e == 0x7ff {
        return if x.is_nan() { quiet_nan(x) } else { x };
    }
    let j0 = e - 1023;
    if j0 < 0 {
        // |x| < 1: +-0 are returned unchanged (floor(-0) = -0).
        if (u << 1) == 0 {
            return x;
        }
        return if sx == 1 { -1.0 } else { 0.0 };
    }
    if j0 >= 52 {
        return x;
    }
    let mask = (1u64 << (52 - j0)) - 1;
    if (u & mask) == 0 {
        return x;
    }
    let mut ui = u & !mask;
    if sx == 1 {
        // negative: floor moves away from zero
        ui = ui.wrapping_add(1u64 << (52 - j0));
    }
    f64::from_bits(ui)
}

// trunc/floor/ceil/round/rint/nearbyint: single hardware instructions on
// SSE4.1 (roundsd) and AArch64 (frintz/m/p/a/x/i); bit-level otherwise.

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
    #[cfg(target_arch = "aarch64")]
    {
        let mut r = x;
        // SAFETY: FRINTZ only reads/writes the FP register and FPSR (for sNaN).
        unsafe {
            core::arch::asm!("frintz {0:d}, {0:d}", inout(vreg) r, options(nomem, nostack));
        }
        r
    }
    #[cfg(not(any(
        all(
            any(target_arch = "x86_64", target_arch = "x86"),
            target_feature = "sse4.1"
        ),
        target_arch = "aarch64"
    )))]
    {
        if !x.is_finite() {
            return if x.is_nan() { quiet_nan(x) } else { x };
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
    #[cfg(target_arch = "aarch64")]
    {
        let mut r = x;
        // SAFETY: FRINTM only reads/writes the FP register and FPSR (for sNaN).
        unsafe {
            core::arch::asm!("frintm {0:d}, {0:d}", inout(vreg) r, options(nomem, nostack));
        }
        r
    }
    #[cfg(not(any(
        all(
            any(target_arch = "x86_64", target_arch = "x86"),
            target_feature = "sse4.1"
        ),
        target_arch = "aarch64"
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
    #[cfg(target_arch = "aarch64")]
    {
        let mut r = x;
        // SAFETY: FRINTP only reads/writes the FP register and FPSR (for sNaN).
        unsafe {
            core::arch::asm!("frintp {0:d}, {0:d}", inout(vreg) r, options(nomem, nostack));
        }
        r
    }
    #[cfg(not(any(
        all(
            any(target_arch = "x86_64", target_arch = "x86"),
            target_feature = "sse4.1"
        ),
        target_arch = "aarch64"
    )))]
    {
        if !x.is_finite() {
            return if x.is_nan() { quiet_nan(x) } else { x };
        }
        let t = trunc_bits(x);
        if x > t { t + 1.0 } else { t }
    }
}

/// x rounded to the nearest integer, halfway cases away from zero.
#[inline(always)]
pub fn round(x: f64) -> f64 {
    #[cfg(target_arch = "aarch64")]
    {
        let mut r = x;
        // SAFETY: FRINTA rounds to nearest, ties away from zero, no INEXACT.
        unsafe {
            core::arch::asm!("frinta {0:d}, {0:d}", inout(vreg) r, options(nomem, nostack));
        }
        r
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
        let ax = x.abs();
        if ax < TOINT {
            let t = trunc_bits(x);
            let frac = x - t;
            let afrac = frac.abs();
            return if afrac < 0.5 { t } else { t + copysign(1.0, x) };
        }
        // Already an integer or inf, returned as is; a NaN, quieted. (Not
        // x + 0.0: LLVM folds that to x, not counting the quieting.)
        if x.is_nan() { quiet_nan(x) } else { x }
    }
}

/// x rounded to an integer in the current rounding mode (raising INEXACT if changed).
#[inline(always)]
pub fn rint(x: f64) -> f64 {
    #[cfg(target_arch = "aarch64")]
    {
        let mut r = x;
        // SAFETY: FRINTX rounds in the current FPCR mode and raises INEXACT.
        unsafe {
            core::arch::asm!("frintx {0:d}, {0:d}", inout(vreg) r, options(nomem, nostack));
        }
        r
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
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
        if x.is_nan() { quiet_nan(x) } else { x }
    }
}

/// Round to an integer in the current rounding mode without raising INEXACT
/// (C requires this of nearbyint, unlike rint). Uses SSE4.1 `roundsd` or
/// AArch64 `frinti` when available; the fallback works on the bits, with the
/// rounding mode read from the control register.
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
        any(
            target_arch = "x86_64",
            all(target_arch = "x86", target_feature = "sse2")
        ),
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
    #[cfg(target_arch = "aarch64")]
    {
        let mut r = x;
        // SAFETY: FRINTI rounds in the current FPCR mode without raising INEXACT.
        unsafe {
            core::arch::asm!("frinti {0:d}, {0:d}", inout(vreg) r, options(nomem, nostack));
        }
        r
    }
    #[cfg(not(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2"),
        target_arch = "aarch64"
    )))]
    {
        nearbyint_bits(x)
    }
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
mod sse41_round {
    #[cfg(target_arch = "x86")]
    use core::arch::x86 as arch_intr;
    #[cfg(target_arch = "x86_64")]
    use core::arch::x86_64 as arch_intr;

    #[cfg(target_feature = "sse4.1")]
    pub(super) const ROUND_DOWN: i32 = 1;
    #[cfg(target_feature = "sse4.1")]
    pub(super) const ROUND_UP: i32 = 2;
    #[cfg(target_feature = "sse4.1")]
    pub(super) const ROUND_TO_ZERO: i32 = 3;
    pub(super) const ROUND_CUR_DIRECTION: i32 = 4;
    pub(super) const ROUND_NO_EXC: i32 = 8;

    /// `roundsd` in the current rounding mode without INEXACT, for builds that
    /// detect SSE4.1 at run time.
    #[cfg(not(target_feature = "sse4.1"))]
    #[target_feature(enable = "sse4.1")]
    pub(super) unsafe fn nearbyint_sse41(x: f64) -> f64 {
        // SAFETY: SSE4.1 implies SSE2 and is enabled for this function.
        #[allow(unused_unsafe)]
        unsafe {
            let v = arch_intr::_mm_set_sd(x);
            // Use the current rounding mode and suppress the precision exception.
            arch_intr::_mm_cvtsd_f64(arch_intr::_mm_round_sd::<
                { ROUND_CUR_DIRECTION | ROUND_NO_EXC },
            >(v, v))
        }
    }

    /// SSE4.1 `roundsd` with an immediate rounding control.
    #[cfg(target_feature = "sse4.1")]
    #[inline(always)]
    pub(super) fn roundsd<const MODE: i32>(x: f64) -> f64 {
        // SAFETY: SSE2 and SSE4.1 are enabled at compile time (see the cfg).
        #[allow(unused_unsafe)]
        unsafe {
            let v = arch_intr::_mm_set_sd(x);
            arch_intr::_mm_cvtsd_f64(arch_intr::_mm_round_sd::<MODE>(v, v))
        }
    }
}
#[cfg(all(
    any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2")
    ),
    not(target_feature = "sse4.1")
))]
use sse41_round::nearbyint_sse41;
#[cfg(all(
    any(target_arch = "x86_64", target_arch = "x86"),
    target_feature = "sse4.1"
))]
use sse41_round::{
    ROUND_CUR_DIRECTION, ROUND_DOWN, ROUND_NO_EXC, ROUND_TO_ZERO, ROUND_UP, roundsd,
};

/// nearbyint in integer arithmetic on the bits, for targets without SSE4.1/FRINTI.
#[cfg_attr(
    any(
        all(
            any(target_arch = "x86_64", target_arch = "x86"),
            target_feature = "sse4.1"
        ),
        target_arch = "aarch64"
    ),
    allow(dead_code)
)]
#[inline(always)]
pub(crate) fn nearbyint_bits(x: f64) -> f64 {
    let ux = x.to_bits();
    let e = ((ux >> 52) & 0x7ff) as i32 - 1023;
    if e >= 52 || ux << 1 == 0 {
        // Already an integer (or +-0), or inf/NaN: x + x quiets a NaN.
        return if x.is_nan() { quiet_nan(x) } else { x };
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

#[cfg(any(
    all(test, target_arch = "aarch64"),
    not(any(target_arch = "x86_64", target_arch = "aarch64"))
))]
#[inline(always)]
fn clamp_i64(x: f64) -> i64 {
    if (-TWO63..TWO63).contains(&x) {
        return x as i64;
    }
    super::utils::raise_invalid();
    #[cfg(any(target_arch = "arm", target_arch = "aarch64"))]
    {
        x as i64
    }
    #[cfg(not(any(target_arch = "arm", target_arch = "aarch64")))]
    {
        i64::MIN
    }
}

/// `x` rounded to an integer in the current rounding mode, returned as `i64`.
///
/// Always returns `i64` (even on targets where C `long` is 32-bit). For NaN or
/// out-of-range inputs, raises `INVALID` and follows the target hardware
/// convention (`i64::MIN` on x86/x86_64 and non-ARM targets; saturating to
/// `i64::MIN`/`i64::MAX` or `0` for NaN on ARM/AArch64).
#[inline(always)]
pub fn lrint(x: f64) -> i64 {
    #[cfg(target_arch = "x86_64")]
    {
        let result: i64;
        // SAFETY: SSE2 is part of x86-64. CVTSD2SI uses the current mode
        // and raises INEXACT or INVALID as appropriate.
        unsafe {
            core::arch::asm!(
                "cvtsd2si {result}, {x}",
                result = lateout(reg) result,
                x = in(xmm_reg) x,
                options(nomem, nostack),
            );
        }
        result
    }
    #[cfg(target_arch = "aarch64")]
    {
        let result: i64;
        // SAFETY: FRINTX rounds in the current mode and signals INEXACT.
        // FCVTZS signals INVALID for NaNs, infinities and overflow.
        unsafe {
            core::arch::asm!(
                "frintx {rounded:d}, {x:d}",
                "fcvtzs {result}, {rounded:d}",
                result = lateout(reg) result,
                rounded = lateout(vreg) _,
                x = in(vreg) x,
                options(nomem, nostack),
            );
        }
        result
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    clamp_i64(rint(x))
}

/// `x` rounded to an integer in the current rounding mode, returned as `i64`.
///
/// Identical to [`lrint`]; see [`lrint`] for out-of-range and NaN conventions.
#[inline(always)]
pub fn llrint(x: f64) -> i64 {
    lrint(x)
}

/// Convert an integral float in the i64 range, or raise INVALID and return
/// the x86 integer-indefinite value.
#[cfg(target_arch = "x86_64")]
#[inline(always)]
fn trunc_i64(x: f64) -> i64 {
    let result: i64;
    // SAFETY: CVTTSD2SI is available with SSE2 on every x86-64 CPU.
    unsafe {
        core::arch::asm!(
            "cvttsd2si {result}, {x}",
            result = lateout(reg) result,
            x = in(xmm_reg) x,
            options(nomem, nostack),
        );
    }
    result
}

/// `x` rounded to the nearest integer (halfway cases away from zero), returned as `i64`.
///
/// Always returns `i64` (even on targets where C `long` is 32-bit). For NaN or
/// out-of-range inputs, raises `INVALID` and follows the target hardware
/// convention (`i64::MIN` on x86/x86_64 and non-ARM targets; saturating to
/// `i64::MIN`/`i64::MAX` or `0` for NaN on ARM/AArch64).
#[inline(always)]
pub fn lround(x: f64) -> i64 {
    #[cfg(target_arch = "x86_64")]
    {
        let bits = x.to_bits();
        let exponent = ((bits >> 52) & 0x7ff) as i32 - 1023;
        // Left-align the significand, then keep the integer part and the
        // leading fractional bit. Adding one rounds the magnitude at a tie.
        let shift = 62 - exponent;
        if (11..=63).contains(&shift) {
            let mantissa = (bits << 11) | (1 << 63);
            let magnitude = (((mantissa >> shift) + 1) >> 1) as i64;
            let sign = (bits as i64) >> 63;
            return (magnitude ^ sign) - sign;
        }
        // |x| < 1/2 gives zero without exceptions. The remaining inputs
        // are integral, infinite, or NaN.
        if shift > 63 { 0 } else { trunc_i64(x) }
    }

    #[cfg(target_arch = "aarch64")]
    {
        let result: i64;
        // SAFETY: FCVTAS rounds ties away and has the AArch64 glibc
        // exception and saturation behavior.
        unsafe {
            core::arch::asm!(
                "fcvtas {result}, {x:d}",
                result = lateout(reg) result,
                x = in(vreg) x,
                options(nomem, nostack),
            );
        }
        result
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
    lround_via_round(x)
}

#[cfg(any(test, not(any(target_arch = "x86_64", target_arch = "aarch64"))))]
#[inline(always)]
fn lround_via_round(x: f64) -> i64 {
    // The exact floating-point rounding step suppresses INEXACT.
    #[cfg(target_arch = "x86_64")]
    {
        trunc_i64(round(x))
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        clamp_i64(round(x))
    }
}

/// `x` rounded to the nearest integer (halfway cases away from zero), returned as `i64`.
///
/// Identical to [`lround`]; see [`lround`] for out-of-range and NaN conventions.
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

    #[test]
    fn test_floor() {
        let values = [
            0.0, -0.0, 0.1, -0.1, 0.9, -0.9, 1.0, -1.0, 1.1, -1.1, 1.9, -1.9, 2.0, -2.0, 1e15,
            -1e15, 1e20, -1e20, 5e-324, -5e-324, 2.2e-308, -2.2e-308,
        ];
        for &x in &values {
            // Compare bits so the sign of zero is checked too.
            assert_eq!(
                super::floor_f64(x).to_bits(),
                x.floor().to_bits(),
                "floor_f64({x}) failed"
            );
        }
    }
}
