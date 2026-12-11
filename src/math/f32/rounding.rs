//! `f32` IEEE 754 rounding routines: `floor`, `ceil`, `trunc`, `round`, `rint`,
//! `nearbyint`, `lrint`, `llrint`, `lround`, `llround`.

use super::super::arch::{Rounding, rounding_mode};
use super::copysign;
use super::utils::quiet;
use super::utils::{raise_inexact, raise_invalid};
use super::{EXP_MASK, SIGN_BIT};

const TWO63: f32 = 9_223_372_036_854_775_808.0; // 2^63, exact in f32

#[cfg(all(
    any(target_arch = "x86_64", target_arch = "x86"),
    target_feature = "sse4.1"
))]
const ROUND_NEAREST: i32 = 0x00;
#[cfg(all(
    any(target_arch = "x86_64", target_arch = "x86"),
    target_feature = "sse4.1"
))]
const ROUND_FLOOR: i32 = 0x01;
#[cfg(all(
    any(target_arch = "x86_64", target_arch = "x86"),
    target_feature = "sse4.1"
))]
const ROUND_CEIL: i32 = 0x02;
#[cfg(all(
    any(target_arch = "x86_64", target_arch = "x86"),
    target_feature = "sse4.1"
))]
const ROUND_TO_ZERO: i32 = 0x03;
#[cfg(all(
    any(target_arch = "x86_64", target_arch = "x86"),
    target_feature = "sse4.1"
))]
const ROUND_CURRENT: i32 = 0x04;
#[cfg(all(
    any(target_arch = "x86_64", target_arch = "x86"),
    target_feature = "sse4.1"
))]
const ROUND_NO_EXC: i32 = 0x08;

#[cfg(all(
    any(target_arch = "x86_64", target_arch = "x86"),
    target_feature = "sse4.1"
))]
#[inline(always)]
fn roundss<const IMM: i32>(mut x: f32) -> f32 {
    // SAFETY: SSE4.1 is enabled for this build (see cfg).
    unsafe {
        #[cfg(target_feature = "avx")]
        core::arch::asm!(
            "vroundss {x}, {x}, {x}, {imm}",
            x = inout(xmm_reg) x,
            imm = const IMM,
            options(nomem, nostack),
        );
        #[cfg(not(target_feature = "avx"))]
        core::arch::asm!(
            "roundss {x}, {x}, {imm}",
            x = inout(xmm_reg) x,
            imm = const IMM,
            options(nomem, nostack),
        );
    }
    x
}

#[cfg(not(any(
    all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    ),
    target_arch = "aarch64"
)))]
#[inline(always)]
fn trunc_bits(x: f32) -> f32 {
    let ux = x.to_bits();
    let e = ((ux >> 23) & 0xff) as i32 - 127;
    if e < 0 {
        return copysign(0.0, x);
    }
    if e >= 23 {
        return x;
    }
    let mask = (1u32 << (23 - e)) - 1;
    if (ux & mask) == 0 {
        return x;
    }
    f32::from_bits(ux & !mask)
}

#[cfg(not(any(
    all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    ),
    target_arch = "aarch64"
)))]
#[inline(always)]
fn floor_bits(x: f32) -> f32 {
    let u = x.to_bits();
    let sx = u >> 31;
    let e = ((u >> 23) & 0xff) as i32;
    if e == 0xff {
        return quiet(x);
    }
    let j0 = e - 127;
    if j0 < 0 {
        if (u << 1) == 0 {
            return x;
        }
        return if sx == 1 { -1.0 } else { 0.0 };
    }
    if j0 >= 23 {
        return x;
    }
    let mask = (1u32 << (23 - j0)) - 1;
    if (u & mask) == 0 {
        return x;
    }
    let mut ui = u & !mask;
    if sx == 1 {
        ui = ui.wrapping_add(1u32 << (23 - j0));
    }
    f32::from_bits(ui)
}

#[cfg(not(any(
    all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    ),
    target_arch = "aarch64"
)))]
#[inline(always)]
fn ceil_bits(x: f32) -> f32 {
    let u = x.to_bits();
    let sx = u >> 31;
    let e = ((u >> 23) & 0xff) as i32;
    if e == 0xff {
        return quiet(x);
    }
    let j0 = e - 127;
    if j0 < 0 {
        if (u << 1) == 0 {
            return x;
        }
        return if sx == 0 { 1.0 } else { -0.0 };
    }
    if j0 >= 23 {
        return x;
    }
    let mask = (1u32 << (23 - j0)) - 1;
    if (u & mask) == 0 {
        return x;
    }
    let mut ui = u & !mask;
    if sx == 0 {
        ui = ui.wrapping_add(1u32 << (23 - j0));
    }
    f32::from_bits(ui)
}

#[cfg_attr(target_arch = "aarch64", allow(dead_code))]
#[inline(always)]
fn round_bits(x: f32) -> f32 {
    let u = x.to_bits();
    let ax = u & !SIGN_BIT;
    if ax >= EXP_MASK {
        return quiet(x);
    }
    let e = ((ax >> 23) as i32) - 127;
    if e < 0 {
        if ax < 0x3f00_0000 {
            return copysign(0.0, x);
        }
        return copysign(1.0, x);
    }
    if e >= 23 {
        return x;
    }
    let half = 1u32 << (22 - e);
    let mask = (half << 1) - 1;
    if (u & mask) == 0 {
        return x;
    }
    f32::from_bits((u.wrapping_add(half)) & !mask)
}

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
fn rint_nearest_even_bits(x: f32) -> f32 {
    let u = x.to_bits();
    let ax = u & !SIGN_BIT;
    if ax >= EXP_MASK {
        return quiet(x);
    }
    let e = ((ax >> 23) as i32) - 127;
    if e >= 23 {
        return x;
    }
    if e < 0 {
        // |x| < 1: ties to even (0.5 -> 0.0, >0.5 -> ±1.0).
        return if ax > 0x3f00_0000 {
            copysign(1.0, x)
        } else {
            copysign(0.0, x)
        };
    }
    let half = 1u32 << (22 - e);
    let mask = (half << 1) - 1;
    let frac = u & mask;
    if frac == 0 {
        return x;
    }
    let mut ui = u & !mask;
    let lsb = 1u32 << (23 - e);
    if frac > half || (frac == half && (ui & lsb) != 0) {
        ui = ui.wrapping_add(lsb);
    }
    f32::from_bits(ui)
}

/// `x` rounded toward zero to an integer.
#[inline(always)]
pub fn trunc(x: f32) -> f32 {
    #[cfg(all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    ))]
    {
        roundss::<{ ROUND_TO_ZERO | ROUND_NO_EXC }>(x)
    }
    #[cfg(target_arch = "aarch64")]
    {
        let mut r = x;
        // SAFETY: FRINTZ only accesses the FP register and FPSR (for sNaN).
        unsafe {
            core::arch::asm!("frintz {0:s}, {0:s}", inout(vreg) r, options(nomem, nostack));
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
            return quiet(x);
        }
        trunc_bits(x)
    }
}

/// Largest integer not greater than `x`.
#[inline(always)]
pub fn floor(x: f32) -> f32 {
    #[cfg(all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    ))]
    {
        roundss::<{ ROUND_FLOOR | ROUND_NO_EXC }>(x)
    }
    #[cfg(target_arch = "aarch64")]
    {
        let mut r = x;
        // SAFETY: FRINTM only accesses the FP register and FPSR (for sNaN).
        unsafe {
            core::arch::asm!("frintm {0:s}, {0:s}", inout(vreg) r, options(nomem, nostack));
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
        floor_bits(x)
    }
}

/// Smallest integer not less than `x`.
#[inline(always)]
pub fn ceil(x: f32) -> f32 {
    #[cfg(all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    ))]
    {
        roundss::<{ ROUND_CEIL | ROUND_NO_EXC }>(x)
    }
    #[cfg(target_arch = "aarch64")]
    {
        let mut r = x;
        // SAFETY: FRINTP only accesses the FP register and FPSR (for sNaN).
        unsafe {
            core::arch::asm!("frintp {0:s}, {0:s}", inout(vreg) r, options(nomem, nostack));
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
        ceil_bits(x)
    }
}

/// Nearest integer to `x`, rounding halfway cases away from zero.
#[inline(always)]
pub fn round(x: f32) -> f32 {
    #[cfg(target_arch = "aarch64")]
    {
        let mut r = x;
        // SAFETY: FRINTA rounds to nearest, ties away from zero, never raising INEXACT.
        unsafe {
            core::arch::asm!("frinta {0:s}, {0:s}", inout(vreg) r, options(nomem, nostack));
        }
        r
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
        round_bits(x)
    }
}

/// SSE4.1 `roundss` selected at run time on x86 builds without SSE4.1
/// (reading MXCSR for the bit-level fallback is much slower).
#[cfg(all(
    any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2")
    ),
    not(target_feature = "sse4.1")
))]
mod sse41_runtime {
    #[cfg(target_arch = "x86")]
    use core::arch::x86 as intr;
    #[cfg(target_arch = "x86_64")]
    use core::arch::x86_64 as intr;

    /// `roundss` in the current mode; `NO_EXC` suppresses INEXACT.
    #[target_feature(enable = "sse4.1")]
    pub(super) unsafe fn round_current<const NO_EXC: bool>(x: f32) -> f32 {
        // SAFETY: SSE4.1 is enabled for this function.
        #[allow(unused_unsafe)]
        unsafe {
            let v = intr::_mm_set_ss(x);
            if NO_EXC {
                intr::_mm_cvtss_f32(intr::_mm_round_ss::<0x0C>(v, v))
            } else {
                intr::_mm_cvtss_f32(intr::_mm_round_ss::<0x04>(v, v))
            }
        }
    }
}

/// Round `x` to an integer in the active rounding mode without raising `INEXACT`.
#[inline(always)]
pub fn nearbyint(x: f32) -> f32 {
    #[cfg(all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    ))]
    {
        let _ = ROUND_NEAREST;
        roundss::<{ ROUND_CURRENT | ROUND_NO_EXC }>(x)
    }
    #[cfg(all(
        any(
            target_arch = "x86_64",
            all(target_arch = "x86", target_feature = "sse2")
        ),
        not(target_feature = "sse4.1")
    ))]
    {
        if super::super::arch::sse41_detected() {
            // SAFETY: SSE4.1 is available.
            return unsafe { sse41_runtime::round_current::<true>(x) };
        }
        nearbyint_bits(x)
    }
    #[cfg(target_arch = "aarch64")]
    {
        let mut r = x;
        // SAFETY: FRINTI uses the current rounding mode without raising INEXACT.
        unsafe {
            core::arch::asm!("frinti {0:s}, {0:s}", inout(vreg) r, options(nomem, nostack));
        }
        r
    }
    // Everything else, including x86 without SSE2 (i586).
    #[cfg(not(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2"),
        target_arch = "aarch64"
    )))]
    {
        nearbyint_bits(x)
    }
}

/// Bit-level `nearbyint` in the mode read from the control register.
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
#[inline]
fn nearbyint_bits(x: f32) -> f32 {
    match rounding_mode() {
        Rounding::Nearest => rint_nearest_even_bits(x),
        Rounding::Down => floor(x),
        Rounding::Up => ceil(x),
        Rounding::TowardZero => trunc(x),
    }
}

/// Bit-level `rint`: [`nearbyint_bits`] plus INEXACT when `x` changes.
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
#[inline]
fn rint_bits(x: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= 0x4b00_0000 {
        // |x| >= 2^23 or Inf/NaN
        return if ax > EXP_MASK { quiet(x) } else { x };
    }
    let r = nearbyint_bits(x);
    if r != x {
        raise_inexact();
    }
    r
}

/// Round `x` to an integer in the active rounding mode, raising `INEXACT` if `x` changed.
#[inline(always)]
pub fn rint(x: f32) -> f32 {
    #[cfg(all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    ))]
    {
        roundss::<ROUND_CURRENT>(x)
    }
    #[cfg(all(
        any(
            target_arch = "x86_64",
            all(target_arch = "x86", target_feature = "sse2")
        ),
        not(target_feature = "sse4.1")
    ))]
    {
        if super::super::arch::sse41_detected() {
            // SAFETY: SSE4.1 is available.
            return unsafe { sse41_runtime::round_current::<false>(x) };
        }
        rint_bits(x)
    }
    #[cfg(target_arch = "aarch64")]
    {
        let mut r = x;
        // SAFETY: FRINTX uses the current rounding mode and raises INEXACT when rounding.
        unsafe {
            core::arch::asm!("frintx {0:s}, {0:s}", inout(vreg) r, options(nomem, nostack));
        }
        r
    }
    // Everything else, including x86 without SSE2 (i586).
    #[cfg(not(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2"),
        target_arch = "aarch64"
    )))]
    {
        rint_bits(x)
    }
}

/// Round `x` to `i64` using the active rounding mode, raising `INEXACT` if
/// fractional. For NaN or out-of-range inputs it raises `INVALID` and
/// follows the target hardware convention like the `f64` [`lrint`]
/// (`i64::MIN` on x86 and non-ARM targets; saturating, or `0` for NaN, on
/// AArch64).
///
/// [`lrint`]: crate::lrint
#[inline]
pub fn lrint(x: f32) -> i64 {
    #[cfg(target_arch = "x86_64")]
    {
        let result: i64;
        // SAFETY: SSE is part of x86-64. CVTSS2SI rounds in the current mode,
        // raises INEXACT or INVALID, and returns i64::MIN out of range.
        unsafe {
            core::arch::asm!(
                "cvtss2si {result}, {x}",
                result = lateout(reg) result,
                x = in(xmm_reg) x,
                options(nomem, nostack),
            );
        }
        result
    }
    // The conversion to binary64 is exact, so the binary64 routine (FRINTX
    // and FCVTZS) gives the same value and flags as the binary32 forms.
    #[cfg(target_arch = "aarch64")]
    {
        crate::math::lrint(f64::from(x))
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    lrint_generic(x)
}

#[cfg_attr(any(target_arch = "x86_64", target_arch = "aarch64"), allow(dead_code))]
#[inline(always)]
fn lrint_generic(x: f32) -> i64 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= 0x5f00_0000 {
        // |x| >= 2^63, Inf, or NaN. Only exact -2^63 fits in i64.
        if x.to_bits() == 0xdf00_0000 {
            return i64::MIN;
        }
        raise_invalid();
        return i64::MIN;
    }
    // |rint(x)| <= 2^63 - 2^39 < 2^63, so the conversion is exact.
    rint(x) as i64
}

/// Alias for [`lrint`].
#[inline]
pub fn llrint(x: f32) -> i64 {
    lrint(x)
}

/// Round `x` to nearest `i64`, ties away from zero. NaN and out-of-range
/// inputs raise `INVALID` and follow the target convention like [`lrint`];
/// as for the `f64` routine, AArch64 (FCVTAS) also raises `INEXACT` for a
/// fractional `x`.
#[inline]
pub fn lround(x: f32) -> i64 {
    // Exact conversion: the binary64 routine gives the same value and flags.
    #[cfg(target_arch = "aarch64")]
    {
        crate::math::lround(f64::from(x))
    }
    #[cfg(not(target_arch = "aarch64"))]
    lround_generic(x)
}

#[cfg_attr(target_arch = "aarch64", allow(dead_code))]
#[inline(always)]
fn lround_generic(x: f32) -> i64 {
    if !x.is_finite() || x >= TWO63 || x < -TWO63 {
        raise_invalid();
        return i64::MIN;
    }
    let r = round(x);
    if r >= TWO63 {
        raise_invalid();
        return i64::MIN;
    }
    r as i64
}

/// Alias for [`lround`].
#[inline]
pub fn llround(x: f32) -> i64 {
    lround(x)
}
