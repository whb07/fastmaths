//! `f32` IEEE 754 rounding routines: `floor`, `ceil`, `trunc`, `round`, `rint`,
//! `nearbyint`, `lrint`, `llrint`, `lround`, `llround`.

use super::super::arch::{Rounding, rounding_mode};
use super::copysign;
use super::utils::{keep, opaque, raise_inexact, raise_invalid};

const SIGN_BIT: u32 = 0x8000_0000;
const EXP_MASK: u32 = 0x7f80_0000;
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
        return x + x;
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
        return x + x;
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

#[inline(always)]
fn round_bits(x: f32) -> f32 {
    let u = x.to_bits();
    let ax = u & !SIGN_BIT;
    if ax >= EXP_MASK {
        return x + x;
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

#[inline(always)]
fn rint_nearest_even_bits(x: f32) -> f32 {
    let u = x.to_bits();
    let ax = u & !SIGN_BIT;
    if ax >= EXP_MASK {
        return x + x;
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
            return x + x;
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
    #[cfg(target_arch = "aarch64")]
    {
        let mut r = x;
        // SAFETY: FRINTI uses the current rounding mode without raising INEXACT.
        unsafe {
            core::arch::asm!("frinti {0:s}, {0:s}", inout(vreg) r, options(nomem, nostack));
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
        match rounding_mode() {
            Rounding::Nearest => rint_nearest_even_bits(x),
            Rounding::Down => floor(x),
            Rounding::Up => ceil(x),
            Rounding::TowardZero => trunc(x),
        }
    }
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
    #[cfg(target_arch = "aarch64")]
    {
        let mut r = x;
        // SAFETY: FRINTX uses the current rounding mode and raises INEXACT when rounding.
        unsafe {
            core::arch::asm!("frintx {0:s}, {0:s}", inout(vreg) r, options(nomem, nostack));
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
        let ax = x.to_bits() & !SIGN_BIT;
        if ax >= 0x4b00_0000 {
            // |x| >= 2^23 or Inf/NaN
            return if ax > EXP_MASK { x + x } else { x };
        }
        let r = nearbyint(x);
        if r != x {
            raise_inexact();
        }
        r
    }
}

/// Round `x` to `i64` using the active rounding mode (raising `INEXACT` if fractional
/// and `INVALID` with `i64::MIN` if out of `i64` range or NaN, matching glibc).
#[inline]
pub fn lrint(x: f32) -> i64 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax >= 0x5f00_0000 {
        // |x| >= 2^63, Inf, or NaN. Only exact -2^63 fits in i64.
        if x.to_bits() == 0xdf00_0000 {
            return i64::MIN;
        }
        raise_invalid();
        return i64::MIN;
    }
    let r = rint(x);
    // |r| <= 2^63 - 2^39 < 2^63, so r fits in i64 exactly.
    let _ = keep(opaque(r));
    r as i64
}

/// Alias for [`lrint`].
#[inline]
pub fn llrint(x: f32) -> i64 {
    lrint(x)
}

/// Round `x` to nearest `i64` (ties away from zero, no `INEXACT`, `INVALID` + `i64::MIN`
/// on out-of-range or NaN, matching glibc).
#[inline]
pub fn lround(x: f32) -> i64 {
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

// Keep unused imports silent on targets where hardware instructions replace bit helpers.
#[allow(dead_code)]
const _: () = {
    let _ = (
        Rounding::Nearest,
        rounding_mode,
        raise_inexact,
        round_bits,
        rint_nearest_even_bits,
    );
};
