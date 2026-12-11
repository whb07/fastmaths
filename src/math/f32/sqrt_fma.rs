//! Correctly rounded `f32` `sqrt`, `fma`, `cbrt`, and `hypot`.

use super::super::arch::{HAS_ROUNDING_MODE, Rounding, rounding_mode};
use super::kernels;
use super::utils::{domain_nan, fma_dispatch, keep, maybe_near_boundary, narrow, opaque, overflow};
use super::utils::{quiet, quiet2};
use super::{EXP_MASK, SIGN_BIT};

// ---- sqrt ----

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[inline(always)]
fn sqrt_hw(mut x: f32) -> f32 {
    // SAFETY: SSE2 includes scalar sqrtss; AVX includes vsqrtss.
    unsafe {
        #[cfg(target_feature = "avx")]
        core::arch::asm!(
            "vsqrtss {x}, {x}, {x}",
            x = inout(xmm_reg) x,
            options(nomem, nostack),
        );
        #[cfg(not(target_feature = "avx"))]
        core::arch::asm!(
            "sqrtss {x}, {x}",
            x = inout(xmm_reg) x,
            options(nomem, nostack),
        );
    }
    x
}

#[cfg(target_arch = "aarch64")]
#[inline(always)]
fn sqrt_hw(x: f32) -> f32 {
    let r: f32;
    // SAFETY: FSQRT operates on scalar single-precision FP registers and FPSR.
    unsafe {
        core::arch::asm!(
            "fsqrt {r:s}, {x:s}",
            r = lateout(vreg) r,
            x = in(vreg) x,
            options(nomem, nostack)
        );
    }
    r
}

#[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
#[inline(always)]
fn sqrt_hw(x: f32) -> f32 {
    use core::arch::wasm32::{f32x4_extract_lane, f32x4_splat, f32x4_sqrt};
    f32x4_extract_lane::<0>(f32x4_sqrt(f32x4_splat(x)))
}

#[cfg(not(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2"),
    target_arch = "aarch64",
    all(target_arch = "wasm32", target_feature = "simd128"),
)))]
#[inline(always)]
fn sqrt_hw(x: f32) -> f32 {
    sqrt_portable(x)
}

/// Square root, correctly rounded in all four IEEE 754 rounding modes.
#[inline]
pub fn sqrt(x: f32) -> f32 {
    sqrt_hw(x)
}

/// Pure-integer correctly rounded `f32` square root for targets without hardware `sqrtss`/`fsqrt`.
/// Honors the active rounding mode (where readable), raises `INVALID` for
/// `x < 0`, `INEXACT` only for inexact roots, and nothing for exact squares.
#[cfg_attr(
    any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2"),
        target_arch = "aarch64",
        all(target_arch = "wasm32", target_feature = "simd128"),
    ),
    allow(dead_code)
)]
pub(super) fn sqrt_portable(x: f32) -> f32 {
    let ux = x.to_bits();
    if ux.wrapping_sub(1) >= EXP_MASK - 1 {
        // +-0, +inf, NaN (quieted), or negative.
        if x == 0.0 || x == f32::INFINITY || x.is_nan() {
            return quiet(x);
        }
        return domain_nan(x);
    }
    // x = m 2^e with an integer m in [2^23, 2^24).
    let mut e = (ux >> 23) as i32;
    let mut m = ux & 0x007f_ffff;
    if e == 0 {
        let s = m.leading_zeros() as i32 - 8;
        m <<= s;
        e = 1 - s;
    } else {
        m |= 1 << 23;
    }
    let mut e = e - 150;
    // Make e odd so that n = m 2^23 in [2^46, 2^48) and e - 23 is even:
    // sqrt(x) = sqrt(n) 2^((e - 23) / 2) with sqrt(n) in [2^23, 2^24).
    if e & 1 == 0 {
        m <<= 1;
        e -= 1;
    }
    let n = u64::from(m) << 23;
    // Digit-by-digit integer square root: r = floor(sqrt(n)), rem = n - r^2.
    let mut rem = n;
    let mut r = 0u64;
    let mut bit = 1u64 << 46;
    while bit != 0 {
        if rem >= r + bit {
            rem -= r + bit;
            r = (r >> 1) + bit;
        } else {
            r >>= 1;
        }
        bit >>= 2;
    }
    if rem != 0 {
        // sqrt(n) lies strictly between r and r + 1, never on r + 1/2
        // ((r + 1/2)^2 is not an integer): round up iff rem > r.
        let up = match rounding_mode() {
            Rounding::Nearest => rem > r,
            Rounding::Up => true,
            Rounding::Down | Rounding::TowardZero => false,
        };
        r += u64::from(up);
        if HAS_ROUNDING_MODE {
            super::utils::raise_inexact();
        }
    }
    // r in [2^23, 2^24] includes the implicit bit; a carry to 2^24 bumps
    // the exponent field. Square roots of f32 values are always normal.
    let q = (e - 23) / 2;
    f32::from_bits((((q + 23 + 126) as u32) << 23) + r as u32)
}

// ---- fma ----

#[cfg(target_arch = "aarch64")]
#[inline(always)]
fn fma_hw_f32(a: f32, b: f32, c: f32) -> f32 {
    let out: f32;
    // SAFETY: FMADD operates on scalar single-precision FP registers and FPSR.
    unsafe {
        core::arch::asm!(
            "fmadd {out:s}, {a:s}, {b:s}, {c:s}",
            out = lateout(vreg) out,
            a = in(vreg) a,
            b = in(vreg) b,
            c = in(vreg) c,
            options(nomem, nostack)
        );
    }
    out
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn fma_x86_f32(mut a: f32, b: f32, c: f32) -> f32 {
    // SAFETY: caller verified FMA support.
    unsafe {
        core::arch::asm!(
            "vfmadd213ss {a}, {b}, {c}",
            a = inout(xmm_reg) a,
            b = in(xmm_reg) b,
            c = in(xmm_reg) c,
            options(nomem, nostack)
        );
    }
    a
}

/// Software correctly rounded `f32` FMA using exact `f64` product + round-to-odd.
#[inline(never)]
pub(super) fn fma_soft_f32(a: f32, b: f32, c: f32) -> f32 {
    if !a.is_finite() || !b.is_finite() || !c.is_finite() {
        return fma_soft_nonfinite(a, b, c);
    }
    // 24-bit * 24-bit = 48-bit product is 100% exact in f64 (53-bit significand).
    let p = (a as f64) * (b as f64);
    let c64 = c as f64;
    if p == 0.0 && c64 == 0.0 {
        return keep(opaque(a) * b + c);
    }
    let (hi, lo) = if p.abs() >= c64.abs() {
        (p, c64)
    } else {
        (c64, p)
    };
    let s = super::super::utils::opaque(hi) + lo;
    let d = s - hi; // Exact in all four rounding modes (Sterbenz).
    let e = lo - d;
    if s == 0.0 && e == 0.0 {
        return if rounding_mode() == Rounding::Down {
            -0.0
        } else {
            0.0
        };
    }
    // Round-to-odd in f64 eliminates double-rounding in RN AND preserves
    // tininess-before-rounding / INEXACT flags in all four rounding modes.
    let mut adj = s;
    if e != 0.0 {
        let bits = adj.to_bits();
        if (bits & 1) == 0 {
            let same_sign = (adj < 0.0) == (e < 0.0);
            if same_sign {
                adj = f64::from_bits(bits + 1);
            } else {
                adj = f64::from_bits(bits - 1);
            }
        }
    }
    narrow(adj)
}

/// `a * b + c` with a non-finite operand, raising only the flags a fused
/// operation raises: `INVALID` for `0 * inf`, `inf - inf`, or a signaling
/// NaN. The product of finite operands is never rounded (no spurious
/// OVERFLOW/UNDERFLOW/INEXACT when `c` is NaN or infinite).
#[cold]
#[inline(never)]
fn fma_soft_nonfinite(a: f32, b: f32, c: f32) -> f32 {
    if a.is_finite() && b.is_finite() {
        // c is NaN or infinite: the exact product is finite.
        return keep(opaque(c) + c);
    }
    // a or b is NaN or infinite: the product is exact (NaN, +-inf, or the
    // invalid 0 * inf), so the f32 operations round nothing.
    keep(opaque(a) * b + c)
}

/// Fused multiply-add `a * b + c`, correctly rounded in all four IEEE 754 rounding modes.
#[inline]
pub fn fma(a: f32, b: f32, c: f32) -> f32 {
    #[cfg(target_arch = "aarch64")]
    if super::super::fma_available() {
        return fma_hw_f32(a, b, c);
    }
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2")
    ))]
    if super::super::fma_available() {
        // SAFETY: fma_available() verified FMA support.
        return unsafe { fma_x86_f32(a, b, c) };
    }
    fma_soft_f32(a, b, c)
}

// ---- hypot ----

/// Euclidean norm `sqrt(x^2 + y^2)`, correctly rounded in all four IEEE 754 rounding modes
/// without spurious overflow or underflow.
#[inline]
pub fn hypot(x: f32, y: f32) -> f32 {
    let ax = x.to_bits() & !SIGN_BIT;
    let ay = y.to_bits() & !SIGN_BIT;
    // hypot(+-inf, qNaN) = +inf; a signaling NaN gives a quiet NaN with INVALID.
    if ax >= EXP_MASK || ay >= EXP_MASK {
        let x_snan = ax > EXP_MASK && (ax & (1 << 22)) == 0;
        let y_snan = ay > EXP_MASK && (ay & (1 << 22)) == 0;
        if x_snan || y_snan {
            return quiet2(x, y);
        }
        if ax == EXP_MASK || ay == EXP_MASK {
            return f32::INFINITY;
        }
        return quiet2(x, y);
    }
    if ax == 0 {
        return f32::from_bits(ay);
    }
    if ay == 0 {
        return f32::from_bits(ax);
    }
    let a = f32::from_bits(ax) as f64;
    let b = f32::from_bits(ay) as f64;
    // a^2 and b^2 are 100% exact in f64 (48 <= 53 bits, exp in [-298, 255]).
    let a2 = a * a;
    let b2 = b * b;
    let r = super::super::sqrt(a2 + b2);
    // r is within one binary64 ulp of the exact root (the sum is rounded
    // once, the square root once): only an r near an f32 boundary needs the
    // exact residual to round to odd.
    if maybe_near_boundary(r, super::utils::F64_BAND) {
        return hypot_near_boundary(r, a2, b2);
    }
    r as f32
}

/// [`hypot`] for a root near an `f32` rounding boundary: round `r` to odd
/// with the exact residual `(a^2 + b^2) - r^2 = (sum - r^2) + err`.
#[cold]
#[inline(never)]
fn hypot_near_boundary(mut r: f64, a2: f64, b2: f64) -> f32 {
    if !super::utils::near_boundary(r, super::utils::F64_BAND) {
        return r as f32;
    }
    // The rounded sum and its exact error (fast two-sum, larger term first).
    let (hi, lo) = if a2 >= b2 { (a2, b2) } else { (b2, a2) };
    let sum = hi + lo;
    let err = lo - (sum - hi);
    let r_bits = r.to_bits();
    if (r_bits & 1) == 0 {
        // Compute (sum - r^2) + err accurately using f64 fma.
        let r2_hi = r * r;
        let r2_lo = super::super::fma(r, r, -r2_hi);
        let diff = (sum - r2_hi) - r2_lo + err;
        if diff != 0.0 {
            r = f64::from_bits(if diff > 0.0 { r_bits + 1 } else { r_bits - 1 });
        }
    }
    narrow(r)
}

// ---- cbrt ----

fma_dispatch! {
    /// Cube root `x^(1/3)`, correctly rounded in all four IEEE 754 rounding modes.
    pub fn cbrt(x: f32) -> f32 = cbrt_impl;
}

#[inline(always)]
fn cbrt_impl<const HW: bool>(x: f32) -> f32 {
    let u = x.to_bits();
    let ax = u & !SIGN_BIT;
    if ax == 0 || ax >= EXP_MASK {
        return if ax > EXP_MASK { quiet(x) } else { x };
    }
    // Exact cubes must not raise INEXACT, so they (and a few look-alikes)
    // leave before the kernel's inexact arithmetic.
    let parts = kernels::cbrt_split(ax);
    if kernels::maybe_cube(parts) {
        return cbrt_slow(x);
    }
    let r = kernels::cbrt::<HW>(parts);
    let r = f64::from_bits(r.to_bits() | (u64::from(u & SIGN_BIT) << 32));
    if maybe_near_boundary(r, kernels::CBRT_BAND) {
        return cbrt_slow(x);
    }
    r as f32
}

/// [`cbrt`] through the correctly rounded binary64 cube root.
#[cold]
#[inline(never)]
fn cbrt_slow(x: f32) -> f32 {
    let u = x.to_bits();
    let ax = u & !SIGN_BIT;
    let neg = (u >> 31) != 0;
    let xd = f32::from_bits(ax) as f64;
    // fastmaths::cbrt(xd) is correctly rounded to 53 bits (error <= 0.5 ulp(f64) = 2^-53).
    // For a 24-bit input, check if the 53-bit root sits near an f32 boundary and verify
    // r^3 against xd in exact f64-pair arithmetic so narrowing is 100% bit-exact in all 4 modes.
    let mut r = super::super::cbrt(xd);
    let r_bits = r.to_bits();
    let low29 = r_bits & 0x1fff_ffff;
    if low29 <= 2 || low29 >= 0x1fff_fffe || (0x0fff_fffe..=0x1000_0002).contains(&low29) {
        // Exact comparison of r^3 vs xd via double-double cube.
        let r2_hi = r * r;
        let r2_lo = super::super::fma(r, r, -r2_hi);
        let r3_hi = r2_hi * r;
        let r3_lo = super::super::fma(r2_hi, r, -r3_hi) + r2_lo * r;
        let diff = (xd - r3_hi) - r3_lo;
        if diff != 0.0 {
            if (r_bits & 1) == 0 {
                r = f64::from_bits(if diff > 0.0 { r_bits + 1 } else { r_bits - 1 });
            }
        } else {
            // Exact cube root: force exact f32 with zero INEXACT flag.
            let rf = if neg { -(r as f32) } else { r as f32 };
            return rf;
        }
    }
    if neg {
        r = -r;
    }
    let out = narrow(r);
    if !out.is_finite() {
        return overflow(neg);
    }
    out
}
