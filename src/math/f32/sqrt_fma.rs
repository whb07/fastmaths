//! Correctly rounded `f32` `sqrt`, `fma`, `cbrt`, and `hypot`.

use super::super::arch::{HAS_ROUNDING_MODE, Rounding, rounding_mode};
use super::utils::{domain_nan, keep, narrow, opaque, overflow};

const SIGN_BIT: u32 = 0x8000_0000;
const EXP_MASK: u32 = 0x7f80_0000;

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
#[cfg_attr(
    any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2"),
        target_arch = "aarch64",
        all(target_arch = "wasm32", target_feature = "simd128"),
    ),
    allow(dead_code)
)]
fn sqrt_portable(x: f32) -> f32 {
    let ux = x.to_bits();
    if ux.wrapping_sub(1) >= EXP_MASK - 1 {
        if x == 0.0 || x == f32::INFINITY || x.is_nan() {
            return x + x;
        }
        return domain_nan(x);
    }
    let mut e = (ux >> 23) as i32;
    let mut m = ux & 0x007f_ffff;
    if e == 0 {
        let s = m.leading_zeros() as i32 - 8;
        m <<= s;
        e = 1 - s;
    } else {
        m |= 1 << 23;
    }
    let mut e = e - 150; // x = m * 2^e
    if e & 1 != 0 {
        m <<= 1;
        e -= 1;
    }
    // n = m * 2^24 in [2^47, 2^49) -> floor(sqrt(n)) is a 25-bit integer (24 bits + 1 round bit).
    let n = (m as u64) << 24;
    let mut r = 1u64 << 24;
    for _ in 0..8 {
        let next = (r + n / r) >> 1;
        if next >= r {
            break;
        }
        r = next;
    }
    while (r + 1) * (r + 1) <= n {
        r += 1;
    }
    while r * r > n {
        r -= 1;
    }
    let rem = n - r * r;
    let mut q = r >> 1; // 24-bit significand
    let odd_half = (r & 1) != 0;
    let inexact = odd_half || rem != 0;
    if inexact {
        let round_up = if HAS_ROUNDING_MODE {
            match rounding_mode() {
                Rounding::Nearest => odd_half && (rem != 0 || (q & 1) != 0),
                Rounding::Up => true,
                Rounding::Down | Rounding::TowardZero => false,
            }
        } else {
            odd_half && (rem != 0 || (q & 1) != 0)
        };
        if round_up {
            q += 1;
        }
        super::utils::raise_inexact();
    }
    let exp_out = ((e + 24) >> 1) + 127;
    if q >= (1u64 << 24) {
        f32::from_bits((((exp_out + 1) as u32) << 23) | ((q as u32 >> 1) & 0x007f_ffff))
    } else {
        f32::from_bits(((exp_out as u32) << 23) | ((q as u32) & 0x007f_ffff))
    }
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
fn fma_soft_f32(a: f32, b: f32, c: f32) -> f32 {
    if !a.is_finite() || !b.is_finite() || !c.is_finite() {
        if a.is_finite() && b.is_finite() && c.is_infinite() {
            return c;
        }
        return keep(opaque(a) * b + c);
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
    // IEEE 754: hypot(±inf, NaN) = +inf (even if the other operand is sNaN? Wait:
    // glibc quiets sNaN? Actually fastmaths::hypot checks inf before qNaN and raises INVALID for sNaN).
    if ax >= EXP_MASK || ay >= EXP_MASK {
        let x_snan = ax > EXP_MASK && (ax & (1 << 22)) == 0;
        let y_snan = ay > EXP_MASK && (ay & (1 << 22)) == 0;
        if x_snan || y_snan {
            return x + y;
        }
        if ax == EXP_MASK || ay == EXP_MASK {
            return f32::INFINITY;
        }
        return x + y;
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
    let (hi, lo) = if a2 >= b2 { (a2, b2) } else { (b2, a2) };
    let sum = super::super::utils::opaque(hi) + lo;
    let err = lo - (sum - hi);
    let mut r = super::super::sqrt(sum);
    // Exact residual of r^2 against (sum + err):
    // In f64, r^2 = sum - rem_sqrt, so true (a^2 + b^2) - r^2 = err + (sum - r^2).
    // For any r near an f32 rounding boundary (low 29 bits near 0 or 0x1000_0000),
    // compute exact residual and round-to-odd!
    let r_bits = r.to_bits();
    if (r_bits & 0x0fff_ffff) == 0 || (r_bits & 1) == 0 {
        // Compute (sum - r^2) + err accurately using f64 fma.
        let r2_hi = r * r;
        let r2_lo = super::super::fma(r, r, -r2_hi);
        let diff = (sum - r2_hi) - r2_lo + err;
        if diff != 0.0 && (r_bits & 1) == 0 {
            r = f64::from_bits(if diff > 0.0 { r_bits + 1 } else { r_bits - 1 });
        }
    }
    narrow(r)
}

// ---- cbrt ----

/// Cube root `x^(1/3)`, correctly rounded in all four IEEE 754 rounding modes.
#[inline]
pub fn cbrt(x: f32) -> f32 {
    let u = x.to_bits();
    let ax = u & !SIGN_BIT;
    if ax == 0 || ax >= EXP_MASK {
        return if ax > EXP_MASK { x + x } else { x };
    }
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
