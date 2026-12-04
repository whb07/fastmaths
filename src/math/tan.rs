//! tan(x) implementation.
//!
//! Performs argument reduction to [-pi/4, pi/4] and evaluates an odd rational
//! polynomial. Quadrant selection and reciprocal identities handle |x|>pi/4,
//! with arguments beyond the direct small/table region reduced through the
//! shared trig `rem_pio2` path. Constants and tables follow fdlibm/glibc
//! conventions.

use super::SPLIT;
#[cfg(not(all(
    any(target_arch = "x86_64", target_arch = "x86"),
    target_feature = "sse4.1"
)))]
use super::floor_f64;
use super::trig::{kernel_cos, kernel_sin, reduce_for_sincos, rem_pio2};
use super::utan_tables::*;

const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;
const EXP_MASK: u64 = 0x7ff0_0000_0000_0000u64;

#[cfg(target_arch = "x86_64")]
use super::fma_hw as fma_f64;

#[inline(always)]
fn fma_opt<const USE_FMA: bool>(a: f64, b: f64, c: f64) -> f64 {
    if USE_FMA {
        #[cfg(target_arch = "x86_64")]
        {
            // SAFETY: USE_FMA is only true inside `tan_fma`, which runs after
            // fma_available() and is compiled with the fma target feature.
            return unsafe { fma_f64(a, b, c) };
        }
    }
    a * b + c
}

#[inline(always)]
fn eadd(x: f64, y: f64) -> (f64, f64) {
    let z = x + y;
    let zz = if x.abs() > y.abs() {
        (x - z) + y
    } else {
        (y - z) + x
    };
    (z, zz)
}

#[cfg(not(all(
    any(target_arch = "x86_64", target_arch = "x86"),
    target_feature = "sse4.1"
)))]
#[inline(always)]
fn round_ties_even_nonnegative(x: f64) -> i32 {
    let xf = floor_f64(x);
    let mut n = xf as i32;
    let frac = x - xf;
    if frac > 0.5 || (frac == 0.5 && (n & 1) != 0) {
        n += 1;
    }
    n
}

#[inline(always)]
fn tan_table_index(ya: f64) -> usize {
    // Round ya * 256 to the nearest integer, ties to even, independently of
    // the current rounding mode (an add-2^52 trick would round up under
    // FE_UPWARD and could index past the table for ya near pi/4).
    // Mode 8 = round to nearest even, precision exception suppressed.
    #[cfg(all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    ))]
    {
        super::rounding::roundsd::<8>(ya * 256.0) as usize - 16
    }
    #[cfg(not(all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    )))]
    {
        (round_ties_even_nonnegative(ya * 256.0) - 16) as usize
    }
}

#[inline(always)]
fn mul12<const USE_FMA: bool>(x: f64, y: f64) -> (f64, f64) {
    let z = x * y;
    if USE_FMA {
        let zz = fma_opt::<true>(x, y, -z);
        return (z, zz);
    }
    let p = SPLIT * x;
    let hx = (x - p) + p;
    let tx = x - hx;
    let p = SPLIT * y;
    let hy = (y - p) + p;
    let ty = y - hy;
    let zz = (((hx * hy - z) + hx * ty) + tx * hy) + tx * ty;
    (z, zz)
}

#[inline(always)]
fn div2<const USE_FMA: bool>(x: f64, xx: f64, y: f64, yy: f64) -> (f64, f64) {
    let c = x / y;
    let (u, uu) = mul12::<USE_FMA>(c, y);
    let cc = (((x - u) - uu) + xx - c * yy) / y;
    let z = c + cc;
    let zz = (c - z) + cc;
    (z, zz)
}

#[inline(always)]
fn tan_poly<const USE_FMA: bool>(a: f64, da: f64, n: i32) -> f64 {
    let a2 = a * a;
    let mut t2 = fma_opt::<USE_FMA>(a2, UTAN_D11, UTAN_D9);
    t2 = fma_opt::<USE_FMA>(a2, t2, UTAN_D7);
    t2 = fma_opt::<USE_FMA>(a2, t2, UTAN_D5);
    t2 = fma_opt::<USE_FMA>(a2, t2, UTAN_D3);
    let a3 = a * a2;
    t2 = fma_opt::<USE_FMA>(a3, t2, da);

    if n != 0 {
        let (b, db) = eadd(a, t2);
        let (c, dc) = div2::<USE_FMA>(1.0, 0.0, b, db);
        let y = c + dc;
        -y
    } else {
        a + t2
    }
}

#[inline(always)]
fn tan_table<const USE_FMA: bool>(ya: f64, yya: f64, sy: f64, n: i32) -> f64 {
    let idx = tan_table_index(ya);
    if idx >= UTAN_XFG.len() {
        let tan_y = kernel_sin(ya, yya, 1) / kernel_cos(ya, yya);
        return if n != 0 { -sy / tan_y } else { sy * tan_y };
    }

    let z0 = ya - UTAN_XFG[idx][0];
    let z = z0 + yya;
    let z2 = z * z;
    let poly = fma_opt::<USE_FMA>(z2, UTAN_E1, UTAN_E0);
    let pz = fma_opt::<USE_FMA>(z * z2, poly, z);
    let fi = UTAN_XFG[idx][1];
    let gi = UTAN_XFG[idx][2];

    if n != 0 {
        let t2 = pz * (fi + gi) / (fi + pz);
        let y = gi - t2;
        -sy * y
    } else {
        let t2 = pz * (gi + fi) / (gi - pz);
        let y = fi + t2;
        sy * y
    }
}

#[inline(always)]
fn tan_impl<const USE_FMA: bool>(x: f64) -> f64 {
    let xb = x.to_bits();
    if (xb & EXP_MASK) == EXP_MASK {
        // NaN (returned quieted) or inf (NaN, INVALID).
        return super::domain_nan(x);
    }

    let sign = (xb & SIGN_MASK) != 0;
    let w = f64::from_bits(xb & !SIGN_MASK);
    if w <= UTAN_G1 {
        return x;
    }

    if w <= UTAN_G2 {
        let x2 = x * x;
        let mut t2 = fma_opt::<USE_FMA>(x2, UTAN_D11, UTAN_D9);
        t2 = fma_opt::<USE_FMA>(x2, t2, UTAN_D7);
        t2 = fma_opt::<USE_FMA>(x2, t2, UTAN_D5);
        t2 = fma_opt::<USE_FMA>(x2, t2, UTAN_D3);
        let x3 = x * x2;
        return fma_opt::<USE_FMA>(x3, t2, x);
    }

    if w <= UTAN_G3 {
        let idx = tan_table_index(w);
        if idx >= UTAN_XFG.len() {
            let y = kernel_sin(w, 0.0, 1) / kernel_cos(w, 0.0);
            return if sign { -y } else { y };
        }

        let z = w - UTAN_XFG[idx][0];
        let z2 = z * z;
        let poly = fma_opt::<USE_FMA>(z2, UTAN_E1, UTAN_E0);
        let pz = fma_opt::<USE_FMA>(z * z2, poly, z);
        let fi = UTAN_XFG[idx][1];
        let gi = UTAN_XFG[idx][2];
        let t2 = pz * (gi + fi) / (gi - pz);
        let y = fi + t2;
        return if sign { -y } else { y };
    }

    let (n_full, a_raw, da_raw) = reduce(x, (xb >> 32) as u32 & 0x7fff_ffff);
    let n = n_full & 0x0000_0001;
    let (a, da) = eadd(a_raw, da_raw);

    let (ya, yya, sy) = if a < 0.0 {
        (-a, -da, -1.0)
    } else {
        (a, da, 1.0)
    };

    if ya <= UTAN_GY2 {
        return tan_poly::<USE_FMA>(a, da, n);
    }

    tan_table::<USE_FMA>(ya, yya, sy, n)
}

/// Largest reduced |a| the table path can index: round(256 |a|) - 16 <= 185
/// (the last UTAN_XFG entry) iff 256 |a| < 201.5.
const TABLE_ARG_LIMIT: f64 = 201.5 / 256.0;

/// Argument reduction for tan: the sin/cos reducers (branch-free 4-part
/// Cody-Waite below ~1.05e8, `branred` above; fdlibm's `rem_pio2`, with its
/// integer quotient and up to three refinement rounds, was slower). The
/// table path needs |a| < TABLE_ARG_LIMIT, so fall back to `rem_pio2` if
/// the fast reducer's result is outside that (only possible outside
/// round-to-nearest). `k` is the high word of |x|.
#[inline(always)]
fn reduce(x: f64, k: u32) -> (i32, f64, f64) {
    let (n, a, da) = reduce_for_sincos(x, k);
    if a.abs() < TABLE_ARG_LIMIT {
        return (n, a, da);
    }
    rem_pio2(x)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "fma")]
unsafe fn tan_fma(x: f64) -> f64 {
    tan_impl::<true>(x)
}

#[inline(always)]
fn tan_generic(x: f64) -> f64 {
    tan_impl::<false>(x)
}

#[inline(always)]
pub fn tan(x: f64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    if super::fma_available() {
        // SAFETY: fma_available() checked that the CPU supports FMA.
        return unsafe { tan_fma(x) };
    }
    tan_generic(x)
}
