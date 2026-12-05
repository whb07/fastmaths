//! tan(x) implementation.
//!
//! glibc's (IBM) tan: an odd polynomial for small |x|, otherwise a table
//! point near |x| (`UTAN_XFG`) with a correction term, cotangent identities
//! in odd quadrants. Moderate arguments can use an exact fused subtraction
//! to reduce by a multiple of pi/2. The other cases share the sin/cos reducer.

#[cfg(not(any(
    all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    ),
    target_arch = "aarch64"
)))]
use super::floor_f64;
use super::mla;
use super::trig::{add_nearest, kernel_cos, kernel_sin, mla_nearest, reduce_for_sincos, rem_pio2};
use super::utan_tables::*;
use super::utils::rounds_to_nearest;
use super::{PIO2_HI, PIO2_LO, SPLIT};

const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;
const EXP_MASK: u64 = 0x7ff0_0000_0000_0000u64;
const INV_PIO2: f64 = f64::from_bits(0x3fe4_5f30_6dc9_c883);
const QUADRANT_SHIFT: f64 = f64::from_bits(0x4338_0000_0000_0000); // 1.5 * 2^52
const TABLE_SHIFT: f64 = f64::from_bits(0x42b8_0000_0000_0000); // 1.5 * 2^44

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

#[cfg(not(any(
    all(
        any(target_arch = "x86_64", target_arch = "x86"),
        target_feature = "sse4.1"
    ),
    target_arch = "aarch64"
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
fn tan_table_index<const HW: bool, const DIR: bool>(ya: f64) -> usize {
    if !DIR {
        // The low word counts multiples of the shift's ULP, 1/256.
        return ((ya + TABLE_SHIFT).to_bits() as u32 - 16) as usize;
    }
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
    #[cfg(all(
        any(target_arch = "x86_64", target_arch = "x86"),
        not(target_feature = "sse4.1")
    ))]
    {
        if HW {
            // fma_available() also checked AVX, so VROUNDSD is available.
            let mut r = ya * 256.0;
            // SAFETY: HW is only true when the CPU supports FMA and AVX.
            unsafe {
                core::arch::asm!(
                    "vroundsd {0}, {0}, {0}, 8",
                    inout(xmm_reg) r,
                    options(pure, nomem, nostack, preserves_flags)
                );
            }
            return r as usize - 16;
        }
        (round_ties_even_nonnegative(ya * 256.0) - 16) as usize
    }
    #[cfg(target_arch = "aarch64")]
    {
        // FRINTN rounds to nearest, ties to even, whatever FPCR's mode.
        let mut r = ya * 256.0;
        // SAFETY: FRINTN only rounds the register.
        unsafe {
            core::arch::asm!(
                "frintn {0:d}, {0:d}",
                inout(vreg) r,
                options(pure, nomem, nostack, preserves_flags)
            );
        }
        r as usize - 16
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "x86", target_arch = "aarch64")))]
    {
        (round_ties_even_nonnegative(ya * 256.0) - 16) as usize
    }
}

#[inline(always)]
fn mul12<const HW: bool>(x: f64, y: f64) -> (f64, f64) {
    let z = x * y;
    if HW {
        let zz = mla::<true>(x, y, -z);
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
fn neg_reciprocal<const HW: bool, const DIR: bool>(b: f64, db: f64) -> f64 {
    let c = 1.0 / b;
    let residual = if HW {
        mla::<true>(-c, b, 1.0)
    } else {
        let (p, pe) = mul12::<false>(c, b);
        (1.0 - p) - pe
    };
    // The residual is already of order epsilon, so multiplying by c here
    // instead of dividing by b changes the correction by order epsilon^2.
    -mla_nearest::<HW, DIR>(c, residual - c * db, c)
}

#[inline(always)]
fn tan_poly<const HW: bool, const DIR: bool>(a: f64, da: f64, n: i32) -> f64 {
    let a2 = a * a;
    let mut t2 = mla::<HW>(a2, UTAN_D11, UTAN_D9);
    t2 = mla::<HW>(a2, t2, UTAN_D7);
    t2 = mla::<HW>(a2, t2, UTAN_D5);
    t2 = mla::<HW>(a2, t2, UTAN_D3);
    let a3 = a * a2;
    t2 = mla::<HW>(a3, t2, da);

    if n != 0 {
        let (b, db) = eadd(a, t2);
        neg_reciprocal::<HW, DIR>(b, db)
    } else {
        add_nearest::<DIR>(a, t2)
    }
}

#[inline(always)]
fn tan_table<const HW: bool, const DIR: bool>(ya: f64, yya: f64, sy: f64, n: i32) -> f64 {
    let idx = tan_table_index::<HW, DIR>(ya);
    if idx >= UTAN_XFG.len() {
        let tan_y = kernel_sin(ya, yya, 1) / kernel_cos(ya, yya);
        return if n != 0 { -sy / tan_y } else { sy * tan_y };
    }

    let z0 = ya - UTAN_XFG[idx][0];
    let z = z0 + yya;
    let z2 = z * z;
    let poly = mla::<HW>(z2, UTAN_E1, UTAN_E0);
    let pz = mla::<HW>(z * z2, poly, z);
    let fi = UTAN_XFG[idx][1];
    let gi = UTAN_XFG[idx][2];

    if n != 0 {
        let t2 = pz * (fi + gi) / (fi + pz);
        let y = add_nearest::<DIR>(gi, -t2);
        -sy * y
    } else {
        let t2 = pz * (gi + fi) / (gi - pz);
        let y = add_nearest::<DIR>(fi, t2);
        sy * y
    }
}

#[inline(always)]
fn tan_impl<const HW: bool, const DIR: bool>(x: f64) -> f64 {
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

    if !DIR && !rounds_to_nearest() {
        // In a directed rounding mode, rerun with the final additions
        // rounded to nearest (as glibc, which computes tan in that mode).
        return tan_directed::<HW>(x);
    }

    if w <= UTAN_G2 {
        let x2 = x * x;
        let mut t2 = mla::<HW>(x2, UTAN_D11, UTAN_D9);
        t2 = mla::<HW>(x2, t2, UTAN_D7);
        t2 = mla::<HW>(x2, t2, UTAN_D5);
        t2 = mla::<HW>(x2, t2, UTAN_D3);
        let x3 = x * x2;
        return mla_nearest::<HW, DIR>(x3, t2, x);
    }

    if w <= UTAN_G3 {
        let idx = tan_table_index::<HW, DIR>(w);
        if idx >= UTAN_XFG.len() {
            let y = kernel_sin(w, 0.0, 1) / kernel_cos(w, 0.0);
            return if sign { -y } else { y };
        }

        let z = w - UTAN_XFG[idx][0];
        let z2 = z * z;
        let poly = mla::<HW>(z2, UTAN_E1, UTAN_E0);
        let pz = mla::<HW>(z * z2, poly, z);
        let fi = UTAN_XFG[idx][1];
        let gi = UTAN_XFG[idx][2];
        let t2 = pz * (gi + fi) / (gi - pz);
        let y = add_nearest::<DIR>(fi, t2);
        return if sign { -y } else { y };
    }

    let (n, a, da) = reduce::<HW, DIR>(x, (xb >> 32) as u32 & 0x7fff_ffff);

    let (ya, yya, sy) = if a < 0.0 {
        (-a, -da, -1.0)
    } else {
        (a, da, 1.0)
    };

    if ya <= UTAN_GY2 {
        return tan_poly::<HW, DIR>(a, da, n);
    }

    tan_table::<HW, DIR>(ya, yya, sy, n)
}

/// Largest reduced |a| the table path can index: round(256 |a|) - 16 <= 185
/// (the last UTAN_XFG entry) iff 256 |a| < 201.5.
const TABLE_ARG_LIMIT: f64 = 201.5 / 256.0;

/// Reduce x to its quadrant parity and a double-double remainder. The table path needs
/// |a| < TABLE_ARG_LIMIT, slightly above the reducer's pi/4 (+ rounding), so
/// the `rem_pio2` fallback is a guard. `k` is the high word of |x|.
#[inline(always)]
fn reduce<const HW: bool, const DIR: bool>(x: f64, k: u32) -> (i32, f64, f64) {
    if HW && !DIR && k < 0x4040_0000 {
        // |x| < 32, so the nearest multiple n of pi/2 has |n| <= 20.
        // Both x and n * PIO2_HI are multiples of 2^-53 and their
        // difference has magnitude below 1, so the fused subtraction is exact.
        let t = x * INV_PIO2 + QUADRANT_SHIFT;
        let n = t - QUADRANT_SHIFT;
        let hi = mla::<true>(-n, PIO2_HI, x);
        // Away from the zeros and poles the tail's product error and
        // omitted third part of pi/2 together contribute less than 2^-12 ULP.
        if hi.abs() >= f64::from_bits(0x3e10_0000_0000_0000) {
            let lo = -n * PIO2_LO;
            let a = hi + lo;
            return (t.to_bits() as i32 & 1, a, (hi - a) + lo);
        }
    }
    let (mut n, mut a, mut da) = reduce_for_sincos::<DIR>(x, k);
    if a.abs() >= TABLE_ARG_LIMIT {
        (n, a, da) = rem_pio2(x);
    }
    let (a, da) = eadd(a, da);
    (n & 1, a, da)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
unsafe fn tan_fma(x: f64) -> f64 {
    tan_impl::<true, false>(x)
}

#[cold]
#[inline(never)]
fn tan_directed<const HW: bool>(x: f64) -> f64 {
    tan_impl::<HW, true>(x)
}

#[inline(always)]
fn tan_nearest<const HW: bool>(x: f64) -> f64 {
    tan_impl::<HW, false>(x)
}

/// Tangent (x in radians).
#[inline(always)]
pub fn tan(x: f64) -> f64 {
    dispatch_fma!(tan_nearest, tan_fma, x)
}
