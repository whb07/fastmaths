//! Fused multiply-add helper.
//!
//! SPDX-License-Identifier: MIT
//! Software FMA (`fma_soft`) follows the musl libc algorithm
//! (Copyright © 2005-2020 Rich Felker, et al.). See `THIRD_PARTY_NOTICES`.
//!
//! Uses hardware FMA where available (see `fma_available`), otherwise a
//! correctly rounded integer implementation (musl's algorithm).

use super::scalbn_internal;

/// Unpacked finite operand: value = m * 2^e (with sign), where m has its
/// top 10 bits and lowest bit clear, as in musl's fma.
struct Num {
    m: u64,
    e: i32,
    sign: bool,
}

/// `e` at or above this marks zero (one more) or inf/NaN (equal).
const ZEROINFNAN: i32 = 0x7ff - 0x3ff - 52 - 1;

#[inline(always)]
fn normalize(x: f64) -> Num {
    let ix = x.to_bits();
    let sign = (ix >> 63) != 0;
    let mut e = ((ix >> 52) & 0x7ff) as i32;
    let mut m = ix & ((1u64 << 52) - 1);
    if e == 0 {
        if m == 0 {
            return Num {
                m: 0,
                e: ZEROINFNAN + 1,
                sign,
            };
        }
        // Normalize the subnormal with integer ops (musl multiplies by 2^63,
        // which LLVM may speculate for large x and so raise OVERFLOW).
        let s = m.leading_zeros() as i32 - 11;
        m <<= s;
        e = 1 - s;
    }
    Num {
        m: ((m & ((1u64 << 52) - 1)) | (1u64 << 52)) << 1,
        e: e - 0x3ff - 52 - 1,
        sign,
    }
}

/// Correctly rounded `x * y + z` without hardware FMA (musl's algorithm):
/// the product and sum are formed exactly in 128-bit integer arithmetic and
/// rounded once. Raises no spurious floating-point exceptions.
pub(crate) fn fma_soft(x: f64, y: f64, z: f64) -> f64 {
    let nx = normalize(x);
    let ny = normalize(y);
    let nz = normalize(z);

    if nx.e >= ZEROINFNAN || ny.e >= ZEROINFNAN {
        if z.is_nan() && !x.is_nan() && !y.is_nan() {
            // As hardware FMA: a quiet NaN z gives NaN without INVALID even
            // for 0 * inf (z + z still signals for a signaling NaN).
            return z + z;
        }
        return x * y + z;
    }
    if nz.e >= ZEROINFNAN {
        if nz.e > ZEROINFNAN {
            // z == +-0 with x, y finite and nonzero: the exact product is
            // nonzero, so the result is x * y rounded once, keeping its sign
            // even if it underflows to zero. (musl's `x * y + z` returns +0
            // when a negative product underflows to -0.)
            return x * y;
        }
        // z is inf (the result) or NaN (returned quieted).
        return z + z;
    }

    // r = x * y (exact, 128 bits).
    let prod = (nx.m as u128) * (ny.m as u128);
    let mut rhi = (prod >> 64) as u64;
    let mut rlo = prod as u64;
    let (zhi, zlo): (u64, u64);

    // Align exponents.
    let mut e = nx.e + ny.e;
    let mut d = nz.e - e;
    if d > 0 {
        if d < 64 {
            zlo = nz.m << d;
            zhi = nz.m >> (64 - d);
        } else {
            zlo = 0;
            zhi = nz.m;
            e = nz.e - 64;
            d -= 64;
            if d == 0 {
            } else if d < 64 {
                rlo = (rhi << (64 - d)) | (rlo >> d) | ((rlo << (64 - d)) != 0) as u64;
                rhi >>= d;
            } else {
                rlo = 1;
                rhi = 0;
            }
        }
    } else {
        zhi = 0;
        d = -d;
        zlo = if d == 0 {
            nz.m
        } else if d < 64 {
            (nz.m >> d) | ((nz.m << (64 - d)) != 0) as u64
        } else {
            1
        };
    }

    // Add or subtract.
    let mut sign = nx.sign ^ ny.sign;
    let samesign = sign == nz.sign;
    let mut nonzero = true;
    if samesign {
        let (lo, carry) = rlo.overflowing_add(zlo);
        rlo = lo;
        rhi = rhi.wrapping_add(zhi).wrapping_add(carry as u64);
    } else {
        let (lo, borrow) = rlo.overflowing_sub(zlo);
        rlo = lo;
        rhi = rhi.wrapping_sub(zhi).wrapping_sub(borrow as u64);
        if (rhi >> 63) != 0 {
            rlo = rlo.wrapping_neg();
            rhi = rhi.wrapping_neg().wrapping_sub((rlo != 0) as u64);
            sign = !sign;
        }
        nonzero = rhi != 0;
    }

    // Put the top 63 bits of the result in rhi (lowest bit sticky).
    if nonzero {
        e += 64;
        d = rhi.leading_zeros() as i32 - 1;
        // d > 0 here.
        rhi = (rhi << d) | (rlo >> (64 - d)) | ((rlo << d) != 0) as u64;
    } else if rlo != 0 {
        d = rlo.leading_zeros() as i32 - 1;
        rhi = if d < 0 {
            (rlo >> 1) | (rlo & 1)
        } else {
            rlo << d
        };
    } else {
        // Exact +-0: let the FPU pick the sign of zero for the rounding mode.
        return x * y + z;
    }
    e -= d;

    // Convert: |i| is in [2^62, 2^63), and the i64 -> f64 conversion is the
    // single rounding unless the result is subnormal.
    let mut i = rhi as i64;
    if e < -1022 - 62 {
        // Subnormal before rounding: pre-round so that the final scaling is
        // the only rounding step.
        if e == -1022 - 63 {
            // 52 result bits: add a top bit so the conversion rounds at the
            // right position, then remove it again (exactly).
            // One subnormal unit is 2^11 here. The integer conversion below
            // raises INEXACT but its subsequent scaling is exact. Raise the
            // accompanying UNDERFLOW when the full-precision result is tiny.
            // x86 detects tininess after rounding to an unbounded exponent.
            if rhi & 0x7ff != 0 {
                let signed = if sign { -i } else { i };
                if !cfg!(any(target_arch = "x86", target_arch = "x86_64"))
                    || (signed as f64).abs() < 9_223_372_036_854_775_808.0
                {
                    super::utils::raise_underflow();
                }
            }
            let c = if sign {
                -9_223_372_036_854_775_808.0
            } else {
                9_223_372_036_854_775_808.0
            };
            i = ((rhi >> 1) | (rhi & 1) | (1u64 << 62)) as i64;
            if sign {
                i = -i;
            }
            let r = 2.0 * (i as f64) - c;
            return scalbn_internal(r, e);
        }
        // At most 51 result bits: keep 53 with a sticky bit below the
        // rounding position, so the conversion is exact.
        i = (((rhi >> 10) | ((rhi << 54) != 0) as u64) << 10) as i64;
    }
    if sign {
        i = -i;
    }
    scalbn_internal(i as f64, e)
}

/// x * y + z with a single rounding.
#[inline(always)]
pub fn fma(a: f64, b: f64, c: f64) -> f64 {
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2"),
        target_arch = "aarch64"
    ))]
    if super::fma_available() {
        // SAFETY: fma_available() checked that the CPU supports FMA.
        return unsafe { super::arch::fma_hw_with_flags(a, b, c) };
    }
    fma_soft(a, b, c)
}
