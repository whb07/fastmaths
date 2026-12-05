//! sqrt(x) implementation.
//!
//! Uses the square-root instruction on x86 with SSE2 and on AArch64, including
//! IEEE 754 special cases and flags. On wasm32 with SIMD enabled it uses the
//! vector square-root instruction. Other targets use a Newton estimate and an
//! exact integer correction for round to nearest.

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[inline(always)]
fn sqrt_hw(mut x: f64) -> f64 {
    // SAFETY: scalar square root is available with SSE2. AVX builds use
    // its VEX encoding. Neither form suppresses the exception flags.
    unsafe {
        #[cfg(target_feature = "avx")]
        core::arch::asm!(
            "vsqrtsd {x}, {x}, {x}",
            x = inout(xmm_reg) x,
            options(nomem, nostack),
        );
        #[cfg(not(target_feature = "avx"))]
        core::arch::asm!(
            "sqrtsd {x}, {x}",
            x = inout(xmm_reg) x,
            options(nomem, nostack),
        );
    }
    x
}

#[cfg(target_arch = "aarch64")]
#[inline(always)]
fn sqrt_hw(x: f64) -> f64 {
    let r: f64;
    // SAFETY: FSQRT only reads and writes the given FP registers (and FPSR).
    unsafe {
        core::arch::asm!(
            "fsqrt {r:d}, {x:d}",
            r = lateout(vreg) r,
            x = in(vreg) x,
            options(nomem, nostack)
        );
    }
    r
}

#[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
#[inline(always)]
fn sqrt_hw(x: f64) -> f64 {
    use core::arch::wasm32::{f64x2_extract_lane, f64x2_splat, f64x2_sqrt};
    f64x2_extract_lane::<0>(f64x2_sqrt(f64x2_splat(x)))
}

#[cfg(not(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2"),
    target_arch = "aarch64",
    all(target_arch = "wasm32", target_feature = "simd128"),
)))]
#[inline(always)]
fn sqrt_hw(x: f64) -> f64 {
    sqrt_portable(x)
}

/// Square root, correctly rounded.
#[inline]
pub fn sqrt(x: f64) -> f64 {
    sqrt_hw(x)
}

/// Correctly rounded (to nearest) sqrt for targets without a sqrt
/// instruction wrapper. Raises INVALID for x < 0. The estimate can raise
/// INEXACT for exact squares. WebAssembly exposes no exception flags.
#[cfg_attr(
    any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2"),
        target_arch = "aarch64",
        all(target_arch = "wasm32", target_feature = "simd128"),
    ),
    allow(dead_code)
)]
fn sqrt_portable(x: f64) -> f64 {
    let ux = x.to_bits();
    if ux.wrapping_sub(1) >= 0x7ff0_0000_0000_0000 - 1 {
        // +-0, +inf, NaN (quieted), or negative.
        if x == 0.0 || x == f64::INFINITY || x.is_nan() {
            return x + x;
        }
        return super::domain_nan(x);
    }
    // x = m 2^e with m an integer in [2^52, 2^53).
    let mut e = (ux >> 52) as i32;
    let mut m = ux & ((1u64 << 52) - 1);
    if e == 0 {
        let s = m.leading_zeros() as i32 - 11;
        m <<= s;
        e = 1 - s;
    } else {
        m |= 1 << 52;
    }
    let mut e = e - 1075;
    if e & 1 != 0 {
        m <<= 1;
        e -= 1;
    }
    // sqrt(x) = sqrt(n) 2^((e - 52) / 2) with n = m 2^52 in [2^104, 2^106),
    // so r = floor(sqrt(n)) has 53 bits. r comes from a Newton estimate of
    // sqrt(m) 2^26 (within a few units), made exact with integer squares.
    let n = (m as u128) << 52;
    let mf = m as f64;
    let [slope, intercept] = SQRT_SEED[((m >> 48) - 16) as usize];
    let mut y = mf * slope + intercept;
    for _ in 0..2 {
        y = 0.5 * (y + mf / y);
    }
    let mut r = (y * 67_108_864.0) as u64;
    let mut rem = n as i128 - (u128::from(r) * u128::from(r)) as i128;
    // Updating the residual by consecutive square differences avoids
    // recomputing the wide square while finding the integer floor.
    while rem < 0 {
        r -= 1;
        rem += i128::from(2 * r + 1);
    }
    while rem > i128::from(2 * r) {
        rem -= i128::from(2 * r + 1);
        r += 1;
    }
    // Round up iff n - r^2 > r (sqrt is never exactly halfway); r = 2^53
    // then carries into the exponent, as it should.
    let r = r + u64::from(rem > i128::from(r));
    let k = (e - 52) / 2;
    f64::from_bits((((k + 52 + 1023) as u64) << 52) + (r - (1 << 52)))
}

// Secant lines for sqrt(m) on 48 subintervals of [2^52, 2^54).
// The relative interpolation error is at most 2^-13 by the bound on
// the second derivative. Two Newton steps reduce it below 2^-54
// before floating-point rounding, leaving the integer correction short.
const SQRT_SEED: [[f64; 2]; 48] = {
    const STEP: f64 = 281_474_976_710_656.0; // 2^48
    let mut seed = [[0.0; 2]; 48];
    let mut left_root = 67_108_864.0; // sqrt(2^52)
    let mut i = 0;
    while i < seed.len() {
        let right = (17 + i) as f64 * STEP;
        // Generate the next endpoint's square root at compile time,
        // starting from the previous root. Their ratio is at most sqrt(17/16).
        let mut right_root = left_root;
        let mut j = 0;
        while j < 4 {
            right_root = 0.5 * (right_root + right / right_root);
            j += 1;
        }
        // (sqrt(right) - sqrt(left)) / STEP = 1 / (sqrt(right) + sqrt(left)).
        let slope = 1.0 / (left_root + right_root);
        seed[i] = [slope, left_root - (right - STEP) * slope];
        left_root = right_root;
        i += 1;
    }
    seed
};

#[cfg(test)]
mod tests {
    use super::*;

    fn check_special_cases(f: fn(f64) -> f64, name: &str) {
        let sub = f64::from_bits(1);
        assert!(f(f64::NEG_INFINITY).is_nan(), "{name}(-inf) must be NaN");
        assert!(f(-1.0).is_nan(), "{name}(-1) must be NaN");
        assert!(f(-sub).is_nan(), "{name}(-min subnormal) must be NaN");
        assert!(f(f64::NAN).is_nan(), "{name}(NaN) must be NaN");
        assert_eq!(f(f64::INFINITY), f64::INFINITY, "{name}(+inf)");
        assert_eq!(f(0.0).to_bits(), 0.0f64.to_bits(), "{name}(+0)");
        assert_eq!(f(-0.0).to_bits(), (-0.0f64).to_bits(), "{name}(-0)");
        assert_eq!(f(4.0), 2.0, "{name}(4)");
        // sqrt(2^-1072) = 2^-536 (subnormal input).
        assert_eq!(
            f(f64::from_bits(4)),
            f64::from_bits(487u64 << 52),
            "{name}(2^-1072)"
        );
    }

    #[test]
    fn sqrt_special_cases() {
        check_special_cases(sqrt, "sqrt");
    }

    #[test]
    fn sqrt_portable_special_cases() {
        check_special_cases(sqrt_portable, "sqrt_portable");
    }

    /// Use std's independent square root as a reference on both scalar
    /// and SIMD targets.
    #[test]
    fn sqrt_kernels_match_reference() {
        for bin in 0..=48 {
            let boundary = 1.0 + f64::from(bin) / 16.0;
            for offset in -3..=3 {
                let x = f64::from_bits(boundary.to_bits().wrapping_add_signed(offset));
                assert_eq!(sqrt_portable(x).to_bits(), x.sqrt().to_bits(), "{x:e}");
            }
        }

        let mut s = 0x9e37_79b9_7f4a_7c15u64;
        for i in 0..200_000u64 {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            // Random bit patterns, perfect squares, and their neighbours.
            let x = match i % 3 {
                0 => f64::from_bits(s >> 1),
                1 => {
                    let r = (s >> 38) as f64;
                    r * r
                }
                _ => f64::from_bits(((s >> 1) & !0xff) | (i & 1)),
            };
            if !x.is_finite() {
                continue;
            }
            let expected = x.sqrt().to_bits();
            assert_eq!(
                sqrt_portable(x).to_bits(),
                expected,
                "sqrt_portable({x:e}) [{:#x}]",
                x.to_bits()
            );
            assert_eq!(sqrt(x).to_bits(), expected, "sqrt({x:e})");
        }
    }
}
