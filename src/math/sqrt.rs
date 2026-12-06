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

/// Correctly rounded `sqrt` in pure integer arithmetic for targets without a
/// hardware square-root instruction wrapper. Honors the active rounding mode
/// (where readable), raises `INVALID` for `x < 0`, raises `INEXACT` only for
/// non-square inputs, and raises no flags for exact squares.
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
    use super::arch::{HAS_ROUNDING_MODE, Rounding, rounding_mode};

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
    // so r = floor(sqrt(n)) is a 53-bit integer in [2^52, 2^53). Compute r
    // purely in integer arithmetic so exact squares never raise INEXACT.
    let n = (m as u128) << 52;
    let m10 = m << 10; // [2^62, 2^64), fits in u64.
    let mut s = (1u64 << 31) + ((m - (1u64 << 52)) >> 23);
    s = (s + m10 / s) >> 1;
    s = (s + m10 / s) >> 1;
    s = (s + m10 / s) >> 1;
    let mut r = s << 21;
    r = ((u128::from(r) + n / u128::from(r)) >> 1) as u64;

    let mut rem = n as i128 - (u128::from(r) * u128::from(r)) as i128;
    while rem < 0 {
        r -= 1;
        rem += i128::from(2 * r + 1);
    }
    while rem > i128::from(2 * r) {
        rem -= i128::from(2 * r + 1);
        r += 1;
    }

    let k = (e - 52) / 2;
    if rem == 0 {
        return f64::from_bits((((k + 52 + 1023) as u64) << 52) + (r - (1 << 52)));
    }
    if HAS_ROUNDING_MODE {
        super::utils::raise_inexact();
    }
    // Non-square positive root lies strictly between r and r + 1 (never a tie).
    let round_up = match rounding_mode() {
        Rounding::Nearest => rem > i128::from(r),
        Rounding::Up => true,
        Rounding::Down | Rounding::TowardZero => false,
    };
    let r = r + u64::from(round_up);
    f64::from_bits((((k + 52 + 1023) as u64) << 52) + (r - (1 << 52)))
}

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

    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn sqrt_portable_all_rounding_modes_and_flags() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;

        #[cfg(target_arch = "x86_64")]
        const MODES: [i32; 4] = [0x000, 0x400, 0x800, 0xc00];
        #[cfg(target_arch = "aarch64")]
        const MODES: [i32; 4] = [0x0000_0000, 0x0080_0000, 0x0040_0000, 0x00c0_0000];
        #[cfg(target_arch = "x86_64")]
        const INEXACT: u32 = 1 << 5;
        #[cfg(target_arch = "aarch64")]
        const INEXACT: u32 = 1 << 4;
        unsafe extern "C" {
            fn fesetround(round: i32) -> i32;
        }

        let exact_squares = [
            0.0,
            -0.0,
            f64::from_bits(1), // 2^-1074 = (2^-537)^2
            f64::from_bits(4), // 2^-1072 = (2^-536)^2
            1.0,
            4.0,
            9.0,
            (1.0 + 2f64.powi(-26)) * (1.0 + 2f64.powi(-26)),
            2f64.powi(1022),
        ];
        let inexact_inputs = [
            f64::from_bits(2),
            f64::from_bits(3),
            f64::from_bits(5),
            f64::MIN_POSITIVE.next_up(),
            2.0,
            3.0,
            5.0,
            f64::MAX,
        ];
        let mut s = 0x243f_6a88_85a3_08d3u64;
        let mut random = std::vec::Vec::with_capacity(2000);
        for _ in 0..2000 {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            let x = f64::from_bits(s & 0x7fef_ffff_ffff_ffff);
            if x.is_finite() {
                random.push(x);
            }
        }

        for mode in MODES {
            unsafe { fesetround(mode) };
            for &x in &exact_squares {
                let (got, flags) = with_ieee_flags(|| sqrt_portable(black_box(x)));
                let expected = sqrt_hw(black_box(x));
                assert_eq!(
                    got.to_bits(),
                    expected.to_bits(),
                    "sqrt_portable exact({x:e}) mode {mode:#x}"
                );
                assert_eq!(flags, 0, "sqrt_portable exact({x:e}) mode {mode:#x} flags");
            }
            for &x in &inexact_inputs {
                let (got, flags) = with_ieee_flags(|| sqrt_portable(black_box(x)));
                let (expected, hw_flags) = with_ieee_flags(|| sqrt_hw(black_box(x)));
                assert_eq!(
                    got.to_bits(),
                    expected.to_bits(),
                    "sqrt_portable inexact({x:e}) mode {mode:#x}"
                );
                assert_eq!(
                    flags, INEXACT,
                    "sqrt_portable inexact({x:e}) mode {mode:#x} flags (hw {hw_flags:#x})"
                );
            }
            for &x in &random {
                let got = sqrt_portable(black_box(x));
                let expected = sqrt_hw(black_box(x));
                assert_eq!(
                    got.to_bits(),
                    expected.to_bits(),
                    "sqrt_portable rand({x:e}) mode {mode:#x}"
                );
            }
            unsafe { fesetround(MODES[0]) };
        }
    }
}
