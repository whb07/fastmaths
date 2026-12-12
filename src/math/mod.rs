//! Math module re-exports and shared helpers.
//!
//! Algorithms are table-driven and bit-level implementations designed for
//! no_std, with MPFR-generated lookup tables and polynomials. This module
//! provides FMA selection (compile-time where the target guarantees FMA,
//! otherwise a cached run-time check; see `fma_available`) and shared
//! bit-manipulation helpers used across the math routines for tight error
//! control.

#![allow(clippy::excessive_precision)]

/// Calls `$impl::<true>` when hardware FMA may be used (through a
/// `#[target_feature(enable = "fma")]` wrapper on x86) and `$impl::<false>`
/// otherwise.
macro_rules! dispatch_fma {
    ($impl:ident, $fma:ident, $($arg:expr),*) => {{
        #[cfg(any(
            target_arch = "x86_64",
            all(target_arch = "x86", target_feature = "sse2")
        ))]
        if super::fma_available() {
            // SAFETY: fma_available() checked that the CPU supports FMA.
            return unsafe { $fma($($arg),*) };
        }
        #[cfg(target_arch = "aarch64")]
        if super::fma_available() {
            return $impl::<true>($($arg),*);
        }
        $impl::<false>($($arg),*)
    }};
}

/// Defines out-of-line `{soft, fma, hw}` wrappers preserving
/// `#[target_feature(enable = "fma")]` on x86 so `::<true>` callees do not
/// mix VEX FMA inline assembly with legacy SSE2 in generic builds.
macro_rules! fma_out_of_line {
    ($($(#[$attr:meta])* fn $dispatch:ident($($arg:ident: $ty:ty),*) -> $ret:ty = $body:ident;)*) => {
        $(
            #[inline(always)]
            fn $dispatch<const HW: bool>($($arg: $ty),*) -> $ret {
                $(#[$attr])*
                #[inline(never)]
                fn soft($($arg: $ty),*) -> $ret {
                    $body::<false>($($arg),*)
                }
                #[cfg(any(
                    target_arch = "x86_64",
                    all(target_arch = "x86", target_feature = "sse2")
                ))]
                $(#[$attr])*
                #[inline(never)]
                #[target_feature(enable = "fma")]
                unsafe fn fma($($arg: $ty),*) -> $ret {
                    $body::<true>($($arg),*)
                }
                #[cfg(target_arch = "aarch64")]
                $(#[$attr])*
                #[inline(never)]
                fn hw($($arg: $ty),*) -> $ret {
                    $body::<true>($($arg),*)
                }
                if HW {
                    #[cfg(any(
                        target_arch = "x86_64",
                        all(target_arch = "x86", target_feature = "sse2")
                    ))]
                    // SAFETY: HW is true only when FMA is available.
                    return unsafe { fma($($arg),*) };
                    #[cfg(target_arch = "aarch64")]
                    return hw($($arg),*);
                }
                soft($($arg),*)
            }
        )*
    };
}

mod acos;
mod acosh;
mod arc_precision;
mod arch;
mod asin;
mod asinh;
mod atan;
mod atan2;
mod atanh;
mod atanh_data;
mod bessel;
mod bessel_data;
mod cbrt;
mod classify;
mod copysign;
mod cos;
mod cosh;
mod erf;
mod erf_data;
mod erfc_data;
mod exp;
mod exp10;
mod exp2;
mod exp_precision;
mod expm1;
#[cfg(any(feature = "f80", feature = "f128"))]
mod ext;
#[cfg(feature = "f128")]
pub mod f128;
pub mod f32;
#[cfg(feature = "f80")]
pub mod f80;
mod fdim;
mod fixed;
mod fma;
mod fmax;
mod fmin;
mod fmod;
mod gamma;
mod gamma_data;
mod gamma_precision;
mod hypot;
mod ilogb;
mod invtrig_data;
mod log;
mod log10;
mod log1p;
mod log2;
mod log_precision;
mod logb;
mod modf;
mod nextafter;
mod pow;
mod remainder;
mod remquo;
mod rounding;
mod scaling;
mod sin;
mod sinh;
mod sqrt;
mod tan;
mod tanh;
mod trig;
mod trig_data;
mod triple_double;
mod utils;

pub use acos::acos;
pub use acosh::acosh;
pub use asin::asin;
pub use asinh::asinh;
pub use atan::atan;
pub use atan2::atan2;
pub use atanh::atanh;
pub use bessel::{j0, j1, jn, y0, y1, yn};
pub use cbrt::cbrt;
pub use classify::{
    FP_INFINITE, FP_NAN, FP_NORMAL, FP_SUBNORMAL, FP_ZERO, fpclassify, isfinite, isinf, isnan,
    signbit,
};
pub use copysign::{copysign, fabs};
pub use cos::cos;
pub use cosh::cosh;
pub use erf::{erf, erfc};
pub use exp::exp;
pub use exp2::exp2;
pub use exp10::exp10;
pub use expm1::expm1;
pub use fdim::fdim;
pub use fma::fma;
pub use fmax::fmax;
pub use fmin::fmin;
pub use fmod::fmod;
pub use gamma::{lgamma, lgamma_r, tgamma};
pub use hypot::hypot;
pub use ilogb::{FP_ILOGB0, FP_ILOGBNAN, ilogb};
pub use log::ln;
pub use log1p::log1p;
pub use log2::log2;
pub use log10::log10;
pub use logb::logb;
pub use modf::modf;
pub use nextafter::nextafter;
pub use pow::pow;
pub use remainder::remainder;
pub use remquo::remquo;
pub use rounding::{ceil, floor, llrint, llround, lrint, lround, nearbyint, rint, round, trunc};
pub use scaling::{frexp, ldexp, scalbln, scalbn};
pub use sin::sin;
pub use sinh::sinh;
pub use sqrt::sqrt;
pub use tan::tan;
pub use tanh::tanh;
pub use trig::sincos;
pub(crate) use utils::{
    LN2_HI, LN2_LO, PI_HI, PI_LO, PIO2_HI, PIO2_LO, domain_nan, domain_nan2, fasttwosum, fma_t,
    mla, mul_err, overflow, residual, roundeven_finite, two_sum, underflow,
};

// For tests: the rounding-mode reader and the bit-level nearbyint, which
// x86 builds reach only without SSE4.1.
#[cfg(all(
    test,
    any(target_os = "linux", target_os = "macos"),
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
pub(crate) use arch::{Rounding, rounding_mode};
#[cfg(all(
    test,
    any(target_os = "linux", target_os = "macos"),
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
pub(crate) use rounding::nearbyint_bits;

// ========= bit helpers =========

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2"),
    target_arch = "aarch64"
))]
use arch::fma_hw;

/// Whether hardware FMA may be used.
///
/// A compile-time constant when the target guarantees FMA (aarch64, or x86
/// built with the `fma` target feature, e.g. `-C target-cpu=native` or
/// `x86-64-v3`). On other x86 builds with SSE2 it is detected at run time
/// (once), so a generic build never executes FMA instructions on CPUs without
/// them. The `soft-fma` feature forces the software paths. Other targets have
/// no hardware FMA path, so there is nothing to ask.
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2"),
    target_arch = "aarch64"
))]
#[inline(always)]
fn fma_available() -> bool {
    #[cfg(target_arch = "aarch64")]
    {
        !cfg!(feature = "soft-fma")
    }
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2")
    ))]
    {
        !cfg!(feature = "soft-fma") && (cfg!(target_feature = "fma") || arch::fma_detected())
    }
}

/// Whether x is a signaling NaN (quiet bit clear).
#[inline(always)]
fn is_snan(x: f64) -> bool {
    let u = x.to_bits();
    (u & 0x7fff_ffff_ffff_ffff) > 0x7ff0_0000_0000_0000 && u & (1 << 51) == 0
}

#[inline(always)]
fn is_nan_bits(u: u64) -> bool {
    (u & 0x7fff_ffff_ffff_ffffu64) > 0x7ff0_0000_0000_0000u64
}
#[inline(always)]
fn is_inf_bits(u: u64) -> bool {
    (u & 0x7fff_ffff_ffff_ffffu64) == 0x7ff0_0000_0000_0000u64
}

/// Bits of `x * 2^54` for a nonzero subnormal `x` given as bits `ux`,
/// computed with integer operations (the result is exact and normal).
///
/// Use this instead of a floating-point `x * 2^54` in "normalize the
/// subnormal" branches: LLVM treats FP arithmetic as side-effect free and may
/// evaluate that multiply speculatively for every input, which raises a
/// spurious OVERFLOW for |x| > 2^970.
#[inline(always)]
pub(crate) fn subnormal_times_2p54_bits(ux: u64) -> u64 {
    const SIGN: u64 = 1u64 << 63;
    const MANT: u64 = (1u64 << 52) - 1;
    let ax = ux & !SIGN;
    debug_assert!(ax != 0 && ax <= MANT);
    // Shift the leading bit up to the implicit-bit position (bit 52). The
    // value ax * 2^-1074 * 2^54 is then (m / 2^52) * 2^(-968 - s).
    let s = ax.leading_zeros() - 11;
    let m = ax << s;
    (ux & SIGN) | (m & MANT) | (((55 - s) as u64) << 52)
}

/// Test helper: reads the floating-point status flags raised by a closure.
#[cfg(all(test, any(target_arch = "x86_64", target_arch = "aarch64")))]
pub(crate) mod test_fenv {
    use core::arch::asm;

    #[cfg(target_arch = "x86_64")]
    pub(crate) const INVALID: u32 = 1 << 0;
    #[cfg(target_arch = "x86_64")]
    pub(crate) const DIVBYZERO: u32 = 1 << 2;
    #[cfg(target_arch = "x86_64")]
    pub(crate) const OVERFLOW: u32 = 1 << 3;
    #[cfg(target_arch = "x86_64")]
    pub(crate) const UNDERFLOW: u32 = 1 << 4;
    #[cfg(target_arch = "x86_64")]
    pub(crate) const INEXACT: u32 = 1 << 5;

    #[cfg(target_arch = "aarch64")]
    pub(crate) const INVALID: u32 = 1 << 0;
    #[cfg(target_arch = "aarch64")]
    pub(crate) const DIVBYZERO: u32 = 1 << 1;
    #[cfg(target_arch = "aarch64")]
    pub(crate) const OVERFLOW: u32 = 1 << 2;
    #[cfg(target_arch = "aarch64")]
    pub(crate) const UNDERFLOW: u32 = 1 << 3;
    #[cfg(target_arch = "aarch64")]
    pub(crate) const INEXACT: u32 = 1 << 4;

    /// IEEE exception flags in MXCSR/FPSR: IE, ZE, OE, UE, PE. DE is excluded,
    /// since it is an x86-only "denormal operand" flag, not an IEEE exception.
    const IEEE_FLAGS: u32 = INVALID | DIVBYZERO | OVERFLOW | UNDERFLOW | INEXACT;
    #[cfg(target_arch = "x86_64")]
    const STATUS_MASK: u32 = 0x3f;
    #[cfg(target_arch = "aarch64")]
    const STATUS_MASK: u32 = 0x9f; // Also clear the input-denormal flag.

    #[cfg(target_arch = "x86_64")]
    fn read_status() -> u32 {
        let mut v: u32 = 0;
        // SAFETY: stmxcsr writes 4 bytes to a valid, aligned u32.
        unsafe { asm!("stmxcsr [{}]", in(reg) &mut v, options(nostack)) };
        v
    }

    #[cfg(target_arch = "x86_64")]
    fn write_status(v: u32) {
        // SAFETY: ldmxcsr reads 4 bytes from a valid u32; only status bits change.
        unsafe { asm!("ldmxcsr [{}]", in(reg) &v, options(nostack)) };
    }

    #[cfg(target_arch = "aarch64")]
    fn read_status() -> u32 {
        let status: u64;
        // SAFETY: MRS reads FPSR into a general-purpose register.
        unsafe { asm!("mrs {}, fpsr", out(reg) status, options(nostack)) };
        status as u32
    }

    #[cfg(target_arch = "aarch64")]
    fn write_status(status: u32) {
        // SAFETY: the value comes from FPSR with only status bits changed.
        unsafe { asm!("msr fpsr, {}", in(reg) u64::from(status), options(nostack)) };
    }

    /// Runs `f` with cleared status flags; returns its result and the IEEE
    /// exception flags it raised. Pass inputs through `black_box` inside `f`.
    pub(crate) fn with_ieee_flags<T>(f: impl FnOnce() -> T) -> (T, u32) {
        let saved = read_status();
        write_status(saved & !STATUS_MASK);
        let r = core::hint::black_box(f());
        let raised = read_status() & IEEE_FLAGS;
        write_status(saved);
        (r, raised)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    #[test]
    fn hardware_exceptions_are_observable_with_unused_results() {
        use core::hint::black_box;
        use test_fenv::{DIVBYZERO, INEXACT, INVALID, OVERFLOW, with_ieee_flags};

        let ((), flags) = with_ieee_flags(|| {
            let _ = sqrt(black_box(-1.0));
        });
        assert_eq!(flags, INVALID, "sqrt must raise INVALID");

        let ((), flags) = with_ieee_flags(|| {
            let _ = acos(black_box(2.0));
        });
        assert_eq!(flags, INVALID, "acos(2) must raise INVALID");

        let ((), flags) = with_ieee_flags(|| {
            let _ = fmod(black_box(1.0), black_box(0.0));
        });
        assert_eq!(flags, INVALID, "fmod(1, 0) must raise INVALID");

        let ((), flags) = with_ieee_flags(|| {
            let _ = ln(black_box(0.0));
        });
        assert_eq!(flags, DIVBYZERO, "ln(0) must raise DIVBYZERO");

        if fma_available() {
            let ((), flags) = with_ieee_flags(|| {
                let _ = fma(black_box(f64::MAX), 2.0, 0.0);
            });
            assert_eq!(
                flags,
                OVERFLOW | INEXACT,
                "fma must raise OVERFLOW and INEXACT"
            );
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn atanh_and_erfc_extreme_inputs_raise_expected_flags() {
        use core::hint::black_box;
        use test_fenv::{DIVBYZERO, INEXACT, INVALID, UNDERFLOW, with_ieee_flags};

        for x in [f64::MAX, -f64::MAX, f64::INFINITY, f64::NEG_INFINITY] {
            let (result, flags) = with_ieee_flags(|| atanh(black_box(x)));
            assert!(result.is_nan(), "atanh({x:e}) = {result:e}");
            assert_eq!(flags, INVALID, "atanh({x:e})");
        }
        for x in [-1.0, 1.0] {
            let (result, flags) = with_ieee_flags(|| atanh(black_box(x)));
            assert_eq!(result, copysign(f64::INFINITY, x));
            assert_eq!(flags, DIVBYZERO, "atanh({x})");
        }
        for (x, expected, expected_flags) in [
            (f64::MAX, 0.0, UNDERFLOW | INEXACT),
            (-f64::MAX, 2.0, INEXACT),
            (f64::INFINITY, 0.0, 0),
            (f64::NEG_INFINITY, 2.0, 0),
        ] {
            let (result, flags) = with_ieee_flags(|| erfc(black_box(x)));
            assert_eq!(result, expected, "erfc({x:e})");
            assert_eq!(flags, expected_flags, "erfc({x:e})");
        }
        for f in [atanh as fn(f64) -> f64, erfc] {
            let snan = f64::from_bits(0x7ff0_0000_0000_0123);
            let (result, flags) = with_ieee_flags(|| f(black_box(snan)));
            assert_eq!(result.to_bits(), 0x7ff8_0000_0000_0123);
            assert_eq!(flags, INVALID);
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn log1p_and_hypot_raise_underflow_for_inexact_subnormals() {
        use core::hint::black_box;
        use test_fenv::{INEXACT, UNDERFLOW, with_ieee_flags};

        const UNDERFLOW_AND_INEXACT: u32 = UNDERFLOW | INEXACT;
        let tiny = f64::from_bits(1);
        let (result, flags) = with_ieee_flags(|| log1p(black_box(tiny)));
        assert_eq!(result.to_bits(), 1);
        assert_eq!(flags, UNDERFLOW_AND_INEXACT);

        let (result, flags) = with_ieee_flags(|| hypot(black_box(tiny), black_box(tiny)));
        assert_eq!(result.to_bits(), 1);
        assert_eq!(flags, UNDERFLOW_AND_INEXACT);
    }

    /// A flag is spurious if the result rules it out: OVERFLOW with a finite
    /// result, UNDERFLOW with a normal one, INVALID without a NaN, or
    /// DIVBYZERO with a finite result. Run in release mode too (the MPFR loop
    /// script does): there LLVM may speculate FP operations out of branches,
    /// which is how several of these flags arose.
    #[cfg(target_arch = "x86_64")]
    #[test]
    fn no_spurious_fp_exceptions() {
        use crate::math as m;
        use core::hint::black_box;
        use test_fenv::{
            DIVBYZERO as DIVZ, INEXACT, INVALID as INV, OVERFLOW as OVF, UNDERFLOW as UNF,
            with_ieee_flags,
        };

        fn check(name: &str, args: core::fmt::Arguments, r: f64, flags: u32) {
            let bad = (flags & OVF != 0 && r.is_finite())
                || (flags & UNF != 0 && r.is_finite() && r.abs() >= f64::MIN_POSITIVE)
                || (flags & INV != 0 && !r.is_nan())
                || (flags & DIVZ != 0 && r.is_finite());
            assert!(
                !bad,
                "{name}({args}) = {r:e} raised spurious flags {flags:#08b}"
            );
        }

        let sub = f64::from_bits(1);
        // Regression inputs (each raised a spurious flag before), then
        // pseudo-random finite inputs across the whole range.
        let mut xs = [0.0f64; 4096];
        let fixed = [
            sub,
            -sub,
            2.2e-308,
            5.0e-309,
            f64::MAX,
            -f64::MAX,
            1e300,
            -1e300,
            1e292,
            0.5,
            -170.5,
            -170.7827739117966,
            -178.02,
            -175.37,
            -2.0129094928535133e15,
            710.0,
            -306.74922328436054,
            1.0,
            -1.0,
        ];
        xs[..fixed.len()].copy_from_slice(&fixed);
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        for x in xs.iter_mut().skip(fixed.len()) {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            // Finite, either sign; quiet-NaN/inf patterns are mapped to finite.
            *x = f64::from_bits(state & 0xffef_ffff_ffff_ffff);
        }

        type Unary = fn(f64) -> f64;
        type Binary = fn(f64, f64) -> f64;
        let unary: [(&str, Unary); 28] = [
            ("exp", m::exp),
            ("exp2", m::exp2),
            ("exp10", m::exp10),
            ("expm1", m::expm1),
            ("ln", m::ln),
            ("log2", m::log2),
            ("log10", m::log10),
            ("log1p", m::log1p),
            ("sin", m::sin),
            ("cos", m::cos),
            ("tan", m::tan),
            ("asin", m::asin),
            ("acos", m::acos),
            ("atan", m::atan),
            ("sinh", m::sinh),
            ("cosh", m::cosh),
            ("tanh", m::tanh),
            ("asinh", m::asinh),
            ("acosh", m::acosh),
            ("atanh", m::atanh),
            ("cbrt", m::cbrt),
            ("sqrt", m::sqrt),
            ("erf", m::erf),
            ("erfc", m::erfc),
            ("tgamma", m::tgamma),
            ("lgamma", m::lgamma),
            ("nearbyint", m::nearbyint),
            ("logb", m::logb),
        ];
        for (name, f) in unary {
            for &x in &xs {
                let (r, flags) = with_ieee_flags(|| f(black_box(x)));
                check(name, format_args!("{x:e}"), r, flags);
            }
        }
        let binary: [(&str, Binary); 5] = [
            ("pow", m::pow),
            ("atan2", m::atan2),
            ("hypot", m::hypot),
            ("fmod", m::fmod),
            ("remainder", m::remainder),
        ];
        for (name, f) in binary {
            for (i, &x) in xs.iter().enumerate() {
                let y = xs[(i * 7 + 3) % xs.len()];
                for (a, b) in [
                    (x, y),
                    (y, x),
                    (x, 1.0 + (i % 5) as f64),
                    (0.5, x),
                    (-x, 3.0),
                ] {
                    let (r, flags) = with_ieee_flags(|| f(black_box(a), black_box(b)));
                    check(name, format_args!("{a:e}, {b:e}"), r, flags);
                }
            }
        }

        // Exact operations must not raise INEXACT either.
        for &x in &xs {
            let (r, flags) = with_ieee_flags(|| m::nearbyint(black_box(x)));
            assert_eq!(
                flags & INEXACT,
                0,
                "nearbyint({x:e}) = {r:e} raised INEXACT"
            );
            if x.abs() < 9.0e18 {
                let (q, flags) = with_ieee_flags(|| m::lround(black_box(x)));
                assert_eq!(flags & INEXACT, 0, "lround({x:e}) = {q} raised INEXACT");
            }
        }
        let (r, flags) = with_ieee_flags(|| m::remainder(black_box(0.0), black_box(sub)));
        assert_eq!(
            flags, 0,
            "remainder(0, 2^-1074) = {r:e} raised {flags:#08b}"
        );
    }

    #[test]
    fn subnormal_times_2p54_bits_matches_multiply() {
        let two54 = f64::from_bits(0x4350_0000_0000_0000);
        let mut bits = 1u64;
        while bits < (1u64 << 52) {
            for b in [
                bits,
                bits | 1,
                bits.wrapping_mul(0x9e37_79b9) & ((1 << 52) - 1),
            ] {
                if b == 0 {
                    continue;
                }
                for sign in [0, 1u64 << 63] {
                    let x = f64::from_bits(b | sign);
                    assert_eq!(
                        subnormal_times_2p54_bits(b | sign),
                        (x * two54).to_bits(),
                        "{x:e}"
                    );
                }
            }
            bits <<= 1;
        }
    }
}
