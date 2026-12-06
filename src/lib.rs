//! Fast, accurate `f64` math for `no_std`: a self-contained replacement for
//! the C library's `libm` (it never calls the system `libm`), aiming at
//! glibc's behaviour (NaNs, signed zeros, infinities, subnormals, huge
//! arguments, rounding modes, exception flags) and speed.
//!
//! The functions mirror the C `libm` names (`exp`, `sin`, `pow`, `fma`,
//! `frexp`, `fpclassify`, ...) except that C's natural logarithm `log` is
//! [`ln`]. Out parameters become return values: `frexp(x)` returns
//! `(mantissa, exponent)`, `modf(x)` `(fractional, integral)`, `remquo(x,
//! y)` `(remainder, quotient bits)`, `sincos(x)` `(sin, cos)`.
//!
//! The MPFR tests target error below 1 ULP in all four rounding modes.
//! The directed-mode tests for `sin`, `cos`, `tan`, and both outputs of
//! `sincos` use a 0.6 ULP bound. Their last bit can depend on the mode.
//! The exact operations and correctly rounded functions (including
//! `sqrt`, `cbrt`, and `fma`) are checked bit for bit.
//!
//! Features: `soft-fma` forces the software (non-FMA) code paths; by
//! default hardware FMA is used where the target guarantees it or the CPU
//! is detected to have it at run time. `mpfr` is for the test suite only
//! (MPFR reference values).

#![no_std]
#![warn(missing_docs)]

#[cfg(test)]
extern crate std;

mod math;
#[cfg(all(test, feature = "mpfr"))]
#[path = "../tests/support/mpfr.rs"]
mod mpfr;
#[cfg(all(
    test,
    target_os = "linux",
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
#[path = "../tests/support/rounding.rs"]
mod test_rounding;
#[cfg(test)]
mod worst_cases;

pub use self::math::*;

#[cfg(test)]
mod tests {
    #[cfg(feature = "mpfr")]
    mod boundaries;
    use crate as fastmaths;
    #[cfg(feature = "mpfr")]
    use crate::mpfr::{PREC as MPFR_PREC, Reference};
    #[cfg(not(target_family = "wasm"))]
    use libloading::Library;
    #[cfg(feature = "mpfr")]
    use rug::{
        Float,
        float::Round,
        ops::{Pow, PowAssignRound},
    };
    #[cfg(feature = "mpfr")]
    type ApproxRef = Reference;
    #[cfg(not(feature = "mpfr"))]
    type ApproxRef = f64;
    use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, FRAC_PI_6, PI, TAU};
    use std::format;
    #[cfg(all(not(feature = "mpfr"), not(target_family = "wasm")))]
    use std::path::Path;
    use std::string::String;
    #[cfg(all(not(feature = "mpfr"), not(target_family = "wasm")))]
    use std::sync::OnceLock;
    use std::vec;
    use std::vec::Vec;

    const MAX_ULP_TOL: f64 = 1.0;
    // With MPFR this bounds the true error (see mpfr::Reference). Without it
    // the reference is the system libm, and glibc's sinh/asinh/acosh are
    // themselves up to ~1.6 ULP off, so allow 2 representable steps there.
    #[cfg(feature = "mpfr")]
    const DERIVED_ULP_TOL: f64 = 1.0;
    #[cfg(not(feature = "mpfr"))]
    const DERIVED_ULP_TOL: f64 = 2.0;
    const PROPTEST_ULP_TOL: f64 = 1.0;
    const COMPOSED_ULP_TOL: f64 = 4.0;
    #[cfg(feature = "mpfr")]
    const TANH_ULP_TOL: f64 = 1.0;
    #[cfg(not(feature = "mpfr"))]
    const TANH_ULP_TOL: f64 = 3.0;
    #[cfg(feature = "mpfr")]
    const ATANH_ULP_TOL: f64 = 1.0;
    #[cfg(not(feature = "mpfr"))]
    const ATANH_ULP_TOL: f64 = 2.0;
    const ROUNDTRIP_EXP_MIN_ABS: f64 = 0.5;

    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    use crate::test_rounding::*;

    fn ulp_size(x: f64) -> f64 {
        if x == 0.0 {
            return f64::from_bits(1);
        }
        if x.is_nan() || x.is_infinite() {
            return f64::NAN;
        }
        let next = if x.is_sign_negative() {
            x.next_down()
        } else {
            x.next_up()
        };
        (next - x).abs()
    }

    fn ulp_error(actual: f64, expected: f64) -> f64 {
        let diff = (actual - expected).abs();
        if diff == 0.0 {
            return 0.0;
        }
        let ulp = ulp_size(expected);
        if !ulp.is_finite() || ulp == 0.0 {
            return f64::INFINITY;
        }
        diff / ulp
    }

    /// Representable values between a and b (adjacent values: 1; +0 and
    /// -0: 1).
    fn ulp_steps_between(a: f64, b: f64) -> u128 {
        let key = |v: f64| -> i128 {
            let u = v.to_bits() as i64;
            if u < 0 {
                i128::from(i64::MIN) - i128::from(u) - 1
            } else {
                i128::from(u)
            }
        };
        (key(a) - key(b)).unsigned_abs()
    }

    /// sin, cos, tan and the halves of sincos, by name.
    type Named = (&'static str, fn(f64) -> f64);
    const TRIG_FNS: [Named; 5] = [
        ("sin", fastmaths::sin),
        ("cos", fastmaths::cos),
        ("tan", fastmaths::tan),
        ("sincos.sin", |x| fastmaths::sincos(x).0),
        ("sincos.cos", |x| fastmaths::sincos(x).1),
    ];

    #[cfg(feature = "mpfr")]
    fn mpfr_trig(name: &str, x: f64) -> Reference {
        match name {
            "sin" | "sincos.sin" => mpfr_sin(x),
            "cos" | "sincos.cos" => mpfr_cos(x),
            "tan" => mpfr_tan(x),
            _ => panic!("no trig function {name}"),
        }
    }

    fn classify_f64(x: f64) -> &'static str {
        if x.is_nan() {
            return "nan";
        }
        if x.is_infinite() {
            return "inf";
        }
        if x == 0.0 {
            return if x.is_sign_negative() { "-0" } else { "+0" };
        }
        if x.is_subnormal() {
            return "subnormal";
        }
        "normal"
    }

    fn f64_details(x: f64) -> String {
        let bits = x.to_bits();
        let sign = bits >> 63;
        let exp = (bits >> 52) & 0x7ff;
        let mant = bits & ((1u64 << 52) - 1);
        format!(
            "x={x} bits=0x{bits:016x} sign={sign} exp=0x{exp:03x} mant=0x{mant:013x} class={}",
            classify_f64(x)
        )
    }

    fn format_case(func: &str, x: f64, bucket: &str) -> String {
        format!("{func}({x}) [bucket={bucket}] {}", f64_details(x))
    }

    fn format_case2(func: &str, x: f64, y: f64, bucket: &str) -> String {
        format!(
            "{func}({x},{y}) [bucket={bucket}] x:{} y:{}",
            f64_details(x),
            f64_details(y)
        )
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_exp(x: f64) -> Reference {
        Reference::unary(x, Float::exp_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_exp2(x: f64) -> Reference {
        Reference::unary(x, Float::exp2_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_expm1(x: f64) -> Reference {
        Reference::unary(x, Float::exp_m1_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_ln(x: f64) -> Reference {
        Reference::unary(x, Float::ln_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_log2(x: f64) -> Reference {
        Reference::unary(x, Float::log2_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_log10(x: f64) -> Reference {
        Reference::unary(x, Float::log10_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_log1p(x: f64) -> Reference {
        Reference::unary(x, Float::ln_1p_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_floor_f64(x: f64) -> f64 {
        let mut v = Float::with_val(MPFR_PREC, x);
        v.floor_mut();
        v.to_f64()
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_ceil_f64(x: f64) -> f64 {
        let mut v = Float::with_val(MPFR_PREC, x);
        v.ceil_mut();
        v.to_f64()
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_trunc_f64(x: f64) -> f64 {
        let mut v = Float::with_val(MPFR_PREC, x);
        v.trunc_mut();
        v.to_f64()
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_round_f64(x: f64) -> f64 {
        let mut v = Float::with_val(MPFR_PREC, x);
        v.round_mut();
        v.to_f64()
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_rint_f64(x: f64) -> f64 {
        let mut v = Float::with_val(MPFR_PREC, x);
        v.round_even_mut();
        v.to_f64()
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_fma_f64(x: f64, y: f64, z: f64) -> f64 {
        // The lowest possible product bit is 2^-2148 and the largest
        // product is below 2^2048. This holds the exact finite sum.
        let mut a = Float::with_val(4200, x);
        let b = Float::with_val(MPFR_PREC, y);
        let c = Float::with_val(MPFR_PREC, z);
        a.mul_add_mut(&b, &c);
        a.to_f64()
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_frexp_f64(x: f64) -> (f64, i32) {
        let mut v = Float::with_val(MPFR_PREC, x);
        let exp = v.frexp_mut();
        (v.to_f64(), exp)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_ldexp_f64(x: f64, n: i32) -> f64 {
        let v = Float::with_val(MPFR_PREC, x);
        v.as_shl(n).to_f64()
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_scalbln_f64(x: f64, n: i64) -> f64 {
        if !x.is_finite() || x == 0.0 {
            return x + x;
        }
        if n > i32::MAX as i64 {
            return if x.is_sign_negative() {
                f64::NEG_INFINITY
            } else {
                f64::INFINITY
            };
        }
        if n < i32::MIN as i64 {
            return 0.0_f64.copysign(x);
        }
        mpfr_ldexp_f64(x, n as i32)
    }

    /// The i64 that glibc's lrint/lround family return for an integral `x`:
    /// out of range (|x| >= 2^63 but x = -2^63, NaN, inf) Arm saturates
    /// (NaN gives 0) and x86 gives the "integer indefinite" i64::MIN.
    /// (`i64::MAX as f64` is 2^63 itself, which is out of range.)
    fn clamp_f64_to_i64(x: f64) -> i64 {
        #[cfg(any(target_arch = "aarch64", target_arch = "arm"))]
        {
            if x.is_nan() {
                return 0;
            }
            if x.is_infinite() {
                return if x.is_sign_negative() {
                    i64::MIN
                } else {
                    i64::MAX
                };
            }
            if x >= i64::MAX as f64 {
                return i64::MAX;
            }
            if x < i64::MIN as f64 {
                return i64::MIN;
            }
            x as i64
        }
        #[cfg(not(any(target_arch = "aarch64", target_arch = "arm")))]
        {
            if !x.is_finite() {
                return i64::MIN;
            }
            if x >= i64::MAX as f64 || x < i64::MIN as f64 {
                i64::MIN
            } else {
                x as i64
            }
        }
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_sin(x: f64) -> Reference {
        Reference::unary(x, Float::sin_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_cos(x: f64) -> Reference {
        Reference::unary(x, Float::cos_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_tan(x: f64) -> Reference {
        Reference::unary(x, Float::tan_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_asin(x: f64) -> Reference {
        Reference::unary(x, Float::asin_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_acos(x: f64) -> Reference {
        Reference::unary(x, Float::acos_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_atan(x: f64) -> Reference {
        Reference::unary(x, Float::atan_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_atan2(y: f64, x: f64) -> Reference {
        let mut value = Float::with_val(MPFR_PREC, y);
        let direction = value.atan2_round(&Float::with_val(MPFR_PREC, x), Round::Nearest);
        Reference::new(value, direction)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_sqrt(x: f64) -> Reference {
        Reference::unary(x, Float::sqrt_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_cbrt(x: f64) -> Reference {
        Reference::unary(x, Float::cbrt_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_hypot(x: f64, y: f64) -> Reference {
        let mut value = Float::with_val(MPFR_PREC, x);
        let direction = value.hypot_round(&Float::with_val(MPFR_PREC, y), Round::Nearest);
        Reference::new(value, direction)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_pow(x: f64, y: f64) -> Reference {
        let mut value = Float::with_val(MPFR_PREC, x);
        let direction = value.pow_assign_round(&Float::with_val(MPFR_PREC, y), Round::Nearest);
        Reference::new(value, direction)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_sinh(x: f64) -> Reference {
        Reference::unary(x, Float::sinh_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_cosh(x: f64) -> Reference {
        Reference::unary(x, Float::cosh_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_tanh(x: f64) -> Reference {
        Reference::unary(x, Float::tanh_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_asinh(x: f64) -> Reference {
        Reference::unary(x, Float::asinh_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_acosh(x: f64) -> Reference {
        Reference::unary(x, Float::acosh_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_atanh(x: f64) -> Reference {
        Reference::unary(x, Float::atanh_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_erf(x: f64) -> Reference {
        Reference::unary(x, Float::erf_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_erfc(x: f64) -> Reference {
        Reference::unary(x, Float::erfc_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_exp10(x: f64) -> Reference {
        Reference::unary(x, Float::exp10_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_lgamma(x: f64) -> Reference {
        let mut value = Float::with_val(MPFR_PREC, x);
        let (_, direction) = value.ln_abs_gamma_round(Round::Nearest);
        Reference::new(value, direction)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_tgamma(x: f64) -> Reference {
        Reference::unary(x, Float::gamma_round)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_logb_f64(x: f64) -> f64 {
        if x == 0.0 {
            return f64::NEG_INFINITY;
        }
        if x.is_infinite() {
            return f64::INFINITY;
        }
        if x.is_nan() {
            return f64::NAN;
        }
        let v = Float::with_val(MPFR_PREC, x);
        let Some((int, exp)) = v.to_integer_exp() else {
            return f64::NAN;
        };
        if int == 0 {
            return f64::NEG_INFINITY;
        }
        let bits = int.significant_bits() as i32;
        (exp + bits - 1) as f64
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_ilogb_i32(x: f64) -> i32 {
        // Special values follow glibc's target-specific FP_ILOGB0/FP_ILOGBNAN.
        #[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
        let (ilogb0, ilogbnan) = (i32::MIN, i32::MIN);
        #[cfg(not(any(target_arch = "x86_64", target_arch = "x86")))]
        let (ilogb0, ilogbnan) = (-i32::MAX, i32::MAX);
        if x == 0.0 {
            return ilogb0;
        }
        if x.is_nan() {
            return ilogbnan;
        }
        if x.is_infinite() {
            return i32::MAX;
        }
        let v = Float::with_val(MPFR_PREC, x);
        let Some((int, exp)) = v.to_integer_exp() else {
            return i32::MAX;
        };
        if int == 0 {
            return i32::MIN;
        }
        let bits = int.significant_bits() as i32;
        exp + bits - 1
    }

    /// nextafter by bit stepping (exact; no MPFR needed).
    fn nextafter_bits(x: f64, y: f64) -> f64 {
        const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;
        if x.is_nan() || y.is_nan() {
            return f64::NAN;
        }
        if x == y {
            return y;
        }
        if x == 0.0 {
            let sign = y.to_bits() & SIGN_MASK;
            return f64::from_bits(sign | 1);
        }
        let mut ux = x.to_bits();
        let sx = ux & SIGN_MASK;
        if x > y {
            if sx == 0 {
                ux -= 1;
            } else {
                ux += 1;
            }
        } else if sx == 0 {
            ux += 1;
        } else {
            ux -= 1;
        }
        f64::from_bits(ux)
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_modf_f64(x: f64) -> (f64, f64) {
        let mut v = Float::with_val(MPFR_PREC, x);
        let mut fract = Float::new(MPFR_PREC);
        v.trunc_fract_mut(&mut fract);
        (fract.to_f64(), v.to_f64())
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_fmod_f64(x: f64, y: f64) -> f64 {
        if x.is_nan() || y.is_nan() || y == 0.0 || x.is_infinite() {
            return f64::NAN;
        }
        let mut vx = Float::with_val(MPFR_PREC, x);
        let vy = Float::with_val(MPFR_PREC, y);
        vx %= vy;
        vx.to_f64()
    }

    #[cfg(feature = "mpfr")]
    fn mpfr_remainder_f64(x: f64, y: f64) -> f64 {
        if x.is_nan() || y.is_nan() || y == 0.0 || x.is_infinite() {
            return f64::NAN;
        }
        let mut vx = Float::with_val(MPFR_PREC, x);
        let vy = Float::with_val(MPFR_PREC, y);
        vx.remainder_mut(&vy);
        vx.to_f64()
    }

    #[cfg(feature = "mpfr")]
    fn ln_reference(x: f64) -> ApproxRef {
        mpfr_ln(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn ln_reference(x: f64) -> f64 {
        x.ln()
    }

    #[cfg(feature = "mpfr")]
    fn exp2_reference(x: f64) -> ApproxRef {
        mpfr_exp2(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn exp2_reference(x: f64) -> f64 {
        x.exp2()
    }

    #[cfg(feature = "mpfr")]
    fn expm1_reference(x: f64) -> ApproxRef {
        mpfr_expm1(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn expm1_reference(x: f64) -> f64 {
        x.exp_m1()
    }

    #[cfg(feature = "mpfr")]
    fn log2_reference(x: f64) -> ApproxRef {
        mpfr_log2(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn log2_reference(x: f64) -> f64 {
        x.log2()
    }

    #[cfg(feature = "mpfr")]
    fn log10_reference(x: f64) -> ApproxRef {
        mpfr_log10(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn log10_reference(x: f64) -> f64 {
        if (0.5..=2.0).contains(&x) {
            // Some platform log10 implementations miss by more than one
            // step near 1. Use 2 * atanh((x - 1) / (x + 1)) / ln(10).
            const HI: f64 = f64::from_bits(0x3feb_cb7b_1526_e50e);
            const LO: f64 = f64::from_bits(0x3c79_5355_baaa_fad3);
            let n = x - 1.0;
            let d = x + 1.0;
            let dl = (x.max(1.0) - d) + x.min(1.0);
            let r = n / d;
            let rl = ((-r).mul_add(d, n) - r * dl) / d;
            let z = r * r;
            // |r| <= 1/3. The first omitted term is r^41 / 41.
            let mut s = 0.0;
            for k in (3..40).step_by(2).rev() {
                s = z.mul_add(s, 1.0 / f64::from(k));
            }
            let q = r * HI;
            let e = r.mul_add(HI, -q) + r * LO;
            return q + (e + (q * z * s + HI * (rl / (1.0 - z))));
        }
        x.log10()
    }

    #[cfg(feature = "mpfr")]
    fn log1p_reference(x: f64) -> ApproxRef {
        mpfr_log1p(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn log1p_reference(x: f64) -> f64 {
        x.ln_1p()
    }

    #[cfg(feature = "mpfr")]
    fn floor_reference(x: f64) -> f64 {
        mpfr_floor_f64(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn floor_reference(x: f64) -> f64 {
        x.floor()
    }

    #[cfg(feature = "mpfr")]
    fn ceil_reference(x: f64) -> f64 {
        mpfr_ceil_f64(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn ceil_reference(x: f64) -> f64 {
        x.ceil()
    }

    #[cfg(feature = "mpfr")]
    fn trunc_reference(x: f64) -> f64 {
        mpfr_trunc_f64(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn trunc_reference(x: f64) -> f64 {
        x.trunc()
    }

    #[cfg(feature = "mpfr")]
    fn round_reference(x: f64) -> f64 {
        mpfr_round_f64(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn round_reference(x: f64) -> f64 {
        x.round()
    }

    #[cfg(feature = "mpfr")]
    fn rint_reference(x: f64) -> f64 {
        mpfr_rint_f64(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn rint_reference(x: f64) -> f64 {
        if let Some(f) = glibc_sym_f64(b"rint") {
            // Safety: symbol is loaded from libm with correct signature.
            return unsafe { f(x) };
        }
        x.round_ties_even()
    }

    #[cfg(feature = "mpfr")]
    fn nearbyint_reference(x: f64) -> f64 {
        mpfr_rint_f64(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn nearbyint_reference(x: f64) -> f64 {
        if let Some(f) = glibc_sym_f64(b"nearbyint") {
            // Safety: symbol is loaded from libm with correct signature.
            return unsafe { f(x) };
        }
        rint_reference(x)
    }

    #[cfg(feature = "mpfr")]
    fn lrint_reference(x: f64) -> i64 {
        let mut v = Float::with_val(MPFR_PREC, x);
        v.round_even_mut();
        clamp_f64_to_i64(v.to_f64())
    }

    #[cfg(not(feature = "mpfr"))]
    fn lrint_reference(x: f64) -> i64 {
        if let Some(f) = glibc_sym_i64(b"lrint") {
            // Safety: symbol is loaded from libm with correct signature.
            return unsafe { f(x) };
        }
        clamp_f64_to_i64(x.round_ties_even())
    }

    #[cfg(feature = "mpfr")]
    fn llrint_reference(x: f64) -> i64 {
        lrint_reference(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn llrint_reference(x: f64) -> i64 {
        if let Some(f) = glibc_sym_i64(b"llrint") {
            // Safety: symbol is loaded from libm with correct signature.
            return unsafe { f(x) };
        }
        lrint_reference(x)
    }

    #[cfg(feature = "mpfr")]
    fn lround_reference(x: f64) -> i64 {
        let mut v = Float::with_val(MPFR_PREC, x);
        v.round_mut();
        clamp_f64_to_i64(v.to_f64())
    }

    #[cfg(not(feature = "mpfr"))]
    fn lround_reference(x: f64) -> i64 {
        if let Some(f) = glibc_sym_i64(b"lround") {
            // Safety: symbol is loaded from libm with correct signature.
            return unsafe { f(x) };
        }
        clamp_f64_to_i64(x.round())
    }

    #[cfg(feature = "mpfr")]
    fn llround_reference(x: f64) -> i64 {
        lround_reference(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn llround_reference(x: f64) -> i64 {
        if let Some(f) = glibc_sym_i64(b"llround") {
            // Safety: symbol is loaded from libm with correct signature.
            return unsafe { f(x) };
        }
        clamp_f64_to_i64(x.round())
    }

    #[cfg(feature = "mpfr")]
    fn fma_reference(x: f64, y: f64, z: f64) -> f64 {
        mpfr_fma_f64(x, y, z)
    }

    #[cfg(not(feature = "mpfr"))]
    fn fma_reference(x: f64, y: f64, z: f64) -> f64 {
        x.mul_add(y, z)
    }

    fn copysign_reference(x: f64, y: f64) -> f64 {
        x.copysign(y)
    }

    fn fabs_reference(x: f64) -> f64 {
        x.abs()
    }

    // ---- exact bit-level references ----
    //
    // Independent of fastmaths and of MPFR: the references for the exact
    // functions without the mpfr feature (exact_references_match_mpfr checks
    // them against MPFR with it).

    /// 2^e exactly, for e in [-1074, 1023].
    fn pow2(e: i32) -> f64 {
        assert!((-1074..=1023).contains(&e), "pow2({e})");
        if e >= -1022 {
            f64::from_bits(((e + 1023) as u64) << 52)
        } else {
            f64::from_bits(1u64 << (e + 1074))
        }
    }

    /// frexp by bit manipulation: x = m 2^e with |m| in [0.5, 1).
    fn frexp_bits(x: f64) -> (f64, i32) {
        if x == 0.0 || !x.is_finite() {
            return (x, 0);
        }
        let (y, adj) = if x.is_subnormal() {
            (x * pow2(54), -54)
        } else {
            (x, 0)
        };
        let b = y.to_bits();
        let e = ((b >> 52) & 0x7ff) as i32 - 1022;
        (
            f64::from_bits((b & !(0x7ffu64 << 52)) | (1022u64 << 52)),
            e + adj,
        )
    }

    /// x 2^n with one rounding (in the current rounding mode): the exact
    /// powers of two are applied first, the final product rounds once.
    fn ldexp_bits(x: f64, n: i64) -> f64 {
        if x == 0.0 || !x.is_finite() {
            return x;
        }
        let (m, e) = frexp_bits(x);
        // x 2^n = y 2^k with |y| in [1, 2). Beyond these bounds every value
        // rounds like the bound in every mode (overflow, or below half the
        // smallest subnormal).
        let y = m * 2.0;
        let k = (i64::from(e) - 1).saturating_add(n).clamp(-1200, 2000) as i32;
        if k > 1023 {
            y * pow2(1023) * pow2(k - 1023)
        } else if k >= -1022 {
            y * pow2(k)
        } else {
            y * pow2(k + 1074) * pow2(-1074)
        }
    }

    fn logb_bits(x: f64) -> f64 {
        if x.is_nan() {
            return x;
        }
        if x == 0.0 {
            return f64::NEG_INFINITY;
        }
        if x.is_infinite() {
            return f64::INFINITY;
        }
        f64::from(frexp_bits(x).1 - 1)
    }

    fn ilogb_bits(x: f64) -> i32 {
        // glibc's FP_ILOGB0 / FP_ILOGBNAN are target-specific.
        #[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
        let (ilogb0, ilogbnan) = (i32::MIN, i32::MIN);
        #[cfg(not(any(target_arch = "x86_64", target_arch = "x86")))]
        let (ilogb0, ilogbnan) = (-i32::MAX, i32::MAX);
        if x.is_nan() {
            return ilogbnan;
        }
        if x == 0.0 {
            return ilogb0;
        }
        if x.is_infinite() {
            return i32::MAX;
        }
        frexp_bits(x).1 - 1
    }

    /// (fractional, integral) parts; the fraction has x's sign.
    fn modf_bits(x: f64) -> (f64, f64) {
        if x.is_nan() {
            return (x, x);
        }
        if x.is_infinite() {
            return (0.0f64.copysign(x), x);
        }
        let int = x.trunc();
        ((x - int).copysign(x), int)
    }

    /// glibc's remquo quotient bits: sign(x/y) ((trunc(|x/y|) mod 8) + 1 if
    /// rounding the quotient to nearest (ties to even) went up), so 8 rather
    /// than 0 when the rounded quotient is a nonzero multiple of 8 reached by
    /// rounding up, matching glibc's remquo convention.
    fn remquo_quo(trunc_mod8: u32, rounded_up: bool, x: f64, y: f64) -> i32 {
        let q = trunc_mod8 as i32 + i32::from(rounded_up);
        if x.is_sign_negative() != y.is_sign_negative() {
            -q
        } else {
            q
        }
    }

    /// remquo by long division of the significands (exact).
    fn remquo_bits(x: f64, y: f64) -> (f64, i32) {
        if x.is_nan() || y.is_nan() || y == 0.0 || x.is_infinite() {
            return (f64::NAN, 0);
        }
        if y.is_infinite() {
            return (x, 0);
        }
        // |v| = m 2^e with integer m < 2^53.
        let sig_exp = |v: f64| {
            let b = v.to_bits() & !(1u64 << 63);
            let (e, m) = ((b >> 52) as i32, b & ((1u64 << 52) - 1));
            if e == 0 {
                (m, -1074)
            } else {
                (m | (1u64 << 52), e - 1075)
            }
        };
        let ((mx, ex), (my, ey)) = (sig_exp(x), sig_exp(y));
        // Truncated quotient (mod 16) and remainder r, both in units of
        // 2^unit; dy is |y| in those units.
        let (q, r, unit, dy) = if ex >= ey {
            let (mut q, mut r) = ((mx / my) & 0xf, u128::from(mx % my));
            for _ in 0..ex - ey {
                r <<= 1;
                q = (q << 1) & 0xf;
                if r >= u128::from(my) {
                    r -= u128::from(my);
                    q |= 1;
                }
            }
            (q, r, ey, u128::from(my))
        } else {
            // |x| < |y|; beyond a 70-bit gap 2|x| < |y| certainly.
            let s = (ey - ex) as u32;
            let dy = if s <= 70 {
                u128::from(my) << s
            } else {
                u128::MAX
            };
            (0, u128::from(mx), ex, dy)
        };
        let up = 2 * r > dy || (2 * r == dy && q & 1 == 1);
        let mag = if up { dy - r } else { r };
        // mag < 2^53, and mag 2^unit is representable: exact.
        let mut rem = ldexp_bits(mag as f64, i64::from(unit));
        if up {
            rem = -rem;
        }
        if x.is_sign_negative() {
            rem = -rem;
        }
        if rem == 0.0 {
            rem = 0.0f64.copysign(x);
        }
        (rem, remquo_quo(q as u32 & 7, up, x, y))
    }

    #[cfg(feature = "mpfr")]
    fn frexp_reference(x: f64) -> (f64, i32) {
        mpfr_frexp_f64(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn frexp_reference(x: f64) -> (f64, i32) {
        frexp_bits(x)
    }

    #[cfg(feature = "mpfr")]
    fn ldexp_reference(x: f64, n: i32) -> f64 {
        mpfr_ldexp_f64(x, n)
    }

    #[cfg(not(feature = "mpfr"))]
    fn ldexp_reference(x: f64, n: i32) -> f64 {
        ldexp_bits(x, i64::from(n))
    }

    #[cfg(feature = "mpfr")]
    fn scalbn_reference(x: f64, n: i32) -> f64 {
        mpfr_ldexp_f64(x, n)
    }

    #[cfg(not(feature = "mpfr"))]
    fn scalbn_reference(x: f64, n: i32) -> f64 {
        ldexp_bits(x, i64::from(n))
    }

    #[cfg(feature = "mpfr")]
    fn scalbln_reference(x: f64, n: i64) -> f64 {
        mpfr_scalbln_f64(x, n)
    }

    #[cfg(not(feature = "mpfr"))]
    fn scalbln_reference(x: f64, n: i64) -> f64 {
        ldexp_bits(x, n)
    }

    #[cfg(feature = "mpfr")]
    fn remquo_reference(x: f64, y: f64) -> (f64, i32) {
        if x.is_nan() || y.is_nan() || y == 0.0 || x.is_infinite() {
            return (f64::NAN, 0);
        }
        if y.is_infinite() {
            // x - round(x / inf) * inf would be x - 0 * inf = NaN in MPFR.
            return (x, 0);
        }
        // Exact rational arithmetic, independent of the implementation: the
        // truncated quotient t = floor(|x| / |y|), rounded to nearest (ties
        // to even) to n, and the remainder x - sign(x/y) * n * y (exactly
        // representable, so to_f64 is exact). (MPFR at a fixed precision
        // cannot hold n exactly for huge |x/y|.)
        let ax = rug::Rational::from_f64(x.abs()).expect("finite");
        let ay = rug::Rational::from_f64(y.abs()).expect("finite");
        let q = rug::Rational::from(&ax / &ay);
        let (num, den) = q.into_numer_denom();
        let (mut n, rem) = num.div_rem_floor(den.clone());
        let trunc_mod8 = rug::Integer::from(&n % 8u32).to_u32().expect("< 8");
        let twice_rem = rug::Integer::from(&rem * 2u32);
        let up = twice_rem > den || (twice_rem == den && n.is_odd());
        if up {
            n += 1u32;
        }
        let mut r = ax - rug::Rational::from(&n * &ay);
        if x.is_sign_negative() {
            r = -r;
        }
        let r = if r == 0 {
            0.0f64.copysign(x)
        } else {
            r.to_f64()
        };
        (r, remquo_quo(trunc_mod8, up, x, y))
    }

    #[cfg(not(feature = "mpfr"))]
    fn remquo_reference(x: f64, y: f64) -> (f64, i32) {
        remquo_bits(x, y)
    }

    // MPFR is correctly rounded for any argument (its own argument
    // reduction), so it is the reference at every magnitude.
    #[cfg(feature = "mpfr")]
    fn sin_reference(x: f64) -> ApproxRef {
        mpfr_sin(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn sin_reference(x: f64) -> f64 {
        x.sin()
    }

    #[cfg(feature = "mpfr")]
    fn cos_reference(x: f64) -> ApproxRef {
        mpfr_cos(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn cos_reference(x: f64) -> f64 {
        x.cos()
    }

    #[cfg(feature = "mpfr")]
    fn tan_reference(x: f64) -> ApproxRef {
        mpfr_tan(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn tan_reference(x: f64) -> f64 {
        x.tan()
    }

    #[cfg(feature = "mpfr")]
    fn asin_reference(x: f64) -> ApproxRef {
        mpfr_asin(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn asin_reference(x: f64) -> f64 {
        x.asin()
    }

    #[cfg(feature = "mpfr")]
    fn acos_reference(x: f64) -> ApproxRef {
        mpfr_acos(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn acos_reference(x: f64) -> f64 {
        x.acos()
    }

    #[cfg(feature = "mpfr")]
    fn atan_reference(x: f64) -> ApproxRef {
        mpfr_atan(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn atan_reference(x: f64) -> f64 {
        x.atan()
    }

    #[cfg(feature = "mpfr")]
    fn atan2_reference(y: f64, x: f64) -> ApproxRef {
        mpfr_atan2(y, x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn atan2_reference(y: f64, x: f64) -> f64 {
        y.atan2(x)
    }

    #[cfg(feature = "mpfr")]
    fn sinh_reference(x: f64) -> ApproxRef {
        mpfr_sinh(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn sinh_reference(x: f64) -> f64 {
        let ax = x.abs();
        if (EXP_OVERFLOW..=SINH_OVERFLOW).contains(&ax) {
            // The platform sinh can miss by two steps here. Its reciprocal
            // exponential term is negligible, so use exp(710.125) / 2^1024
            // as a split constant and evaluate only the small displacement.
            const HI: f64 = f64::from_bits(0x3ff6_87d7_887e_aba6);
            const LO: f64 = f64::from_bits(0xbc76_1cef_c3f2_2196);
            const SCALE: f64 = f64::from_bits(0x7fe0_0000_0000_0000);
            let r = (ax - 710.125).exp_m1();
            let p = HI * r;
            let e = HI.mul_add(r, -p) + LO * (1.0 + r);
            let hi = HI + p;
            let lo = (HI - hi) + p;
            return ((hi + (lo + e)) * SCALE).copysign(x);
        }
        x.sinh()
    }

    #[cfg(feature = "mpfr")]
    fn cosh_reference(x: f64) -> ApproxRef {
        mpfr_cosh(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn cosh_reference(x: f64) -> f64 {
        x.cosh()
    }

    #[cfg(feature = "mpfr")]
    fn tanh_reference(x: f64) -> ApproxRef {
        mpfr_tanh(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn tanh_reference(x: f64) -> f64 {
        if let Some(f) = glibc_sym_f64(b"tanh") {
            // Safety: symbol is loaded from libm with correct signature.
            return unsafe { f(x) };
        }
        x.tanh()
    }

    #[cfg(feature = "mpfr")]
    fn asinh_reference(x: f64) -> ApproxRef {
        mpfr_asinh(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn asinh_reference(x: f64) -> f64 {
        if let Some(f) = glibc_sym_f64(b"asinh") {
            // Safety: symbol is loaded from libm with correct signature.
            return unsafe { f(x) };
        }
        x.asinh()
    }

    #[cfg(feature = "mpfr")]
    fn acosh_reference(x: f64) -> ApproxRef {
        mpfr_acosh(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn acosh_reference(x: f64) -> f64 {
        if let Some(f) = glibc_sym_f64(b"acosh") {
            // Safety: symbol is loaded from libm with correct signature.
            return unsafe { f(x) };
        }
        x.acosh()
    }

    #[cfg(feature = "mpfr")]
    fn atanh_reference(x: f64) -> ApproxRef {
        mpfr_atanh(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn atanh_reference(x: f64) -> f64 {
        if let Some(f) = glibc_sym_f64(b"atanh") {
            // Safety: symbol is loaded from libm with correct signature.
            return unsafe { f(x) };
        }
        x.atanh()
    }

    #[cfg(feature = "mpfr")]
    fn erf_reference(x: f64) -> ApproxRef {
        mpfr_erf(x)
    }

    #[cfg(feature = "mpfr")]
    fn erfc_reference(x: f64) -> ApproxRef {
        mpfr_erfc(x)
    }

    #[cfg(feature = "mpfr")]
    fn exp10_reference(x: f64) -> ApproxRef {
        mpfr_exp10(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn exp10_reference(x: f64) -> f64 {
        10.0f64.powf(x)
    }

    #[cfg(feature = "mpfr")]
    fn lgamma_reference(x: f64) -> ApproxRef {
        mpfr_lgamma(x)
    }

    #[cfg(feature = "mpfr")]
    fn tgamma_reference(x: f64) -> ApproxRef {
        mpfr_tgamma(x)
    }

    #[cfg(feature = "mpfr")]
    fn logb_reference(x: f64) -> f64 {
        mpfr_logb_f64(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn logb_reference(x: f64) -> f64 {
        logb_bits(x)
    }

    #[cfg(feature = "mpfr")]
    fn ilogb_reference(x: f64) -> i32 {
        mpfr_ilogb_i32(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn ilogb_reference(x: f64) -> i32 {
        ilogb_bits(x)
    }

    fn nextafter_reference(x: f64, y: f64) -> f64 {
        nextafter_bits(x, y)
    }

    #[cfg(feature = "mpfr")]
    fn modf_reference(x: f64) -> (f64, f64) {
        mpfr_modf_f64(x)
    }

    #[cfg(not(feature = "mpfr"))]
    fn modf_reference(x: f64) -> (f64, f64) {
        modf_bits(x)
    }

    fn is_snan(x: f64) -> bool {
        x.is_nan() && x.to_bits() & 0x0008_0000_0000_0000 == 0
    }

    fn fdim_reference(x: f64, y: f64) -> f64 {
        if x.is_nan() || y.is_nan() {
            return f64::NAN;
        }
        if x > y { x - y } else { 0.0 }
    }

    fn fmax_reference(x: f64, y: f64) -> f64 {
        // glibc: a signaling NaN argument gives a (quiet) NaN.
        if is_snan(x) || is_snan(y) {
            return f64::NAN;
        }
        if x.is_nan() {
            return y;
        }
        if y.is_nan() {
            return x;
        }
        if x == 0.0 && y == 0.0 {
            let sx = x.to_bits() & 0x8000_0000_0000_0000u64;
            let sy = y.to_bits() & 0x8000_0000_0000_0000u64;
            if sx == 0 || sy == 0 {
                0.0
            } else {
                f64::from_bits(0x8000_0000_0000_0000u64)
            }
        } else if x > y {
            x
        } else {
            y
        }
    }

    fn fmin_reference(x: f64, y: f64) -> f64 {
        // glibc: a signaling NaN argument gives a (quiet) NaN.
        if is_snan(x) || is_snan(y) {
            return f64::NAN;
        }
        if x.is_nan() {
            return y;
        }
        if y.is_nan() {
            return x;
        }
        if x == 0.0 && y == 0.0 {
            let sx = x.to_bits() & 0x8000_0000_0000_0000u64;
            let sy = y.to_bits() & 0x8000_0000_0000_0000u64;
            if sx != 0 || sy != 0 {
                f64::from_bits(0x8000_0000_0000_0000u64)
            } else {
                0.0
            }
        } else if x < y {
            x
        } else {
            y
        }
    }

    #[cfg(feature = "mpfr")]
    fn fmod_reference(x: f64, y: f64) -> f64 {
        mpfr_fmod_f64(x, y)
    }

    #[cfg(not(feature = "mpfr"))]
    fn fmod_reference(x: f64, y: f64) -> f64 {
        x % y
    }

    #[cfg(feature = "mpfr")]
    fn remainder_reference(x: f64, y: f64) -> f64 {
        mpfr_remainder_f64(x, y)
    }

    #[cfg(not(feature = "mpfr"))]
    fn remainder_reference(x: f64, y: f64) -> f64 {
        if let Some(f) = glibc_sym_f64_f64(b"remainder") {
            // Safety: symbol is loaded from libm with correct signature.
            return unsafe { f(x, y) };
        }
        if !x.is_finite() || !y.is_finite() || y == 0.0 {
            return f64::NAN;
        }
        let ay = y.abs();
        let mut r = (x % (y + y)).abs();
        if r + r > ay {
            r -= ay;
            if r + r >= ay {
                r -= ay;
            } else if r == 0.0 {
                r = 0.0;
            }
        }
        if x.is_sign_negative() { -r } else { r }
    }

    #[cfg(feature = "mpfr")]
    fn sqrt_reference(x: f64) -> f64 {
        mpfr_sqrt(x).rounded(Round::Nearest)
    }

    #[cfg(not(feature = "mpfr"))]
    fn sqrt_reference(x: f64) -> f64 {
        x.sqrt()
    }

    #[cfg(feature = "mpfr")]
    fn cbrt_reference(x: f64) -> f64 {
        mpfr_cbrt(x).rounded(Round::Nearest)
    }

    #[cfg(not(feature = "mpfr"))]
    fn cbrt_reference(x: f64) -> f64 {
        x.cbrt()
    }

    #[cfg(feature = "mpfr")]
    fn hypot_reference(x: f64, y: f64) -> ApproxRef {
        mpfr_hypot(x, y)
    }

    #[cfg(not(feature = "mpfr"))]
    fn hypot_reference(x: f64, y: f64) -> f64 {
        x.hypot(y)
    }

    #[cfg(feature = "mpfr")]
    fn pow_reference(x: f64, y: f64) -> ApproxRef {
        mpfr_pow(x, y)
    }

    #[cfg(not(feature = "mpfr"))]
    fn pow_reference(x: f64, y: f64) -> f64 {
        x.powf(y)
    }

    /// Bit-exact comparison for exact and correctly rounded functions (any
    /// two NaNs are equal; zeros must agree in sign).
    fn assert_bits_eq(actual: f64, expected: f64, context: &str) {
        if actual.is_nan() && expected.is_nan() {
            return;
        }
        assert_eq!(
            actual.to_bits(),
            expected.to_bits(),
            "{context}: expected {expected:e} ({:#018x}), got {actual:e} ({:#018x})",
            expected.to_bits(),
            actual.to_bits()
        );
    }

    #[cfg(not(feature = "mpfr"))]
    type Expected = f64;
    #[cfg(feature = "mpfr")]
    enum Expected {
        Rounded(f64),
        Mpfr(Reference),
    }
    #[cfg(feature = "mpfr")]
    impl From<f64> for Expected {
        fn from(x: f64) -> Self {
            Self::Rounded(x)
        }
    }
    #[cfg(feature = "mpfr")]
    impl From<Reference> for Expected {
        fn from(x: Reference) -> Self {
            Self::Mpfr(x)
        }
    }

    fn assert_ulp_eq(actual: f64, expected: impl Into<Expected>, max_ulps: f64, context: &str) {
        let expected = expected.into();
        #[cfg(feature = "mpfr")]
        let expected = match expected {
            Expected::Rounded(x) => x,
            Expected::Mpfr(reference) => {
                assert!(
                    reference.within(actual, max_ulps),
                    "{context}: got {actual:e}, reference {:e}, error {:.17} ULP (limit {max_ulps})",
                    reference.rounded(Round::Nearest),
                    reference.error(actual)
                );
                return;
            }
        };
        if actual.is_nan() && expected.is_nan() {
            return;
        }
        if actual == 0.0 && expected == 0.0 {
            assert_eq!(
                actual.to_bits(),
                expected.to_bits(),
                "{context}: expected {expected:?}, got {actual:?} (zero sign)"
            );
            return;
        }
        if actual == 0.0 || expected == 0.0 {
            assert_eq!(
                actual.is_sign_negative(),
                expected.is_sign_negative(),
                "{context}: expected {expected:?}, got {actual:?} (sign mismatch near zero)"
            );
        }
        if actual == expected {
            return;
        }
        if actual.is_infinite() || expected.is_infinite() {
            assert_eq!(
                actual, expected,
                "{context}: expected {expected}, got {actual}"
            );
            return;
        }
        let ulps = ulp_error(actual, expected);
        assert!(
            ulps <= max_ulps,
            "{context}: expected {expected}, got {actual} (ulps={ulps})"
        );
    }

    /// cbrt is correctly rounded: bit-exact against MPFR. Without MPFR the
    /// reference is the system cbrt, which need not be, so allow its error.
    fn assert_cbrt(actual: f64, expected: f64, context: &str) {
        #[cfg(feature = "mpfr")]
        assert_bits_eq(actual, expected, context);
        #[cfg(not(feature = "mpfr"))]
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, context);
    }

    /// `exp` check: with MPFR, the true error against MPFR's exp (it used to
    /// accept anything within one rounded step of the system exp first, which
    /// let true errors up to 1.5 ULP pass); otherwise against the system exp.
    fn assert_ulp_eq_exp(actual: f64, x: f64, max_ulps: f64, context: &str) {
        #[cfg(feature = "mpfr")]
        assert_ulp_eq(actual, mpfr_exp(x), max_ulps, context);
        #[cfg(not(feature = "mpfr"))]
        assert_ulp_eq(actual, x.exp(), max_ulps, context);
    }

    fn push_unique(values: &mut Vec<f64>, x: f64) {
        if !values.iter().any(|v| v.to_bits() == x.to_bits()) {
            values.push(x);
        }
    }

    fn exp_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            f64::from_bits(1),
            -f64::from_bits(1),
            f64::MIN_POSITIVE,
            -f64::MIN_POSITIVE,
            1e-300,
            -1e-300,
            1e-200,
            -1e-200,
            1e-100,
            -1e-100,
            std::f64::consts::LN_2,
            -std::f64::consts::LN_2,
            std::f64::consts::LN_2 / 128.0,
            -std::f64::consts::LN_2 / 128.0,
            std::f64::consts::LN_2 / 256.0,
            -std::f64::consts::LN_2 / 256.0,
            -745.133_219_101_941_1,
            -744.0,
            -720.0,
            -709.78,
            -100.0,
            -20.0,
            -10.0,
            -1.0,
            -0.5,
            -1e-12,
            -1e-6,
            -1e-16,
            0.0,
            1e-16,
            1e-12,
            1e-6,
            0.5,
            1.0,
            2.0,
            10.0,
            20.0,
            100.0,
            700.0,
            709.0,
            709.5,
            709.7,
            709.782_712_893_384,
            709.8,
            710.0,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for &x in &[
            0.0f64.next_up(),
            0.0f64.next_down(),
            1.0f64.next_up(),
            1.0f64.next_down(),
            (-1.0f64).next_up(),
            (-1.0f64).next_down(),
        ] {
            push_unique(&mut inputs, x);
        }
        for i in -200..=200 {
            push_unique(&mut inputs, (i as f64) * 0.25);
        }
        for i in -100..=100 {
            push_unique(&mut inputs, (i as f64) * 7.5);
        }
        for i in -70..=70 {
            push_unique(&mut inputs, (i as f64) * 10.0);
        }
        inputs
    }

    fn exp_special_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            0.0,
            -0.0,
            1.0,
            -1.0,
            0.5,
            -0.5,
            std::f64::consts::LN_2,
            -std::f64::consts::LN_2,
            std::f64::consts::LN_2 / 128.0,
            -std::f64::consts::LN_2 / 128.0,
            -100.0,
            100.0,
            -700.0,
            700.0,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        inputs
    }

    fn ln_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let min_sub = f64::from_bits(1);
        let max_sub = f64::from_bits(0x000f_ffff_ffff_ffff);
        let specials = [
            min_sub,
            max_sub,
            f64::MIN_POSITIVE,
            f64::from_bits(0x03fe_ffff_ffff_ffff),
            f64::from_bits(0x3ff0000000000001),
            1e-308,
            1e-300,
            1e-200,
            1e-100,
            1e-50,
            1e-20,
            1e-10,
            1e-5,
            0.1,
            0.5,
            0.9,
            0.999_999_999_999,
            1.0,
            1.000_000_000_001,
            1.5,
            2.0,
            10.0,
            1e5,
            1e10,
            1e100,
            f64::MAX,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for &x in &[
            1.0f64.next_up(),
            1.0f64.next_down(),
            f64::MIN_POSITIVE.next_up(),
            f64::MIN_POSITIVE.next_down(),
        ] {
            if x > 0.0 {
                push_unique(&mut inputs, x);
            }
        }
        for i in -60..=60 {
            let x = 2f64.powi(i);
            push_unique(&mut inputs, x);
        }
        for i in -100..=100 {
            let x = 1.0 + (i as f64) * 1e-6;
            if x > 0.0 {
                push_unique(&mut inputs, x);
            }
        }
        inputs
    }

    fn trig_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            0.0,
            1e-12,
            -1e-12,
            1e-6,
            -1e-6,
            0.5,
            -0.5,
            1.0,
            -1.0,
            PI / 7.0,
            -PI / 7.0,
            FRAC_PI_2,
            FRAC_PI_2 + 1e-15,
            FRAC_PI_2 - 1e-15,
            PI,
            PI + 1e-15,
            PI - 1e-15,
            3.0 * FRAC_PI_2,
            TAU,
            10.0,
            -10.0,
            1e6,
            -1e6,
            1e12,
            -1e12,
            1e20,
            -1e20,
            1e100,
            -1e100,
            1e300,
            -1e300,
            f64::from_bits(0x5dce_24ef_c842_0203),
            f64::from_bits(0x550a_8e76_3949_1c7d),
            f64::from_bits(0xc3cb_6953_516f_f6b6),
            f64::from_bits(0x7660_ee38_91ca_8622),
            f64::from_bits(0x4113_2ce9_0b32_173e),
            f64::from_bits(0xc0fe_2d0a_dd56_84a0),
            f64::from_bits(0x7fec_071b_22fb_bafa),
            (1u64 << 53) as f64,
            (1u64 << 62) as f64,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for &base in &[0.0, FRAC_PI_2, PI, 3.0 * PI / 2.0, TAU] {
            push_unique(&mut inputs, base);
            push_unique(&mut inputs, base.next_up());
            push_unique(&mut inputs, base.next_down());
            push_unique(&mut inputs, -base);
        }
        for i in -200..=200 {
            push_unique(&mut inputs, (i as f64) * 0.25);
        }
        for i in -100..=100 {
            push_unique(&mut inputs, (i as f64) * 2.5);
        }
        for i in 1..=64 {
            let x = (i as f64) * PI / 32.0;
            push_unique(&mut inputs, x);
            push_unique(&mut inputs, -x);
        }
        inputs
    }

    fn exp2_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            -1074.0,
            -1022.0,
            -100.0,
            -10.0,
            -1.0,
            -0.5,
            -1e-6,
            0.0,
            1e-6,
            0.5,
            1.0,
            2.0,
            10.0,
            100.0,
            1023.0,
            1024.0,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for i in -16..=16 {
            push_unique(&mut inputs, (i as f64) * 0.125);
        }
        inputs
    }

    fn expm1_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            -1e-12,
            -1e-6,
            -1e-3,
            -0.1,
            -1.0,
            -10.0,
            0.0,
            1e-12,
            1e-6,
            1e-3,
            0.1,
            1.0,
            10.0,
            50.0,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        inputs
    }

    fn tan_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            0.0,
            -0.0,
            1e-12,
            -1e-12,
            FRAC_PI_6,
            FRAC_PI_4,
            PI / 3.0,
            FRAC_PI_2 - 1e-12,
            FRAC_PI_2 + 1e-12,
            -FRAC_PI_2 + 1e-12,
            -FRAC_PI_2 - 1e-12,
            PI,
            2.0 * PI,
            10.0,
            -10.0,
            f64::from_bits(0x550a_8e76_3949_1c7d),
            f64::from_bits(0xc3cb_6953_516f_f6b6),
            f64::from_bits(0x7660_ee38_91ca_8622),
            f64::from_bits(0x3fec_8afe_2727_5484),
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for i in -64..=64 {
            push_unique(&mut inputs, (i as f64) * PI / 32.0);
        }
        inputs
    }

    fn atan_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            0.0,
            -0.0,
            1e-12,
            -1e-12,
            0.5,
            -0.5,
            1.0,
            -1.0,
            10.0,
            -10.0,
            1e6,
            -1e6,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        inputs
    }

    fn atan2_inputs() -> Vec<(f64, f64)> {
        vec![
            (0.0, 0.0),
            (-0.0, 0.0),
            (0.0, -0.0),
            (-0.0, -0.0),
            (1.0, 0.0),
            (-1.0, 0.0),
            (0.0, 1.0),
            (0.0, -1.0),
            (1.0, 1.0),
            (1.0, -1.0),
            (-1.0, 1.0),
            (-1.0, -1.0),
            (1e-12, 1.0),
            (-1e-12, 1.0),
            (1.0, 1e-12),
            (1.0, -1e-12),
            (1e6, 1.0),
            (-1e6, 1.0),
            (1.0, 1e6),
            (1.0, -1e6),
            (f64::INFINITY, 1.0),
            (-f64::INFINITY, 1.0),
            (1.0, f64::INFINITY),
            (1.0, f64::NEG_INFINITY),
        ]
    }

    fn hypot_inputs() -> Vec<(f64, f64)> {
        vec![
            (0.0, 0.0),
            (3.0, 4.0),
            (1e-300, 1e-300),
            (1e-200, -1e-200),
            (1e-50, 1e-60),
            (1e100, -1e100),
            (1e300, 1e300),
            (f64::INFINITY, 1.0),
            (f64::NAN, 1.0),
        ]
    }

    fn pow_inputs() -> Vec<(f64, f64)> {
        vec![
            (2.0, 3.0),
            (2.0, -3.0),
            (10.0, 0.5),
            (0.5, 2.0),
            (-2.0, 3.0),
            (-2.0, 4.0),
            (-2.0, 0.5),
            (0.0, 2.0),
            (0.0, -2.0),
            (1e-300, 2.0),
            (1e300, 2.0),
            (-1.0, 1e6),
        ]
    }

    fn sqrt_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            f64::NAN,
            f64::INFINITY,
            0.0,
            -0.0,
            1.0,
            2.0,
            4.0,
            1e-300,
            1e300,
            -1.0,
            -0.5,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        inputs
    }

    fn cbrt_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            0.0,
            -0.0,
            1.0,
            -1.0,
            8.0,
            -8.0,
            1e-300,
            -1e-300,
            1e300,
            -1e300,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        inputs
    }

    fn log1p_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            -1.0,
            -0.999_999_999_999,
            -0.9,
            -0.5,
            -0.25,
            -1e-12,
            -1e-6,
            -0.0,
            0.0,
            1e-12,
            1e-6,
            0.25,
            0.5,
            1.0,
            2.0,
            10.0,
            1e6,
            1e12,
            1e20,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for &x in &[
            (-1.0f64).next_up(),
            (-1.0f64).next_down(),
            0.0f64.next_up(),
            0.0f64.next_down(),
        ] {
            push_unique(&mut inputs, x);
        }
        for i in -100..=100 {
            push_unique(&mut inputs, (i as f64) * 1e-3);
        }
        inputs
    }

    fn asin_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            -1.0,
            -0.999_999_999_999,
            -0.75,
            -0.5,
            -0.25,
            -1e-12,
            -1e-6,
            -0.0,
            0.0,
            1e-12,
            1e-6,
            0.25,
            0.5,
            0.75,
            0.999_999_999_999,
            1.0,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for i in -100..=100 {
            let x = (i as f64) / 100.0;
            if (-1.0..=1.0).contains(&x) {
                push_unique(&mut inputs, x);
            }
        }
        inputs
    }

    fn sinh_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            -710.475_860_073_934,
            -700.0,
            -100.0,
            -50.0,
            -20.0,
            -10.0,
            -1.0,
            -0.5,
            -1e-6,
            -1e-12,
            -0.0,
            0.0,
            1e-12,
            1e-6,
            0.5,
            0.839_264_735_768_179_8,
            1.0,
            10.0,
            20.0,
            50.0,
            100.0,
            700.0,
            710.475_860_073_934,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for i in -100..=100 {
            push_unique(&mut inputs, (i as f64) * 0.25);
        }
        inputs
    }

    fn cosh_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            0.0, 1e-12, 1e-6, 0.5, 1.0, 2.0, 10.0, 20.0, 50.0, 100.0, 700.0,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
            push_unique(&mut inputs, -x);
        }
        for i in -100..=100 {
            push_unique(&mut inputs, (i as f64) * 0.25);
        }
        inputs
    }

    fn tanh_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            -50.0, -20.0, -10.0, -3.0, -1.0, -0.5, -1e-6, -1e-12, -0.0, 0.0, 1e-12, 1e-6, 0.5, 1.0,
            3.0, 10.0, 20.0, 50.0,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for i in -100..=100 {
            push_unique(&mut inputs, (i as f64) * 0.1);
        }
        inputs
    }

    fn asinh_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            -1e20, -1e10, -100.0, -10.0, -2.0, -1.0, -1e-6, -1e-12, -0.0, 0.0, 1e-12, 1e-6, 1.0,
            2.0, 10.0, 100.0, 1e10, 1e20,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for i in -100..=100 {
            push_unique(&mut inputs, (i as f64) * 0.1);
        }
        inputs
    }

    fn acosh_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            1.0,
            1.0 + 1e-12,
            1.0 + 1e-6,
            1.125,
            1.111_059_132_586_820_9,
            1.5,
            2.0,
            10.0,
            100.0,
            1e6,
            1e20,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for i in 0..=200 {
            push_unique(&mut inputs, 1.0 + (i as f64) * 0.01);
        }
        inputs
    }

    fn atanh_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            -0.999_999_999_999,
            -0.99,
            -0.9,
            -0.5,
            -1e-6,
            -1e-12,
            -0.0,
            0.0,
            1e-12,
            1e-6,
            0.5,
            0.9,
            0.99,
            0.999_999_999_999,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for i in -99..=99 {
            push_unique(&mut inputs, (i as f64) / 100.0);
        }
        inputs
    }

    #[cfg(feature = "mpfr")]
    fn erf_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            -6.0, -3.0, -2.0, -1.0, -0.5, -1e-6, -1e-12, -0.0, 0.0, 1e-12, 1e-6, 0.5, 1.0, 2.0,
            3.0, 6.0,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for i in -60..=60 {
            push_unique(&mut inputs, (i as f64) * 0.1);
        }
        inputs
    }

    #[cfg(feature = "mpfr")]
    fn erfc_inputs() -> Vec<f64> {
        erf_inputs()
    }

    fn exp10_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            -308.0, -300.0, -100.0, -10.0, -1.0, -1e-6, 0.0, 1e-6, 1.0, 2.0, 10.0, 100.0, 300.0,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for i in -20..=20 {
            push_unique(&mut inputs, (i as f64) * 0.5);
        }
        inputs
    }

    #[cfg(feature = "mpfr")]
    fn lgamma_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            -10.5, -9.5, -4.5, -3.5, -2.5, -1.5, -0.5, -4.0, -3.0, -2.0, -1.0, -0.0, 0.0, 0.1, 0.5,
            1.0, 1.5, 2.0, 3.0, 10.0, 50.0, 100.0, 170.0,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for i in -20..=20 {
            let base = i as f64;
            push_unique(&mut inputs, base + 0.25);
            push_unique(&mut inputs, base + 0.5);
            push_unique(&mut inputs, base + 0.75);
        }
        inputs
    }

    #[cfg(feature = "mpfr")]
    fn tgamma_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            -10.5, -9.5, -4.5, -3.5, -2.5, -1.5, -0.5, -4.0, -3.0, -2.0, -1.0, -0.0, 0.0, 0.1, 0.5,
            1.0, 1.5, 2.0, 3.0, 10.0, 50.0, 100.0, 170.0,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for i in -20..=20 {
            let base = i as f64;
            push_unique(&mut inputs, base + 0.25);
            push_unique(&mut inputs, base + 0.5);
            push_unique(&mut inputs, base + 0.75);
        }
        inputs
    }

    fn logb_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            f64::MIN_POSITIVE,
            -f64::MIN_POSITIVE,
            f64::from_bits(1),
            -f64::from_bits(1),
            1e-300,
            -1e-300,
            1e-10,
            -1e-10,
            1.0,
            -1.0,
            2.0,
            -2.0,
            1024.0,
            -1024.0,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for i in -100..=100 {
            let x = (i as f64) * 0.25;
            if x != 0.0 {
                push_unique(&mut inputs, x);
            }
        }
        inputs
    }

    fn ilogb_inputs() -> Vec<f64> {
        logb_inputs()
    }

    fn modf_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            0.0,
            -0.0,
            0.5,
            -0.5,
            1.5,
            -1.5,
            10.25,
            -10.25,
            1e20,
            -1e20,
            f64::MIN_POSITIVE,
            -f64::MIN_POSITIVE,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for i in -100..=100 {
            push_unique(&mut inputs, (i as f64) * 0.1);
        }
        inputs
    }

    fn rounding_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            -3.5,
            -2.5,
            -1.5,
            -1.0,
            -0.9,
            -0.5,
            -0.1,
            -0.0,
            0.0,
            0.1,
            0.5,
            0.9,
            1.0,
            1.5,
            2.5,
            3.5,
            1e6,
            -1e6,
            2f64.powi(52),
            -2f64.powi(52),
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for i in -100..=100 {
            push_unique(&mut inputs, (i as f64) * 0.25);
        }
        // The i64 range edges: -2^63 is in range, 2^63 is not.
        let two63 = pow2(63);
        for x in [two63, two63.next_down(), two63.next_up(), pow2(62)] {
            push_unique(&mut inputs, x);
            push_unique(&mut inputs, -x);
        }
        inputs
    }

    fn scaling_inputs() -> Vec<f64> {
        let mut inputs = Vec::new();
        let specials = [
            0.0,
            -0.0,
            f64::MIN_POSITIVE,
            -f64::MIN_POSITIVE,
            1e-300,
            -1e-300,
            1e-10,
            -1e-10,
            1.0,
            -1.0,
            2.0,
            -2.0,
            1024.0,
            -1024.0,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ];
        for &x in &specials {
            push_unique(&mut inputs, x);
        }
        for i in -100..=100 {
            push_unique(&mut inputs, (i as f64) * 0.5);
        }
        inputs
    }

    fn scalbn_inputs() -> Vec<(f64, i32)> {
        vec![
            (1.0, 0),
            (1.0, 1),
            (1.0, -1),
            (1e-300, 10),
            (1e-300, -10),
            (1e300, -10),
            (-2.5, 3),
            (-2.5, -3),
        ]
    }

    fn scalbln_inputs() -> Vec<(f64, i64)> {
        vec![
            (1.0, 0),
            (1.0, 1),
            (1.0, -1),
            (1e-300, 10),
            (1e-300, -10),
            (1e300, -10),
            (-2.5, 3),
            (-2.5, -3),
            (1.0, i64::from(i32::MAX)),
            (1.0, i64::from(i32::MIN)),
        ]
    }

    fn remquo_inputs() -> Vec<(f64, f64)> {
        vec![
            (5.3, 2.0),
            (-5.3, 2.0),
            (5.3, -2.0),
            (-5.3, -2.0),
            (1.0, 0.5),
            (10.0, 3.0),
            (1e-10, 1e-3),
            (1e10, 3.0),
            (-23762.75, 374.0),
            (15.5, 2.0),
            (1e300, 3.0),
            (f64::MAX, f64::from_bits(1)),
            (f64::from_bits(0x000f_ffff_ffff_ffff), f64::from_bits(3)),
            (1.0, f64::INFINITY),
            (-0.0, 1.0),
            (f64::INFINITY, 1.0),
            (1.0, 0.0),
            (f64::NAN, 1.0),
        ]
    }

    fn fma_inputs() -> Vec<(f64, f64, f64)> {
        vec![
            (0.0, 0.0, 0.0),
            (1.0, 2.0, 3.0),
            (-1.0, 2.0, 3.0),
            (1e300, 1e-300, 1.0),
            (1e200, 1e200, f64::NEG_INFINITY),
            (1.2345, 6.789, -3.21),
        ]
    }

    fn fdim_inputs() -> Vec<(f64, f64)> {
        vec![
            (0.0, 0.0),
            (-0.0, 0.0),
            (1.0, 2.0),
            (2.0, 1.0),
            (-1.0, -2.0),
            (5.3, 2.1),
            (-5.3, 2.1),
            (1e20, 3.0),
        ]
    }

    fn fmax_inputs() -> Vec<(f64, f64)> {
        vec![
            (0.0, -0.0),
            (-0.0, 0.0),
            (1.0, 2.0),
            (-1.0, -2.0),
            (f64::NAN, 1.0),
            (1.0, f64::NAN),
            (f64::NAN, f64::NAN),
        ]
    }

    fn fmin_inputs() -> Vec<(f64, f64)> {
        vec![
            (0.0, -0.0),
            (-0.0, 0.0),
            (1.0, 2.0),
            (-1.0, -2.0),
            (f64::NAN, 1.0),
            (1.0, f64::NAN),
            (f64::NAN, f64::NAN),
        ]
    }

    fn nextafter_inputs() -> Vec<(f64, f64)> {
        vec![
            (0.0, 1.0),
            (0.0, -1.0),
            (-0.0, 1.0),
            (1.0, 2.0),
            (1.0, 0.0),
            (-1.0, -2.0),
            (-1.0, 0.0),
            (1e-300, 0.0),
            (-1e-300, 0.0),
        ]
    }

    fn fmod_inputs() -> Vec<(f64, f64)> {
        vec![
            (0.0, 1.0),
            (-0.0, 1.0),
            (1.0, 0.5),
            (1.5, 0.5),
            (-1.5, 0.5),
            (5.3, 2.1),
            (-5.3, 2.1),
            (1e20, 3.0),
            (1e-10, 1e-12),
            (1e-10, 1e-6),
            (1.0, 1.0),
            (2.0, 3.0),
            (-2.0, 3.0),
        ]
    }

    fn remainder_inputs() -> Vec<(f64, f64)> {
        vec![
            (0.0, 1.0),
            (-0.0, 1.0),
            (1.0, 0.5),
            (1.5, 0.5),
            (-1.5, 0.5),
            (5.3, 2.1),
            (-5.3, 2.1),
            (1e20, 3.0),
            (1e-10, 1e-12),
            (1.0, 1.0),
            (2.0, 3.0),
            (-2.0, 3.0),
        ]
    }

    #[cfg(not(target_family = "wasm"))]
    fn glibc_for_test(enable_var: &str) -> Option<Library> {
        std::env::var_os(enable_var)?;
        let path = std::env::var_os("FASTMATHS_GLIBC_LIBM").unwrap_or_else(|| "libm.so.6".into());
        Some(
            unsafe { Library::new(&path) }
                .unwrap_or_else(|err| panic!("load glibc {path:?}: {err}")),
        )
    }

    #[cfg(all(not(feature = "mpfr"), not(target_family = "wasm")))]
    fn glibc_lib_any() -> Option<&'static Library> {
        static LIB: OnceLock<Option<Library>> = OnceLock::new();
        LIB.get_or_init(|| {
            if let Ok(path) = std::env::var("FASTMATHS_GLIBC_LIBM") {
                if Path::new(&path).exists() {
                    if let Ok(lib) = unsafe { Library::new(&path) } {
                        return Some(lib);
                    }
                }
            }
            let candidates = [
                "/lib/x86_64-linux-gnu/libm.so.6",
                "/usr/lib/x86_64-linux-gnu/libm.so.6",
                "libm.so.6",
            ];
            for path in candidates {
                if let Ok(lib) = unsafe { Library::new(path) } {
                    return Some(lib);
                }
            }
            None
        })
        .as_ref()
    }

    #[cfg(all(not(feature = "mpfr"), not(target_family = "wasm")))]
    fn glibc_sym_f64(name: &'static [u8]) -> Option<unsafe extern "C" fn(f64) -> f64> {
        let lib = glibc_lib_any()?;
        unsafe {
            lib.get::<unsafe extern "C" fn(f64) -> f64>(name)
                .ok()
                .map(|s| *s)
        }
    }

    #[cfg(all(not(feature = "mpfr"), not(target_family = "wasm")))]
    fn glibc_sym_f64_f64(name: &'static [u8]) -> Option<unsafe extern "C" fn(f64, f64) -> f64> {
        let lib = glibc_lib_any()?;
        unsafe {
            lib.get::<unsafe extern "C" fn(f64, f64) -> f64>(name)
                .ok()
                .map(|s| *s)
        }
    }

    #[cfg(all(not(feature = "mpfr"), not(target_family = "wasm")))]
    fn glibc_sym_i64(name: &'static [u8]) -> Option<unsafe extern "C" fn(f64) -> i64> {
        let lib = glibc_lib_any()?;
        unsafe {
            lib.get::<unsafe extern "C" fn(f64) -> i64>(name)
                .ok()
                .map(|s| *s)
        }
    }

    // On wasm the system libm is wasi-libc's (musl), linked in directly. Rust
    // std's own asinh/acosh/atanh are too inaccurate near the domain edges to
    // be references.
    #[cfg(all(not(feature = "mpfr"), target_family = "wasm"))]
    mod wasi_libm {
        unsafe extern "C" {
            pub fn rint(x: f64) -> f64;
            pub fn nearbyint(x: f64) -> f64;
            pub fn tanh(x: f64) -> f64;
            pub fn asinh(x: f64) -> f64;
            pub fn acosh(x: f64) -> f64;
            pub fn atanh(x: f64) -> f64;
            pub fn remainder(x: f64, y: f64) -> f64;
        }
    }

    #[cfg(all(not(feature = "mpfr"), target_family = "wasm"))]
    fn glibc_sym_f64(name: &'static [u8]) -> Option<unsafe extern "C" fn(f64) -> f64> {
        use wasi_libm::*;
        match name {
            b"rint" => Some(rint),
            b"nearbyint" => Some(nearbyint),
            b"tanh" => Some(tanh),
            b"asinh" => Some(asinh),
            b"acosh" => Some(acosh),
            b"atanh" => Some(atanh),
            _ => None,
        }
    }

    #[cfg(all(not(feature = "mpfr"), target_family = "wasm"))]
    fn glibc_sym_f64_f64(name: &'static [u8]) -> Option<unsafe extern "C" fn(f64, f64) -> f64> {
        (name == b"remainder").then_some(wasi_libm::remainder as _)
    }

    // musl's lrint family returns other out-of-range values than glibc's
    // (which fastmaths follows): the std-based references encode glibc's.
    #[cfg(all(not(feature = "mpfr"), target_family = "wasm"))]
    fn glibc_sym_i64(_: &'static [u8]) -> Option<unsafe extern "C" fn(f64) -> i64> {
        None
    }

    #[cfg(not(target_family = "wasm"))]
    fn assert_ulp_eq_glibc(actual: f64, expected: f64, max_ulps: f64, context: &str) {
        // (assert_ulp_eq compares the signs of zeros.)
        assert_ulp_eq(actual, expected, max_ulps, context);
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn asin_acos_round_near_directed_boundaries() {
        use rug::float::Round;

        let mut inputs = vec![
            0x3fdf_ffff_ffff_ffff,
            0x3fe0_0000_0000_0000,
            0x3fe1_e000_0000_001a,
            0x3fe2_6727_7dd9_4714,
            0x3fed_a04a_13fa_aad4,
            0x3fef_ffff_ffff_ffff,
        ];
        for j in 0..64 {
            let midpoint = 1.0 - (f64::from(j) + 0.5) / 128.0;
            let bits = midpoint.to_bits();
            inputs.extend([bits - 1, bits, bits + 1]);
        }

        for bits in inputs {
            for x in [f64::from_bits(bits), -f64::from_bits(bits)] {
                let a = Float::with_val(MPFR_PREC, x).asin();
                let b = Float::with_val(MPFR_PREC, x).acos();
                for (mode, round) in [
                    (FE_TONEAREST, Round::Nearest),
                    (FE_DOWNWARD, Round::Down),
                    (FE_UPWARD, Round::Up),
                    (FE_TOWARDZERO, Round::Zero),
                ] {
                    let (asin, acos) = with_rounding_mode(mode, || {
                        let x = core::hint::black_box(x);
                        (fastmaths::asin(x), fastmaths::acos(x))
                    });
                    assert_eq!(
                        asin.to_bits(),
                        a.to_f64_round(round).to_bits(),
                        "asin({x}) in rounding mode {mode:#x}"
                    );
                    assert_eq!(
                        acos.to_bits(),
                        b.to_f64_round(round).to_bits(),
                        "acos({x}) in rounding mode {mode:#x}"
                    );
                }
            }
        }
    }

    fn rand_u64(state: &mut u64) -> u64 {
        const A: u64 = 6364136223846793005;
        const C: u64 = 1442695040888963407;
        *state = state.wrapping_mul(A).wrapping_add(C);
        *state
    }

    fn rand_f64_unit(state: &mut u64) -> f64 {
        let bits = rand_u64(state) >> 11;
        (bits as f64) / ((1u64 << 53) as f64)
    }

    #[cfg(not(target_family = "wasm"))]
    fn rand_range(state: &mut u64, min: f64, max: f64) -> f64 {
        min + (max - min) * rand_f64_unit(state)
    }

    #[cfg(not(target_family = "wasm"))]
    fn rand_f64_pos(state: &mut u64) -> f64 {
        let exp = (rand_u64(state) % 0x7fe) + 1;
        let mant = rand_u64(state) & 0x000f_ffff_ffff_ffff;
        f64::from_bits((exp << 52) | mant)
    }

    /// Correctly rounded results (MPFR) at inputs where the previous
    /// fdlibm-based asin/acos/atan/expm1, atan2 and the FMA hypot kernel
    /// were off by one ULP step, plus range-boundary values.
    #[test]
    fn invtrig_expm1_hypot_correctly_rounded_vectors() {
        type Unary = (fn(f64) -> f64, &'static str, f64, f64);
        type Binary = (fn(f64, f64) -> f64, &'static str, f64, f64, f64);
        let unary: [Unary; 12] = [
            (fastmaths::expm1, "expm1", 1.0, 1.718_281_828_459_045_3),
            (
                fastmaths::expm1,
                "expm1",
                -0.214_498_955_505_644_9,
                -0.193_054_345_418_358_5,
            ),
            (
                fastmaths::expm1,
                "expm1",
                709.7,
                1.654_984_027_680_264_4e308,
            ),
            (fastmaths::expm1, "expm1", -38.0, -1.0),
            (
                fastmaths::asin,
                "asin",
                0.215_050_876_495_699_76,
                0.216_743_924_922_395_94,
            ),
            (
                fastmaths::asin,
                "asin",
                -0.973_882_145_912_617_9,
                -1.341_744_616_444_679_3,
            ),
            (
                fastmaths::asin,
                "asin",
                0.963_639_984_846_939_9,
                1.300_305_962_206_147_7,
            ),
            (
                fastmaths::acos,
                "acos",
                0.134_650_298_976_784_5,
                1.435_735_787_754_107_3,
            ),
            (
                fastmaths::acos,
                "acos",
                -0.529_610_821_242_913_6,
                2.128_938_019_433_110_5,
            ),
            (
                fastmaths::acos,
                "acos",
                0.177_090_606_521_286_72,
                1.392_766_782_686_042,
            ),
            (
                fastmaths::atan,
                "atan",
                14.263_187_002_981_184,
                1.500_800_307_075_328,
            ),
            (
                fastmaths::atan,
                "atan",
                -1e300,
                -core::f64::consts::FRAC_PI_2,
            ),
        ];
        for (f, name, x, want) in unary {
            assert_eq!(f(x).to_bits(), want.to_bits(), "{name}({x:?})");
        }
        let binary: [Binary; 3] = [
            (
                fastmaths::atan2,
                "atan2",
                0.75,
                4.676_068_979_005_564,
                0.159_036_608_509_495_77,
            ),
            (
                fastmaths::atan2,
                "atan2",
                -84_566.702_291_749_3,
                287_943.732_513_478_7,
                -0.285_659_419_954_704_95,
            ),
            (
                fastmaths::hypot,
                "hypot",
                710.0,
                -110.508_309_038_145_11,
                718.548_597_080_580_3,
            ),
        ];
        for (f, name, x, y, want) in binary {
            assert_eq!(f(x, y).to_bits(), want.to_bits(), "{name}({x:?}, {y:?})");
        }
        // Range edges: exact values and signs.
        assert_eq!(fastmaths::asin(1.0), core::f64::consts::FRAC_PI_2);
        assert_eq!(fastmaths::asin(-0.0).to_bits(), (-0.0f64).to_bits());
        assert_eq!(fastmaths::acos(1.0).to_bits(), 0.0f64.to_bits());
        assert_eq!(fastmaths::acos(-1.0), core::f64::consts::PI);
        assert!(fastmaths::asin(1.0 + f64::EPSILON).is_nan());
        assert!(fastmaths::acos(f64::NAN).is_nan());
        assert!(fastmaths::atan(f64::NAN).is_nan());
        assert_eq!(fastmaths::expm1(-0.0).to_bits(), (-0.0f64).to_bits());
        assert_eq!(fastmaths::expm1(f64::NEG_INFINITY), -1.0);
        assert_eq!(fastmaths::expm1(710.0), f64::INFINITY);
    }

    #[test]
    fn exp_special_cases() {
        let nan = f64::NAN;
        let pos_inf = f64::INFINITY;
        let neg_inf = f64::NEG_INFINITY;

        assert!(fastmaths::exp(nan).is_nan());
        assert_eq!(fastmaths::exp(pos_inf), f64::INFINITY);
        assert_eq!(fastmaths::exp(neg_inf), 0.0);
        assert_eq!(fastmaths::exp(0.0).to_bits(), 1.0f64.to_bits());
        assert_eq!(fastmaths::exp(-0.0).to_bits(), 1.0f64.to_bits());
    }

    #[test]
    fn exp_matches_std_ulps() {
        let inputs = exp_inputs();

        for &x in &inputs {
            let actual = fastmaths::exp(x);
            let context = format!("exp({x})");
            assert_ulp_eq_exp(actual, x, MAX_ULP_TOL, &context);
        }
    }

    #[test]
    fn ln_special_cases() {
        let nan = f64::NAN;
        let pos_inf = f64::INFINITY;

        assert!(fastmaths::ln(nan).is_nan());
        assert_eq!(fastmaths::ln(pos_inf), f64::INFINITY);
        assert_eq!(fastmaths::ln(0.0), f64::NEG_INFINITY);
        assert_eq!(fastmaths::ln(-0.0), (-0.0f64).ln());
        assert!(fastmaths::ln(-1.0).is_nan());
    }

    #[test]
    fn ln_matches_reference_ulps() {
        let inputs = ln_inputs();

        for &x in &inputs {
            let expected = ln_reference(x);
            let actual = fastmaths::ln(x);
            let context = format!("ln({x})");
            assert_ulp_eq(actual, expected, MAX_ULP_TOL, &context);
        }
    }

    #[test]
    fn log1p_special_cases() {
        assert!(fastmaths::log1p(f64::NAN).is_nan());
        assert_eq!(fastmaths::log1p(f64::INFINITY), f64::INFINITY);
        assert_eq!(fastmaths::log1p(0.0).to_bits(), 0.0f64.to_bits());
        assert_eq!(fastmaths::log1p(-0.0).to_bits(), (-0.0f64).to_bits());
        assert_eq!(fastmaths::log1p(-1.0), f64::NEG_INFINITY);
        assert!(fastmaths::log1p(-1.5).is_nan());
    }

    #[test]
    fn log1p_matches_reference_ulps() {
        for &x in &log1p_inputs() {
            let expected = log1p_reference(x);
            let actual = fastmaths::log1p(x);
            assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("log1p({x})"));
        }
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn log1p_rounds_across_reduction_boundaries() {
        use rug::float::Round;

        for center in [-0.5f64, -0.3125, -0.0625, 0.0625, 0.375, 0.5, 1.0] {
            for offset in -4..=4 {
                let x = f64::from_bits(center.to_bits().wrapping_add_signed(offset));
                let expected = Float::with_val(MPFR_PREC, x).ln_1p();
                for (mode, round) in [
                    (FE_DOWNWARD, Round::Down),
                    (FE_UPWARD, Round::Up),
                    (FE_TOWARDZERO, Round::Zero),
                ] {
                    let actual =
                        with_rounding_mode(mode, || fastmaths::log1p(core::hint::black_box(x)));
                    assert_eq!(
                        actual.to_bits(),
                        expected.to_f64_round(round).to_bits(),
                        "log1p({x}) in rounding mode {mode:#x}"
                    );
                }
            }
        }
    }

    #[test]
    fn rounding_special_cases() {
        assert!(fastmaths::floor(f64::NAN).is_nan());
        assert!(fastmaths::ceil(f64::NAN).is_nan());
        assert!(fastmaths::trunc(f64::NAN).is_nan());
        assert!(fastmaths::round(f64::NAN).is_nan());
        assert!(fastmaths::rint(f64::NAN).is_nan());
        assert!(fastmaths::nearbyint(f64::NAN).is_nan());

        assert_eq!(fastmaths::floor(f64::INFINITY), f64::INFINITY);
        assert_eq!(fastmaths::ceil(f64::INFINITY), f64::INFINITY);
        assert_eq!(fastmaths::trunc(f64::INFINITY), f64::INFINITY);
        assert_eq!(fastmaths::round(f64::INFINITY), f64::INFINITY);
        assert_eq!(fastmaths::rint(f64::INFINITY), f64::INFINITY);
        assert_eq!(fastmaths::nearbyint(f64::INFINITY), f64::INFINITY);

        assert_eq!(fastmaths::floor(f64::NEG_INFINITY), f64::NEG_INFINITY);
        assert_eq!(fastmaths::ceil(f64::NEG_INFINITY), f64::NEG_INFINITY);
        assert_eq!(fastmaths::trunc(f64::NEG_INFINITY), f64::NEG_INFINITY);
        assert_eq!(fastmaths::round(f64::NEG_INFINITY), f64::NEG_INFINITY);
        assert_eq!(fastmaths::rint(f64::NEG_INFINITY), f64::NEG_INFINITY);
        assert_eq!(fastmaths::nearbyint(f64::NEG_INFINITY), f64::NEG_INFINITY);

        assert_eq!(fastmaths::trunc(-0.0).to_bits(), (-0.0_f64).to_bits());
        assert_eq!(fastmaths::ceil(-0.3).to_bits(), (-0.0_f64).to_bits());
        assert_eq!(fastmaths::round(-0.3).to_bits(), (-0.0_f64).to_bits());
        assert_eq!(fastmaths::rint(-0.3).to_bits(), (-0.0_f64).to_bits());
    }

    #[test]
    fn rounding_matches_reference_bits() {
        type Case = (&'static str, fn(f64) -> f64, fn(f64) -> f64);
        let cases: [Case; 6] = [
            ("floor", fastmaths::floor, floor_reference),
            ("ceil", fastmaths::ceil, ceil_reference),
            ("trunc", fastmaths::trunc, trunc_reference),
            ("round", fastmaths::round, round_reference),
            ("rint", fastmaths::rint, rint_reference),
            ("nearbyint", fastmaths::nearbyint, nearbyint_reference),
        ];
        for &x in &rounding_inputs() {
            for (name, f, reference) in cases {
                assert_bits_eq(f(x), reference(x), &format!("{name}({x:e})"));
            }
        }
    }

    #[test]
    fn int_rounding_matches_reference() {
        for &x in &rounding_inputs() {
            assert_eq!(fastmaths::lrint(x), lrint_reference(x), "lrint({x})");
            assert_eq!(fastmaths::llrint(x), llrint_reference(x), "llrint({x})");
            assert_eq!(fastmaths::lround(x), lround_reference(x), "lround({x})");
            assert_eq!(fastmaths::llround(x), llround_reference(x), "llround({x})");
        }
    }

    #[test]
    fn copysign_fabs_special_cases() {
        assert_eq!(fastmaths::fabs(-0.0).to_bits(), 0.0f64.to_bits());
        assert_eq!(
            fastmaths::copysign(1.0, -0.0).to_bits(),
            (-1.0f64).to_bits()
        );
        assert!(fastmaths::fabs(f64::NAN).is_nan());
    }

    #[test]
    fn copysign_fabs_matches_reference() {
        let inputs = [
            (1.0, 1.0),
            (1.0, -1.0),
            (-1.0, 1.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (-0.0, 1.0),
            (1e-300, -1.0),
            (-1e-300, 1.0),
            (1e6, -1e6),
        ];
        for &(x, y) in &inputs {
            let actual = fastmaths::copysign(x, y);
            let expected = copysign_reference(x, y);
            assert_eq!(
                actual.to_bits(),
                expected.to_bits(),
                "copysign({x}, {y}) expected {expected}, got {actual}"
            );
        }
        for &(x, _) in &inputs {
            let actual = fastmaths::fabs(x);
            let expected = fabs_reference(x);
            if expected.is_nan() {
                assert!(actual.is_nan(), "fabs({x}) expected NaN");
            } else {
                assert_eq!(
                    actual.to_bits(),
                    expected.to_bits(),
                    "fabs({x}) expected {expected}, got {actual}"
                );
            }
        }
    }

    #[test]
    fn fma_matches_reference_bits() {
        for &(x, y, z) in &fma_inputs() {
            let actual = fastmaths::fma(x, y, z);
            let expected = fma_reference(x, y, z);
            assert_bits_eq(actual, expected, &format!("fma({x}, {y}, {z})"));
        }
    }

    #[test]
    fn scaling_special_cases() {
        let (m, e) = fastmaths::frexp(0.0);
        assert_eq!(m.to_bits(), 0.0f64.to_bits());
        assert_eq!(e, 0);
        let (m, e) = fastmaths::frexp(f64::INFINITY);
        assert_eq!(m, f64::INFINITY);
        assert_eq!(e, 0);
        assert_eq!(fastmaths::ldexp(f64::INFINITY, 5), f64::INFINITY);
        assert_eq!(fastmaths::scalbn(f64::INFINITY, -5), f64::INFINITY);
    }

    #[test]
    fn scaling_matches_reference_bits() {
        for &x in &scaling_inputs() {
            let (m_a, e_a) = fastmaths::frexp(x);
            let (m_e, e_e) = frexp_reference(x);
            assert_bits_eq(m_a, m_e, &format!("frexp({x}) mantissa"));
            assert_eq!(e_a, e_e, "frexp({x}) exponent");
        }
        for &(x, n) in &scalbn_inputs() {
            let actual = fastmaths::scalbn(x, n);
            let expected = scalbn_reference(x, n);
            assert_bits_eq(actual, expected, &format!("scalbn({x},{n})"));
            let actual = fastmaths::ldexp(x, n);
            let expected = ldexp_reference(x, n);
            assert_bits_eq(actual, expected, &format!("ldexp({x},{n})"));
        }
        for &(x, n) in &scalbln_inputs() {
            let actual = fastmaths::scalbln(x, n);
            let expected = scalbln_reference(x, n);
            assert_bits_eq(actual, expected, &format!("scalbln({x},{n})"));
        }
    }

    #[test]
    fn remquo_matches_reference_bits() {
        for &(x, y) in &remquo_inputs() {
            let (actual_r, actual_q) = fastmaths::remquo(x, y);
            let (expected_r, expected_q) = remquo_reference(x, y);
            assert_bits_eq(actual_r, expected_r, &format!("remquo({x}, {y})"));
            assert_eq!(actual_q, expected_q, "remquo({x}, {y}) quotient");
        }
        // glibc's quotient is 8 (not 0) when the rounded quotient is a
        // nonzero multiple of 8 reached by rounding up.
        for (x, y, r, q) in [
            (-23762.75, 374.0, 173.25, -8),
            (15.5, 2.0, -0.5, 8),
            (-15.5, -2.0, 0.5, 8),
            (7.5, 1.0, -0.5, 8),
            (8.5, 1.0, 0.5, 0),
            (9.0, 1.0, 0.0, 1),
            (-2.0, 2.0, -0.0, -1),
        ] {
            let (got_r, got_q) = fastmaths::remquo(x, y);
            assert_bits_eq(got_r, r, &format!("remquo({x}, {y})"));
            assert_eq!(got_q, q, "remquo({x}, {y}) quotient");
            assert_eq!(remquo_reference(x, y), (r, q), "reference remquo({x}, {y})");
        }
    }

    #[test]
    fn exp2_special_cases() {
        assert!(fastmaths::exp2(f64::NAN).is_nan());
        assert_eq!(fastmaths::exp2(f64::INFINITY), f64::INFINITY);
        assert_eq!(fastmaths::exp2(f64::NEG_INFINITY), 0.0);
        assert_eq!(fastmaths::exp2(0.0).to_bits(), 1.0f64.to_bits());
        assert_eq!(fastmaths::exp2(-0.0).to_bits(), 1.0f64.to_bits());
    }

    #[test]
    fn exp2_matches_reference_ulps() {
        for &x in &exp2_inputs() {
            let actual = fastmaths::exp2(x);
            let expected = exp2_reference(x);
            assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("exp2({x})"));
        }
    }

    #[test]
    fn expm1_special_cases() {
        assert!(fastmaths::expm1(f64::NAN).is_nan());
        assert_eq!(fastmaths::expm1(f64::INFINITY), f64::INFINITY);
        assert_eq!(fastmaths::expm1(f64::NEG_INFINITY), -1.0);
        assert_eq!(fastmaths::expm1(0.0).to_bits(), 0.0f64.to_bits());
        assert_eq!(fastmaths::expm1(-0.0).to_bits(), (-0.0f64).to_bits());
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn expm1_rounds_tiny_inputs_and_raises_flags() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;
        use rug::float::Round;

        #[cfg(target_arch = "x86_64")]
        let (underflow, inexact) = (1 << 4, 1 << 5);
        #[cfg(target_arch = "aarch64")]
        let (underflow, inexact) = (1 << 3, 1 << 4);
        for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
            let round = match mode {
                FE_DOWNWARD => Round::Down,
                FE_UPWARD => Round::Up,
                FE_TOWARDZERO => Round::Zero,
                _ => Round::Nearest,
            };
            for x in [
                0.0,
                f64::from_bits(1),
                f64::MIN_POSITIVE.next_down(),
                f64::MIN_POSITIVE,
                f64::MIN_POSITIVE.next_up(),
                f64::from_bits(0x3c8f_ffff_ffff_ffff),
            ] {
                for x in [x, -x] {
                    let mut reference = Float::with_val(MPFR_PREC, x);
                    // Directed evaluation keeps the sign of the correction
                    // even when its magnitude is below the MPFR precision.
                    reference.exp_m1_round(round);
                    let expected = reference.to_f64_round(round);
                    let (actual, flags) = with_rounding_mode(mode, || {
                        with_ieee_flags(|| fastmaths::expm1(black_box(x)))
                    });
                    let expected_flags = if x == 0.0 {
                        0
                    } else if x.abs() < f64::MIN_POSITIVE
                        || (x == -f64::MIN_POSITIVE
                            && (cfg!(target_arch = "aarch64")
                                || matches!(mode, FE_UPWARD | FE_TOWARDZERO)))
                    {
                        underflow | inexact
                    } else {
                        inexact
                    };
                    assert_eq!(
                        actual.to_bits(),
                        expected.to_bits(),
                        "{x:e}, mode {mode:#x}"
                    );
                    assert_eq!(flags, expected_flags, "{x:e}, mode {mode:#x}");
                }
            }
        }
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn expm1_rounds_at_boundaries_and_hard_inputs() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;
        use rug::float::Round;

        #[cfg(target_arch = "x86_64")]
        let inexact = 1 << 5;
        #[cfg(target_arch = "aarch64")]
        let inexact = 1 << 4;
        let boundaries = (2..=256)
            .flat_map(|k| {
                let center = f64::from(k) / 256.0;
                [
                    center,
                    center - 1.0 / 512.0,
                    center - 1.0 / 67_108_864.0,
                    center + 0.5 / 67_108_864.0,
                    center + 1.0 / 67_108_864.0,
                ]
            })
            .flat_map(|x| [x.next_down(), x, x.next_up()])
            .flat_map(|x| [x, -x]);
        // These inputs rounded to the wrong adjacent value in a directed
        // mode with the previous compensated exponential.
        let hard_cases = [
            0x3f74_ff68_7de8_6607,
            0x3f90_9cea_4445_c337,
            0xbfdb_1783_4273_0794,
            0xbfa0_dd12_7efb_70ca,
        ]
        .map(f64::from_bits);
        let wide_boundaries = [
            -54.0 * core::f64::consts::LN_2,
            -16.0,
            -1.0,
            1.0,
            53.0 * core::f64::consts::LN_2,
            709.78,
        ]
        .into_iter()
        .flat_map(|x| [x.next_down(), x, x.next_up()]);
        for x in boundaries.chain(hard_cases).chain(wide_boundaries) {
            let reference = Float::with_val(MPFR_PREC, x).exp_m1();
            for (mode, round) in [
                (FE_TONEAREST, Round::Nearest),
                (FE_DOWNWARD, Round::Down),
                (FE_UPWARD, Round::Up),
                (FE_TOWARDZERO, Round::Zero),
            ] {
                let (actual, flags) =
                    with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::expm1(black_box(x))));
                let expected = reference.to_f64_round(round);
                assert_eq!(actual.to_bits(), expected.to_bits(), "{x:e}, {mode:#x}");
                assert_eq!(flags, inexact, "{x:e}, {mode:#x}");
            }
        }
    }

    #[test]
    fn expm1_matches_reference_ulps() {
        for &x in &expm1_inputs() {
            let actual = fastmaths::expm1(x);
            let expected = expm1_reference(x);
            assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("expm1({x})"));
        }
    }

    #[test]
    fn expm1_regression_for_sinh_case_seed() {
        let x = 1.7335082797141748_f64;
        let actual = fastmaths::expm1(x);
        let expected = expm1_reference(x);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("expm1({x})"));
    }

    #[test]
    fn log2_log10_special_cases() {
        assert!(fastmaths::log2(f64::NAN).is_nan());
        assert!(fastmaths::log10(f64::NAN).is_nan());
        assert_eq!(fastmaths::log2(f64::INFINITY), f64::INFINITY);
        assert_eq!(fastmaths::log10(f64::INFINITY), f64::INFINITY);
        assert_eq!(fastmaths::log2(0.0), f64::NEG_INFINITY);
        assert_eq!(fastmaths::log10(0.0), f64::NEG_INFINITY);
        assert!(fastmaths::log2(-1.0).is_nan());
        assert!(fastmaths::log10(-1.0).is_nan());
    }

    #[test]
    fn log2_log10_matches_reference_ulps() {
        for &x in &ln_inputs() {
            let actual = fastmaths::log2(x);
            let expected = log2_reference(x);
            assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("log2({x})"));

            let actual = fastmaths::log10(x);
            let expected = log10_reference(x);
            assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("log10({x})"));
        }
    }

    #[test]
    fn log10_regression_case_seed() {
        for x in [1.017_091_338_276_825_4, 0.749_999_999_999_997] {
            let actual = fastmaths::log10(x);
            let expected = log10_reference(x);
            assert_ulp_eq(
                actual,
                expected,
                DERIVED_ULP_TOL,
                &format_case("log10", x, "seed"),
            );
        }
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn logarithms_round_close_to_directed_boundaries() {
        use core::hint::black_box;
        use rug::float::Round;

        type Case = (fn(f64) -> f64, fn(Float) -> Float, u64);
        let cases: [Case; 8] = [
            (fastmaths::ln, Float::ln, 0x3fee_4ee0_9aed_65ac),
            (fastmaths::log2, Float::log2, 0x3fe8_f826_fb09_41ac),
            (fastmaths::log10, Float::log10, 0x400a_3364_156f_6824),
            // The normalized encoding of 2^-1023 has zero bits.
            (fastmaths::ln, Float::ln, 0x0008_0000_0000_0000),
            (fastmaths::log1p, Float::ln_1p, 0x3fb4_7e1a_d1db_6890),
            (fastmaths::log1p, Float::ln_1p, 0xbfea_0320_3a1a_23b0),
            // 1 + x can round to 1 in the tiny-input path.
            (fastmaths::log1p, Float::ln_1p, 0x3c90_0000_0000_0000),
            (fastmaths::log1p, Float::ln_1p, 0xbc90_0000_0000_0000),
        ];
        for (candidate, reference, bits) in cases {
            let x = f64::from_bits(bits);
            let want = reference(Float::with_val(MPFR_PREC, x));
            for (mode, round) in [
                (FE_DOWNWARD, Round::Down),
                (FE_UPWARD, Round::Up),
                (FE_TOWARDZERO, Round::Zero),
            ] {
                let got = with_rounding_mode(mode, || candidate(black_box(x)));
                assert_eq!(
                    got.to_bits(),
                    want.to_f64_round(round).to_bits(),
                    "x={bits:#018x}, mode {mode:#x}",
                );
            }
        }
    }

    #[test]
    fn tan_special_cases() {
        assert!(fastmaths::tan(f64::NAN).is_nan());
        assert!(fastmaths::tan(f64::INFINITY).is_nan());
        assert!(fastmaths::tan(f64::NEG_INFINITY).is_nan());
    }

    #[test]
    fn tan_matches_reference_ulps() {
        for &x in &tan_inputs() {
            let actual = fastmaths::tan(x);
            let expected = tan_reference(x);
            assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("tan({x})"));
        }
    }

    /// Reported inputs (large-argument reduction, a panic report, a
    /// downstream j0 crate, sincos' tiny-|x| cos) and their correctly rounded
    /// results: sin, cos, tan and the matching half of sincos must return
    /// them exactly (with MPFR the stored results are checked too).
    #[test]
    fn trig_report_vectors_match_correctly_rounded() {
        // (function, x, correctly rounded result), as bits.
        let cases: [(&str, u64, u64); 12] = [
            ("cos", 0x5dce_24ef_c842_0203, 0xbfc1_edf4_1cc6_461c),
            ("tan", 0x550a_8e76_3949_1c7d, 0x4005_1e37_0d75_bf1e),
            ("tan", 0xc3cb_6953_516f_f6b6, 0xc01f_23fa_3e2f_082a),
            ("tan", 0x7660_ee38_91ca_8622, 0x3fe8_23b5_18a4_fb85),
            ("sin", 1e100f64.to_bits(), 0xbfd8_5c5e_5b92_9359),
            ("sin", 0x4113_2ce9_0b32_173e, 0xbff0_0000_0000_0000),
            ("cos", 0xc0fe_2d0a_dd56_84a0, 0xbfe1_4f34_8fed_47b7),
            ("tan", 0x3fec_8afe_2727_5484, 0x3ff3_d54e_1e32_c6dc),
            ("sin", 0x7fec_071b_22fb_bafa, 0x3fe6_9ff0_8359_8c45),
            ("cos", 0x7fec_071b_22fb_bafa, 0xbfe6_a14c_446c_c932),
            ("cos", 0x3e4f_ffff_ffff_ffff, 0x3fef_ffff_ffff_ffff),
            ("cos", 0x3e48_0000_0000_0000, 0x3fef_ffff_ffff_ffff),
        ];
        let mut bad = Vec::new();
        for (name, xb, wb) in cases {
            let x = f64::from_bits(xb);
            let (got, half) = match name {
                "sin" => (fastmaths::sin(x), Some(fastmaths::sincos(x).0)),
                "cos" => (fastmaths::cos(x), Some(fastmaths::sincos(x).1)),
                _ => (fastmaths::tan(x), None),
            };
            for (label, v) in [(name, Some(got)), ("sincos", half)] {
                if let Some(v) = v.filter(|v| v.to_bits() != wb) {
                    bad.push(format!(
                        "{label} ({name}) at {xb:#018x}: {:#018x}, want {wb:#018x}",
                        v.to_bits()
                    ));
                }
            }
            #[cfg(feature = "mpfr")]
            {
                let mp = match name {
                    "sin" => mpfr_sin(x),
                    "cos" => mpfr_cos(x),
                    _ => mpfr_tan(x),
                };
                assert_eq!(
                    mp.rounded(Round::Nearest).to_bits(),
                    wb,
                    "{name}({xb:#018x}): stored result"
                );
            }
        }
        assert!(bad.is_empty(), "trig report vectors:\n{}", bad.join("\n"));
    }

    /// Reported trig inputs in the directed rounding modes (huge arguments,
    /// near multiples of pi/2, a panic report): sin, cos, tan and both
    /// halves of sincos within 0.6 ULP of the exact value (MPFR), and at
    /// most one step from the round-to-nearest result.
    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn trig_directed_rounding_regressions() {
        use core::hint::black_box;
        let inputs: [u64; 14] = [
            19.0f64.to_bits(),
            83.0f64.to_bits(),
            5.0f64.to_bits(),
            0x4113_2ce9_0b32_173e,
            0xc0fe_2d0a_dd56_84a0,
            0x3fec_8afe_2727_5484,
            0x614e_0845_0b39_fb1b,
            0x44ce_b50f_3e93_8157,
            0x6146_c2b7_e768_4e47,
            0x41eb_d4f5_e841_2d82,
            0x4223_aad7_8014_1c7c,
            0x417b_951f_1572_eba5,
            0x416b_951f_1572_eba5,
            0x7506_ac5b_262c_a1ff,
        ];
        let modes = [FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO];
        let mut bad = Vec::new();
        for xb in inputs {
            for x in [f64::from_bits(xb), -f64::from_bits(xb)] {
                for (name, f) in TRIG_FNS {
                    let near = f(black_box(x));
                    #[cfg(feature = "mpfr")]
                    let want = mpfr_trig(name, x);
                    for mode in modes {
                        let got = with_rounding_mode(mode, || f(black_box(x)));
                        if ulp_steps_between(got, near) > 1 {
                            bad.push(format!(
                                "{name}({x:e}) in mode {mode:#x}: {got:e}, nearest {near:e}"
                            ));
                        }
                        #[cfg(feature = "mpfr")]
                        {
                            let err = want.error(got);
                            if !want.within(got, 0.6) {
                                bad.push(format!(
                                    "{name}({x:e}) in mode {mode:#x}: {got:e}, error {err:.4} ULP"
                                ));
                            }
                        }
                    }
                }
            }
        }
        // Results reported wrong, correctly rounded in the given mode (one
        // step off is allowed).
        for (xb, mode, wb) in [
            (
                0x614e_0845_0b39_fb1bu64,
                FE_DOWNWARD,
                0x3fef_ffa2_9ff8_9070u64,
            ),
            (0x44ce_b50f_3e93_8157, FE_UPWARD, 0xbfef_ff82_b879_fcc3),
        ] {
            let x = f64::from_bits(xb);
            let want = f64::from_bits(wb);
            for (name, f) in TRIG_FNS.iter().filter(|(n, _)| n.ends_with("sin")) {
                let got = with_rounding_mode(mode, || f(black_box(x)));
                if ulp_steps_between(got, want) > 1 {
                    bad.push(format!(
                        "{name}({x:e}) in mode {mode:#x}: {got:e}, correctly rounded {want:e}"
                    ));
                }
            }
            #[cfg(feature = "mpfr")]
            {
                let round = match mode {
                    FE_DOWNWARD => rug::float::Round::Down,
                    _ => rug::float::Round::Up,
                };
                let mut v = Float::with_val(MPFR_PREC, x);
                v.sin_mut();
                assert_eq!(v.to_f64_round(round).to_bits(), wb, "sin({xb:#x}) stored");
            }
        }
        unsafe {
            assert_eq!(fegetround(), FE_TONEAREST, "rounding mode was not restored");
        }
        assert!(bad.is_empty(), "directed trig:\n{}", bad.join("\n"));
    }

    /// Bound on the true error (ULP) in the directed rounding modes, by
    /// function, over the whole domain: directed_rounding_all_functions_
    /// against_mpfr and the worst-case inputs. (glibc's errors in these
    /// modes, where above 1, in the comments.)
    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    fn directed_bound(name: &str) -> f64 {
        match name {
            // glibc: exp 1.18, exp2 1.21, exp10 1.13, pow 1.21, sinh 2.70,
            // cosh 2.11, tgamma 4.53, log1p 1.16
            // Trig targets near-nearest accuracy in every mode.
            "sin" | "cos" | "tan" | "sincos.sin" | "sincos.cos" => 0.6,
            _ => 1.0,
        }
    }

    /// Sample each distribution in all three directed modes. Correctly
    /// rounded functions and exceptional results must match the mode's bits.
    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn directed_rounding_all_functions_against_mpfr() {
        use core::hint::black_box;
        // (lo, hi, log-uniform, both signs)
        type Dist = (f64, f64, bool, bool);
        type Unary = (
            &'static str,
            fn(f64) -> f64,
            fn(f64) -> Reference,
            Dist,
            f64,
        );
        const N: usize = 1500;
        let unary: [Unary; 41] = [
            // name, f, MPFR reference, inputs, bound (// glibc's max error in
            // these modes, where above 1). Unmarked bounds of 1.0 hold.
            (
                "exp",
                fastmaths::exp,
                mpfr_exp,
                (-745.0, 709.7, false, false),
                1.0,
            ), // glibc 1.18
            (
                "exp2",
                fastmaths::exp2,
                mpfr_exp2,
                (-1074.0, 1023.9, false, false),
                1.0,
            ), // glibc 1.21
            (
                "exp10",
                fastmaths::exp10,
                mpfr_exp10,
                (-323.0, 308.2, false, false),
                1.0,
            ), // glibc 1.13
            (
                "expm1",
                fastmaths::expm1,
                mpfr_expm1,
                (1e-20, 709.0, true, true),
                1.0,
            ),
            (
                "expm1",
                fastmaths::expm1,
                mpfr_expm1,
                (-50.0, 2.0, false, false),
                1.0,
            ),
            (
                "ln",
                fastmaths::ln,
                mpfr_ln,
                (1e-307, 1e308, true, false),
                1.0,
            ), // glibc 1.00
            (
                "log2",
                fastmaths::log2,
                mpfr_log2,
                (1e-307, 1e308, true, false),
                1.0,
            ),
            (
                "log10",
                fastmaths::log10,
                mpfr_log10,
                (1e-307, 1e308, true, false),
                1.0,
            ),
            (
                "log1p",
                fastmaths::log1p,
                mpfr_log1p,
                (1e-20, 1e300, true, false),
                1.0,
            ), // glibc 1.16
            (
                "log1p",
                fastmaths::log1p,
                mpfr_log1p,
                (-0.999, 0.0, false, false),
                1.0,
            ), // glibc 1.16
            ("ln", fastmaths::ln, mpfr_ln, (0.3, 3.0, false, false), 1.0), // near 1
            (
                "log2",
                fastmaths::log2,
                mpfr_log2,
                (0.3, 3.0, false, false),
                1.0,
            ), // near 1
            (
                "log10",
                fastmaths::log10,
                mpfr_log10,
                (0.3, 3.0, false, false),
                1.0,
            ), // near 1
            (
                "log1p",
                fastmaths::log1p,
                mpfr_log1p,
                (-0.07, 0.07, false, false),
                1.0,
            ), // near 1
            (
                "sin",
                fastmaths::sin,
                mpfr_sin,
                (1e-10, 1e6, true, true),
                0.6,
            ), // glibc 0.51
            (
                "cos",
                fastmaths::cos,
                mpfr_cos,
                (1e-10, 1e6, true, true),
                0.6,
            ), // glibc 0.51
            (
                "tan",
                fastmaths::tan,
                mpfr_tan,
                (1e-10, 1e6, true, true),
                0.6,
            ), // glibc 0.54
            // The whole range (huge arguments need the long reduction).
            (
                "sin",
                fastmaths::sin,
                mpfr_sin,
                (1e-10, 1.7e308, true, true),
                directed_bound("sin"),
            ),
            (
                "cos",
                fastmaths::cos,
                mpfr_cos,
                (1e-10, 1.7e308, true, true),
                directed_bound("cos"),
            ),
            (
                "tan",
                fastmaths::tan,
                mpfr_tan,
                (1e-10, 1.7e308, true, true),
                directed_bound("tan"),
            ),
            (
                "sincos.sin",
                |x| fastmaths::sincos(x).0,
                mpfr_sin,
                (1e-10, 1.7e308, true, true),
                directed_bound("sin"),
            ),
            (
                "sincos.cos",
                |x| fastmaths::sincos(x).1,
                mpfr_cos,
                (1e-10, 1.7e308, true, true),
                directed_bound("cos"),
            ),
            (
                "asin",
                fastmaths::asin,
                mpfr_asin,
                (-1.0, 1.0, false, false),
                1.0,
            ),
            (
                "acos",
                fastmaths::acos,
                mpfr_acos,
                (-1.0, 1.0, false, false),
                1.0,
            ),
            (
                "atan",
                fastmaths::atan,
                mpfr_atan,
                (1e-20, 1e20, true, true),
                1.0,
            ),
            (
                "sinh",
                fastmaths::sinh,
                mpfr_sinh,
                (1e-10, 709.0, true, true),
                1.0,
            ), // glibc 2.70
            (
                "cosh",
                fastmaths::cosh,
                mpfr_cosh,
                (1e-10, 709.0, true, true),
                1.0,
            ), // glibc 2.11
            (
                "tanh",
                fastmaths::tanh,
                mpfr_tanh,
                (1e-20, 20.0, true, true),
                1.0,
            ),
            (
                "asinh",
                fastmaths::asinh,
                mpfr_asinh,
                (1e-20, 1e300, true, true),
                1.0,
            ),
            (
                "acosh",
                fastmaths::acosh,
                mpfr_acosh,
                (1.0, 1e300, true, false),
                1.0,
            ),
            (
                "atanh",
                fastmaths::atanh,
                mpfr_atanh,
                (-1.0, 1.0, false, false),
                1.0,
            ), // glibc 2.75
            (
                "erf",
                fastmaths::erf,
                mpfr_erf,
                (1e-20, 6.0, true, true),
                1.0,
            ),
            (
                "erfc",
                fastmaths::erfc,
                mpfr_erfc,
                (-6.0, 27.0, false, false),
                1.0,
            ),
            (
                "cbrt",
                fastmaths::cbrt,
                mpfr_cbrt,
                (1e-300, 1e300, true, true),
                1.0,
            ),
            (
                "sqrt",
                fastmaths::sqrt,
                mpfr_sqrt,
                (1e-300, 1e300, true, false),
                1.0,
            ),
            (
                "lgamma",
                fastmaths::lgamma,
                mpfr_lgamma,
                (-50.0, 100.0, false, false),
                1.0,
            ),
            (
                "tgamma",
                fastmaths::tgamma,
                mpfr_tgamma,
                (-184.0, 171.62, false, false),
                1.0,
            ), // glibc 4.53
            (
                "atan2",
                |x| fastmaths::atan2(x, 0.75),
                |x| mpfr_atan2(x, 0.75),
                (1e-20, 1e20, true, true),
                1.0,
            ),
            (
                "hypot",
                |x| fastmaths::hypot(x, 3.5),
                |x| mpfr_hypot(x, 3.5),
                (1e-20, 1e20, true, true),
                1.0,
            ), // glibc 1.00
            (
                "pow",
                |y| fastmaths::pow(2.75, y),
                |y| mpfr_pow(2.75, y),
                (-600.0, 600.0, false, false),
                1.0,
            ), // glibc 1.21
            (
                "pow",
                |x| fastmaths::pow(x, -3.3),
                |x| mpfr_pow(x, -3.3),
                (1e-80, 1e80, true, false),
                1.0,
            ), // glibc 1.21
        ];
        let mut state = 0x5eed_d1ec_7ed0_0001u64;
        let mut draw = |(lo, hi, log, signed): Dist| {
            let u = rand_f64_unit(&mut state);
            let v = if log {
                (lo.ln() + u * (hi.ln() - lo.ln())).exp()
            } else {
                lo + u * (hi - lo)
            };
            if signed && rand_f64_unit(&mut state) < 0.5 {
                -v
            } else {
                v
            }
        };
        for (name, f, mp, dist, bound) in unary {
            for _ in 0..N {
                let x = draw(dist);
                let want = mp(x);

                for mode in [FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
                    let got = with_rounding_mode(mode, || f(black_box(x)));
                    // (A NaN result counts as an infinite error.)
                    let err = want.error(got);
                    let round = match mode {
                        FE_UPWARD => Round::Up,
                        FE_DOWNWARD => Round::Down,
                        _ => Round::Zero,
                    };
                    let directed = want.rounded(round);
                    if !directed.is_finite()
                        || !want.rounded(Round::Nearest).is_finite()
                        || matches!(name, "sqrt" | "cbrt")
                    {
                        assert_bits_eq(got, directed, &format!("{name}({x:e}), mode {mode:#x}"));
                        continue;
                    }
                    assert!(
                        want.within(got, bound),
                        "{name}({x:e}) mode {mode:#x}: {err:.17} ULP"
                    );
                }
            }
        }
    }

    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn lgamma_reflection_keeps_the_rounded_product() {
        // MPFR values for a cancellation in the reflection formula.
        let x = f64::from_bits(0xc004_3bd8_75e0_ed80);
        let down = 0xbfb5_9b44_485f_5237;
        let up = 0xbfb5_9b44_485f_5236;
        for (mode, want) in [
            (FE_TONEAREST, down),
            (FE_DOWNWARD, down),
            (FE_UPWARD, up),
            (FE_TOWARDZERO, up),
        ] {
            let got = with_rounding_mode(mode, || fastmaths::lgamma(core::hint::black_box(x)));
            assert_eq!(got.to_bits(), want, "lgamma({x:e}) mode {mode:#x}");
        }
    }

    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn asin_rounds_with_its_sign() {
        // The rounded-down and nearest MPFR results match for these
        // inputs. Cover the tiny, direct polynomial, and half-angle paths.
        for (x, bits) in [
            (f64::from_bits(1), 1),
            (f64::EPSILON, f64::EPSILON.to_bits()),
            (0.25, 0x3fd0_2be9_ce0b_87cd),
            (0.75, 0x3feb_2353_15c6_80dc),
        ] {
            let lo = f64::from_bits(bits);
            let hi = lo.next_up();
            for (mode, pos, neg) in [
                (FE_TONEAREST, lo, -lo),
                (FE_DOWNWARD, lo, -hi),
                (FE_UPWARD, hi, -lo),
                (FE_TOWARDZERO, lo, -lo),
            ] {
                for (x, want) in [(x, pos), (-x, neg)] {
                    let got =
                        with_rounding_mode(mode, || fastmaths::asin(core::hint::black_box(x)));
                    assert_eq!(got.to_bits(), want.to_bits(), "asin({x:e}) mode {mode:#x}");
                }
            }
        }
    }

    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn acos_rounds_pi_and_half_pi_in_the_active_mode() {
        for (x, nearest) in [(-1.0, PI), (-0.0, FRAC_PI_2), (0.0, FRAC_PI_2)] {
            for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
                let want = if mode == FE_UPWARD {
                    nearest.next_up()
                } else {
                    nearest
                };
                let got = with_rounding_mode(mode, || fastmaths::acos(core::hint::black_box(x)));
                assert_eq!(got.to_bits(), want.to_bits(), "acos({x:e}) mode {mode:#x}");
            }
        }
    }

    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn atan_and_atan2_round_signed_angles() {
        use core::f64::consts::FRAC_PI_4;
        use core::hint::black_box;

        for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
            for (sign, away) in [(1.0, mode == FE_UPWARD), (-1.0, mode == FE_DOWNWARD)] {
                let want = |lo: f64| (if away { lo.next_up() } else { lo }).copysign(sign);
                for (x, lo) in [
                    (1.0, FRAC_PI_4),
                    (f64::MAX, FRAC_PI_2),
                    (f64::INFINITY, FRAC_PI_2),
                ] {
                    let x = x.copysign(sign);
                    let got = with_rounding_mode(mode, || fastmaths::atan(black_box(x)));
                    assert_eq!(
                        got.to_bits(),
                        want(lo).to_bits(),
                        "atan({x:e}) mode {mode:#x}"
                    );
                }
                for (y, x, lo) in [
                    (1.0, 1.0, FRAC_PI_4),
                    (f64::INFINITY, f64::INFINITY, FRAC_PI_4),
                    (f64::INFINITY, f64::NEG_INFINITY, 3.0 * FRAC_PI_4),
                    (1.0, 0.0, FRAC_PI_2),
                    (1e60, 1.0, FRAC_PI_2),
                    (0.0, -0.0, PI),
                    (0.0, -1.0, PI),
                    (1e-60, -1.0, PI),
                ] {
                    let y = y.copysign(sign);
                    let got =
                        with_rounding_mode(mode, || fastmaths::atan2(black_box(y), black_box(x)));
                    assert_eq!(
                        got.to_bits(),
                        want(lo).to_bits(),
                        "atan2({y:e}, {x:e}) mode {mode:#x}"
                    );
                }
            }
        }
    }

    /// Functions whose result depends on the rounding mode by definition, or
    /// must not: rint, nearbyint, lrint and llrint round in the current
    /// direction (nearbyint without raising INEXACT); sqrt and fma are
    /// correctly rounded in it (compared with the hardware's); exact
    /// operations give the same bits in every mode.
    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn rounding_mode_semantics() {
        use core::hint::black_box;
        let mut xs = vec![
            0.5,
            1.5,
            2.5,
            -0.5,
            -1.5,
            -2.5,
            0.3,
            -0.3,
            1.2,
            -1.2,
            3.7,
            -3.7,
            1e-300,
            -1e-300,
            4_503_599_627_370_495.5,
            -4_503_599_627_370_495.5,
            2.0f64.powi(52),
            1e300,
            0.0,
            -0.0,
        ];
        let mut state = 0x0bad_5eed_0000_0001u64;
        for _ in 0..2000 {
            xs.push(rand_range(&mut state, -1e6, 1e6));
            xs.push(rand_range(&mut state, -4.0, 4.0));
        }
        // round half to even: the reference for round-to-nearest.
        let roundeven = |x: f64| {
            let r = x.round();
            if (r - x).abs() == 0.5 {
                2.0 * (x / 2.0).round()
            } else {
                r
            }
        };
        type ModeRef = (i32, fn(f64) -> f64);
        let modes: [ModeRef; 4] = [
            (FE_TONEAREST, roundeven),
            (FE_DOWNWARD, f64::floor),
            (FE_UPWARD, f64::ceil),
            (FE_TOWARDZERO, f64::trunc),
        ];
        for (mode, want) in modes {
            for &x in &xs {
                let w = want(x);
                let (r, n, l, ll) = with_rounding_mode(mode, || {
                    (
                        fastmaths::rint(black_box(x)),
                        fastmaths::nearbyint(black_box(x)),
                        fastmaths::lrint(black_box(x)),
                        fastmaths::llrint(black_box(x)),
                    )
                });
                assert_eq!(r.to_bits(), w.to_bits(), "rint({x:e}) in mode {mode:#x}");
                assert_eq!(
                    n.to_bits(),
                    w.to_bits(),
                    "nearbyint({x:e}) in mode {mode:#x}"
                );
                // (Out of range the result is unspecified: glibc's is checked
                // elsewhere.)
                if w.abs() < 9.2e18 {
                    assert_eq!(l, w as i64, "lrint({x:e}) in mode {mode:#x}");
                    assert_eq!(ll, w as i64, "llrint({x:e}) in mode {mode:#x}");
                }
                #[cfg(target_arch = "x86_64")]
                {
                    let (_, flags) = with_rounding_mode(mode, || {
                        crate::math::test_fenv::with_ieee_flags(|| {
                            fastmaths::nearbyint(black_box(x))
                        })
                    });
                    assert_eq!(
                        flags, 0,
                        "nearbyint({x:e}) raised {flags:#x} in mode {mode:#x}"
                    );
                }
            }
        }
        for mode in [FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
            for i in 0..xs.len() - 2 {
                let (x, y, z) = (xs[i], xs[i + 1] + 0.75, xs[i + 2] * 1e-3);
                let exact = |f: &dyn Fn() -> f64| {
                    let near = f();
                    (near.to_bits(), with_rounding_mode(mode, f).to_bits())
                };
                for (name, (near, got)) in [
                    ("fmod", exact(&|| fastmaths::fmod(black_box(x), y))),
                    (
                        "remainder",
                        exact(&|| fastmaths::remainder(black_box(x), y)),
                    ),
                    ("remquo", exact(&|| fastmaths::remquo(black_box(x), y).0)),
                    ("ldexp", exact(&|| fastmaths::ldexp(black_box(x), 3))),
                    ("frexp", exact(&|| fastmaths::frexp(black_box(x)).0)),
                    ("modf", exact(&|| fastmaths::modf(black_box(x)).0)),
                    (
                        "nextafter",
                        exact(&|| fastmaths::nextafter(black_box(x), y)),
                    ),
                    ("floor", exact(&|| fastmaths::floor(black_box(x)))),
                    ("ceil", exact(&|| fastmaths::ceil(black_box(x)))),
                    ("trunc", exact(&|| fastmaths::trunc(black_box(x)))),
                    ("round", exact(&|| fastmaths::round(black_box(x)))),
                ] {
                    assert_eq!(got, near, "{name}({x:e}, {y:e}) in mode {mode:#x}");
                }
                let (s, f, hs, hf) = with_rounding_mode(mode, || {
                    let a = x.abs() + 1e-3;
                    (
                        fastmaths::sqrt(black_box(a)),
                        fastmaths::fma(black_box(x), y, z),
                        black_box(a).sqrt(),
                        black_box(x).mul_add(y, z),
                    )
                });
                assert_eq!(s.to_bits(), hs.to_bits(), "sqrt({x:e}) in mode {mode:#x}");
                assert_eq!(
                    f.to_bits(),
                    hf.to_bits(),
                    "fma({x:e}, {y:e}, {z:e}) in mode {mode:#x}"
                );
            }
        }
    }

    /// Exact results raise no exception flags (glibc raises none for these;
    /// it does raise INEXACT for some other exact cases, e.g. cbrt(27) or
    /// pow(2, 10), which fastmaths may match).
    #[cfg(target_arch = "x86_64")]
    #[test]
    fn exact_results_raise_no_flags() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;
        type Case = (&'static str, f64, f64, fn(f64, f64) -> f64, f64);
        let cases: [Case; 56] = [
            ("sqrt", 4.0, 0.0, |x, _| fastmaths::sqrt(x), 2.0),
            ("exp", 0.0, 0.0, |x, _| fastmaths::exp(x), 1.0),
            ("exp2", 10.0, 0.0, |x, _| fastmaths::exp2(x), 1024.0),
            ("exp2", -3.0, 0.0, |x, _| fastmaths::exp2(x), 0.125),
            ("expm1", 0.0, 0.0, |x, _| fastmaths::expm1(x), 0.0),
            ("ln", 1.0, 0.0, |x, _| fastmaths::ln(x), 0.0),
            ("log10", 1.0, 0.0, |x, _| fastmaths::log10(x), 0.0),
            ("log1p", 0.0, 0.0, |x, _| fastmaths::log1p(x), 0.0),
            ("sin", 0.0, 0.0, |x, _| fastmaths::sin(x), 0.0),
            ("cos", 0.0, 0.0, |x, _| fastmaths::cos(x), 1.0),
            ("tan", 0.0, 0.0, |x, _| fastmaths::tan(x), 0.0),
            ("asin", 0.0, 0.0, |x, _| fastmaths::asin(x), 0.0),
            ("acos", 1.0, 0.0, |x, _| fastmaths::acos(x), 0.0),
            ("atan", 0.0, 0.0, |x, _| fastmaths::atan(x), 0.0),
            ("sinh", 0.0, 0.0, |x, _| fastmaths::sinh(x), 0.0),
            ("cosh", 0.0, 0.0, |x, _| fastmaths::cosh(x), 1.0),
            ("tanh", 0.0, 0.0, |x, _| fastmaths::tanh(x), 0.0),
            ("asinh", 0.0, 0.0, |x, _| fastmaths::asinh(x), 0.0),
            ("acosh", 1.0, 0.0, |x, _| fastmaths::acosh(x), 0.0),
            ("atanh", 0.0, 0.0, |x, _| fastmaths::atanh(x), 0.0),
            ("erf", 0.0, 0.0, |x, _| fastmaths::erf(x), 0.0),
            ("erfc", 0.0, 0.0, |x, _| fastmaths::erfc(x), 1.0),
            ("tgamma", 1.0, 0.0, |x, _| fastmaths::tgamma(x), 1.0),
            ("lgamma", 1.0, 0.0, |x, _| fastmaths::lgamma(x), 0.0),
            ("lgamma", 2.0, 0.0, |x, _| fastmaths::lgamma(x), 0.0),
            ("pow", 7.0, 0.0, fastmaths::pow, 1.0),
            ("hypot", 3.0, 4.0, fastmaths::hypot, 5.0),
            ("hypot", 5.0, 12.0, fastmaths::hypot, 13.0),
            ("atan2", 0.0, 1.0, fastmaths::atan2, 0.0),
            ("fmod", 7.5, 2.0, fastmaths::fmod, 1.5),
            ("remainder", 7.5, 2.0, fastmaths::remainder, -0.5),
            ("fma", 2.0, 3.0, |x, y| fastmaths::fma(x, y, 4.0), 10.0),
            ("fma", 0.5, -0.25, |x, y| fastmaths::fma(x, y, 0.125), 0.0),
            ("frexp", 8.0, 0.0, |x, _| fastmaths::frexp(x).0, 0.5),
            (
                "frexp.exp",
                8.0,
                0.0,
                |x, _| f64::from(fastmaths::frexp(x).1),
                4.0,
            ),
            ("frexp", pow2(-1070), 0.0, |x, _| fastmaths::frexp(x).0, 0.5),
            ("ldexp", 0.75, 0.0, |x, _| fastmaths::ldexp(x, 3), 6.0),
            ("ldexp", 1.0, 0.0, |x, _| fastmaths::ldexp(x, -1074), 5e-324),
            ("scalbn", 1.5, 0.0, |x, _| fastmaths::scalbn(x, -2), 0.375),
            (
                "scalbln",
                1.5,
                0.0,
                |x, _| fastmaths::scalbln(x, 10),
                1536.0,
            ),
            ("modf", 2.5, 0.0, |x, _| fastmaths::modf(x).0, 0.5),
            ("modf.int", 2.5, 0.0, |x, _| fastmaths::modf(x).1, 2.0),
            ("remquo", 7.5, 2.0, |x, y| fastmaths::remquo(x, y).0, -0.5),
            (
                "remquo.quo",
                7.5,
                2.0,
                |x, y| f64::from(fastmaths::remquo(x, y).1),
                4.0,
            ),
            (
                "ilogb",
                8.0,
                0.0,
                |x, _| f64::from(fastmaths::ilogb(x)),
                3.0,
            ),
            (
                "ilogb",
                5e-324,
                0.0,
                |x, _| f64::from(fastmaths::ilogb(x)),
                -1074.0,
            ),
            ("lrint", 3.0, 0.0, |x, _| fastmaths::lrint(x) as f64, 3.0),
            (
                "llrint",
                -4.0,
                0.0,
                |x, _| fastmaths::llrint(x) as f64,
                -4.0,
            ),
            ("lround", 2.5, 0.0, |x, _| fastmaths::lround(x) as f64, 3.0),
            (
                "llround",
                -2.5,
                0.0,
                |x, _| fastmaths::llround(x) as f64,
                -3.0,
            ),
            ("lround", 7.0, 0.0, |x, _| fastmaths::lround(x) as f64, 7.0),
            ("copysign", 1.5, -0.0, fastmaths::copysign, -1.5),
            ("fabs", -2.0, 0.0, |x, _| fastmaths::fabs(x), 2.0),
            ("sincos.sin", 0.0, 0.0, |x, _| fastmaths::sincos(x).0, 0.0),
            ("sincos.cos", 0.0, 0.0, |x, _| fastmaths::sincos(x).1, 1.0),
            ("sincos", -0.0, 0.0, |x, _| fastmaths::sincos(x).1, 1.0),
        ];
        for (name, x, y, f, want) in cases {
            let (got, flags) = with_ieee_flags(|| f(black_box(x), black_box(y)));
            assert_eq!(got, want, "{name}({x}, {y})");
            assert_eq!(flags, 0, "{name}({x}, {y}) raised {flags:#x}");
        }
    }

    /// The exception flags fastmaths raises never go beyond glibc's: no
    /// INVALID, DIVBYZERO, OVERFLOW or UNDERFLOW glibc does not raise, and no
    /// INEXACT from the exact functions (rounding, scaling, remainders, ...)
    /// where glibc raises none. FMA, nextafter and the scaling routines
    /// must match all five flags. Opt-in: needs the glibc libm (FASTMATHS_GLIBC_DIST).
    #[cfg(all(target_arch = "x86_64", target_os = "linux"))]
    #[test]
    fn fp_flags_within_glibc() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;
        let Some(lib) = glibc_for_test("FASTMATHS_GLIBC_DIST") else {
            return;
        };
        type CFn = unsafe extern "C" fn(f64) -> f64;
        type CFn2 = unsafe extern "C" fn(f64, f64) -> f64;
        let get1 = |n: &[u8]| -> CFn { unsafe { *lib.get::<CFn>(n).unwrap() } };
        let get2 = |n: &[u8]| -> CFn2 { unsafe { *lib.get::<CFn2>(n).unwrap() } };

        let sub = f64::from_bits(1);
        let mut vals = vec![
            0.0,
            -0.0,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
            1.0,
            -1.0,
            0.5,
            -0.5,
            1.5,
            2.5,
            -2.5,
            2.0,
            -2.0,
            3.0,
            0.1,
            -0.1,
            sub,
            -sub,
            f64::MIN_POSITIVE,
            -f64::MIN_POSITIVE,
            f64::MAX,
            -f64::MAX,
            1e300,
            -1e300,
            1e-300,
            710.0,
            -745.0,
            800.0,
            -800.0,
            -310.0,
            -323.5,
            -330.0,
            -349.0,
            -1023.5,
            -1074.5,
            1e22,
            4_503_599_627_370_495.5,
            9.2e18,
            -9.3e18,
            1e-310,
            0.75,
            1.0 + f64::EPSILON,
            1.0 - f64::EPSILON / 2.0,
            -170.5,
            171.7,
            1e-20,
            0.99999999,
            1.00000001,
            -1e-20,
            PI,
            f64::from_bits(0x7ff0_0000_0000_0001), // signaling NaNs
            f64::from_bits(0xfff4_0000_0000_0000),
        ];
        let specials = vals.len();
        let mut state = 0xdead_beef_cafe_f00du64;
        for _ in 0..3000 {
            // Any exponent, any mantissa, either sign.
            let r = rand_u64(&mut state);
            vals.push(f64::from_bits(
                r & !(0x7ffu64 << 52) | ((r >> 7) % 0x7ff) << 52,
            ));
        }
        for _ in 0..2000 {
            vals.push(
                rand_range(&mut state, -0.5, 0.5)
                    * 2f64.powi((rand_u64(&mut state) % 24) as i32 - 4),
            );
        }
        let mut pairs = Vec::new();
        for &a in &vals[..specials] {
            for &b in &vals[..specials] {
                pairs.push((a, b));
            }
        }
        for _ in 0..4000 {
            let i = (rand_u64(&mut state) % vals.len() as u64) as usize;
            let j = (rand_u64(&mut state) % vals.len() as u64) as usize;
            pairs.push((vals[i], vals[j]));
        }

        const HARD: u32 = 0b1_1101; // INVALID, DIVBYZERO, OVERFLOW, UNDERFLOW
        const UNDERFLOW: u32 = 0b1_0000;
        const INEXACT: u32 = 0b10_0000;
        let mut bad = Vec::new();
        let mut cmp = |name: &str, exact: bool, args: String, ours: u32, theirs: u32| {
            let extra_hard = ours & HARD & !theirs;
            // Also catch missing hard flags (INVALID, DIVBYZERO, OVERFLOW,
            // UNDERFLOW), allowing only functions where fastmaths produced an
            // exact subnormal (no INEXACT) on inputs where glibc raises a
            // spurious UNDERFLOW (exact subnormal powers in exp2/pow, or exact
            // cubes in cbrt).
            let exact_subnormal = matches!(name, "exp2" | "pow" | "cbrt") && (ours & INEXACT == 0);
            let missing_hard = (theirs & HARD & !ours)
                & if exact_subnormal {
                    !UNDERFLOW
                } else {
                    u32::MAX
                };
            let extra_inexact = exact && ours & INEXACT != 0 && theirs & INEXACT == 0;
            let require_all = matches!(name, "fma" | "nextafter" | "ldexp" | "scalbn" | "scalbln");
            if (extra_hard != 0
                || missing_hard != 0
                || extra_inexact
                || (require_all && ours != theirs))
                && bad.len() < 40
            {
                bad.push(format!("{name}({args}): ours {ours:#x}, glibc {theirs:#x}"));
            }
        };
        type Unary = (&'static str, &'static [u8], fn(f64) -> f64, bool);
        let unary: [Unary; 34] = [
            ("exp", b"exp", fastmaths::exp, false),
            ("exp2", b"exp2", fastmaths::exp2, false),
            ("exp10", b"exp10", fastmaths::exp10, false),
            ("expm1", b"expm1", fastmaths::expm1, false),
            ("ln", b"log", fastmaths::ln, false),
            ("log2", b"log2", fastmaths::log2, false),
            ("log10", b"log10", fastmaths::log10, false),
            ("log1p", b"log1p", fastmaths::log1p, false),
            ("sin", b"sin", fastmaths::sin, false),
            ("cos", b"cos", fastmaths::cos, false),
            ("tan", b"tan", fastmaths::tan, false),
            ("asin", b"asin", fastmaths::asin, false),
            ("acos", b"acos", fastmaths::acos, false),
            ("atan", b"atan", fastmaths::atan, false),
            ("sinh", b"sinh", fastmaths::sinh, false),
            ("cosh", b"cosh", fastmaths::cosh, false),
            ("tanh", b"tanh", fastmaths::tanh, false),
            ("asinh", b"asinh", fastmaths::asinh, false),
            ("acosh", b"acosh", fastmaths::acosh, false),
            ("atanh", b"atanh", fastmaths::atanh, false),
            ("cbrt", b"cbrt", fastmaths::cbrt, false),
            ("sqrt", b"sqrt", fastmaths::sqrt, false),
            ("erf", b"erf", fastmaths::erf, false),
            ("erfc", b"erfc", fastmaths::erfc, false),
            ("tgamma", b"tgamma", fastmaths::tgamma, false),
            ("lgamma", b"lgamma", fastmaths::lgamma, false),
            ("logb", b"logb", fastmaths::logb, true),
            ("floor", b"floor", fastmaths::floor, true),
            ("ceil", b"ceil", fastmaths::ceil, true),
            ("trunc", b"trunc", fastmaths::trunc, true),
            ("round", b"round", fastmaths::round, true),
            ("rint", b"rint", fastmaths::rint, true),
            ("nearbyint", b"nearbyint", fastmaths::nearbyint, true),
            ("sincos.sin", b"sin", |x| fastmaths::sincos(x).0, false),
        ];
        for (name, sym, f, exact) in unary {
            let g = get1(sym);
            for &x in &vals {
                let (_, ours) = with_ieee_flags(|| f(black_box(x)));
                let (_, theirs) = with_ieee_flags(|| unsafe { g(black_box(x)) });
                cmp(name, exact, format!("{x:e}"), ours, theirs);
            }
        }
        type Binary = (&'static str, &'static [u8], fn(f64, f64) -> f64, bool);
        let binary: [Binary; 9] = [
            ("pow", b"pow", fastmaths::pow, false),
            ("atan2", b"atan2", fastmaths::atan2, false),
            ("hypot", b"hypot", fastmaths::hypot, false),
            ("fmod", b"fmod", fastmaths::fmod, true),
            ("remainder", b"remainder", fastmaths::remainder, true),
            ("fdim", b"fdim", fastmaths::fdim, false),
            ("fmax", b"fmax", fastmaths::fmax, true),
            ("fmin", b"fmin", fastmaths::fmin, true),
            ("nextafter", b"nextafter", fastmaths::nextafter, true),
        ];
        for (name, sym, f, exact) in binary {
            let g = get2(sym);
            for &(x, y) in &pairs {
                let (_, ours) = with_ieee_flags(|| f(black_box(x), black_box(y)));
                let (_, theirs) = with_ieee_flags(|| unsafe { g(black_box(x), black_box(y)) });
                cmp(name, exact, format!("{x:e}, {y:e}"), ours, theirs);
            }
        }
        // The functions with other signatures: fma, the scaling and
        // decomposition functions, remquo, ilogb, the lrint family (with
        // in-range and out-of-range arguments), copysign, fabs and sincos.
        let flags = |f: &dyn Fn()| with_ieee_flags(f).1;
        unsafe {
            let fma: unsafe extern "C" fn(f64, f64, f64) -> f64 = *lib.get(b"fma").unwrap();
            for (i, &(x, y)) in pairs.iter().enumerate() {
                let z = vals[i % specials];
                let ours = flags(&|| {
                    black_box(fastmaths::fma(black_box(x), black_box(y), black_box(z)));
                });
                let theirs = flags(&|| {
                    black_box(fma(black_box(x), black_box(y), black_box(z)));
                });
                cmp("fma", false, format!("{x:e}, {y:e}, {z:e}"), ours, theirs);
            }
            let frexp: unsafe extern "C" fn(f64, *mut i32) -> f64 = *lib.get(b"frexp").unwrap();
            let modf: unsafe extern "C" fn(f64, *mut f64) -> f64 = *lib.get(b"modf").unwrap();
            let ilogb: unsafe extern "C" fn(f64) -> i32 = *lib.get(b"ilogb").unwrap();
            let fabs: unsafe extern "C" fn(f64) -> f64 = *lib.get(b"fabs").unwrap();
            let sincos: unsafe extern "C" fn(f64, *mut f64, *mut f64) =
                *lib.get(b"sincos").unwrap();
            type ToInt = (
                &'static str,
                fn(f64) -> i64,
                unsafe extern "C" fn(f64) -> i64,
            );
            let to_int: [ToInt; 4] = [
                ("lrint", fastmaths::lrint, *lib.get(b"lrint").unwrap()),
                ("llrint", fastmaths::llrint, *lib.get(b"llrint").unwrap()),
                ("lround", fastmaths::lround, *lib.get(b"lround").unwrap()),
                ("llround", fastmaths::llround, *lib.get(b"llround").unwrap()),
            ];
            for &x in &vals {
                let args = format!("{x:e}");
                let (mut e, mut ip, mut s, mut c) = (0i32, 0f64, 0f64, 0f64);
                let (e, ip, s, c): (*mut i32, *mut f64, *mut f64, *mut f64) =
                    (&mut e, &mut ip, &mut s, &mut c);
                let ours = flags(&|| {
                    black_box(fastmaths::frexp(black_box(x)));
                });
                let theirs = flags(&|| {
                    black_box(frexp(black_box(x), e));
                });
                cmp("frexp", true, args.clone(), ours, theirs);
                let ours = flags(&|| {
                    black_box(fastmaths::modf(black_box(x)));
                });
                let theirs = flags(&|| {
                    black_box(modf(black_box(x), ip));
                });
                cmp("modf", true, args.clone(), ours, theirs);
                let ours = flags(&|| {
                    black_box(fastmaths::ilogb(black_box(x)));
                });
                let theirs = flags(&|| {
                    black_box(ilogb(black_box(x)));
                });
                cmp("ilogb", true, args.clone(), ours, theirs);
                let ours = flags(&|| {
                    black_box(fastmaths::fabs(black_box(x)));
                });
                let theirs = flags(&|| {
                    black_box(fabs(black_box(x)));
                });
                cmp("fabs", true, args.clone(), ours, theirs);
                let ours = flags(&|| {
                    black_box(fastmaths::sincos(black_box(x)));
                });
                let theirs = flags(&|| {
                    sincos(black_box(x), s, c);
                    black_box((*s, *c));
                });
                cmp("sincos", false, args.clone(), ours, theirs);
                for (name, f, g) in to_int {
                    let ours = flags(&|| {
                        black_box(f(black_box(x)));
                    });
                    let theirs = flags(&|| {
                        black_box(g(black_box(x)));
                    });
                    cmp(name, false, args.clone(), ours, theirs);
                }
            }
            let ldexp: unsafe extern "C" fn(f64, i32) -> f64 = *lib.get(b"ldexp").unwrap();
            let scalbn: unsafe extern "C" fn(f64, i32) -> f64 = *lib.get(b"scalbn").unwrap();
            let scalbln: unsafe extern "C" fn(f64, i64) -> f64 = *lib.get(b"scalbln").unwrap();
            for &x in &vals[..specials] {
                for n in [-3000i64, -1100, -1075, -1074, -60, -1, 0, 1, 60, 1024, 3000] {
                    let args = format!("{x:e}, {n}");
                    let m = n as i32;
                    let ours = flags(&|| {
                        black_box(fastmaths::ldexp(black_box(x), black_box(m)));
                    });
                    let theirs = flags(&|| {
                        black_box(ldexp(black_box(x), black_box(m)));
                    });
                    cmp("ldexp", true, args.clone(), ours, theirs);
                    let ours = flags(&|| {
                        black_box(fastmaths::scalbn(black_box(x), black_box(m)));
                    });
                    let theirs = flags(&|| {
                        black_box(scalbn(black_box(x), black_box(m)));
                    });
                    cmp("scalbn", true, args.clone(), ours, theirs);
                    let ours = flags(&|| {
                        black_box(fastmaths::scalbln(black_box(x), black_box(n)));
                    });
                    let theirs = flags(&|| {
                        black_box(scalbln(black_box(x), black_box(n)));
                    });
                    cmp("scalbln", true, args, ours, theirs);
                }
            }
            let remquo: unsafe extern "C" fn(f64, f64, *mut i32) -> f64 =
                *lib.get(b"remquo").unwrap();
            let copysign: unsafe extern "C" fn(f64, f64) -> f64 = *lib.get(b"copysign").unwrap();
            for &(x, y) in &pairs {
                let args = format!("{x:e}, {y:e}");
                let mut q = 0i32;
                let q: *mut i32 = &mut q;
                let ours = flags(&|| {
                    black_box(fastmaths::remquo(black_box(x), black_box(y)));
                });
                let theirs = flags(&|| {
                    black_box(remquo(black_box(x), black_box(y), q));
                });
                cmp("remquo", true, args.clone(), ours, theirs);
                let ours = flags(&|| {
                    black_box(fastmaths::copysign(black_box(x), black_box(y)));
                });
                let theirs = flags(&|| {
                    black_box(copysign(black_box(x), black_box(y)));
                });
                cmp("copysign", true, args, ours, theirs);
            }
        }
        assert!(bad.is_empty(), "flags beyond glibc's:\n{}", bad.join("\n"));
    }

    /// Monotonic functions never step backwards between adjacent inputs, and
    /// odd/even functions are exactly symmetric, checked around every power
    /// of two, the implementations' branch points and random points (where a
    /// switch of table, polynomial or path most easily breaks either).
    #[test]
    fn monotonic_and_symmetric() {
        let step = |x: f64, k: i64| f64::from_bits((x.to_bits() as i64 + k) as u64);
        // (name, f, domain lo, hi, +1 increasing / -1 decreasing / 0 not
        // monotonic, odd/even)
        type Case = (&'static str, fn(f64) -> f64, f64, f64, i32, Option<bool>);
        let cases: [Case; 33] = [
            ("exp", fastmaths::exp, -745.0, 709.0, 1, None),
            ("exp2", fastmaths::exp2, -1074.0, 1023.0, 1, None),
            ("exp10", fastmaths::exp10, -323.0, 308.0, 1, None),
            ("expm1", fastmaths::expm1, -50.0, 709.0, 1, None),
            ("ln", fastmaths::ln, 1e-300, 1e300, 1, None),
            ("log2", fastmaths::log2, 1e-300, 1e300, 1, None),
            ("log10", fastmaths::log10, 1e-300, 1e300, 1, None),
            ("log1p", fastmaths::log1p, -0.999, 1e300, 1, None),
            ("sin", fastmaths::sin, -1.57, 1.57, 1, Some(true)),
            ("cos", fastmaths::cos, 0.0, 3.1, -1, Some(false)),
            ("tan", fastmaths::tan, -1.57, 1.57, 1, Some(true)),
            ("sincos.sin", TRIG_FNS[3].1, -1.57, 1.57, 1, Some(true)),
            ("sincos.cos", TRIG_FNS[4].1, 0.0, 3.1, -1, Some(false)),
            // Symmetry over the whole range.
            ("sin", fastmaths::sin, 0.0, f64::MAX, 0, Some(true)),
            ("cos", fastmaths::cos, 0.0, f64::MAX, 0, Some(false)),
            ("tan", fastmaths::tan, 0.0, f64::MAX, 0, Some(true)),
            ("sincos.sin", TRIG_FNS[3].1, 0.0, f64::MAX, 0, Some(true)),
            ("sincos.cos", TRIG_FNS[4].1, 0.0, f64::MAX, 0, Some(false)),
            ("asin", fastmaths::asin, -1.0, 1.0, 1, Some(true)),
            ("acos", fastmaths::acos, -1.0, 1.0, -1, None),
            ("atan", fastmaths::atan, -1e300, 1e300, 1, Some(true)),
            ("sinh", fastmaths::sinh, -709.0, 709.0, 1, Some(true)),
            ("cosh", fastmaths::cosh, 0.0, 709.0, 1, Some(false)),
            ("tanh", fastmaths::tanh, -30.0, 30.0, 1, Some(true)),
            ("asinh", fastmaths::asinh, -1e300, 1e300, 1, Some(true)),
            ("acosh", fastmaths::acosh, 1.0, 1e300, 1, None),
            ("atanh", fastmaths::atanh, -1.0, 1.0, 1, Some(true)),
            ("erf", fastmaths::erf, -7.0, 7.0, 1, Some(true)),
            ("erfc", fastmaths::erfc, -7.0, 28.0, -1, None),
            ("cbrt", fastmaths::cbrt, -1e300, 1e300, 1, Some(true)),
            ("sqrt", fastmaths::sqrt, 0.0, 1e300, 1, None),
            // Gamma increases right of its minimum at 1.4616...
            (
                "tgamma",
                fastmaths::tgamma,
                1.4616321449683623,
                171.0,
                1,
                None,
            ),
            (
                "lgamma",
                fastmaths::lgamma,
                1.4616321449683623,
                1e300,
                1,
                None,
            ),
        ];
        let mut centers: Vec<f64> = (-60..=12).map(|e| 2f64.powi(e)).collect();
        // Branch points: table and polynomial switches, path thresholds.
        centers.extend([
            0.126,
            0.855_469,
            0.25,
            0.75,
            1.0 / 128.0,
            1.0 / 64.0,
            128.0,
            38.816,
            0.414_213_562,
            0.292_893_219,
            19.061_546_540,
            0.921_875,
            0.843_75,
            1.25,
            2.857,
            5.9,
            6.0,
            27.2,
            0.984_375,
            core::f64::consts::LN_2,
            2.426_265,
            3.0,
            22.0,
            709.78,
            708.39,
            744.4,
            2f64.powi(66),
            1e6,
            1e12,
            1e20,
            1e100,
            1e300,
            f64::MAX,
        ]);
        let mut state = 0x6d6f_6e6f_746f_6e65u64;
        for _ in 0..100 {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            centers.push((state >> 11) as f64 / (1u64 << 53) as f64 * 40.0);
        }
        let points: Vec<f64> = centers.iter().flat_map(|&c| [c, -c]).collect();
        let mut bad = Vec::new();
        for (name, f, lo, hi, dir, parity) in cases {
            for &c in &points {
                for k in -64..64 {
                    if dir == 0 {
                        break;
                    }
                    let (a, b) = (step(c, k), step(c, k + 1));
                    if !(lo <= a && a < b && b <= hi) {
                        continue;
                    }
                    let (fa, fb) = (f(a), f(b));
                    if fa.is_nan() || fb.is_nan() || (dir > 0 && fb < fa) || (dir < 0 && fb > fa) {
                        bad.push(format!("{name}: f({a:e}) = {fa:e}, f({b:e}) = {fb:e}"));
                    }
                }
                if let Some(odd) = parity {
                    let x = c.abs();
                    if x == 0.0 || x > hi {
                        continue;
                    }
                    let (p, m) = (f(x), f(-x));
                    let want = if odd { (-p).to_bits() } else { p.to_bits() };
                    if m.to_bits() != want {
                        bad.push(format!("{name}: f({x:e}) = {p:e}, f(-x) = {m:e}"));
                    }
                }
            }
        }
        bad.truncate(20);
        assert!(bad.is_empty(), "monotonicity/symmetry:\n{}", bad.join("\n"));
    }

    /// The hardest-to-round inputs known for each function (CORE-MATH's
    /// worst-case lists; see worst_cases.rs). The correctly rounded functions
    /// must return the correctly rounded result exactly; the others at most
    /// one step from it, and (with MPFR) within their worst-case true error.
    /// sin and cos are also checked through sincos. In the directed rounding
    /// modes (with MPFR) every function stays within its directed bound.
    #[test]
    fn worst_case_inputs() {
        let eval = |name: &str, x: f64, y: f64| -> f64 {
            match name {
                "cbrt" => fastmaths::cbrt(x),
                "asin" => fastmaths::asin(x),
                "acos" => fastmaths::acos(x),
                "atan" => fastmaths::atan(x),
                "atan2" => fastmaths::atan2(x, y),
                "expm1" => fastmaths::expm1(x),
                "hypot" => fastmaths::hypot(x, y),
                "tanh" => fastmaths::tanh(x),
                "atanh" => fastmaths::atanh(x),
                "erf" => fastmaths::erf(x),
                "erfc" => fastmaths::erfc(x),
                "exp" => fastmaths::exp(x),
                "exp2" => fastmaths::exp2(x),
                "exp10" => fastmaths::exp10(x),
                "log" => fastmaths::ln(x),
                "log2" => fastmaths::log2(x),
                "log10" => fastmaths::log10(x),
                "log1p" => fastmaths::log1p(x),
                "sinh" => fastmaths::sinh(x),
                "cosh" => fastmaths::cosh(x),
                "asinh" => fastmaths::asinh(x),
                "acosh" => fastmaths::acosh(x),
                "lgamma" => fastmaths::lgamma(x),
                "tgamma" => fastmaths::tgamma(x),
                "pow" => fastmaths::pow(x, y),
                "sin" => fastmaths::sin(x),
                "cos" => fastmaths::cos(x),
                "tan" => fastmaths::tan(x),
                "sincos.sin" => fastmaths::sincos(x).0,
                "sincos.cos" => fastmaths::sincos(x).1,
                _ => panic!("no function {name}"),
            }
        };
        #[cfg(feature = "mpfr")]
        let mpfr = |name: &str, x: f64, y: f64| -> Reference {
            match name {
                "cbrt" => mpfr_cbrt(x),
                "asin" => mpfr_asin(x),
                "acos" => mpfr_acos(x),
                "atan" => mpfr_atan(x),
                "atan2" => mpfr_atan2(x, y),
                "expm1" => mpfr_expm1(x),
                "hypot" => mpfr_hypot(x, y),
                "tanh" => mpfr_tanh(x),
                "atanh" => mpfr_atanh(x),
                "erf" => mpfr_erf(x),
                "erfc" => mpfr_erfc(x),
                "exp" => mpfr_exp(x),
                "exp2" => mpfr_exp2(x),
                "exp10" => mpfr_exp10(x),
                "log" => mpfr_ln(x),
                "log2" => mpfr_log2(x),
                "log10" => mpfr_log10(x),
                "log1p" => mpfr_log1p(x),
                "sinh" => mpfr_sinh(x),
                "cosh" => mpfr_cosh(x),
                "asinh" => mpfr_asinh(x),
                "acosh" => mpfr_acosh(x),
                "lgamma" => mpfr_lgamma(x),
                "tgamma" => mpfr_tgamma(x),
                "pow" => mpfr_pow(x, y),
                _ => mpfr_trig(name, x),
            }
        };
        let mut bad = Vec::new();
        for &(name, xb, yb, wb) in crate::worst_cases::WORST_CASES {
            let (x, y, want) = (f64::from_bits(xb), f64::from_bits(yb), f64::from_bits(wb));
            let names: &[&str] = match name {
                "sin" => &["sin", "sincos.sin"],
                "cos" => &["cos", "sincos.cos"],
                _ => &[name],
            };
            for &name in names {
                let got = eval(name, x, y);
                let steps = ulp_steps_between(got, want);
                let exact = matches!(name, "cbrt" | "erf" | "erfc");
                if steps > u128::from(!exact) {
                    bad.push(format!(
                        "{name}({x:e}, {y:e}) = {got:e}, correctly rounded {want:e}"
                    ));
                }
                #[cfg(feature = "mpfr")]
                {
                    let mp = mpfr(name, x, y);
                    assert_eq!(
                        mp.rounded(Round::Nearest).to_bits(),
                        wb,
                        "{name}({x:e}, {y:e}): stored result"
                    );
                    // Worst-case true errors over the full CORE-MATH lists:
                    // about 1/2 ULP (correctly rounded but for the hardest
                    // cases) except for these.
                    let bound = match name {
                        "acosh" => 0.52,
                        _ => 0.502,
                    };
                    let err = mp.error(got);
                    if !mp.within(got, bound) {
                        bad.push(format!(
                            "{name}({x:e}, {y:e}): error {err:.4} ULP > {bound}"
                        ));
                    }
                    #[cfg(all(
                        target_os = "linux",
                        any(target_arch = "x86_64", target_arch = "aarch64")
                    ))]
                    for mode in [FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
                        use core::hint::black_box;
                        let got =
                            with_rounding_mode(mode, || eval(name, black_box(x), black_box(y)));
                        let err = mp.error(got);
                        if name == "cbrt" {
                            let round = if mode == FE_UPWARD {
                                Round::Up
                            } else if mode == FE_DOWNWARD {
                                Round::Down
                            } else {
                                Round::Zero
                            };
                            assert_bits_eq(
                                got,
                                mp.rounded(round),
                                &format!("cbrt({x:e}) mode {mode:#x}"),
                            );
                        }
                        let bound = directed_bound(name);
                        if !mp.within(got, bound) {
                            bad.push(format!(
                                "{name}({x:e}, {y:e}) in mode {mode:#x}: {got:e}, error {err:.4} ULP > {bound}"
                            ));
                        }
                    }
                }
            }
        }
        bad.truncate(30);
        assert!(bad.is_empty(), "worst cases:\n{}", bad.join("\n"));
    }

    /// The control-register rounding-mode reader (used where no instruction
    /// rounds in the current mode, e.g. cbrt's hard cases) and the bit-level
    /// nearbyint built on it, which x86 reaches only without SSE4.1.
    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn rounding_mode_reader_and_bit_level_nearbyint() {
        use crate::math::{Rounding, nearbyint_bits, rounding_mode};
        use core::hint::black_box;
        let modes = [
            (FE_TONEAREST, Rounding::Nearest, 2.0, -2.0, 4.0),
            (FE_DOWNWARD, Rounding::Down, 2.0, -3.0, 3.0),
            (FE_UPWARD, Rounding::Up, 3.0, -2.0, 4.0),
            (FE_TOWARDZERO, Rounding::TowardZero, 2.0, -2.0, 3.0),
        ];
        for (mode, want, a, b, c) in modes {
            let (got, ra, rb, rc, z) = with_rounding_mode(mode, || {
                (
                    rounding_mode(),
                    nearbyint_bits(black_box(2.5)),
                    nearbyint_bits(black_box(-2.5)),
                    nearbyint_bits(black_box(3.5)),
                    nearbyint_bits(black_box(-0.25)),
                )
            });
            assert_eq!(got, want, "rounding_mode() in mode {mode:#x}");
            assert_eq!((ra, rb, rc), (a, b, c), "nearbyint_bits in mode {mode:#x}");
            let zw = if mode == FE_DOWNWARD { -1.0f64 } else { -0.0 };
            assert_eq!(
                z.to_bits(),
                zw.to_bits(),
                "nearbyint_bits(-0.25) in mode {mode:#x}"
            );
        }
    }

    /// A NaN argument comes back as that NaN, quieted: payload and sign kept
    /// (what glibc returns), and a signaling NaN never passed through as is
    /// (bit operations aside). With two NaN arguments the result is one of
    /// them, quieted.
    #[test]
    fn nan_arguments_propagate_quieted() {
        use core::hint::black_box;
        const QUIET: u64 = 0x0008_0000_0000_0000;
        let nans = [
            0x7ff8_0000_0000_1234u64,
            0xfff8_0000_0000_1234,
            0x7ff0_0000_0000_1234,
            0xfff0_0000_0000_1234,
        ];
        let other = 0x7ff8_0000_0000_9999u64;
        type Unary = (&'static str, fn(f64) -> f64);
        type Binary = (&'static str, fn(f64, f64) -> f64);
        let unary: [Unary; 34] = [
            ("acos", fastmaths::acos),
            ("acosh", fastmaths::acosh),
            ("asin", fastmaths::asin),
            ("asinh", fastmaths::asinh),
            ("atan", fastmaths::atan),
            ("atanh", fastmaths::atanh),
            ("cbrt", fastmaths::cbrt),
            ("ceil", fastmaths::ceil),
            ("cos", fastmaths::cos),
            ("cosh", fastmaths::cosh),
            ("erf", fastmaths::erf),
            ("erfc", fastmaths::erfc),
            ("exp", fastmaths::exp),
            ("exp10", fastmaths::exp10),
            ("exp2", fastmaths::exp2),
            ("expm1", fastmaths::expm1),
            ("fabs", |x| fastmaths::copysign(fastmaths::fabs(x), x)),
            ("floor", fastmaths::floor),
            ("lgamma", fastmaths::lgamma),
            ("ln", fastmaths::ln),
            ("log10", fastmaths::log10),
            ("log1p", fastmaths::log1p),
            ("log2", fastmaths::log2),
            ("logb", fastmaths::logb),
            ("nearbyint", fastmaths::nearbyint),
            ("rint", fastmaths::rint),
            ("round", fastmaths::round),
            ("sin", fastmaths::sin),
            ("sinh", fastmaths::sinh),
            ("sqrt", fastmaths::sqrt),
            ("tan", fastmaths::tan),
            ("tanh", fastmaths::tanh),
            ("tgamma", fastmaths::tgamma),
            ("trunc", fastmaths::trunc),
        ];
        let binary: [Binary; 7] = [
            ("atan2", fastmaths::atan2),
            ("fdim", fastmaths::fdim),
            ("fmod", fastmaths::fmod),
            ("hypot", fastmaths::hypot),
            ("nextafter", fastmaths::nextafter),
            ("pow", fastmaths::pow),
            ("remainder", fastmaths::remainder),
        ];
        let mut bad = Vec::new();
        // wasm leaves NaN payloads of arithmetic results unspecified (an
        // engine may return the canonical NaN): only a quiet NaN is required.
        let payloads = !cfg!(target_family = "wasm");
        let mut check = |name: &str, args: String, got: f64, want: &[u64]| {
            let quiet_nan = got.to_bits() & 0x7ff8_0000_0000_0000 == 0x7ff8_0000_0000_0000;
            let ok = if payloads {
                want.contains(&got.to_bits())
            } else {
                quiet_nan || want.contains(&got.to_bits())
            };
            if !ok {
                bad.push(format!("{name}({args}) = {:#x}", got.to_bits()));
            }
        };
        for &b in &nans {
            let x = f64::from_bits(b);
            let q = b | QUIET;
            for (name, f) in unary {
                // fabs, a bit operation, may pass a signaling NaN through
                // unchanged. The fabs entry restores the sign, which fabs
                // itself clears.
                let want: &[u64] = if name == "fabs" { &[q, b] } else { &[q] };
                check(name, format!("{b:#x}"), f(black_box(x)), want);
            }
            // fmax/fmin return the other argument for a quiet NaN, but a
            // signaling NaN in either position gives a quiet NaN (glibc).
            if b & QUIET == 0 {
                let y = f64::from_bits(other);
                for (name, f) in [
                    ("fmax", fastmaths::fmax as fn(f64, f64) -> f64),
                    ("fmin", fastmaths::fmin),
                ] {
                    check(name, format!("{b:#x}, 2"), f(black_box(x), 2.0), &[q]);
                    check(name, format!("2, {b:#x}"), f(2.0, black_box(x)), &[q]);
                    check(
                        name,
                        format!("{b:#x}, nan"),
                        f(black_box(x), y),
                        &[q, other],
                    );
                    check(
                        name,
                        format!("nan, {b:#x}"),
                        f(y, black_box(x)),
                        &[q, other],
                    );
                }
            }
            for (name, f) in binary {
                let y = f64::from_bits(other);
                check(name, format!("{b:#x}, 2"), f(black_box(x), 2.0), &[q]);
                check(name, format!("2, {b:#x}"), f(2.0, black_box(x)), &[q]);
                check(
                    name,
                    format!("{b:#x}, nan"),
                    f(black_box(x), y),
                    &[q, other],
                );
                check(
                    name,
                    format!("nan, {b:#x}"),
                    f(y, black_box(x)),
                    &[q, other],
                );
            }
            for (i, args) in [(x, 2.0, 3.0), (2.0, x, 3.0), (2.0, 3.0, x)]
                .iter()
                .enumerate()
            {
                let got = fastmaths::fma(black_box(args.0), args.1, args.2);
                check("fma", format!("{b:#x} at {i}"), got, &[q]);
            }
            check(
                "ldexp",
                format!("{b:#x}, 3"),
                fastmaths::ldexp(black_box(x), 3),
                &[q],
            );
            check(
                "ldexp",
                format!("{b:#x}, 0"),
                fastmaths::ldexp(black_box(x), 0),
                &[q],
            );
            check(
                "scalbn",
                format!("{b:#x}, 3"),
                fastmaths::scalbn(black_box(x), 3),
                &[q],
            );
            check(
                "scalbn",
                format!("{b:#x}, 0"),
                fastmaths::scalbn(black_box(x), 0),
                &[q],
            );
            check(
                "scalbln",
                format!("{b:#x}, 3"),
                fastmaths::scalbln(black_box(x), 3),
                &[q],
            );
            check(
                "scalbln",
                format!("{b:#x}, 0"),
                fastmaths::scalbln(black_box(x), 0),
                &[q],
            );
            check(
                "frexp",
                format!("{b:#x}"),
                fastmaths::frexp(black_box(x)).0,
                &[q],
            );
            let (fr, ip) = fastmaths::modf(black_box(x));
            check("modf.frac", format!("{b:#x}"), fr, &[q]);
            check("modf.int", format!("{b:#x}"), ip, &[q]);
            let (sn, cs) = fastmaths::sincos(black_box(x));
            check("sincos.sin", format!("{b:#x}"), sn, &[q]);
            check("sincos.cos", format!("{b:#x}"), cs, &[q]);
            check(
                "remquo",
                format!("{b:#x}, 2"),
                fastmaths::remquo(black_box(x), 2.0).0,
                &[q],
            );
            check(
                "remquo",
                format!("2, {b:#x}"),
                fastmaths::remquo(2.0, black_box(x)).0,
                &[q],
            );
        }
        assert!(bad.is_empty(), "NaN not propagated:\n{}", bad.join("\n"));
    }

    /// True error below 1 ULP in the directed rounding modes (MPFR), where
    /// asin and acos reached 1.02 ULP and tanh 2 to 3 ULP for tiny |x|: rounding the table-point selection
    /// up or down could pick a point 1/64 away, beyond the polynomial's
    /// range. Inputs around the table edges at |x| = 1/2 (both paths) and
    /// 3/4, and the small arguments of expm1 and atan.
    #[cfg(all(feature = "mpfr", target_arch = "x86_64", target_os = "linux"))]
    #[test]
    fn directed_rounding_true_error_below_one_ulp() {
        use core::hint::black_box;
        type Case = (fn(f64) -> f64, fn(f64) -> Reference, &'static str, f64);
        let cases: [Case; 9] = [
            (fastmaths::asin, mpfr_asin, "asin", 0.5),
            (fastmaths::asin, mpfr_asin, "asin", 0.75),
            (fastmaths::acos, mpfr_acos, "acos", 0.5),
            (fastmaths::acos, mpfr_acos, "acos", 0.75),
            (fastmaths::expm1, mpfr_expm1, "expm1", 1.0e-10),
            (fastmaths::atan, mpfr_atan, "atan", 1.0e-8),
            // tanh: the tiny path (x (1 + x) once rounded up two steps, up
            // to three below 2^-960) and the top of the series path.
            (fastmaths::tanh, mpfr_tanh, "tanh", 1.5e-17),
            (fastmaths::tanh, mpfr_tanh, "tanh", 1.03e-289),
            (fastmaths::tanh, mpfr_tanh, "tanh", 0.2377),
        ];
        for (f, mp, name, center) in cases {
            for k in -400i64..=400 {
                for x in [center, -center] {
                    let x = f64::from_bits((x.to_bits() as i64 + k) as u64);
                    let want = mp(x);
                    for mode in [FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
                        let got = with_rounding_mode(mode, || f(black_box(x)));
                        let err = want.error(got);
                        assert!(
                            want.within(got, 1.0),
                            "{name}({x:e}) in mode {mode:#x}: {got:e}, error {err:.4} ULP"
                        );
                    }
                }
            }
        }
    }

    /// In the directed rounding modes the result may differ from the
    /// round-to-nearest one (correctly rounded for these functions) by at
    /// most one step. The table-index and reduction-count tricks in atan,
    /// atan2 and expm1 once picked a far-off point there for small
    /// arguments, losing up to all bits (expm1(2^-54) was ~7e13 ULP off).
    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn directed_rounding_within_one_step_of_nearest() {
        use core::hint::black_box;
        type Unary = (fn(f64) -> f64, &'static str);
        type Binary = (fn(f64, f64) -> f64, &'static str);
        let unary: [Unary; 5] = [
            (fastmaths::expm1, "expm1"),
            (fastmaths::atan, "atan"),
            (fastmaths::asin, "asin"),
            (fastmaths::acos, "acos"),
            (fastmaths::tanh, "tanh"),
        ];
        let binary: [Binary; 2] = [(fastmaths::atan2, "atan2"), (fastmaths::hypot, "hypot")];
        // |x| from 2^-70 to 2^6 in half binades, both signs, plus the
        // reported inputs and the edges of the expm1 and atan reductions.
        let mut xs = vec![
            f64::from_bits(0x3c90_0000_0000_0000), // 2^-54
            7.450_580_596_924_005e-9,
            0.002_707_606_174_060_057,
            0.001_953_125,
            0.007_812_5,
            0.015_625,
            0.984_375,
        ];
        for b in -140..=12 {
            xs.push(1.37 * 2f64.powf(f64::from(b) / 2.0));
        }
        let xs: Vec<f64> = xs.iter().flat_map(|&x| [x, -x]).collect();
        let steps = |a: f64, b: f64| {
            let key = |v: f64| {
                let u = v.to_bits() as i64;
                if u < 0 { i64::MIN - u } else { u }
            };
            (i128::from(key(a)) - i128::from(key(b))).unsigned_abs()
        };
        for mode in [FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
            for (f, name) in unary {
                for &x in &xs {
                    if (name == "asin" || name == "acos") && x.abs() > 1.0 {
                        continue;
                    }
                    let near = f(black_box(x));
                    let got = with_rounding_mode(mode, || f(black_box(x)));
                    assert!(
                        steps(got, near) <= 1,
                        "{name}({x:e}) in mode {mode:#x}: {got:e}, nearest {near:e}"
                    );
                }
            }
            for (f, name) in binary {
                for &x in &xs {
                    for k in [1.25, -3.5, 7.0e-3, 1.0e60] {
                        let (y, x) = (x, x.abs() * k);
                        let near = f(black_box(y), black_box(x));
                        let got = with_rounding_mode(mode, || f(black_box(y), black_box(x)));
                        assert!(
                            steps(got, near) <= 1,
                            "{name}({y:e}, {x:e}) in mode {mode:#x}: {got:e}, nearest {near:e}"
                        );
                    }
                }
            }
        }

        // asin(+-1) = +-pi/2 rounded in the current mode (pi/2 is just above
        // FRAC_PI_2). A constant tiny addend rounded -pi/2 the wrong way.
        let pio2 = core::f64::consts::FRAC_PI_2;
        let above = pio2.next_up();
        for (mode, pos, neg) in [
            (FE_DOWNWARD, pio2, -above),
            (FE_UPWARD, above, -pio2),
            (FE_TOWARDZERO, pio2, -pio2),
        ] {
            let (p, n) = with_rounding_mode(mode, || {
                (
                    fastmaths::asin(black_box(1.0)),
                    fastmaths::asin(black_box(-1.0)),
                )
            });
            assert_eq!(p, pos, "asin(1) in mode {mode:#x}");
            assert_eq!(n, neg, "asin(-1) in mode {mode:#x}");
        }
    }

    #[test]
    fn asin_acos_special_cases() {
        assert!(fastmaths::asin(f64::NAN).is_nan());
        assert!(fastmaths::acos(f64::NAN).is_nan());
        assert_eq!(fastmaths::asin(1.0), FRAC_PI_2);
        assert_eq!(fastmaths::asin(-1.0), -FRAC_PI_2);
        assert_eq!(fastmaths::acos(1.0), 0.0);
        assert_eq!(fastmaths::acos(-1.0), PI);
        assert!(fastmaths::asin(1.1).is_nan());
        assert!(fastmaths::acos(-1.1).is_nan());
    }

    #[test]
    fn asin_acos_matches_reference_ulps() {
        for &x in &asin_inputs() {
            let actual = fastmaths::asin(x);
            let expected = asin_reference(x);
            assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("asin({x})"));

            let actual = fastmaths::acos(x);
            let expected = acos_reference(x);
            assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("acos({x})"));
        }
    }

    #[test]
    fn atan_matches_reference_ulps() {
        for &x in &atan_inputs() {
            let actual = fastmaths::atan(x);
            let expected = atan_reference(x);
            assert_ulp_eq(actual, expected, MAX_ULP_TOL, &format!("atan({x})"));
        }
    }

    #[test]
    fn atan2_matches_reference_ulps() {
        for &(y, x) in &atan2_inputs() {
            let actual = fastmaths::atan2(y, x);
            let expected = atan2_reference(y, x);
            assert_ulp_eq(actual, expected, MAX_ULP_TOL, &format!("atan2({y},{x})"));
        }
    }

    #[test]
    fn sinh_cosh_tanh_special_cases() {
        assert!(fastmaths::sinh(f64::NAN).is_nan());
        assert!(fastmaths::cosh(f64::NAN).is_nan());
        assert!(fastmaths::tanh(f64::NAN).is_nan());

        assert_eq!(fastmaths::sinh(f64::INFINITY), f64::INFINITY);
        assert_eq!(fastmaths::sinh(f64::NEG_INFINITY), f64::NEG_INFINITY);
        assert_eq!(fastmaths::cosh(f64::INFINITY), f64::INFINITY);
        assert_eq!(fastmaths::cosh(f64::NEG_INFINITY), f64::INFINITY);
        assert_eq!(fastmaths::tanh(f64::INFINITY), 1.0);
        assert_eq!(fastmaths::tanh(f64::NEG_INFINITY), -1.0);
    }

    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn asin_sinh_and_atanh_raise_flags_for_tiny_inputs() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;

        #[cfg(target_arch = "x86_64")]
        let (underflow, inexact) = (1 << 4, 1 << 5);
        #[cfg(target_arch = "aarch64")]
        let (underflow, inexact) = (1 << 3, 1 << 4);

        for (name, f) in [
            ("asin", fastmaths::asin as fn(f64) -> f64),
            ("sinh", fastmaths::sinh),
            ("atanh", fastmaths::atanh),
        ] {
            for magnitude in [
                0.0,
                f64::from_bits(1),
                f64::MIN_POSITIVE.next_down(),
                f64::MIN_POSITIVE,
                f64::MIN_POSITIVE.next_up(),
                f64::from_bits(0x3e2f_ffff_ffff_ffff),
            ] {
                for x in [magnitude, -magnitude] {
                    for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
                        let away = magnitude != 0.0
                            && ((mode == FE_UPWARD && x > 0.0) || (mode == FE_DOWNWARD && x < 0.0));
                        let expected_flags = if magnitude == 0.0 {
                            0
                        } else if magnitude < f64::MIN_POSITIVE {
                            underflow | inexact
                        } else {
                            inexact
                        };
                        let (actual, flags) =
                            with_rounding_mode(mode, || with_ieee_flags(|| f(black_box(x))));
                        assert_eq!(
                            actual.to_bits(),
                            x.to_bits() + u64::from(away),
                            "{name}({x:e}), mode {mode:#x}"
                        );
                        assert_eq!(flags, expected_flags, "{name}({x:e}), mode {mode:#x}");
                    }
                }
            }
        }
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn atan_asinh_and_cosh_round_tiny_inputs_and_raise_flags() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;
        use rug::float::Round;

        #[cfg(target_arch = "x86_64")]
        let (underflow, inexact) = (1 << 4, 1 << 5);
        #[cfg(target_arch = "aarch64")]
        let (underflow, inexact) = (1 << 3, 1 << 4);
        let functions = [
            (
                "atan",
                fastmaths::atan as fn(f64) -> f64,
                Float::atan_round as fn(&mut Float, Round) -> _,
            ),
            ("asinh", fastmaths::asinh, Float::asinh_round),
            ("cosh", fastmaths::cosh, Float::cosh_round),
        ];
        for magnitude in [
            0.0,
            f64::from_bits(1),
            f64::MIN_POSITIVE.next_down(),
            f64::MIN_POSITIVE,
            f64::MIN_POSITIVE.next_up(),
            f64::from_bits(0x3c7f_ffff_ffff_ffff),
        ] {
            for x in [magnitude, -magnitude] {
                for (mode, round) in [
                    (FE_TONEAREST, Round::Nearest),
                    (FE_DOWNWARD, Round::Down),
                    (FE_UPWARD, Round::Up),
                    (FE_TOWARDZERO, Round::Zero),
                ] {
                    for (name, f, reference) in functions {
                        let mut expected = Float::with_val(MPFR_PREC, x);
                        reference(&mut expected, round);
                        let expected = expected.to_f64_round(round);
                        let expected_flags = if x == 0.0 {
                            0
                        } else if name != "cosh"
                            && (magnitude < f64::MIN_POSITIVE
                                || (magnitude == f64::MIN_POSITIVE
                                    && (expected.abs() < f64::MIN_POSITIVE
                                        || cfg!(target_arch = "aarch64"))))
                        {
                            underflow | inexact
                        } else {
                            inexact
                        };
                        let (actual, flags) =
                            with_rounding_mode(mode, || with_ieee_flags(|| f(black_box(x))));
                        assert_eq!(
                            actual.to_bits(),
                            expected.to_bits(),
                            "{name}({x:e}), mode {mode:#x}"
                        );
                        assert_eq!(flags, expected_flags, "{name}({x:e}), mode {mode:#x}");
                    }
                }
            }
        }
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn asinh_rounds_with_its_sign_in_every_mode() {
        use core::hint::black_box;
        use rug::float::Round;

        for x in [-0.125, -0.5, -0.99, -1.0, -100.0, -1e200] {
            let reference = Float::with_val(MPFR_PREC, x).asinh();
            for (mode, round) in [
                (FE_TONEAREST, Round::Nearest),
                (FE_DOWNWARD, Round::Down),
                (FE_UPWARD, Round::Up),
                (FE_TOWARDZERO, Round::Zero),
            ] {
                let actual = with_rounding_mode(mode, || fastmaths::asinh(black_box(x)));
                assert_eq!(
                    actual.to_bits(),
                    reference.to_f64_round(round).to_bits(),
                    "asinh({x:e}), mode {mode:#x}"
                );
            }
        }
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn log1p_and_expm1_round_at_the_tininess_boundary() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;
        use rug::float::Round;

        #[cfg(target_arch = "x86_64")]
        let (underflow, inexact) = (1 << 4, 1 << 5);
        #[cfg(target_arch = "aarch64")]
        let (underflow, inexact) = (1 << 3, 1 << 4);

        let functions = [
            (
                "log1p",
                fastmaths::log1p as fn(f64) -> f64,
                Float::ln_1p as fn(Float) -> Float,
            ),
            ("expm1", fastmaths::expm1, Float::exp_m1),
        ];
        for magnitude in [
            0.0,
            f64::from_bits(1),
            f64::MIN_POSITIVE.next_down(),
            f64::MIN_POSITIVE,
            f64::MIN_POSITIVE.next_up(),
        ] {
            for x in [magnitude, -magnitude] {
                for (name, f, mpfr) in functions {
                    let reference = mpfr(Float::with_val(1200, x));
                    for (mode, round) in [
                        (FE_TONEAREST, Round::Nearest),
                        (FE_DOWNWARD, Round::Down),
                        (FE_UPWARD, Round::Up),
                        (FE_TOWARDZERO, Round::Zero),
                    ] {
                        #[cfg(target_arch = "x86_64")]
                        let tiny = Float::with_val_round(53, &reference, round).0.abs()
                            < f64::MIN_POSITIVE;
                        #[cfg(target_arch = "aarch64")]
                        let tiny = reference.clone().abs() < f64::MIN_POSITIVE;
                        let expected_flags = if x == 0.0 {
                            0
                        } else {
                            inexact | if tiny { underflow } else { 0 }
                        };
                        let (actual, flags) =
                            with_rounding_mode(mode, || with_ieee_flags(|| f(black_box(x))));
                        assert_eq!(
                            actual.to_bits(),
                            reference.to_f64_round(round).to_bits(),
                            "{name}({x:e}), mode {mode:#x}"
                        );
                        assert_eq!(flags, expected_flags, "{name}({x:e}), mode {mode:#x}");
                    }
                }
            }
        }
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn asinh_resolves_directed_rounding_boundaries() {
        use core::hint::black_box;
        use rug::float::Round;

        let mut inputs = vec![
            0x3f8c_1565_2e3b_64fa,
            0x3fe2_8a4f_5d27_b0f7,
            0x3ff9_9907_9205_552b,
            0x4009_1c2b_9622_3958,
            4.0f64.next_down().to_bits(),
            4.0f64.to_bits(),
            4.0f64.next_up().to_bits(),
            8.0f64.to_bits(),
            (4_294_967_296.0f64).next_down().to_bits(),
            4_294_967_296.0f64.to_bits(),
            0x4570_1a67_eb0a_5be4,
        ];
        for k in 8..=128 {
            let x = f64::from(k) * (1.0 / 32.0);
            inputs.extend([x.next_down().to_bits(), x.to_bits(), x.next_up().to_bits()]);
        }
        for bits in inputs {
            let magnitude = f64::from_bits(bits);
            for x in [magnitude, -magnitude] {
                let reference = Float::with_val(MPFR_PREC, x).asinh();
                for (mode, round) in [
                    (FE_DOWNWARD, Round::Down),
                    (FE_UPWARD, Round::Up),
                    (FE_TOWARDZERO, Round::Zero),
                ] {
                    let actual = with_rounding_mode(mode, || fastmaths::asinh(black_box(x)));
                    assert_eq!(
                        actual.to_bits(),
                        reference.to_f64_round(round).to_bits(),
                        "asinh({x:e}), mode {mode:#x}"
                    );
                }
            }
        }
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn atan2_rounds_tiny_quotients_once() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;
        use rug::float::Round;

        #[cfg(target_arch = "x86_64")]
        let (underflow, inexact) = (1 << 4, 1 << 5);
        #[cfg(target_arch = "aarch64")]
        let (underflow, inexact) = (1 << 3, 1 << 4);

        let large = 3.0 * 2f64.powi(70);
        for (magnitude, x) in [
            (5.551_115_123_125_783e-17, 5.551_115_123_125_782e43),
            (1.0, large),
            (3.0, large),
            (f64::from_bits(1), 2.0),
            (f64::from_bits(3), 2.0),
            (f64::from_bits(0x001f_ffff_ffff_ffff), 2.0),
            (f64::MIN_POSITIVE.next_down(), 1.0),
            (f64::MIN_POSITIVE, 1.0),
            (f64::MIN_POSITIVE.next_up(), 1.0),
        ] {
            for y in [magnitude, -magnitude] {
                // Resolve the cubic correction even at half the least subnormal.
                let reference = Float::with_val(2400, y).atan2(&Float::with_val(2400, x));
                for (mode, round) in [
                    (FE_TONEAREST, Round::Nearest),
                    (FE_DOWNWARD, Round::Down),
                    (FE_UPWARD, Round::Up),
                    (FE_TOWARDZERO, Round::Zero),
                ] {
                    let expected = reference.to_f64_round(round);
                    #[cfg(target_arch = "x86_64")]
                    let tiny =
                        Float::with_val_round(53, &reference, round).0.abs() < f64::MIN_POSITIVE;
                    #[cfg(target_arch = "aarch64")]
                    let tiny = reference.clone().abs() < f64::MIN_POSITIVE;
                    let expected_flags = inexact | if tiny { underflow } else { 0 };
                    let (actual, flags) = with_rounding_mode(mode, || {
                        with_ieee_flags(|| fastmaths::atan2(black_box(y), black_box(x)))
                    });
                    assert_eq!(
                        actual.to_bits(),
                        expected.to_bits(),
                        "atan2({y:e}, {x:e}), mode {mode:#x}"
                    );
                    assert_eq!(flags, expected_flags, "atan2({y:e}, {x:e}), mode {mode:#x}");
                }
            }
        }
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn tanh_rounds_signed_results_in_every_mode() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;
        use rug::float::Round;

        #[cfg(target_arch = "x86_64")]
        let (underflow, inexact) = (1 << 4, 1 << 5);
        #[cfg(target_arch = "aarch64")]
        let (underflow, inexact) = (1 << 3, 1 << 4);

        let saturation = f64::from_bits(0x4033_0fc1_931f_09ca);
        for magnitude in [
            1000.0,
            saturation.next_down(),
            saturation,
            f64::from_bits(0x3fda_aafa_9406_7678),
            f64::from_bits(0x3fd2_cf53_8833_87fc),
            f64::from_bits(0x3fcd_3822_a39a_36c4),
            f64::from_bits(0x3fcd_a8a1_7aae_83e0),
            f64::from_bits(0x3fcc_985a_882f_dee0),
            f64::from_bits(0x3fcc_885f_7321_79e2),
            f64::MIN_POSITIVE.next_up(),
            f64::MIN_POSITIVE,
            f64::MIN_POSITIVE.next_down(),
            f64::from_bits(1),
            0.0,
            f64::INFINITY,
        ] {
            for x in [magnitude, -magnitude] {
                for (mode, round) in [
                    (FE_TONEAREST, Round::Nearest),
                    (FE_DOWNWARD, Round::Down),
                    (FE_UPWARD, Round::Up),
                    (FE_TOWARDZERO, Round::Zero),
                ] {
                    let mut reference = Float::with_val(MPFR_PREC, x);
                    reference.tanh_round(round);
                    let expected = reference.to_f64_round(round);
                    let (actual, flags) = with_rounding_mode(mode, || {
                        with_ieee_flags(|| fastmaths::tanh(black_box(x)))
                    });
                    let expected_flags = if magnitude == 0.0 || magnitude.is_infinite() {
                        0
                    } else if magnitude < f64::MIN_POSITIVE
                        || (magnitude == f64::MIN_POSITIVE
                            && (expected.abs() < f64::MIN_POSITIVE
                                || cfg!(target_arch = "aarch64")))
                    {
                        underflow | inexact
                    } else {
                        inexact
                    };
                    assert_eq!(
                        actual.to_bits(),
                        expected.to_bits(),
                        "{x:e}, mode {mode:#x}"
                    );
                    assert_eq!(flags, expected_flags, "{x:e}, mode {mode:#x}");
                }
            }
        }
    }

    #[test]
    fn sinh_cosh_tanh_matches_reference_ulps() {
        for &x in &sinh_inputs() {
            let actual = fastmaths::sinh(x);
            let expected = sinh_reference(x);
            assert_ulp_eq(
                actual,
                expected,
                DERIVED_ULP_TOL,
                &format_case("sinh", x, "unit"),
            );
        }
        for &x in &cosh_inputs() {
            let actual = fastmaths::cosh(x);
            let expected = cosh_reference(x);
            assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("cosh({x})"));
        }
        for &x in &tanh_inputs() {
            let actual = fastmaths::tanh(x);
            let expected = tanh_reference(x);
            assert_ulp_eq(actual, expected, TANH_ULP_TOL, &format!("tanh({x})"));
        }
    }

    #[test]
    fn asinh_acosh_atanh_special_cases() {
        assert!(fastmaths::asinh(f64::NAN).is_nan());
        assert!(fastmaths::acosh(f64::NAN).is_nan());
        assert!(fastmaths::atanh(f64::NAN).is_nan());
        assert_eq!(fastmaths::asinh(f64::INFINITY), f64::INFINITY);
        assert_eq!(fastmaths::asinh(f64::NEG_INFINITY), f64::NEG_INFINITY);
        assert_eq!(fastmaths::acosh(f64::INFINITY), f64::INFINITY);
        assert_eq!(fastmaths::atanh(0.0).to_bits(), 0.0f64.to_bits());
        assert_eq!(fastmaths::atanh(-0.0).to_bits(), (-0.0f64).to_bits());
        assert!(fastmaths::acosh(0.5).is_nan());
        assert!(fastmaths::atanh(1.0).is_infinite());
        assert!(fastmaths::atanh(-1.0).is_infinite());
    }

    /// Inputs once found (by the MPFR proptests) more than 1 ULP off, for
    /// sinh at ±x (|x| < 1 rounding, the 1 <= |x| < 22 path), acosh and
    /// atanh; and sinh near its overflow threshold (where exp(|x|)
    /// overflows), pinned to the correctly rounded value because glibc, the
    /// reference without MPFR, is 1.9 ULP off there.
    #[test]
    fn sinh_acosh_atanh_regression_inputs() {
        type Case = (&'static str, fn(f64) -> f64, fn(f64) -> ApproxRef, f64, f64);
        let mut cases: Vec<Case> = Vec::new();
        for x in [
            0.869_703_472_662_915_1,
            0.061_777_105_376_598_64,
            0.769_934_998_162_594_3,
            0.778_255_941_990_223_4,
            0.815_019_628_039_047,
            0.864_055_146_073_296_8,
            1.408_992_436_517_082,
            2.085_450_924_161_386_8,
            0.739_807_896_039_041_7,
            0.864_874_533_616_754_7,
            0.839_264_735_768_179_8,
            0.723_199_985_761_056,
        ] {
            for x in [x, -x] {
                cases.push(("sinh", fastmaths::sinh, sinh_reference, x, DERIVED_ULP_TOL));
            }
        }
        for x in [1.122_663_056_394_517_7, 1.839_999_999_999_999_9] {
            cases.push((
                "acosh",
                fastmaths::acosh,
                acosh_reference,
                x,
                DERIVED_ULP_TOL,
            ));
        }
        cases.push((
            "atanh",
            fastmaths::atanh,
            atanh_reference,
            -0.478_970_436_523_661_3,
            ATANH_ULP_TOL,
        ));
        for (name, f, reference, x, tol) in cases {
            assert_ulp_eq(f(x), reference(x), tol, &format_case(name, x, "regression"));
        }
        let x = -710.475_860_073_934_f64;
        assert_eq!(
            fastmaths::sinh(x).to_bits(),
            0xffef_ffff_fffe_a13b,
            "{}",
            format_case("sinh", x, "regression")
        );
    }

    #[test]
    fn asinh_acosh_atanh_matches_reference_ulps() {
        for &x in &asinh_inputs() {
            let actual = fastmaths::asinh(x);
            let expected = asinh_reference(x);
            assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("asinh({x})"));
        }
        for &x in &acosh_inputs() {
            let actual = fastmaths::acosh(x);
            let expected = acosh_reference(x);
            assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("acosh({x})"));
        }
        for &x in &atanh_inputs() {
            let actual = fastmaths::atanh(x);
            let expected = atanh_reference(x);
            assert_ulp_eq(actual, expected, ATANH_ULP_TOL, &format!("atanh({x})"));
        }
    }

    #[test]
    fn erf_erfc_special_cases() {
        assert!(fastmaths::erf(f64::NAN).is_nan());
        assert!(fastmaths::erfc(f64::NAN).is_nan());
        assert_eq!(fastmaths::erf(f64::INFINITY), 1.0);
        assert_eq!(fastmaths::erf(f64::NEG_INFINITY), -1.0);
        assert_eq!(fastmaths::erfc(f64::INFINITY), 0.0);
        assert_eq!(fastmaths::erfc(f64::NEG_INFINITY), 2.0);
    }

    #[cfg(feature = "mpfr")]
    #[test]
    fn erf_erfc_matches_reference_ulps() {
        for &x in &erf_inputs() {
            let actual = fastmaths::erf(x);
            let expected = erf_reference(x);
            assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("erf({x})"));
        }
        for &x in &erfc_inputs() {
            let actual = fastmaths::erfc(x);
            let expected = erfc_reference(x);
            assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("erfc({x})"));
        }
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn erf_erfc_round_at_polynomial_bins() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;
        use rug::float::Round;

        #[cfg(target_arch = "x86_64")]
        let inexact = 1 << 5;
        #[cfg(target_arch = "aarch64")]
        let inexact = 1 << 4;

        let modes = [
            (FE_TONEAREST, Round::Nearest),
            (FE_DOWNWARD, Round::Down),
            (FE_UPWARD, Round::Up),
            (FE_TOWARDZERO, Round::Zero),
        ];
        // The polynomial uses 1/16-wide bins starting at 1/16. The
        // uncompensated tail is zero at the center and largest at the edges.
        for i in 2..=189 {
            let center = (f64::from(i) / 32.0).to_bits();
            for offset in -2..=2 {
                let x = f64::from_bits(center.wrapping_add_signed(offset));
                for x in [x, -x] {
                    let exact = Float::with_val(MPFR_PREC, x);
                    let erf = exact.clone().erf();
                    let erfc = exact.erfc();
                    for (mode, round) in modes {
                        let ((got_erf, erf_flags), (got_erfc, erfc_flags)) =
                            with_rounding_mode(mode, || {
                                (
                                    with_ieee_flags(|| fastmaths::erf(black_box(x))),
                                    with_ieee_flags(|| fastmaths::erfc(black_box(x))),
                                )
                            });
                        assert_eq!(erf_flags, inexact, "erf({x}) in mode {mode:#x}");
                        assert_eq!(erfc_flags, inexact, "erfc({x}) in mode {mode:#x}");
                        assert_eq!(
                            got_erf.to_bits(),
                            erf.to_f64_round(round).to_bits(),
                            "erf({x}) in rounding mode {mode:#x}"
                        );
                        assert_eq!(
                            got_erfc.to_bits(),
                            erfc.to_f64_round(round).to_bits(),
                            "erfc({x}) in rounding mode {mode:#x}"
                        );
                    }
                }
            }
        }
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn erfc_rounds_near_asymptotic_boundaries() {
        use rug::float::Round;

        let boundaries = [
            0x3ffb_59ff_b450_828cu64, // accurate asymptotic threshold
            0x4007_1378_6d9c_7c09,    // former fast asymptotic threshold
            0x4007_8d47_fabd_22a7,    // midpoint in the exp reduction grid
            0x400a_41a4_1a41_a41b,    // asymptotic polynomial interval
            0x400a_a449_9161_cd47,    // wrap of the exp table index
            0x400e_9131_abf0_b768,    // asymptotic polynomial interval
            0x4012_7350_b881_2736,    // asymptotic polynomial interval
            0x4017_afb4_8dc9_6626,    // asymptotic polynomial interval
            0x4021_778a_191b_d685,    // asymptotic polynomial interval
            0x4024_a42b_163f_7a7d,    // hard rounding case
            0x4032_d6b0_99f5_5ea1,    // midpoint for a large negative exp argument
            25.0f64.to_bits(),        // separate-product cutoff
            0x4039_d975_52aa_68fa,    // wrap near the upper end of the fast path
            0x4039_db1b_b14e_15ca,    // upper end of the fast asymptotic path
            0x403a_8b12_fc6e_4892,    // normal to subnormal
            0x403a_8f7b_fbd1_5495,    // hard subnormal rounding case
            0x403b_39dc_41e4_8bfd,    // round-to-nearest underflow to zero
        ];
        let grid_bins = (2.0f64.to_bits() >> 47)..=(0x4039_db1b_b14e_15cau64 >> 47);
        // Edges and midpoints of the direct polynomial bins.
        let direct_bins = (16..=512)
            .map(|i| (f64::from(i) / 256.0).to_bits())
            .chain((128..=256).map(|i| (f64::from(i) / 64.0).to_bits()))
            .chain((512..=1280).map(|i| (f64::from(i) / 128.0).to_bits()));
        for center in boundaries
            .into_iter()
            .chain(grid_bins.map(|bin| bin << 47))
            .chain(direct_bins)
        {
            for offset in -2..=2 {
                let x = f64::from_bits(center.wrapping_add_signed(offset));
                let exact = Float::with_val(MPFR_PREC, x).erfc();
                for (mode, round) in [
                    (FE_TONEAREST, Round::Nearest),
                    (FE_DOWNWARD, Round::Down),
                    (FE_UPWARD, Round::Up),
                    (FE_TOWARDZERO, Round::Zero),
                ] {
                    let got =
                        with_rounding_mode(mode, || fastmaths::erfc(core::hint::black_box(x)));
                    assert_eq!(
                        got.to_bits(),
                        exact.to_f64_round(round).to_bits(),
                        "erfc({x}) in rounding mode {mode:#x}"
                    );
                }
            }
        }
    }

    #[cfg(all(target_os = "linux", target_arch = "x86_64"))]
    #[test]
    fn erfc_raises_underflow_only_for_tiny_results() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;

        for (bits, expected) in [
            (0x4039_d995_1ddf_7fb3, 0x20),
            (0x4039_db13_d61f_33f8, 0x20),
            (0x403a_8f7b_fbd1_5495, 0x30),
        ] {
            let x = f64::from_bits(bits);
            for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
                let (_, flags) =
                    with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::erfc(black_box(x))));
                assert_eq!(flags, expected, "erfc({x}) in rounding mode {mode:#x}");
            }
        }
    }

    #[test]
    fn exp10_special_cases() {
        assert!(fastmaths::exp10(f64::NAN).is_nan());
        assert_eq!(fastmaths::exp10(f64::INFINITY), f64::INFINITY);
        assert_eq!(fastmaths::exp10(f64::NEG_INFINITY), 0.0);
        assert_eq!(fastmaths::exp10(0.0).to_bits(), 1.0f64.to_bits());
        assert_eq!(fastmaths::exp10(-0.0).to_bits(), 1.0f64.to_bits());
    }

    #[test]
    fn exp10_matches_reference_ulps() {
        for &x in &exp10_inputs() {
            let actual = fastmaths::exp10(x);
            let expected = exp10_reference(x);
            assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("exp10({x})"));
        }
    }

    #[test]
    fn lgamma_tgamma_special_cases() {
        assert!(fastmaths::lgamma(f64::NAN).is_nan());
        assert_eq!(fastmaths::lgamma(f64::INFINITY), f64::INFINITY);
        assert_eq!(fastmaths::lgamma(0.0), f64::INFINITY);
        assert_eq!(fastmaths::lgamma(-0.0), f64::INFINITY);
        assert_eq!(fastmaths::lgamma(-1.0), f64::INFINITY);
        assert_eq!(fastmaths::lgamma(-2.0), f64::INFINITY);

        assert!(fastmaths::tgamma(f64::NAN).is_nan());
        assert_eq!(fastmaths::tgamma(f64::INFINITY), f64::INFINITY);
        assert_eq!(fastmaths::tgamma(1.0), 1.0);
        assert_eq!(fastmaths::tgamma(2.0), 1.0);
        // sqrt(pi), correctly rounded.
        assert_eq!(fastmaths::tgamma(0.5).to_bits(), 0x3ffc_5bf8_91b4_ef6b);
        assert_eq!(fastmaths::tgamma(0.0), f64::INFINITY);
        assert_eq!(fastmaths::tgamma(-0.0), f64::NEG_INFINITY);
        assert!(fastmaths::tgamma(-1.0).is_nan());
        assert!(fastmaths::tgamma(-2.0).is_nan());
    }

    #[cfg(all(target_os = "linux", target_arch = "x86_64"))]
    #[test]
    fn logarithm_power_and_gamma_poles_raise_expected_flags() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;

        type Unary = fn(f64) -> f64;
        type PoleCase = (f64, f64, u32);
        let inf = f64::INFINITY;
        let invalid = 1;
        let divzero = 4;
        let cases: [(&str, Unary, &[PoleCase]); 6] = [
            (
                "ln",
                fastmaths::ln,
                &[(0.0, -inf, divzero), (-0.0, -inf, divzero)],
            ),
            (
                "log2",
                fastmaths::log2,
                &[(0.0, -inf, divzero), (-0.0, -inf, divzero)],
            ),
            (
                "log10",
                fastmaths::log10,
                &[(0.0, -inf, divzero), (-0.0, -inf, divzero)],
            ),
            (
                "log1p",
                fastmaths::log1p,
                &[(-1.0, -inf, divzero), (-0.0, -0.0, 0)],
            ),
            (
                "lgamma",
                fastmaths::lgamma,
                &[
                    (-f64::MAX, inf, divzero),
                    (-2.0, inf, divzero),
                    (0.0, inf, divzero),
                    (-0.0, inf, divzero),
                    (-inf, inf, 0),
                ],
            ),
            (
                "tgamma",
                fastmaths::tgamma,
                &[
                    (0.0, inf, divzero),
                    (-0.0, -inf, divzero),
                    (-2.0, f64::NAN, invalid),
                    (-inf, f64::NAN, invalid),
                ],
            ),
        ];
        for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
            for (name, f, inputs) in cases {
                for &(x, expected, expected_flags) in inputs {
                    let (got, flags) =
                        with_rounding_mode(mode, || with_ieee_flags(|| f(black_box(x))));
                    assert_bits_eq(got, expected, &format!("{name}({x}) in mode {mode:#x}"));
                    assert_eq!(flags, expected_flags, "{name}({x}) in mode {mode:#x}");
                }
            }
            for (x, y, expected, expected_flags) in [
                (-0.0, -3.0, -inf, divzero),
                (-0.0, -4.0, inf, divzero),
                (0.0, -3.0, inf, divzero),
                (-0.0, -0.5, inf, divzero),
                (-0.0, -inf, inf, 0),
                (-0.0, 3.0, -0.0, 0),
            ] {
                let (got, flags) = with_rounding_mode(mode, || {
                    with_ieee_flags(|| fastmaths::pow(black_box(x), black_box(y)))
                });
                assert_bits_eq(got, expected, &format!("pow({x}, {y}) in mode {mode:#x}"));
                assert_eq!(flags, expected_flags, "pow({x}, {y}) in mode {mode:#x}");
            }
        }
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn lgamma_rounds_near_overflow() {
        use core::hint::black_box;
        use rug::float::Round;

        for bits in 0x7f57_54d9_278b_51a5..=0x7f57_54d9_278b_51a9 {
            let x = f64::from_bits(bits);
            let reference = Float::with_val(MPFR_PREC, x).ln_gamma();
            for (mode, round) in [
                (FE_TONEAREST, Round::Nearest),
                (FE_DOWNWARD, Round::Down),
                (FE_UPWARD, Round::Up),
                (FE_TOWARDZERO, Round::Zero),
            ] {
                let got = with_rounding_mode(mode, || {
                    let calculate = || fastmaths::lgamma(black_box(x));
                    #[cfg(target_arch = "x86_64")]
                    {
                        let (result, flags) = crate::math::test_fenv::with_ieee_flags(calculate);
                        let expected = if bits >= 0x7f57_54d9_278b_51a8 {
                            0x28
                        } else {
                            0x20
                        };
                        assert_eq!(flags, expected, "lgamma({x:e}) in mode {mode:#x}");
                        result
                    }
                    #[cfg(target_arch = "aarch64")]
                    calculate()
                });
                assert_eq!(
                    got.to_bits(),
                    reference.to_f64_round(round).to_bits(),
                    "lgamma({x:e}) in mode {mode:#x}"
                );
            }
        }
    }

    #[cfg(feature = "mpfr")]
    #[test]
    fn lgamma_tgamma_matches_reference_ulps() {
        for &x in &lgamma_inputs() {
            let actual = fastmaths::lgamma(x);
            let expected = lgamma_reference(x);
            assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("lgamma({x})"));
        }
        for &x in &tgamma_inputs() {
            let actual = fastmaths::tgamma(x);
            let expected = tgamma_reference(x);
            assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("tgamma({x})"));
        }
    }

    #[test]
    fn logb_ilogb_special_cases() {
        assert!(fastmaths::logb(f64::NAN).is_nan());
        assert_eq!(fastmaths::logb(0.0), f64::NEG_INFINITY);
        assert_eq!(fastmaths::logb(f64::INFINITY), f64::INFINITY);
        // glibc's FP_ILOGB0 / FP_ILOGBNAN are target-specific.
        #[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
        let (ilogb0, ilogbnan) = (i32::MIN, i32::MIN);
        #[cfg(not(any(target_arch = "x86_64", target_arch = "x86")))]
        let (ilogb0, ilogbnan) = (-i32::MAX, i32::MAX);
        assert_eq!(fastmaths::ilogb(0.0), ilogb0);
        assert_eq!(fastmaths::ilogb(-0.0), ilogb0);
        assert_eq!(fastmaths::ilogb(f64::INFINITY), i32::MAX);
        assert_eq!(fastmaths::ilogb(f64::NEG_INFINITY), i32::MAX);
        assert_eq!(fastmaths::ilogb(f64::NAN), ilogbnan);
    }

    #[cfg(all(target_os = "linux", target_arch = "x86_64"))]
    #[test]
    fn logb_ilogb_raise_expected_flags() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;

        const INVALID: u32 = 1;
        const DIVBYZERO: u32 = 4;
        let inf = f64::INFINITY;
        let qnan = f64::from_bits(0xfff8_0000_0000_0123);
        let snan = f64::from_bits(0xfff0_0000_0000_0123);
        for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
            for (x, log, log_flags, ilog, ilog_flags) in [
                (0.0, -inf, DIVBYZERO, i32::MIN, INVALID),
                (-0.0, -inf, DIVBYZERO, i32::MIN, INVALID),
                (inf, inf, 0, i32::MAX, INVALID),
                (-inf, inf, 0, i32::MAX, INVALID),
                (qnan, qnan, 0, i32::MIN, INVALID),
                (snan, qnan, INVALID, i32::MIN, INVALID),
                (f64::from_bits(1), -1074.0, 0, -1074, 0),
                (-f64::MIN_POSITIVE, -1022.0, 0, -1022, 0),
                (1.0, 0.0, 0, 0, 0),
                (f64::MAX, 1023.0, 0, 1023, 0),
            ] {
                let (got, flags) =
                    with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::logb(black_box(x))));
                assert_eq!(
                    got.to_bits(),
                    log.to_bits(),
                    "logb({x:e}) in mode {mode:#x}"
                );
                assert_eq!(flags, log_flags, "logb({x:e}) in mode {mode:#x}");
                let (got, flags) =
                    with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::ilogb(black_box(x))));
                assert_eq!(got, ilog, "ilogb({x:e}) in mode {mode:#x}");
                assert_eq!(flags, ilog_flags, "ilogb({x:e}) in mode {mode:#x}");
            }
        }
    }

    #[test]
    fn logb_ilogb_matches_reference_ulps() {
        for &x in &logb_inputs() {
            let actual = fastmaths::logb(x);
            let expected = logb_reference(x);
            assert_bits_eq(actual, expected, &format!("logb({x})"));
        }
        for &x in &ilogb_inputs() {
            let actual = fastmaths::ilogb(x);
            let expected = ilogb_reference(x);
            assert_eq!(
                actual, expected,
                "ilogb({x}) expected {expected}, got {actual}"
            );
        }
    }

    #[test]
    fn modf_special_cases() {
        let (frac, int) = fastmaths::modf(f64::INFINITY);
        assert_eq!(int, f64::INFINITY);
        assert_eq!(frac.to_bits(), 0.0f64.to_bits());
        let (frac, int) = fastmaths::modf(f64::NEG_INFINITY);
        assert_eq!(int, f64::NEG_INFINITY);
        assert_eq!(frac.to_bits(), (-0.0f64).to_bits());
        let (frac, int) = fastmaths::modf(f64::NAN);
        assert!(frac.is_nan());
        assert!(int.is_nan());
    }

    #[test]
    fn modf_matches_reference_ulps() {
        for &x in &modf_inputs() {
            let (frac, int) = fastmaths::modf(x);
            let (frac_e, int_e) = modf_reference(x);
            assert_bits_eq(frac, frac_e, &format!("modf frac({x})"));
            assert_bits_eq(int, int_e, &format!("modf int({x})"));
        }
    }

    #[test]
    fn fdim_fmax_fmin_special_cases() {
        assert!(fastmaths::fdim(f64::NAN, 1.0).is_nan());
        assert_eq!(fastmaths::fmax(0.0, -0.0).to_bits(), 0.0f64.to_bits());
        assert_eq!(fastmaths::fmin(0.0, -0.0).to_bits(), (-0.0f64).to_bits());
    }

    #[test]
    fn fdim_fmax_fmin_matches_reference_bits() {
        for &(x, y) in &fdim_inputs() {
            let actual = fastmaths::fdim(x, y);
            let expected = fdim_reference(x, y);
            assert_bits_eq(actual, expected, &format!("fdim({x},{y})"));
        }
        for &(x, y) in &fmax_inputs() {
            let actual = fastmaths::fmax(x, y);
            let expected = fmax_reference(x, y);
            assert_bits_eq(actual, expected, &format!("fmax({x},{y})"));
        }
        for &(x, y) in &fmin_inputs() {
            let actual = fastmaths::fmin(x, y);
            let expected = fmin_reference(x, y);
            assert_bits_eq(actual, expected, &format!("fmin({x},{y})"));
        }
    }

    #[test]
    fn nextafter_special_cases() {
        assert!(fastmaths::nextafter(f64::NAN, 1.0).is_nan());
        assert!(fastmaths::nextafter(1.0, f64::NAN).is_nan());
        assert_eq!(fastmaths::nextafter(1.0, 1.0), 1.0);
    }

    #[test]
    fn nextafter_matches_reference_ulps() {
        for &(x, y) in &nextafter_inputs() {
            let actual = fastmaths::nextafter(x, y);
            let expected = nextafter_reference(x, y);
            if actual.is_nan() {
                assert!(expected.is_nan(), "nextafter({x},{y}) expected NaN");
            } else {
                assert_eq!(
                    actual.to_bits(),
                    expected.to_bits(),
                    "nextafter({x},{y}) expected {expected:?}, got {actual:?}"
                );
            }
        }
    }

    #[test]
    fn hypot_matches_reference_ulps() {
        for &(x, y) in &hypot_inputs() {
            let actual = fastmaths::hypot(x, y);
            let expected = hypot_reference(x, y);
            assert_ulp_eq(
                actual,
                expected,
                DERIVED_ULP_TOL,
                &format!("hypot({x},{y})"),
            );
        }
    }

    #[test]
    fn fmod_special_cases() {
        assert!(fastmaths::fmod(f64::NAN, 1.0).is_nan());
        assert!(fastmaths::fmod(1.0, f64::NAN).is_nan());
        assert!(fastmaths::fmod(f64::INFINITY, 1.0).is_nan());
        assert!(fastmaths::fmod(1.0, 0.0).is_nan());
        assert_eq!(fastmaths::fmod(0.0, 1.0).to_bits(), 0.0f64.to_bits());
        assert_eq!(fastmaths::fmod(-0.0, 1.0).to_bits(), (-0.0f64).to_bits());
    }

    #[test]
    fn fmod_matches_reference_ulps() {
        for &(x, y) in &fmod_inputs() {
            let actual = fastmaths::fmod(x, y);
            let expected = fmod_reference(x, y);
            assert_bits_eq(actual, expected, &format!("fmod({x},{y})"));
        }
    }

    #[test]
    fn remainder_special_cases() {
        assert!(fastmaths::remainder(f64::NAN, 1.0).is_nan());
        assert!(fastmaths::remainder(1.0, f64::NAN).is_nan());
        assert!(fastmaths::remainder(f64::INFINITY, 1.0).is_nan());
        assert!(fastmaths::remainder(1.0, 0.0).is_nan());
        assert_eq!(fastmaths::remainder(0.0, 1.0).to_bits(), 0.0f64.to_bits());
        assert_eq!(
            fastmaths::remainder(-0.0, 1.0).to_bits(),
            (-0.0f64).to_bits()
        );
        assert_eq!(fastmaths::remainder(1.0, f64::INFINITY), 1.0);
        // x for any finite x and infinite y, the largest values included.
        for xb in [0x7fef_ffff_ffff_ffffu64, 0xffe8_0000_0000_0000] {
            for y in [f64::INFINITY, f64::NEG_INFINITY] {
                let got = fastmaths::remainder(f64::from_bits(xb), y);
                assert_eq!(got.to_bits(), xb, "remainder({xb:#x}, {y})");
            }
        }
    }

    #[test]
    fn remainder_matches_reference_ulps() {
        for &(x, y) in &remainder_inputs() {
            let actual = fastmaths::remainder(x, y);
            let expected = remainder_reference(x, y);
            assert_bits_eq(actual, expected, &format!("remainder({x},{y})"));
        }
    }

    #[test]
    fn pow_matches_reference_ulps() {
        for &(x, y) in &pow_inputs() {
            let actual = fastmaths::pow(x, y);
            let expected = pow_reference(x, y);
            assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("pow({x},{y})"));
        }
    }

    #[test]
    fn pow_regression_negative_tiny_base_negative_odd_int_exp_overflow() {
        let x = -5.048_709_793_414_476e-29_f64;
        let y = -11.0_f64;
        let actual = fastmaths::pow(x, y);
        let expected = pow_reference(x, y);
        assert_ulp_eq(actual, expected, DERIVED_ULP_TOL, &format!("pow({x},{y})"));
    }

    #[test]
    fn sqrt_matches_reference_ulps() {
        for &x in &sqrt_inputs() {
            let actual = fastmaths::sqrt(x);
            let expected = sqrt_reference(x);
            assert_bits_eq(actual, expected, &format!("sqrt({x})"));
        }
    }

    #[test]
    fn cbrt_matches_reference_ulps() {
        for &x in &cbrt_inputs() {
            let actual = fastmaths::cbrt(x);
            let expected = cbrt_reference(x);
            assert_cbrt(actual, expected, &format!("cbrt({x})"));
        }
    }

    #[test]
    fn sin_cos_special_cases() {
        let nan = f64::NAN;
        let pos_inf = f64::INFINITY;
        let neg_inf = f64::NEG_INFINITY;

        assert!(fastmaths::sin(nan).is_nan());
        assert!(fastmaths::cos(nan).is_nan());
        assert!(fastmaths::sin(pos_inf).is_nan());
        assert!(fastmaths::cos(pos_inf).is_nan());
        assert!(fastmaths::sin(neg_inf).is_nan());
        assert!(fastmaths::cos(neg_inf).is_nan());

        let neg_zero = -0.0f64;
        assert_eq!(fastmaths::sin(neg_zero).to_bits(), neg_zero.to_bits());
        assert_eq!(fastmaths::cos(neg_zero).to_bits(), 1.0f64.to_bits());
    }

    #[test]
    fn sin_cos_known_angles() {
        let inputs = [
            0.0,
            FRAC_PI_6,
            FRAC_PI_4,
            PI / 3.0,
            FRAC_PI_2,
            PI,
            2.0 * PI,
            TAU,
            -FRAC_PI_2,
            -PI,
        ];

        for &x in &inputs {
            let sin_expected = sin_reference(x);
            let cos_expected = cos_reference(x);
            let sin_actual = fastmaths::sin(x);
            let cos_actual = fastmaths::cos(x);
            assert_ulp_eq(sin_actual, sin_expected, MAX_ULP_TOL, &format!("sin({x})"));
            assert_ulp_eq(cos_actual, cos_expected, MAX_ULP_TOL, &format!("cos({x})"));
        }
    }

    #[test]
    fn sin_cos_matches_reference_ulps() {
        let inputs = trig_inputs();

        for &x in &inputs {
            let sin_expected = sin_reference(x);
            let cos_expected = cos_reference(x);
            let sin_actual = fastmaths::sin(x);
            let cos_actual = fastmaths::cos(x);
            assert_ulp_eq(sin_actual, sin_expected, MAX_ULP_TOL, &format!("sin({x})"));
            assert_ulp_eq(cos_actual, cos_expected, MAX_ULP_TOL, &format!("cos({x})"));
        }
    }

    #[test]
    fn sincos_matches_reference_ulps() {
        let inputs = trig_inputs();

        for &x in &inputs {
            let (sin_actual, cos_actual) = fastmaths::sincos(x);
            let sin_expected = sin_reference(x);
            let cos_expected = cos_reference(x);
            assert_ulp_eq(
                sin_actual,
                sin_expected,
                MAX_ULP_TOL,
                &format!("sincos sin({x})"),
            );
            assert_ulp_eq(
                cos_actual,
                cos_expected,
                MAX_ULP_TOL,
                &format!("sincos cos({x})"),
            );
        }
    }

    #[cfg(not(target_family = "wasm"))]
    #[test]
    fn exp_matches_glibc_ulps() {
        let Some(lib) = glibc_for_test("FASTMATHS_GLIBC_TEST") else {
            return;
        };
        let exp: libloading::Symbol<unsafe extern "C" fn(f64) -> f64> =
            unsafe { lib.get(b"exp").expect("load exp") };

        for &x in &exp_inputs() {
            let expected = unsafe { exp(x) };
            let actual = fastmaths::exp(x);
            let context = format!("glibc exp({x})");
            assert_ulp_eq_glibc(actual, expected, MAX_ULP_TOL, &context);
        }
    }

    #[cfg(not(target_family = "wasm"))]
    #[test]
    fn ln_matches_glibc_ulps() {
        let Some(lib) = glibc_for_test("FASTMATHS_GLIBC_TEST") else {
            return;
        };
        let log: libloading::Symbol<unsafe extern "C" fn(f64) -> f64> =
            unsafe { lib.get(b"log").expect("load log") };

        for &x in &ln_inputs() {
            let expected = unsafe { log(x) };
            let actual = fastmaths::ln(x);
            let context = format!("glibc log({x})");
            assert_ulp_eq_glibc(actual, expected, MAX_ULP_TOL, &context);
        }
    }

    #[cfg(not(target_family = "wasm"))]
    #[test]
    fn sin_cos_match_glibc_ulps() {
        let Some(lib) = glibc_for_test("FASTMATHS_GLIBC_TEST") else {
            return;
        };
        let sin: libloading::Symbol<unsafe extern "C" fn(f64) -> f64> =
            unsafe { lib.get(b"sin").expect("load sin") };
        let cos: libloading::Symbol<unsafe extern "C" fn(f64) -> f64> =
            unsafe { lib.get(b"cos").expect("load cos") };

        for &x in &trig_inputs() {
            let sin_expected = unsafe { sin(x) };
            let cos_expected = unsafe { cos(x) };
            let sin_actual = fastmaths::sin(x);
            let cos_actual = fastmaths::cos(x);
            assert_ulp_eq_glibc(
                sin_actual,
                sin_expected,
                MAX_ULP_TOL,
                &format!("glibc sin({x})"),
            );
            assert_ulp_eq_glibc(
                cos_actual,
                cos_expected,
                MAX_ULP_TOL,
                &format!("glibc cos({x})"),
            );
        }
    }

    /// Prints a table of glibc's and fastmaths' bits at a few inputs (asserts
    /// nothing): `FASTMATHS_GLIBC_TEST=1 cargo test compare_glibc_fastmaths
    /// -- --ignored --nocapture`.
    #[cfg(not(target_family = "wasm"))]
    #[test]
    #[ignore = "report only, asserts nothing"]
    fn compare_glibc_fastmaths() {
        let Some(lib) = glibc_for_test("FASTMATHS_GLIBC_TEST") else {
            return;
        };
        unsafe {
            let g_exp: libloading::Symbol<unsafe extern "C" fn(f64) -> f64> =
                lib.get(b"exp").unwrap();
            let g_log: libloading::Symbol<unsafe extern "C" fn(f64) -> f64> =
                lib.get(b"log").unwrap();
            let g_sin: libloading::Symbol<unsafe extern "C" fn(f64) -> f64> =
                lib.get(b"sin").unwrap();
            let g_cos: libloading::Symbol<unsafe extern "C" fn(f64) -> f64> =
                lib.get(b"cos").unwrap();

            let test_inputs = [1.0, 2.0, PI, 1e10, -6.5684415251369026e19, 0.0, -0.0];

            std::println!("| Input | Func | glibc (bits) | fastmaths (bits) | ULP Delta |");
            std::println!("| :--- | :--- | :--- | :--- | :--- |");
            for &x in &test_inputs {
                type CFn = unsafe extern "C" fn(f64) -> f64;
                type RustFn = fn(f64) -> f64;
                type FnSpec = (&'static str, CFn, RustFn);

                let fns: [FnSpec; 4] = [
                    ("exp", *g_exp, fastmaths::exp),
                    ("log", *g_log, fastmaths::ln),
                    ("sin", *g_sin, fastmaths::sin),
                    ("cos", *g_cos, fastmaths::cos),
                ];
                for (name, gf, ff) in fns {
                    let gv = gf(x);
                    let fv = ff(x);
                    let delta = ulp_error(fv, gv);
                    std::println!(
                        "| {:e} | {} | {:016x} | {:016x} | {:.4} |",
                        x,
                        name,
                        gv.to_bits(),
                        fv.to_bits(),
                        delta
                    );
                }
            }
        }
    }

    /// For glibc_distribution_ulps: fastmaths' `f` within 1 step of glibc's
    /// `g`. With MPFR (`$mp`, only evaluated then), a larger difference is
    /// accepted when `f` is within 1 ULP of the exact value and at least as
    /// close to it as `g`: results may differ from glibc where they are
    /// closer to MPFR (glibc's lgamma, tgamma, cbrt, tanh, ... err by more
    /// than 1 ULP). Without MPFR there is no reference to say which is off.
    #[cfg(not(target_family = "wasm"))]
    macro_rules! assert_glibc_parity {
        ($f:expr, $g:expr, $mp:expr, $ctx:expr) => {{
            let (f, g): (f64, f64) = ($f, $g);
            #[cfg(feature = "mpfr")]
            if f.is_finite() && g.is_finite() && ulp_error(f, g) > 1.0 {
                let mp = Reference::from($mp);
                let (ef, eg) = (mp.error(f), mp.error(g));
                assert!(
                    mp.within(f, 1.0) && ef <= eg,
                    "{}: fast {f} (error {ef:.3} ULP) vs glibc {g} ({eg:.3} ULP)",
                    $ctx
                );
            } else {
                assert_ulp_eq_glibc(f, g, 1.0, $ctx);
            }
            #[cfg(not(feature = "mpfr"))]
            assert_ulp_eq_glibc(f, g, 1.0, $ctx);
        }};
    }

    #[cfg(not(target_family = "wasm"))]
    #[test]
    fn glibc_distribution_ulps() {
        let Some(lib) = glibc_for_test("FASTMATHS_GLIBC_DIST") else {
            return;
        };

        type CFn = unsafe extern "C" fn(f64) -> f64;
        type CFn2 = unsafe extern "C" fn(f64, f64) -> f64;

        let exp: libloading::Symbol<CFn> = unsafe { lib.get(b"exp").unwrap() };
        let exp2: libloading::Symbol<CFn> = unsafe { lib.get(b"exp2").unwrap() };
        let expm1: libloading::Symbol<CFn> = unsafe { lib.get(b"expm1").unwrap() };
        let log: libloading::Symbol<CFn> = unsafe { lib.get(b"log").unwrap() };
        let log2: libloading::Symbol<CFn> = unsafe { lib.get(b"log2").unwrap() };
        let log10: libloading::Symbol<CFn> = unsafe { lib.get(b"log10").unwrap() };
        let log1p: libloading::Symbol<CFn> = unsafe { lib.get(b"log1p").unwrap() };
        let lgamma: libloading::Symbol<CFn> = unsafe { lib.get(b"lgamma").unwrap() };
        let tgamma: libloading::Symbol<CFn> = unsafe { lib.get(b"tgamma").unwrap() };
        let sin: libloading::Symbol<CFn> = unsafe { lib.get(b"sin").unwrap() };
        let cos: libloading::Symbol<CFn> = unsafe { lib.get(b"cos").unwrap() };
        let tan: libloading::Symbol<CFn> = unsafe { lib.get(b"tan").unwrap() };
        let asin: libloading::Symbol<CFn> = unsafe { lib.get(b"asin").unwrap() };
        let acos: libloading::Symbol<CFn> = unsafe { lib.get(b"acos").unwrap() };
        let atan: libloading::Symbol<CFn> = unsafe { lib.get(b"atan").unwrap() };
        let atan2: libloading::Symbol<CFn2> = unsafe { lib.get(b"atan2").unwrap() };
        let sinh: libloading::Symbol<CFn> = unsafe { lib.get(b"sinh").unwrap() };
        let cosh: libloading::Symbol<CFn> = unsafe { lib.get(b"cosh").unwrap() };
        let tanh: libloading::Symbol<CFn> = unsafe { lib.get(b"tanh").unwrap() };
        let hypot: libloading::Symbol<CFn2> = unsafe { lib.get(b"hypot").unwrap() };
        let fmod: libloading::Symbol<CFn2> = unsafe { lib.get(b"fmod").unwrap() };
        let remainder: libloading::Symbol<CFn2> = unsafe { lib.get(b"remainder").unwrap() };
        let pow: libloading::Symbol<CFn2> = unsafe { lib.get(b"pow").unwrap() };
        let sqrt: libloading::Symbol<CFn> = unsafe { lib.get(b"sqrt").unwrap() };
        let cbrt: libloading::Symbol<CFn> = unsafe { lib.get(b"cbrt").unwrap() };

        let mut state = 0x1234_5678_9abc_def0u64;
        let samples = 256usize;

        for _ in 0..samples {
            let x = rand_range(&mut state, -100.0, 100.0);
            let g = unsafe { exp(x) };
            let f = fastmaths::exp(x);
            assert_glibc_parity!(f, g, mpfr_exp(x), &format!("glibc dist exp({x})"));
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -100.0, 100.0);
            let g = unsafe { exp2(x) };
            let f = fastmaths::exp2(x);
            assert_glibc_parity!(f, g, mpfr_exp2(x), &format!("glibc dist exp2({x})"));
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1.0, 1.0);
            let g = unsafe { expm1(x) };
            let f = fastmaths::expm1(x);
            assert_glibc_parity!(f, g, mpfr_expm1(x), &format!("glibc dist expm1({x})"));
        }

        for _ in 0..samples {
            let x = rand_f64_pos(&mut state);
            let g = unsafe { log(x) };
            let f = fastmaths::ln(x);
            assert_glibc_parity!(f, g, mpfr_ln(x), &format!("glibc dist ln({x})"));
        }

        for _ in 0..samples {
            let x = rand_f64_pos(&mut state);
            let g = unsafe { log2(x) };
            let f = fastmaths::log2(x);
            assert_glibc_parity!(f, g, mpfr_log2(x), &format!("glibc dist log2({x})"));
        }

        for _ in 0..samples {
            let x = rand_f64_pos(&mut state);
            let g = unsafe { log10(x) };
            let f = fastmaths::log10(x);
            assert_glibc_parity!(f, g, mpfr_log10(x), &format!("glibc dist log10({x})"));
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -0.9, 1e6);
            let g = unsafe { log1p(x) };
            let f = fastmaths::log1p(x);
            assert_glibc_parity!(f, g, mpfr_log1p(x), &format!("glibc dist log1p({x})"));
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -20.0, 20.0);
            if x <= 0.0 && x == x.trunc() {
                continue;
            }
            let g = unsafe { lgamma(x) };
            let f = fastmaths::lgamma(x);
            assert_glibc_parity!(f, g, mpfr_lgamma(x), &format!("glibc dist lgamma({x})"));
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -20.0, 20.0);
            if x <= 0.0 && x == x.trunc() {
                continue;
            }
            let g = unsafe { tgamma(x) };
            let f = fastmaths::tgamma(x);
            assert_glibc_parity!(f, g, mpfr_tgamma(x), &format!("glibc dist tgamma({x})"));
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1e6, 1e6);
            let g = unsafe { sin(x) };
            let f = fastmaths::sin(x);
            assert_glibc_parity!(f, g, mpfr_sin(x), &format!("glibc dist sin({x})"));
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1e6, 1e6);
            let g = unsafe { cos(x) };
            let f = fastmaths::cos(x);
            assert_glibc_parity!(f, g, mpfr_cos(x), &format!("glibc dist cos({x})"));
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1e6, 1e6);
            let g = unsafe { tan(x) };
            let f = fastmaths::tan(x);
            assert_glibc_parity!(f, g, mpfr_tan(x), &format!("glibc dist tan({x})"));
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1.0, 1.0);
            let g = unsafe { asin(x) };
            let f = fastmaths::asin(x);
            assert_glibc_parity!(f, g, mpfr_asin(x), &format!("glibc dist asin({x})"));
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1.0, 1.0);
            let g = unsafe { acos(x) };
            let f = fastmaths::acos(x);
            assert_glibc_parity!(f, g, mpfr_acos(x), &format!("glibc dist acos({x})"));
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1e6, 1e6);
            let g = unsafe { atan(x) };
            let f = fastmaths::atan(x);
            assert_glibc_parity!(f, g, mpfr_atan(x), &format!("glibc dist atan({x})"));
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -20.0, 20.0);
            let g = unsafe { sinh(x) };
            let f = fastmaths::sinh(x);
            assert_glibc_parity!(f, g, mpfr_sinh(x), &format!("glibc dist sinh({x})"));
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -20.0, 20.0);
            let g = unsafe { cosh(x) };
            let f = fastmaths::cosh(x);
            assert_glibc_parity!(f, g, mpfr_cosh(x), &format!("glibc dist cosh({x})"));
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -20.0, 20.0);
            let g = unsafe { tanh(x) };
            let f = fastmaths::tanh(x);
            assert_glibc_parity!(f, g, mpfr_tanh(x), &format!("glibc dist tanh({x})"));
        }

        for _ in 0..samples {
            let y = rand_range(&mut state, -1e6, 1e6);
            let x = rand_range(&mut state, -1e6, 1e6);
            if x == 0.0 && y == 0.0 {
                continue;
            }
            let g = unsafe { atan2(y, x) };
            let f = fastmaths::atan2(y, x);
            assert_glibc_parity!(
                f,
                g,
                mpfr_atan2(y, x),
                &format!("glibc dist atan2({y},{x})")
            );
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1e200, 1e200);
            let y = rand_range(&mut state, -1e200, 1e200);
            let g = unsafe { hypot(x, y) };
            let f = fastmaths::hypot(x, y);
            assert_glibc_parity!(
                f,
                g,
                mpfr_hypot(x, y),
                &format!("glibc dist hypot({x},{y})")
            );
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1e6, 1e6);
            let mut y = rand_range(&mut state, 1e-6, 1e6);
            if rand_u64(&mut state) & 1 == 0 {
                y = -y;
            }
            let g = unsafe { fmod(x, y) };
            let f = fastmaths::fmod(x, y);
            assert_glibc_parity!(
                f,
                g,
                mpfr_fmod_f64(x, y),
                &format!("glibc dist fmod({x},{y})")
            );
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1e6, 1e6);
            let mut y = rand_range(&mut state, 1e-6, 1e6);
            if rand_u64(&mut state) & 1 == 0 {
                y = -y;
            }
            let g = unsafe { remainder(x, y) };
            let f = fastmaths::remainder(x, y);
            assert_glibc_parity!(
                f,
                g,
                mpfr_remainder_f64(x, y),
                &format!("glibc dist remainder({x},{y})")
            );
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, 0.1, 10.0);
            let y = rand_range(&mut state, -10.0, 10.0);
            let g = unsafe { pow(x, y) };
            let f = fastmaths::pow(x, y);
            assert_glibc_parity!(f, g, mpfr_pow(x, y), &format!("glibc dist pow({x},{y})"));
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, 0.0, 1e300);
            let g = unsafe { sqrt(x) };
            let f = fastmaths::sqrt(x);
            assert_glibc_parity!(f, g, mpfr_sqrt(x), &format!("glibc dist sqrt({x})"));
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1e300, 1e300);
            let g = unsafe { cbrt(x) };
            let f = fastmaths::cbrt(x);
            assert_glibc_parity!(f, g, mpfr_cbrt(x), &format!("glibc dist cbrt({x})"));
        }
    }

    /// For glibc_distribution_accuracy: per-function tallies of fastmaths
    /// and glibc against MPFR. Every fastmaths result must be within 1 ULP
    /// (true error); over the sample, fastmaths must also be at least as
    /// close to MPFR as glibc: no more misrounded results, no more inputs
    /// where it is further from the exact value than glibc's result (than
    /// the reverse), and no larger maximum error (unless at most 1/2 ULP).
    ///
    /// A per-input "never worse than glibc" rule cannot hold for two
    /// different, nearly correctly rounded implementations, and the counts
    /// of two equally good ones differ by chance: the count comparisons
    /// allow a 3-sigma margin (a sign test; e.g. 3 vs 2 misrounded passes,
    /// 271 vs 14 fails), and the maximum 0.01 ULP.
    #[cfg(feature = "mpfr")]
    #[derive(Default)]
    struct GlibcCmp {
        funcs: std::collections::BTreeMap<&'static str, GlibcTally>,
    }

    #[cfg(feature = "mpfr")]
    #[derive(Default)]
    struct GlibcTally {
        n: usize,
        f_wrong: usize,
        g_wrong: usize,
        f_worse: usize,
        g_worse: usize,
        f_max: f64,
        g_max: f64,
        f_max_at: String,
        f_worse_at: String,
    }

    #[cfg(feature = "mpfr")]
    impl GlibcCmp {
        /// Records fastmaths' `f` and glibc's `g` at one input, with `mp`
        /// the correctly rounded MPFR result just computed (its exact value
        /// gives the true errors).
        fn add(
            &mut self,
            name: &'static str,
            at: core::fmt::Arguments,
            f: f64,
            g: f64,
            mp: impl Into<Reference>,
        ) {
            let mp = mp.into();
            let (err_f, err_g) = (mp.error(f), mp.error(g));
            assert!(
                mp.within(f, 1.0),
                "mpfr {name} true error {err_f} reaches or exceeds 1 ULP at {at}"
            );
            let mp = mp.rounded(Round::Nearest);
            let same = |v: f64| v.to_bits() == mp.to_bits() || (v.is_nan() && mp.is_nan());
            let t = self.funcs.entry(name).or_default();
            t.n += 1;
            t.f_wrong += usize::from(!same(f));
            t.g_wrong += usize::from(!same(g));
            if err_f > err_g {
                t.f_worse += 1;
                if t.f_worse_at.is_empty() {
                    t.f_worse_at = format!("{at} (fast {err_f:.4}, glibc {err_g:.4})");
                }
            } else if err_g > err_f {
                t.g_worse += 1;
            }
            if err_f > t.f_max {
                t.f_max = err_f;
                t.f_max_at = format!("{at}");
            }
            t.g_max = t.g_max.max(err_g);
        }

        /// Asserts the per-function criteria, listing every failure.
        fn finish(&self) {
            let mut failures = Vec::new();
            // a exceeds b by more than chance allows (3 sigma, sign test).
            let beyond_noise =
                |a: usize, b: usize| a as f64 - b as f64 > 3.0 * ((a + b) as f64).sqrt();
            for (name, t) in &self.funcs {
                if beyond_noise(t.f_wrong, t.g_wrong) {
                    failures.push(format!(
                        "{name}: {} of {} misrounded, glibc {}",
                        t.f_wrong, t.n, t.g_wrong
                    ));
                }
                if beyond_noise(t.f_worse, t.g_worse) {
                    failures.push(format!(
                        "{name}: further from MPFR than glibc at {} inputs, closer at {} (e.g. {})",
                        t.f_worse, t.g_worse, t.f_worse_at
                    ));
                }
                if t.f_max > t.g_max.max(0.5) + 0.01 {
                    failures.push(format!(
                        "{name}: max error {:.4} ULP at {} > glibc's {:.4}",
                        t.f_max, t.f_max_at, t.g_max
                    ));
                }
            }
            assert!(
                failures.is_empty(),
                "fastmaths less accurate than glibc:\n{}",
                failures.join("\n")
            );
        }
    }

    #[cfg(feature = "mpfr")]
    #[cfg(not(target_family = "wasm"))]
    #[test]
    fn glibc_distribution_accuracy() {
        let Some(lib) = glibc_for_test("FASTMATHS_GLIBC_DIST") else {
            return;
        };

        type CFn = unsafe extern "C" fn(f64) -> f64;
        type CFn2 = unsafe extern "C" fn(f64, f64) -> f64;

        let exp: libloading::Symbol<CFn> = unsafe { lib.get(b"exp").unwrap() };
        let log: libloading::Symbol<CFn> = unsafe { lib.get(b"log").unwrap() };
        let sin: libloading::Symbol<CFn> = unsafe { lib.get(b"sin").unwrap() };
        let cos: libloading::Symbol<CFn> = unsafe { lib.get(b"cos").unwrap() };
        let tan: libloading::Symbol<CFn> = unsafe { lib.get(b"tan").unwrap() };
        let exp2: libloading::Symbol<CFn> = unsafe { lib.get(b"exp2").unwrap() };
        let expm1: libloading::Symbol<CFn> = unsafe { lib.get(b"expm1").unwrap() };
        let log2: libloading::Symbol<CFn> = unsafe { lib.get(b"log2").unwrap() };
        let log10: libloading::Symbol<CFn> = unsafe { lib.get(b"log10").unwrap() };
        let log1p: libloading::Symbol<CFn> = unsafe { lib.get(b"log1p").unwrap() };
        let lgamma: libloading::Symbol<CFn> = unsafe { lib.get(b"lgamma").unwrap() };
        let tgamma: libloading::Symbol<CFn> = unsafe { lib.get(b"tgamma").unwrap() };
        let atan: libloading::Symbol<CFn> = unsafe { lib.get(b"atan").unwrap() };
        let atan2: libloading::Symbol<CFn2> = unsafe { lib.get(b"atan2").unwrap() };
        let asin: libloading::Symbol<CFn> = unsafe { lib.get(b"asin").unwrap() };
        let acos: libloading::Symbol<CFn> = unsafe { lib.get(b"acos").unwrap() };
        let sinh: libloading::Symbol<CFn> = unsafe { lib.get(b"sinh").unwrap() };
        let cosh: libloading::Symbol<CFn> = unsafe { lib.get(b"cosh").unwrap() };
        let tanh: libloading::Symbol<CFn> = unsafe { lib.get(b"tanh").unwrap() };
        let asinh: libloading::Symbol<CFn> = unsafe { lib.get(b"asinh").unwrap() };
        let acosh: libloading::Symbol<CFn> = unsafe { lib.get(b"acosh").unwrap() };
        let atanh: libloading::Symbol<CFn> = unsafe { lib.get(b"atanh").unwrap() };
        let erf: libloading::Symbol<CFn> = unsafe { lib.get(b"erf").unwrap() };
        let erfc: libloading::Symbol<CFn> = unsafe { lib.get(b"erfc").unwrap() };
        let exp10: libloading::Symbol<CFn> = unsafe { lib.get(b"exp10").unwrap() };
        let hypot: libloading::Symbol<CFn2> = unsafe { lib.get(b"hypot").unwrap() };
        let fmod: libloading::Symbol<CFn2> = unsafe { lib.get(b"fmod").unwrap() };
        let remainder: libloading::Symbol<CFn2> = unsafe { lib.get(b"remainder").unwrap() };
        let pow: libloading::Symbol<CFn2> = unsafe { lib.get(b"pow").unwrap() };
        let sqrt: libloading::Symbol<CFn> = unsafe { lib.get(b"sqrt").unwrap() };
        let cbrt: libloading::Symbol<CFn> = unsafe { lib.get(b"cbrt").unwrap() };

        let mut state = 0xdead_beef_cafe_f00du64;
        let samples = 2000usize;
        let mut cmp = GlibcCmp::default();

        for _ in 0..samples {
            let x = rand_range(&mut state, -100.0, 100.0);
            let mp = mpfr_exp(x);
            let g = unsafe { exp(x) };
            let f = fastmaths::exp(x);
            cmp.add("exp", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_f64_pos(&mut state);
            let mp = mpfr_ln(x);
            let g = unsafe { log(x) };
            let f = fastmaths::ln(x);
            cmp.add("ln", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1e6, 1e6);
            let mp = mpfr_sin(x);
            let g = unsafe { sin(x) };
            let f = fastmaths::sin(x);
            cmp.add("sin", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1e6, 1e6);
            let mp = mpfr_cos(x);
            let g = unsafe { cos(x) };
            let f = fastmaths::cos(x);
            cmp.add("cos", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1e6, 1e6);
            let mp = mpfr_tan(x);
            let g = unsafe { tan(x) };
            let f = fastmaths::tan(x);
            cmp.add("tan", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -100.0, 100.0);
            let mp = mpfr_exp2(x);
            let g = unsafe { exp2(x) };
            let f = fastmaths::exp2(x);
            cmp.add("exp2", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1.0, 1.0);
            let mp = mpfr_expm1(x);
            let g = unsafe { expm1(x) };
            let f = fastmaths::expm1(x);
            cmp.add("expm1", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_f64_pos(&mut state);
            let mp = mpfr_log2(x);
            let g = unsafe { log2(x) };
            let f = fastmaths::log2(x);
            cmp.add("log2", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_f64_pos(&mut state);
            let mp = mpfr_log10(x);
            let g = unsafe { log10(x) };
            let f = fastmaths::log10(x);
            cmp.add("log10", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -0.9, 1e6);
            let mp = mpfr_log1p(x);
            let g = unsafe { log1p(x) };
            let f = fastmaths::log1p(x);
            cmp.add("log1p", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -20.0, 20.0);
            if x <= 0.0 && x == x.trunc() {
                continue;
            }
            let mp = mpfr_lgamma(x);
            let g = unsafe { lgamma(x) };
            let f = fastmaths::lgamma(x);
            cmp.add("lgamma", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -20.0, 20.0);
            if x <= 0.0 && x == x.trunc() {
                continue;
            }
            let mp = mpfr_tgamma(x);
            let g = unsafe { tgamma(x) };
            let f = fastmaths::tgamma(x);
            cmp.add("tgamma", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, 0.1, 10.0);
            let y = rand_range(&mut state, -10.0, 10.0);
            let mp = mpfr_pow(x, y);
            let g = unsafe { pow(x, y) };
            let f = fastmaths::pow(x, y);
            cmp.add("pow", format_args!("{x},{y}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1e6, 1e6);
            let mp = mpfr_atan(x);
            let g = unsafe { atan(x) };
            let f = fastmaths::atan(x);
            cmp.add("atan", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1.0, 1.0);
            let mp = mpfr_asin(x);
            let g = unsafe { asin(x) };
            let f = fastmaths::asin(x);
            cmp.add("asin", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1.0, 1.0);
            let mp = mpfr_acos(x);
            let g = unsafe { acos(x) };
            let f = fastmaths::acos(x);
            cmp.add("acos", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let y = rand_range(&mut state, -1e6, 1e6);
            let x = rand_range(&mut state, -1e6, 1e6);
            if x == 0.0 && y == 0.0 {
                continue;
            }
            let mp = mpfr_atan2(y, x);
            let g = unsafe { atan2(y, x) };
            let f = fastmaths::atan2(y, x);
            cmp.add("atan2", format_args!("{y},{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -20.0, 20.0);
            let mp = mpfr_sinh(x);
            let g = unsafe { sinh(x) };
            let f = fastmaths::sinh(x);
            cmp.add("sinh", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -20.0, 20.0);
            let mp = mpfr_cosh(x);
            let g = unsafe { cosh(x) };
            let f = fastmaths::cosh(x);
            cmp.add("cosh", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -20.0, 20.0);
            let mp = mpfr_tanh(x);
            let g = unsafe { tanh(x) };
            let f = fastmaths::tanh(x);
            cmp.add("tanh", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -20.0, 20.0);
            let mp = mpfr_asinh(x);
            let g = unsafe { asinh(x) };
            let f = fastmaths::asinh(x);
            cmp.add("asinh", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, 1.0, 1e6);
            let mp = mpfr_acosh(x);
            let g = unsafe { acosh(x) };
            let f = fastmaths::acosh(x);
            cmp.add("acosh", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -0.99, 0.99);
            let mp = mpfr_atanh(x);
            let g = unsafe { atanh(x) };
            let f = fastmaths::atanh(x);
            cmp.add("atanh", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -3.0, 3.0);
            let mp = mpfr_erf(x);
            let g = unsafe { erf(x) };
            let f = fastmaths::erf(x);
            cmp.add("erf", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -3.0, 3.0);
            let mp = mpfr_erfc(x);
            let g = unsafe { erfc(x) };
            let f = fastmaths::erfc(x);
            cmp.add("erfc", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -50.0, 50.0);
            let mp = mpfr_exp10(x);
            let g = unsafe { exp10(x) };
            let f = fastmaths::exp10(x);
            cmp.add("exp10", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1e200, 1e200);
            let y = rand_range(&mut state, -1e200, 1e200);
            let mp = mpfr_hypot(x, y);
            let g = unsafe { hypot(x, y) };
            let f = fastmaths::hypot(x, y);
            cmp.add("hypot", format_args!("{x},{y}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1e6, 1e6);
            let mut y = rand_range(&mut state, 1e-6, 1e6);
            if rand_u64(&mut state) & 1 == 0 {
                y = -y;
            }
            let mp = mpfr_fmod_f64(x, y);
            let g = unsafe { fmod(x, y) };
            let f = fastmaths::fmod(x, y);
            cmp.add("fmod", format_args!("{x},{y}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1e6, 1e6);
            let mut y = rand_range(&mut state, 1e-6, 1e6);
            if rand_u64(&mut state) & 1 == 0 {
                y = -y;
            }
            let mp = mpfr_remainder_f64(x, y);
            let g = unsafe { remainder(x, y) };
            let f = fastmaths::remainder(x, y);
            cmp.add("remainder", format_args!("{x},{y}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, 0.0, 1e300);
            let mp = mpfr_sqrt(x);
            let g = unsafe { sqrt(x) };
            let f = fastmaths::sqrt(x);
            cmp.add("sqrt", format_args!("{x}"), f, g, mp);
        }

        for _ in 0..samples {
            let x = rand_range(&mut state, -1e300, 1e300);
            let mp = mpfr_cbrt(x);
            let g = unsafe { cbrt(x) };
            let f = fastmaths::cbrt(x);
            cmp.add("cbrt", format_args!("{x}"), f, g, mp);
        }

        // The same functions over their whole domains, log-uniform (the
        // uniform samples above mostly have the range's largest exponents).
        type Logged = (
            &'static str,
            &'static [u8],
            fn(f64) -> f64,
            fn(f64) -> Reference,
            f64,
            f64,
            bool,
        );
        let logged: [Logged; 24] = [
            ("exp", b"exp", fastmaths::exp, mpfr_exp, 1e-20, 709.0, true),
            (
                "exp2",
                b"exp2",
                fastmaths::exp2,
                mpfr_exp2,
                1e-20,
                1023.0,
                true,
            ),
            (
                "exp10",
                b"exp10",
                fastmaths::exp10,
                mpfr_exp10,
                1e-20,
                308.0,
                true,
            ),
            (
                "expm1",
                b"expm1",
                fastmaths::expm1,
                mpfr_expm1,
                1e-20,
                709.0,
                true,
            ),
            ("ln", b"log", fastmaths::ln, mpfr_ln, 1e-307, 1e308, false),
            (
                "log1p",
                b"log1p",
                fastmaths::log1p,
                mpfr_log1p,
                1e-20,
                1e300,
                false,
            ),
            ("sin", b"sin", fastmaths::sin, mpfr_sin, 1e-20, 1e6, true),
            ("cos", b"cos", fastmaths::cos, mpfr_cos, 1e-20, 1e6, true),
            ("tan", b"tan", fastmaths::tan, mpfr_tan, 1e-20, 1e6, true),
            (
                "asin",
                b"asin",
                fastmaths::asin,
                mpfr_asin,
                1e-20,
                1.0,
                true,
            ),
            (
                "acos",
                b"acos",
                fastmaths::acos,
                mpfr_acos,
                1e-20,
                1.0,
                true,
            ),
            (
                "atan",
                b"atan",
                fastmaths::atan,
                mpfr_atan,
                1e-20,
                1e20,
                true,
            ),
            (
                "sinh",
                b"sinh",
                fastmaths::sinh,
                mpfr_sinh,
                1e-20,
                709.0,
                true,
            ),
            (
                "cosh",
                b"cosh",
                fastmaths::cosh,
                mpfr_cosh,
                1e-20,
                709.0,
                true,
            ),
            (
                "tanh",
                b"tanh",
                fastmaths::tanh,
                mpfr_tanh,
                1e-20,
                20.0,
                true,
            ),
            (
                "asinh",
                b"asinh",
                fastmaths::asinh,
                mpfr_asinh,
                1e-20,
                1e300,
                true,
            ),
            (
                "acosh",
                b"acosh",
                fastmaths::acosh,
                mpfr_acosh,
                1.0,
                1e300,
                false,
            ),
            (
                "atanh",
                b"atanh",
                fastmaths::atanh,
                mpfr_atanh,
                1e-20,
                1.0,
                true,
            ),
            ("erf", b"erf", fastmaths::erf, mpfr_erf, 1e-20, 6.0, true),
            (
                "erfc",
                b"erfc",
                fastmaths::erfc,
                mpfr_erfc,
                1e-20,
                27.0,
                true,
            ),
            (
                "cbrt",
                b"cbrt",
                fastmaths::cbrt,
                mpfr_cbrt,
                1e-300,
                1e300,
                true,
            ),
            (
                "sqrt",
                b"sqrt",
                fastmaths::sqrt,
                mpfr_sqrt,
                1e-300,
                1e300,
                false,
            ),
            (
                "lgamma",
                b"lgamma",
                fastmaths::lgamma,
                mpfr_lgamma,
                1e-20,
                1e300,
                true,
            ),
            (
                "tgamma",
                b"tgamma",
                fastmaths::tgamma,
                mpfr_tgamma,
                1e-20,
                171.0,
                true,
            ),
        ];
        for (name, sym, f, mp, lo, hi, signed) in logged {
            let g: libloading::Symbol<CFn> = unsafe { lib.get(sym).unwrap() };
            for _ in 0..samples {
                let u = rand_f64_unit(&mut state);
                let mut x = (lo.ln() + u * (hi.ln() - lo.ln())).exp().min(hi);
                if signed && rand_f64_unit(&mut state) < 0.5 {
                    x = -x;
                }
                let m = mp(x);
                if !m.rounded(Round::Nearest).is_finite()
                    || (x <= 0.0 && x == x.floor() && name.ends_with("gamma"))
                {
                    continue;
                }
                let g = unsafe { g(x) };
                cmp.add(name, format_args!("{x}"), f(x), g, m);
            }
        }
        cmp.finish();
    }

    // ---- exact references, classification, sincos ----

    /// The bit-level references (used without the mpfr feature) agree with
    /// MPFR's (frexp, ldexp/scalbn/scalbln, logb, ilogb, modf, remquo).
    #[cfg(feature = "mpfr")]
    #[test]
    fn exact_bit_references_match_mpfr() {
        let mut state = 0x6269_7472_6566_7321u64;
        let mut xs = vec![
            0.0,
            -0.0,
            f64::MAX,
            -f64::MAX,
            f64::from_bits(1),
            f64::MIN_POSITIVE,
        ];
        for _ in 0..4000 {
            let r = rand_u64(&mut state);
            // Any finite value, either sign.
            xs.push(f64::from_bits(
                r & !(0x7ffu64 << 52) | ((r >> 7) % 0x7ff) << 52,
            ));
        }
        for &x in &xs {
            let (m, e) = frexp_bits(x);
            let (mm, me) = mpfr_frexp_f64(x);
            assert_bits_eq(m, mm, &format!("frexp_bits({x:e})"));
            if x != 0.0 {
                assert_eq!(e, me, "frexp_bits({x:e}) exponent");
            }
            assert_bits_eq(logb_bits(x), mpfr_logb_f64(x), &format!("logb_bits({x:e})"));
            assert_eq!(ilogb_bits(x), mpfr_ilogb_i32(x), "ilogb_bits({x:e})");
            let (f, i) = modf_bits(x);
            let (mf, mi) = mpfr_modf_f64(x);
            assert_bits_eq(f, mf, &format!("modf_bits({x:e}) frac"));
            assert_bits_eq(i, mi, &format!("modf_bits({x:e}) int"));
            let n = (rand_u64(&mut state) % 4400) as i64 - 2200;
            assert_bits_eq(
                ldexp_bits(x, n),
                mpfr_scalbln_f64(x, n),
                &format!("ldexp_bits({x:e}, {n})"),
            );
            let y = xs[(rand_u64(&mut state) % xs.len() as u64) as usize];
            for (x, y) in [(x, y), (x, y * 1e-5), (x, 3.0), (x * 1e-300, y)] {
                let (r, q) = remquo_bits(x, y);
                let (mr, mq) = remquo_reference(x, y);
                assert_bits_eq(r, mr, &format!("remquo_bits({x:e}, {y:e})"));
                assert_eq!(q, mq, "remquo_bits({x:e}, {y:e}) quotient");
            }
        }
    }

    /// fpclassify, isfinite, isinf, isnan and signbit against a direct
    /// reading of the bits: special values, every exponent and random
    /// patterns (NaN payloads, subnormals).
    #[test]
    fn classification_matches_bits() {
        assert_eq!(
            [
                fastmaths::FP_NAN,
                fastmaths::FP_INFINITE,
                fastmaths::FP_ZERO,
                fastmaths::FP_SUBNORMAL,
                fastmaths::FP_NORMAL
            ],
            [0, 1, 2, 3, 4],
            "glibc's FP_* values"
        );
        let mut bits = vec![
            0u64,
            1,
            0x000f_ffff_ffff_ffff,
            0x0010_0000_0000_0000,
            0x3ff0_0000_0000_0000,
            0x7fef_ffff_ffff_ffff,
            0x7ff0_0000_0000_0000,
            0x7ff0_0000_0000_0001,
            0x7ff4_0000_0000_0000,
            0x7ff8_0000_0000_0000,
            0x7fff_ffff_ffff_ffff,
        ];
        for e in 0..=0x7ffu64 {
            bits.push(e << 52);
            bits.push(e << 52 | 0x0008_0000_0000_0001);
        }
        let mut state = 0x636c_6173_7369_6679u64;
        for _ in 0..20000 {
            bits.push(rand_u64(&mut state));
        }
        for b in bits {
            for b in [b & !(1u64 << 63), b | (1u64 << 63)] {
                let x = f64::from_bits(b);
                let (exp, mant) = ((b >> 52) & 0x7ff, b & 0x000f_ffff_ffff_ffff);
                let class = match (exp, mant) {
                    (0x7ff, 0) => fastmaths::FP_INFINITE,
                    (0x7ff, _) => fastmaths::FP_NAN,
                    (0, 0) => fastmaths::FP_ZERO,
                    (0, _) => fastmaths::FP_SUBNORMAL,
                    _ => fastmaths::FP_NORMAL,
                };
                assert_eq!(fastmaths::fpclassify(x), class, "fpclassify({b:#018x})");
                assert_eq!(fastmaths::isfinite(x), exp != 0x7ff, "isfinite({b:#018x})");
                assert_eq!(
                    fastmaths::isinf(x),
                    exp == 0x7ff && mant == 0,
                    "isinf({b:#018x})"
                );
                assert_eq!(
                    fastmaths::isnan(x),
                    exp == 0x7ff && mant != 0,
                    "isnan({b:#018x})"
                );
                assert_eq!(fastmaths::signbit(x), b >> 63 == 1, "signbit({b:#018x})");
            }
        }
    }

    /// sincos(x) returns exactly (sin(x), cos(x)): every exponent, tiny |x|
    /// (densely in [2^-28, 2^-25], where cos(x) is just below 1), around
    /// multiples of pi/2, huge |x|, and the special values.
    #[test]
    fn sincos_matches_sin_and_cos_bitwise() {
        let mut xs = vec![
            0.0,
            -0.0,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
            f64::MAX,
            f64::from_bits(1),
            f64::from_bits(0x3e4f_ffff_ffff_ffff),
            f64::from_bits(0x3e48_0000_0000_0000),
        ];
        let mut state = 0x7369_6e63_6f73_0001u64;
        for _ in 0..20000 {
            let r = rand_u64(&mut state);
            xs.push(f64::from_bits(
                r & !(0x7ffu64 << 52) | ((r >> 7) % 0x7ff) << 52,
            ));
        }
        for _ in 0..20000 {
            // Log-uniform in [2^-28, 2^-25].
            let u = rand_f64_unit(&mut state);
            xs.push(pow2(-28) * 8f64.powf(u));
        }
        for k in 1..2000 {
            let base = f64::from(k) * FRAC_PI_2;
            xs.extend([base, base.next_up(), base.next_down()]);
        }
        let mut bad = Vec::new();
        for &x in &xs {
            for x in [x, -x] {
                let (s, c) = fastmaths::sincos(x);
                let (ws, wc) = (fastmaths::sin(x), fastmaths::cos(x));
                let same =
                    |a: f64, b: f64| a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan());
                if !same(s, ws) || !same(c, wc) {
                    bad.push(format!(
                        "sincos({:#018x}) = ({:#018x}, {:#018x}), sin/cos ({:#018x}, {:#018x})",
                        x.to_bits(),
                        s.to_bits(),
                        c.to_bits(),
                        ws.to_bits(),
                        wc.to_bits()
                    ));
                }
            }
        }
        bad.truncate(20);
        assert!(bad.is_empty(), "sincos != (sin, cos):\n{}", bad.join("\n"));
    }

    // ---- regressions: special values and exactness ----

    /// pow(-1, y) is 1 for every even integer y, and all |y| >= 2^53 are
    /// even.
    #[test]
    fn pow_minus_one_huge_even_exponent() {
        for y in [1e19, -1e19, 1e300, -1e300, pow2(53), f64::MAX, -f64::MAX] {
            assert_eq!(
                fastmaths::pow(-1.0, y).to_bits(),
                1f64.to_bits(),
                "pow(-1, {y:e})"
            );
        }
    }

    /// lrint and llrint out of range give glibc's value (x86's "integer
    /// indefinite" i64::MIN; Arm saturates): 2^63 is out of range, -2^63 in.
    #[test]
    fn lrint_at_the_i64_range_edges() {
        let two63 = pow2(63);
        #[cfg(not(any(target_arch = "aarch64", target_arch = "arm")))]
        let above = i64::MIN;
        #[cfg(any(target_arch = "aarch64", target_arch = "arm"))]
        let above = i64::MAX;
        assert_eq!(clamp_f64_to_i64(two63), above);
        type ToInt = (&'static str, fn(f64) -> i64);
        let fns: [ToInt; 4] = [
            ("lrint", fastmaths::lrint),
            ("llrint", fastmaths::llrint),
            ("lround", fastmaths::lround),
            ("llround", fastmaths::llround),
        ];
        for (name, f) in fns {
            assert_eq!(f(two63), above, "{name}(2^63)");
            assert_eq!(f(-two63), i64::MIN, "{name}(-2^63)");
            assert_eq!(f(two63.next_down()), i64::MAX - 1023, "{name}(2^63 - 1024)");
            assert_eq!(
                f(-two63.next_down()),
                -(i64::MAX - 1023),
                "{name}(-2^63 + 1024)"
            );
        }
    }

    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn integer_rounding_raises_expected_flags() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;

        const INVALID: u32 = 1;
        #[cfg(target_arch = "x86_64")]
        const INEXACT: u32 = 32;
        #[cfg(target_arch = "aarch64")]
        const INEXACT: u32 = 16;
        type ToInt = fn(f64) -> i64;
        let fns: [(&str, ToInt, bool); 4] = [
            ("lrint", fastmaths::lrint, false),
            ("llrint", fastmaths::llrint, false),
            ("lround", fastmaths::lround, true),
            ("llround", fastmaths::llround, true),
        ];
        let two63 = pow2(63);
        for (i, mode) in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO]
            .into_iter()
            .enumerate()
        {
            for (name, f, ties_away) in fns {
                let run = |x| with_rounding_mode(mode, || with_ieee_flags(|| f(black_box(x))));
                for (x, rounded, away) in [
                    (f64::from_bits(1), [0, 0, 1, 0], 0),
                    (-f64::from_bits(1), [0, -1, 0, 0], 0),
                    (0.5f64.next_down(), [0, 0, 1, 0], 0),
                    (-0.5, [0, -1, 0, 0], -1),
                    (2.5, [2, 2, 3, 2], 3),
                    (-2.5, [-2, -3, -2, -2], -3),
                ] {
                    let expected = if ties_away { away } else { rounded[i] };
                    let flags = if ties_away && cfg!(target_arch = "x86_64") {
                        0
                    } else {
                        INEXACT
                    };
                    assert_eq!(run(x), (expected, flags), "{name}({x:e}) in mode {mode:#x}");
                }
                for x in [0.0, -0.0, -two63, two63.next_down()] {
                    assert_eq!(run(x), (x as i64, 0), "{name}({x:e}) in mode {mode:#x}");
                }
                for x in [
                    two63,
                    (-two63).next_down(),
                    f64::INFINITY,
                    f64::NEG_INFINITY,
                    f64::NAN,
                    f64::from_bits(0x7ff0_0000_0000_0042),
                ] {
                    let expected = clamp_f64_to_i64(x);
                    assert_eq!(
                        run(x),
                        (expected, INVALID),
                        "{name}({x:e}) in mode {mode:#x}"
                    );
                }
            }
        }
    }

    /// cbrt of an exact cube n^3 2^3k is exactly n 2^k in every rounding
    /// mode, with no IEEE exceptions (checked on x86_64).
    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn cbrt_of_exact_cubes_is_exact_in_every_mode() {
        use core::hint::black_box;
        for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
            let bad = with_rounding_mode(mode, || {
                let mut bad = Vec::new();
                for k in [-358, -340, -100, -1, 0, 1, 7, 100, 300] {
                    for n in 1u32..4096 {
                        let root = f64::from(n) * pow2(k);
                        // n^3 < 2^36: exact, and so is the scaling.
                        let cube = u64::from(n).pow(3) as f64 * pow2(3 * k);
                        for (x, want) in [(cube, root), (-cube, -root)] {
                            #[cfg(target_arch = "x86_64")]
                            let (got, flags) = crate::math::test_fenv::with_ieee_flags(|| {
                                fastmaths::cbrt(black_box(x))
                            });
                            #[cfg(not(target_arch = "x86_64"))]
                            let (got, flags) = (fastmaths::cbrt(black_box(x)), 0);
                            if got.to_bits() != want.to_bits() || flags != 0 {
                                bad.push((x, got, flags));
                            }
                        }
                    }
                }
                bad
            });
            let mut bad: Vec<String> = bad
                .iter()
                .map(|(x, got, flags)| format!("cbrt({x:e}) = {got:e} (flags {flags:#x})"))
                .collect();
            bad.truncate(20);
            assert!(bad.is_empty(), "mode {mode:#x}:\n{}", bad.join("\n"));
        }
        // The smallest subnormal: 2^-1074 = (2^-358)^3.
        let got = with_rounding_mode(FE_DOWNWARD, || {
            fastmaths::cbrt(black_box(f64::from_bits(1)))
        });
        assert_eq!(got, pow2(-358));
    }

    /// log2(2^k) is exactly k, raising no flags (x86_64), in every rounding
    /// mode for every k in [-1074, 1023] (log2(1) = +0); log10(1) and ln(1)
    /// are +0 too.
    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn logs_of_exact_powers_in_every_mode() {
        use core::hint::black_box;
        for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
            let bad = with_rounding_mode(mode, || {
                let mut bad = Vec::new();
                for k in -1074..=1023 {
                    let x = pow2(k);
                    #[cfg(target_arch = "x86_64")]
                    let (got, flags) =
                        crate::math::test_fenv::with_ieee_flags(|| fastmaths::log2(black_box(x)));
                    #[cfg(not(target_arch = "x86_64"))]
                    let (got, flags) = (fastmaths::log2(black_box(x)), 0);
                    if got.to_bits() != f64::from(k).to_bits() || flags != 0 {
                        bad.push((k, got, flags));
                    }
                }
                bad
            });
            let mut bad: Vec<String> = bad
                .iter()
                .map(|(k, got, fl)| format!("log2(2^{k}) = {got:e} (flags {fl:#x})"))
                .collect();
            bad.truncate(20);
            assert!(bad.is_empty(), "mode {mode:#x}:\n{}", bad.join("\n"));
            let (l10, ln) = with_rounding_mode(mode, || {
                (
                    fastmaths::log10(black_box(1.0)),
                    fastmaths::ln(black_box(1.0)),
                )
            });
            assert_eq!(l10.to_bits(), 0, "log10(1) in mode {mode:#x}");
            assert_eq!(ln.to_bits(), 0, "ln(1) in mode {mode:#x}");
        }
    }

    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn exact_decimal_powers_in_every_mode() {
        use core::hint::black_box;
        for n in 0..=22 {
            let power = 10u128.pow(n) as f64;
            let n = f64::from(n);
            for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
                with_rounding_mode(mode, || {
                    for (name, f, arg, expected) in [
                        ("exp10", fastmaths::exp10 as fn(f64) -> f64, n, power),
                        ("log10", fastmaths::log10, power, n),
                    ] {
                        #[cfg(target_arch = "x86_64")]
                        let (got, flags) =
                            crate::math::test_fenv::with_ieee_flags(|| f(black_box(arg)));
                        #[cfg(not(target_arch = "x86_64"))]
                        let (got, flags) = (f(black_box(arg)), 0);
                        assert_eq!(
                            got.to_bits(),
                            expected.to_bits(),
                            "{name}({arg:e}) in {mode:#x}"
                        );
                        assert_eq!(flags, 0, "{name}({arg:e}) in {mode:#x}");
                    }
                });
            }
        }
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn directed_rounding_at_exponential_range_boundaries() {
        use core::hint::black_box;
        use rug::float::Round;

        type Case = (
            &'static str,
            fn(f64) -> f64,
            fn(Float) -> Float,
            &'static [f64],
        );
        let cases: [Case; 3] = [
            (
                "exp",
                fastmaths::exp,
                Float::exp,
                &[
                    -745.133_219_101_941_1,
                    -708.396_418_532_264_1,
                    -600.0,
                    -core::f64::consts::LN_2,
                    core::f64::consts::LN_2,
                    600.0,
                    709.782_712_893_384,
                ],
            ),
            (
                "exp2",
                fastmaths::exp2,
                Float::exp2,
                &[-1075.0, -1074.0, -1022.0, -1.0, 1.0, 1024.0],
            ),
            (
                "exp10",
                fastmaths::exp10,
                Float::exp10,
                &[
                    -350.0,
                    -323.306_215_343_115_8,
                    -307.652_655_568_588_8,
                    1.0,
                    22.0,
                    308.254_715_559_916_75,
                ],
            ),
        ];
        for (name, function, reference, centers) in cases {
            for &center in centers {
                for offset in -32..=32 {
                    let x = f64::from_bits(center.to_bits().wrapping_add_signed(offset));
                    let expected = reference(Float::with_val(MPFR_PREC, x));
                    for (mode, round) in [
                        (FE_DOWNWARD, Round::Down),
                        (FE_UPWARD, Round::Up),
                        (FE_TOWARDZERO, Round::Zero),
                    ] {
                        let actual = with_rounding_mode(mode, || function(black_box(x)));
                        assert_eq!(
                            actual.to_bits(),
                            expected.to_f64_round(round).to_bits(),
                            "{name}({x:e}) in {mode:#x}"
                        );
                    }
                }
            }
        }
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn directed_rounding_preserves_hyperbolic_signs_and_tiny_results() {
        use core::hint::black_box;
        use rug::float::Round;

        let tiny = pow2(-60);
        for (mode, round) in [
            (FE_DOWNWARD, Round::Down),
            (FE_UPWARD, Round::Up),
            (FE_TOWARDZERO, Round::Zero),
        ] {
            for x in [-710.0, -25.0, -2.0, -tiny, tiny] {
                let want = Float::with_val(MPFR_PREC, x).sinh().to_f64_round(round);
                let got = with_rounding_mode(mode, || fastmaths::sinh(black_box(x)));
                assert_eq!(got.to_bits(), want.to_bits(), "sinh({x:e}) in {mode:#x}");
            }
            let want = Float::with_val(MPFR_PREC, tiny).cosh().to_f64_round(round);
            let got = with_rounding_mode(mode, || fastmaths::cosh(black_box(tiny)));
            assert_eq!(got.to_bits(), want.to_bits(), "cosh({tiny:e}) in {mode:#x}");
        }
    }

    /// Results beyond the range round in the current mode: an overflow to
    /// ±DBL_MAX where the mode rounds toward zero, else ±inf; a nonzero
    /// result below the subnormals to ±2^-1074 where it rounds away from
    /// zero, else ±0 (and -2^-1075 exactly, a tie, to -0 in nearest).
    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn overflow_and_underflow_round_in_the_current_mode() {
        use core::hint::black_box;
        let tiny = f64::from_bits(1);
        let want = |mode: i32, negative: bool, overflow: bool| -> f64 {
            // Toward zero for this sign?
            let to_zero = mode == FE_TOWARDZERO
                || (mode == FE_DOWNWARD && !negative)
                || (mode == FE_UPWARD && negative);
            let v = match (overflow, to_zero, mode == FE_TONEAREST) {
                (true, true, _) => f64::MAX,
                (true, false, _) => f64::INFINITY,
                (false, false, false) => tiny,
                (false, _, _) => 0.0,
            };
            if negative { -v } else { v }
        };
        type Case = (&'static str, fn(f64, f64) -> f64, f64, f64, bool, bool);
        let cases: [Case; 25] = [
            ("exp", |x, _| fastmaths::exp(x), 709.79, 0.0, false, true),
            ("exp", |x, _| fastmaths::exp(x), 1000.0, 0.0, false, true),
            ("exp2", |x, _| fastmaths::exp2(x), 1100.0, 0.0, false, true),
            ("exp10", |x, _| fastmaths::exp10(x), 400.0, 0.0, false, true),
            (
                "expm1",
                |x, _| fastmaths::expm1(x),
                1000.0,
                0.0,
                false,
                true,
            ),
            ("pow", fastmaths::pow, 10.0, 400.0, false, true),
            ("pow", fastmaths::pow, -2.0, 1025.0, true, true),
            ("sinh", |x, _| fastmaths::sinh(x), 711.0, 0.0, false, true),
            ("sinh", |x, _| fastmaths::sinh(x), -711.0, 0.0, true, true),
            ("cosh", |x, _| fastmaths::cosh(x), 1e10, 0.0, false, true),
            ("cosh", |x, _| fastmaths::cosh(x), -711.0, 0.0, false, true),
            (
                "tgamma",
                |x, _| fastmaths::tgamma(x),
                172.0,
                0.0,
                false,
                true,
            ),
            (
                "lgamma",
                |x, _| fastmaths::lgamma(x),
                1e306,
                0.0,
                false,
                true,
            ),
            (
                "scalbln",
                |x, _| fastmaths::scalbln(x, 2_147_483_648),
                1.0,
                0.0,
                false,
                true,
            ),
            (
                "scalbln",
                |x, _| fastmaths::scalbln(x, 2_147_483_648),
                -1.0,
                0.0,
                true,
                true,
            ),
            ("exp", |x, _| fastmaths::exp(x), -1000.0, 0.0, false, false),
            (
                "exp2",
                |x, _| fastmaths::exp2(x),
                -1100.0,
                0.0,
                false,
                false,
            ),
            (
                "exp10",
                |x, _| fastmaths::exp10(x),
                -400.0,
                0.0,
                false,
                false,
            ),
            ("pow", fastmaths::pow, 10.0, -400.0, false, false),
            ("pow", fastmaths::pow, -2.0, -1075.0, true, false),
            (
                "tgamma",
                |x, _| fastmaths::tgamma(x),
                -185.5,
                0.0,
                false,
                false,
            ),
            (
                "tgamma",
                |x, _| fastmaths::tgamma(x),
                -184.5,
                0.0,
                true,
                false,
            ),
            (
                "scalbln",
                |x, _| fastmaths::scalbln(x, -2_147_483_649),
                1.0,
                0.0,
                false,
                false,
            ),
            (
                "scalbln",
                |x, _| fastmaths::scalbln(x, -2_147_483_649),
                -1.0,
                0.0,
                true,
                false,
            ),
            (
                "ldexp",
                |x, _| fastmaths::ldexp(x, -1076),
                1.0,
                0.0,
                false,
                false,
            ),
        ];
        let mut bad = Vec::new();
        for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
            for (name, f, x, y, negative, overflow) in cases {
                let got = with_rounding_mode(mode, || f(black_box(x), black_box(y)));
                let w = want(mode, negative, overflow);
                if got.to_bits() != w.to_bits() {
                    bad.push(format!(
                        "{name}({x:e}, {y:e}) in mode {mode:#x}: {got:e}, want {w:e}"
                    ));
                }
            }
            // expm1 of a large negative x: -1 + tiny.
            let got = with_rounding_mode(mode, || fastmaths::expm1(black_box(-1000.0)));
            let w = if mode == FE_UPWARD || mode == FE_TOWARDZERO {
                f64::from_bits(0xbfef_ffff_ffff_ffff)
            } else {
                -1.0
            };
            if got.to_bits() != w.to_bits() {
                bad.push(format!(
                    "expm1(-1000) in mode {mode:#x}: {got:e}, want {w:e}"
                ));
            }
        }
        assert!(bad.is_empty(), "out-of-range results:\n{}", bad.join("\n"));
    }

    /// sinh on (0.8, 1) in the directed modes, where the result was 1.4 ULP
    /// off. Check the true error against MPFR.
    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn sinh_directed_rounding_below_one() {
        use core::hint::black_box;
        let mut xs = vec![
            (f64::from_bits(0xbfe9_b134_d16d_f990), Some(FE_TOWARDZERO)),
            (f64::from_bits(0x3feb_871e_b5fd_8c9e), Some(FE_DOWNWARD)),
            (f64::from_bits(0x3fec_1472_5d4f_3c01), Some(FE_UPWARD)),
        ];
        let mut state = 0x7369_6e68_0000_0001u64;
        for _ in 0..1500 {
            let x = rand_range(&mut state, 0.8, 1.0);
            xs.push((if rand_u64(&mut state) & 1 == 0 { x } else { -x }, None));
        }
        let mut bad = Vec::new();
        for (x, only) in xs {
            let want = mpfr_sinh(x);
            for mode in [FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
                if only.is_some_and(|m| m != mode) {
                    continue;
                }
                let got = with_rounding_mode(mode, || fastmaths::sinh(black_box(x)));
                let err = want.error(got);
                if !want.within(got, 1.0) {
                    bad.push(format!("sinh({x:e}) in mode {mode:#x}: error {err:.4} ULP"));
                }
            }
        }
        bad.truncate(20);
        assert!(bad.is_empty(), "sinh directed:\n{}", bad.join("\n"));
    }

    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn cosh_rounds_close_to_a_directed_boundary() {
        // MPFR. The double-double approximation alone picked the second
        // successor for FE_UPWARD.
        let x = f64::from_bits(0x3fd6_b358_90f4_1749);
        let lo = 0x3ff1_045e_e0ac_481f;
        let hi = 0x3ff1_045e_e0ac_4820;
        for (mode, want) in [
            (FE_TONEAREST, hi),
            (FE_DOWNWARD, lo),
            (FE_UPWARD, hi),
            (FE_TOWARDZERO, lo),
        ] {
            let got = with_rounding_mode(mode, || fastmaths::cosh(core::hint::black_box(x)));
            assert_eq!(got.to_bits(), want, "cosh({x:e}) mode {mode:#x}");
        }
    }

    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn atanh_rounds_with_its_sign() {
        // The directed MPFR neighbors for a negative input in the log path.
        let x = f64::from_bits(0xbfd8_4496_4f3f_fdd8);
        let down = 0xbfd9_8aff_f897_10d1;
        let up = 0xbfd9_8aff_f897_10d0;
        for (mode, want) in [
            (FE_TONEAREST, up),
            (FE_DOWNWARD, down),
            (FE_UPWARD, up),
            (FE_TOWARDZERO, up),
        ] {
            let got = with_rounding_mode(mode, || fastmaths::atanh(core::hint::black_box(x)));
            assert_eq!(got.to_bits(), want, "atanh({x:e}) mode {mode:#x}");
        }
    }

    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn tgamma_half_rounds_sqrt_pi_in_the_current_mode() {
        let modes = [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO];
        let lower = 0x3ffc_5bf8_91b4_ef6a;
        let upper = 0x3ffc_5bf8_91b4_ef6b;
        for (mode, want) in modes.into_iter().zip([upper, lower, upper, lower]) {
            let run = || fastmaths::tgamma(core::hint::black_box(0.5));
            #[cfg(target_arch = "x86_64")]
            let (got, flags) =
                with_rounding_mode(mode, || crate::math::test_fenv::with_ieee_flags(run));
            #[cfg(target_arch = "aarch64")]
            let got = with_rounding_mode(mode, run);
            assert_eq!(got.to_bits(), want, "rounding mode {mode:#x}");
            #[cfg(target_arch = "x86_64")]
            assert_eq!(flags, 32, "rounding mode {mode:#x}");
        }
    }

    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn tgamma_reflection_rounds_at_underflow() {
        use core::hint::black_box;

        let modes = [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO];
        let sign = (-0.0f64).to_bits();
        for (x, expected) in [
            (-178.125, [sign, sign | 1, sign, sign]),
            (-182.25, [sign, sign | 1, sign, sign]),
            (-183.75, [0, 0, 1, 0]),
        ] {
            for (mode, want) in modes.into_iter().zip(expected) {
                let run = || fastmaths::tgamma(black_box(x));
                #[cfg(target_arch = "x86_64")]
                let (got, flags) =
                    with_rounding_mode(mode, || crate::math::test_fenv::with_ieee_flags(run));
                #[cfg(target_arch = "aarch64")]
                let got = with_rounding_mode(mode, run);
                assert_eq!(got.to_bits(), want, "tgamma({x:e}) mode {mode:#x}");
                #[cfg(target_arch = "x86_64")]
                assert_eq!(flags, 16 | 32, "tgamma({x:e}) mode {mode:#x}");
            }
        }
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn tgamma_rounds_close_to_directed_boundaries() {
        use core::hint::black_box;
        use rug::float::Round;

        for bits in [
            0x4039_d8b0_2157_2d70,
            0x4051_cfff_ffff_ff8b,
            0xc065_3757_61f8_a509,
            0xc064_aace_640a_2297,
            0xc066_2bb0_e9d6_0b4c,
            0xb920_0000_0000_0000,
            0x3910_0000_0000_0000,
            0x3900_0000_0000_0000,
            0xb900_0000_0000_0000,
        ] {
            let x = f64::from_bits(bits);
            let want = Float::with_val(MPFR_PREC, x).gamma();
            for (mode, round) in [
                (FE_DOWNWARD, Round::Down),
                (FE_UPWARD, Round::Up),
                (FE_TOWARDZERO, Round::Zero),
            ] {
                let got = with_rounding_mode(mode, || fastmaths::tgamma(black_box(x)));
                assert_eq!(
                    got.to_bits(),
                    want.to_f64_round(round).to_bits(),
                    "tgamma({x:e}), mode {mode:#x}",
                );
            }
        }
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn pow_rounds_close_to_directed_boundaries() {
        use core::hint::black_box;
        use rug::float::Round;

        for (xb, yb) in [
            (0xbfff_d422_ec4c_59e9, 0xc083_d800_0000_0000),
            (0x3fe0_ff96_8b3d_f12a, 0x4091_6c00_dba5_05e6),
            (0x3fde_b8cf_78f8_5bf4, 0x4050_f566_920d_2e76),
        ] {
            let x = f64::from_bits(xb);
            let y = f64::from_bits(yb);
            let want = Float::with_val(MPFR_PREC, x).pow(y);
            for (mode, round) in [
                (FE_DOWNWARD, Round::Down),
                (FE_UPWARD, Round::Up),
                (FE_TOWARDZERO, Round::Zero),
            ] {
                let got = with_rounding_mode(mode, || fastmaths::pow(black_box(x), black_box(y)));
                assert_eq!(
                    got.to_bits(),
                    want.to_f64_round(round).to_bits(),
                    "pow({xb:#018x}, {yb:#018x}), mode {mode:#x}",
                );
            }
        }
    }

    #[cfg(all(target_os = "linux", target_arch = "x86_64"))]
    #[test]
    fn pow_raises_range_flags_in_every_mode() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;

        let modes = [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO];
        let tiny = f64::from_bits(1);
        let max = f64::MAX;
        let inf = f64::INFINITY;
        let overflow = 8 | 32;
        let underflow = 16 | 32;
        for (x, y, expected, flags) in [
            (2.0, 1024.0, [inf, max, inf, max], overflow),
            (-2.0, 1025.0, [-inf, -inf, -max, -max], overflow),
            (2.0, -1075.0, [0.0, 0.0, tiny, 0.0], underflow),
            (-2.0, -1075.0, [-0.0, -tiny, -0.0, -0.0], underflow),
            (2.0, -1074.0, [tiny; 4], 0),
        ] {
            for (mode, want) in modes.into_iter().zip(expected) {
                let (got, observed) = with_rounding_mode(mode, || {
                    with_ieee_flags(|| fastmaths::pow(black_box(x), black_box(y)))
                });
                assert_eq!(
                    got.to_bits(),
                    want.to_bits(),
                    "pow({x}, {y}) mode {mode:#x}"
                );
                assert_eq!(observed, flags, "pow({x}, {y}) mode {mode:#x}");
            }
        }
    }

    /// tgamma just below its overflow threshold: within 0.51 ULP of MPFR
    /// (round-to-nearest) and no INVALID (x86_64).
    #[cfg(feature = "mpfr")]
    #[test]
    fn tgamma_near_overflow() {
        let (lo, hi) = (0x4065_73fa_e460_08f0u64, 0x4065_73fa_e561_f647u64);
        let mut xs = vec![lo, hi, 0x4065_73fa_e55e_594f];
        let mut state = 0x7467_616d_6d61_0001u64;
        for _ in 0..2000 {
            xs.push(lo + rand_u64(&mut state) % (hi - lo + 1));
        }
        for xb in xs {
            let x = f64::from_bits(xb);
            let want = mpfr_tgamma(x);
            #[cfg(target_arch = "x86_64")]
            let (got, flags) = crate::math::test_fenv::with_ieee_flags(|| {
                fastmaths::tgamma(core::hint::black_box(x))
            });
            #[cfg(not(target_arch = "x86_64"))]
            let (got, flags) = (fastmaths::tgamma(x), 0);
            let err = want.error(got);
            assert!(err <= 0.51, "tgamma({xb:#x}) = {got:e}: error {err:.4} ULP");
            assert_eq!(flags & 1, 0, "tgamma({xb:#x}) raised INVALID");
        }
    }

    /// hypot(±inf, NaN): +inf for a quiet NaN (C's rule), NaN for a
    /// signaling NaN (raising INVALID on x86_64), in either position.
    #[test]
    fn hypot_infinity_and_nan() {
        use core::hint::black_box;
        let qnan = f64::from_bits(0x7ff8_0000_0000_0001);
        let snan = f64::from_bits(0x7ff0_0000_0000_0001);
        for inf in [f64::INFINITY, f64::NEG_INFINITY] {
            for (x, y) in [(inf, qnan), (qnan, inf)] {
                assert_eq!(
                    fastmaths::hypot(black_box(x), y),
                    f64::INFINITY,
                    "hypot({x}, qNaN)"
                );
            }
            for (x, y) in [(inf, snan), (snan, inf)] {
                #[cfg(target_arch = "x86_64")]
                let (got, flags) =
                    crate::math::test_fenv::with_ieee_flags(|| fastmaths::hypot(black_box(x), y));
                #[cfg(not(target_arch = "x86_64"))]
                let (got, flags) = (fastmaths::hypot(black_box(x), y), 1);
                assert!(got.is_nan(), "hypot({x:e}, {y:e}) = {got}");
                assert_eq!(flags & 1, 1, "hypot({x:e}, {y:e}) did not raise INVALID");
            }
        }
    }

    /// fma(0, inf, qNaN) and fma(inf, 0, qNaN) give the quiet NaN without
    /// INVALID, as hardware FMA does (the soft-fma path included).
    #[cfg(target_arch = "x86_64")]
    #[test]
    fn fma_zero_times_inf_plus_quiet_nan_raises_no_invalid() {
        use core::hint::black_box;
        let qnan = f64::from_bits(0x7ff8_0000_0000_0001);
        for (x, y) in [
            (0.0, f64::INFINITY),
            (f64::INFINITY, 0.0),
            (-0.0, f64::NEG_INFINITY),
        ] {
            let (got, flags) = crate::math::test_fenv::with_ieee_flags(|| {
                fastmaths::fma(black_box(x), black_box(y), black_box(qnan))
            });
            assert!(got.is_nan(), "fma({x}, {y}, qNaN) = {got}");
            assert_eq!(flags & 1, 0, "fma({x}, {y}, qNaN) raised INVALID");
        }
    }

    /// remquo (remainder and quotient bits) is glibc's, at random and
    /// special arguments. Opt-in: needs the glibc libm (FASTMATHS_GLIBC_DIST).
    #[cfg(not(target_family = "wasm"))]
    #[test]
    fn remquo_matches_glibc() {
        let Some(lib) = glibc_for_test("FASTMATHS_GLIBC_DIST") else {
            return;
        };
        let remquo: unsafe extern "C" fn(f64, f64, *mut i32) -> f64 =
            unsafe { *lib.get(b"remquo").unwrap() };
        let mut cases = remquo_inputs();
        let mut state = 0x7265_6d71_756f_0001u64;
        for _ in 0..20000 {
            let x = rand_range(&mut state, -1e6, 1e6);
            let y = rand_range(&mut state, -1e3, 1e3);
            cases.push((x, y));
            let r = rand_u64(&mut state);
            let s = rand_u64(&mut state);
            let any = |r: u64| f64::from_bits(r & !(0x7ffu64 << 52) | ((r >> 7) % 0x7ff) << 52);
            cases.push((any(r), any(s)));
            cases.push((f64::from(r as u16) * 0.25, f64::from((s % 64) as u8 + 1)));
        }
        for (x, y) in cases {
            let (r, q) = fastmaths::remquo(x, y);
            let mut gq = 0;
            let g = unsafe { remquo(x, y, &mut gq) };
            assert_bits_eq(r, g, &format!("remquo({x:e}, {y:e})"));
            if !g.is_nan() {
                assert_eq!(q, gq, "remquo({x:e}, {y:e}) quotient");
            }
        }
    }

    #[test]
    fn ilogb_constants_are_public_and_match_results() {
        assert_eq!(fastmaths::ilogb(0.0), fastmaths::FP_ILOGB0);
        assert_eq!(fastmaths::ilogb(-0.0), fastmaths::FP_ILOGB0);
        assert_eq!(fastmaths::ilogb(f64::NAN), fastmaths::FP_ILOGBNAN);
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn tanh_directed_rounding_audit_regressions() {
        use core::hint::black_box;
        use rug::float::Round;

        // Audit F2 reproducer: ~2^-14 in FE_UPWARD previously erred by 1.500 ULP.
        let repro = f64::from_bits(0x3f10_001c_ca98_fec4);
        for x in [repro, -repro] {
            let want = Float::with_val(MPFR_PREC, x).tanh();
            for (mode, round) in [
                (FE_TONEAREST, Round::Nearest),
                (FE_DOWNWARD, Round::Down),
                (FE_UPWARD, Round::Up),
                (FE_TOWARDZERO, Round::Zero),
            ] {
                let got = with_rounding_mode(mode, || fastmaths::tanh(black_box(x)));
                assert_eq!(
                    got.to_bits(),
                    want.to_f64_round(round).to_bits(),
                    "tanh({:#018x}) mode {mode:#x}",
                    x.to_bits()
                );
            }
        }

        // Sweep both tiny/medium series region [2^-55, 2^-13) and exp-reduction
        // region [0.25, 19.06) in all 4 rounding modes against MPFR.
        let mut xs = vec![
            pow2(-55),
            pow2(-27).next_down(),
            pow2(-27),
            pow2(-27).next_up(),
            pow2(-13).next_down(),
            pow2(-13),
            pow2(-13).next_up(),
            0.25f64.next_down(),
            0.25,
            0.25f64.next_up(),
            0.5,
            1.0,
            19.06,
        ];
        let mut state = 0x7461_6e68_f200_0001u64;
        for _ in 0..800 {
            let u = rand_f64_unit(&mut state);
            xs.push(pow2(-55) * pow2(42).powf(u));
            let v = rand_f64_unit(&mut state);
            xs.push(0.25 + v * 18.85);
        }
        for mag in xs {
            for x in [mag, -mag] {
                let want = mpfr_tanh(x);
                for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
                    let got = with_rounding_mode(mode, || fastmaths::tanh(black_box(x)));
                    assert!(
                        want.within(got, 1.0),
                        "tanh({:#018x}) mode {mode:#x}: err {:.4} ULP",
                        x.to_bits(),
                        want.error(got)
                    );
                }
            }
        }
    }

    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn exp2_and_exp10_subnormal_underflow_flags() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;

        #[cfg(target_arch = "x86_64")]
        let (underflow, inexact) = (1 << 4, 1 << 5);
        #[cfg(target_arch = "aarch64")]
        let (underflow, inexact) = (1 << 3, 1 << 4);

        for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
            for x in [-1023.0, -1074.0] {
                let (got, flags) =
                    with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::exp2(black_box(x))));
                assert_eq!(got, pow2(x as i32), "exp2({x}) mode {mode:#x}");
                assert_eq!(flags, 0, "exp2({x}) mode {mode:#x} exact flags");
            }
            for x in [-1023.5, -1_074.999_999_999_999_8, -1100.0] {
                let (_, flags) =
                    with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::exp2(black_box(x))));
                assert_eq!(
                    flags,
                    underflow | inexact,
                    "exp2({x:e}) mode {mode:#x} flags"
                );
            }
            for x in [
                -310.0,
                f64::from_bits(0xc074_39b7_46e3_6b52), // just above RN threshold 2^-1075
                f64::from_bits(0xc074_39b7_46e3_6b53), // largest f64 with 10^x < 2^-1075
                -330.0,
                -349.0,
            ] {
                let (_, flags) =
                    with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::exp10(black_box(x))));
                assert_eq!(
                    flags,
                    underflow | inexact,
                    "exp10({x:e}) mode {mode:#x} flags"
                );
            }
        }
    }

    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn constant_folded_directed_rounding_asin_and_erf() {
        use crate::math::test_fenv::with_ieee_flags;

        #[cfg(target_arch = "x86_64")]
        let inexact = 1 << 5;
        #[cfg(target_arch = "aarch64")]
        let inexact = 1 << 4;

        // Deliberately pass literal constants WITHOUT black_box to catch
        // compile-time constant folding of rounding-sensitive expressions.
        let pio2_lo = FRAC_PI_2;
        let pio2_hi = FRAC_PI_2.next_up();
        let one_lo = 1.0f64.next_down();
        for (mode, asin_pos, asin_neg, erf_pos, erf_neg) in [
            (FE_TONEAREST, pio2_lo, -pio2_lo, 1.0, -1.0),
            (FE_DOWNWARD, pio2_lo, -pio2_hi, one_lo, -1.0),
            (FE_UPWARD, pio2_hi, -pio2_lo, 1.0, -one_lo),
            (FE_TOWARDZERO, pio2_lo, -pio2_lo, one_lo, -one_lo),
        ] {
            let (ap, f1) = with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::asin(1.0)));
            let (an, f2) = with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::asin(-1.0)));
            let (ep, f3) = with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::erf(10.0)));
            let (en, f4) = with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::erf(-10.0)));
            assert_eq!(ap.to_bits(), asin_pos.to_bits(), "asin(1.0) mode {mode:#x}");
            assert_eq!(
                an.to_bits(),
                asin_neg.to_bits(),
                "asin(-1.0) mode {mode:#x}"
            );
            assert_eq!(ep.to_bits(), erf_pos.to_bits(), "erf(10.0) mode {mode:#x}");
            assert_eq!(en.to_bits(), erf_neg.to_bits(), "erf(-10.0) mode {mode:#x}");
            assert_eq!(f1, inexact, "asin(1.0) flags mode {mode:#x}");
            assert_eq!(f2, inexact, "asin(-1.0) flags mode {mode:#x}");
            assert_eq!(f3, inexact, "erf(10.0) flags mode {mode:#x}");
            assert_eq!(f4, inexact, "erf(-10.0) flags mode {mode:#x}");
        }
    }

    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn trig_subnormal_raises_underflow_and_inexact() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;

        #[cfg(target_arch = "x86_64")]
        let (underflow, inexact) = (1 << 4, 1 << 5);
        #[cfg(target_arch = "aarch64")]
        let (underflow, inexact) = (1 << 3, 1 << 4);

        let subs = [
            f64::from_bits(1),
            -f64::from_bits(1),
            f64::from_bits(0x000f_ffff_ffff_ffff),
            -f64::from_bits(0x000f_ffff_ffff_ffff),
        ];
        for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
            for z in [0.0, -0.0] {
                let (s, fs) =
                    with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::sin(black_box(z))));
                let (t, ft) =
                    with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::tan(black_box(z))));
                let ((sc_s, sc_c), fsc) = with_rounding_mode(mode, || {
                    with_ieee_flags(|| fastmaths::sincos(black_box(z)))
                });
                assert_eq!(s.to_bits(), z.to_bits());
                assert_eq!(t.to_bits(), z.to_bits());
                assert_eq!(sc_s.to_bits(), z.to_bits());
                assert_eq!(sc_c.to_bits(), 1.0f64.to_bits());
                assert_eq!(fs, 0);
                assert_eq!(ft, 0);
                assert_eq!(fsc, 0);
            }
            for x in subs {
                let (s, fs) =
                    with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::sin(black_box(x))));
                let (t, ft) =
                    with_rounding_mode(mode, || with_ieee_flags(|| fastmaths::tan(black_box(x))));
                let ((sc_s, sc_c), fsc) = with_rounding_mode(mode, || {
                    with_ieee_flags(|| fastmaths::sincos(black_box(x)))
                });
                assert_eq!(s.to_bits(), x.to_bits(), "sin({x:e}) mode {mode:#x}");
                assert_eq!(t.to_bits(), x.to_bits(), "tan({x:e}) mode {mode:#x}");
                assert_eq!(
                    sc_s.to_bits(),
                    x.to_bits(),
                    "sincos.0({x:e}) mode {mode:#x}"
                );
                assert_eq!(
                    sc_c.to_bits(),
                    1.0f64.to_bits(),
                    "sincos.1({x:e}) mode {mode:#x}"
                );
                assert_eq!(fs, underflow | inexact, "sin({x:e}) flags mode {mode:#x}");
                assert_eq!(ft, underflow | inexact, "tan({x:e}) flags mode {mode:#x}");
                assert_eq!(
                    fsc,
                    underflow | inexact,
                    "sincos({x:e}) flags mode {mode:#x}"
                );
            }
        }
    }

    #[cfg(all(
        feature = "mpfr",
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn directed_rounding_fdim_and_remquo() {
        use core::hint::black_box;
        use rug::float::Round;

        let fdim_cases = [
            (1.0, 2.0),
            (2.0, 1.0),
            (1.0, f64::from_bits(1)),
            (f64::MAX, -f64::MAX),
            (-f64::MAX, f64::MAX),
            (5.3, 2.1),
            (-2.1, -5.3),
            (1e-308, -1e-308),
            (0.0, -0.0),
            (-0.0, 0.0),
        ];
        for (mode, round) in [
            (FE_TONEAREST, Round::Nearest),
            (FE_DOWNWARD, Round::Down),
            (FE_UPWARD, Round::Up),
            (FE_TOWARDZERO, Round::Zero),
        ] {
            for &(x, y) in &fdim_cases {
                let got = with_rounding_mode(mode, || fastmaths::fdim(black_box(x), black_box(y)));
                let expected = if x > y {
                    let mut diff = Float::with_val(2400, x);
                    diff -= Float::with_val(2400, y);
                    diff.to_f64_round(round)
                } else {
                    0.0
                };
                assert_eq!(
                    got.to_bits(),
                    expected.to_bits(),
                    "fdim({x:e}, {y:e}) mode {mode:#x}"
                );
            }
            for &(x, y) in &remquo_inputs() {
                if !x.is_finite() || !y.is_finite() || y == 0.0 {
                    continue;
                }
                let (got_r, got_q) =
                    with_rounding_mode(mode, || fastmaths::remquo(black_box(x), black_box(y)));
                let (exp_r, exp_q) = remquo_reference(x, y);
                assert_bits_eq(
                    got_r,
                    exp_r,
                    &format!("remquo({x:e}, {y:e}) mode {mode:#x}"),
                );
                assert_eq!(got_q, exp_q, "remquo({x:e}, {y:e}) quotient mode {mode:#x}");
            }
        }
    }

    use proptest::prelude::*;
    use proptest::strategy::BoxedStrategy;

    const F64_EXP_BIAS: i32 = 1023;
    const F64_EXP_MIN: i32 = -1022;
    const F64_EXP_MAX: i32 = 1023;
    const F64_MANTISSA_MASK: u64 = (1u64 << 52) - 1;
    const NEAR_ONE_MAX_POW: u32 = 52;
    const TINY_MAX_POW: u32 = 1074;
    const EXP_OVERFLOW: f64 = 709.782_712_893_384;
    #[cfg(feature = "mpfr")]
    const EXP_UNDERFLOW_TO_ZERO: f64 = -745.133_219_101_941_1;
    const SINH_OVERFLOW: f64 = 710.475_860_073_943_9;
    const LN_TABLE_BITS: u32 = 7;
    const LN_TABLE_N: u64 = 1u64 << LN_TABLE_BITS;
    const LN_TABLE_OFF: u64 = 0x3fe6_0000_0000_0000u64;
    const LN_NEAR_ONE_LO: u64 = 0x3fee_0000_0000_0000u64;
    const LN_NEAR_ONE_HI: u64 = 0x3ff1_0900_0000_0000u64;
    #[cfg(feature = "mpfr")]
    const LN2_DIV_N: f64 = core::f64::consts::LN_2 / 128.0;
    const HYPOT_LARGE_VAL: f64 = f64::from_bits(0x5fe0_0000_0000_0000); // 2^511
    const HYPOT_TINY_VAL: f64 = f64::from_bits(0x2340_0000_0000_0000); // 2^-459
    const HYPOT_EPS: f64 = f64::from_bits(0x3c90_0000_0000_0000); // 2^-54

    fn normal_f64_with_exp(min_exp: i32, max_exp: i32) -> BoxedStrategy<f64> {
        let min = min_exp.max(F64_EXP_MIN);
        let max = max_exp.min(F64_EXP_MAX);
        (any::<bool>(), min..=max, any::<u64>())
            .prop_map(|(neg, exp, mant)| {
                let sign = if neg { 1u64 << 63 } else { 0 };
                let exp_bits = ((exp + F64_EXP_BIAS) as u64) << 52;
                let mant_bits = mant & F64_MANTISSA_MASK;
                f64::from_bits(sign | exp_bits | mant_bits)
            })
            .boxed()
    }

    fn normal_pos_f64_with_exp(min_exp: i32, max_exp: i32) -> BoxedStrategy<f64> {
        let min = min_exp.max(F64_EXP_MIN);
        let max = max_exp.min(F64_EXP_MAX);
        (min..=max, any::<u64>())
            .prop_map(|(exp, mant)| {
                let exp_bits = ((exp + F64_EXP_BIAS) as u64) << 52;
                let mant_bits = mant & F64_MANTISSA_MASK;
                f64::from_bits(exp_bits | mant_bits)
            })
            .boxed()
    }

    fn subnormal_f64() -> BoxedStrategy<f64> {
        (any::<bool>(), 1u64..(1u64 << 52))
            .prop_map(|(neg, mant)| {
                let sign = if neg { 1u64 << 63 } else { 0 };
                f64::from_bits(sign | mant)
            })
            .boxed()
    }

    fn subnormal_pos_f64() -> BoxedStrategy<f64> {
        (1u64..(1u64 << 52)).prop_map(f64::from_bits).boxed()
    }

    // Powers of two 2^-k from bits (2.0.powi(-k) is 0 for k >= 1024), down
    // to the smallest subnormal 2^-1074.
    fn tiny_positive() -> BoxedStrategy<f64> {
        (1u32..=TINY_MAX_POW)
            .prop_map(|k| pow2(-(k as i32)))
            .boxed()
    }

    fn tiny_signed() -> BoxedStrategy<f64> {
        (1u32..=TINY_MAX_POW, any::<bool>())
            .prop_map(|(k, neg)| {
                let x = pow2(-(k as i32));
                if neg { -x } else { x }
            })
            .boxed()
    }

    fn near_one_signed_open() -> BoxedStrategy<f64> {
        (1u32..=NEAR_ONE_MAX_POW, any::<bool>())
            .prop_map(|(k, neg)| {
                let delta = 2.0f64.powi(-(k as i32));
                let x = 1.0 - delta;
                if neg { -x } else { x }
            })
            .boxed()
    }

    fn near_one_above() -> BoxedStrategy<f64> {
        (1u32..=NEAR_ONE_MAX_POW)
            .prop_map(|k| 1.0 + 2.0f64.powi(-(k as i32)))
            .boxed()
    }

    fn near_one_both() -> BoxedStrategy<f64> {
        (1u32..=NEAR_ONE_MAX_POW, any::<bool>())
            .prop_map(|(k, up)| {
                let delta = 2.0f64.powi(-(k as i32));
                if up { 1.0 + delta } else { 1.0 - delta }
            })
            .boxed()
    }

    fn near_minus_one_open() -> BoxedStrategy<f64> {
        (1u32..=NEAR_ONE_MAX_POW)
            .prop_map(|k| -1.0 + 2.0f64.powi(-(k as i32)))
            .boxed()
    }

    fn ulp_steps(value: f64, max_steps: u32, toward_positive: bool) -> BoxedStrategy<f64> {
        (0u32..=max_steps)
            .prop_map(move |steps| {
                let mut v = value;
                for _ in 0..steps {
                    v = if toward_positive {
                        v.next_up()
                    } else {
                        v.next_down()
                    };
                }
                v
            })
            .boxed()
    }

    fn ulp_steps_exclusive(
        value: f64,
        max_steps: u32,
        toward_positive: bool,
    ) -> BoxedStrategy<f64> {
        (1u32..=max_steps)
            .prop_map(move |steps| {
                let mut v = value;
                for _ in 0..steps {
                    v = if toward_positive {
                        v.next_up()
                    } else {
                        v.next_down()
                    };
                }
                v
            })
            .boxed()
    }

    fn around(value: f64, max_steps: u32) -> BoxedStrategy<f64> {
        prop_oneof![
            1 => Just(value),
            1 => ulp_steps(value, max_steps, true),
            1 => ulp_steps(value, max_steps, false),
        ]
        .boxed()
    }

    fn around_signed(value: f64, max_steps: u32) -> BoxedStrategy<f64> {
        prop_oneof![
            1 => around(value, max_steps),
            1 => around(-value, max_steps),
        ]
        .boxed()
    }

    fn around_signed_below(value: f64, max_steps: u32) -> BoxedStrategy<f64> {
        prop_oneof![
            1 => ulp_steps_exclusive(value, max_steps, false),
            1 => ulp_steps_exclusive(-value, max_steps, true),
        ]
        .boxed()
    }

    fn clamp_below_sinh_overflow(x: f64) -> f64 {
        if !x.is_finite() || x.abs() >= SINH_OVERFLOW {
            let edge = SINH_OVERFLOW.next_down();
            return if x.is_sign_negative() { -edge } else { edge };
        }
        x
    }

    fn tiny_signed_below_tiny() -> BoxedStrategy<f64> {
        (29u32..=TINY_MAX_POW, any::<bool>())
            .prop_map(|(k, neg)| {
                let x = pow2(-(k as i32));
                if neg { -x } else { x }
            })
            .boxed()
    }

    #[cfg(feature = "mpfr")]
    fn tagged_f64<S>(label: &'static str, strat: S) -> BoxedStrategy<(f64, &'static str)>
    where
        S: Strategy<Value = f64> + 'static,
    {
        strat.prop_map(move |x| (x, label)).boxed()
    }

    #[cfg(feature = "mpfr")]
    fn tagged_pair<S>(label: &'static str, strat: S) -> BoxedStrategy<((f64, f64), &'static str)>
    where
        S: Strategy<Value = (f64, f64)> + 'static,
    {
        strat.prop_map(move |v| (v, label)).boxed()
    }

    #[cfg(feature = "mpfr")]
    fn exp_table_boundary_inputs() -> BoxedStrategy<f64> {
        let m_range = -150_000i32..=150_000i32;
        (m_range, any::<bool>())
            .prop_flat_map(|(m, up)| {
                let base = (m as f64) * LN2_DIV_N;
                ulp_steps(base, 32, up)
            })
            .boxed()
    }

    fn ln_table_boundary_inputs() -> BoxedStrategy<f64> {
        (0u32..(LN_TABLE_N as u32), -32i32..=32i32)
            .prop_map(|(i, offset)| {
                let base = LN_TABLE_OFF + ((i as u64) << (52 - LN_TABLE_BITS));
                let ix = if offset >= 0 {
                    base + (offset as u64)
                } else {
                    base - ((-offset) as u64)
                };
                f64::from_bits(ix)
            })
            .boxed()
    }

    /// Around 1 and the edges of the near-1 window ([NEAR1_LO, NEAR1_HI) in
    /// src/math/log.rs) where ln, log2 and log10 switch paths.
    fn ln_near_one_boundary_inputs() -> BoxedStrategy<f64> {
        prop_oneof![
            2 => around(f64::from_bits(LN_NEAR_ONE_LO), 256),
            2 => around(f64::from_bits(LN_NEAR_ONE_HI), 256),
            2 => around(1.0, 256),
        ]
        .boxed()
    }

    fn log_subnormal_boundary_inputs() -> BoxedStrategy<f64> {
        let min_sub = f64::from_bits(1);
        let min_pos = f64::MIN_POSITIVE;
        prop_oneof![
            1 => Just(min_sub),
            1 => Just(min_sub.next_up()),
            1 => Just(min_pos),
            1 => Just(min_pos.next_down()),
        ]
        .boxed()
    }

    fn pow_near_integer_exponent() -> BoxedStrategy<f64> {
        (-1000i32..=1000i32, 1u32..=NEAR_ONE_MAX_POW, any::<bool>())
            .prop_map(|(n, k, up)| {
                let delta = 2.0f64.powi(-(k as i32));
                let base = n as f64;
                if up { base + delta } else { base - delta }
            })
            .boxed()
    }

    #[cfg(feature = "mpfr")]
    fn pow_exp_boundary_inputs() -> BoxedStrategy<(f64, f64)> {
        let delta = (20u32..=40u32).prop_map(|k| 2.0f64.powi(-(k as i32)));
        let target = prop_oneof![
            1 => (EXP_OVERFLOW * 0.99)..(EXP_OVERFLOW * 1.01),
            1 => (EXP_UNDERFLOW_TO_ZERO * 1.01)..(EXP_UNDERFLOW_TO_ZERO * 0.99),
        ];
        (delta, target, any::<bool>())
            .prop_map(|(d, t, above_one)| {
                let x = if above_one { 1.0 + d } else { 1.0 - d };
                let lx = x.ln();
                let y = if lx == 0.0 { 0.0 } else { t / lx };
                (x, y)
            })
            .boxed()
    }

    fn atan2_axis_inputs() -> BoxedStrategy<(f64, f64)> {
        prop_oneof![
            3 => (
                prop_oneof![
                    2 => tiny_signed(),
                    2 => subnormal_f64(),
                    1 => Just(0.0),
                    1 => Just(-0.0),
                ],
                normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
            ),
            3 => (
                normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
                prop_oneof![
                    2 => tiny_signed(),
                    2 => subnormal_f64(),
                    1 => Just(0.0),
                    1 => Just(-0.0),
                ],
            ),
        ]
        .boxed()
    }

    fn atan2_ratio_stress_inputs() -> BoxedStrategy<(f64, f64)> {
        prop_oneof![
            2 => (normal_f64_with_exp(200, 600), normal_f64_with_exp(-20, 20)),
            2 => (normal_f64_with_exp(-20, 20), normal_f64_with_exp(200, 600)),
        ]
        .boxed()
    }

    fn hypot_threshold_inputs() -> BoxedStrategy<(f64, f64)> {
        let large_boundary =
            (any::<bool>(), 0u32..=32u32, any::<bool>()).prop_map(|(neg, steps, above)| {
                let mut v = HYPOT_LARGE_VAL;
                for _ in 0..steps {
                    v = if above { v.next_up() } else { v.next_down() };
                }
                let v = if neg { -v } else { v };
                let ay = v.abs()
                    * HYPOT_EPS
                    * if above {
                        1.0 + 2.0f64.powi(-20)
                    } else {
                        1.0 - 2.0f64.powi(-20)
                    };
                (v, ay.copysign(v))
            });
        let tiny_boundary =
            (any::<bool>(), 0u32..=32u32, any::<bool>()).prop_map(|(neg, steps, above)| {
                let mut v = HYPOT_TINY_VAL;
                for _ in 0..steps {
                    v = if above { v.next_up() } else { v.next_down() };
                }
                let v = if neg { -v } else { v };
                let ax = (v.abs() / HYPOT_EPS)
                    * if above {
                        1.0 + 2.0f64.powi(-20)
                    } else {
                        1.0 - 2.0f64.powi(-20)
                    };
                (ax.copysign(v), v)
            });
        let subnormals = (subnormal_f64(), subnormal_f64());
        prop_oneof![
            3 => large_boundary,
            3 => tiny_boundary,
            2 => subnormals,
        ]
        .boxed()
    }

    fn pow2_exact() -> BoxedStrategy<f64> {
        (F64_EXP_MIN..=F64_EXP_MAX)
            .prop_map(|k| 2.0f64.powi(k))
            .boxed()
    }

    fn pow2_neighbors() -> BoxedStrategy<f64> {
        (F64_EXP_MIN..=F64_EXP_MAX, 0u32..=8u32, any::<bool>())
            .prop_map(|(k, steps, up)| {
                let mut v = 2.0f64.powi(k);
                for _ in 0..steps {
                    v = if up { v.next_up() } else { v.next_down() };
                }
                v
            })
            .boxed()
    }

    fn pow10_exact() -> BoxedStrategy<f64> {
        (-308i32..=308i32).prop_map(|k| 10.0f64.powi(k)).boxed()
    }

    fn wide_signed_inputs() -> BoxedStrategy<f64> {
        prop_oneof![
            2 => subnormal_f64(),
            2 => tiny_signed(),
            6 => normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
            1 => Just(0.0),
            1 => Just(-0.0),
        ]
        .boxed()
    }

    fn range_with_edges(min: f64, max: f64) -> BoxedStrategy<f64> {
        prop_oneof![
            6 => min..max,
            2 => ulp_steps(min, 256, true),
            2 => ulp_steps(max, 256, false),
            2 => tiny_signed(),
            1 => Just(0.0),
            1 => Just(-0.0),
        ]
        .boxed()
    }

    #[cfg(feature = "mpfr")]
    fn ptest_exp_inputs() -> BoxedStrategy<f64> {
        let wide = (EXP_UNDERFLOW_TO_ZERO - 5.0)..(EXP_OVERFLOW + 5.0);
        let mid = -50.0..50.0_f64;
        let boundaries = prop_oneof![
            2 => around(EXP_OVERFLOW, 256),
            2 => around(EXP_UNDERFLOW_TO_ZERO, 256),
        ];
        prop_oneof![
            3 => wide,
            2 => mid,
            2 => tiny_signed(),
            2 => exp_table_boundary_inputs(),
            1 => boundaries,
        ]
        .boxed()
    }

    fn ptest_exp2_inputs() -> BoxedStrategy<f64> {
        let wide = -1074.0..1024.0_f64;
        let mid = -20.0..20.0_f64;
        prop_oneof![
            4 => wide,
            2 => mid,
            2 => tiny_signed(),
            1 => ulp_steps(-1074.0, 256, true),
            1 => ulp_steps(1024.0, 256, false),
        ]
        .boxed()
    }

    fn ptest_expm1_inputs() -> BoxedStrategy<f64> {
        let mid = -50.0..50.0_f64;
        let wide = -710.0..710.0_f64;
        prop_oneof![
            4 => mid,
            2 => wide,
            2 => tiny_signed(),
            1 => around(EXP_OVERFLOW, 128),
            1 => ulp_steps(-50.0, 256, true),
            1 => ulp_steps(50.0, 256, false),
        ]
        .boxed()
    }

    fn ptest_exp10_inputs() -> BoxedStrategy<f64> {
        let wide = -325.0..309.0_f64;
        let mid = -10.0..10.0_f64;
        prop_oneof![
            4 => wide,
            2 => mid,
            2 => tiny_signed(),
            1 => around(-323.607_245_338_779_8, 256),
            1 => ulp_steps(-308.0, 256, true),
            1 => ulp_steps(308.0, 256, false),
        ]
        .boxed()
    }

    fn ptest_ln_inputs() -> BoxedStrategy<f64> {
        prop_oneof![
            2 => subnormal_pos_f64(),
            2 => log_subnormal_boundary_inputs(),
            3 => tiny_positive(),
            3 => near_one_both(),
            2 => ln_near_one_boundary_inputs(),
            2 => pow2_exact(),
            2 => pow10_exact(),
            2 => ln_table_boundary_inputs(),
            6 => normal_pos_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
        ]
        .boxed()
    }

    fn ptest_log2_inputs() -> BoxedStrategy<f64> {
        prop_oneof![
            2 => subnormal_pos_f64(),
            2 => log_subnormal_boundary_inputs(),
            3 => tiny_positive(),
            3 => near_one_both(),
            2 => ln_near_one_boundary_inputs(),
            4 => pow2_neighbors(),
            2 => ln_table_boundary_inputs(),
            4 => normal_pos_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
        ]
        .boxed()
    }

    fn ptest_log10_inputs() -> BoxedStrategy<f64> {
        prop_oneof![
            2 => subnormal_pos_f64(),
            2 => log_subnormal_boundary_inputs(),
            3 => tiny_positive(),
            3 => near_one_both(),
            3 => ln_near_one_boundary_inputs(),
            3 => pow10_exact(),
            2 => ln_table_boundary_inputs(),
            4 => normal_pos_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
        ]
        .boxed()
    }

    fn ptest_log1p_inputs() -> BoxedStrategy<f64> {
        let mid = -0.9..0.9_f64;
        prop_oneof![
            4 => mid,
            2 => near_minus_one_open(),
            2 => tiny_signed(),
            2 => normal_pos_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
            1 => ulp_steps(-1.0, 256, true),
        ]
        .boxed()
    }

    fn ptest_trig_inputs() -> BoxedStrategy<f64> {
        let mid = -1.0e6..1.0e6_f64;
        let large = -1.0e20..1.0e20_f64;
        let huge = normal_f64_with_exp(65, F64_EXP_MAX);
        let near_half_pi = (
            -1_000_000i32..=1_000_000i32,
            1u32..=NEAR_ONE_MAX_POW,
            any::<bool>(),
        )
            .prop_map(|(k, p, sign)| {
                let delta = 2.0f64.powi(-(p as i32));
                let base = (k as f64) * (PI / 2.0);
                if sign { base + delta } else { base - delta }
            });
        prop_oneof![
            4 => mid,
            2 => large,
            2 => huge,
            2 => near_half_pi,
            1 => tiny_signed(),
            1 => Just(0.0),
        ]
        .boxed()
    }

    fn ptest_tan_inputs() -> BoxedStrategy<f64> {
        let mid = -1.0e6..1.0e6_f64;
        let large = -1.0e20..1.0e20_f64;
        let huge = normal_f64_with_exp(65, F64_EXP_MAX);
        let near_singular = (
            -300_000i32..=300_000i32,
            1u32..=NEAR_ONE_MAX_POW,
            any::<bool>(),
        )
            .prop_map(|(k, p, sign)| {
                let delta = 2.0f64.powi(-(p as i32));
                let base = (k as f64) * PI + FRAC_PI_2;
                if sign { base + delta } else { base - delta }
            });
        prop_oneof![
            4 => mid,
            2 => large,
            2 => huge,
            2 => near_singular,
            2 => tiny_signed(),
            1 => ulp_steps(-1.0e6, 256, true),
            1 => ulp_steps(1.0e6, 256, false),
        ]
        .boxed()
    }

    fn ptest_atan_inputs() -> BoxedStrategy<f64> {
        prop_oneof![
            5 => -1.0e6..1.0e6_f64,
            2 => tiny_signed(),
            2 => normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
            1 => ulp_steps(-1.0e6, 256, true),
            1 => ulp_steps(1.0e6, 256, false),
        ]
        .boxed()
    }

    fn unit_inputs() -> BoxedStrategy<f64> {
        prop_oneof![
            4 => -1.0..1.0_f64,
            2 => near_one_signed_open(),
            2 => tiny_signed(),
            1 => Just(1.0),
            1 => Just(-1.0),
        ]
        .boxed()
    }

    fn ptest_atan2_inputs() -> BoxedStrategy<(f64, f64)> {
        let mid = (-1.0e6..1.0e6_f64, -1.0e6..1.0e6_f64);
        let axes = prop_oneof![
            1 => (tiny_signed(), Just(0.0)),
            1 => (Just(0.0), tiny_signed()),
            1 => (tiny_signed(), tiny_signed()),
        ];
        let wide = (
            normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
            normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
        );
        let specials = proptest::sample::select(vec![
            (0.0, 0.0),
            (-0.0, 0.0),
            (0.0, -0.0),
            (-0.0, -0.0),
            (f64::INFINITY, 1.0),
            (f64::NEG_INFINITY, 1.0),
            (1.0, f64::INFINITY),
            (1.0, f64::NEG_INFINITY),
            (f64::INFINITY, f64::INFINITY),
            (f64::INFINITY, f64::NEG_INFINITY),
            (f64::NEG_INFINITY, f64::INFINITY),
            (f64::NEG_INFINITY, f64::NEG_INFINITY),
        ]);
        prop_oneof![
            4 => mid,
            2 => axes,
            2 => wide,
            2 => atan2_axis_inputs(),
            1 => atan2_ratio_stress_inputs(),
            1 => specials,
        ]
        .boxed()
    }

    fn hypot_arg_inputs() -> BoxedStrategy<f64> {
        prop_oneof![
            4 => -1.0e200..1.0e200_f64,
            2 => tiny_signed(),
            2 => normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
            1 => Just(0.0),
            1 => Just(-0.0),
        ]
        .boxed()
    }

    fn ptest_hypot_inputs() -> BoxedStrategy<(f64, f64)> {
        prop_oneof![
            4 => (hypot_arg_inputs(), hypot_arg_inputs()),
            2 => hypot_threshold_inputs(),
        ]
        .boxed()
    }

    fn ptest_roundtrip_pos_inputs() -> BoxedStrategy<f64> {
        prop_oneof![
            4 => normal_pos_f64_with_exp(-1, 1),
            2 => near_one_both(),
        ]
        .boxed()
    }

    fn ptest_roundtrip_exp_inputs() -> BoxedStrategy<f64> {
        let neg = -1.0..-ROUNDTRIP_EXP_MIN_ABS;
        let pos = ROUNDTRIP_EXP_MIN_ABS..1.0_f64;
        prop_oneof![
            4 => neg,
            4 => pos,
            1 => around(-1.0, 256),
            1 => Just(-ROUNDTRIP_EXP_MIN_ABS),
            1 => ulp_steps_exclusive(-ROUNDTRIP_EXP_MIN_ABS, 256, false),
            1 => Just(ROUNDTRIP_EXP_MIN_ABS),
            1 => ulp_steps_exclusive(ROUNDTRIP_EXP_MIN_ABS, 256, true),
            1 => around(1.0, 256),
        ]
        .boxed()
    }

    fn ptest_hypot_similar_inputs() -> BoxedStrategy<(f64, f64)> {
        (
            normal_pos_f64_with_exp(-100, 100),
            0.5..2.0_f64,
            any::<bool>(),
            any::<bool>(),
        )
            .prop_map(|(base, ratio, neg_x, neg_y)| {
                let x = if neg_x { -base } else { base };
                let y = if neg_y { -(base * ratio) } else { base * ratio };
                (x, y)
            })
            .boxed()
    }

    fn ptest_sinh_inputs() -> BoxedStrategy<f64> {
        let mid = range_with_edges(-100.0, 100.0);
        let thresholds = prop_oneof![
            2 => around_signed(3.725_290_298_461_914e-09, 256),
            2 => around_signed(0.5, 256),
            2 => around_signed(1.0, 256),
            2 => around_signed(22.0, 256),
            2 => around_signed(EXP_OVERFLOW, 256),
            2 => around_signed(SINH_OVERFLOW, 256),
        ];
        let tiny = prop_oneof![
            2 => tiny_signed(),
            2 => subnormal_f64(),
            1 => Just(0.0),
            1 => Just(-0.0),
        ];
        let wide = prop_oneof![
            2 => normal_f64_with_exp(-20, 20),
            1 => normal_f64_with_exp(21, 200),
        ];
        prop_oneof![
            4 => mid,
            4 => thresholds,
            2 => tiny,
            1 => wide,
        ]
        .boxed()
    }

    fn ptest_sinh_nonneg_inputs() -> BoxedStrategy<f64> {
        let mid = range_with_edges(0.0, 100.0);
        let thresholds = prop_oneof![
            2 => around(3.725_290_298_461_914e-09, 256),
            2 => around(0.5, 256),
            2 => around(1.0, 256),
            2 => around(22.0, 256),
            2 => around(EXP_OVERFLOW, 256),
            2 => around_signed_below(SINH_OVERFLOW, 256),
        ];
        let tiny = prop_oneof![
            2 => tiny_positive(),
            2 => subnormal_pos_f64(),
            1 => Just(0.0),
        ];
        let wide = prop_oneof![
            2 => normal_pos_f64_with_exp(-20, 9),
            1 => normal_pos_f64_with_exp(10, 10),
        ];
        prop_oneof![
            4 => mid,
            4 => thresholds,
            2 => tiny,
            1 => wide,
        ]
        .boxed()
    }

    fn ptest_sinh_below_overflow_inputs() -> BoxedStrategy<f64> {
        let mid = range_with_edges(-100.0, 100.0);
        let thresholds = prop_oneof![
            2 => around_signed(3.725_290_298_461_914e-09, 256),
            2 => around_signed(0.5, 256),
            2 => around_signed(1.0, 256),
            2 => around_signed(22.0, 256),
            2 => around_signed(EXP_OVERFLOW, 256),
            2 => around_signed_below(SINH_OVERFLOW, 512),
        ];
        let tiny = prop_oneof![
            2 => tiny_signed(),
            2 => subnormal_f64(),
            1 => Just(0.0),
            1 => Just(-0.0),
        ];
        let wide = (any::<bool>(), normal_pos_f64_with_exp(-20, 9))
            .prop_map(|(neg, val)| if neg { -val } else { val })
            .boxed();
        prop_oneof![
            4 => mid,
            4 => thresholds,
            2 => tiny,
            1 => wide,
        ]
        .prop_map(clamp_below_sinh_overflow)
        .boxed()
    }
    fn ptest_cosh_inputs() -> BoxedStrategy<f64> {
        prop_oneof![
            4 => range_with_edges(-100.0, 100.0),
            2 => range_with_edges(-711.0, 711.0),
            2 => around_signed(SINH_OVERFLOW, 256),
            1 => tiny_signed(),
        ]
        .boxed()
    }

    fn ptest_tanh_inputs() -> BoxedStrategy<f64> {
        prop_oneof![
            4 => range_with_edges(-20.0, 20.0),
            2 => normal_f64_with_exp(-55, -13),
            2 => range_with_edges(-0.25, 0.25),
            1 => tiny_signed(),
        ]
        .boxed()
    }

    fn ptest_pow_inputs() -> BoxedStrategy<(f64, f64)> {
        let base = prop_oneof![
            4 => -10.0..10.0_f64,
            2 => normal_f64_with_exp(-200, 200),
            2 => tiny_signed(),
            2 => near_one_signed_open(),
            1 => subnormal_f64(),
            1 => Just(-1.0),
            1 => Just(1.0),
            1 => Just(0.0),
        ];
        let exp = prop_oneof![
            3 => -10.0..10.0_f64,
            2 => (-1000i32..=1000i32).prop_map(|k| k as f64),
            2 => pow_near_integer_exponent(),
            1 => (-10i32..=10i32).prop_map(|k| k as f64 + 0.5),
            1 => tiny_signed(),
        ];
        (base, exp).boxed()
    }

    #[cfg(feature = "mpfr")]
    fn ptest_sinh_threshold_inputs() -> BoxedStrategy<(f64, &'static str)> {
        prop_oneof![
            2 => tagged_f64("tiny", around_signed(3.725_290_298_461_914e-09, 512)),
            2 => tagged_f64("half", around_signed(0.5, 512)),
            2 => tagged_f64("one", around_signed(1.0, 512)),
            2 => tagged_f64("small", around_signed(22.0, 512)),
            2 => tagged_f64("exp_hi", around_signed(EXP_OVERFLOW, 512)),
            2 => tagged_f64("sinh_overflow", around_signed(SINH_OVERFLOW, 512)),
        ]
        .boxed()
    }

    #[cfg(feature = "mpfr")]
    fn ptest_exp_threshold_inputs() -> BoxedStrategy<(f64, &'static str)> {
        prop_oneof![
            3 => tagged_f64("table_boundary", exp_table_boundary_inputs()),
            2 => tagged_f64("overflow", around(EXP_OVERFLOW, 512)),
            2 => tagged_f64("underflow", around(EXP_UNDERFLOW_TO_ZERO, 512)),
            1 => tagged_f64("tiny", tiny_signed()),
        ]
        .boxed()
    }

    #[cfg(feature = "mpfr")]
    fn ptest_ln_threshold_inputs() -> BoxedStrategy<(f64, &'static str)> {
        prop_oneof![
            3 => tagged_f64("table_boundary", ln_table_boundary_inputs()),
            2 => tagged_f64("near_one", ln_near_one_boundary_inputs()),
            2 => tagged_f64("pow2_neighbors", pow2_neighbors()),
            1 => tagged_f64("subnormal_boundary", log_subnormal_boundary_inputs()),
        ]
        .boxed()
    }

    #[cfg(feature = "mpfr")]
    fn ptest_log10_threshold_inputs() -> BoxedStrategy<(f64, &'static str)> {
        prop_oneof![
            3 => tagged_f64("near_one", ln_near_one_boundary_inputs()),
            2 => tagged_f64("k_branch", normal_pos_f64_with_exp(-1, 0)),
            2 => tagged_f64("subnormal_boundary", log_subnormal_boundary_inputs()),
            1 => tagged_f64("table_boundary", ln_table_boundary_inputs()),
        ]
        .boxed()
    }

    #[cfg(feature = "mpfr")]
    fn ptest_pow_threshold_inputs() -> BoxedStrategy<((f64, f64), &'static str)> {
        let neg_base_int = (-10.0..-0.0_f64, (-100i32..=100i32).prop_map(|k| k as f64));
        let near_one_base = prop_oneof![
            2 => near_one_both(),
            2 => 0.5..2.0_f64,
            1 => tiny_positive(),
        ];
        prop_oneof![
            3 => tagged_pair("near_integer_exp", (near_one_base, pow_near_integer_exponent())),
            2 => tagged_pair("neg_base_int", neg_base_int),
            2 => tagged_pair("exp_boundary", pow_exp_boundary_inputs()),
        ]
        .boxed()
    }

    #[cfg(feature = "mpfr")]
    fn ptest_atan2_threshold_inputs() -> BoxedStrategy<((f64, f64), &'static str)> {
        let specials = proptest::sample::select(vec![
            (0.0, 0.0),
            (-0.0, 0.0),
            (0.0, -0.0),
            (-0.0, -0.0),
            (f64::INFINITY, 1.0),
            (f64::NEG_INFINITY, 1.0),
            (1.0, f64::INFINITY),
            (1.0, f64::NEG_INFINITY),
            (f64::INFINITY, f64::INFINITY),
            (f64::INFINITY, f64::NEG_INFINITY),
            (f64::NEG_INFINITY, f64::INFINITY),
            (f64::NEG_INFINITY, f64::NEG_INFINITY),
        ]);
        prop_oneof![
            3 => tagged_pair("axis", atan2_axis_inputs()),
            2 => tagged_pair("ratio_stress", atan2_ratio_stress_inputs()),
            1 => tagged_pair("specials", specials),
        ]
        .boxed()
    }

    #[cfg(feature = "mpfr")]
    fn ptest_hypot_threshold_inputs() -> BoxedStrategy<((f64, f64), &'static str)> {
        let mixed = (subnormal_f64(), normal_f64_with_exp(-20, 20));
        prop_oneof![
            3 => tagged_pair("thresholds", hypot_threshold_inputs()),
            1 => tagged_pair("mixed_subnormal", mixed),
        ]
        .boxed()
    }

    fn ptest_sqrt_inputs() -> BoxedStrategy<f64> {
        prop_oneof![
            4 => normal_pos_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
            2 => subnormal_pos_f64(),
            2 => range_with_edges(0.0, 1.0e6),
            1 => range_with_edges(-1.0e6, 0.0),
        ]
        .boxed()
    }

    fn ptest_cbrt_inputs() -> BoxedStrategy<f64> {
        prop_oneof![
            4 => normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
            2 => subnormal_f64(),
            2 => range_with_edges(-1.0e6, 1.0e6),
            1 => range_with_edges(-1.0e300, 1.0e300),
        ]
        .boxed()
    }

    fn nonzero_divisor_inputs() -> BoxedStrategy<f64> {
        prop_oneof![
            4 => 1.0e-6..1.0e6_f64,
            4 => -1.0e6..-1.0e-6_f64,
            2 => tiny_signed(),
            2 => subnormal_f64(),
            2 => normal_f64_with_exp(-20, 20),
            2 => normal_f64_with_exp(-500, 500),
        ]
        .boxed()
    }

    fn ptest_fmod_inputs() -> BoxedStrategy<(f64, f64)> {
        let x = prop_oneof![
            4 => range_with_edges(-1.0e6, 1.0e6),
            2 => normal_f64_with_exp(-500, 500),
            1 => subnormal_f64(),
        ];
        (x, nonzero_divisor_inputs()).boxed()
    }

    fn ptest_remainder_inputs() -> BoxedStrategy<(f64, f64)> {
        let x = prop_oneof![
            4 => range_with_edges(-1.0e6, 1.0e6),
            2 => normal_f64_with_exp(-500, 500),
            1 => subnormal_f64(),
        ];
        (x, nonzero_divisor_inputs()).boxed()
    }

    fn ptest_asinh_inputs() -> BoxedStrategy<f64> {
        prop_oneof![
            4 => -1.0e20..1.0e20_f64,
            2 => tiny_signed(),
            2 => normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
            1 => ulp_steps(-1.0e20, 256, true),
            1 => ulp_steps(1.0e20, 256, false),
        ]
        .boxed()
    }

    fn ptest_acosh_inputs() -> BoxedStrategy<f64> {
        prop_oneof![
            4 => 1.0..1.0e20_f64,
            2 => near_one_above(),
            2 => normal_pos_f64_with_exp(0, F64_EXP_MAX),
            1 => Just(1.0),
            1 => ulp_steps(1.0, 256, true),
        ]
        .boxed()
    }

    fn ptest_atanh_inputs() -> BoxedStrategy<f64> {
        let mid = -0.999_999..0.999_999_f64;
        prop_oneof![
            5 => mid,
            3 => near_one_signed_open(),
            2 => tiny_signed(),
            1 => Just(0.0),
        ]
        .boxed()
    }

    #[cfg(feature = "mpfr")]
    fn ptest_erf_inputs() -> BoxedStrategy<f64> {
        prop_oneof![
            5 => range_with_edges(-6.0, 6.0),
            2 => range_with_edges(6.0, 28.0),
            1 => subnormal_f64(),
        ]
        .boxed()
    }

    #[cfg(feature = "mpfr")]
    fn gamma_inputs() -> BoxedStrategy<f64> {
        let pos = f64::MIN_POSITIVE..20.0_f64;
        let tails = -184.0..172.0_f64;
        let neg_non_int =
            (-184i32..=-1i32, 1u32..=NEAR_ONE_MAX_POW, any::<bool>()).prop_map(|(n, k, sign)| {
                let delta = 2.0f64.powi(-(k as i32));
                let base = n as f64;
                let mut x = if sign { base + delta } else { base - delta };
                if x <= 0.0 && x == x.trunc() {
                    x = nextafter_reference(x, f64::INFINITY);
                }
                x
            });
        let near_int =
            (-20i32..=20i32, 1u32..=NEAR_ONE_MAX_POW, any::<bool>()).prop_map(|(n, k, sign)| {
                let delta = 2.0f64.powi(-(k as i32));
                let base = n as f64;
                let mut x = if sign { base + delta } else { base - delta };
                if x <= 0.0 && x == x.trunc() {
                    x = nextafter_reference(x, f64::INFINITY);
                }
                x
            });
        prop_oneof![
            4 => pos,
            2 => tails,
            3 => neg_non_int,
            2 => near_int,
            1 => near_one_both(),
            1 => tiny_signed(),
        ]
        .boxed()
    }

    fn ptest_logb_inputs() -> BoxedStrategy<f64> {
        prop_oneof![
            2 => tiny_signed(),
            2 => subnormal_f64(),
            4 => normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
            1 => Just(f64::MIN_POSITIVE),
            1 => Just(-f64::MIN_POSITIVE),
        ]
        .boxed()
    }

    fn ptest_rounding_inputs() -> BoxedStrategy<f64> {
        let mid = -1.0e6..1.0e6_f64;
        let near_int = (
            -1_000_000i64..=1_000_000i64,
            1u32..=NEAR_ONE_MAX_POW,
            any::<bool>(),
        )
            .prop_map(|(n, k, sign)| {
                let delta = 2.0f64.powi(-(k as i32));
                let base = n as f64;
                if sign { base + delta } else { base - delta }
            });
        let half_int = (
            -1_000_000i64..=1_000_000i64,
            1u32..=NEAR_ONE_MAX_POW,
            any::<bool>(),
        )
            .prop_map(|(n, k, sign)| {
                let delta = 2.0f64.powi(-(k as i32));
                let base = n as f64 + 0.5;
                if sign { base + delta } else { base - delta }
            });
        prop_oneof![
            4 => mid,
            2 => near_int,
            2 => half_int,
            1 => tiny_signed(),
            1 => normal_f64_with_exp(20, F64_EXP_MAX),
        ]
        .boxed()
    }

    fn ptest_fma_inputs() -> BoxedStrategy<(f64, f64, f64)> {
        let mid = (-1.0e3..1.0e3_f64, -1.0e3..1.0e3_f64, -1.0e3..1.0e3_f64);
        let tiny = (tiny_signed(), tiny_signed(), tiny_signed());
        let subnormals = (
            subnormal_f64(),
            normal_f64_with_exp(-20, 20),
            subnormal_f64(),
        );
        let mismatched = (
            normal_f64_with_exp(-400, 400),
            normal_f64_with_exp(-400, 400),
            normal_f64_with_exp(-800, 800),
        );
        // Product overflows 2^1024 while z cancels it back into normal range.
        let huge_cancel = (
            1.0_f64..1.414_f64,
            1.0_f64..1.414_f64,
            any::<bool>(),
            any::<bool>(),
        )
            .prop_map(|(a, b, neg_x, neg_y)| {
                let scale = pow2(512);
                let x = if neg_x { -(a * scale) } else { a * scale };
                let y = if neg_y { -(b * scale) } else { b * scale };
                let z = if neg_x == neg_y { -f64::MAX } else { f64::MAX };
                (x, y, z)
            });
        let cancellation = (
            -1.0e3..1.0e3_f64,
            -1.0e3..1.0e3_f64,
            1u32..=NEAR_ONE_MAX_POW,
            any::<bool>(),
        )
            .prop_map(|(x, y, k, sign)| {
                let delta = 2.0f64.powi(-(k as i32));
                let z = -(x * y) + if sign { delta } else { -delta };
                (x, y, z)
            });
        prop_oneof![
            4 => mid,
            2 => tiny,
            2 => subnormals,
            2 => mismatched,
            1 => huge_cancel,
            2 => cancellation,
        ]
        .boxed()
    }

    fn frexp_inputs() -> BoxedStrategy<f64> {
        wide_signed_inputs()
    }

    fn scalbn_x_inputs() -> BoxedStrategy<f64> {
        wide_signed_inputs()
    }

    fn scalbn_n_inputs() -> BoxedStrategy<i32> {
        prop_oneof![
            4 => -3000i32..3000i32,
            2 => -10i32..10i32,
            1 => Just(0i32),
            1 => Just(i32::MAX),
            1 => Just(i32::MIN),
        ]
        .boxed()
    }

    fn scalbln_n_inputs() -> BoxedStrategy<i64> {
        prop_oneof![
            4 => -3000i64..3000i64,
            2 => -10i64..10i64,
            1 => Just(0i64),
            1 => Just(i64::MAX),
            1 => Just(i64::MIN),
        ]
        .boxed()
    }

    fn ptest_remquo_inputs() -> BoxedStrategy<(f64, f64)> {
        let x = prop_oneof![
            4 => range_with_edges(-1.0e6, 1.0e6),
            2 => normal_f64_with_exp(-500, 500),
            1 => subnormal_f64(),
        ];
        (x, nonzero_divisor_inputs()).boxed()
    }

    fn ptest_fdim_inputs() -> BoxedStrategy<(f64, f64)> {
        (
            range_with_edges(-1.0e6, 1.0e6),
            range_with_edges(-1.0e6, 1.0e6),
        )
            .boxed()
    }

    fn ptest_nextafter_inputs() -> BoxedStrategy<(f64, f64)> {
        prop_oneof![
            4 => (wide_signed_inputs(), wide_signed_inputs()),
            2 => (tiny_signed(), Just(0.0)),
            2 => (Just(0.0), tiny_signed()),
            1 => (subnormal_f64(), subnormal_f64()),
            1 => (normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX), normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX)),
        ]
        .boxed()
    }
    proptest! {
        #[test]
        fn ptest_exp_special(x in proptest::sample::select(exp_special_inputs())) {
            let actual = fastmaths::exp(x);
            assert_ulp_eq_exp(actual, x, PROPTEST_ULP_TOL, &format!("exp special({x})"));
        }

        #[cfg(feature = "mpfr")]
        #[test]
        fn ptest_exp(x in ptest_exp_inputs()) {
            let actual = fastmaths::exp(x);
            assert_ulp_eq_exp(actual, x, PROPTEST_ULP_TOL, &format!("exp({x})"));
        }

        #[cfg(feature = "mpfr")]
        #[test]
        fn ptest_exp_thresholds((x, bucket) in ptest_exp_threshold_inputs()) {
            let actual = fastmaths::exp(x);
            assert_ulp_eq_exp(actual, x, PROPTEST_ULP_TOL, &format_case("exp", x, bucket));
        }

        #[test]
        fn ptest_exp_ln_roundtrip(x in ptest_roundtrip_pos_inputs()) {
            prop_assume!(x.is_finite() && x > 0.0);
            let y = fastmaths::ln(x);
            prop_assume!(y.is_finite());
            prop_assume!(y.abs() <= 20.0);
            let r = fastmaths::exp(y);
            prop_assume!(r.is_normal());
            assert_ulp_eq(r, x, COMPOSED_ULP_TOL, &format_case("exp_ln_roundtrip", x, "compose"));
        }

        #[test]
        fn ptest_ln_exp_roundtrip(x in ptest_roundtrip_exp_inputs()) {
            prop_assume!(x.is_finite());
            prop_assume!(x.abs() >= ROUNDTRIP_EXP_MIN_ABS);
            prop_assume!(x.abs() <= 20.0);
            let y = fastmaths::exp(x);
            prop_assume!(y.is_normal());
            let r = fastmaths::ln(y);
            assert_ulp_eq(r, x, COMPOSED_ULP_TOL, &format_case("ln_exp_roundtrip", x, "compose"));
        }

        #[test]
        fn ptest_ln(x in ptest_ln_inputs()) {
            if x.is_finite() && x > 0.0 {
                let actual = fastmaths::ln(x);
                let expected = ln_reference(x);
                assert_ulp_eq(
                    actual,
                    expected,
                    PROPTEST_ULP_TOL,
                    &format!("ln({x})"),
                );
            }
        }

        #[cfg(feature = "mpfr")]
        #[test]
        fn ptest_ln_thresholds((x, bucket) in ptest_ln_threshold_inputs()) {
            if x.is_finite() && x > 0.0 {
                let actual = fastmaths::ln(x);
                let expected = ln_reference(x);
                assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format_case("ln", x, bucket));
            }
        }

        #[test]
        fn ptest_sin(x in ptest_trig_inputs()) {
            let actual = fastmaths::sin(x);
            let expected = sin_reference(x);
            assert_ulp_eq(
                actual,
                expected,
                PROPTEST_ULP_TOL,
                &format!("sin({x})"),
            );
        }

        #[test]
        fn ptest_cos(x in ptest_trig_inputs()) {
            let actual = fastmaths::cos(x);
            let expected = cos_reference(x);
            assert_ulp_eq(
                actual,
                expected,
                PROPTEST_ULP_TOL,
                &format!("cos({x})"),
            );
        }

        #[test]
        fn ptest_sincos(x in ptest_trig_inputs()) {
            let (s_actual, c_actual) = fastmaths::sincos(x);
            assert_ulp_eq(
                s_actual,
                sin_reference(x),
                PROPTEST_ULP_TOL,
                &format!("sincos sin({x})"),
            );
            assert_ulp_eq(
                c_actual,
                cos_reference(x),
                PROPTEST_ULP_TOL,
                &format!("sincos cos({x})"),
            );
        }

        #[test]
        fn ptest_exp2(x in ptest_exp2_inputs()) {
            let actual = fastmaths::exp2(x);
            let expected = exp2_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("exp2({x})"));
        }

        #[test]
        fn ptest_expm1(x in ptest_expm1_inputs()) {
            let actual = fastmaths::expm1(x);
            let expected = expm1_reference(x);
            assert_ulp_eq(
                actual,
                expected,
                PROPTEST_ULP_TOL,
                &format!("expm1({x})"),
            );
        }

        #[test]
        fn ptest_log2(x in ptest_log2_inputs()) {
            if x.is_finite() && x > 0.0 {
                let actual = fastmaths::log2(x);
                let expected = log2_reference(x);
                assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("log2({x})"));
            }
        }

        #[test]
        fn ptest_log2_roundtrip(x in ptest_roundtrip_pos_inputs()) {
            prop_assume!(x.is_finite() && x > 0.0);
            let y = fastmaths::log2(x);
            prop_assume!(y.is_finite());
            let r = fastmaths::exp2(y);
            prop_assume!(r.is_normal());
            assert_ulp_eq(r, x, COMPOSED_ULP_TOL, &format_case("exp2_log2_roundtrip", x, "compose"));
        }

        #[test]
        fn ptest_log10(x in ptest_log10_inputs()) {
            if x.is_finite() && x > 0.0 {
                let actual = fastmaths::log10(x);
                let expected = log10_reference(x);
                assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("log10({x})"));
            }
        }

        #[cfg(feature = "mpfr")]
        #[test]
        fn ptest_log10_thresholds((x, bucket) in ptest_log10_threshold_inputs()) {
            if x.is_finite() && x > 0.0 {
                let actual = fastmaths::log10(x);
                let expected = log10_reference(x);
                assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format_case("log10", x, bucket));
            }
        }

        #[test]
        fn ptest_log1p(x in ptest_log1p_inputs()) {
            let actual = fastmaths::log1p(x);
            let expected = log1p_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("log1p({x})"));
        }

        #[test]
        fn ptest_tan(x in ptest_tan_inputs()) {
            let actual = fastmaths::tan(x);
            let expected = tan_reference(x);
            assert_ulp_eq(
                actual,
                expected,
                PROPTEST_ULP_TOL,
                &format!("tan({x})"),
            );
        }

        #[test]
        fn ptest_atan(x in ptest_atan_inputs()) {
            let actual = fastmaths::atan(x);
            let expected = atan_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("atan({x})"));
        }

        #[test]
        fn ptest_asin(x in unit_inputs()) {
            let actual = fastmaths::asin(x);
            let expected = asin_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("asin({x})"));
        }

        #[test]
        fn ptest_acos(x in unit_inputs()) {
            let actual = fastmaths::acos(x);
            let expected = acos_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("acos({x})"));
        }

        #[test]
        fn ptest_atan2((y, x) in ptest_atan2_inputs()) {
            let actual = fastmaths::atan2(y, x);
            let expected = atan2_reference(y, x);
            assert_ulp_eq(
                actual,
                expected,
                PROPTEST_ULP_TOL,
                &format_case2("atan2", y, x, "proptest"),
            );
        }

        #[cfg(feature = "mpfr")]
        #[test]
        fn ptest_atan2_thresholds(((y, x), bucket) in ptest_atan2_threshold_inputs()) {
            let actual = fastmaths::atan2(y, x);
            let expected = atan2_reference(y, x);
            assert_ulp_eq(
                actual,
                expected,
                PROPTEST_ULP_TOL,
                &format_case2("atan2", y, x, bucket),
            );
        }

        #[test]
        fn ptest_hypot((x, y) in ptest_hypot_inputs()) {
            let actual = fastmaths::hypot(x, y);
            let expected = hypot_reference(x, y);
            assert_ulp_eq(
                actual,
                expected,
                PROPTEST_ULP_TOL,
                &format_case2("hypot", x, y, "proptest"),
            );
        }

        #[cfg(feature = "mpfr")]
        #[test]
        fn ptest_hypot_thresholds(((x, y), bucket) in ptest_hypot_threshold_inputs()) {
            let actual = fastmaths::hypot(x, y);
            let expected = hypot_reference(x, y);
            assert_ulp_eq(
                actual,
                expected,
                PROPTEST_ULP_TOL,
                &format_case2("hypot", x, y, bucket),
            );
        }

        #[test]
        fn ptest_hypot_sqrt_identity((x, y) in ptest_hypot_similar_inputs()) {
            prop_assume!(x.is_finite() && y.is_finite());
            prop_assume!(x.abs() <= 1.0e150 && y.abs() <= 1.0e150);
            let sum = x * x + y * y;
            prop_assume!(sum.is_finite());
            let expected = fastmaths::sqrt(sum);
            let actual = fastmaths::hypot(x, y);
            assert_ulp_eq(
                actual,
                expected,
                COMPOSED_ULP_TOL,
                &format_case2("hypot_sqrt", x, y, "compose"),
            );
        }

        #[test]
        fn ptest_hypot_scaling_identity((x, y) in ptest_hypot_similar_inputs(), k in -10i32..=10i32) {
            prop_assume!(x.is_finite() && y.is_finite());
            let sx = fastmaths::scalbn(x, k);
            let sy = fastmaths::scalbn(y, k);
            prop_assume!(sx.is_finite() && sy.is_finite());
            let actual = fastmaths::hypot(sx, sy);
            let base = fastmaths::hypot(x, y);
            let expected = fastmaths::scalbn(base, k);
            prop_assume!(actual.is_finite() && expected.is_finite());
            assert_ulp_eq(
                actual,
                expected,
                COMPOSED_ULP_TOL,
                &format_case2("hypot_scaling", sx, sy, "compose"),
            );
        }

        #[test]
        fn ptest_sinh(x in ptest_sinh_inputs()) {
            let actual = fastmaths::sinh(x);
            let expected = sinh_reference(x);
            assert_ulp_eq(
                actual,
                expected,
                PROPTEST_ULP_TOL,
                &format_case("sinh", x, "proptest"),
            );
        }

        #[cfg(feature = "mpfr")]
        #[test]
        fn ptest_sinh_thresholds((x, bucket) in ptest_sinh_threshold_inputs()) {
            let actual = fastmaths::sinh(x);
            let expected = sinh_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format_case("sinh", x, bucket));
        }

        #[test]
        fn ptest_sinh_odd_symmetry(x in ptest_sinh_inputs()) {
            prop_assume!(x.is_finite());
            let a = fastmaths::sinh(x);
            let b = fastmaths::sinh(-x);
            prop_assume!(!a.is_nan() && !b.is_nan());
            assert_eq!(
                b.to_bits(),
                (-a).to_bits(),
                "{}",
                format_case("sinh_odd", x, "property")
            );
        }

        #[test]
        fn ptest_sinh_monotonic_nonneg(x in ptest_sinh_nonneg_inputs()) {
            let x2 = x.next_up();
            prop_assume!(x2.is_finite());
            let s1 = fastmaths::sinh(x);
            let s2 = fastmaths::sinh(x2);
            prop_assume!(!s1.is_nan() && !s2.is_nan());
            assert!(
                s2 >= s1,
                "{}",
                format_case("sinh_monotonic", x, "property")
            );
        }

        #[test]
        fn ptest_sinh_no_premature_overflow(x in ptest_sinh_below_overflow_inputs()) {
            let s = fastmaths::sinh(x);
            assert!(
                s.is_finite(),
                "{}",
                format_case("sinh_no_overflow", x, "property")
            );
        }

        #[test]
        fn ptest_sinh_tiny_exact(x in tiny_signed_below_tiny()) {
            let s = fastmaths::sinh(x);
            assert_eq!(
                s.to_bits(),
                x.to_bits(),
                "{}",
                format_case("sinh_tiny_exact", x, "property")
            );
        }

        #[test]
        fn ptest_cosh(x in ptest_cosh_inputs()) {
            let actual = fastmaths::cosh(x);
            let expected = cosh_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("cosh({x})"));
        }

        #[test]
        fn ptest_tanh(x in ptest_tanh_inputs()) {
            let actual = fastmaths::tanh(x);
            let expected = tanh_reference(x);
            assert_ulp_eq(actual, expected, TANH_ULP_TOL, &format!("tanh({x})"));
        }

        #[test]
        fn ptest_pow((x, y) in ptest_pow_inputs()) {
            let actual = fastmaths::pow(x, y);
            let expected = pow_reference(x, y);
            assert_ulp_eq(
                actual,
                expected,
                PROPTEST_ULP_TOL,
                &format_case2("pow", x, y, "proptest"),
            );
        }

        #[cfg(feature = "mpfr")]
        #[test]
        fn ptest_pow_thresholds(((x, y), bucket) in ptest_pow_threshold_inputs()) {
            let actual = fastmaths::pow(x, y);
            let expected = pow_reference(x, y);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format_case2("pow", x, y, bucket));
        }

        #[test]
        fn ptest_pow_exp_ln_roundtrip((x, y) in (ptest_roundtrip_pos_inputs(), -2.0..2.0_f64)) {
            prop_assume!(x.is_finite() && x > 0.0 && y.is_finite());
            let lx = fastmaths::ln(x);
            prop_assume!(lx.is_finite());
            let t = lx * y;
            prop_assume!(t.is_finite());
            prop_assume!(t.abs() <= 20.0);
            let expected = fastmaths::exp(t);
            prop_assume!(expected.is_normal());
            let actual = fastmaths::pow(x, y);
            prop_assume!(actual.is_finite());
            assert_ulp_eq(
                actual,
                expected,
                COMPOSED_ULP_TOL,
                &format_case2("pow_exp_ln_roundtrip", x, y, "compose"),
            );
        }

        #[test]
        fn ptest_sqrt(x in ptest_sqrt_inputs()) {
            let actual = fastmaths::sqrt(x);
            let expected = sqrt_reference(x);
            assert_bits_eq(actual, expected, &format!("sqrt({x})"));
        }

        #[test]
        fn ptest_cbrt(x in ptest_cbrt_inputs()) {
            let actual = fastmaths::cbrt(x);
            let expected = cbrt_reference(x);
            assert_cbrt(actual, expected, &format!("cbrt({x})"));
        }

        #[test]
        fn ptest_fmod((x, y) in ptest_fmod_inputs()) {
            let actual = fastmaths::fmod(x, y);
            let expected = fmod_reference(x, y);
            assert_bits_eq(actual, expected, &format!("fmod({x},{y})"));
        }

        #[test]
        fn ptest_remainder((x, y) in ptest_remainder_inputs()) {
            let actual = fastmaths::remainder(x, y);
            let expected = remainder_reference(x, y);
            assert_bits_eq(actual, expected, &format!("remainder({x},{y})"));
        }

        #[test]
        fn ptest_asinh(x in ptest_asinh_inputs()) {
            let actual = fastmaths::asinh(x);
            let expected = asinh_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("asinh({x})"));
        }

        #[test]
        fn ptest_acosh(x in ptest_acosh_inputs()) {
            let actual = fastmaths::acosh(x);
            let expected = acosh_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("acosh({x})"));
        }

        #[test]
        fn ptest_atanh(x in ptest_atanh_inputs()) {
            let actual = fastmaths::atanh(x);
            let expected = atanh_reference(x);
            assert_ulp_eq(actual, expected, ATANH_ULP_TOL, &format!("atanh({x})"));
        }

        #[cfg(feature = "mpfr")]
        #[test]
        fn ptest_erf(x in ptest_erf_inputs()) {
            let actual = fastmaths::erf(x);
            let expected = erf_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("erf({x})"));
        }

        #[cfg(feature = "mpfr")]
        #[test]
        fn ptest_erfc(x in ptest_erf_inputs()) {
            let actual = fastmaths::erfc(x);
            let expected = erfc_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("erfc({x})"));
        }

        #[test]
        fn ptest_exp10(x in ptest_exp10_inputs()) {
            let actual = fastmaths::exp10(x);
            let expected = exp10_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("exp10({x})"));
        }

        #[cfg(feature = "mpfr")]
        #[test]
        fn ptest_lgamma(x in gamma_inputs()) {
            prop_assume!(!(x <= 0.0 && x == x.trunc()));
            let actual = fastmaths::lgamma(x);
            let expected = lgamma_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("lgamma({x})"));
        }

        #[cfg(feature = "mpfr")]
        #[test]
        fn ptest_lgamma_large(x in prop_oneof![
            4 => normal_pos_f64_with_exp(8, 1000),
            1 => around(2.556_348_163_871_691e305, 128),
        ]) {
            let actual = fastmaths::lgamma(x);
            let expected = lgamma_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("lgamma_large({x})"));
        }

        #[cfg(feature = "mpfr")]
        #[test]
        fn ptest_tgamma(x in gamma_inputs()) {
            prop_assume!(!(x <= 0.0 && x == x.trunc()));
            let actual = fastmaths::tgamma(x);
            let expected = tgamma_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("tgamma({x})"));
        }

        #[test]
        fn ptest_logb(x in ptest_logb_inputs()) {
            if x != 0.0 {
                let actual = fastmaths::logb(x);
                let expected = logb_reference(x);
                assert_bits_eq(actual, expected, &format!("logb({x})"));
            }
        }

        #[test]
        fn ptest_ilogb(x in ptest_logb_inputs()) {
            if x != 0.0 {
                let actual = fastmaths::ilogb(x);
                let expected = ilogb_reference(x);
                assert_eq!(actual, expected, "ilogb({x}) expected {expected}, got {actual}");
            }
        }

        #[test]
        fn ptest_modf(x in ptest_rounding_inputs()) {
            let (frac, int) = fastmaths::modf(x);
            let (frac_e, int_e) = modf_reference(x);
            assert_bits_eq(frac, frac_e, &format!("modf frac({x})"));
            assert_bits_eq(int, int_e, &format!("modf int({x})"));
        }

        #[test]
        fn ptest_floor(x in ptest_rounding_inputs()) {
            let actual = fastmaths::floor(x);
            let expected = floor_reference(x);
            assert_bits_eq(actual, expected, &format!("floor({x})"));
        }

        #[test]
        fn ptest_ceil(x in ptest_rounding_inputs()) {
            let actual = fastmaths::ceil(x);
            let expected = ceil_reference(x);
            assert_bits_eq(actual, expected, &format!("ceil({x})"));
        }

        #[test]
        fn ptest_trunc(x in ptest_rounding_inputs()) {
            let actual = fastmaths::trunc(x);
            let expected = trunc_reference(x);
            assert_bits_eq(actual, expected, &format!("trunc({x})"));
        }

        #[test]
        fn ptest_round(x in ptest_rounding_inputs()) {
            let actual = fastmaths::round(x);
            let expected = round_reference(x);
            assert_bits_eq(actual, expected, &format!("round({x})"));
        }

        #[test]
        fn ptest_rint(x in ptest_rounding_inputs()) {
            let actual = fastmaths::rint(x);
            let expected = rint_reference(x);
            assert_bits_eq(actual, expected, &format!("rint({x})"));
        }

        #[test]
        fn ptest_nearbyint(x in ptest_rounding_inputs()) {
            let actual = fastmaths::nearbyint(x);
            let expected = nearbyint_reference(x);
            assert_bits_eq(actual, expected, &format!("nearbyint({x})"));
        }

        #[test]
        fn ptest_lrint(x in ptest_rounding_inputs()) {
            let actual = fastmaths::lrint(x);
            let expected = lrint_reference(x);
            assert_eq!(actual, expected, "lrint({x})");
        }

        #[test]
        fn ptest_llrint(x in ptest_rounding_inputs()) {
            let actual = fastmaths::llrint(x);
            let expected = llrint_reference(x);
            assert_eq!(actual, expected, "llrint({x})");
        }

        #[test]
        fn ptest_lround(x in ptest_rounding_inputs()) {
            let actual = fastmaths::lround(x);
            let expected = lround_reference(x);
            assert_eq!(actual, expected, "lround({x})");
        }

        #[test]
        fn ptest_llround(x in ptest_rounding_inputs()) {
            let actual = fastmaths::llround(x);
            let expected = llround_reference(x);
            assert_eq!(actual, expected, "llround({x})");
        }

        #[test]
        fn ptest_fma((x, y, z) in ptest_fma_inputs()) {
            let actual = fastmaths::fma(x, y, z);
            let expected = fma_reference(x, y, z);
            assert_bits_eq(actual, expected, &format!("fma({x},{y},{z})"));
        }

        #[test]
        fn ptest_frexp(x in frexp_inputs()) {
            let (m_a, e_a) = fastmaths::frexp(x);
            let (m_e, e_e) = frexp_reference(x);
            assert_bits_eq(m_a, m_e, &format!("frexp({x}) mantissa"));
            assert_eq!(e_a, e_e, "frexp({x}) exponent");
        }

        #[test]
        fn ptest_scalbn(x in scalbn_x_inputs(), n in scalbn_n_inputs()) {
            let actual = fastmaths::scalbn(x, n);
            let expected = scalbn_reference(x, n);
            assert_bits_eq(actual, expected, &format!("scalbn({x},{n})"));
        }

        #[test]
        fn ptest_scalbln(x in scalbn_x_inputs(), n in scalbln_n_inputs()) {
            let actual = fastmaths::scalbln(x, n);
            let expected = scalbln_reference(x, n);
            assert_bits_eq(actual, expected, &format!("scalbln({x},{n})"));
        }

        #[test]
        fn ptest_remquo((x, y) in ptest_remquo_inputs()) {
            prop_assume!(y != 0.0);
            let (actual_r, actual_q) = fastmaths::remquo(x, y);
            let (expected_r, expected_q) = remquo_reference(x, y);
            assert_bits_eq(actual_r, expected_r, &format!("remquo({x},{y})"));
            assert_eq!(actual_q, expected_q, "remquo({x},{y}) quotient");
        }

        #[test]
        fn ptest_fdim((x, y) in ptest_fdim_inputs()) {
            let actual = fastmaths::fdim(x, y);
            let expected = fdim_reference(x, y);
            assert_bits_eq(actual, expected, &format!("fdim({x},{y})"));
        }

        #[test]
        fn ptest_fmax((x, y) in ptest_fdim_inputs()) {
            let actual = fastmaths::fmax(x, y);
            let expected = fmax_reference(x, y);
            assert_bits_eq(actual, expected, &format!("fmax({x},{y})"));
        }

        #[test]
        fn ptest_fmin((x, y) in ptest_fdim_inputs()) {
            let actual = fastmaths::fmin(x, y);
            let expected = fmin_reference(x, y);
            assert_bits_eq(actual, expected, &format!("fmin({x},{y})"));
        }

        #[test]
        fn ptest_ldexp((x, n) in (scalbn_x_inputs(), scalbn_n_inputs())) {
            let actual = fastmaths::ldexp(x, n);
            let expected = ldexp_reference(x, n);
            assert_bits_eq(actual, expected, &format!("ldexp({x},{n})"));
        }

        #[test]
        fn ptest_copysign_fabs((x, y) in (wide_signed_inputs(), wide_signed_inputs())) {
            let cs = fastmaths::copysign(x, y);
            let expected_cs = f64::from_bits((x.to_bits() & !(1u64 << 63)) | (y.to_bits() & (1u64 << 63)));
            assert_eq!(cs.to_bits(), expected_cs.to_bits(), "copysign({x},{y})");
            let fa = fastmaths::fabs(x);
            let expected_fa = f64::from_bits(x.to_bits() & !(1u64 << 63));
            assert_eq!(fa.to_bits(), expected_fa.to_bits(), "fabs({x})");
        }

        #[test]
        fn ptest_classify(x in wide_signed_inputs()) {
            assert_eq!(fastmaths::signbit(x), (x.to_bits() >> 63) != 0);
            assert_eq!(fastmaths::isnan(x), x.is_nan());
            assert_eq!(fastmaths::isinf(x), x.is_infinite());
            assert_eq!(fastmaths::isfinite(x), x.is_finite());
            let cls = fastmaths::fpclassify(x);
            let expected = if x.is_nan() {
                fastmaths::FP_NAN
            } else if x.is_infinite() {
                fastmaths::FP_INFINITE
            } else if x == 0.0 {
                fastmaths::FP_ZERO
            } else if x.is_subnormal() {
                fastmaths::FP_SUBNORMAL
            } else {
                fastmaths::FP_NORMAL
            };
            assert_eq!(cls, expected, "fpclassify({x})");
        }

        #[test]
        fn ptest_nextafter((x, y) in ptest_nextafter_inputs()) {
            let actual = fastmaths::nextafter(x, y);
            let expected = nextafter_reference(x, y);
            if actual.is_nan() {
                assert!(expected.is_nan(), "nextafter expected NaN");
            } else {
                assert_eq!(
                    actual.to_bits(),
                    expected.to_bits(),
                    "nextafter({x},{y}) expected {expected}, got {actual}"
                );
            }
        }
    }
}
