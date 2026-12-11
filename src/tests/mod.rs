//! Crate-level test suite: shared assertions, constants, and test submodules.

#[cfg(feature = "mpfr")]
mod boundaries;
#[cfg(not(target_family = "wasm"))]
mod glibc;
mod inputs;
mod proptests;
mod references;
#[cfg(all(
    any(target_os = "linux", target_os = "macos"),
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
mod rounding;
mod unit;

use crate as fastmaths;
#[cfg(feature = "mpfr")]
use crate::mpfr::{PREC as MPFR_PREC, Reference};
#[cfg(all(
    any(target_os = "linux", target_os = "macos"),
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
use crate::test_rounding::*;
#[cfg(feature = "mpfr")]
use rug::{Float, float::Round};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, FRAC_PI_6, PI, TAU};
use std::format;
use std::string::String;
use std::vec;
use std::vec::Vec;

use self::inputs::*;
use self::references::*;

#[cfg(feature = "mpfr")]
type ApproxRef = Reference;
#[cfg(not(feature = "mpfr"))]
type ApproxRef = f64;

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
// glibc's cosh is up to ~2.1 ULP off (e.g. 1.9 ULP at 710.4758600739369,
// next to overflow), so without MPFR its result can be 3 steps away.
#[cfg(feature = "mpfr")]
const COSH_ULP_TOL: f64 = 1.0;
#[cfg(not(feature = "mpfr"))]
const COSH_ULP_TOL: f64 = 3.0;
#[cfg(feature = "mpfr")]
const TANH_ULP_TOL: f64 = 1.0;
#[cfg(not(feature = "mpfr"))]
const TANH_ULP_TOL: f64 = 3.0;
#[cfg(feature = "mpfr")]
const ATANH_ULP_TOL: f64 = 1.0;
#[cfg(not(feature = "mpfr"))]
const ATANH_ULP_TOL: f64 = 2.0;
// Apple's libSystem tan can be up to ~2 ULP off on large arguments; keep
// MPFR and non-macOS references at 1.0 ULP.
#[cfg(all(not(feature = "mpfr"), target_os = "macos"))]
const TAN_ULP_TOL: f64 = 3.0;
#[cfg(not(all(not(feature = "mpfr"), target_os = "macos")))]
const TAN_ULP_TOL: f64 = 1.0;
const ROUNDTRIP_EXP_MIN_ABS: f64 = 0.5;
const EXP_OVERFLOW: f64 = 709.782_712_893_384;
const SINH_OVERFLOW: f64 = 710.475_860_073_943_9;

/// Functions correctly rounded in the directed rounding modes, whose
/// directed-mode results the tests compare bit for bit.
#[cfg(all(
    feature = "mpfr",
    any(target_os = "linux", target_os = "macos"),
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
const CR_DIRECTED: &[&str] = &[
    "sqrt",
    "cbrt",
    "sin",
    "cos",
    "tan",
    "sincos.sin",
    "sincos.cos",
];

#[cfg(all(
    feature = "mpfr",
    any(target_os = "linux", target_os = "macos"),
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
const MPFR_MODES: [(i32, Round); 4] = [
    (FE_TONEAREST, Round::Nearest),
    (FE_DOWNWARD, Round::Down),
    (FE_UPWARD, Round::Up),
    (FE_TOWARDZERO, Round::Zero),
];

/// sin, cos, tan and the halves of sincos, by name.
type Named = (&'static str, fn(f64) -> f64);
const TRIG_FNS: [Named; 5] = [
    ("sin", fastmaths::sin),
    ("cos", fastmaths::cos),
    ("tan", fastmaths::tan),
    ("sincos.sin", |x| fastmaths::sincos(x).0),
    ("sincos.cos", |x| fastmaths::sincos(x).1),
];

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
