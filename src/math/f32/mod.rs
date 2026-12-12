//! Single-precision (`f32`) math routines matching glibc `*f` semantics.
//!
//! Mirrors the crate's `f64` API (`fastmaths::f32::exp`, `fastmaths::f32::ln`,
//! `fastmaths::f32::sin`, `fastmaths::f32::lgamma_r`, `fastmaths::f32::j0`, …)
//! with full IEEE 754 directed-rounding support and glibc exception-flag
//! parity across Linux, macOS, and `wasm32`.
//!
//! Accuracy: every unary function (`exp`, `exp2`, `exp10`, `expm1`, `ln`,
//! `log2`, `log10`, `log1p`, `sin`, `cos`, `tan`, `sincos`, `asin`, `acos`,
//! `atan`, `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh`, `erf`, `erfc`,
//! `lgamma`, `lgamma_r`, `tgamma`, `j0`, `j1`, `y0`, `y1`, `cbrt`, `sqrt`) is
//! correctly rounded in all four rounding modes, as are `hypot` and `fma`,
//! and the exact operations are bit-exact. `pow`, `atan2`, `jn`, and `yn`
//! are below 1 ULP: `pow` is correctly rounded outside a few subnormal and
//! extreme-exponent cases, the others except, rarely, when the binary64
//! result is within two ulps of an `f32` rounding boundary.

/// Sign bit of an `f32`.
const SIGN_BIT: u32 = 0x8000_0000;
/// Exponent field of an `f32` (the bit pattern of `+inf`).
const EXP_MASK: u32 = 0x7f80_0000;
/// Fraction field of an `f32`.
const MANT_MASK: u32 = 0x007f_ffff;

mod classify;
mod elem;
mod hard_cases;
mod kernel_data;
mod kernels;
mod remainder;
mod rounding;
mod scaling;
mod special;
mod sqrt_fma;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests_cr;
mod utils;

pub use classify::{
    FP_INFINITE, FP_NAN, FP_NORMAL, FP_SUBNORMAL, FP_ZERO, copysign, fabs, fdim, fmax, fmin,
    fpclassify, isfinite, isinf, isnan, nextafter, signbit,
};
pub use elem::{
    acos, acosh, asin, asinh, atan, atan2, atanh, cos, cosh, exp, exp2, exp10, expm1, ln, log1p,
    log2, log10, pow, sin, sincos, sinh, tan, tanh,
};
pub use remainder::{fmod, remainder, remquo};
pub use rounding::{ceil, floor, llrint, llround, lrint, lround, nearbyint, rint, round, trunc};
pub use scaling::{FP_ILOGB0, FP_ILOGBNAN, frexp, ilogb, ldexp, logb, modf, scalbln, scalbn};
pub use special::{erf, erfc, j0, j1, jn, lgamma, lgamma_r, tgamma, y0, y1, yn};
pub use sqrt_fma::{cbrt, fma, hypot, sqrt};
