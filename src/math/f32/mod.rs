//! Single-precision (`f32`) math routines matching glibc `*f` semantics.
//!
//! Mirrors the crate's `f64` API (`fastmaths::f32::exp`, `fastmaths::f32::ln`,
//! `fastmaths::f32::sin`, `fastmaths::f32::lgamma_r`, `fastmaths::f32::j0`, …)
//! with `< 1.0 ULP` accuracy (bit-exact for exact and correctly-rounded
//! routines), full IEEE 754 directed-rounding support, and glibc exception-flag
//! parity across Linux, macOS, and `wasm32`.

mod classify;
mod elem;
mod remainder;
mod rounding;
mod scaling;
mod special;
mod sqrt_fma;
#[cfg(test)]
mod tests;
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
