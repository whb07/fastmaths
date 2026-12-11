//! Fast, accurate `f64`, `f32`, and optional extended-precision (`f80`/`f128`)
//! math for `no_std`: a self-contained replacement for the C library's `libm`
//! (it never calls the system `libm`), aiming at glibc's behaviour (NaNs,
//! signed zeros, infinities, subnormals, huge arguments, rounding modes,
//! exception flags) and speed.
//!
//! The root module provides `f64` routines mirroring C's `libm` names (`exp`,
//! `sin`, `pow`, `fma`, `j0`, `lgamma_r`, `frexp`, `fpclassify`, ...) except
//! that C's natural logarithm `log` is [`ln`]. Out parameters become return
//! values: `frexp(x)` returns `(mantissa, exponent)`, `modf(x)` `(fractional,
//! integral)`, `remquo(x, y)` `(remainder, quotient bits)`, `sincos(x)`
//! `(sin, cos)`, `lgamma_r(x)` `(ln|Gamma(x)|, signgam)`.
//!
//! Single-precision (`f32`) routines live under [`mod@f32`] mirroring the `f64`
//! surface. Opt-in 80-bit x87 extended precision (`f80` feature) and IEEE 754
//! `binary128` (`f128` feature) live under `fastmaths::f80` and `fastmaths::f128`.
//!
//! The MPFR tests target error below 1 ULP in all four rounding modes across
//! all routines. The exact operations and correctly rounded functions
//! (including `sqrt`, `cbrt`, `fma`, and `sin`, `cos`, `tan`, `sincos` in the
//! directed rounding modes) are checked bit for bit.
//!
//! Features: `soft-fma` forces the software (non-FMA) code paths; `f80` enables
//! 80-bit x87 extended precision (`F80` / `LongDouble`); `f128` enables IEEE 754
//! `binary128` (`F128`); `mpfr` is for the test suite only (MPFR reference values).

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
    any(target_os = "linux", target_os = "macos"),
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
#[path = "../tests/support/rounding.rs"]
mod test_rounding;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod worst_cases;

pub use self::math::*;
