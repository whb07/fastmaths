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
