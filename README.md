# fastmaths

Fast, accurate `f64`, `f32`, and optional extended-precision (`f80`/`f128`)
math for `no_std` Rust: a self-contained replacement for the C library's `libm`
(it never calls the system `libm`) that aims to match glibc's behaviour (NaNs,
signed zeros, infinities, subnormals, huge arguments, rounding modes, exception
flags) and to be as fast or faster.

## Functions

The root module exports `f64` routines, [`fastmaths::f32`] mirrors the full
surface in single precision, and optional `f80` / `f128` features provide
`fastmaths::f80` (80-bit x87 extended `F80` / `LongDouble`) and `fastmaths::f128`
(IEEE 754 `binary128` `F128`).

The names follow C's `libm`, except that the natural logarithm (C's `log`)
is `ln`. Out parameters are returned: `frexp(x) -> (mantissa, exponent)`,
`modf(x) -> (fractional, integral)`, `remquo(x, y) -> (remainder, quotient
bits)`, `sincos(x) -> (sin, cos)`, `lgamma_r(x) -> (ln|Gamma(x)|, signgam)`.

- **Exponential:** `exp`, `exp2`, `exp10`, `expm1`
- **Logarithmic:** `ln`, `log2`, `log10`, `log1p`
- **Trigonometric:** `sin`, `cos`, `tan`, `sincos`, `asin`, `acos`, `atan`, `atan2`
- **Hyperbolic:** `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh`
- **Power and root:** `pow`, `sqrt`, `cbrt`, `hypot`
- **Special:** `erf`, `erfc`, `lgamma`, `lgamma_r`, `tgamma`,
  `j0`, `j1`, `jn`, `y0`, `y1`, `yn`
- **Rounding:** `floor`, `ceil`, `trunc`, `round`, `rint`, `nearbyint`,
  `lrint`, `llrint`, `lround`, `llround`
- **Remainders:** `fmod`, `remainder`, `remquo`
- **Scaling and decomposition:** `frexp`, `ldexp`, `scalbn`, `scalbln`,
  `logb`, `ilogb` (with `FP_ILOGB0`, `FP_ILOGBNAN`), `modf`
- **Other:** `fma`, `fdim`, `fmax`, `fmin`, `nextafter`, `copysign`, `fabs`
- **Classification:** `fpclassify` (with `FP_NAN`, `FP_INFINITE`, `FP_ZERO`,
  `FP_SUBNORMAL`, `FP_NORMAL`), `isfinite`, `isinf`, `isnan`, `signbit`

## Accuracy

The accuracy tests measure error against MPFR in units of the spacing at the
mathematical result, including subnormal spacing. The target is strictly below
1 ULP for finite results in all four rounding modes across all routines.

`sqrt`, `cbrt`, and `fma` target correct rounding; so do `sin`, `cos`, `tan`,
and `sincos` in the directed rounding modes (a double-double evaluation with
Ziv's rounding test and a triple-double fallback; in round-to-nearest they
stay within about 0.501 ULP). The Bessel functions `j0`, `j1`, `y0`, `y1`
evaluate in double-double with an error bound and Ziv's test (falling back to
extended-precision series), so they are correctly rounded except in rare hard
cases, with full relative accuracy next to their zeros; `jn` and `yn` carry
the error bounds through their recurrences.

The `f32` functions are correctly rounded in all four rounding modes except
`atan2`, `jn`, and `yn` (below 1 ULP; `pow` is correctly rounded outside a
few subnormal and extreme-exponent cases): each is evaluated in `f64`, by a
fast kernel with a known error bound where there is one, and when that
result falls within the bound of an `f32` rounding boundary, the answer
comes from the `f64` routine and an MPFR-generated table of the hard cases
(checked over all 2^32 inputs in every mode, with and without hardware FMA,
by `tests/exhaustive_f32.rs`). Like glibc, `sin`,
`cos`, `tan` and `sincos` of tiny arguments return `x` (or 1) without raising
INEXACT in round-to-nearest, in both precisions. Tests for these functions
and the exact operations compare result bits, including the sign of zero.
Range tests also check overflow, underflow, and exception flags.

Results may differ from glibc's where they are closer to the exact value.
Intentional API/edge differences from glibc: `fmax`/`fmin` order `+0.0 > -0.0`
(unlike x86_64 `maxsd`/`minsd`), `isinf` returns `bool`, `lrint`/`lround`
always return `i64`, and `lgamma` returns only the magnitude while `lgamma_r`
returns `(ln|Gamma(x)|, signgam)` instead of mutating a global `signgam`.

## C `errno`

fastmaths is `no_std` and never touches C's `errno`. It raises the IEEE
exception flags and honors the rounding mode itself (on x86_64 and aarch64,
Linux and macOS), so a C-ABI `libm` built on it needs no rounding-mode or flag
wrappers, only an `errno` post-check where `math_errhandling & MATH_ERRNO`
requires one:

- `EDOM`: a non-NaN argument gave a NaN result (`FE_INVALID` was raised).
- `ERANGE`: finite arguments gave an infinite result (pole, `FE_DIVBYZERO`;
  or overflow, `FE_OVERFLOW`), or a zero or subnormal result with
  `FE_UNDERFLOW` raised.

## Usage

```toml
[dependencies]
fastmaths = "0.1.0"
```

```rust
let y = fastmaths::exp(2.0);
let (s, c) = fastmaths::sincos(0.5);
```

### Features

- `soft-fma`: always use the software (non-FMA) code paths. By default
  hardware FMA is used where the target guarantees it (aarch64, or x86 built
  with the `fma` target feature) and otherwise detected at run time, so a
  generic x86-64 build runs on CPUs without FMA.
- `f80`: enables 80-bit x87 extended precision (`fastmaths::f80`, `F80` /
  `LongDouble`) using pure-Rust `no_std` software arithmetic.
- `f128`: enables IEEE 754 `binary128` (`fastmaths::f128`, `F128`) using
  pure-Rust `no_std` software arithmetic.
- `mpfr`: test-only; makes the test suite use MPFR reference values (`rug` is
  a dev-only dependency and is never linked into the library itself).

## Testing

```bash
cargo test --release --features mpfr          # MPFR references
cargo test --release --features mpfr,soft-fma # the non-FMA paths
cargo test                                    # system-libm references
scripts/run_mpfr_proptest_loop.sh 50          # repeated proptest runs
```

The test suite includes CORE-MATH hard cases, property tests, and generated
inputs on either side of output rounding boundaries. For example, the
`atan2` tests use continued fractions to construct integer argument pairs
whose angle nearly equals a binary64 value. The MPFR oracle retains the
direction of its own rounding when checking a strict boundary. The public
scaling functions are also tested in optimized callers with a known sign.

Run the opt-in glibc result and exception-flag comparisons with
`FASTMATHS_GLIBC_TEST=1 FASTMATHS_GLIBC_DIST=1
FASTMATHS_GLIBC_LIBM=/usr/lib/x86_64-linux-gnu/libm.so.6 cargo test --release
--features mpfr glibc`.
An enabled comparison fails if the selected library cannot be loaded.

## Performance

Benchmark against the system glibc (both called through function pointers,
glibc loaded with dlopen):

```bash
taskset -c 2 cargo bench --bench vs_glibc
```

The harness alternates implementation order and reports median throughput
and latency, with the interquartile range of paired fastmaths/glibc ratios.
It covers the `f64` functions, `lgamma_r`, the Bessel functions, the `f32`
family and, with `--features f128` on AArch64 Linux, `fastmaths::f128`
against glibc's binary128 `long double` functions. Set
`FASTMATHS_BENCH_RANGES=1` to include huge trig arguments,
gamma reflection, the asymptotic Bessel range, subnormal norms, `sin`/`cos`/
`tan` in a directed rounding mode, and an `atan2` workload in each rounding
mode.

Results depend on the machine and toolchain; run them locally. The
per-function Criterion benches (`cargo bench --bench bench_exp`, ...) take
the libm to compare against from `FASTMATHS_GLIBC_LIBM` (e.g. one built with
`./build_libm.sh`).

## License

Licensed under the [MIT License](LICENSE). Third-party attributions and
notices for permissively licensed upstream algorithms and test vectors are
recorded in [THIRD_PARTY_NOTICES](THIRD_PARTY_NOTICES).
