# fastmaths

Fast, accurate `f64` math for `no_std` Rust: a self-contained replacement for
the C library's `libm` (it never calls the system `libm`) that aims to match
glibc's behaviour (NaNs, signed zeros, infinities, subnormals, huge
arguments, rounding modes, exception flags) and to be as fast or faster.

## Functions

The names follow C's `libm`, except that the natural logarithm (C's `log`)
is `ln`. Out parameters are returned: `frexp(x) -> (mantissa, exponent)`,
`modf(x) -> (fractional, integral)`, `remquo(x, y) -> (remainder, quotient
bits)`, `sincos(x) -> (sin, cos)`.

- **Exponential:** `exp`, `exp2`, `exp10`, `expm1`
- **Logarithmic:** `ln`, `log2`, `log10`, `log1p`
- **Trigonometric:** `sin`, `cos`, `tan`, `sincos`, `asin`, `acos`, `atan`, `atan2`
- **Hyperbolic:** `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh`
- **Power and root:** `pow`, `sqrt`, `cbrt`, `hypot`
- **Special:** `erf`, `erfc`, `lgamma`, `tgamma`
- **Rounding:** `floor`, `ceil`, `trunc`, `round`, `rint`, `nearbyint`,
  `lrint`, `llrint`, `lround`, `llround`
- **Remainders:** `fmod`, `remainder`, `remquo`
- **Scaling and decomposition:** `frexp`, `ldexp`, `scalbn`, `scalbln`,
  `logb`, `ilogb`, `modf`
- **Other:** `fma`, `fdim`, `fmax`, `fmin`, `nextafter`, `copysign`, `fabs`
- **Classification:** `fpclassify` (with `FP_NAN`, `FP_INFINITE`, `FP_ZERO`,
  `FP_SUBNORMAL`, `FP_NORMAL`), `isfinite`, `isinf`, `isnan`, `signbit`

## Accuracy

Measured against MPFR (true error in ULP):

- **Round-to-nearest:** every function within 1 ULP, most within about 0.5.
  `cbrt`, `sqrt` and `fma` are correctly rounded; the rounding, scaling,
  remainder, min/max and classification functions are exact.
- **Directed rounding modes:** most functions within 1 ULP. Those built on
  `exp` (`exp`, `exp2`, `exp10`, `pow`, `sinh`, `cosh`, `tgamma`) reach about
  1.015 ULP, and `ln`/`log2`/`log10`/`log1p`/`asinh`/`acosh`/`atanh` about
  1.005 (glibc: up to 1.2 and 2.9). `sin`/`cos`/`tan` round to nearest in
  every mode, as glibc's do (within 0.6 ULP). The exact functions stay
  exact, and overflow and underflow round as the mode says.

Results may differ from glibc's where they are closer to the exact value.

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
- `mpfr`: test-only; makes the test suite use MPFR reference values (needs
  GMP/MPFR to build, through `rug`). Not for use as a dependency feature.

## Testing

```bash
cargo test --release --features mpfr          # MPFR references
cargo test --release --features mpfr,soft-fma # the non-FMA paths
cargo test                                    # system-libm references
scripts/run_mpfr_proptest_loop.sh 50          # repeated proptest runs
```

The MPFR-based tests (unit, property-based and worst-case inputs from
CORE-MATH's lists, in all four rounding modes) cover the transcendental
functions; the exact functions are compared bit for bit with exact
references. Comparisons with glibc (results and exception flags) are
opt-in: `FASTMATHS_GLIBC_TEST=1 FASTMATHS_GLIBC_DIST=1
FASTMATHS_GLIBC_LIBM=/usr/lib/x86_64-linux-gnu/libm.so.6 cargo test --release
--features mpfr glibc`.

## Performance

Benchmark against the system glibc (both called through function pointers,
glibc loaded with dlopen):

```bash
RUSTFLAGS="-C target-cpu=native" taskset -c 2 cargo bench --bench vs_glibc
```

Results depend on the machine and toolchain; run them locally. The
per-function Criterion benches (`cargo bench --bench bench_exp`, ...) take
the libm to compare against from `FASTMATHS_GLIBC_LIBM` (e.g. one built with
`./build_libm.sh`).

## License

Licensed under the [MIT License](LICENSE).
