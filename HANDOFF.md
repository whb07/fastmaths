# fastmaths handoff

`AGENTS.md` sets the targets for this self-contained `no_std` library. Preserve glibc edge behavior, aim for less than 1 ULP against the true MPFR value, and measure performance through the shared benchmark harness. Check the IEEE exception flags alongside returned values. Preserve the tested `fmax(+0, -0)` and signed-zero `remainder` behavior.

The numerical review starts at `75dcfa8`.

## Completed work

- `ab495cf` landed the in-progress exp reduction, logarithm, trig, inverse hyperbolic, and hypot fixes. It also tightened the directed MPFR tests.
- `44773a7` and `9776028` added a double-double rounding check and a 128- or 192-bit fixed-point fallback for directed `exp`, `exp2`, and `exp10`. The round-to-nearest paths retain the short table polynomial. The tests enforce a 1 ULP directed bound and compare exact bits near the normal, subnormal, and overflow boundaries.
- `d1324e2` shortened tangent reduction with FMA, accelerated table indexing, and removed the second division from the small cotangent correction. The 0.6 ULP directed bound remains in the tests.
- `483a298` simplified the Stirling correction in `lgamma` and kept the accurate fallback with an expanded error bound. `e4a9373` eliminated an unnecessary compensated subtraction from the shared `asin`/`acos` table path.
- Exact `exp10(0..=22)`, `log10(10^k)`, binary64 cube roots, and representable dyadic powers now use exact paths that avoid spurious `INEXACT`. The `log10` tests replay a regression seed for the normalized subnormal at `2^-1023`. The `pow` identities preserve signaling-NaN behavior.
- `962c58d` replaced the library's `black_box` flag triggers with volatile operations. `2908630` applied the sign of `sinh` before rounding and selected the proper directed results for tiny `sinh` and `cosh` inputs.
- `b1e0fa8` made `vs_glibc` honor `FASTMATHS_GLIBC_LIBM`. The benchmark uses `dlopen` so Rust's bundled `cbrt` cannot substitute for glibc's.
- `9a1e9a4` moved ordinary `pow` arguments to a short bit-based check. `802b5d8` enabled its FMA kernel on AArch64. `9540138` and `85e7dc5` shortened the `hypot` compensation and used integer ordering in the software path.
- `9827d12` corrected an AArch64 FMA residual that LLVM had lowered to an independently rounded negated multiply. The resulting `lgamma` error reached 10.95 ULP in a directed mode. Its regression checks all four modes.
- `53db116` and `8c7fc8a` round signed inverse trigonometric results with their sign applied and round the affected constant results in the active mode. `asin` also selects the directed neighbor for tiny nonzero arguments.
- `975fed4` and `097da95` replaced inaccurate non-MPFR test references for `sinh` near overflow and `log10` near one. Each compensated reference stayed within one step of MPFR in a 250,000-input survey.
- `7222f91` shares the argument reduction for `exp(x)` and `exp(-x)` in `sinh` and `cosh`. The `cosh` path below 0.5 uses a compensated reciprocal to preserve monotonicity near 1.
- `e466c58` uses a double-double interval and 128- or 192-bit fixed-point fallback in the directed `sinh` and `cosh` paths. The tests enforce a 1 ULP bound against the true result in those modes.
- `14be714` uses the same fixed-point arithmetic for directed `ln`, `log2`, and `log10`. The round-to-nearest paths keep their existing approximations. The directed regression bounds are now 1 ULP.
- `fc253c5` extends the directed-rounding interval to `log1p`. The fallback keeps the residual of `1 + x`, including when the sum rounds to 1. The ordinary path recovers that residual with two subtractions.
- `33588d6` applies the sign before rounding `atanh` and uses the fixed-point logarithms near a directed boundary.
- `6d1c267` rounds the signed reflection result of `tgamma` directly to the subnormal grid and raises `UNDERFLOW` and `INEXACT` for those inexact results.
- `8d21366` uses fixed-point logarithm and exponential intervals for `pow` near directed rounding boundaries. A mode probe before argument reduction lets the round-to-nearest path skip the reduction correction.
- `2a32e32` preserves `pow` overflow flags when the result saturates to a finite value. The scaled exponential also raises underflow when it rounds directly to the subnormal grid, where the final scaling is exact.
- `7b134d9` rounds `tgamma(0.5)` in the active mode and raises `INEXACT`.
- `f6f64cd` uses a wider double-double interval for directed `tgamma`. When that interval crosses a representable value, the 192-bit fallback uses the gamma recurrence to shift to a positive argument and evaluates the logarithm with Stirling's series. The tests now enforce a 1 ULP bound. [NIST DLMF, Stirling series and error bounds](https://dlmf.nist.gov/5.11)
- `90d01b5` rounds a hard subnormal `erfc` result at run time, correcting the downward and toward-zero results with software FMA.
- `8be7f4c` evaluates the small cross terms in the software-FMA `erfc` asymptotic polynomial with separate products and sums. An interval check calls the fully fused kernel near a rounding boundary.
- `b1418c0` uses masked significand splits for the products in the fast `erf` and `erfc` polynomials. The existing rounding interval covers the added roundoff.
- `fd5ee9c` delays the power-of-two scaling in the fast `erfc` path. The low terms had raised underflow for some normal results near `x = 25.85`. The regression tests cover the affected inputs, the transitions between the asymptotic kernels, and the subnormal range.
- `3d23201` checks for exact `hypot` results in the large and tiny scaling paths before any rounding-sensitive arithmetic. `cf86bd4` checks the sum of squares modulo 4095 before computing an integer square root.
- `637610d` shortens software-FMA `asin` and `acos` with masked product splitting and a compensated square-root residual.
- `e95f08f` checks the approximation's error interval for directed `asin` and `acos`. When the interval crosses a rounding boundary, a fixed-point evaluation of the half-angle formula and arcsine series resolves the result. The round-to-nearest path retains the double-double approximation.
- `2ee1209` reduces software-FMA `log1p` directly on the input grid when the rounded sum `1 + x` is in [1/2, 2) and |x| is at least 2^-4. It avoids the division used to recover the low part of the sum. The extra read-only table occupies 14 KiB in builds that include the software path.
- `cedcf45` shares the exponential table with `erfc`, replacing two table products with one compensated lookup. `3256570` centers the fast asymptotic polynomial in each interval of 1/x². Only its first three coefficients need double-double evaluation. The interval selection compares x to the reciprocals of the original boundaries and is independent of the rounded reciprocal.
- `cc6a598` fuses the linear term of the shared inverse-trig polynomial and recovers its rounding error with a second FMA. `bdb865a` applies the sign of the small-argument `acos` correction before evaluating the compensated product.
- `1a9f727` starts the portable square root from a compile-time table of secants and updates the integer residual without repeated wide squares. `83f0e59` uses the stable WebAssembly SIMD square-root intrinsic when `simd128` is enabled and exercises it in CI. [Rust core SIMD square root](https://doc.rust-lang.org/core/arch/wasm32/fn.f64x2_sqrt.html)
- `d071f7d` raises division by zero at the logarithm, power, and gamma poles and raises invalid for the negative-integer and negative-infinity `tgamma` domain errors.
- `dbca186` rounds the last two finite `lgamma` results at run time. The two subtractions had been constant-folded, which returned the wrong value under downward and toward-zero rounding and omitted `INEXACT` in every mode.
- `8cc7a93` raises `DIVBYZERO` for `logb(±0)` and `INVALID` for `ilogb` on zero, infinity, and NaNs. Both routines classify ordinary inputs from the exponent field.
- `ed9dace` starts the ordinary software-FMA `hypot` square root from the input squares and orders the squares when computing their sum residual. `e5bdfc5` keeps the ordered input kernel on scalar WebAssembly, where it benchmarked faster.
- `59a2c5f` raises `UNDERFLOW` for widely separated subnormal `hypot` arguments. It also covers upward rounding to the least normal value.
- `ca94a25` computes the exact squared norm near the least normal `hypot` result. The integer comparison detects tininess after full-precision rounding on x86 and before rounding on AArch64. The x86 result can be normal with `UNDERFLOW` set when the rounded value in an unbounded exponent range is tiny. [Berkeley SoftFloat, underflow and tininess](https://www.jhauser.us/arithmetic/SoftFloat-3/doc/SoftFloat-FAQ.html)
- `cce58e6` evaluates the scaled complementary error function directly from a Taylor table for `x > 2`. This removes the reciprocal and its compensated residual. The table adds 11 KiB of read-only data. The exponential's scale stays separate through the rounding check. [NIST DLMF, complementary error function definition](https://dlmf.nist.gov/7.2.E2)
- `c36900d` uses hardware conversion instructions for `lrint` and `llrint` on x86-64 and AArch64. On x86-64, `lround` and `llround` round fractional inputs in integer arithmetic. AArch64 uses its ties-away instruction, including the `INEXACT` behavior of the local glibc. All four functions now raise invalid on NaNs, infinities, and out-of-range inputs.
- `566dfb4` uses side-effecting assembly for public hardware `fma` and `sqrt` and removes incorrect flag and purity annotations from the assembly used by internal FMA operations. Exception flags remain observable when callers discard the result. [Rust Reference, rules for inline assembly](https://doc.rust-lang.org/reference/inline-assembly.html#rules-for-inline-assembly)
- `cc34d8a` groups the quadratic and higher terms of the software-FMA `erf` polynomial. The compensated constant and linear terms keep their precision. The rounding check accounts for the magnitude of the grouped terms, which also improves the `erfc` path that uses this polynomial.
- `e81b11f` checks the ordinary software-FMA `hypot` range with unsigned offsets and uses scalar SSE2 minimum and maximum to order the squares for compensation on x86-64.
- `29fcec5` rounds tiny `expm1` inputs with a scaled positive perturbation and raises the IEEE range flags at the subnormal boundary.
- `fe05265` shortens the shared exponential reduction for `expm1` and `tanh`. It uses masked product residuals when FMA is unavailable and reuses the compensated square from `hypot`.
- `6d73986` rounds the signed `tanh` quotient and finite saturation in the active mode. It raises the flags for tiny and saturated finite results and uses a fixed-point series when the small polynomial's interval crosses a rounding boundary. `464191a` avoids normalizing the denominator before division by using a quadratic quotient correction.
- `2c66709` uses a shared scaled addition to round tiny `asin`, `sinh`, and `atanh` results and raise `INEXACT` and, where appropriate, `UNDERFLOW`.
- `084d256` reuses the exponent reduction for the exact-cube prefilter, checks the rounding boundaries from the significand bits, and uses masked product residuals in the fast Newton step without FMA.
- `2c55053` rounds tiny `atan` and `asinh` in the active mode and raises the appropriate IEEE flags. Tiny `cosh` raises `INEXACT` for nonzero arguments, including subnormals. The `atan2` path for very small quotients corrects exact dyadic quotients and subnormal midpoints before returning the rounded angle.
- `ac3422d` checks the directed `asinh` rounding interval after applying the sign. Its fallback evaluates a scaled square root and logarithm with the existing fixed-point arithmetic.
- `805fdbd` uses the shared tiny rounding path for `log1p` and `expm1`. It raises `UNDERFLOW` at `log1p(MIN_POSITIVE)` on AArch64 even in modes that round the result back to the least normal value.
- `4af50ad` raises `INVALID` for `acosh(x)` below 1 and uses the shared fixed-point interval near a directed rounding boundary.
- `df02442` evaluates the logarithm and its correction in parallel for `asinh` and `acosh` from magnitude 4 through the start of the large-argument path at 2^32. The correction is a series in the signed reciprocal square.
- `ccafe6d` evaluates a direct Taylor polynomial for `erfc` in (2, 8) when FMA is unavailable. The 40 KiB table carries the result's power of two separately and stores its first three coefficients in double-double.
- `7b2eff3` starts the `hypot` reciprocal from the rounded sum of squares so division and square root can proceed in parallel.
- `5ba419a` checks integer alignment and trailing significand zeros before entering the unscaled `hypot` kernel. The same integer square-root check handles possible exact norms in all ranges. On x86, an already set and masked `INEXACT` flag lets the unscaled path skip the wide integer check.
- `a6c5659` reduces ordinary `expm1` arguments to exact multiples of 1/256 with a 16 KiB table. `f0df02f` aligns its rows and tightens the rounding interval before falling back to fixed point.
- `d33e0a0` evaluates the Taylor correction directly below the `expm1` table range. It checks the rounding interval and uses the same fixed-point evaluator near a boundary. The shared `expm1` and `tanh` reduction now starts at magnitudes of at least 1/2.
- `2cc6e1e` puts the leading Taylor terms of software-FMA `erfc` on an exact grid in (2, 8). `b5936bb` applies the same technique to the polynomial shared with `erf`.
- `b604d2e` pre-splits the exponential significands and shortens the compensated products in the software-FMA `erfc` tail.
- `2dbc99c` evaluates `erfc` directly on [1/16, 2) in all builds using a 21 KiB table. The checked interval falls back to the existing kernel when it crosses a rounding boundary.
- `523b234` uses the exact leading polynomial terms of `erf` in every build, including when `erfc` evaluates a negative argument. `e3472be` shortens the near-zero `erfc` polynomial to degree seven and reduces its table to about 19 KiB.
- `36d7f7f` uses direct Taylor evaluation for software-FMA `erfc` on [8, 10), adding a 16 KiB table. `scripts/generate_erfc_tables.c` regenerates the near, direct, and tail tables.

## Benchmark

AMD Ryzen 9 5950X, rustc 1.98.1, glibc 2.39. Four interleaved rounds pinned to CPU 2. The table gives latency in ns/call and uses the format `75dcfa8` → `2908630` (glibc).

| Function | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| `exp` | 8.61 → 8.59 (8.31) | 8.39 → 8.33 (8.20) | 9.60 → 9.55 (8.38) |
| `exp2` | 7.45 → 7.83 (7.78) | 7.73 → 7.60 (7.42) | 7.79 → 7.88 (7.58) |
| `exp10` | 10.77 → 11.16 (10.89) | 11.02 → 10.83 (10.59) | 11.00 → 11.03 (10.82) |
| `ln` | 9.76 → 10.19 (10.89) | 10.16 → 9.78 (10.60) | 13.61 → 13.30 (10.76) |
| `log2` | 10.71 → 10.99 (10.38) | 10.96 → 10.86 (9.88) | 14.60 → 14.86 (10.19) |
| `log1p` | 14.58 → 12.28 (15.72) | 15.06 → 11.78 (15.52) | 14.89 → 15.13 (15.96) |
| `tan` | 25.69 → 17.28 (18.32) | 29.25 → 17.03 (17.89) | 29.96 → 24.05 (18.25) |
| `asin` | 14.91 → 15.31 (11.90) | 16.27 → 15.48 (11.69) | 21.76 → 21.86 (12.07) |
| `acos` | 14.60 → 15.00 (12.56) | 17.56 → 17.33 (12.34) | 21.59 → 21.55 (12.64) |
| `sinh` | 16.67 → 18.27 (28.18) | 17.00 → 18.04 (27.31) | 26.35 → 28.18 (27.90) |
| `cosh` | 16.78 → 16.65 (12.61) | 16.96 → 16.39 (12.27) | 26.25 → 26.93 (12.59) |
| `cbrt` | 18.82 → 19.41 (20.71) | 20.28 → 19.75 (20.63) | 26.62 → 26.88 (20.42) |
| `lgamma` | 20.99 → 20.97 (16.80) | 23.46 → 22.23 (16.66) | 30.64 → 28.21 (16.58) |
| `hypot` | 12.73 → 11.61 (14.32) | 13.39 → 11.93 (14.31) | 16.17 → 16.72 (14.27) |
| `pow` | 20.13 → 20.36 (20.03) | 23.54 → 23.74 (20.57) | 24.52 → 24.54 (20.47) |
| `remainder` | 10.53 → 10.37 (8.10) | 11.42 → 11.74 (8.28) | 11.53 → 11.83 (8.27) |

The native `pow` throughput result moved from 9.95 to 12.96 ns/call, with latency nearly flat. The `soft-fma` figures for `log1p` and `hypot` show higher throughput costs than their FMA paths. In a subsequent four-round comparison, keeping the `sinh` sign adjustment in FP registers improved latency by a further 3–4%. Folding `pow` squaring into the aligned-exponent path improved throughput by 1–3% in that comparison. A separate native `pow` run under `perf stat` counted about 1.4% more instructions than `75dcfa8` across the two implementations in the harness.

The follow-up at `e466c58` used the same hardware, harness, and four-round protocol. These are minima in ns/call against `75dcfa8`, followed by the glibc result in parentheses.

| Function and metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| `pow` throughput | 10.34 → 9.17 (10.48) | 13.33 → 10.16 (10.42) | 14.13 → 13.80 (10.50) |
| `hypot` throughput | 4.20 → 4.11 (5.45) | 5.02 → 4.69 (5.10) | 6.83 → 6.32 (5.14) |
| `hypot` latency | 13.32 → 11.57 (14.69) | 13.35 → 11.53 (14.37) | 16.40 → 15.31 (14.49) |
| `sinh` latency | 17.34 → 15.66 (28.08) | 17.12 → 15.91 (28.09) | 27.06 → 20.26 (28.10) |
| `cosh` latency | 17.33 → 14.11 (12.66) | 17.19 → 14.39 (12.67) | 27.07 → 20.89 (12.67) |
| `asin` latency | 15.46 → 14.68 (12.08) | 15.46 → 15.13 (12.07) | 21.81 → 20.52 (12.07) |
| `acos` latency | 15.11 → 15.15 (12.53) | 17.71 → 15.77 (12.65) | 21.70 → 21.74 (12.64) |
| `atan2` latency | 19.27 → 20.24 (23.10) | 21.50 → 20.23 (22.93) | 28.93 → 30.33 (23.07) |

The hyperbolic changes improve latency across all three builds. Generic `sinh` throughput time rose from 6.23 to 7.76 ns/call, and native `cosh` throughput time rose from 5.23 to 5.81 ns/call. Native and software `atan2` latency rose after the directed-rounding change.

A four-round comparison of `14be714` against `75dcfa8` measured the following logarithm timings in ns/call. The glibc timing from the same run is in parentheses.

| Function and metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| `ln` throughput | 3.60 → 3.87 (4.74) | 4.21 → 4.77 (4.77) | 4.65 → 5.22 (4.74) |
| `ln` latency | 10.71 → 10.55 (11.60) | 10.92 → 10.80 (11.68) | 14.71 → 14.26 (11.59) |
| `log2` throughput | 4.12 → 4.36 (4.75) | 4.78 → 5.05 (4.77) | 6.40 → 6.49 (4.78) |
| `log2` latency | 11.71 → 11.70 (11.08) | 11.72 → 11.72 (10.89) | 15.84 → 15.91 (10.88) |
| `log10` throughput | 4.08 → 4.46 (7.39) | 4.79 → 5.23 (7.46) | 6.95 → 6.72 (7.39) |
| `log10` latency | 11.66 → 11.09 (16.78) | 11.72 → 11.79 (16.80) | 17.54 → 15.55 (16.81) |

The same comparison at `fc253c5` measured the following `log1p` timings.

| Metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| Throughput | 5.45 → 5.84 (6.34) | 6.03 → 6.43 (6.45) | 6.05 → 7.50 (6.46) |
| Latency | 16.50 → 13.49 (17.30) | 16.65 → 13.25 (17.58) | 15.60 → 16.44 (16.68) |

At `33588d6`, `atanh` latency was 15.81 ns native, 16.35 ns generic, and 21.46 ns with software FMA. The `75dcfa8` latencies were 15.95, 16.47, and 21.45 ns, respectively. Glibc measured 23.44, 23.06, and 23.19 ns in the same runs. Throughput time stayed within 1% of the baseline in all three builds.

The `pow` comparison at `2a32e32` and the `tgamma` comparison at `f6f64cd` used `75dcfa8` as the baseline. These are minima in ns/call, with the corresponding glibc timing in parentheses.

| Function and metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| `pow` throughput | 10.36 → 9.01 (10.41) | 13.33 → 10.18 (10.46) | 14.12 → 11.69 (10.48) |
| `pow` latency | 20.90 → 19.94 (20.65) | 23.59 → 21.69 (20.66) | 24.70 → 24.26 (20.60) |
| `tgamma` throughput | 25.51 → 27.91 (65.97) | 33.69 → 36.10 (66.42) | 43.69 → 46.16 (66.02) |
| `tgamma` latency | 37.71 → 38.28 (72.18) | 40.95 → 42.23 (72.26) | 51.53 → 52.00 (71.92) |

The `erf` and `erfc` comparison at `fd5ee9c` also used `75dcfa8` as the baseline. Glibc times from the same interleaved comparison are in parentheses.

| Function and metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| `erf` throughput | 11.93 → 11.84 (12.14) | 12.74 → 12.63 (12.31) | 21.06 → 17.28 (11.84) |
| `erf` latency | 24.69 → 24.81 (22.64) | 25.29 → 25.06 (23.03) | 34.25 → 29.72 (22.16) |
| `erfc` throughput | 17.21 → 17.44 (12.97) | 20.35 → 20.08 (13.26) | 42.05 → 38.02 (12.94) |
| `erfc` latency | 25.19 → 25.61 (24.11) | 28.15 → 28.93 (24.77) | 51.99 → 47.77 (24.29) |

The `hypot` flag fix at `cf86bd4` was compared with `731fbf1` using the same protocol. The large and subnormal rows use inputs drawn from ±10^300 and ±10^-310, respectively. Times are throughput in ns/call.

| Input range | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| Ordinary benchmark | 4.40 → 4.42 (5.80) | 5.04 → 5.24 (5.49) | 6.72 → 6.70 (5.48) |
| Large | 4.66 → 9.01 (9.73) | 5.20 → 10.55 (9.72) | 7.02 → 11.45 (9.88) |
| Subnormal | 17.64 → 18.18 (16.93) | 24.34 → 32.95 (19.11) | 32.37 → 36.41 (19.13) |

The `asin` and `acos` comparison at `e95f08f` used `75dcfa8` and the same round-to-nearest benchmark. Times are in ns/call, with glibc in parentheses.

| Function and metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| `asin` throughput | 6.07 → 5.46 (4.81) | 6.38 → 6.43 (4.96) | 12.05 → 9.01 (4.96) |
| `asin` latency | 14.73 → 13.84 (11.55) | 14.72 → 14.79 (11.63) | 20.96 → 15.97 (11.63) |
| `acos` throughput | 5.73 → 5.58 (5.14) | 8.01 → 6.14 (5.30) | 11.99 → 9.47 (5.28) |
| `acos` latency | 14.46 → 14.50 (12.09) | 16.89 → 14.90 (12.22) | 20.80 → 17.41 (12.18) |

The `log1p` comparison at `2ee1209` against `75dcfa8` measured the following times in ns/call. A separate comparison against the preceding tree measured a software-FMA throughput improvement from 6.72 to 5.09 ns/call and a latency improvement from 15.30 to 14.10 ns/call. Glibc measured 5.90 and 16.11 ns/call, respectively, in that comparison.

| Metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| `log1p` throughput | 4.78 → 5.11 (5.51) | 5.28 → 5.54 (5.64) | 5.29 → 4.82 (5.64) |
| `log1p` latency | 14.44 → 11.92 (15.11) | 14.55 → 11.78 (15.41) | 14.54 → 13.41 (15.31) |

The shared exponential table and centered polynomial improved `erfc` in the same round-to-nearest benchmark. These are medians from four interleaved rounds against `75dcfa8`, in ns/call. Glibc is in parentheses.

| Metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| `erfc` throughput | 17.10 → 15.24 (12.96) | 19.84 → 16.80 (13.08) | 42.76 → 31.14 (13.02) |
| `erfc` latency | 24.92 → 25.12 (24.18) | 27.73 → 25.45 (24.41) | 53.05 → 41.28 (24.38) |

In a separate comparison against `cedcf45`, centering the polynomial reduced software-FMA throughput time from 38.25 to 31.47 ns/call and latency from 49.85 to 41.72 ns/call. Glibc measured 13.24 and 24.66 ns/call.

The follow-up inverse-trig comparison against `75dcfa8` measured these median times in ns/call, with glibc in parentheses.

| Metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| `asin` throughput | 6.47 → 5.32 (4.98) | 7.12 → 6.34 (5.09) | 12.74 → 9.17 (5.05) |
| `asin` latency | 15.25 → 14.02 (11.93) | 15.95 → 14.75 (11.92) | 22.15 → 16.43 (11.86) |
| `acos` throughput | 5.94 → 5.54 (5.35) | 8.09 → 6.13 (5.54) | 12.06 → 8.98 (5.39) |
| `acos` latency | 15.00 → 14.69 (12.57) | 17.44 → 15.01 (12.75) | 21.16 → 16.66 (12.42) |

WASI release measurements under Wasmtime 36.0.2 on CPU 2 used the same input arrays and indirect calls across four interleaved runs. The pairs give throughput and latency in ns/call.

| Function | Portable at `bdb865a` | Portable at `1a9f727` | `simd128` at `83f0e59` |
|---|---:|---:|---:|
| `sqrt` | 49.87 / 52.16 | 19.10 / 27.46 | 4.53 / 10.28 |
| `hypot` | 59.91 / 64.58 | 28.45 / 39.62 | 8.59 / 19.76 |
| `asin` | 33.62 / 43.52 | 20.39 / 31.02 | 11.90 / 21.72 |
| `acos` | 33.15 / 44.11 | 19.43 / 31.52 | 11.59 / 22.03 |

Run both snapshots with the same `benches/vs_glibc.rs`, explicit `FASTMATHS_GLIBC_LIBM`, and distinct target directories. Build the native (`RUSTFLAGS="-C target-cpu=native"`), generic, and `soft-fma` variants. Pin the resulting binaries to the same quiet core and alternate order across at least four rounds. Use the same statistic for both snapshots. Set `FASTMATHS_BENCH_RANGES=1` to include the additional `expm1`, `erfc`, and `hypot` ranges. If using `git archive`, extract with `tar -m` or refresh the source mtimes. Using one target directory across archives can reuse an old executable.

At `ed9dace`, the ordinary software-FMA `hypot` took 6.12 ns/call for throughput and 13.79 ns/call for latency. The preceding tree took 6.61 and 16.16 ns/call, respectively, and glibc took 5.42 and 15.23 ns/call. The software-FMA throughput time for inputs from ±10^300 rose from 11.24 to 11.73 ns/call. For inputs from ±10^-310, throughput changed from 36.05 to 36.61 ns/call. Native and generic timings stayed within 3% across the three ranges.

The comparison of `ca94a25` against `75dcfa8` measured the following median ordinary `hypot` times in ns/call. Glibc is in parentheses.

| Metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| Throughput | 4.32 → 4.37 (5.62) | 4.92 → 5.10 (5.34) | 6.66 → 5.81 (5.10) |
| Latency | 13.71 → 12.12 (15.38) | 13.21 → 12.12 (15.11) | 16.09 → 13.16 (14.38) |

The `logb` and `ilogb` benchmarks used ordinary inputs from ±100 with the same indirect-call harness and glibc. After the flag fix, throughput times ranged from 2.79 to 2.91 ns/call across all builds. Glibc took 4.88 ns/call for both. `ilogb` latency increased from 4.42 to 4.65 ns/call, matching glibc.

The `erfc` comparison of `cce58e6` against `75dcfa8` measured the following median times in ns/call. Glibc is in parentheses.

| Metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| Throughput | 17.16 → 11.50 (12.76) | 19.80 → 12.62 (12.83) | 42.42 → 21.13 (12.89) |
| Latency | 24.86 → 20.69 (23.80) | 27.75 → 21.20 (24.05) | 52.43 → 31.80 (24.05) |

In the pinned generic integer-rounding benchmark with inputs from ±100, `lrint` latency fell from 7.23 to 4.17 ns/call, matching glibc. In the follow-up paired run, the bit-based `lround` took 2.79 ns/call for throughput and 5.84 ns/call for latency. Glibc took 4.89 and 6.05 ns/call.

The hardware exception fix kept `sqrt` latency within 0.05 ns/call on native and generic x86-64. In the native build, ordinary `hypot` took 4.29 ns/call for throughput and 11.71 ns/call for latency, compared with 4.13 and 11.57 ns/call before the fix. Glibc took 5.48 and 15.04 ns/call in the same comparison.

The grouped polynomial at `cc34d8a` reduced software-FMA `erf` throughput and latency from 16.07 and 27.79 to 11.88 and 23.89 ns/call. Glibc took 11.17 and 20.91 ns/call in the same run. Software-FMA `erfc` improved from 20.00 and 30.11 to 18.41 and 28.62 ns/call. Glibc took 12.13 and 22.70 ns/call. Native and generic results changed by less than 2%.

In the paired software-FMA `hypot` run, `e81b11f` reduced ordinary throughput time from 6.44 to 5.69 ns/call and latency from 14.53 to 13.88 ns/call. Glibc took 5.68 and 15.95 ns/call in the same run.

The full benchmark at `e81b11f` used `75dcfa8` as the baseline. These are the median times in ns/call for the routines tuned in the latest changes, with glibc in parentheses.

| Function and metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| `erf` throughput | 11.07 → 10.99 (11.16) | 11.47 → 11.44 (11.14) | 18.74 → 11.80 (11.14) |
| `erf` latency | 22.91 → 22.59 (20.80) | 22.79 → 22.38 (20.80) | 31.04 → 23.77 (20.80) |
| `erfc` throughput | 16.01 → 10.75 (12.02) | 18.61 → 11.78 (12.11) | 39.95 → 18.30 (12.05) |
| `erfc` latency | 23.18 → 19.31 (22.40) | 25.75 → 19.70 (22.63) | 49.51 → 28.45 (22.62) |
| `hypot` throughput | 4.01 → 4.12 (5.19) | 4.79 → 4.76 (4.98) | 6.49 → 4.98 (4.98) |
| `hypot` latency | 12.67 → 11.17 (14.21) | 12.87 → 11.21 (13.98) | 15.69 → 12.24 (13.96) |

With glibc's FMA, FMA4, and AVX2 dispatch disabled via `GLIBC_TUNABLES=glibc.cpu.hwcaps=-FMA,-FMA4,-AVX2`, its `erf` and `erfc` throughput times were 11.91 and 13.06 ns/call, compared with 11.80 and 18.34 ns/call for the crate's `soft-fma` build in the same runs.

The largest throughput increases relative to `75dcfa8` in the full benchmark were generic `sinh` at 6.03 → 7.39 ns/call, native `sinh` at 5.70 → 6.58, software-FMA `ln` at 4.14 → 4.76, and generic `cbrt` at 10.16 → 11.66. Glibc measured 12.18, 12.18, 4.29, and 10.12 ns/call, respectively. Both `sinh` configurations improved latency.

The full benchmark at `084d256` measured the following median times in ns/call relative to `75dcfa8`, with glibc in parentheses.

| Function and metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| `expm1` throughput | 5.83 → 5.55 (4.68) | 6.24 → 6.07 (4.70) | 11.48 → 8.74 (4.67) |
| `expm1` latency | 14.50 → 14.06 (14.08) | 14.41 → 14.30 (14.10) | 21.79 → 16.66 (14.07) |
| `tanh` throughput | 10.30 → 8.55 (11.71) | 10.77 → 9.10 (12.18) | 20.89 → 14.07 (11.69) |
| `tanh` latency | 23.57 → 17.77 (26.71) | 23.64 → 18.13 (27.16) | 34.33 → 23.56 (26.79) |
| `cbrt` throughput | 16.34 → 16.28 (10.06) | 10.15 → 10.73 (10.09) | 14.54 → 12.57 (10.08) |
| `cbrt` latency | 18.98 → 18.53 (20.11) | 19.65 → 19.05 (20.19) | 26.41 → 23.61 (20.19) |

The ordinary `atan2` timings at `2c55053` were within 2% of `faca775` in each build. A separate paired run of the same harness used `y` in ±10^-30 and `x` in [0.5, 10]. Throughput in the generic build was 6.85 ns/call for both revisions and 13.48 ns/call for glibc. Latency was 6.30 ns/call for both revisions and 12.64 ns/call for glibc.

The interleaved `asinh` comparison at `ac3422d` used the same harness. Times are medians in ns/call relative to `75dcfa8`, with glibc in parentheses.

| Metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| Throughput | 7.68 → 8.56 (9.81) | 9.07 → 10.18 (9.69) | 10.12 → 11.12 (8.65) |
| Latency | 19.80 → 20.88 (25.68) | 19.98 → 20.94 (25.59) | 21.37 → 21.79 (22.82) |

The inverse hyperbolic comparison at `df02442` used four interleaved rounds pinned to CPU 14 on the same host. Times are medians in ns/call relative to `75dcfa8`, with glibc in parentheses.

| Function and metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| `asinh` throughput | 6.73 → 7.27 (8.57) | 7.81 → 8.37 (8.45) | 9.94 → 10.07 (8.43) |
| `asinh` latency | 17.26 → 15.34 (22.37) | 17.44 → 15.41 (22.31) | 20.98 → 18.71 (22.34) |
| `acosh` throughput | 6.85 → 6.31 (7.58) | 7.81 → 7.30 (7.50) | 9.84 → 9.07 (7.51) |
| `acosh` latency | 17.54 → 13.25 (20.86) | 17.33 → 13.23 (20.82) | 20.73 → 16.64 (20.88) |

The `erfc` comparison at `ccafe6d` used the same CPU and protocol against `75dcfa8`. Times are medians in ns/call, with glibc in parentheses.

| Metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| Throughput | 16.69 → 11.19 (12.69) | 19.33 → 12.43 (12.71) | 42.05 → 16.41 (12.65) |
| Latency | 24.28 → 20.23 (23.54) | 27.02 → 20.73 (23.79) | 52.24 → 26.23 (23.76) |

Compared with `df02442` in the same run, the software-FMA `erfc` throughput and latency times fell by 15% and 12% from 19.21 and 29.89 ns/call. The native and generic `erfc` timings changed by less than 1%.

The `hypot` comparison used four interleaved rounds of `vs_glibc hypot` pinned to CPU 14. Times are medians in ns/call. Each row shows `75dcfa8` → `7b2eff3` → `5ba419a` (glibc).

| Metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| Throughput | 4.56 → 4.28 → 5.73 (5.97) | 5.45 → 5.65 → 6.66 (5.71) | 7.45 → 5.72 → 7.77 (5.71) |
| Latency | 14.45 → 11.37 → 11.34 (16.26) | 14.64 → 12.64 → 12.05 (16.00) | 17.95 → 14.03 → 15.11 (16.09) |

The `expm1` comparison used the same CPU and four-round protocol. Times are in ns/call for inputs in [-1, 1]. Each row shows `75dcfa8` → `e4b35c3` → `d33e0a0` (glibc).

| Metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| Throughput | 6.58 → 6.30 → 5.00 (5.29) | 7.00 → 6.79 → 6.14 (5.21) | 12.48 → 9.46 → 5.97 (5.17) |
| Latency | 16.36 → 15.86 → 12.75 (15.87) | 16.11 → 16.09 → 14.39 (15.65) | 23.71 → 18.02 → 14.11 (15.54) |

For inputs from ±1/128, the software-FMA throughput and latency improved from 8.32 and 16.32 to 5.07 and 12.59 ns/call. Glibc took 4.86 and 13.25 ns/call in that run. On [-38, 40], throughput and latency changed by less than 3% in each build. The shared reduction change kept ordinary `tanh` timings within 2%.

The `erf` and `erfc` comparison at `2dbc99c` used the same CPU and four-round protocol, with the standard input ranges of ±4 and [-4, 10], respectively. Times are in ns/call. Each row shows `75dcfa8` → `7057377` → `2dbc99c` (glibc).

| Function and metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| `erf` throughput | 12.43 → 12.34 → 12.40 (12.62) | 12.89 → 12.77 → 12.96 (12.37) | 21.30 → 13.35 → 10.87 (12.50) |
| `erf` latency | 25.75 → 25.59 → 25.70 (23.63) | 25.56 → 25.09 → 25.16 (23.17) | 35.24 → 26.98 → 21.44 (23.34) |
| `erfc` throughput | 17.74 → 12.00 → 11.59 (13.53) | 20.77 → 13.10 → 12.81 (13.43) | 44.50 → 17.66 → 13.43 (13.55) |
| `erfc` latency | 25.82 → 21.67 → 20.91 (25.27) | 29.05 → 21.98 → 21.11 (25.16) | 55.45 → 28.48 → 22.79 (25.34) |

In paired tests with the same harness and inputs from [0, 2], software-FMA `erfc` throughput and latency were 9.20 and 19.09 ns/call, compared with 19.23 and 30.80 before these changes and 9.40 and 17.80 for glibc. On [8, 10], they were 18.06 and 25.51 ns/call, compared with 24.20 and 34.67 before the changes and 14.59 and 27.64 for glibc. On [-4, 0], generic throughput time increased from 13.05 to 14.52 ns/call while latency stayed near 25.4 ns/call.

The inverse trigonometric comparison at `018362f` used four interleaved rounds pinned to CPU 14. Times are in ns/call. Each row shows `75dcfa8` → `cc4937e` → `018362f` (glibc).

| Function and metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| `asin` throughput | 6.46 → 5.44 → 5.34 (5.14) | 6.81 → 6.46 → 6.17 (5.28) | 12.61 → 9.31 → 9.22 (5.22) |
| `asin` latency | 15.65 → 14.44 → 12.75 (12.20) | 15.68 → 15.54 → 13.84 (12.31) | 22.19 → 16.73 → 16.57 (12.27) |
| `acos` throughput | 6.08 → 5.65 → 5.39 (5.46) | 8.25 → 6.22 → 5.84 (5.62) | 12.48 → 9.38 → 9.22 (5.56) |
| `acos` latency | 15.37 → 14.94 → 13.25 (12.79) | 17.97 → 15.34 → 13.54 (12.93) | 21.88 → 17.19 → 17.16 (12.82) |

The half-angle path now selects its table point with integer arithmetic in every rounding mode. On x86-64 with FMA, the leading polynomial terms sum exactly on a binary grid. The square-root correction uses the SSE reciprocal square-root estimate, with a 2^-61 relative error allowance in the directed rounding interval. [Intel instruction reference](https://www.intel.com/content/dam/www/public/us/en/documents/manuals/64-ia-32-architectures-software-developer-vol-2b-manual.pdf#page=580)

The inverse hyperbolic comparison at `ac40a5f` used four interleaved rounds pinned to CPU 14. Times are in ns/call. Each row shows `75dcfa8` → `018362f` → `ac40a5f` (glibc).

| Function and metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| `asinh` throughput | 6.70 → 7.27 → 5.63 (8.78) | 7.92 → 8.52 → 6.18 (8.49) | 9.83 → 9.98 → 6.93 (8.48) |
| `asinh` latency | 17.23 → 15.34 → 13.18 (23.09) | 17.42 → 15.41 → 12.58 (22.41) | 20.82 → 18.64 → 15.77 (22.35) |
| `acosh` throughput | 6.80 → 6.36 → 5.50 (7.61) | 7.71 → 7.32 → 6.06 (7.50) | 9.73 → 8.93 → 6.84 (7.45) |
| `acosh` latency | 17.45 → 13.07 → 12.14 (21.00) | 17.14 → 13.23 → 12.19 (20.70) | 20.58 → 16.38 → 15.49 (20.63) |

From magnitude 4 through 2^32, both functions evaluate a shorter correction alongside the normal logarithm table. For magnitudes from 1/4 to 4, `asinh` uses degree-nine polynomials on intervals of width 1/32. The checked-in generator prints the coefficients to standard output.

The `expm1` comparison at `c20030c` used four interleaved rounds pinned to CPU 14. Each row shows the median ns/call at `75dcfa8` → `c8454cc` → `c20030c` (glibc).

| Input range and metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| [-1, 1] throughput | 6.17 → 4.69 → 4.22 (4.93) | 6.61 → 5.77 → 4.81 (4.96) | 11.92 → 5.76 → 4.62 (4.91) |
| [-1, 1] latency | 15.27 → 11.96 → 10.67 (14.79) | 15.23 → 13.57 → 12.23 (14.81) | 22.81 → 13.55 → 12.23 (14.77) |
| [-38, 40] throughput | 6.21 → 6.13 → 6.21 (8.59) | 6.66 → 6.58 → 6.61 (8.65) | 11.89 → 9.43 → 6.19 (8.64) |
| [-38, 40] latency | 15.27 → 15.02 → 15.07 (24.16) | 15.23 → 15.21 → 15.24 (24.16) | 22.87 → 17.71 → 14.82 (24.17) |

The dyadic kernel sums the leading terms exactly on a 2^-52 grid. The software-FMA path outside the dyadic range evaluates a shorter approximation and checks its rounding interval before falling back to the compensated kernel.

The `hypot` comparison at `a69bd57` used four interleaved rounds pinned to CPU 14. Times are in ns/call. Each row shows `75dcfa8` → `4bf2b30` → `a69bd57` (glibc).

| Metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| Throughput | 4.21 → 5.32 → 4.95 (5.46) | 5.02 → 6.12 → 5.41 (5.21) | 6.82 → 7.15 → 6.76 (5.18) |
| Latency | 13.33 → 10.43 → 10.02 (14.85) | 13.51 → 11.05 → 10.11 (14.66) | 16.49 → 13.91 → 13.43 (14.61) |

The exact-norm screen compares the lowest set bits of the two inputs before sorting them. The x86-64 path checks the exception mask and sticky `INEXACT` bit after that screen.

The follow-up error-function comparison used four interleaved rounds pinned to CPU 14. Each row shows `75dcfa8` → `2dbc99c` → `36d7f7f` (glibc) in median ns/call.

| Function and metric | Native FMA | Generic | `soft-fma` |
|---|---:|---:|---:|
| `erf` throughput | 12.78 → 12.67 → 8.30 (12.99) | 17.32 → 13.23 → 9.86 (13.09) | 22.16 → 11.41 → 11.62 (13.25) |
| `erf` latency | 26.59 → 26.45 → 19.41 (24.25) | 27.84 → 26.09 → 19.33 (24.36) | 36.72 → 22.45 → 22.80 (24.69) |
| `erfc` throughput | 18.50 → 11.99 → 10.11 (13.98) | 21.45 → 13.43 → 11.67 (14.20) | 47.02 → 14.36 → 13.70 (14.03) |
| `erfc` latency | 26.96 → 21.69 → 19.11 (26.02) | 30.11 → 21.99 → 19.73 (26.48) | 58.20 → 24.48 → 23.78 (26.29) |

Generic `erfc` throughput on [-4, 0] improved from 15.00 to 9.02 ns/call, with glibc at 13.11. Software-FMA `erfc` latency on [0, 2] improved from 19.79 to 17.58 ns/call, with glibc at 18.21. A separate comparison of `e3472be` and `36d7f7f` measured software-FMA throughput on [8, 10] at 18.49 → 17.66 ns/call (15.21 for glibc) and latency at 26.56 → 26.06 ns/call (28.84 for glibc). Across [-4, 10], that additional table moved software-FMA throughput from 13.75 to 13.98 and latency from 23.54 to 24.20 ns/call. Glibc took 14.29 and 26.68 ns/call, respectively.

The full four-round benchmark against `75dcfa8` at the same revision measured 31 standard cases. Both metrics met or beat glibc in 21 native, 18 generic, and 10 software-FMA cases. On generic x86-64, throughput and latency both improved by at least 10% versus `75dcfa8` for `expm1`, `tan`, `asin`, `acos`, `tanh`, `asinh`, `acosh`, `erf`, and `erfc`. The largest software-FMA gaps versus glibc included `cosh` and `lgamma` throughput at 2.23× and 2.05× the time. The subnormal `hypot` range also remains slower, with generic and software-FMA throughput at 36.28 and 39.08 ns/call versus 22.30 and 21.66 for glibc.

Latency is the more repeatable metric. Throughput can vary with CPU frequency, contention, and code placement. Compare the glibc columns from the same run and inspect the function bodies with `objdump -d -C` and the counters with `perf stat -e instructions,cycles` when a regression persists.

The comparison with `4ab4b0f` below used the same updated benchmark harness
for both versions on a Ryzen 9 5950X with glibc 2.39. Each cell gives median
ns/call across three runs pinned to CPU 2, before → after.

| Workload | Generic | Native | Software FMA |
|---|---:|---:|---:|
| Positive `lgamma` throughput | 14.49 → 13.30 | 12.58 → 11.35 | 20.08 → 16.52 |
| Positive `lgamma` latency | 22.41 → 17.72 | 21.23 → 17.56 | 28.41 → 23.69 |
| Subnormal `hypot` throughput | 32.39 → 21.46 | 22.40 → 21.44 | 34.54 → 22.39 |
| Subnormal `hypot` latency | 30.25 → 21.53 | 29.51 → 23.75 | 34.95 → 23.88 |

On the extended native `atan2` workload, one input in 64 is the reproduced
rounding-boundary case. Median throughput was 0.77 times glibc's ns/call in
round-to-nearest and 1.22–1.23 times glibc's in the three directed modes.

## Validation

- A later full set of 50 generic and 50 `soft-fma` MPFR iterations passed with 100,000 proptest cases per test at `802b5d8`. The inverse trigonometric and hyperbolic changes each passed focused 50-run loops in both configurations.
- The `ln`, `log2`, and `log10` changes passed focused 50-run MPFR loops in both configurations. A 256-bit MPFR survey matched all three directed modes bit for bit on 464,115 inputs per function and build. It included subnormals, values near powers of two and ten, and samples near one and across the input range.
- `log1p` passed its focused 50-run loops in both configurations. A separate MPFR survey matched all directed results bit for bit on 520,270 inputs per build, with up to 1,200 bits of reference precision for tiny inputs.
- `atanh` passed focused 50-run loops in both configurations. Its MPFR survey matched all directed results bit for bit on 442,472 inputs per build, with additional samples around the algorithm transitions, zero, and the poles.
- `pow` passed focused 50-run loops in both configurations. It matched all directed MPFR results bit for bit on 643,445 input pairs per build, including arguments near 1, signed integer powers, and the overflow and subnormal boundaries.
- The final `tgamma` passed focused 50-run loops in both configurations. All finite-reference results matched MPFR bit for bit in the three directed modes across a survey of 664,506 generated inputs and a separate reflection survey of 153,384 inputs per build. The earlier reflection survey reached 1.01208 ULP.
- After centering the `erfc` polynomial, `erf` and `erfc` passed 50 focused runs with 100,000 cases per test in generic and `soft-fma` builds. A 256-bit MPFR survey matched all four modes bit for bit for 416,913 inputs per build in generic, native FMA, and `soft-fma`. It covered the exponential grid, the asymptotic polynomial intervals, and the onset of subnormal results. The separate flag survey passed on 400,000 finite inputs per build in all four modes.
- The scaled `hypot` changes passed 50 focused MPFR runs with 100,000 cases per test in generic and `soft-fma` builds. A separate sweep of 72,000 exact input pairs per build checked result bits and exception flags in all four rounding modes.
- The `asin` and `acos` changes passed 50 focused MPFR runs with 100,000 cases per test in generic and `soft-fma` builds. A survey of 338,652 inputs per function matched all directed modes bit for bit in native, generic, and `soft-fma` builds. The earlier `acos` kernel reached 1.0000134 ULP. Round-to-nearest errors in the final survey reached 0.5000234 ULP for `asin` and 0.4999970 ULP for `acos`.
- The square-root suites passed on scalar and SIMD WASI, including bit comparisons against the scalar reference around the interpolation boundaries and across 200,000 generated bit patterns and squares. Fifty focused MPFR iterations passed in both x86-64 builds with the portable kernel selected for the test.
- The logarithm, power, and gamma pole tests check result bits and flags in all four modes. An independent test against the system glibc checked the same cases in round-to-nearest. The `lgamma` overflow survey matched MPFR bit for bit and checked the flags on 16,385 inputs per build in all four modes, with native FMA, generic, and `soft-fma`. Both 50-run `lgamma` loops passed.
- The `logb` and `ilogb` flag regression checks signed zeros, infinities, negative quiet and signaling NaNs, and finite exponents in all four modes. The two routines passed focused 50-run MPFR loops in the generic and `soft-fma` builds.
- The ordinary software-FMA `hypot` change passed focused 50-run MPFR loops in both builds. Its survey matched MPFR result bits and preserved the previous kernel's flags for 512,615 input pairs in all four modes. Scalar and SIMD WASI and the emulated AArch64 suites also passed.
- The two `hypot` underflow fixes passed another 50-run MPFR loop in each build. The separate survey matched all four MPFR results on 512,615 pairs and checked 257,612 mode and input combinations around the least normal result against the IEEE tininess rule in each x86-64 build. On this system, glibc can set `UNDERFLOW` when the approximation used in its final scaling is tiny even though the exact norm falls outside that mode's tininess range.
- The `hypot` screen at `a69bd57` matched MPFR and preserved exception flags on 512,615 pairs per mode in native, generic, and software-FMA builds. A separate sweep of 96,000 exact pairs per build tested clear flags, a sticky `INEXACT` flag, and enabled inexact traps in all four modes. The full validation matrix and both 50-run MPFR loops passed.
- The direct `erfc` table passed 50 focused MPFR runs in generic and `soft-fma` builds. The four-mode test walks the neighbors of every table boundary. A generic survey matched the MPFR result bits on 431,877 inputs in all four modes, and 400,000 additional finite inputs passed the exception-flag sweep.
- The integer-rounding regressions check result values and flags in all four modes, including subnormals, ties, NaNs, and limits of the signed 64-bit range. The separate survey matched glibc on 140,006 inputs per rounding mode and function on x86-64 and under AArch64 emulation. The focused MPFR loops passed 50 runs for the integer-rounding functions in generic and `soft-fma` builds.
- The hardware exception regression checks `INVALID` after an unused `sqrt` result and `OVERFLOW` and `INEXACT` after an unused `fma` result on x86-64 and AArch64. With this fix the full release MPFR suite passed 50 runs each in generic and `soft-fma` builds, with 100,000 cases per property test.
- The grouped `erf` polynomial passed 50 focused MPFR iterations in generic and `soft-fma` builds. The four-mode regression checks both signs around its bin midpoints and edges. The software-FMA survey matched MPFR bits and the expected IEEE flags in 611,776 `erf` and `erfc` calls.
- The software-FMA `hypot` range and square ordering passed 50 focused MPFR runs apiece in generic and `soft-fma` builds. In each build, 512,615 input pairs matched MPFR result bits and kept the previous flags in all four modes. The survey also checked 257,612 flag cases near the least normal result in each build.
- The latest `expm1` and `tanh` matched MPFR result bits and expected IEEE flags on 407,780 inputs per function and rounding mode in generic and software-FMA surveys. The special-case tests cover signed zeros, subnormals, the least normal value, finite saturation, and hard-to-round inputs. The focused MPFR property tests passed 50 runs in both builds.
- The shared tiny path for `asin`, `sinh`, and `atanh` passed its four-mode flag regression on x86-64 and emulated AArch64, and each function passed 50 focused MPFR runs in generic and software-FMA builds.
- The revised `cbrt` matched MPFR bit for bit on 868,734 finite input patterns and preserved clear flags on 624,192 exact signed and scaled cubes in each mode in both x86-64 builds. Its tests passed 50 focused MPFR runs in each build.
- The inverse trigonometric changes at `018362f` passed 50 focused MPFR runs with 100,000 cases per test in generic and `soft-fma` builds. A survey of 344,188 inputs per function and build matched MPFR in all directed modes and found a maximum nearest error of 0.5000044 ULP in both FMA builds and 0.5000234 ULP in the software build. The survey also checked `INEXACT` for half-angle inputs in all four modes. It covered table midpoints, binary32 conversion transitions, and values near ±1.
- The tiny `atan`, `asinh`, `atan2`, and `cosh` regressions passed all four rounding modes on x86-64 and emulated AArch64. The standalone `atan2` survey matched MPFR result bits and IEEE flags on 160,689 pairs per mode in generic and `soft-fma` builds. The final `asinh` matched MPFR bit for bit in the three directed modes on 660,494 inputs per build, with a maximum nearest error of 0.502535 ULP. The `atan` family, `asinh`, `cosh`, and `tanh` tests passed 50 focused MPFR runs in each build.
- The tininess regression for `log1p` and `expm1` passed in all four modes on x86-64 and emulated AArch64. A separate survey matched MPFR result bits and expected IEEE flags on 80,966 inputs per function and rounding mode in both x86-64 builds.
- At `805fdbd` the full generic and `soft-fma` MPFR suites each passed 50 iterations with 100,000 cases per proptest. The native release tests, debug tests, mpfr-backed glibc checks, AArch64 hardware- and software-FMA suites under QEMU, and wasm scalar and SIMD suites passed. Formatting, documentation, and Clippy checks passed.
- The `acosh` domain and rounding tests passed in generic, native, and `soft-fma` x86-64 builds and under AArch64 emulation. A survey of 648,197 arguments matched MPFR in the three directed modes and raised the expected flags in all four modes in both x86-64 builds.
- The inverse hyperbolic changes at `df02442` matched MPFR in all directed modes and preserved the expected IEEE flags on 750,966 `asinh` and 730,483 `acosh` inputs per build. The maximum nearest errors were 0.503411 and 0.504447 ULP, respectively. Both functions passed 50 focused MPFR runs in generic and `soft-fma` builds.
- The inverse hyperbolic changes at `7625a15` and `ac40a5f` passed the full release MPFR matrix and 50 focused MPFR runs in generic and `soft-fma` builds. The final survey matched all directed results and checked exception flags in all four modes on 942,322 `asinh` and 554,764 `acosh` inputs per build. The maximum nearest errors were 0.505920 and 0.507326 ULP. The checked-in MPFR regression walks both neighbors of each new `asinh` table boundary.
- The direct `erfc` table regenerated identically at 256 and 512 bits of MPFR precision. The software-FMA sweep matched MPFR result bits and expected IEEE flags in all four modes on 502,002 inputs. The bin edges and midpoints passed the release regression, and the generic and `soft-fma` proptests passed 50 iterations each.
- The unscaled `hypot` changes passed 50 focused MPFR runs in both generic and `soft-fma` builds, along with the native, opt-in glibc, emulated AArch64, and scalar and SIMD WASI suites. In all three x86-64 builds, a separate survey matched MPFR rounding on 512,615 pairs per rounding mode. A sweep of 96,000 exact norms per mode checked the result bits with clear flags, a sticky `INEXACT` flag, and inexact traps enabled.
- The `expm1` table regenerated identically at 256 and 512 bits of MPFR precision. The final code matched MPFR result bits and expected flags in all four modes in generic, native, and software-FMA surveys. The surveys used 1,446,860 inputs around the dyadic range, 1,250,000 smaller and larger inputs, and 407,780 inputs around the original exponential reduction, overflow, and tiny boundaries per mode. The `expm1` and `tanh` properties each passed 50 focused runs in generic and `soft-fma` builds. The x86-64 release suites, MPFR-backed glibc comparisons, emulated AArch64, and scalar and SIMD WASI passed.
- At `c20030c`, the dyadic and wide `expm1` surveys matched MPFR result bits and the expected flags in all four modes. They tested 1,507,312 dyadic-range and 1,449,485 wide-range inputs per mode and build in native, generic, and software-FMA builds. The `expm1` and `tanh` properties each passed 50 focused runs in generic and `soft-fma` builds. The full cross-target matrix and MPFR-backed glibc checks passed.
- Both changed `erfc` tables regenerated identically at 256 and 512 bits of MPFR precision. The `erf` and `erfc` result bits and flags matched MPFR on 692,568 inputs per function and rounding mode in all three x86-64 builds. Additional `erfc` surveys matched the result bits and flags on 902,002 inputs around [2, 8] and 496,383 tail inputs per mode with software FMA, including the normal-to-subnormal transition. The direct [1/16, 2) path passed a 915,921-input survey in all four modes and all three x86-64 builds. The relevant properties each passed 50 focused runs in generic and software-FMA builds. Debug, native, opt-in glibc, emulated AArch64, scalar and SIMD WASI, Clippy, and documentation checks passed.
- The shared error-function polynomial matched MPFR result bits and expected flags in all four modes on 714,498 inputs per function and x86-64 build. The shorter near-zero `erfc` kernel passed a 915,921-input survey, and the new tail kernel passed an 869,601-input survey, in all four modes and all three x86-64 builds. All three Taylor tables generated identically at 256 and 512 bits of MPFR precision. The checked-in regression covers the edges and midpoints of every new bin. The full validation matrix and the focused 50-run MPFR loops passed.
- At `36d7f7f`, the full generic and `soft-fma` release MPFR suites passed 50 iterations each with 100,000 cases per proptest. The native MPFR, opt-in glibc, debug, emulated AArch64, and scalar and SIMD WASI suites passed, as did formatting, Clippy, and documentation with warnings denied.
- The Rust 1.86 build fix passed warnings-denied library checks for generic, native, and software-FMA x86-64, AArch64 Linux, and WASI. The x86-64 benchmark executables retained identical machine code in all three builds. The full release matrix and 50 focused MPFR iterations for `pow` and `nearbyint` passed after the fix.
- The final `log1p` passed 50 focused MPFR runs in generic and `soft-fma` builds. A survey matched all directed results on 618,830 inputs per build, including samples around every bin of the new table. Its largest round-to-nearest error in the table's range was 0.5051156 ULP.
- The `pow` range-flag regression covers signed overflow, a result halfway to the least subnormal, and an exact subnormal in all four modes. The `pow` and exponential proptests passed new 50-run loops in both builds after that change.
- The final release MPFR suites passed on generic and native x86-64, `soft-fma` x86-64, and AArch64 Linux under QEMU 8.2.2 with hardware and software FMA. The emulated non-MPFR suite also passed. This exercises numerical behavior on AArch64. Native AArch64 timings are still pending.
- Release MPFR suites passed in generic, native FMA, and `soft-fma` builds. The generic and `soft-fma` suites each passed all 50 full iterations at `2908630`. After the final performance adjustments, the `sinh` and `pow` tests each passed another 50 iterations in both configurations.
- Debug tests, both wasm profiles under wasmtime, and the MPFR-backed opt-in glibc checks passed on the final tree. Formatting, docs with warnings denied, and the generic, x86-64-v3, wasm, and aarch64 Clippy checks passed.
- Exact-result sweeps passed for 624,192 signed and scaled cubes and 16,714 powers in all four modes. Each sweep checked IEEE exception flags in generic and `soft-fma` builds.

A standalone 256-bit MPFR survey for the exp family matched the directed result bit for bit on 651,751 inputs per function in generic and `soft-fma` builds. It sampled random inputs and points near multiples of ln(2) and the range boundaries. The tangent survey measured at most 0.584 ULP in the four modes across native, generic, and `soft-fma` builds. The optional non-MPFR glibc distribution test reports a two-step `lgamma(-3.097567448102751)` discrepancy on this machine. The same input produces the same discrepancy at `75dcfa8`. The MPFR-backed glibc distribution checks pass.

The directed `sinh` and `cosh` results matched 256-bit MPFR bit for bit on 400,000 inputs per function in both generic and `soft-fma` builds. The survey sampled around reduction midpoints, across the finite range, and near overflow. The maximum round-to-nearest error in that survey was 0.50585 ULP.

Give each repeated test loop a dedicated `CARGO_TARGET_DIR`. Cargo can otherwise replace the executable while the loop still points to it.

The output-boundary regressions run with `cargo test --release --features mpfr boundaries`.
They include an upward-rounded `atan2(253669785601, 32469071955840)` that previously
missed by more than 2 ULP, a finite `pow(3, 646.0720676571724)` that previously
overflowed, and a tiny `erf` hard case whose error rounded to exactly 1.0 when
measured in binary64. The MPFR helper compares against the strict cutoff before
discarding the extra precision. `cargo test --release --test range_flags` exercises
exception flags through public functions, including optimized calls with constant
signs or unused return values. Run it with `--features soft-fma` as well.
Both generic and software-FMA release builds passed 50 MPFR runs at 100,000
cases per property. An independent MPFR comparison found zero result-bit
differences in 320,000 calls each for tiny `erf`, subnormal `hypot`, and
positive `lgamma` in each of the generic, native, and software-FMA builds.

## Remaining work

- Software-FMA `asin` and `acos` still trail glibc. The difference is largest in throughput. Generic throughput and latency for both functions also trail glibc on [-1, 1].
- Software-FMA `erfc` still trails glibc in throughput on [8, 10].
- Ordinary `hypot` throughput was close to glibc in the generic build and slower with software FMA. The subnormal path now beats glibc on latency in all three builds. Throughput on this workload varies between runs and still trails glibc in the median. Earlier prototypes are documented in `git show dc4bcb6:HANDOFF.md`.
- The full benchmark shows software-FMA gaps for `cosh`, `lgamma`, `log2`, `atan`, `atan2`, and `tan`. The generic `lgamma` and the latency of `remainder` also trail glibc.
- Native AArch64 MPFR and performance runs still need physical hardware. The emulated tests exercise both FMA configurations and all four rounding modes.

For any further numeric change, run the generic, native, `soft-fma`, wasm, and opt-in glibc checks in `AGENTS.md`. Test all four rounding modes, verify near boundaries with MPFR, and run the 50-iteration MPFR loop in both generic and `soft-fma` builds.
