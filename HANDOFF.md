# fastmaths handoff

`AGENTS.md` sets the targets for this self-contained `no_std` library. Preserve glibc edge behavior, aim for less than 1 ULP against the true MPFR value, and measure performance through the shared benchmark harness. Exact results should raise no spurious exceptions. The libc wrappers handle any required flags the crate omits.

The numerical review starts at `75dcfa8`. The reviewed code is committed through `eb565ad` on `master`.

## Completed work

- `ab495cf` landed the in-progress exp reduction, logarithm, trig, inverse hyperbolic, and hypot fixes. It also tightened the directed MPFR tests.
- `44773a7` and `9776028` added a double-double rounding check and a 128- or 192-bit fixed-point fallback for directed `exp`, `exp2`, and `exp10`. The round-to-nearest paths retain the short table polynomial. The tests enforce a 1 ULP directed bound and compare exact bits near the normal, subnormal, and overflow boundaries.
- `d1324e2` shortened tangent reduction with FMA, accelerated table indexing, and removed the second division from the small cotangent correction. The 0.6 ULP directed bound remains in the tests.
- `483a298` simplified the Stirling correction in `lgamma` and kept the accurate fallback with an expanded error bound. `e4a9373` eliminated an unnecessary compensated subtraction from the shared `asin`/`acos` table path.
- Exact `exp10(0..=22)`, `log10(10^k)`, binary64 cube roots, and representable dyadic powers now use exact paths that avoid spurious `INEXACT`. The `log10` tests replay a regression seed for the normalized subnormal at `2^-1023`. The `pow` identities preserve signaling-NaN behavior.
- `962c58d` replaced the library's `black_box` flag triggers with volatile operations. `2908630` applied the sign of `sinh` before rounding and selected the proper directed results for tiny `sinh` and `cosh` inputs.
- `b1e0fa8` made `vs_glibc` honor `FASTMATHS_GLIBC_LIBM`. The benchmark uses `dlopen` so Rust's bundled `cbrt` cannot substitute for glibc's.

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

Run both snapshots with the same `benches/vs_glibc.rs`, explicit `FASTMATHS_GLIBC_LIBM`, and distinct target directories. Build the native (`RUSTFLAGS="-C target-cpu=native"`), generic, and `soft-fma` variants. Pin the resulting binaries to the same quiet core and alternate order across at least four rounds. Use the minimum per function. If using `git archive`, extract with `tar -m` or refresh the source mtimes. Using one target directory across archives can reuse an old executable.

Latency is the more repeatable metric. Throughput can vary with CPU frequency, contention, and code placement. Compare the glibc columns from the same run and inspect the function bodies with `objdump -d -C` and the counters with `perf stat -e instructions,cycles` when a regression persists.

## Validation

- Release MPFR suites passed in generic, native FMA, and `soft-fma` builds. The generic and `soft-fma` suites each passed all 50 full iterations at `2908630`. After the final performance adjustments, the `sinh` and `pow` tests each passed another 50 iterations in both configurations.
- Debug tests, both wasm profiles under wasmtime, and the MPFR-backed opt-in glibc checks passed on the final tree. Formatting, docs with warnings denied, and the generic, x86-64-v3, wasm, and aarch64 Clippy checks passed.
- Exact-result sweeps passed for 624,192 signed and scaled cubes and 16,714 powers in all four modes. Each sweep checked IEEE exception flags in generic and `soft-fma` builds.

A standalone 256-bit MPFR survey for the exp family matched the directed result bit for bit on 651,751 inputs per function in generic and `soft-fma` builds. It sampled random inputs and points near multiples of ln(2) and the range boundaries. The tangent survey measured at most 0.584 ULP in the four modes across native, generic, and `soft-fma` builds. The optional non-MPFR glibc distribution test reports a two-step `lgamma(-3.097567448102751)` discrepancy on this machine. The same input produces the same discrepancy at `75dcfa8`. The MPFR-backed glibc distribution checks pass.

Give each repeated test loop a dedicated `CARGO_TARGET_DIR`. Cargo can otherwise replace the executable while the loop still points to it.

## Remaining work

- The strict directed 1 ULP target still needs work for `pow`, `sinh`, `cosh`, `tgamma`, the logarithms, and inverse hyperbolics. The relaxed regression bounds in `src/lib.rs` record the current limits. A fixed-point `ln`/`log2`/`log10` prototype matched MPFR bit for bit on 452,316 inputs per function in the directed modes. It remains experimental because generic `ln` throughput regressed by more than 30% with the mode probe.
- `asin`/`acos` still have a dependent square-root and residual division. A finer polynomial table and a faster correction are candidates, with the existing CORE-MATH worst cases as regression coverage.
- Check the remaining no-FMA costs in `hypot`, `log1p`, and `erfc`. The `erfc` accurate fallback relies on software FMA to preserve its small error bound. The wasm `f64_sqrt` intrinsic remains unstable on stable Rust, so wasm continues to use the portable square root.
- Some exact `hypot` cases still raise `INEXACT` when intermediate squares round. The exact residual determines the final value after those operations have raised the flag.
- The crate permits missing exception flags where the libc wrappers supply them. Examples include `ln(0)`, `log1p(-1)`, `pow(0, negative)`, and `lgamma` at its poles. Keep the tested `fmax(+0, -0)` and signed-zero `remainder` behavior.
- AArch64 compilation is covered by cross-target Clippy. Run the native aarch64 MPFR matrix in CI or on suitable hardware.

For any further numeric change, run the generic, native, `soft-fma`, wasm, and opt-in glibc checks in `AGENTS.md`. Test all four rounding modes, verify near boundaries with MPFR, and run the 50-iteration MPFR loop in both generic and `soft-fma` builds.
