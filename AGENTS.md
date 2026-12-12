# Repository Guidelines

## Project Goals (glibc Parity + Speed)

This crate aims to implement **fast, correct** replacements for glibc `libm` routines like `exp`, `log/ln`, `sin`, and `cos`. Changes should target:

- **Behavior parity with glibc** across edge cases (NaNs, `±0.0`, `±∞`, subnormals, huge arguments, and rounding where applicable).
- **Accuracy Target:** Math functions should aim for an error of < 1.0 ULP relative to the true value (verified using MPFR as the reference).
- **Performance parity or better** than the system glibc implementation on supported targets (ideally faster).
- **No System Libm:** Deferring to or use of the system's `libm` (e.g., calling `f64::sin` or similar within the implementation) is not allowed. The crate must provide its own self-contained implementations.

## Project Structure & Module Organization

- `Cargo.toml` / `Cargo.lock`: Rust crate metadata (edition **2024**) and dependency lockfile.
- `src/lib.rs`: Crate entry point (re-exports `src/math`) and the main test suite (references, MPFR, rounding modes, flags, glibc comparisons, proptests).
- `src/math/`: The `f64` routines, one module per function family (table-driven/bit-level, `no_std`), with inline `#[cfg(test)]` modules.
- `src/math/f32/`: The `f32` family (`fastmaths::f32`): fast binary64 kernels (`kernels.rs`, generated data in `kernel_data.rs`), the wrappers that narrow them, and the MPFR-generated hard cases (`hard_cases.rs`).
- `src/math/ext/`, `src/math/f80/`, `src/math/f128/`: Opt-in software extended precision (features `f80`, `f128`): the shared 192-bit engine and the two formats.
- `src/worst_cases.rs`: Hard-to-round inputs (CORE-MATH lists) used by the tests.
- `tests/`: Integration tests (`mpfr_exp.rs`, `range_flags.rs`) and the opt-in exhaustive `f32` check (`exhaustive_f32.rs`).
- `benches/`: `vs_glibc.rs` (per-call throughput/latency against glibc), per-function Criterion benches (`bench_*.rs`), shared helpers in `benches/common/`.
- `proptest-regressions/`: Saved proptest failure seeds (committed; replayed on every run).
- `target/`: Build artifacts (ignored by Git).

## Build, Test, and Development Commands

- `cargo build` / `cargo build --release`: Compile the crate (debug/release).
- `cargo test`: Run the tests (`src/lib.rs`, inline modules in `src/math/`, `tests/`); without `mpfr` the references are the system libm.
- `cargo bench --bench vs_glibc`: Compare with glibc (see below); `cargo bench --bench bench_<fn>` for one function's Criterion bench.
- `cargo fmt`: Auto-format Rust code with `rustfmt`.
- `cargo clippy --all-targets --all-features`: Lint for correctness/performance issues.
- `cargo doc --no-deps`: Generate local API docs.

### Build configurations

Plain `cargo` builds are generic x86-64 (FMA detected at run time), which is what downstream crates get; the repo sets no `target-cpu`. Code paths differ by CPU feature, so validate numeric changes in all of:

- generic: `cargo test --release --features mpfr`
- FMA assumed: `RUSTFLAGS="-C target-cpu=native" cargo test --release --features mpfr` (or `x86-64-v3`)
- no FMA: `cargo test --release --features mpfr,soft-fma`
- wasm: `CARGO_TARGET_WASM32_WASIP1_RUNNER="wasmtime --dir=." cargo test --target wasm32-wasip1`

Add `,f80,f128` to the features to build and test the extended-precision modules (their tests only compile with the features; CI runs them).

CI (`.github/workflows/ci.yml`) runs these plus aarch64. Compare speed with glibc using `taskset -c 2 cargo bench --bench vs_glibc`, the generic build that downstream crates get (add `RUSTFLAGS="-C target-cpu=x86-64-v3"` or `native` only to measure a build that assumes FMA; throughput and latency per call, through function pointers; inlined calls in a benchmark loop distort results, and glibc must be loaded with dlopen because the Rust toolchain bundles its own `cbrt`, which a plain `extern "C"` declaration links instead).

## Benchmarking & glibc Inspection Tools

- Use `benches/vs_glibc.rs` to validate wins and catch regressions; the Criterion benches compare `fastmaths::*` with glibc loaded by dlopen (`FASTMATHS_GLIBC_LIBM` selects the libm), both called through black-boxed function pointers.
- For building a reference glibc with AVX/FMA optimizations, use:
    - `./build_libm.sh` (builds libm from source with `-march=native`)
- When debugging parity/perf vs glibc, inspect the system `libm.so.6` or the newly built one with:
    - `nm -D /path/to/libm.so.6 | rg ' (exp|log|sin|cos)$'` (symbol discovery)
  - `objdump -d -C /path/to/libm.so.6` (assembly inspection)

## Coding Style & Naming Conventions

- Formatting: run `cargo fmt` and avoid manual reflow of large constant tables.
- Indentation: 4 spaces; follow standard Rust conventions (`snake_case` fns/modules, `CamelCase` types).
- Low-level math code may use targeted `#[allow(...)]` for readability/perf; keep allowances minimal and scoped.

## Testing Guidelines

- Prefer unit tests close to the code under test (inline `#[cfg(test)]` modules).
- Name tests descriptively (e.g., `exp_matches_std_for_small_inputs`).
- When adding numeric tests, include edge cases: `±0.0`, subnormals, `NaN`, `±∞`, and large-magnitude arguments.
- Exact and correctly rounded functions are compared bit for bit; never weaken an existing assertion.
- **`f32` kernels:** a change to `src/math/f32/kernels.rs`, its data, or a band must pass the exhaustive 2^32 check for the functions it touches, with and without `soft-fma` (each kernel has an FMA form and a plain form): `FASTMATHS_F32_FUNCS=sin,cos cargo test --release --features mpfr --test exhaustive_f32 -- --ignored --nocapture --exact exhaustive::exhaustive_f32_all_modes` (about half a minute per function).
- **MPFR Validation:** Accuracy tests using the `mpfr` feature must be run in a loop of at least 50 iterations locally to ensure thorough validation across the input distribution. CI's loop (2 iterations) is only a smoke run.

## MPFR Proptest Loop Verification

- Use the loop runner to validate repeated MPFR proptest runs and fail fast on regressions:
    - `scripts/run_mpfr_proptest_loop.sh 50` (run count, default 10; optional second argument: a test filter)
    - Parallel by default (`PARALLEL=...`, default half the CPUs); `PROPTEST_CASES` (default 100000); `MODE=debug|release`; `FEATURES=soft-fma` adds features to `mpfr`
    - Logs are saved under `proptest-runs/` (override with `LOG_DIR=/path`)

## Commit & Pull Request Guidelines

- Use Conventional Commits (`feat: …`, `fix: …`, `perf: …`, `docs: …`).
- PRs should include: a short problem statement, the approach, and how it was validated (commands + key outputs).
- For behavior/perf changes in math code, include before/after accuracy notes or benchmark results (if available).
