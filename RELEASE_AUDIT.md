# `fastmaths` Pre-Release Audit Report

## 1. Reproducibility & Environment Snapshot

| Field | Value |
|---|---|
| Repository | `/home/wbright/projects/fastmaths` |
| Commit | `70cacc2833f200fb24c622e67bf2f99583858a99` (`fix: correct libm rounding and range flags at numerical boundaries`) |
| Local changes prior to audit | Clean working tree (`git status --short` empty; this report file is the only addition) |
| Rust toolchain | `rustc 1.98.1 (48a29cea 2026-09-01)`, `cargo 1.98.1 (797e8a9bc 2026-08-05)` |
| MSRV verified | `rustc 1.86.0` (`cargo +1.86.0 check --locked --lib --no-default-features`) |
| Installed Rust targets | `x86_64-unknown-linux-gnu`, `aarch64-unknown-linux-gnu`, `aarch64-apple-darwin`, `wasm32-wasip1` |
| CPU | AMD Ryzen 9 5950X 16-Core Processor (32 hardware threads; SSE2, SSE4.1, SSE4.2, AVX, AVX2, FMA) |
| OS / Kernel | Linux `7.0.0-44-generic` (`#44~24.04.1-Ubuntu SMP PREEMPT_DYNAMIC x86_64`) |
| Reference glibc | Ubuntu GLIBC `2.39-0ubuntu8.12` (`/usr/lib/x86_64-linux-gnu/libm.so.6`, confirmed via `dlsym`/`dlvsym` to resolve default `@@GLIBC_2.29`/`2.35`/`2.39` and FMA IFUNCs) |
| Wasm runtime | `wasmtime v36.0.2` (found locally outside `PATH`) |
| Unverified environments | Runtime execution on real `aarch64` hardware, big-endian targets, 32-bit `x86` (`i586`/`i686`), Windows, macOS, and exhaustive (non-sampled) proof over all `2^64` inputs |

---

## 2. Release Verdict

### **Verdict: NOT READY for first public release as currently licensed, packaged, and documented.**

The core numerical engineering is unusually strong — all 10 validation test configurations pass, **150 full runs (3 × 50 iterations × 100,000 cases/test)** of the MPFR proptest loop pass across `generic`, `native`, and `soft-fma`, and production builds contain **zero calls to system `libm`** across all 6 inspected targets. However, four release-blocking issues prevent publishing `v0.1.0` today:

### Release Blockers (Must Fix Before Publish)

1. **[BLOCKER — Legal / Licensing] LGPL-2.1+ code and tables published under `license = "MIT"`, plus missing mandatory third-party copyright notices**
   - `Cargo.toml:8` declares `license = "MIT"` and `LICENSE` attributes copyright solely to `Copyright (c) 2026 fastmaths contributors`.
   - **Incompatible LGPL-2.1+ code/tables directly ported from glibc**:
     - `src/math/sincos_tab.rs:6-142`: verbatim table from glibc `sysdeps/ieee754/dbl-64/sincostab.c` (IBM Accurate Mathematical Library, **LGPL-2.1+**).
     - `src/math/utan_tables.rs:1-947` and `src/math/tan.rs:3-5`: verbatim tables/coefficients (`UTAN_D*`, `UTAN_E*`, `UTAN_G*`, `UTAN_XFG`) and kernels from glibc `utan.h`/`utan.tbl`/`s_tan.c` (IBM, **LGPL-2.1+**).
     - `src/math/trig.rs:3-4, 165-225, 650-965`: direct port of IBM `branred`, `TOVERP`, `do_sin`, `do_cos` from glibc `branred.c`/`s_sin.c` (**LGPL-2.1+**).
     - `src/math/remquo.rs:248-309`: `remquo_via_fmod` is ported from glibc `s_remquo.c` (**LGPL-2.1+**; note MIT `musl` and BSD FreeBSD `msun` have similar algorithms, but the file explicitly cites glibc).
   - **Sun `fdlibm` notice missing (mandatory preservation)**: `src/math/trig.rs:5, 20-583` (`TWO_OVER_PI`, `rem_pio2`, `kernel_rem_pio2`, `kernel_sin`, `kernel_cos`) and `src/math/mod.rs:252-289` (`scalbn_internal`) omit the required Sun Microsystems copyright/permission notice.
   - **MIT upstream notices missing (mandatory preservation)**: CORE-MATH ports (`atanh.rs`, `atanh_data.rs`, `erf.rs`, `erf_data.rs`, `erfc_data.rs`, `gamma.rs`), Arm `optimized-routines` tables (`exp.rs`, `exp2.rs`, `log.rs`, `pow.rs` — currently attributed in comments to glibc rather than Arm's MIT upstream), and `musl` (`fma.rs`) omit required upstream copyright notices. (Only `cbrt.rs` and `worst_cases.rs` properly include upstream notices.)
2. **[BLOCKER — Numerical Contract Violation] `tanh` exceeds `1.0 ULP` in directed rounding modes across all builds (`generic`, `native`, `soft-fma`)**
   - `src/math/tanh.rs:65-70` evaluates a low-precision polynomial on `[2^-55, 2^-13)` with no interval check or fallback.
   - **Confirmed reproducer (`generic`, `native`, and `soft-fma`)**:
     - `x = f64::from_bits(0x3f10_001c_ca98_fec4)` in `FE_UPWARD` returns `0x3f10_001c_ca43_a7a3` instead of `0x3f10_001c_ca43_a7a2` (**`1.000000000000744 ULP`** error vs 256-bit MPFR).
     - `-x = f64::from_bits(0xbf10_001c_ca98_fec4)` in `FE_DOWNWARD` returns `0xbf10_001c_ca43_a7a3` instead of `0xbf10_001c_ca43_a7a2` (**`1.000000000000744 ULP`**).
   - Directly violates the README/crate-doc claim of *"strictly below 1 ULP for finite results in all four rounding modes"*.
3. **[BLOCKER — Target Correctness] Big-endian corruption in `SINCOS_TAB` (`src/math/sincos_tab.rs:122-128`)**
   - `assemble_u64` branches on `cfg!(target_endian = "little")` and swaps `hi`/`lo` words on big-endian targets, even though `SINCOS_TAB_U32` always stores `(lo, hi)` pairs and `f64::from_bits` always expects logical IEEE-754 bit order. Every entry is corrupted on big-endian targets (e.g., `cos(0) = 1.0` becomes `0x0000_0000_3ff0_0000 ≈ 5.3e-315`), completely breaking `sin`, `cos`, and `sincos`.
4. **[BLOCKER — Packaging Hygiene] Internal/dev artifacts ship in `cargo package`**
   - `Cargo.toml:14` excludes only `["proptest-runs/**", "runner.log", "glibc/**", "target/**"]`.
   - `cargo package --list` shows **145 files** including `HANDOFF.md` (59 KB internal development/AI handoff log), `AGENTS.md`, `build_libm.sh`, `scripts/`, `rust-toolchain.toml`, `.github/workflows/ci.yml`, and `proptest-regressions/lib.txt`.

If those four blockers are resolved (and either the medium flag/constant-folding defects are fixed or public claims are narrowed to match actual behavior), the crate will be in strong shape for a `0.1.0` release.

---

## 3. Crate Surface Inventory

### Exported API (62 functions + 5 constants, `#![no_std]`)

- **Exponential (4):** `exp`, `exp2`, `exp10`, `expm1`
- **Logarithmic (4):** `ln`, `log2`, `log10`, `log1p`
- **Trigonometric (8):** `sin`, `cos`, `tan`, `sincos`, `asin`, `acos`, `atan`, `atan2`
- **Hyperbolic (6):** `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh`
- **Power & Root (4):** `pow`, `sqrt`, `cbrt`, `hypot`
- **Special (4):** `erf`, `erfc`, `lgamma`, `tgamma`
- **Rounding (10):** `floor`, `ceil`, `trunc`, `round`, `rint`, `nearbyint`, `lrint`, `llrint`, `lround`, `llround`
- **Remainders (3):** `fmod`, `remainder`, `remquo`
- **Scaling & Decomposition (7):** `frexp`, `ldexp`, `scalbn`, `scalbln`, `logb`, `ilogb`, `modf`
- **Misc (7):** `fma`, `fdim`, `fmax`, `fmin`, `nextafter`, `copysign`, `fabs`
- **Classification (5 fns + 5 consts):** `fpclassify`, `FP_NAN` (0), `FP_INFINITE` (1), `FP_ZERO` (2), `FP_SUBNORMAL` (3), `FP_NORMAL` (4), `isfinite`, `isinf`, `isnan`, `signbit`

### Cargo Features (`Cargo.toml:19-21`)
- `soft-fma`: disables hardware FMA paths at compile time (`fma_available()` becomes `false`).
- `mpfr = ["rug"]`: test-only MPFR oracle feature, declared as an optional regular dependency (`rug = "1.24"`, pulls in LGPL-3.0 `gmp-mpfr-sys` + `std` if enabled; not intended for downstream crates).

### Dispatch & Target-Specific Paths
- **FMA (`dispatch_fma!`, `src/math/mod.rs:14-27, 186-198`):**
  - `x86_64`/`x86` with `+fma` (e.g., `-C target-cpu=native` or `x86-64-v3`): compile-time `HW = true` using `_mm_fmadd_sd` (`arch/x86.rs:5-17`).
  - Generic `x86_64`/`x86` (without `+fma`): cached atomic CPUID + XGETBV check (`fma_detected`, verifying FMA + AVX + OSXSAVE + XCR0[2:1]) dispatching to `#[target_feature(enable = "fma")] *_fma` with inline asm `vfmadd213sd` (`fma_hw_with_flags`, `arch/x86.rs:25-39`).
  - `aarch64`: compile-time `HW = true` using inline asm `fmadd`/`fnmsub`/`fmsub` (`arch/aarch64.rs:2-54`).
  - `soft-fma`, `wasm32`, and all other architectures: compile-time `HW = false` (Dekker/masked-26-bit double-double + `fma_soft`).
- **Rounding mode & flags (`arch/mod.rs`, `utils.rs`):**
  - `x86_64` / `x86+sse2`: reads MXCSR via `stmxcsr`; `rounds_to_nearest()` probes via opaque inline asm + two FP adds.
  - `aarch64`: reads FPCR via `mrs fpcr`.
  - `wasm32` & other targets: `HAS_ROUNDING_MODE = false`, assumes round-to-nearest.
- **Hardware instructions outside FMA:**
  - `sqrt`: `vsqrtsd`/`sqrtsd` (`x86_64`/`x86+sse2`), `fsqrt` (`aarch64`), `f64x2_sqrt` (`wasm32+simd128`), software `sqrt_portable` elsewhere.
  - `floor`/`ceil`/`trunc`: `_mm_round_sd` on `x86`/`x86_64` **only** with compile-time `+sse4.1`; bit-level elsewhere (including generic `x86_64` and `aarch64`).
  - `nearbyint`: `_mm_round_sd` with compile-time `+sse4.1` or runtime `sse41_detected()` on `x86`/`x86_64`; `nearbyint_bits` elsewhere (including `aarch64`).
  - `lrint`/`llrint`: `cvtsd2si` (`x86_64`), `frintx`+`fcvtzs` (`aarch64`), software elsewhere.
  - `lround`/`llround`: bit-level + `cvttsd2si` (`x86_64`), `fcvtas` (`aarch64`), software elsewhere.
  - `fmod`/`remainder`/`remquo`: 128/64 `div` asm on `x86_64`, `u128`/chunked `u64` elsewhere.
  - `asin`: `_mm_rsqrt_ss` fast residual on `x86_64` FMA.

### Shared Numerical Kernels & Static Footprint
- Shared kernels: `Fixed<3>`/`Fixed<4>` 192/256-bit fixed-point (`fixed.rs`), `exp_precision` (`exp_directed`, `pow_directed`, `hyperbolic_directed`), `log_precision` (`finish_log`, `asinh_directed`, `atanh_directed`, `finish_acosh`), `arc_precision` (`finish_half_angle`, `finish_atan`, `atan_directed`), `gamma_precision` (`gamma_directed`), `exp_core`/`exp_dd`/`exp_pair_dd` (`exp.rs`), `exp_add_dd` (`expm1.rs`), `ln_dd`/`ln_of_dd`/`ln1p_near1` (`log.rs`), `reduce_for_sincos`/`rem_pio2` (`trig.rs`), `utils::{two_sum, fasttwosum, mla, mul_err, mul_err_approx, square_err_approx, residual, round_tiny, round_constant_away, overflow, underflow, div_by_zero, domain_nan, domain_nan2}`.
- Total compiled release `.text + .rodata` size (`size -t` across `.rlib` objects): **487.5 KiB** (`generic` x86_64) / **451.5 KiB** (`native` x86_64).
- Largest `.rodata` lookup tables:
  - `erfc` family: **107.6 KiB** (`ERFC_DIRECT` 40 KiB [soft-FMA only], `ERFC_NEAR` 19.4 KiB, `ERFC_TAIL` 16 KiB [soft-FMA only], `ERFCX` 11.8 KiB, `ERFCX_SOFT` 11.8 KiB [soft-FMA only], `ERFC_EXP_SOFT` 2 KiB [soft-FMA only], `E2`/`TACC`/`EXCEPTIONS*` 6.6 KiB) — **69.8 KiB of soft-FMA-only tables remain linked into default generic x86-64 builds**.
  - `erf_data`: **23.8 KiB** (`C_GRID`, `C2`, `P`, `EXCEPTIONS*`).
  - `log` family: **23.0 KiB** (`LOG1P_TABLE` 14 KiB [soft-FMA only], `LOG_*`/`LOG2_C`/`LOG10_C`/`LOG10_EXACT` 9 KiB).
  - `gamma`: **18.8 KiB** (57 tables + `STIRLING`).
  - `expm1::DYADIC`: **16.0 KiB**.
  - `asinh::table::COEFFICIENTS`: **11.3 KiB**.
  - `invtrig_data`: **15.1 KiB** in generic x86_64 (`ASIN_G` + `ASIN_G_GRID` = 9.1 KiB, `ATAN_GRID` 3.5 KiB, `ATAN_I64`/`ACOT_I64` 2.0 KiB).
  - `trig`/`tan`: **9.0 KiB** (`UTAN_XFG` 4.4 KiB, `SINCOS_TAB` 3.4 KiB, `TOVERP`/`TWO_OVER_PI`/etc. 1.1 KiB).
  - `pow`: **3.0 KiB**; `exp`: **2.0 KiB**.

---

## 4. Per-Routine Evidence Table

**Methodology for table values:**
- **Accuracy (sampled)**: Independent 256-bit MPFR sweep (`5,000` log-uniform/domain-targeted inputs × 4 rounding modes in both `generic` and `soft-fma`, plus targeted seam/adversarial probes and 3 × 50-iteration MPFR proptest loops). Note: in directed rounding modes, even a correctly rounded function has distance up to `1 - ε` ULP (`0.999999...`, printed as `1.000000` at 6 decimals unless strictly `>= 1.0`).
- **Performance (`vs_glibc`)**: Pinned-core (`taskset -c 2`) median paired ratio `fastmaths / glibc 2.39` (`< 1.00` = faster, `> 1.00` = slower) formatted as `thr / lat` for **Native (`-C target-cpu=native`)** and **Generic (default downstream build)** on Ryzen 9 5950X. Functions marked `not measured` are absent from `vs_glibc.rs` (only present in biased Criterion benches — see §6).
- **Configs covered**: `G`=generic x86_64+MPFR, `N`=native x86_64+MPFR, `S`=soft-fma x86_64+MPFR, `W`=wasm32-wasip1 (runtime under wasmtime, no MPFR), `A`=aarch64 (compile/clippy only — **runtime unverified**).

| Routine | Accuracy Contract & Tested | Worst Observed Error (RN / Directed, hex input) | glibc 2.39 Behavior / Flag Differences | Perf Ratio `fast/glibc` `thr / lat` (Native \| Generic) | Configs | Key Gaps / Issues |
|---|---|---|---|---|---|---|
| `exp` | `<1 ULP` 4 modes; MPFR sweep+proptest+WC | RN `0.499999` (`0xbe0e9a3ae03a8df2`); DIR `<1.0` | Matches flags on x86_64; aarch64 before-rounding tininess gap | `0.61–0.74 / 1.07` \| `0.74 / 1.00` | G,N,S,W,(A) | `ptest_exp` MPFR-only; native latency 1.07× slower |
| `exp2` | `<1 ULP` 4 modes; MPFR+proptest+WC | RN `0.501485` (`0xbf9cc3da8c759e68`); DIR `0.999951` | **Missing `FE_UNDERFLOW` in RN** on inexact subnormals (e.g. `-1023.5`); no UNF on exact `-1023.0` (stricter than glibc); aarch64 tininess gap | `0.61–0.64 / 1.00–1.01` \| `0.73 / 1.00` | G,N,S,W,(A) | Confirmed RN `FE_UNDERFLOW` bug (`exp2.rs:47-68`) |
| `exp10` | `<1 ULP` 4 modes; MPFR+proptest+WC | RN `0.500774` (`0x3fb65a485eba0cb3`); DIR `<1.0` | **Missing `FE_UNDERFLOW` in RN** on `[-350, -307.65]` (incl. full underflow to `0.0` at `-330.0`, `-349.0`); aarch64 tininess gap | `0.79–0.89 / 1.02` \| `0.83 / 1.02` | G,N,S,W,(A) | Confirmed RN `FE_UNDERFLOW` bug; no FMA path; proptest caps at `±308` |
| `expm1` | `<1 ULP` 4 modes; MPFR+proptest+WC | RN `0.499982` (`0x3de01aee55c67e84`); DIR `<1.0` | Parity on tested inputs | `0.82–0.83 / 0.71` \| `1.03 / 0.82` (`tiny`: `1.14 / 0.93`; `wide`: `0.80 / 0.63`) | G,N,S,W,(A) | No fixed-point fallback for `\|x\|>1`; proptest caps at `±50` |
| `ln` | `<1 ULP` 4 modes; MPFR+proptest+WC | RN `0.499880` (`0x3d0667cb42356109`); DIR `0.999919` | Parity on tested inputs | `0.84–0.85 / 0.91` \| `1.00 / 0.92` | G,N,S,W,(A) | Soft-FMA 1.15×/1.24× slower |
| `log2` | `<1 ULP` 4 modes; MPFR+proptest+WC | RN `0.499966` (`0x29895de0a75f60e1`); DIR `0.999866` | Parity on tested inputs | `0.92 / 1.09` \| `1.09 / 1.07` | G,N,S,W,(A) | Slower than glibc in generic (`1.09×/1.07×`) & native lat (`1.09×`) |
| `log10` | `<1 ULP` 4 modes; MPFR+proptest+WC | RN `0.499912` (`0x7d89dcd22d60d2d5`); DIR `0.999947` | Parity on tested inputs | `0.61 / 0.66` \| `0.72 / 0.69` | G,N,S,W,(A) | Missing from `glibc_distribution_ulps` log-unif |
| `log1p` | `<1 ULP` 4 modes; MPFR+proptest+WC | RN `0.499862` (`0x7a59ffc70f871d3f`); DIR `0.999983` | Parity on tested inputs (minor `0.5+2^-54` ULP at `-2^-52` RN tie) | `0.91 / 0.79` \| `1.01 / 0.77` | G,N,S,W,(A) | 14 KiB `LOG1P_TABLE` soft-FMA-only linked in generic |
| `sin` | `<1` RN / `<=0.6` DIR; MPFR+proptest+WC | RN `0.507271` (soft-fma `0x3fc171da705fdfa3`); DIR `0.527849` | **Missing `FE_UNDERFLOW\|FE_INEXACT` on subnormals** (`0x1`..`0x000fffffffffffff`); snaps toward RN in directed modes like glibc | `0.78–0.79 / 1.00` \| `0.84 / 0.97` (`huge`: `0.86 / 0.91` \| `0.90 / 0.95`) | G,N,S,W,(A) | **LGPL-2.1+ table/code; big-endian broken**; subnormal flags; proptest caps `±1e20` |
| `cos` | `<1` RN / `<=0.6` DIR; MPFR+proptest+WC | RN `0.516755` (soft-fma `0xc47c3d0099321f56`); DIR `0.536393` | Parity on subnormals (`NONE` matches glibc 2.39) | `0.77–0.81 / 0.99–1.01` \| `0.86 / 0.97` (`huge`: `0.92 / 0.93` \| `0.95 / 0.96`) | G,N,S,W,(A) | **LGPL-2.1+ table/code; big-endian broken**; no small-angle fast path |
| `tan` | `<1` RN / `<=0.6` DIR; MPFR+proptest+WC | RN `0.507411` (`0xc33f74662b5ad6fa`); DIR `0.552283` | **Missing `FE_UNDERFLOW\|FE_INEXACT` on subnormals** | `0.74 / 0.92–0.93` \| `0.88 / 0.93` (`huge`: `1.00 / 1.01–1.02` \| `1.00 / 1.03`) | G,N,S,W,(A) | **LGPL-2.1+ `UTAN_XFG`/code**; subnormal flags; proptest caps `±1e6` (skips Payne-Hanek) |
| `sincos` | `<1` RN / `<=0.6` DIR; bitwise eq `sin`/`cos` | Same as `sin`/`cos` (`.c` DIR `0.533055`) | **Missing `FE_UNDERFLOW\|FE_INEXACT` on subnormals** | `0.81–0.84 / 0.88–0.89` \| `0.87 / 0.87` *(API diff: tuple vs out-ptrs)* | G,N,S,W,(A) | **LGPL-2.1+; big-endian broken**; duplicates table+poly work; omitted from `no_spurious` & glibc dist |
| `asin` | `<1 ULP` 4 modes; MPFR+proptest+WC | RN `0.499978` (`0x3fc5f4cff5f7ef4e`); DIR `<1.0` | **`asin(±1.0)` constant-folds in `native`/`soft-fma`** (wrong in `RU`/`RD`, drops `INEXACT`) | `1.05–1.08 / 1.06–1.07` \| `1.20 / 1.07` | G,N,S,W,(A) | Slower than glibc in **both** native & generic; constant-fold bug (`asin.rs:210`) |
| `acos` | `<1 ULP` 4 modes; MPFR+proptest+WC | RN `0.499901` (`0xbe08a3411cb6f4aa`); DIR `0.999895` | Parity on tested inputs | `0.93–0.96 / 1.02–1.03` \| `1.06 / 1.04` | G,N,S,W,(A) | Generic 1.06×/1.04× slower; 9.1 KiB duplicate `ASIN_G*` tables in generic |
| `atan` | `<1 ULP` 4 modes; MPFR+proptest+WC | RN `0.499807` (`0xc149237ea6ecfcd1`); DIR `<1.0` | Parity on tested inputs | `0.93–0.94 / 0.90` \| `1.06 / 0.91` | G,N,S,W,(A) | Generic thr 1.06× slower; soft-FMA 1.68× slower |
| `atan2` | `<1 ULP` 4 modes; MPFR+proptest+WC+CF | RN `0.499839`; DIR `0.999991` | Parity on tested inputs | `0.78–0.79 / 0.87–0.88` \| `0.82 / 0.91` (`mix_down/up/zero`: `1.22 / 1.39` \| `1.22 / 1.27`) | G,N,S,W,(A) | Directed-mode perf 1.22–1.39× slower than glibc; fragile `Fixed::rounded_bits` at `ex-ey==64` |
| `sinh` | `<1 ULP` 4 modes; MPFR+proptest+WC | RN `0.500695` (`0x405119d95687f4c0`); DIR `<1.0` | More accurate than glibc (`glibc` ~1.6 ULP) | `0.54 / 0.55` \| `0.60 / 0.56` | G,N,S,W,(A) | Clean |
| `cosh` | `<1 ULP` 4 modes; MPFR+proptest+WC | RN `0.499706` (`0xbf7d159824c38136`); DIR `<1.0` | Parity on tested inputs | `1.01–1.02 / 1.10–1.11` \| `1.15 / 1.12` | G,N,S,W,(A) | Slower than glibc in native, generic, & soft-FMA (2.05×); proptest caps `±100` |
| `tanh` | `<1 ULP` 4 modes; MPFR+proptest+WC | RN `0.499977`; **DIR `1.000000000000744` (`RU 0x3f10001cca98fec4`)** | Exceeds 1.0 ULP in directed modes on `[2^-55, 2^-13)` | `0.68–0.69 / 0.65` \| `0.77 / 0.67` | G,N,S,W,(A) | **BLOCKER: Confirmed >1.0 ULP bug (`tanh.rs:65-70`)**; `[0.25, 19.06)` also lacks fallback |
| `asinh` | `<1 ULP` 4 modes; MPFR+proptest+WC | RN `0.499873` (`0x5394d58d87b378ec`); DIR `<1.0` | More accurate than glibc | `0.63–0.64 / 0.57` \| `0.80 / 0.56` | G,N,S,W,(A) | Missing from `glibc_distribution_ulps` |
| `acosh` | `<1 ULP` 4 modes; MPFR+proptest+WC | RN `0.499926` (`0x6e4eef9071ba23fd`); DIR `0.999941` | More accurate than glibc | `0.72 / 0.57` \| `0.93 / 0.58` | G,N,S,W,(A) | Missing from `glibc_distribution_ulps` |
| `atanh` | `<1 ULP` 4 modes; MPFR+proptest+WC | RN `0.500217` (`0x3fd46c159ea9ff71`); DIR `<1.0` | Parity on tested inputs | `0.59–0.60 / 0.66` \| `0.72 / 0.68` | G,N,S,W,(A) | Missing CORE-MATH MIT notice |
| `erf` | `<1 ULP` 4 modes; MPFR-only+WC | RN `0.499685` (`0x3ca7cf5e6105635e`); DIR `<1.0` (with `black_box`) | **`erf(10.0)` constant-folds in `native`/`soft-fma`** to `1.0 [NONE]` (1.0 ULP wrong in `RD`/`RZ`, drops `INEXACT`) | `0.63 / 0.79–0.80` \| `0.75 / 0.81` | G,N,S,W,(A) | Constant-fold bug (`erf.rs:196`); non-MPFR tests minimal; missing CORE-MATH notice |
| `erfc` | `<1 ULP` 4 modes; MPFR-only+WC | RN `0.499955` (`0x4030c19300cc96b3`); DIR `<1.0` | Parity on tested inputs | `0.72–0.73 / 0.74` \| `0.90 / 0.82` (`neg`/`near`/`dir`/`tail`: `0.57–0.74` native, `0.70–0.91` generic) | G,N,S,W,(A) | 107.6 KiB table footprint (69.8 KiB soft-FMA-only in generic); missing CORE-MATH notice; no `ERFCX` generator |
| `lgamma` | `<1 ULP` 4 modes; MPFR-only+WC | RN `0.499963`; DIR `0.999985` (50k check `0x40521b424b230b99`) | No `signgam`/`lgamma_r` API; `as_lgamma_accurate_dd` constant-folds RN check (`gamma.rs:5533,5551`) | `1.13–1.15 / 1.04–1.05` \| `1.36 / 1.06` (`reflect`: `0.55 / 0.59` \| `0.62 / 0.62`) | G,N,S,W,(A) | Slower on positive inputs (1.13–1.36×); constant-folded RN check; proptest caps `[-184,172]` |
| `tgamma` | `<1 ULP` 4 modes; MPFR-only+WC | RN `0.500477` (`0xc033da94bd4af398`); DIR `0.999922` | Parity on x86_64; potential aarch64 before-rounding tininess gap (`gamma.rs:4942`) | `0.43 / 0.55` \| `0.55 / 0.56` (`reflect`: `0.49–0.50 / 0.52–0.53` \| `0.67 / 0.63`) | G,N,S,W,(A) | Missing CORE-MATH notice; latent overflow-flag issue in `gamma_precision.rs:141` |
| `pow` | `<1 ULP` 4 modes; MPFR+proptest+WC | RN `0.504547`; DIR `<1.0` | Parity on x86_64 (`pow(2,-1075)`, `pow(2,1024)` verified all 4 modes); aarch64 tininess gap | `0.87 / 0.98` \| `0.97 / 1.05` | G,N,S,W,(A) | Fast path rejects half/int `y` (`iy as u32 == 0`); proptest base caps `[-10,10]` |
| `sqrt` | Correctly rounded (bit-exact); MPFR+proptest | `0.0` (bit-exact; max dist `0.499936` RN / `0.999826` DIR) | Matches x86_64/aarch64; **`sqrt_portable` is RN-only + spurious INEXACT** | `0.56 / 0.97` \| `0.56 / 0.98` | G,N,S,W,(A) | `sqrt_portable` breaks directed-mode/flag claims on non-hw targets (`riscv64`, `armv7`, `i586`) |
| `cbrt` | Correctly rounded (bit-exact); MPFR+proptest+WC | `0.0` (bit-exact; max dist `0.499823` RN / `0.999994` DIR; 116k near-8 hard cases exact) | Exact-cube check avoids glibc's spurious INEXACT | **`1.53 / 0.90`** \| **`1.12 / 0.96`** (soft-fma `1.26 / 1.17`) | G,N,S,W,(A) | **1.53× slower native throughput** due to hot-path `exact_cube` call (~7% of calls); `cbrt_hard_case::<false>` uses broken Veltkamp `mul_err`; dead lines `190-197` |
| `hypot` | `<1 ULP` 4 modes; MPFR+proptest+WC | RN `0.499317`; DIR `<1.0` | Matches `hypot(inf, sNaN/qNaN)`; latent `kernel_tiny` underflow flag guard (`hypot.rs:205`) | `0.89 / 0.66–0.67` \| `0.97 / 0.68` (`large`: `0.97–0.99 / 0.86`; `tiny`: `1.05 / 0.92` \| `1.17 / 0.89`) | G,N,S,W,(A) | `hypot_tiny` 1.05–1.17× slower; `f64::min` in `hypot_special` risks libm `fmin` on soft-float targets |
| `fma` | Correctly rounded (bit-exact, 4200-bit MPFR) | Exact (0 mismatches across tests + tininess probes) | Matches x86_64 hw flags & `fma(0,inf,qNaN)` | not measured (`vs_glibc` omits) | G,N,S,W,(A) | Proptest omits huge/mismatched scales & general subnormals; **fails compile on `x86` w/o `sse2`** |
| `fmod` | Exact (bit-exact); MPFR+proptest | Exact (`0` error) | Parity on tested inputs | `1.23–1.26 / 1.03` \| `1.11 / 1.13` | G,N,S,W,(A) | Slower than glibc in native & generic; proptest omits huge exponent gaps |
| `remainder` | Exact (bit-exact); MPFR+proptest | Exact (`0` error) | Parity on tested inputs | `0.75–0.81 / 1.32–1.33` \| `0.88 / 1.41` | G,N,S,W,(A) | Latency 1.32–1.41× slower than glibc; proptest omits huge gaps |
| `remquo` | Exact (bit-exact via `rug::Rational`) | Exact (`0` error) | Matches glibc quotient convention (`-8..=8`, incl. `±8`) | not measured (`vs_glibc` omits) | G,N,S,W,(A) | **LGPL-2.1+ glibc port** (`remquo.rs:248-309`); directed tests omit `.1` quotient; unsafe `div` inside safe `div_shifted_wide` |
| `floor`, `ceil`, `trunc`, `round` | Exact (bit-exact); MPFR+proptest | Exact (`0` error) | Parity on tested inputs | not measured (`vs_glibc` omits) | G,N,S,W,(A) | No always-run flag tests; generic x86_64 & aarch64 skip `roundsd`/`frint*` |
| `rint`, `nearbyint` | Exact (bit-exact); MPFR+proptest | Exact (`0` error) | Parity on tested inputs (`nearbyint` raises no INEXACT) | not measured (`vs_glibc` omits) | G,N,S,W,(A) | `aarch64` `nearbyint` reads FPCR in software instead of `frinti`; `rint(const)` can constant-fold |
| `lrint`, `llrint`, `lround`, `llround` | Exact `i64`; MPFR+proptest | Exact (`0` error) | Returns `i64` even where C `long` is 32-bit; arch-specific OOR values (`i64::MIN` x86 vs saturating aarch64) undocumented | not measured (`vs_glibc` omits) | G,N,S,W,(A) | Undocumented OOR behavior & `i64` vs `c_long` mismatch |
| `frexp`, `ldexp`, `scalbn`, `scalbln` | Exact (bit-exact); MPFR+`range_flags` | Exact (`0` error) | Exact 5-flag match with glibc on `ldexp`/`scalbn`/`scalbln` | not measured (`vs_glibc` omits) | G,N,S,W,(A) | `ldexp` missing from `proptest!`; `scalbn`/`scalbln` proptests cap `n ∈ [-1000,1000]` |
| `logb`, `ilogb`, `modf` | Exact (bit-exact); MPFR+proptest | Exact (`0` error) | `ilogb` matches glibc target-dependent returns | not measured (`vs_glibc` omits) | G,N,S,W,(A) | **`FP_ILOGB0`/`FP_ILOGBNAN` not publicly exported**; `logb`/`ilogb` directed tests x86_64-only |
| `nextafter` | Exact (bit-oracle) + `range_flags` | Exact (`0` error) | Exact 5-flag match with glibc | not measured (`vs_glibc` omits) | G,N,S,W,(A) | Clean |
| `fdim` | Exact (bit-oracle) + proptest | Exact (`0` error) | Parity on tested inputs | not measured (`vs_glibc` omits) | G,N,S,W,(A) | **Not tested in directed rounding modes** (`x - y` is mode-dependent); proptest caps `±1e6` |
| `fmax`, `fmin` | Exact (bit-oracle) + proptest | Exact (`0` error) | **Differs from x86_64 glibc 2.39**: `fmax(+0.0, -0.0)` returns `+0.0` (fast) vs `-0.0` (glibc `maxsd`) | not measured (`vs_glibc` omits) | G,N,S,W,(A) | Signed-zero difference from glibc is undocumented in public rustdoc |
| `copysign`, `fabs` | Exact (bit-exact) | Exact (`0` error) | Parity | not measured (`vs_glibc` omits) | G,N,S,W,(A) | **Only 9 fixed test cases**, missing from `proptest!` and directed tests |
| `fpclassify`, `FP_*`, `isfinite`, `isinf`, `isnan`, `signbit` | Exact (bit-oracle, 20k PRNG + all exps) | Exact (`0` error) | `FP_*` values match glibc `<math.h>`; `isinf` returns `bool` (not glibc `±1`) | not measured (`vs_glibc` omits) | G,N,S,W,(A) | Not in `fp_flags_within_glibc`; `isnormal` not provided |

---

## 5. Severity-Ranked Findings

### A. Confirmed Bugs & Release Blockers

#### [CRITICAL / BLOCKER] F1 — Incompatible LGPL-2.1+ Code/Tables Under MIT License & Missing Mandatory Third-Party Notices
- **Locations:** `Cargo.toml:8`, `LICENSE`, `src/math/sincos_tab.rs:6-142`, `src/math/utan_tables.rs:1-947`, `src/math/tan.rs:3-5`, `src/math/trig.rs:3-6, 20-583, 650-965`, `src/math/remquo.rs:248-309`, `src/math/exp.rs:5,13`, `src/math/exp2.rs:5`, `src/math/log.rs:18`, `src/math/pow.rs:3`, `src/math/fma.rs:4,9`, `src/math/atanh_data.rs:1`, `src/math/erf.rs:1,5`, `src/math/erf_data.rs:1`, `src/math/erfc_data.rs:1`, `src/math/gamma.rs:1,15`.
- **Failure / Risk:** Publishing LGPL-2.1+ glibc/IBM code (`sincostab.c`, `utan.tbl`, `branred.c`, `s_sin.c`, `s_tan.c`, `s_remquo.c`) under `license = "MIT"` is a license violation. Omitting Sun's `fdlibm` notice and MIT notices (CORE-MATH, Arm `optimized-routines`, musl) also violates their license terms.
- **Evidence:** Direct file inspection confirms verbatim comments (`// Generated from glibc sysdeps/ieee754/dbl-64/sincostab.c`, `//! glibc's (IBM) tan tables`, `/// General exact remquo (glibc's algorithm)`) and bit-identical tables/constants matching glibc's LGPL-2.1+ IBM/FSF sources.
- **Smallest Remediation:**
  1. Replace LGPL-2.1+ trig/tan tables and kernels (`sincos_tab.rs`, `utan_tables.rs`, `branred`/`do_sin`/`do_cos` in `trig.rs`, `tan.rs`) with MIT-compatible implementations/tables (e.g., freshly generated MPFR tables + original or CORE-MATH/Arm MIT kernels) and re-derive `remquo_via_fmod` cleanly from MIT `musl` or first principles.
  2. Verify `exp`/`exp2`/`exp10`/`log`/`pow` tables against Arm's MIT `optimized-routines` (or regenerate cleanly) and update comments to cite MIT upstream.
  3. Preserve all required copyright/permission notices (Sun `fdlibm`, CORE-MATH authors, Arm Ltd., musl, Trevor Gross) in file headers and `LICENSE` / `THIRD_PARTY_NOTICES`.

#### [CRITICAL / BLOCKER] F2 — `tanh` Exceeds `1.0 ULP` in Directed Rounding Modes (`src/math/tanh.rs:65-70`)
- **Failure:** On `2^-55 <= |x| < 2^-13`, `mla::<HW>(x * z, mla::<HW>(z, 2.0 / 15.0, -1.0 / 3.0), x)` incurs a `~2^-27 ULP` perturbation in directed modes without any boundary check. When true `tanh(x)` lies slightly below a representable `f64` `y`, `FE_UPWARD` rounds up across `y` to `y.next_up()`.
- **Evidence (reproduced in `generic`, `native`, and `soft-fma` release builds):**
  - `x = f64::from_bits(0x3f10_001c_ca98_fec4)`, mode `FE_UPWARD`: actual `0x3f10_001c_ca43_a7a3`, expected `0x3f10_001c_ca43_a7a2`, error **`1.000000000000744 ULP`**.
  - `x = f64::from_bits(0xbf10_001c_ca98_fec4)`, mode `FE_DOWNWARD`: actual `0xbf10_001c_ca43_a7a3`, expected `0xbf10_001c_ca43_a7a2`, error **`1.000000000000744 ULP`**.
- **Smallest Remediation:** Either route `[2^-55, 2^-13)` through `tanh_series` (or a double-double `x^3 * (-1/3 + 2/15 z)` + directed-boundary check) when `!rounds_to_nearest()`, or raise `SMALL_BITS` in directed modes. Also add a directed-boundary interval check + fixed-point fallback to `[0.25, 19.06)` (`tanh.rs:88-107`).

#### [CRITICAL / BLOCKER on Big-Endian] F3 — `SINCOS_TAB` Word-Swapped on Big-Endian Targets (`src/math/sincos_tab.rs:122-128`)
- **Failure:** `assemble_u64` swaps `hi` and `lo` when `target_endian != "little"`, corrupting all 440 table entries for `sin`, `cos`, and `sincos`.
- **Evidence:** Line 10 stores `cos(0) = 1.0` as `(0x00000000, 0x3FF00000)`. On big-endian, `assemble_u64` produces `0x0000_0000_3ff0_0000` (`5.2998e-315`) instead of `0x3ff0_0000_0000_0000` (`1.0`).
- **Smallest Remediation:** Unconditionally assemble `((hi as u64) << 32) | (lo as u64)` (or store `[u64; 440]` when replacing the table per F1).

#### [HIGH / BLOCKER for Clean Publish] F4 — `cargo package` Ships Internal Dev Files (`Cargo.toml:14`)
- **Failure:** `HANDOFF.md` (59 KB), `AGENTS.md`, `build_libm.sh`, `scripts/`, `rust-toolchain.toml`, `.github/` are packaged into the published crate tarball.
- **Evidence:** `cargo package --list --allow-dirty` lists 145 files including `HANDOFF.md`, `AGENTS.md`, `build_libm.sh`.
- **Smallest Remediation:** Expand `exclude` in `Cargo.toml` (or switch to an explicit `include = ["src/**", "tests/**", "benches/**", "Cargo.toml", "LICENSE*", "README.md"]`). Also add `[package.metadata.docs.rs] features = []` so `docs.rs` never attempts to compile `rug`/`gmp-mpfr-sys`.

#### [HIGH] F5 — Missing `FE_UNDERFLOW` in `exp2` and `exp10` in Round-to-Nearest (`src/math/exp2.rs:47-68`, `src/math/exp10.rs:31,125`)
- **Failure:** `exp2::specialcase` rounds `y` to the `2^-52` grid before multiplying by `2^-1022`, making the final multiply exact so hardware never raises `FE_UNDERFLOW` (unlike `exp::specialcase`, which explicitly calls `raise_underflow()`). Moreover, `exp10::UFLOW_BOUND = -350.0` routes `[-350, -323.61]` into `exp2::specialcase` instead of `underflow(false)`, causing **complete underflow to `+0.0`** with no `FE_UNDERFLOW` flag.
- **Evidence (reproduced in `generic`, `native`, `soft-fma` vs glibc 2.39):**
  - `exp2(-1023.5)` (`0xc08ffc0000000000`): fast `[INX]` vs glibc `[UNF|INX]`.
  - `exp2(-1074.9999999999998)` (`0xc090cbffffffffff`): fast `[INX]` vs glibc `[UNF|INX]`.
  - `exp2(-1022.0 - 2^-43)` (`0xc08ff00000000001`): `soft-fma` `[INX]` vs glibc `[UNF|INX]`.
  - `exp10(-310.0)` (`0xc073600000000000`): fast `[INX]` vs glibc `[UNF|INX]`.
  - `exp10(-330.0)` (`0xc074a00000000000` -> `0.0`): fast `[INX]` vs glibc `[UNF|INX]`.
  - `exp10(-349.0)` (`0xc075d00000000000` -> `0.0`): fast `[INX]` vs glibc `[UNF|INX]`.
- **Smallest Remediation:** In `exp2::specialcase`, call `raise_underflow()` when `y < 1.0 && tmp != 0.0` (preserving flag-free exact `exp2(-1023..-1074)`), and tighten `exp10::UFLOW_BOUND` to `f64::from_bits(0xc074_39b7_4eda_8e44)` (`log10(2^-1075)`).

#### [HIGH] F6 — Constant Folding Breaks Directed Rounding & `FE_INEXACT` for `asin(±1.0)` and `erf(±10.0)` (`src/math/asin.rs:210`, `src/math/erf.rs:196`)
- **Failure:** Both `asin` and `erf` are `#[inline]` and compute saturation/endpoint constants (`x * PIO2_HI + x * PIO2_LO` and `os - 2^-54 * os`) without `read_volatile` / `round_constant_away`. In optimized `native` and `soft-fma` builds, LLVM constant-folds calls with known/constant inputs assuming round-to-nearest.
- **Evidence (reproduced in `native` and `soft-fma` release builds):**
  - `fastmaths::asin(1.0)` in `FE_UPWARD`: returns `0x3ff921fb54442d18 [NONE]` instead of `0x3ff921fb54442d19 [INX]` (1 ULP off, no `INEXACT`).
  - `fastmaths::erf(10.0)` in `FE_DOWNWARD` and `FE_TOWARDZERO`: returns `0x3ff0000000000000 [NONE]` (`1.0`) instead of `0x3fefffffffffffff [INX]` (`1.0 - 2^-53`, **1.0 ULP error**, wrong direction, no `INEXACT`).
- **Smallest Remediation:** Use `round_constant_away(PIO2_HI.copysign(x))` in `asin.rs:210`, and load `2^-54` via `core::ptr::read_volatile` (matching `tanh.rs:79`, `erf.rs:779`) in `erf.rs:196`.

#### [HIGH] F7 — Missing `FE_UNDERFLOW | FE_INEXACT` on Subnormals in `sin`, `tan`, `sincos` (`src/math/trig.rs:976-978, 1102-1113`, `src/math/tan.rs:200-202`)
- **Failure:** Nonzero subnormals return `x` directly without executing any FP operation, raising `NONE` instead of `FE_UNDERFLOW | FE_INEXACT` (inconsistent with glibc 2.39 and with `fastmaths`'s own `asin`/`atan`/`log1p`/`hypot`). Masked because `fp_flags_within_glibc` only checks *extra* flags.
- **Evidence (all 3 configs vs glibc 2.39):** For `0x0000000000000001` (`2^-1074`) and `0x000fffffffffffff`, `sin`/`tan`/`sincos` raise `[NONE]` while glibc raises `[UNF|INX]`.
- **Smallest Remediation:** On the tiny branch, if `x != 0.0` and subnormal (or `|x| < 2^-1022`), call `round_tiny(x, -x)` (for `sin`) / `round_tiny(x, x)` (for `tan`), or trigger `raise_underflow()` on subnormal `x`.

#### [MEDIUM] F8 — `utils::mul_err::<false>` (Veltkamp Split) Loses ~25 Bits in Directed Rounding Modes (`src/math/utils.rs:52-65, 86-90`)
- **Failure:** `utils::split` uses Veltkamp's algorithm (`(2^27 + 1) * a`), which only guarantees 26-bit halves in round-to-nearest. In `FE_UPWARD`, `a = 0x3fff_ffff_ffff_ffff` (`2 - 2^-52`) splits into 25-bit `ah` and **28-bit** `al`, causing `mul_err::<false>(a, 1.5 + 2^-25, p)` to lose ~25 bits (`+2^-77` error). `cbrt_hard_case::<false>` (`cbrt.rs:213, 215`) calls `mul_err::<false>` expecting accuracy well below `2^-98` in all 4 modes. (Empirical test of 116,300 near-8 candidates did not hit a misrounded `cbrt` because the worst-case alignment of `y1` and `y2` is rare, so this is a confirmed defect in `mul_err::<false>` with latent impact on `cbrt_hard_case::<false>`.)
- **Smallest Remediation:** Use `fma_t::<HW>(a, b, -p)` in cold `cbrt_hard_case` (exact `fma_soft` when `!HW`, zero fast-path cost), and document `mul_err::<false>` as round-to-nearest-only (or switch to `split_26` when exact 106-bit accuracy isn't required).

#### [MEDIUM] F9 — Constant-Folded Round-to-Nearest Check in `lgamma` (`src/math/gamma.rs:5533-5534, 5551-5552`)
- **Failure:** `(1.0 + f64::from_bits(0x3c90000000000000)) == (1.0 - f64::from_bits(0x3c90000000000000))` folds to `true` at compile time under LLVM, bypassing the directed-mode guard in `as_lgamma_accurate_dd`.
- **Smallest Remediation:** Replace both checks with `super::utils::rounds_to_nearest()`.

#### [MEDIUM] F10 — Compile Failure on 32-Bit `x86` Without `sse2` (`src/math/arch/x86.rs:25-39`, `src/math/tan.rs:83`)
- **Failure:** `fma_hw_with_flags` (`arch/x86.rs:30`) and `tan.rs:83` emit `xmm_reg` inline asm under `cfg(target_arch = "x86")` without requiring `target_feature = "sse2"`, which fails to compile on targets like `i586-unknown-linux-gnu`.
- **Smallest Remediation:** Gate x86 FMA/VEX asm and `fma_available()` on `any(target_arch = "x86_64", all(target_arch = "x86", target_feature = "sse2"))` (matching `arch/mod.rs:8-11,41-45`).

#### [MEDIUM] F11 — `sqrt_portable` Ignores Directed Rounding Modes & Raises Spurious `INEXACT` (`src/math/sqrt.rs:67, 133`)
- **Failure:** On targets without hardware `sqrt` (`riscv64`, `armv7`, `i586`, scalar `wasm32`), `sqrt_portable` hardcodes round-to-nearest and executes FP Newton steps that raise `INEXACT` on exact squares, contradicting `sqrt.rs:67` and `lib.rs:12-16`.
- **Smallest Remediation:** Document the target scope in `sqrt`'s rustdoc and README (or honor `rounding_mode()` and add an exact-square fast check in `sqrt_portable`).

#### [MEDIUM] F12 — AArch64 Before-Rounding Tininess Mismatch in `exp`, `exp2`, `exp10`, `pow` (and `tgamma`)
- **Locations:** `src/math/exp.rs:313-318`, `src/math/exp_precision.rs:155-157, 221-223`, `src/math/gamma.rs:4942-4945`.
- **Failure:** Underflow detection checks after-rounding `bits < MIN_POSITIVE.to_bits()` (x86 semantics) rather than before-rounding tininess (aarch64 semantics), unlike `utils::round_tiny` which handles both. On aarch64 in `FE_UPWARD`, inputs such as `exp2(0xc08f_f000_0000_0001)` or `exp(0xc086_232b_dd7a_bcd3)` round up to `MIN_POSITIVE` without raising `FE_UNDERFLOW`.
- **Smallest Remediation:** Mirror `utils::round_tiny`'s `cfg!(any(target_arch = "x86", target_arch = "x86_64"))` tininess condition (check exact magnitude `< 2^-1022` on non-x86) and verify on `aarch64` CI.

#### [MEDIUM] F13 — Public API & Documentation Gaps
- **`FP_ILOGB0` / `FP_ILOGBNAN` not exported (`src/math/ilogb.rs:12-19`, `src/math/mod.rs:113`):** `ilogb` returns target-dependent sentinel values (`i32::MIN` on x86 vs `-i32::MAX`/`i32::MAX` elsewhere), so users need these constants publicly exported.
- **`fmax` / `fmin` undocumented glibc divergence (`src/math/fmax.rs:4,8`, `src/math/fmin.rs:4,8`):** Verified live against glibc 2.39: `fmax(+0.0, -0.0)` returns `+0.0` in `fastmaths` vs `-0.0` in glibc (`maxsd`). Mentioned in private module comments, omitted from public rustdoc.
- **`lrint`/`llrint`/`lround`/`llround` (`src/math/rounding.rs:300-417`):** Public docs omit target-dependent out-of-range/NaN return values and `i64` vs 32-bit C `long` differences on ILP32/LLP64.
- **`lgamma` (`src/math/gamma.rs:6108`):** Docstring `/// ln|Gamma(x)|.` omits that `signgam` is not provided/returned and omits pole behavior (`+∞` + `DIVBYZERO`).
- **`remquo` (`src/math/remquo.rs:197`):** Does not document that the returned quotient can be `±8` (not `0`).

#### [LOW / LATENT] F14 — Latent Edge-Case & Soundness Deficiencies
- **`div_shifted_wide` (`src/math/remquo.rs:109-126`):** Marked safe `pub(super) fn`, but executes an `unsafe` x86_64 `div` asm block that triggers `#DE`/UB if `m == 0`, `d > 64`, or `(r << d) >> 64 >= m`. Mark `pub(super) unsafe fn`.
- **`Fixed::rounded_bits` (`src/math/fixed.rs:135`):** Only inspects `self.0[M - 1]` and `self.0[M - 2]`, relying on a razor-thin coincidence at `atan2`'s `ex - ey == 64` boundary (`2^-64`). Scan downward over all words.
- **`hypot::kernel_tiny` (`src/math/hypot.rs:205`):** Guards `raise_underflow()` on `if t != v - s`, even though exact norms and the tininess boundary have already returned (200k 4-mode search found 0 skips, so likely unreachable in RN/directed, but unconditional `raise_underflow()` removes the fragility).
- **`hypot_special` (`src/math/hypot.rs:345,355,368,375`):** Uses `f64::min` (`llvm.minnum.f64`), which can lower to libm `fmin` on soft-float targets. Replace with a plain comparison on positive finite values.
- **`gamma_precision.rs:141-144`:** Checks `bits == INFINITY.to_bits()` to trigger `overflow()`, which would miss `OVERFLOW|INEXACT` in `RD`/`RZ` if ever reached (currently unreachable due to `tgamma_fast` pre-checks).
- **`src/math/atanh.rs:100-103`:** `t.wrapping_sub(1)` would corrupt `+0.0` to `-qNaN` if `y1h == +0.0 && y2e < 0.0` (currently unreachable; guard `y1h != 0.0`).

---

### B. Test Suite & Oracle Gaps

1. **`fp_flags_within_glibc` (`src/lib.rs:4257-4355`) hides missing flags:** For 52 of 57 functions it only fails on *extra* flags (`ours & HARD & !theirs != 0`), which is why F5 (`exp2`/`exp10` missing `FE_UNDERFLOW`) and F7 (`sin`/`tan`/`sincos` missing `FE_UNDERFLOW|FE_INEXACT`) passed CI silently.
2. **Test assertion defects:**
   - `ulp_steps_between(+0.0, -0.0)` (`src/lib.rs:129-135`) returns `0` (contradicting its docstring `1`).
   - `monotonic_and_symmetric` (`src/lib.rs:4680-4683`) silently passes if `fa` or `fb` is an unexpected `NaN`; `ptest_sinh_monotonic_nonneg` / `ptest_sinh_odd_symmetry` discard `NaN` via `prop_assume!`.
   - Non-MPFR `assert_ulp_eq` (`src/lib.rs:1463-1489`) accepts `-0.0` when expected is `+2^-1074` (`ulps == 1.0`).
   - Several special-case tests (`exact_results_raise_no_flags`, `exp*_special_cases`, `asin_acos_special_cases`, `erf_erfc_special_cases`) use `==` instead of `to_bits()`, ignoring the sign of `0.0`.
3. **Proptest distribution blind spots (`src/lib.rs:8876-9575`):**
   - `ptest_fma_inputs` tests only `[-1e3, 1e3]` (no huge overflow-then-cancel, no mismatched scales, no general subnormals).
   - `ptest_sqrt_inputs` / `ptest_cbrt_inputs` use linearly uniform `[-1e300, 1e300]` (~99% in `[1e298, 1e300]`).
   - `ptest_tan_inputs` caps at `±1e6` (never hits Payne-Hanek); `ptest_trig_inputs` caps at `±1e20`; `ptest_expm1_inputs` caps at `±50`; `ptest_cosh_inputs` caps at `±100` (misses `[709.78, 710.48]`); `ptest_exp10_inputs` caps at `±308` (misses subnormals & overflow); `gamma_inputs` caps at `[-184, 172]` (misses `lgamma` Stirling for `x > 172`); `ptest_pow_inputs` caps base at `[-10, 10]`; `ptest_fmod`/`remainder`/`remquo` cap at `±1e6`; `ptest_scalbn`/`scalbln` cap `n ∈ [-1000, 1000]`.
   - Missing from `proptest!`: `ldexp`, `copysign`, `fabs`, `fpclassify`/`is*`/`signbit`.
   - Missing from directed-mode tests: `fdim`, `remquo`'s quotient (`.1`), `fmax`/`fmin`, `copysign`/`fabs`.
4. **CI gaps (`.github/workflows/ci.yml`):**
   - `aarch64` CI does not run glibc opt-in tests, `range_flags` glibc comparisons, or the MPFR proptest loop.
   - No big-endian target check (`cargo test` or even `cargo check`), which let F3 slip through.
   - No `i586` (32-bit x86 without SSE2) check, which let F10 slip through.
   - No `cargo doc --no-deps` check in CI.

---

### C. Performance Audit, Benchmark Harness Findings & Speedup Hypotheses

#### Benchmark Harness Findings
- **`benches/vs_glibc.rs` (reliable):** Symmetrically calls both `fastmaths` and `dlopen`'d glibc through `black_box`'d function pointers, interleaves sample order (`REPEATS = 11`), separates independent-call throughput from loop-carried dependent-call latency (`x + prev * 0.0`), and resolves glibc 2.39's latest symbols/FMA IFUNCs (verified via `dlsym`/`dlvsym`).
  - *Limitations:* Covers only 32 of 62 functions (omits all rounding, scaling, `fma`, `remquo`, `fdim`/`fmax`/`fmin`, `nextafter`, `copysign`/`fabs`, classification); does not log which `libm` path/version was loaded; `sincos` compares Rust tuple return `(f64, f64)` in registers against C out-pointer stores `*mut f64`.
- **`benches/common/mod.rs` (biased — DO NOT quote Criterion numbers):** Every `glibc_*` wrapper (`lines 515-799`) is `#[inline(never)]` and executes `OnceLock::get_or_init` + a second indirect call through `libm().<fn>`, penalizing glibc relative to `fastmaths`'s single indirect call.

#### Measured `vs_glibc` Summary (`taskset -c 2`, Ryzen 9 5950X, glibc 2.39, `FASTMATHS_BENCH_RANGES=1`)
Run-to-run variability across two repeated `native` runs was tight (`<= 3%` on ratios except `exp` thr `0.74` vs `0.61` due to initial frequency ramp).

- **Native (`-C target-cpu=native`):** Faster than glibc 2.39 on **25 of 32** default workloads in throughput (standouts: `tgamma` `0.43×`, `sinh` `0.54×`, `sqrt` `0.56×`, `atanh` `0.59×`, `log10` `0.61×`, `exp2` `0.61–0.64×`, `erf` `0.63×`, `asinh` `0.63–0.64×`, `tanh` `0.68–0.69×`, `acosh` `0.72×`, `erfc` `0.72–0.73×`, `tan` `0.74×`, `atan2` `0.78–0.79×`), and faster on slow paths (`tgamma_reflect` `0.49–0.50×`, `lgamma_reflect` `0.55×`, `sin_huge` `0.86×`).
  - **Slower than glibc even in `native`:** `cbrt` (`1.53×` thr / `0.90×` lat), `fmod` (`1.23–1.26×` thr / `1.03×` lat), `remainder` (`0.75–0.81×` thr / `1.32–1.33×` lat), `lgamma` (`1.13–1.15×` thr / `1.04–1.05×` lat), `asin` (`1.05–1.08×` thr / `1.06–1.07×` lat), `cosh` (`1.01–1.02×` thr / `1.10–1.11×` lat), `log2` (`0.92×` thr / `1.09×` lat), `exp` (`0.61–0.74×` thr / `1.07×` lat), `atan2` directed modes (`1.22–1.23×` thr / `1.38–1.39×` lat), `hypot_tiny` (`1.05×` thr).
- **Generic x86-64 (default downstream Cargo build — DO NOT extrapolate `native` numbers here!):** Runtime atomic FMA check + non-inlined `*_fma` + inline-asm `vfmadd213sd` (which blocks LLVM scheduling/folding) adds ~10–25% overhead across most routines. Additional routines become slower than glibc: `lgamma` (`1.36×` thr), `asin` (`1.20×`), `hypot_tiny` (`1.17×`), `cosh` (`1.15×` / `1.12×`), `expm1_tiny` (`1.14×`), `fmod` (`1.11×` / `1.13×`), `log2` (`1.09×` / `1.07×`), `acos`/`atan` (`1.06×`), `expm1` (`1.03×`), `pow` (`1.05×` lat), `remainder` (`1.41×` lat), `atan2` directed (`1.22×` / `1.27×`).
- **`soft-fma` (compared against FMA-enabled glibc 2.39):** Significantly slower on FMA-heavy paths (`cosh` `2.05×` / `1.64×`, `asin` `1.80×`, `atan` `1.68×`, `lgamma` `1.67×`, `acos` `1.65×`, `log2` `1.43×`, `atan2` `1.30×` / `1.40×`, `atan2` directed `1.66×` / `1.90×`).

#### Confirmed Hot-Path Bottlenecks & Unmeasured Speedup Hypotheses

1. **[Confirmed via disassembly] `cbrt` throughput (`1.53×` slower than glibc in `native`, `src/math/cbrt.rs:126-140`):**
   - Disassembly of `cbrt_fma` confirms 5 callee-saved register spills (`push r15..rbx`) and two unpredictable hot-path branches (`CUBE_EXPONENTS` taken ~33%, `odd % 63` + `CUBE_RESIDUES_MOD_63` taken ~6.9% of all calls) invoking `#[cold] #[inline(never)] exact_cube` before `vdivsd` can issue.
   - *Hypothesis (unmeasured):* Tightening the modular pre-filter (e.g., adding `odd % 13` / `odd % 19` or `odd % 91`, cutting false positives from ~7% to <0.5%) and removing dead lines `190-197` should recover most of the `1.53×` throughput gap while keeping exact cubes flag-free.
2. **[Confirmed in source] `sincos` duplicates table lookup and both polynomials (`src/math/trig.rs:1114-1140`):**
   - Calls `do_sin` and `do_cos` independently, reloading the same `SINCOS_TAB` row and evaluating the identical `s` and `c` polynomials twice.
   - *Hypothesis (unmeasured):* A fused `do_sincos_pair` kernel should significantly improve `sincos` throughput and latency while preserving bitwise equality with `sin`/`cos` (since the exact same subexpressions are evaluated).
3. **[Confirmed in source] `pow` fast path rejects common exponents (`src/math/pow.rs:780`):**
   - `iy as u32 != 0` sends `0.5`, `1.5`, `3.0`, `-1.0`, etc. through two `#[cold] #[inline(never)]` functions before `pow_exp`.
   - *Hypothesis (unmeasured):* Checking `exact_power` only after a quick range/mantissa check would speed up integer/half-integer exponents without changing edge behavior.
4. **[Confirmed in source] `exp10` lacks `dispatch_fma!` and over-triggers `exact_power` (`src/math/exp10.rs:81-125`):**
   - Uses scalar non-FMA everywhere and calls `#[cold] exact_power` whenever `ix << 16 == 0` (including negative and fractional inputs).
   - *Hypothesis (unmeasured):* Adding `dispatch_fma!` and guarding `exact_power` to `[1.0, 22.0]` should improve `exp10` on FMA CPUs.
5. **[Confirmed in source] AArch64 single-instruction rounding unused (`src/math/rounding.rs`):**
   - `floor`/`ceil`/`trunc`/`round`/`rint`/`nearbyint` fall through to bit-level code on `aarch64` (`nearbyint_bits` reads FPCR via `mrs`) instead of ARMv8 `frintm`/`frintp`/`frintz`/`frinta`/`frintx`/`frinti`.
   - *Hypothesis (unmeasured):* Using `frint*` on `aarch64` should provide a large speedup with identical IEEE semantics.
6. **[Confirmed in source] `lgamma` discards `signgam` after computing it (`src/math/gamma.rs:5907`):**
   - `ieee754_lgamma_r` computes and stores `*signgamp` on every call even though `lgamma` discards it.
7. **[Confirmed in source] Oversized `.rodata` in generic builds (`erf.rs`, `erfc_*_data.rs`, `log.rs`, `invtrig_data.rs`):**
   - Generic x86_64 builds link ~88 KiB of soft-FMA-only or duplicate tables (`erfc` soft tables 69.8 KiB, `LOG1P_TABLE` 14 KiB, duplicate `ASIN_G` 4.6 KiB).
8. **[Confirmed in source] `fmax`/`fmin` branch order (`fmax.rs:10-31`, `fmin.rs:10-31`) & `cos` small-angle path (`trig.rs:1054-1059`):**
   - *Hypothesis (unmeasured):* Testing `x > y` / `y > x` first in `fmax`/`fmin` avoids NaN/zero branches on the common unequal path; adding a small-angle polynomial for `cos` (`|x| < 0.126`) avoids a table lookup and unused `sin` poly.

---

### D. Maintainability, Dead Code & Hygiene Cleanup (Separate from Defects)

- **Dead / unreachable code:**
  - `src/math/cbrt.rs:190-197`: post-Newton exact-cube snap is unreachable since `exact_cube` (`lines 126-140`) intercepts all exact cubes.
  - `src/math/trig.rs:210-214, 228-232, 253, 711-713, 762-765`: `kernel_sin`/`kernel_cos` tiny guards, `prec != 2` / `INIT_JK[0,1,3]`, and `tab_idx >= 110` checks are unreachable.
  - `src/math/gamma.rs:1392, 1869, 4908-4920, 5110, 5185`: `LOG_R2[32]`/`LOG_H2[32]`, unused rows of `TGAMMA_CC`/`TGAMMA_C`, and `exp_dd_parts` `else` branch are unreachable.
  - `src/math/pow.rs:460-473, 484-486`: `dd_recip` zero/non-finite branches and `powi` `exp == 0` are unreachable.
  - `src/math/mod.rs:300-311`: redundant `e == 0` / `x != 0.0` branches in `floor_f64`.
- **Duplicated helpers:** `tan.rs:29-37` (`eadd`) and `tan.rs:115-129` (`mul12`) duplicate `utils::two_sum` and `utils::mul_err`.
- **Reproducibility of generated tables:** `scripts/` covers only `asinh/table.rs` and `erfc_{near,direct,tail}_data.rs`; `ERFCX`, `expm1_dyadic_data.rs`, `LOG2_C`, `LOG10_C`, `invtrig_data.rs`, and `gamma_precision.rs`/`fixed.rs` 192-bit constants lack generator scripts.
- **Stale / local-path references:** `/tmp/maths/glibc-build/math/libm.so` in `src/lib.rs:2518`, `tests/mpfr_exp.rs:23`, `benches/common/mod.rs:317`; `(see glibc/)` in `src/math/erf.rs:5`; `gamma.rs:6033, 4773` comment says `0x1p100`/`0x1p120` for `0x47b0_0000_0000_0000` (`0x1p124`); `pow.rs:910-911` stale directed-mode comment; `arc_precision.rs:177` stale `|t| <= 1/128` comment; duplicate vectors in `src/worst_cases.rs:38/41, 102/103, 137/138`.
- **Optional `rug` dependency in `[dependencies]` (`Cargo.toml:17`):** Worth documenting clearly (or moving MPFR tests to a workspace member) so `cargo check --all-features` does not surprise `no_std` users with a C/GMP/MPFR build requirement.

---

## 6. Exact Validation Commands & Outcomes

| # | Command | Outcome | Notes |
|---|---|---|---|
| 1 | `cargo fmt --check` | **PASS** | Zero formatting diffs |
| 2 | `cargo doc --no-deps --no-default-features` | **PASS** | Clean build, `#![warn(missing_docs)]` satisfied |
| 3 | `RUSTFLAGS="-D warnings" cargo +1.86.0 check --locked --lib --no-default-features` | **PASS** | MSRV 1.86.0 verified |
| 4 | `cargo clippy --all-targets --all-features -- -D warnings` | **PASS** | Zero warnings |
| 5 | `RUSTFLAGS="-C target-cpu=x86-64-v3" cargo clippy --all-targets --all-features -- -D warnings` | **PASS** | Zero warnings |
| 6 | `cargo clippy --target wasm32-wasip1 --lib --tests -- -D warnings` | **PASS** | Zero warnings |
| 7 | `cargo clippy --target aarch64-apple-darwin --lib --tests [--features soft-fma] -- -D warnings` | **PASS** | Both default & `soft-fma` clean |
| 8 | `cargo clippy --target aarch64-unknown-linux-gnu --lib --tests -- -D warnings` | **PASS** | Zero warnings |
| 9 | `nm -u` / `llvm-nm -u` audit on release `.rlib` objects (`x86_64` generic/native/soft-fma, `aarch64` default/soft-fma, `wasm32-wasip1`) | **PASS** | **Zero external `libm` calls** (only `core`, `memcpy`, 128-bit compiler-builtins) |
| 10 | `cargo test` (debug, no MPFR) | **PASS** | `204 passed, 0 failed, 1 ignored` + `6 passed` (`range_flags`) |
| 11 | `cargo test --release --features mpfr` (generic) | **PASS** | `249 passed, 1 ignored` + `1` (`mpfr_exp`) + `6` (`range_flags`) |
| 12 | `RUSTFLAGS="-C target-cpu=native" cargo test --release --features mpfr` | **PASS** | `249 passed, 1 ignored` + `1` + `6` |
| 13 | `cargo test --release --features mpfr,soft-fma` | **PASS** | `249 passed, 1 ignored` + `1` + `6` |
| 14 | `FASTMATHS_GLIBC_TEST=1 FASTMATHS_GLIBC_DIST=1 FASTMATHS_GLIBC_LIBM=/usr/lib/x86_64-linux-gnu/libm.so.6 cargo test --release --features mpfr glibc` (generic, native, and soft-fma) | **PASS** | `7 passed, 0 failed, 1 ignored` in all 3 configs |
| 15 | `CARGO_TARGET_WASM32_WASIP1_RUNNER="<wasmtime> --dir=." cargo test --target wasm32-wasip1` (debug, release, and release `+simd128`) | **PASS** | `154 passed, 0 failed` in all 3 configs |
| 16 | `LOG_DIR=<scratch> PARALLEL=16 scripts/run_mpfr_proptest_loop.sh 50` (generic, `PROPTEST_CASES=100000`) | **PASS** | **50/50 runs passed** (5,000,000 cases/proptest, 2m48s) |
| 17 | `LOG_DIR=<scratch> PARALLEL=16 FEATURES=soft-fma scripts/run_mpfr_proptest_loop.sh 50` (`PROPTEST_CASES=100000`) | **PASS** | **50/50 runs passed** (5,000,000 cases/proptest, 2m50s) |
| 18 | `RUSTFLAGS="-C target-cpu=native" LOG_DIR=<scratch> PARALLEL=16 scripts/run_mpfr_proptest_loop.sh 50` (`PROPTEST_CASES=100000`) | **PASS** | **50/50 runs passed** (5,000,000 cases/proptest, 2m43s) |
| 19 | `FASTMATHS_GLIBC_LIBM=/usr/lib/x86_64-linux-gnu/libm.so.6 FASTMATHS_BENCH_RANGES=1 taskset -c 2 cargo bench --bench vs_glibc` (`native` ×2, `generic`, `soft-fma`) | **PASS** | Full results summarized in §4 & §5.C |
| 20 | Standalone diagnostic reproducer (`<scratch>/audit_diag`, release: `generic`, `native`, `soft-fma`) | **DEFECTS CONFIRMED** | Confirmed F2 (`tanh` `1.000000000000744 ULP`), F5 (`exp2`/`exp10` missing `FE_UNDERFLOW`), F6 (`asin(1.0)`/`erf(10.0)` constant fold), F7 (`sin`/`tan`/`sincos` subnormal flags), F13 (`fmax(+0,-0)` vs glibc) |
| 21 | `aarch64` runtime tests & `i586` / big-endian builds | **SKIPPED / UNAVAILABLE** | No `qemu-aarch64`, `aarch64-linux-gnu-gcc`, `i586`, or big-endian toolchain/runner installed locally |

---

## 7. Public Claims Guide & Pre-Announcement Priorities

### Claims Supported by Evidence Today (Once Blockers F1–F4 Are Fixed)
- **Self-contained, zero system `libm`, `#![no_std]`:** Verified by `nm -u`/`llvm-nm -u` across 6 target builds (`x86_64` generic/native/soft-fma, `aarch64` default/soft-fma, `wasm32-wasip1`) and `rustc 1.86.0` MSRV.
- **High accuracy on `x86_64` Linux (round-to-nearest):** Sampled MPFR sweeps, CORE-MATH worst cases, boundary tests, and 150 × 100,000-case MPFR proptest runs show `< 0.52 ULP` observed in RN across all 31 approximate routines, and bit-exact results for `sqrt`, `cbrt`, `fma`, and exact operations (on x86_64).
- **Strong performance on FMA-enabled `x86_64` (`-C target-cpu=native`):** Faster than glibc 2.39 in throughput on 25 of 32 benchmarked routines (notably `tgamma`, `sinh`, `atanh`, `log10`, `exp`, `exp2`, `erf`, `asinh`, `tanh`, `acosh`, `erfc`, `tan`, `atan2`, and slow reflection/huge-trig paths).

### Claims to Avoid or Explicitly Narrow
- **Do NOT claim `MIT`-licensed** until LGPL-2.1+ glibc/IBM code/tables (`sincos_tab.rs`, `utan_tables.rs`, `tan.rs`, `trig.rs`, `remquo.rs`) are replaced and all Sun/CORE-MATH/Arm/musl notices are preserved.
- **Do NOT claim "`< 1 ULP` in all four rounding modes"** until `tanh` (`tanh.rs:65-70`) and `erf`/`asin` constant folding are fixed (and clarify that `sin`/`cos`/`tan`/`sincos` target `<= 0.6 ULP` around RN rather than faithful directed rounding, and `sqrt_portable` is RN-only).
- **Do NOT claim full glibc exception-flag or signed-zero parity** until `exp2`/`exp10` RN `FE_UNDERFLOW` and `sin`/`tan`/`sincos` subnormal `FE_UNDERFLOW|FE_INEXACT` are fixed, and explicitly document intentional differences (`fmax`/`fmin` `±0.0`, `isinf` returning `bool`, `lrint`/`lround` returning `i64`, `lgamma` omitting `signgam`).
- **Do NOT generalize `-C target-cpu=native` speedups to generic downstream builds or all functions:** Explicitly report `native` vs `generic` vs `soft-fma`, note the exceptions (`cbrt`, `fmod`, `remainder` latency, `lgamma`, `asin`, `cosh`, `log2`, directed `atan2`), and do not quote numbers from the biased Criterion wrappers (`benches/common/mod.rs`).
- **Do NOT claim big-endian, 32-bit non-SSE2 `x86`, or verified `aarch64` exception-flag parity** until F3, F10, and F12 are fixed and tested on those targets.

### Highest-Value Work Before Announcement (Ordered)
1. **Resolve licensing & attribution (F1):** Replace LGPL-2.1+ IBM trig/tan code/tables and glibc `remquo_via_fmod` with clean MIT/freshly generated equivalents; add `THIRD_PARTY_NOTICES` / file headers for Sun `fdlibm`, CORE-MATH, Arm `optimized-routines`, and `musl`.
2. **Fix confirmed numerical & target defects (F2, F3, F5, F6, F7, F8, F9, F10):** Fix `tanh` directed rounding (`tanh.rs:65-70`), `sincos_tab.rs` big-endian word order, `exp2`/`exp10` RN `FE_UNDERFLOW`, `asin(±1)`/`erf(±10)` constant folding, `sin`/`tan`/`sincos` subnormal flags, `cbrt_hard_case::<false>` `fma_t`, `gamma.rs` RN check, and `x86` SSE2 `cfg` gating.
3. **Clean up packaging & public docs (F4, F11, F13):** Exclude `HANDOFF.md`, `AGENTS.md`, `build_libm.sh`, `scripts/`, etc. from `Cargo.toml`; export `FP_ILOGB0`/`FP_ILOGBNAN`; document `fmax`/`fmin` `±0.0`, `lrint`/`lround` OOR/`i64`, `lgamma`, `remquo`, and `sqrt_portable` scope; add `[package.metadata.docs.rs]`.
4. **Strengthen tests & benchmarks:** Tighten `fp_flags_within_glibc` to check missing flags; widen proptest ranges (`fma`, `sqrt`, `cbrt`, `tan`, `cosh`, `exp10`, `expm1`, `lgamma`, `pow`, `fmod`/`remquo`); add `fdim` directed tests and big-endian/`i586`/`cargo doc` CI jobs; fix the double-indirect `OnceLock` glibc wrapper bias in `benches/common/mod.rs`.
5. **Quick high-leverage perf wins (optional for `0.1.0`):** Fix `cbrt`'s 7% hot-path `exact_cube` call (`1.53×` -> near parity), fuse `sincos`'s duplicated table+poly evaluation, and use ARMv8 `frint*` instructions on `aarch64`.
