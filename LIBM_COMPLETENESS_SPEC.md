# `fastmaths` Complete `libm` Replacement Specification

This document specifies the remaining gaps between `fastmaths` and a complete, self-contained glibc `libm` replacement across Linux and macOS (`x86_64` and `aarch64`), along with the recommended architecture, rollout order, and verification plan for closing each gap.

---

## 1. Current Baseline & Audit Correction

`fastmaths` currently provides a self-contained, `no_std` **`f64`** math library targeting glibc parity (`< 1.0 ULP` for transcendentals, bit-exact for exact and correctly-rounded functions), with hardware FMA and `soft-fma` paths tested across Linux (`x86_64`, `aarch64`), macOS (`x86_64`, `aarch64`), and `wasm32`.

### Gap Audit Summary

| Area | Status in `fastmaths` | Notes |
|---|---|---|
| **`lgamma_r` (`f64`)** | **Missing** | Only `lgamma(x) -> f64` is exported (`src/math/gamma.rs`); internal `ieee754_lgamma` does not compute `signgam`. |
| **Bessel functions (`j0`/`j1`/`jn`/`y0`/`y1`/`yn`)** | **Missing** | None implemented for `f64` (or `f32`/`*l`). |
| **All `f32` (`*f`) routines** | **Missing** | Crate is `f64`-only; downstream crates currently pull in the external `libm` crate for `f32`. |
| **80-bit `LongDouble` / `binary128` (`*l`) routines** | **Missing** | No `f80` or `f128` routines exist. |
| **IEEE 754 `fenv` flags & directed rounding (`f64`)** | **Largely implemented** | Already implemented and verified against MPFR and glibc on `x86_64` and `aarch64` (Linux & macOS). Only narrow edge cases remain (detailed in Section 5). |

---

## 2. Recommended Rollout Order

Tackle the work in five incremental phases ordered by value-to-effort ratio and dependency order:

1. **Phase 1 — `lgamma_r` (`f64`)**: Trivial addition on top of existing `src/math/gamma.rs`; immediately eliminates the `lgamma_r` gap.
2. **Phase 2 — `f64` Bessel functions (`j0`, `j1`, `jn`, `y0`, `y1`, `yn`)**: Completes the POSIX/glibc `f64` special-function surface using existing double-double, FMA, and Payne-Hanek trig reduction machinery.
3. **Phase 3 — Complete `f32` (`*f`) routine family**: Highest downstream impact — eliminates the external `libm` dependency for `f32`, enables exhaustive $2^{32}$ MPFR verification, and achieves `< 0.5 ULP` correct rounding on most unary functions using `f64` intermediate arithmetic.
4. **Phase 4 — Directed rounding & C `libm` wrapper boundary closure**: Close the remaining `sin`/`cos`/`tan`/`sincos` directed-rounding last-bit gap and document the minimal C `errno` boundary so downstream `fenv_wrappers/` can be retired for `f64`/`f32`.
5. **Phase 5 — Extended precision (`f80` / `f128` for C `*l`)**: Isolated behind opt-in Cargo features and explicit format types so platform-specific C `long double` ABIs are modeled cleanly without bloating default `f64`/`f32` builds.

---

## 3. Phase 1: `lgamma_r` (`f64`)

### Public API

Follow `fastmaths`'s existing out-parameter convention (`frexp`, `modf`, `remquo`, `sincos` return tuples rather than taking mutable pointers):

```rust
/// Natural logarithm of `|Gamma(x)|` and the sign of `Gamma(x)` (`+1` or `-1`).
///
/// Matches glibc's `lgamma_r` conventions for `signgam`, poles, zeros,
/// infinities, NaNs, directed rounding, and exception flags.
pub fn lgamma_r(x: f64) -> (f64, i32)
```

Keep `pub fn lgamma(x: f64) -> f64` calling `lgamma_r(x).0` (or sharing `ieee754_lgamma_r<HW>` with the sign computation inlined and dead-code-eliminated when discarded so `lgamma` sees zero overhead).

### Exact `signgam` Semantics (glibc Parity)

| Input `x` | Result | `signgam` | Flags |
|---|---|---|---|
| `NaN` | quiet `NaN` (payload kept) | `+1` | `INVALID` only if sNaN |
| `+∞` | `+∞` | `+1` | none |
| `-∞` | `+∞` | `+1` | none |
| `+0.0` | `+∞` | `+1` | `DIVBYZERO` |
| `-0.0` | `+∞` | `-1` | `DIVBYZERO` |
| Negative integer (`-1.0`, `-2.0`, …, or `x <= -2^52`) | `+∞` | `+1` | `DIVBYZERO` |
| `x > 0.0` (finite, including `1.0`, `2.0`) | `ln(Gamma(x))` | `+1` | exact `0.0` at `1.0`/`2.0`; `OVERFLOW\|INEXACT` on overflow |
| Negative non-integer `x < 0.0` | `ln(\|Gamma(x)\|)` | `-1` if `floor(x)` is odd, `+1` if `floor(x)` is even | `INEXACT` (and `OVERFLOW` if overflow) |

> **Implementation note:** `ieee754_lgamma` in `src/math/gamma.rs` already computes `negative = (t >> 63) != 0` and `fx = if negative { floor(x) } else { 0.0 }`. For negative non-integers (`-2^52 < x < 0`), `fx` fits cleanly in `i64`, so `signgam` is simply `if (fx as i64) & 1 != 0 { -1 } else { 1 }` (handling `-0.0` explicitly as `-1` before the `x == fx` check).

### Validation
- Compare `(val, signgam)` against MPFR (`rug::Float::ln_gamma_round`) across all four rounding modes and against glibc's `lgamma_r` in `src/tests/glibc.rs` (including all special values above and negative non-integers straddling integer poles and large magnitudes near `-2^52`).

---

## 4. Phase 2: `f64` Bessel Functions (`j0`, `j1`, `jn`, `y0`, `y1`, `yn`)

### Public API

```rust
pub fn j0(x: f64) -> f64;
pub fn j1(x: f64) -> f64;
pub fn jn(n: i32, x: f64) -> f64;
pub fn y0(x: f64) -> f64;
pub fn y1(x: f64) -> f64;
pub fn yn(n: i32, x: f64) -> f64;
```

### Edge-Case & Flag Contract (glibc Parity)

- **`NaN`**: Return quieted `NaN` (preserving payload; `INVALID` only for sNaN).
- **`±0.0`**:
  - `j0(±0.0) = 1.0`, `j1(±0.0) = ±0.0` (exact, no flags).
  - `jn(0, ±0.0) = 1.0`, `jn(n != 0, ±0.0) = ±0.0` with sign matching `(-1)^n` / `x` per glibc (check negative odd `n` and `-0.0` explicitly against glibc!).
  - `y0(±0.0) = -∞`, `y1(±0.0) = -∞`, `yn(n, ±0.0) = ±∞` (`-∞` for `n >= 0` and even `n < 0`, `+∞` for odd `n < 0`), raising `DIVBYZERO`.
- **`x < 0.0`**:
  - `y0`, `y1`, `yn`: return `domain_nan(x)` (raises `INVALID`).
  - `j0(-x) = j0(x)` (even), `j1(-x) = -j1(x)` (odd), `jn(n, -x) = (-1)^n jn(n, x)`.
- **`n < 0`**:
  - `jn(-n, x) = (-1)^n jn(n, x)`, `yn(-n, x) = (-1)^n yn(n, x)`.
  - Always use `n.unsigned_abs()` so `n = i32::MIN` never overflows.
- **`±∞`**:
  - `j0(±∞) = +0.0`, `j1(±∞) = +0.0`, `jn(n, ±∞) = +0.0`, `y0(+∞) = +0.0`, `y1(+∞) = +0.0`, `yn(n, +∞) = +0.0` (no flags; verify signed zero for all `n` against glibc).
  - `y0(-∞)`, `y1(-∞)`, `yn(n, -∞)` -> `domain_nan(x)` (`INVALID`).

### Algorithmic Strategy

Module layout: `src/math/bessel.rs` + `src/math/bessel_data.rs` (table-driven, MPFR-generated via a script in `scripts/`).

1. **`j0` / `y0` / `j1` / `y1`:**
   - **Tiny `|x|`** (`|x| < 2^-27`): Taylor leading terms with `round_tiny` so subnormal underflow and directed rounding flags match IEEE 754 (`j0(x) ≈ 1 - x^2/4`, `j1(x) ≈ x/2`, `y0(x) ≈ (2/π)(ln(x/2) + γ)`, `y1(x) ≈ -2/(π x)`).
   - **Small / medium `|x|`** (`|x| <= ~32` or `~64`): Piecewise minimax polynomials / rational approximations in double-double, with **dedicated zero-centered polynomials around each root** (or compensated evaluation) to avoid catastrophic cancellation near zeros of $J_0, J_1, Y_0, Y_1$.
   - **Large `|x|`**: Asymptotic expansion
     $$J_\nu(x) \sim \sqrt{\frac{2}{\pi x}}\bigl(P_\nu(x)\cos\theta - Q_\nu(x)\sin\theta\bigr), \quad \theta = x - \frac{\nu\pi}{2} - \frac{\pi}{4}$$
     evaluated in double-double using `fastmaths`'s existing Payne-Hanek range reduction (`src/math/trig.rs`) for `x` so large arguments (`|x| > 2^20`, up to `f64::MAX`) do not lose phase accuracy. Use a Ziv-style error bound test (`ub == lb`) falling back to a higher-precision path when `P cos θ - Q sin θ` cancels near a root.
2. **`jn(n, x)` / `yn(n, x)`:**
   - Dispatch `n == 0` -> `j0`/`y0`, `n == 1` -> `j1`/`y1`.
   - **`yn(n, x)`**: Forward recurrence $Y_{k+1}(x) = \frac{2k}{x} Y_k(x) - Y_{k-1}(x)$ is numerically stable for $Y_n$; track scaling/overflow cleanly and return `overflow(sign)` when exceeding `f64::MAX`. For small $x$ and large $n$, detect guaranteed overflow early without looping $n$ times.
   - **`jn(n, x)`**:
     - Forward recurrence is stable only for $x \gtrsim n$; for $n > x$, forward recurrence blows up exponentially due to the $Y_n$ solution.
     - Use **Miller's backward recurrence** (starting from $M > n$ where $J_M(x)$ is negligible, normalizing against $J_0(x)$ or $J_1(x)$ or the Neumann sum $J_0 + 2\sum J_{2k} = 1$) in double-double (with periodic rescaling to prevent overflow/underflow).
     - For very large $n$ and $x$ near the turning point $x \approx n$, evaluate in double-double or via continued fraction for $J_n'(x)/J_n(x)$ / uniform Olver asymptotic expansion so runtime stays bounded even for $n = 10^6$ or `i32::MAX`.

### Accuracy & Testing
- Target `< 1.0 ULP` across normal inputs (note: glibc's `j0`/`j1`/`y0`/`y1`/`jn`/`yn` have historically had >2–9 ULP errors near zeros; targeting `< 1.0 ULP` with Ziv fallback beats glibc while maintaining full edge-case/flag parity).
- MPFR (`rug::Float`) directly supports `j0`, `j1`, `jn`, `y0`, `y1`, `yn` — add MPFR references, directed-rounding tests, root-neighborhood stress tests, proptests, and glibc flag/perf comparisons.

---

## 5. Phase 3: Complete `f32` (`*f`) Routine Family

### Public API Design

Two ergonomic, clean options (recommended: **both** module-scoped and optional flat C-style re-exports, or module-scoped first):

- **Recommended primary surface:** `fastmaths::f32` submodule mirroring `fastmaths::*` (`fastmaths::f32::exp`, `fastmaths::f32::ln`, `fastmaths::f32::sin`, `fastmaths::f32::lgamma_r`, `fastmaths::f32::j0`, …), keeping the root crate namespace clean and idiomatic for Rust callers.
- **Optional flat C-libm aliases:** `pub mod c_names` or root `*f` aliases (`expf`, `logf`, `sinf`, …) if a C ABI / `libm` drop-in crate consumes them directly. (Note: `f32::ln` matches `f64`'s `fastmaths::ln`; if C aliases are added, `logf` maps to `f32::ln`.)

### Full Routine Inventory (~64 functions)

Mirror every `f64` function plus `lgamma_r` and Bessel functions:
- **Exponential:** `exp`, `exp2`, `exp10`, `expm1`
- **Logarithmic:** `ln`, `log2`, `log10`, `log1p`
- **Trigonometric:** `sin`, `cos`, `tan`, `sincos`, `asin`, `acos`, `atan`, `atan2`
- **Hyperbolic:** `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh`
- **Power & root:** `pow`, `sqrt`, `cbrt`, `hypot`
- **Special:** `erf`, `erfc`, `lgamma`, `lgamma_r`, `tgamma`, `j0`, `j1`, `jn`, `y0`, `y1`, `yn`
- **Rounding:** `floor`, `ceil`, `trunc`, `round`, `rint`, `nearbyint`, `lrint`, `llrint`, `lround`, `llround`
- **Remainders:** `fmod`, `remainder`, `remquo`
- **Scaling & decomposition:** `frexp`, `ldexp`, `scalbn`, `scalbln`, `logb`, `ilogb`, `modf`
- **Other:** `fma`, `fdim`, `fmax`, `fmin`, `nextafter`, `copysign`, `fabs`
- **Classification:** `fpclassify`, `isfinite`, `isinf`, `isnan`, `signbit`

### First-Principles Implementation Strategy for `f32`

Because `f64` has **53 bits of significand vs. `f32`'s 24 bits (29 extra guard bits)**, `f32` routines should **not** be mechanical search-and-replace clones of the `f64` double-double algorithms:

1. **Unary & binary transcendentals (`exp`, `ln`, `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `sinh`, `cosh`, `tanh`, `erf`, `erfc`, `cbrt`, `pow`, `atan2`, `hypot`, `lgamma`, `tgamma`, Bessel):**
   - Compute in **`f64`** (using hardware FMA when available, plain `f64` arithmetic when `soft-fma` — no `split_26` Dekker emulation needed for most `f32` fast paths!).
   - With ~50+ bits of accuracy in `f64`, the probability of hitting a Table-Maker's Dilemma midpoint for `f32` is tiny (~$2^{-26}$). A small, static **hard-to-round exception table** (CORE-MATH `binary32` style) or a cold `f64`-pair fallback makes virtually every unary `f32` routine **correctly rounded (`<= 0.5 ULP` in RN, exact in all 4 directed rounding modes)** with tiny code size and very high throughput!
   - **Double-rounding prevention:** Never blindly cast `y_f64 as f32` when `y_f64` might sit near an `f32` midpoint (or subnormal boundary) in directed modes:
     - Check whether the `f64` result lies within the approximation error band of a rounding boundary (for `f32` normal outputs, bits `28..0` of the `f64` significand near `0x1000_0000` for RN or `0x0000_0000` for directed modes).
     - In the cold boundary/subnormal path, compute with enough extra bits (or round-to-odd in `f64`) before casting to `f32`, and handle `f32` tininess (before vs. after rounding on `aarch64` vs. `x86_64`) using `f32`-typed `overflow_f32`/`underflow_f32`/`domain_nan_f32`/`div_by_zero_f32` helpers in `src/math/f32/utils.rs`.
2. **Hardware-accelerated exact `f32` primitives:**
   - `sqrt`: `sqrtss`/`vsqrtss` (`x86_64`/`x86`+SSE), `fsqrt s` (`aarch64`), `f32x4_sqrt` (`wasm32`+`simd128`), portable integer fallback otherwise.
   - `fma`: `vfmadd213ss` (`x86_64`+FMA), `fmadd s` (`aarch64`), exact `f64`-based round-to-odd software `fmaf` (note: computing `(a as f64) * (b as f64) + (c as f64)` with Dekker exact error + sticky bit in `f64` is much simpler and faster than full `u128` software `fma`!).
   - `floor`/`ceil`/`trunc`/`round`/`rint`/`nearbyint`/`lrint`/`lround`: SSE4.1 `roundss`, `cvtss2si`, and AArch64 `frint{m,p,z,a,x,i} s`, `fcvtzs x, s`, `fcvtas x, s`.
3. **Directory layout:**
   - `src/math/f32/` with `mod.rs`, `utils.rs`, `arch.rs`, and one file per function family (cleanly separated from `f64` code, sharing `crate::math::arch::{Rounding, rounding_mode, fma_available}`!).

### Verification Strategy for `f32`
- **Exhaustive $2^{32}$ verification (major advantage over `f64`!):**
  - Every unary `f32` function has only $4.29 \times 10^9$ possible inputs. In release mode with Rayon across CPU cores, an exhaustive sweep of a single unary `f32` function against a fast high-precision oracle (or MPFR on boundary candidates) completes in **seconds**.
  - Add an opt-in exhaustive test harness (`tests/exhaustive_f32.rs`, gated behind an env var or `--ignored`) that checks **every single `u32` bit pattern** in all 4 rounding modes!
- Standard CI tests: MPFR unit tests, CORE-MATH `binary32` worst-case lists, 50-run MPFR proptests (especially for `powf`, `atan2f`, `hypotf`, `fmaf`, `fmodf`, `remainderf`, `remquof`, `jnf`, `ynf`), IEEE flag parity against glibc `*f`, and `vs_glibc` / Criterion benchmarks for `f32`.

---

## 6. Phase 4: Directed Rounding & C `libm` Wrapper Boundary Closure

### Closing Remaining `f64` Directed-Rounding Gaps
Currently, every `f64` routine except `sin`, `cos`, `tan`, and `sincos` honors directed rounding to `< 1.0 ULP` (and exact/correctly-rounded routines are bit-exact). For `sin`/`cos`/`tan`/`sincos`, `src/lib.rs` currently documents a `0.6 ULP` bound where the last bit can vary with rounding mode.

- **Recommended fix (zero hot-path cost):**
  - Inside `sin`, `cos`, `tan`, `sincos`, keep the fast RN path untouched when `rounds_to_nearest()` holds (or check `ub != lb` with an error margin wide enough to detect directed-mode boundary crossings when `!rounds_to_nearest()`).
  - When `!rounds_to_nearest()`, route through a `#[cold]` double-double final evaluation (`hi + lo` with tight error bound and `Ziv` refinement, matching the pattern already used in `src/math/gamma.rs:1335` and `src/math/pow.rs`).
  - Result: **all** `f64` routines strictly honor all 4 IEEE rounding modes, allowing downstream consumers to remove directed-rounding wrappers completely.

### Clarifying the C `errno` Boundary
- `fastmaths` is `no_std` and **intentionally does not touch C `errno`** (`EDOM`/`ERANGE`).
- Any C-ABI `libm` shim built on top of `fastmaths` should **not** duplicate 3,000 lines of `fenv` / rounding-mode wrappers:
  - IEEE 754 exception flags (`FE_INVALID`, `FE_DIVBYZERO`, `FE_OVERFLOW`, `FE_UNDERFLOW`, `FE_INEXACT`) and directed rounding are already handled natively by `fastmaths` on `x86_64` and `aarch64` (Linux and macOS).
  - The C-ABI layer only needs thin `errno` post-checks (only when `math_errhandling & MATH_ERRNO` is required):
    - `EDOM`: finite/non-NaN input produced `NaN` (with `FE_INVALID` raised).
    - `ERANGE`: finite input produced `±∞` (overflow or pole) or `±0.0`/subnormal with `FE_UNDERFLOW` raised.
  - Also note intentional Rust-ergonomic API differences from C `libm` already documented in `README.md` (`isinf -> bool`, `lrint/lround -> i64`, `fmax/fmin` ordering `+0.0 > -0.0`, `lgamma` without global `signgam`), which a C ABI wrapper maps trivially.

---

## 7. Phase 5: Extended Precision / `LongDouble` (`*l`) Routines

### Target ABI Reality Check

C's `long double` is **not** a single format across Linux and macOS `x86_64`/`aarch64`:

| Target | C `long double` format | Layout |
|---|---|---|
| `x86_64-unknown-linux-gnu` | **80-bit x87 extended** | 1 sign + 15 exp + explicit integer bit + 63 frac (64-bit significand), padded to 16 bytes (`align(16)`) |
| `x86_64-apple-darwin` | **80-bit x87 extended** | Same 16-byte System V ABI layout |
| `aarch64-unknown-linux-gnu` | **IEEE 754 `binary128`** | 1 sign + 15 exp + 112 frac (113-bit significand), 16 bytes (`align(16)`) |
| `aarch64-apple-darwin` | **IEEE 754 `binary64` (`f64`)** | Identical to `f64` — already complete! |

### Recommended Architecture

1. **Gate behind opt-in Cargo features (`f80`, `f128`):**
   - Keeps default `fastmaths` builds fast, lean, and `no_std` without paying compile time or binary size for extended-precision tables when unused.
2. **Model formats explicitly rather than pretending `long double` is always 80-bit:**
   - **`fastmaths::f80`**: Explicit `#[repr(C, align(16))] pub struct F80 { pub significand: u64, pub sign_exp: u16, _pad: [u16; 3] }` (matching the System V x86_64 16-byte ABI layout; provide `from_bytes`/`to_bytes`, `from_f64`/`to_f64`, and raw `u64`/`u16` constructors).
   - **`fastmaths::f128`** (later, or in parallel for `aarch64-unknown-linux-gnu`): Represent via `u128` (or Rust's nightly/future stable `f128` once stabilized beyond MSRV).
   - A downstream C `libm` maps `long double` per target: `f80` on `x86_64` (Linux/macOS), `f128` on `aarch64` Linux, and `f64` on `aarch64` macOS.
3. **Pure-software arithmetic (avoid legacy x87 transcendental opcodes):**
   - Do **not** rely on x87 transcendentals (`fsin`, `fcos`, `fptan`, `f2xm1`, `fyl2x`): they have severe accuracy/range bugs (e.g., 66-bit $\pi$ in `fsin`), poor performance on modern CPUs, and cannot run on non-x86 hosts for cross-testing.
   - Implement `f80` core arithmetic (`add`, `sub`, `mul`, `div`, `sqrt`, `fma`, rounding) and elementary functions using `u128` / `[u64; 3]` fixed-point and `f64`-seeded Newton/polynomial iterations with MPFR-generated tables (64-bit significand needs ~80–96 internal bits, which fits cleanly in `u128`!).
   - **Critical x87 edge cases for glibc parity:** explicitly handle non-canonical 80-bit bit patterns (pseudo-denormals, unnormals, pseudo-infinities, pseudo-NaNs, and explicit integer bit `0` vs `1`), which glibc `libm` x86_64 tests rigorously.
   - **Exception flags & rounding modes:** read active rounding mode via `crate::math::arch::rounding_mode()` (note: on x86_64, C `fesetround` updates **both** MXCSR and the x87 FPU control word!) and raise IEEE flags via the existing volatile `utils` helpers so `fetestexcept()` sees identical flags to glibc `*l`.
4. **Validation:**
   - MPFR natively models both 80-bit extended (`prec = 64`, `emin = -16444`, `emax = 16384`, `mpfr_subnormalize`) and `binary128` (`prec = 113`, `emin = -16493`, `emax = 16384`, `mpfr_subnormalize`).
   - Add opt-in `dlopen` comparisons against glibc `*l` (`expl`, `logl`, `sinl`, etc.) on Linux `x86_64` (`f80`) and Linux `aarch64` (`f128`).

---

## 8. Cross-Cutting Acceptance Criteria

Every phase must satisfy `AGENTS.md` and CI requirements before merging to `master`:

- **Self-contained `no_std`**: zero calls to system `libm` in library code.
- **Accuracy**: `< 1.0 ULP` vs. MPFR across all four rounding modes (bit-exact for exact and correctly-rounded functions; `< 0.5 ULP` / correctly rounded where feasible for `f32`).
- **Flags & directed rounding**: verified against MPFR (`src/tests/rounding.rs`, `tests/range_flags.rs`) and glibc (`fp_flags_within_glibc`) on Linux and macOS (`x86_64` and `aarch64`).
- **Thorough MPFR testing**: `scripts/run_mpfr_proptest_loop.sh 50` passing for both default (HW FMA) and `FEATURES=soft-fma`, plus exhaustive $2^{32}$ runs for unary `f32` functions.
- **Performance**: benchmarked via `benches/vs_glibc.rs` and Criterion benches targeting parity with or better than glibc.
- **Build matrix**: passes `cargo fmt --check`, `cargo clippy --all-targets --all-features -- -D warnings`, MSRV (`1.86.0`), `wasm32-wasip1`, `x86_64`/`aarch64` Linux & macOS, and `i586`/`s390x` library clippy checks.
