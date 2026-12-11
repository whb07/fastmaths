//! fastmaths against the system libm (glibc on Linux, libSystem on macOS),
//! per call: throughput (independent calls) and latency (each call's argument
//! depends on the previous result).
//!
//! Both sides are called through function pointers, as a C caller would
//! call them: inlined into a benchmark loop, a function's timing shifts with
//! how the loop happens to be scheduled. The libm is loaded with dlopen, so a
//! libm function the Rust toolchain bundles (cbrt) cannot stand in for it.
//!
//! Run (on Linux, pinning to one core steadies the numbers):
//!   taskset -c 2 cargo bench --bench vs_glibc
//! This measures the generic build that downstream crates get; add
//! RUSTFLAGS="-C target-cpu=x86-64-v3" (or native) to measure a build that
//! assumes FMA.
//! Optional: a substring filter as the first argument, and
//! FASTMATHS_MAX_RATIO=<r> to exit non-zero when a fastmaths/libm ratio
//! (throughput or latency) exceeds r.
//! Times are medians of interleaved samples. Ratios are paired and include
//! their interquartile range.
//! Set FASTMATHS_BENCH_RANGES=1 to also time narrower and wider input ranges
//! and atan2 in each rounding mode.

#[cfg(any(target_os = "linux", target_os = "macos"))]
mod common;

#[cfg(all(
    any(target_os = "linux", target_os = "macos"),
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
#[path = "../tests/support/rounding.rs"]
mod rounding;

#[cfg(any(target_os = "linux", target_os = "macos"))]
mod imp {
    use super::common;
    use std::hint::black_box;
    use std::time::Instant;

    type F1 = fn(f64) -> f64;
    type F2 = fn(f64, f64) -> f64;
    type C1 = unsafe extern "C" fn(f64) -> f64;
    type C2 = unsafe extern "C" fn(f64, f64) -> f64;

    const N: usize = 4096;
    const ROUNDS: usize = 40;
    const REPEATS: usize = 11;

    fn inputs(lo: f64, hi: f64, seed: u64) -> Vec<f64> {
        let mut s = seed;
        (0..N)
            .map(|_| {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                lo + (hi - lo) * ((s >> 11) as f64 / (1u64 << 53) as f64)
            })
            .collect()
    }

    /// One throughput and one dependent-call latency sample, in ns/call.
    fn time(call: &impl Fn(f64, f64) -> f64, xs: &[f64], ys: &[f64]) -> (f64, f64) {
        let per_call = |t: Instant| t.elapsed().as_nanos() as f64 / (ROUNDS * N) as f64;
        let t = Instant::now();
        let mut acc = 0.0;
        for _ in 0..ROUNDS {
            for (&x, &y) in xs.iter().zip(ys) {
                acc += call(black_box(x), black_box(y));
            }
        }
        black_box(acc);
        let throughput = per_call(t);
        let t = Instant::now();
        let mut prev = 0.0f64;
        for _ in 0..ROUNDS {
            for (&x, &y) in xs.iter().zip(ys) {
                // All latency workloads produce finite results.
                prev = call(x + prev * 0.0, y);
            }
        }
        black_box(prev);
        (throughput, per_call(t))
    }

    struct Samples {
        fast: f64,
        libm: f64,
        ratio: f64,
        q1: f64,
        q3: f64,
    }

    impl Samples {
        fn paired(mut fast: [f64; REPEATS], mut libm: [f64; REPEATS]) -> Self {
            let mut ratios: [f64; REPEATS] = core::array::from_fn(|i| fast[i] / libm[i]);
            ratios.sort_by(f64::total_cmp);
            fast.sort_by(f64::total_cmp);
            libm.sort_by(f64::total_cmp);
            Self {
                fast: fast[REPEATS / 2],
                libm: libm[REPEATS / 2],
                ratio: ratios[REPEATS / 2],
                q1: ratios[REPEATS / 4],
                q3: ratios[3 * REPEATS / 4],
            }
        }
    }

    fn measure(
        f: &impl Fn(f64, f64) -> f64,
        g: &impl Fn(f64, f64) -> f64,
        xs: &[f64],
        ys: &[f64],
    ) -> (Samples, Samples) {
        let mut fast = [(0.0, 0.0); REPEATS];
        let mut libm = fast;
        for i in 0..REPEATS {
            if i % 2 == 0 {
                fast[i] = time(f, xs, ys);
                libm[i] = time(g, xs, ys);
            } else {
                libm[i] = time(g, xs, ys);
                fast[i] = time(f, xs, ys);
            }
        }
        (
            Samples::paired(fast.map(|s| s.0), libm.map(|s| s.0)),
            Samples::paired(fast.map(|s| s.1), libm.map(|s| s.1)),
        )
    }

    /// `fastmaths::f128` against glibc's `long double` functions, which are
    /// binary128 on AArch64 Linux. Stable Rust has no type with that ABI
    /// (the value travels in `v0`), so the C functions are called through a
    /// few instructions of assembly.
    #[cfg(all(target_os = "linux", target_arch = "aarch64", feature = "f128"))]
    mod long_double {
        use super::{N, REPEATS, ROUNDS, Samples};
        use fastmaths::f128::{self as m, F128};
        use std::hint::black_box;
        use std::time::Instant;

        type Sym = *const core::ffi::c_void;

        #[inline(never)]
        fn call1(g: Sym, x: u128) -> u128 {
            let (lo, hi): (u64, u64);
            // SAFETY: `g` is a `long double (*)(long double)`; the argument and
            // the result are in v0 (AAPCS64), and every caller-saved register
            // is declared clobbered.
            unsafe {
                core::arch::asm!(
                    "fmov d0, {lo}",
                    "mov v0.d[1], {hi}",
                    "blr {g}",
                    "fmov x0, d0",
                    "mov x1, v0.d[1]",
                    g = in(reg) g,
                    lo = in(reg) x as u64,
                    hi = in(reg) (x >> 64) as u64,
                    lateout("x0") lo,
                    lateout("x1") hi,
                    clobber_abi("C"),
                );
            }
            (u128::from(hi) << 64) | u128::from(lo)
        }

        #[inline(never)]
        fn call2(g: Sym, x: u128, y: u128) -> u128 {
            let (lo, hi): (u64, u64);
            // SAFETY: as in `call1`, with the second argument in v1.
            unsafe {
                core::arch::asm!(
                    "fmov d0, {xlo}",
                    "mov v0.d[1], {xhi}",
                    "fmov d1, {ylo}",
                    "mov v1.d[1], {yhi}",
                    "blr {g}",
                    "fmov x0, d0",
                    "mov x1, v0.d[1]",
                    g = in(reg) g,
                    xlo = in(reg) x as u64,
                    xhi = in(reg) (x >> 64) as u64,
                    ylo = in(reg) y as u64,
                    yhi = in(reg) (y >> 64) as u64,
                    lateout("x0") lo,
                    lateout("x1") hi,
                    clobber_abi("C"),
                );
            }
            (u128::from(hi) << 64) | u128::from(lo)
        }

        /// Throughput and dependent-call latency of `call`, ns per call.
        fn time(call: &dyn Fn(F128, F128) -> F128, xs: &[F128], ys: &[F128]) -> (f64, f64) {
            let rounds = (ROUNDS / 8).max(1);
            let per_call = |t: Instant| t.elapsed().as_nanos() as f64 / (rounds * xs.len()) as f64;
            let t = Instant::now();
            let mut acc = 0u128;
            for _ in 0..rounds {
                for (&x, &y) in xs.iter().zip(ys) {
                    acc ^= call(black_box(x), black_box(y)).to_bits();
                }
            }
            black_box(acc);
            let throughput = per_call(t);
            let t = Instant::now();
            let mut prev = 0u128;
            // An opaque zero: the next argument waits for the previous
            // result without changing.
            let zero = black_box(0u128);
            for _ in 0..rounds {
                for (&x, &y) in xs.iter().zip(ys) {
                    let x = F128::from_bits(x.to_bits() ^ (prev & zero));
                    prev = call(black_box(x), y).to_bits();
                }
            }
            black_box(prev);
            (throughput, per_call(t))
        }

        fn measure(
            f: &dyn Fn(F128, F128) -> F128,
            g: &dyn Fn(F128, F128) -> F128,
            xs: &[F128],
            ys: &[F128],
        ) -> (Samples, Samples) {
            let mut fast = [(0.0, 0.0); REPEATS];
            let mut libm = fast;
            for i in 0..REPEATS {
                if i % 2 == 0 {
                    fast[i] = time(f, xs, ys);
                    libm[i] = time(g, xs, ys);
                } else {
                    libm[i] = time(g, xs, ys);
                    fast[i] = time(f, xs, ys);
                }
            }
            (
                Samples::paired(fast.map(|s| s.0), libm.map(|s| s.0)),
                Samples::paired(fast.map(|s| s.1), libm.map(|s| s.1)),
            )
        }

        /// Values in `[lo, hi)` with random low significand bits.
        fn inputs(lo: f64, hi: f64, seed: u64) -> Vec<F128> {
            let mut s = seed;
            (0..N / 16)
                .map(|_| {
                    s ^= s << 13;
                    s ^= s >> 7;
                    s ^= s << 17;
                    let v = lo + (hi - lo) * ((s >> 11) as f64 / (1u64 << 53) as f64);
                    F128::from_bits(F128::from_f64(v).to_bits() | u128::from(s >> 4))
                })
                .collect()
        }

        pub fn run(
            lib: &libloading::Library,
            report: &mut impl FnMut(&str, (Samples, Samples)),
            wanted: &impl Fn(&str) -> bool,
        ) {
            let sym =
                |name: &str| -> Sym { unsafe { *lib.get::<Sym>(name.as_bytes()).expect(name) } };
            type U1 = fn(F128) -> F128;
            type U2 = fn(F128, F128) -> F128;
            let unary: [(&str, U1, f64, f64); 30] = [
                ("expl", m::exp, -20.0, 20.0),
                ("exp2l", m::exp2, -20.0, 20.0),
                ("exp10l", m::exp10, -10.0, 10.0),
                ("expm1l", m::expm1, -1.0, 1.0),
                ("logl", m::ln, 1e-3, 1e3),
                ("log2l", m::log2, 1e-3, 1e3),
                ("log10l", m::log10, 1e-3, 1e3),
                ("log1pl", m::log1p, -0.5, 1.0),
                ("sinl", m::sin, -10.0, 10.0),
                ("cosl", m::cos, -10.0, 10.0),
                ("tanl", m::tan, -10.0, 10.0),
                ("asinl", m::asin, -1.0, 1.0),
                ("acosl", m::acos, -1.0, 1.0),
                ("atanl", m::atan, -10.0, 10.0),
                ("sinhl", m::sinh, -10.0, 10.0),
                ("coshl", m::cosh, -10.0, 10.0),
                ("tanhl", m::tanh, -5.0, 5.0),
                ("asinhl", m::asinh, -10.0, 10.0),
                ("acoshl", m::acosh, 1.0, 100.0),
                ("atanhl", m::atanh, -0.99, 0.99),
                ("erfl", m::erf, -4.0, 4.0),
                ("erfcl", m::erfc, -4.0, 10.0),
                ("cbrtl", m::cbrt, -1e3, 1e3),
                ("sqrtl", m::sqrt, 0.0, 1e3),
                ("lgammal", m::lgamma, 0.1, 50.0),
                ("tgammal", m::tgamma, 0.1, 50.0),
                ("j0l", m::j0, 0.1, 38.0),
                ("y0l", m::y0, 0.1, 38.0),
                ("floorl", m::floor, -1e3, 1e3),
                ("rintl", m::rint, -1e3, 1e3),
            ];
            for (i, (name, f, lo, hi)) in unary.into_iter().enumerate() {
                if !wanted(name) {
                    continue;
                }
                let g = black_box(sym(name));
                let f = black_box(f);
                let xs = inputs(lo, hi, 800 + i as u64);
                report(
                    name,
                    measure(
                        &|x, _| f(x),
                        &|x, _| F128::from_bits(call1(g, x.to_bits())),
                        &xs,
                        &xs,
                    ),
                );
            }
            let binary: [(&str, U2, f64, f64, f64, f64); 5] = [
                ("powl", m::pow, 0.1, 10.0, -10.0, 10.0),
                ("atan2l", m::atan2, -10.0, 10.0, -10.0, 10.0),
                ("hypotl", m::hypot, -1e3, 1e3, -1e3, 1e3),
                ("fmodl", m::fmod, -1e6, 1e6, 0.5, 100.0),
                ("remainderl", m::remainder, -1e6, 1e6, 0.5, 100.0),
            ];
            for (i, (name, f, xlo, xhi, ylo, yhi)) in binary.into_iter().enumerate() {
                if !wanted(name) {
                    continue;
                }
                let g = black_box(sym(name));
                let f = black_box(f);
                let xs = inputs(xlo, xhi, 900 + i as u64);
                let ys = inputs(ylo, yhi, 950 + i as u64);
                report(
                    name,
                    measure(
                        &f,
                        &|x, y| F128::from_bits(call2(g, x.to_bits(), y.to_bits())),
                        &xs,
                        &ys,
                    ),
                );
            }
        }
    }

    pub fn run() {
        let filter = std::env::args().nth(1).filter(|a| !a.starts_with('-'));
        let max_ratio: Option<f64> = std::env::var("FASTMATHS_MAX_RATIO")
            .ok()
            .and_then(|v| v.parse().ok());
        let extended_ranges = std::env::var("FASTMATHS_BENCH_RANGES").as_deref() == Ok("1");
        let lib = common::libm_library();
        let c1 = |name: &str| -> C1 { unsafe { *lib.get::<C1>(name.as_bytes()).expect(name) } };
        let c2 = |name: &str| -> C2 { unsafe { *lib.get::<C2>(name.as_bytes()).expect(name) } };

        // (name, fastmaths, libm symbol, argument range)
        let unary: [(&str, F1, &str, f64, f64); 30] = [
            ("exp", fastmaths::exp, "exp", -20.0, 20.0),
            ("exp2", fastmaths::exp2, "exp2", -20.0, 20.0),
            ("exp10", fastmaths::exp10, common::EXP10, -10.0, 10.0),
            ("expm1", fastmaths::expm1, "expm1", -1.0, 1.0),
            ("ln", fastmaths::ln, "log", 1e-3, 1e3),
            ("log2", fastmaths::log2, "log2", 1e-3, 1e3),
            ("log10", fastmaths::log10, "log10", 1e-3, 1e3),
            ("log1p", fastmaths::log1p, "log1p", -0.5, 1.0),
            ("sin", fastmaths::sin, "sin", -10.0, 10.0),
            ("cos", fastmaths::cos, "cos", -10.0, 10.0),
            ("tan", fastmaths::tan, "tan", -10.0, 10.0),
            ("asin", fastmaths::asin, "asin", -1.0, 1.0),
            ("acos", fastmaths::acos, "acos", -1.0, 1.0),
            ("atan", fastmaths::atan, "atan", -10.0, 10.0),
            ("sinh", fastmaths::sinh, "sinh", -10.0, 10.0),
            ("cosh", fastmaths::cosh, "cosh", -10.0, 10.0),
            ("tanh", fastmaths::tanh, "tanh", -5.0, 5.0),
            ("asinh", fastmaths::asinh, "asinh", -10.0, 10.0),
            ("acosh", fastmaths::acosh, "acosh", 1.0, 100.0),
            ("atanh", fastmaths::atanh, "atanh", -0.99, 0.99),
            ("erf", fastmaths::erf, "erf", -4.0, 4.0),
            ("erfc", fastmaths::erfc, "erfc", -4.0, 10.0),
            ("cbrt", fastmaths::cbrt, "cbrt", -1e3, 1e3),
            ("sqrt", fastmaths::sqrt, "sqrt", 0.0, 1e3),
            ("lgamma", fastmaths::lgamma, "lgamma", 0.1, 50.0),
            ("tgamma", fastmaths::tgamma, "tgamma", 0.1, 50.0),
            ("j0", fastmaths::j0, "j0", 0.1, 38.0),
            ("j1", fastmaths::j1, "j1", 0.1, 38.0),
            ("y0", fastmaths::y0, "y0", 0.1, 38.0),
            ("y1", fastmaths::y1, "y1", 0.1, 38.0),
        ];
        let unary_ranges: [(&str, F1, &str, f64, f64); 15] = [
            (
                "expm1_tiny",
                fastmaths::expm1,
                "expm1",
                -1.0 / 128.0,
                1.0 / 128.0,
            ),
            ("expm1_wide", fastmaths::expm1, "expm1", -38.0, 40.0),
            ("erfc_negative", fastmaths::erfc, "erfc", -4.0, 0.0),
            ("erfc_near", fastmaths::erfc, "erfc", 0.0, 2.0),
            ("erfc_direct", fastmaths::erfc, "erfc", 2.0, 8.0),
            ("erfc_tail", fastmaths::erfc, "erfc", 8.0, 10.0),
            ("sin_huge", fastmaths::sin, "sin", 1e200, 1e300),
            ("cos_huge", fastmaths::cos, "cos", 1e200, 1e300),
            ("tan_huge", fastmaths::tan, "tan", 1e200, 1e300),
            ("lgamma_reflect", fastmaths::lgamma, "lgamma", -7.99, -7.01),
            ("tgamma_reflect", fastmaths::tgamma, "tgamma", -7.99, -7.01),
            ("j0_asymp", fastmaths::j0, "j0", 38.0, 1e4),
            ("j1_asymp", fastmaths::j1, "j1", 38.0, 1e4),
            ("y0_asymp", fastmaths::y0, "y0", 38.0, 1e4),
            ("y1_asymp", fastmaths::y1, "y1", 38.0, 1e4),
        ];
        // Single precision: (name, fastmaths::f32, libm symbol, argument range).
        type G1 = fn(f32) -> f32;
        type D1 = unsafe extern "C" fn(f32) -> f32;
        type G2 = fn(f32, f32) -> f32;
        type D2 = unsafe extern "C" fn(f32, f32) -> f32;
        // Not every libm has every f32 function (libSystem lacks j0f): skip those.
        let d1 = |name: &str| -> Option<D1> {
            unsafe { lib.get::<D1>(name.as_bytes()).ok().map(|s| *s) }
        };
        let d2 = |name: &str| -> Option<D2> {
            unsafe { lib.get::<D2>(name.as_bytes()).ok().map(|s| *s) }
        };
        let unary_f32: [(&str, G1, &str, f64, f64); 36] = [
            ("expf", fastmaths::f32::exp, "expf", -20.0, 20.0),
            ("exp2f", fastmaths::f32::exp2, "exp2f", -20.0, 20.0),
            ("expm1f", fastmaths::f32::expm1, "expm1f", -1.0, 1.0),
            ("logf", fastmaths::f32::ln, "logf", 1e-3, 1e3),
            ("log2f", fastmaths::f32::log2, "log2f", 1e-3, 1e3),
            ("log10f", fastmaths::f32::log10, "log10f", 1e-3, 1e3),
            ("log1pf", fastmaths::f32::log1p, "log1pf", -0.5, 1.0),
            ("sinf", fastmaths::f32::sin, "sinf", -10.0, 10.0),
            ("cosf", fastmaths::f32::cos, "cosf", -10.0, 10.0),
            ("tanf", fastmaths::f32::tan, "tanf", -10.0, 10.0),
            ("asinf", fastmaths::f32::asin, "asinf", -1.0, 1.0),
            ("atanf", fastmaths::f32::atan, "atanf", -10.0, 10.0),
            ("sinhf", fastmaths::f32::sinh, "sinhf", -10.0, 10.0),
            ("tanhf", fastmaths::f32::tanh, "tanhf", -5.0, 5.0),
            ("asinhf", fastmaths::f32::asinh, "asinhf", -10.0, 10.0),
            ("erff", fastmaths::f32::erf, "erff", -4.0, 4.0),
            ("erfcf", fastmaths::f32::erfc, "erfcf", -4.0, 10.0),
            ("cbrtf", fastmaths::f32::cbrt, "cbrtf", -1e3, 1e3),
            ("sqrtf", fastmaths::f32::sqrt, "sqrtf", 0.0, 1e3),
            ("lgammaf", fastmaths::f32::lgamma, "lgammaf", 0.1, 30.0),
            ("tgammaf", fastmaths::f32::tgamma, "tgammaf", 0.1, 30.0),
            ("j0f", fastmaths::f32::j0, "j0f", 0.1, 38.0),
            ("j1f", fastmaths::f32::j1, "j1f", 0.1, 38.0),
            ("y0f", fastmaths::f32::y0, "y0f", 0.1, 38.0),
            ("y1f", fastmaths::f32::y1, "y1f", 0.1, 38.0),
            ("exp10f", fastmaths::f32::exp10, common::EXP10F, -10.0, 10.0),
            ("acosf", fastmaths::f32::acos, "acosf", -1.0, 1.0),
            ("coshf", fastmaths::f32::cosh, "coshf", -10.0, 10.0),
            ("acoshf", fastmaths::f32::acosh, "acoshf", 1.0, 100.0),
            ("atanhf", fastmaths::f32::atanh, "atanhf", -0.99, 0.99),
            ("floorf", fastmaths::f32::floor, "floorf", -1e3, 1e3),
            ("ceilf", fastmaths::f32::ceil, "ceilf", -1e3, 1e3),
            ("truncf", fastmaths::f32::trunc, "truncf", -1e3, 1e3),
            ("roundf", fastmaths::f32::round, "roundf", -1e3, 1e3),
            ("rintf", fastmaths::f32::rint, "rintf", -1e3, 1e3),
            ("logbf", fastmaths::f32::logb, "logbf", 1e-3, 1e3),
        ];
        let binary_f32: [(&str, G2, &str, f64, f64, f64, f64); 9] = [
            ("powf", fastmaths::f32::pow, "powf", 0.1, 10.0, -10.0, 10.0),
            (
                "atan2f",
                fastmaths::f32::atan2,
                "atan2f",
                -10.0,
                10.0,
                -10.0,
                10.0,
            ),
            (
                "hypotf",
                fastmaths::f32::hypot,
                "hypotf",
                -1e3,
                1e3,
                -1e3,
                1e3,
            ),
            (
                "fmodf",
                fastmaths::f32::fmod,
                "fmodf",
                -1e6,
                1e6,
                0.5,
                100.0,
            ),
            (
                "remainderf",
                fastmaths::f32::remainder,
                "remainderf",
                -1e6,
                1e6,
                0.5,
                100.0,
            ),
            ("fdimf", fastmaths::f32::fdim, "fdimf", -1e3, 1e3, -1e3, 1e3),
            ("fmaxf", fastmaths::f32::fmax, "fmaxf", -1e3, 1e3, -1e3, 1e3),
            (
                "copysignf",
                fastmaths::f32::copysign,
                "copysignf",
                -1e3,
                1e3,
                -1e3,
                1e3,
            ),
            (
                "nextafterf",
                fastmaths::f32::nextafter,
                "nextafterf",
                -1e3,
                1e3,
                -1e3,
                1e3,
            ),
        ];
        let binary: [(&str, F2, &str, f64, f64, f64, f64); 5] = [
            ("atan2", fastmaths::atan2, "atan2", -10.0, 10.0, -10.0, 10.0),
            ("hypot", fastmaths::hypot, "hypot", -1e3, 1e3, -1e3, 1e3),
            ("pow", fastmaths::pow, "pow", 0.1, 10.0, -10.0, 10.0),
            ("fmod", fastmaths::fmod, "fmod", -1e6, 1e6, 0.5, 100.0),
            (
                "remainder",
                fastmaths::remainder,
                "remainder",
                -1e6,
                1e6,
                0.5,
                100.0,
            ),
        ];
        let binary_ranges: [(&str, F2, &str, f64, f64, f64, f64); 2] = [
            (
                "hypot_large",
                fastmaths::hypot,
                "hypot",
                -1e300,
                1e300,
                -1e300,
                1e300,
            ),
            (
                "hypot_tiny",
                fastmaths::hypot,
                "hypot",
                -1e-310,
                1e-310,
                -1e-310,
                1e-310,
            ),
        ];

        println!(
            "{:10} {:>9} {:>9} {:>7}   {:>9} {:>9} {:>7}   ratio Q1..Q3 (thr, lat)",
            "ns/call", "thr fast", "libm", "ratio", "lat fast", "libm", "ratio"
        );
        let mut over = Vec::new();
        let mut report = |name: &str, (thr, lat): (Samples, Samples)| {
            println!(
                "{name:10} {:9.2} {:9.2} {:7.2}   {:9.2} {:9.2} {:7.2}   {:.2}..{:.2}, {:.2}..{:.2}",
                thr.fast,
                thr.libm,
                thr.ratio,
                lat.fast,
                lat.libm,
                lat.ratio,
                thr.q1,
                thr.q3,
                lat.q1,
                lat.q3
            );
            if max_ratio.is_some_and(|m| thr.ratio > m || lat.ratio > m) {
                over.push(name.to_string());
            }
        };
        let wanted = |name: &str| filter.as_ref().is_none_or(|f| name.contains(f.as_str()));
        let zeros = vec![0.0; N];
        let unary_ranges = extended_ranges
            .then_some(unary_ranges)
            .into_iter()
            .flatten();
        for (i, (name, f, sym, lo, hi)) in unary.into_iter().chain(unary_ranges).enumerate() {
            if !wanted(name) {
                continue;
            }
            let xs = inputs(lo, hi, 1 + i as u64);
            let (f, g) = (black_box(f), black_box(c1(sym)));
            report(
                name,
                measure(&|x, _| f(x), &|x, _| unsafe { g(x) }, &xs, &zeros),
            );
        }
        let binary_ranges = extended_ranges
            .then_some(binary_ranges)
            .into_iter()
            .flatten();
        for (i, (name, f, sym, xlo, xhi, ylo, yhi)) in
            binary.into_iter().chain(binary_ranges).enumerate()
        {
            if !wanted(name) {
                continue;
            }
            let (xs, ys) = (
                inputs(xlo, xhi, 100 + i as u64),
                inputs(ylo, yhi, 200 + i as u64),
            );
            let (f, g) = (black_box(f), black_box(c2(sym)));
            report(name, measure(&f, &|x, y| unsafe { g(x, y) }, &xs, &ys));
        }
        for (i, (name, f, sym, lo, hi)) in unary_f32.into_iter().enumerate() {
            if !wanted(name) {
                continue;
            }
            let Some(g) = d1(sym) else {
                println!("{name:10} (not in this libm)");
                continue;
            };
            let xs = inputs(lo, hi, 300 + i as u64);
            let (f, g) = (black_box(f), black_box(g));
            report(
                name,
                measure(
                    &|x, _| f(x as f32) as f64,
                    &|x, _| unsafe { g(x as f32) as f64 },
                    &xs,
                    &zeros,
                ),
            );
        }
        for (i, (name, f, sym, xlo, xhi, ylo, yhi)) in binary_f32.into_iter().enumerate() {
            if !wanted(name) {
                continue;
            }
            let Some(g) = d2(sym) else {
                println!("{name:10} (not in this libm)");
                continue;
            };
            let (xs, ys) = (
                inputs(xlo, xhi, 400 + i as u64),
                inputs(ylo, yhi, 500 + i as u64),
            );
            let (f, g) = (black_box(f), black_box(g));
            report(
                name,
                measure(
                    &|x, y| f(x as f32, y as f32) as f64,
                    &|x, y| unsafe { g(x as f32, y as f32) as f64 },
                    &xs,
                    &ys,
                ),
            );
        }
        // Integer-order Bessel functions, below and above the turning point.
        type CN = unsafe extern "C" fn(i32, f64) -> f64;
        for (name, f, sym, n, lo, hi) in [
            (
                "jn5_small",
                fastmaths::jn as fn(i32, f64) -> f64,
                "jn",
                5,
                0.1,
                4.5,
            ),
            ("jn5_large", fastmaths::jn, "jn", 5, 5.0, 60.0),
            ("yn5_small", fastmaths::yn, "yn", 5, 0.1, 4.5),
            ("yn5_large", fastmaths::yn, "yn", 5, 5.0, 60.0),
        ] {
            if !wanted(name) {
                continue;
            }
            let xs = inputs(lo, hi, 600);
            let (f, g) = (
                black_box(f),
                black_box(unsafe { *lib.get::<CN>(sym.as_bytes()).expect(sym) }),
            );
            report(
                name,
                measure(&|x, _| f(n, x), &|x, _| unsafe { g(n, x) }, &xs, &zeros),
            );
        }
        // Single-precision Bessel functions of integer order, and fmaf.
        type Cn32 = unsafe extern "C" fn(i32, f32) -> f32;
        for (name, f, sym, n, lo, hi) in [
            (
                "jn5f_small",
                fastmaths::f32::jn as fn(i32, f32) -> f32,
                "jnf",
                5,
                0.1,
                4.5,
            ),
            ("jn5f_large", fastmaths::f32::jn, "jnf", 5, 5.0, 60.0),
            ("yn5f_small", fastmaths::f32::yn, "ynf", 5, 0.1, 4.5),
            ("yn5f_large", fastmaths::f32::yn, "ynf", 5, 5.0, 60.0),
        ] {
            if !wanted(name) {
                continue;
            }
            let Some(g) = (unsafe { lib.get::<Cn32>(sym.as_bytes()).ok().map(|s| *s) }) else {
                println!("{name:10} (not in this libm)");
                continue;
            };
            let xs = inputs(lo, hi, 610);
            let (f, g) = (black_box(f), black_box(g));
            report(
                name,
                measure(
                    &|x, _| f(n, x as f32) as f64,
                    &|x, _| unsafe { g(n, x as f32) as f64 },
                    &xs,
                    &zeros,
                ),
            );
        }
        if wanted("fmaf") {
            type C3F = unsafe extern "C" fn(f32, f32, f32) -> f32;
            let g = black_box(unsafe { *lib.get::<C3F>(b"fmaf").unwrap() });
            let f = black_box(fastmaths::f32::fma as fn(f32, f32, f32) -> f32);
            let (xs, ys) = (inputs(-1e3, 1e3, 620), inputs(-1e3, 1e3, 621));
            report(
                "fmaf",
                measure(
                    &|x, y| f(x as f32, y as f32, 0.5) as f64,
                    &|x, y| unsafe { g(x as f32, y as f32, 0.5) as f64 },
                    &xs,
                    &ys,
                ),
            );
        }
        #[cfg(all(target_os = "linux", target_arch = "aarch64", feature = "f128"))]
        long_double::run(lib, &mut report, &wanted);
        if wanted("lgamma_r") {
            type CL = unsafe extern "C" fn(f64, *mut i32) -> f64;
            let g = black_box(unsafe { *lib.get::<CL>(b"lgamma_r").unwrap() });
            let f = black_box(fastmaths::lgamma_r as fn(f64) -> (f64, i32));
            let xs = inputs(-20.0, 20.0, 700);
            report(
                "lgamma_r",
                measure(
                    &|x, _| {
                        let (v, s) = f(x);
                        v + f64::from(s)
                    },
                    &|x, _| {
                        let mut s = 0;
                        let v = unsafe { g(x, &mut s) };
                        v + f64::from(s)
                    },
                    &xs,
                    &zeros,
                ),
            );
        }
        if wanted("sincos") {
            #[cfg(not(target_os = "macos"))]
            let g = {
                type CSinCos = unsafe extern "C" fn(f64, *mut f64, *mut f64);
                let g = black_box(unsafe { *lib.get::<CSinCos>(b"sincos").unwrap() });
                move |x| {
                    let (mut s, mut c) = (0.0, 0.0);
                    unsafe { g(x, &mut s, &mut c) };
                    (s, c)
                }
            };
            // libSystem has no sincos; this is the entry point clang calls for it.
            #[cfg(target_os = "macos")]
            let g = {
                #[repr(C)]
                struct SinCos {
                    sin: f64,
                    cos: f64,
                }
                type CSinCos = unsafe extern "C" fn(f64) -> SinCos;
                let g = black_box(unsafe { *lib.get::<CSinCos>(b"__sincos_stret").unwrap() });
                move |x| {
                    let r = unsafe { g(x) };
                    (r.sin, r.cos)
                }
            };
            let f = black_box(fastmaths::sincos as fn(f64) -> (f64, f64));
            let xs = inputs(-10.0, 10.0, 9);
            report(
                "sincos",
                measure(
                    &|x, _| {
                        let (s, c) = f(x);
                        s + c
                    },
                    &|x, _| {
                        let (s, c) = g(x);
                        s + c
                    },
                    &xs,
                    &zeros,
                ),
            );
        }
        #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
        if extended_ranges {
            use super::rounding::*;
            let mut ys = inputs(-10.0, 10.0, 100);
            let mut xs = inputs(-10.0, 10.0, 200);
            // One known rounding-boundary input per 64 ordinary pairs.
            for i in (0..N).step_by(64) {
                ys[i] = 253669785601.0;
                xs[i] = 32469071955840.0;
            }
            // sin, cos, tan in the directed modes (correctly rounded there).
            for (name, f, sym) in [
                ("sin_down", fastmaths::sin as F1, "sin"),
                ("cos_down", fastmaths::cos, "cos"),
                ("tan_down", fastmaths::tan, "tan"),
            ] {
                if wanted(name) {
                    let (f, g) = (black_box(f), black_box(c1(sym)));
                    report(
                        name,
                        with_rounding_mode(FE_DOWNWARD, || {
                            measure(&|x, _| f(x), &|x, _| unsafe { g(x) }, &xs, &zeros)
                        }),
                    );
                }
            }
            let f = black_box(fastmaths::atan2 as F2);
            let g = black_box(c2("atan2"));
            for (name, mode) in [
                ("atan2_mix_nearest", FE_TONEAREST),
                ("atan2_mix_down", FE_DOWNWARD),
                ("atan2_mix_up", FE_UPWARD),
                ("atan2_mix_zero", FE_TOWARDZERO),
            ] {
                if wanted(name) {
                    report(
                        name,
                        with_rounding_mode(mode, || {
                            measure(&f, &|y, x| unsafe { g(y, x) }, &ys, &xs)
                        }),
                    );
                }
            }
        }
        if !over.is_empty() {
            eprintln!("ratio above FASTMATHS_MAX_RATIO for: {}", over.join(", "));
            std::process::exit(1);
        }
    }
}

#[cfg(any(target_os = "linux", target_os = "macos"))]
fn main() {
    imp::run();
}

#[cfg(not(any(target_os = "linux", target_os = "macos")))]
fn main() {
    eprintln!("vs_glibc compares with the system libm: Linux and macOS only");
}
