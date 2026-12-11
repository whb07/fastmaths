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
//!   RUSTFLAGS="-C target-cpu=native" taskset -c 2 cargo bench --bench vs_glibc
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
        let unary: [(&str, F1, &str, f64, f64); 26] = [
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
        ];
        let unary_ranges: [(&str, F1, &str, f64, f64); 11] = [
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
