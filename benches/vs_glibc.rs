//! fastmaths against the system glibc libm, per call: throughput (independent
//! calls) and latency (each call's argument depends on the previous result).
//!
//! Both sides are called through function pointers, as a C caller would
//! call them: inlined into a benchmark loop, a function's timing shifts with
//! how the loop happens to be scheduled. glibc is loaded with dlopen, so a
//! libm function the Rust toolchain bundles (cbrt) cannot stand in for it.
//!
//! Run (pinning to one core steadies the numbers):
//!   RUSTFLAGS="-C target-cpu=native" taskset -c 2 cargo bench --bench vs_glibc
//! Optional: a substring filter as the first argument, and
//! FASTMATHS_MAX_RATIO=<r> to exit non-zero when a fastmaths/glibc ratio
//! (throughput or latency) exceeds r.
//! Set FASTMATHS_BENCH_RANGES=1 to include the narrower and wider input ranges
//! discussed in HANDOFF.md.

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

/// Best of REPEATS, in ns per call: (throughput, latency).
fn time(call: &dyn Fn(f64, f64) -> f64, xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let per_call = |t: Instant| t.elapsed().as_nanos() as f64 / (ROUNDS * N) as f64;
    let (mut thr, mut lat) = (f64::INFINITY, f64::INFINITY);
    for _ in 0..REPEATS {
        let t = Instant::now();
        let mut acc = 0.0;
        for _ in 0..ROUNDS {
            for (&x, &y) in xs.iter().zip(ys) {
                acc += call(black_box(x), black_box(y));
            }
        }
        black_box(acc);
        thr = thr.min(per_call(t));

        let t = Instant::now();
        let mut prev = 0.0f64;
        for _ in 0..ROUNDS {
            for (&x, &y) in xs.iter().zip(ys) {
                // prev * 0.0 is 0 but makes each call wait for the last.
                prev = call(x + prev * 0.0, y);
            }
        }
        black_box(prev);
        lat = lat.min(per_call(t));
    }
    (thr, lat)
}

#[cfg(target_os = "linux")]
fn main() {
    let filter = std::env::args().nth(1).filter(|a| !a.starts_with('-'));
    let max_ratio: Option<f64> = std::env::var("FASTMATHS_MAX_RATIO")
        .ok()
        .and_then(|v| v.parse().ok());
    let extended_ranges = std::env::var("FASTMATHS_BENCH_RANGES").as_deref() == Ok("1");
    let libm = std::env::var_os("FASTMATHS_GLIBC_LIBM").unwrap_or_else(|| "libm.so.6".into());
    let lib = unsafe { libloading::Library::new(&libm) }
        .unwrap_or_else(|err| panic!("cannot load glibc libm {libm:?}: {err}"));
    let c1 = |name: &str| -> C1 { unsafe { *lib.get::<C1>(name.as_bytes()).expect(name) } };
    let c2 = |name: &str| -> C2 { unsafe { *lib.get::<C2>(name.as_bytes()).expect(name) } };

    // (name, fastmaths, glibc symbol, argument range)
    let unary: [(&str, F1, &str, f64, f64); 26] = [
        ("exp", fastmaths::exp, "exp", -20.0, 20.0),
        ("exp2", fastmaths::exp2, "exp2", -20.0, 20.0),
        ("exp10", fastmaths::exp10, "exp10", -10.0, 10.0),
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
    let unary_ranges: [(&str, F1, &str, f64, f64); 6] = [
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
        "{:10} {:>9} {:>9} {:>7}   {:>9} {:>9} {:>7}",
        "ns/call", "thr fast", "glibc", "ratio", "lat fast", "glibc", "ratio"
    );
    let mut over = Vec::new();
    let mut report = |name: &str, fast: (f64, f64), glibc: (f64, f64)| {
        let (rt, rl) = (fast.0 / glibc.0, fast.1 / glibc.1);
        println!(
            "{name:10} {:9.2} {:9.2} {rt:7.2}   {:9.2} {:9.2} {rl:7.2}",
            fast.0, glibc.0, fast.1, glibc.1
        );
        if max_ratio.is_some_and(|m| rt > m || rl > m) {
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
        let fast = time(&|x, _| f(x), &xs, &zeros);
        let glibc = time(&|x, _| unsafe { g(x) }, &xs, &zeros);
        report(name, fast, glibc);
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
        let fast = time(&|x, y| f(x, y), &xs, &ys);
        let glibc = time(&|x, y| unsafe { g(x, y) }, &xs, &ys);
        report(name, fast, glibc);
    }
    if !over.is_empty() {
        eprintln!("ratio above FASTMATHS_MAX_RATIO for: {}", over.join(", "));
        std::process::exit(1);
    }
}

#[cfg(not(target_os = "linux"))]
fn main() {
    eprintln!("vs_glibc compares with the system glibc libm: Linux only");
}
