use criterion::Criterion;

mod common;
use common::{
    bench_inputs, bench_inputs_i32_arg, configure_criterion, gen_range, glibc_j0, glibc_j1,
    glibc_jn, glibc_y0, glibc_y1, glibc_yn,
};

type F1 = fn(f64) -> f64;

fn bench_bessel(c: &mut Criterion) {
    // The Taylor-table region, the log region of Y near 0, and the
    // Hankel asymptotic region.
    let ranges = [
        ("small", 0.05, 2.0, 0xb1),
        ("table", 2.0, 38.0, 0xb2),
        ("asymptotic", 38.0, 1e4, 0xb3),
        ("huge", 1e6, 1e300, 0xb4),
    ];
    let funcs: [(&str, F1, F1); 4] = [
        ("j0", fastmaths::j0, glibc_j0),
        ("j1", fastmaths::j1, glibc_j1),
        ("y0", fastmaths::y0, glibc_y0),
        ("y1", fastmaths::y1, glibc_y1),
    ];
    for (fname, f, g) in funcs {
        for (rname, lo, hi, seed) in ranges {
            let xs = gen_range(2048, lo, hi, seed);
            let mut group = c.benchmark_group(format!("{fname}/{rname}"));
            bench_inputs(&mut group, &xs, f, g);
            group.finish();
        }
    }
    let jn_fast: fn(f64, i32) -> f64 = |x, n| fastmaths::jn(n, x);
    let yn_fast: fn(f64, i32) -> f64 = |x, n| fastmaths::yn(n, x);
    for n in [2, 5, 20] {
        let nf = f64::from(n);
        for (rname, lo, hi, seed) in [
            ("below_n", 0.1, 0.9 * nf, 0xc1),
            ("above_n", nf, 60.0, 0xc2),
        ] {
            let xs: Vec<(f64, i32)> = gen_range(2048, lo, hi, seed)
                .into_iter()
                .map(|x| (x, n))
                .collect();
            let mut group = c.benchmark_group(format!("jn{n}/{rname}"));
            bench_inputs_i32_arg(&mut group, &xs, jn_fast, |x, n| glibc_jn(n, x));
            group.finish();
            let mut group = c.benchmark_group(format!("yn{n}/{rname}"));
            bench_inputs_i32_arg(&mut group, &xs, yn_fast, |x, n| glibc_yn(n, x));
            group.finish();
        }
    }
}

fn main() {
    let mut c = configure_criterion();
    bench_bessel(&mut c);
    c.final_summary();
}
