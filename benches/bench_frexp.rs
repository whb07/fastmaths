use criterion::Criterion;

mod common;
use common::{bench_inputs_f64_i32, configure_criterion, gen_range, glibc_frexp};

fn bench_frexp(c: &mut Criterion) {
    let inputs = [
        0.0, -0.0, 1.0, -1.0, 0.5, 2.0, 1e-300, -1e-300, 1e300, -1e300,
    ];
    let common = gen_range(2048, -1e300, 1e300, 0x2a2b);

    let mut group = c.benchmark_group("frexp/smoke");
    bench_inputs_f64_i32(&mut group, &inputs, fastmaths::frexp, glibc_frexp);
    group.finish();

    let mut group = c.benchmark_group("frexp/common");
    bench_inputs_f64_i32(&mut group, &common, fastmaths::frexp, glibc_frexp);
    group.finish();
}

fn main() {
    let mut c = configure_criterion();
    bench_frexp(&mut c);
    c.final_summary();
}
