use criterion::Criterion;

mod common;
use common::{bench_inputs_f64_pair, configure_criterion, gen_range, glibc_modf};

fn bench_modf(c: &mut Criterion) {
    let inputs = [-10.5, -1.5, -0.0, 0.0, 0.5, 1.5, 10.25, 100.75];
    let common = gen_range(1024, -100.0, 100.0, 0x1b01);

    let mut group = c.benchmark_group("modf/smoke");
    bench_inputs_f64_pair(&mut group, &inputs, fastmaths::modf, glibc_modf);
    group.finish();

    let mut group = c.benchmark_group("modf/common");
    bench_inputs_f64_pair(&mut group, &common, fastmaths::modf, glibc_modf);
    group.finish();
}

fn main() {
    let mut c = configure_criterion();
    bench_modf(&mut c);
    c.final_summary();
}
