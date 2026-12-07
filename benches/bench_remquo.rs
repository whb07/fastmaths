use criterion::Criterion;

mod common;
use common::{bench_inputs2_f64_i32, configure_criterion, gen_pairs, glibc_remquo};

fn bench_remquo(c: &mut Criterion) {
    let inputs = vec![
        (5.3, 2.1),
        (-5.3, 2.1),
        (1.0, 0.5),
        (1.0, -0.5),
        (1e6, 3.0),
        (-1e6, 3.0),
    ];
    let mut common = gen_pairs(2048, -1e6, 1e6, 0x3233);
    for (_x, y) in &mut common {
        if *y == 0.0 {
            *y = 1.0;
        }
    }

    let mut group = c.benchmark_group("remquo/smoke");
    bench_inputs2_f64_i32(&mut group, &inputs, fastmaths::remquo, glibc_remquo);
    group.finish();

    let mut group = c.benchmark_group("remquo/common");
    bench_inputs2_f64_i32(&mut group, &common, fastmaths::remquo, glibc_remquo);
    group.finish();
}

fn main() {
    let mut c = configure_criterion();
    bench_remquo(&mut c);
    c.final_summary();
}
