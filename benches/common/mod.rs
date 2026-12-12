//! Shared benchmark helpers (a module, not a bench target): input
//! generators, the system libm loaded with dlopen, and loops that call the
//! function under test through a black-boxed function pointer.

#![allow(dead_code)]

use criterion::{BenchmarkGroup, Criterion, black_box};
use std::sync::OnceLock;
use std::time::Duration;

const RNG_A: u64 = 6364136223846793005;
const RNG_C: u64 = 1442695040888963407;
const RNG_DENOM: f64 = (1u64 << 53) as f64;

fn lcg_next(state: &mut u64) -> u64 {
    *state = state.wrapping_mul(RNG_A).wrapping_add(RNG_C);
    *state
}

fn uniform_f64(state: &mut u64) -> f64 {
    let bits = lcg_next(state) >> 11;
    (bits as f64) / RNG_DENOM
}

pub fn gen_range(count: usize, min: f64, max: f64, seed: u64) -> Vec<f64> {
    let mut state = seed;
    let span = max - min;
    let mut values = Vec::with_capacity(count);
    for _ in 0..count {
        values.push(min + uniform_f64(&mut state) * span);
    }
    values
}

pub fn gen_pairs(count: usize, min: f64, max: f64, seed: u64) -> Vec<(f64, f64)> {
    let mut state = seed;
    let span = max - min;
    let mut values = Vec::with_capacity(count);
    for _ in 0..count {
        let x = min + uniform_f64(&mut state) * span;
        let y = min + uniform_f64(&mut state) * span;
        values.push((x, y));
    }
    values
}

pub fn gen_triples(count: usize, min: f64, max: f64, seed: u64) -> Vec<(f64, f64, f64)> {
    let mut state = seed;
    let span = max - min;
    let mut values = Vec::with_capacity(count);
    for _ in 0..count {
        let x = min + uniform_f64(&mut state) * span;
        let y = min + uniform_f64(&mut state) * span;
        let z = min + uniform_f64(&mut state) * span;
        values.push((x, y, z));
    }
    values
}

/// Shared benchmark driver comparing `fast` (via an opaque function pointer so
/// it cannot be inlined into the loop) against `glibc` over `inputs`.
fn bench_pair<I: Copy, A, F: Copy, G>(
    group: &mut BenchmarkGroup<'_, criterion::measurement::WallTime>,
    inputs: &[I],
    fast: F,
    glibc: G,
    init: impl Fn() -> A,
    step_fast: impl Fn(&mut A, F, I),
    step_glibc: impl Fn(&mut A, &G, I),
) {
    group.bench_function("fastmaths", |b| {
        // Through an opaque function pointer, so the call is not inlined
        // into the loop (as glibc's cannot be).
        let fast = black_box(fast);
        b.iter(|| {
            let mut acc = init();
            for &input in inputs {
                step_fast(&mut acc, fast, input);
            }
            black_box(acc)
        })
    });
    group.bench_function("glibc", |b| {
        let _ = libm_library();
        b.iter(|| {
            let mut acc = init();
            for &input in inputs {
                step_glibc(&mut acc, &glibc, input);
            }
            black_box(acc)
        })
    });
}

pub fn bench_inputs<G: Fn(f64) -> f64>(
    group: &mut BenchmarkGroup<'_, criterion::measurement::WallTime>,
    inputs: &[f64],
    fast: fn(f64) -> f64,
    glibc: G,
) {
    bench_pair(
        group,
        inputs,
        fast,
        glibc,
        || 0.0f64,
        |acc, f, x| *acc += f(black_box(x)),
        |acc, g, x| *acc += g(black_box(x)),
    );
}

pub fn bench_inputs_i64<G: Fn(f64) -> i64>(
    group: &mut BenchmarkGroup<'_, criterion::measurement::WallTime>,
    inputs: &[f64],
    fast: fn(f64) -> i64,
    glibc: G,
) {
    bench_pair(
        group,
        inputs,
        fast,
        glibc,
        || 0i64,
        |acc, f, x| *acc = acc.wrapping_add(f(black_box(x))),
        |acc, g, x| *acc = acc.wrapping_add(g(black_box(x))),
    );
}

pub fn bench_inputs2<G: Fn(f64, f64) -> f64>(
    group: &mut BenchmarkGroup<'_, criterion::measurement::WallTime>,
    inputs: &[(f64, f64)],
    fast: fn(f64, f64) -> f64,
    glibc: G,
) {
    bench_pair(
        group,
        inputs,
        fast,
        glibc,
        || 0.0f64,
        |acc, f, (x, y)| *acc += f(black_box(x), black_box(y)),
        |acc, g, (x, y)| *acc += g(black_box(x), black_box(y)),
    );
}

pub fn bench_inputs3<G: Fn(f64, f64, f64) -> f64>(
    group: &mut BenchmarkGroup<'_, criterion::measurement::WallTime>,
    inputs: &[(f64, f64, f64)],
    fast: fn(f64, f64, f64) -> f64,
    glibc: G,
) {
    bench_pair(
        group,
        inputs,
        fast,
        glibc,
        || 0.0f64,
        |acc, f, (x, y, z)| *acc += f(black_box(x), black_box(y), black_box(z)),
        |acc, g, (x, y, z)| *acc += g(black_box(x), black_box(y), black_box(z)),
    );
}

pub fn bench_inputs_i32_arg<G: Fn(f64, i32) -> f64>(
    group: &mut BenchmarkGroup<'_, criterion::measurement::WallTime>,
    inputs: &[(f64, i32)],
    fast: fn(f64, i32) -> f64,
    glibc: G,
) {
    bench_pair(
        group,
        inputs,
        fast,
        glibc,
        || 0.0f64,
        |acc, f, (x, n)| *acc += f(black_box(x), black_box(n)),
        |acc, g, (x, n)| *acc += g(black_box(x), black_box(n)),
    );
}

pub fn bench_inputs_i64_arg<G: Fn(f64, i64) -> f64>(
    group: &mut BenchmarkGroup<'_, criterion::measurement::WallTime>,
    inputs: &[(f64, i64)],
    fast: fn(f64, i64) -> f64,
    glibc: G,
) {
    bench_pair(
        group,
        inputs,
        fast,
        glibc,
        || 0.0f64,
        |acc, f, (x, n)| *acc += f(black_box(x), black_box(n)),
        |acc, g, (x, n)| *acc += g(black_box(x), black_box(n)),
    );
}

pub fn bench_inputs_f64_pair<G: Fn(f64) -> (f64, f64)>(
    group: &mut BenchmarkGroup<'_, criterion::measurement::WallTime>,
    inputs: &[f64],
    fast: fn(f64) -> (f64, f64),
    glibc: G,
) {
    bench_pair(
        group,
        inputs,
        fast,
        glibc,
        || 0.0f64,
        |acc, f, x| {
            let (a, b) = f(black_box(x));
            *acc += a + b;
        },
        |acc, g, x| {
            let (a, b) = g(black_box(x));
            *acc += a + b;
        },
    );
}

pub fn bench_inputs_f64_i32<G: Fn(f64) -> (f64, i32)>(
    group: &mut BenchmarkGroup<'_, criterion::measurement::WallTime>,
    inputs: &[f64],
    fast: fn(f64) -> (f64, i32),
    glibc: G,
) {
    bench_pair(
        group,
        inputs,
        fast,
        glibc,
        || (0.0f64, 0i32),
        |(acc, acc_i), f, x| {
            let (v, i) = f(black_box(x));
            *acc += v;
            *acc_i ^= i;
        },
        |(acc, acc_i), g, x| {
            let (v, i) = g(black_box(x));
            *acc += v;
            *acc_i ^= i;
        },
    );
}

pub fn bench_inputs2_f64_i32<G: Fn(f64, f64) -> (f64, i32)>(
    group: &mut BenchmarkGroup<'_, criterion::measurement::WallTime>,
    inputs: &[(f64, f64)],
    fast: fn(f64, f64) -> (f64, i32),
    glibc: G,
) {
    bench_pair(
        group,
        inputs,
        fast,
        glibc,
        || (0.0f64, 0i32),
        |(acc, acc_i), f, (x, y)| {
            let (v, i) = f(black_box(x), black_box(y));
            *acc += v;
            *acc_i ^= i;
        },
        |(acc, acc_i), g, (x, y)| {
            let (v, i) = g(black_box(x), black_box(y));
            *acc += v;
            *acc_i ^= i;
        },
    );
}

pub fn configure_criterion() -> Criterion {
    Criterion::default()
        .sample_size(200)
        .measurement_time(Duration::from_secs(10))
        .warm_up_time(Duration::from_secs(5))
}

static LIBM_LIB: OnceLock<libloading::Library> = OnceLock::new();

#[cfg(target_os = "macos")]
const DEFAULT_LIBM: &str = "/usr/lib/libSystem.B.dylib";
#[cfg(not(target_os = "macos"))]
const DEFAULT_LIBM: &str = "libm.so.6";

/// The libm's exp10 symbol: libSystem exports it only as `__exp10`.
#[cfg(target_os = "macos")]
pub const EXP10: &str = "__exp10";
#[cfg(not(target_os = "macos"))]
pub const EXP10: &str = "exp10";
/// The single-precision `exp10` likewise.
#[cfg(target_os = "macos")]
pub const EXP10F: &str = "__exp10f";
#[cfg(not(target_os = "macos"))]
pub const EXP10F: &str = "exp10f";

/// The system libm (FASTMATHS_GLIBC_LIBM overrides the path), loaded once.
pub fn libm_library() -> &'static libloading::Library {
    LIBM_LIB.get_or_init(|| {
        let path = std::env::var("FASTMATHS_GLIBC_LIBM")
            .ok()
            .map(|v| v.trim().to_string())
            .filter(|v| !v.is_empty())
            .unwrap_or_else(|| DEFAULT_LIBM.to_string());
        eprintln!("Using libm from {path} (set FASTMATHS_GLIBC_LIBM to override)");
        unsafe { libloading::Library::new(&path) }
            .unwrap_or_else(|err| panic!("load libm ({path}): {err}"))
    })
}

pub fn load_libm_sym<T: Copy>(name: impl AsRef<[u8]>) -> T {
    let name = name.as_ref();
    let lib = libm_library();
    unsafe {
        *lib.get::<T>(name)
            .unwrap_or_else(|err| panic!("load symbol {:?}: {err}", String::from_utf8_lossy(name)))
    }
}

pub fn try_libm_sym<T: Copy>(name: impl AsRef<[u8]>) -> Option<T> {
    let lib = libm_library();
    unsafe { lib.get::<T>(name.as_ref()).ok().map(|s| *s) }
}

macro_rules! define_glibc_fns {
    ($( $fn_name:ident => $sym:literal ( $($arg:ident : $ty:ty),* ) -> $ret:ty );* $(;)?) => {
        $(
            #[inline(always)]
            pub fn $fn_name($($arg: $ty),*) -> $ret {
                static SYM: OnceLock<unsafe extern "C" fn($($ty),*) -> $ret> = OnceLock::new();
                let f = *SYM.get_or_init(|| load_libm_sym($sym));
                unsafe { f($($arg),*) }
            }
        )*
    };
}

define_glibc_fns! {
    glibc_j0 => b"j0\0"(x: f64) -> f64;
    glibc_j1 => b"j1\0"(x: f64) -> f64;
    glibc_y0 => b"y0\0"(x: f64) -> f64;
    glibc_y1 => b"y1\0"(x: f64) -> f64;
    glibc_jn => b"jn\0"(n: i32, x: f64) -> f64;
    glibc_yn => b"yn\0"(n: i32, x: f64) -> f64;
    glibc_exp => b"exp\0"(x: f64) -> f64;
    glibc_exp2 => b"exp2\0"(x: f64) -> f64;
    glibc_expm1 => b"expm1\0"(x: f64) -> f64;
    glibc_log => b"log\0"(x: f64) -> f64;
    glibc_log2 => b"log2\0"(x: f64) -> f64;
    glibc_log10 => b"log10\0"(x: f64) -> f64;
    glibc_log1p => b"log1p\0"(x: f64) -> f64;
    glibc_sin => b"sin\0"(x: f64) -> f64;
    glibc_cos => b"cos\0"(x: f64) -> f64;
    glibc_tan => b"tan\0"(x: f64) -> f64;
    glibc_asin => b"asin\0"(x: f64) -> f64;
    glibc_acos => b"acos\0"(x: f64) -> f64;
    glibc_atan => b"atan\0"(x: f64) -> f64;
    glibc_atan2 => b"atan2\0"(y: f64, x: f64) -> f64;
    glibc_asinh => b"asinh\0"(x: f64) -> f64;
    glibc_acosh => b"acosh\0"(x: f64) -> f64;
    glibc_atanh => b"atanh\0"(x: f64) -> f64;
    glibc_erf => b"erf\0"(x: f64) -> f64;
    glibc_erfc => b"erfc\0"(x: f64) -> f64;
    glibc_sinh => b"sinh\0"(x: f64) -> f64;
    glibc_cosh => b"cosh\0"(x: f64) -> f64;
    glibc_tanh => b"tanh\0"(x: f64) -> f64;
    glibc_hypot => b"hypot\0"(x: f64, y: f64) -> f64;
    glibc_fmod => b"fmod\0"(x: f64, y: f64) -> f64;
    glibc_fdim => b"fdim\0"(x: f64, y: f64) -> f64;
    glibc_fmax => b"fmax\0"(x: f64, y: f64) -> f64;
    glibc_fmin => b"fmin\0"(x: f64, y: f64) -> f64;
    glibc_logb => b"logb\0"(x: f64) -> f64;
    glibc_ilogb => b"ilogb\0"(x: f64) -> i32;
    glibc_nextafter => b"nextafter\0"(x: f64, y: f64) -> f64;
    glibc_remainder => b"remainder\0"(x: f64, y: f64) -> f64;
    glibc_pow => b"pow\0"(x: f64, y: f64) -> f64;
    glibc_sqrt => b"sqrt\0"(x: f64) -> f64;
    glibc_cbrt => b"cbrt\0"(x: f64) -> f64;
    glibc_floor => b"floor\0"(x: f64) -> f64;
    glibc_ceil => b"ceil\0"(x: f64) -> f64;
    glibc_trunc => b"trunc\0"(x: f64) -> f64;
    glibc_round => b"round\0"(x: f64) -> f64;
    glibc_rint => b"rint\0"(x: f64) -> f64;
    glibc_nearbyint => b"nearbyint\0"(x: f64) -> f64;
    glibc_lrint => b"lrint\0"(x: f64) -> i64;
    glibc_llrint => b"llrint\0"(x: f64) -> i64;
    glibc_lround => b"lround\0"(x: f64) -> i64;
    glibc_llround => b"llround\0"(x: f64) -> i64;
    glibc_copysign => b"copysign\0"(x: f64, y: f64) -> f64;
    glibc_fabs => b"fabs\0"(x: f64) -> f64;
    glibc_ldexp => b"ldexp\0"(x: f64, n: i32) -> f64;
    glibc_scalbn => b"scalbn\0"(x: f64, n: i32) -> f64;
    glibc_scalbln => b"scalbln\0"(x: f64, n: i64) -> f64;
    glibc_fma => b"fma\0"(x: f64, y: f64, z: f64) -> f64;
    glibc_lgamma => b"lgamma\0"(x: f64) -> f64;
    glibc_tgamma => b"tgamma\0"(x: f64) -> f64;
}

#[inline(always)]
pub fn glibc_exp10(x: f64) -> f64 {
    static SYM: OnceLock<unsafe extern "C" fn(f64) -> f64> = OnceLock::new();
    let f = *SYM.get_or_init(|| load_libm_sym(EXP10.as_bytes()));
    unsafe { f(x) }
}

#[inline(always)]
pub fn glibc_modf(x: f64) -> (f64, f64) {
    static SYM: OnceLock<unsafe extern "C" fn(f64, *mut f64) -> f64> = OnceLock::new();
    let f = *SYM.get_or_init(|| load_libm_sym(b"modf\0"));
    let mut ip = 0.0;
    let frac = unsafe { f(x, &mut ip as *mut f64) };
    (frac, ip)
}

#[inline(always)]
pub fn glibc_frexp(x: f64) -> (f64, i32) {
    static SYM: OnceLock<unsafe extern "C" fn(f64, *mut i32) -> f64> = OnceLock::new();
    let f = *SYM.get_or_init(|| load_libm_sym(b"frexp\0"));
    let mut exp = 0;
    let mant = unsafe { f(x, &mut exp as *mut i32) };
    (mant, exp)
}

#[inline(always)]
pub fn glibc_remquo(x: f64, y: f64) -> (f64, i32) {
    static SYM: OnceLock<unsafe extern "C" fn(f64, f64, *mut i32) -> f64> = OnceLock::new();
    let f = *SYM.get_or_init(|| load_libm_sym(b"remquo\0"));
    let mut q = 0;
    let r = unsafe { f(x, y, &mut q as *mut i32) };
    (r, q)
}
