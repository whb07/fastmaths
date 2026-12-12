//! Parity, distribution, and exception-flag comparisons against system glibc.
use super::*;
use libloading::Library;

fn rand_f64_pos(state: &mut u64) -> f64 {
    let exp = (rand_u64(state) % 0x7fe) + 1;
    let mant = rand_u64(state) & 0x000f_ffff_ffff_ffff;
    f64::from_bits((exp << 52) | mant)
}
fn glibc_for_test(enable_var: &str) -> Option<Library> {
    std::env::var_os(enable_var)?;
    let path = std::env::var_os("FASTMATHS_GLIBC_LIBM").unwrap_or_else(|| "libm.so.6".into());
    Some(unsafe { Library::new(&path) }.unwrap_or_else(|err| panic!("load glibc {path:?}: {err}")))
}

fn assert_ulp_eq_glibc(actual: f64, expected: f64, max_ulps: f64, context: &str) {
    // (assert_ulp_eq compares the signs of zeros.)
    assert_ulp_eq(actual, expected, max_ulps, context);
}

/// The exception flags fastmaths raises never go beyond glibc's: no
/// INVALID, DIVBYZERO, OVERFLOW or UNDERFLOW glibc does not raise, and no
/// INEXACT from the exact functions (rounding, scaling, remainders, ...)
/// where glibc raises none. FMA, nextafter and the scaling routines
/// must match all five flags. Opt-in: needs the glibc libm (FASTMATHS_GLIBC_DIST).
#[cfg(all(target_arch = "x86_64", target_os = "linux"))]
#[test]
fn fp_flags_within_glibc() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;
    let Some(lib) = glibc_for_test("FASTMATHS_GLIBC_DIST") else {
        return;
    };
    type CFn = unsafe extern "C" fn(f64) -> f64;
    type CFn2 = unsafe extern "C" fn(f64, f64) -> f64;
    let get1 = |n: &[u8]| -> CFn { unsafe { *lib.get::<CFn>(n).unwrap() } };
    let get2 = |n: &[u8]| -> CFn2 { unsafe { *lib.get::<CFn2>(n).unwrap() } };

    let sub = f64::from_bits(1);
    let mut vals = vec![
        0.0,
        -0.0,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NAN,
        1.0,
        -1.0,
        0.5,
        -0.5,
        1.5,
        2.5,
        -2.5,
        2.0,
        -2.0,
        3.0,
        0.1,
        -0.1,
        sub,
        -sub,
        f64::MIN_POSITIVE,
        -f64::MIN_POSITIVE,
        f64::MAX,
        -f64::MAX,
        1e300,
        -1e300,
        1e-300,
        710.0,
        -745.0,
        800.0,
        -800.0,
        -310.0,
        -323.5,
        -330.0,
        -349.0,
        -1023.5,
        -1074.5,
        1e22,
        4_503_599_627_370_495.5,
        9.2e18,
        -9.3e18,
        1e-310,
        0.75,
        1.0 + f64::EPSILON,
        1.0 - f64::EPSILON / 2.0,
        -170.5,
        171.7,
        1e-20,
        0.99999999,
        1.00000001,
        -1e-20,
        PI,
        f64::from_bits(0x7ff0_0000_0000_0001), // signaling NaNs
        f64::from_bits(0xfff4_0000_0000_0000),
    ];
    let specials = vals.len();
    let mut state = 0xdead_beef_cafe_f00du64;
    for _ in 0..3000 {
        // Any exponent, any mantissa, either sign.
        let r = rand_u64(&mut state);
        vals.push(f64::from_bits(
            r & !(0x7ffu64 << 52) | ((r >> 7) % 0x7ff) << 52,
        ));
    }
    for _ in 0..2000 {
        vals.push(
            rand_range(&mut state, -0.5, 0.5) * 2f64.powi((rand_u64(&mut state) % 24) as i32 - 4),
        );
    }
    let mut pairs = Vec::new();
    for &a in &vals[..specials] {
        for &b in &vals[..specials] {
            pairs.push((a, b));
        }
    }
    for _ in 0..4000 {
        let i = (rand_u64(&mut state) % vals.len() as u64) as usize;
        let j = (rand_u64(&mut state) % vals.len() as u64) as usize;
        pairs.push((vals[i], vals[j]));
    }

    const HARD: u32 = 0b1_1101; // INVALID, DIVBYZERO, OVERFLOW, UNDERFLOW
    const UNDERFLOW: u32 = 0b1_0000;
    const INEXACT: u32 = 0b10_0000;
    let mut bad = Vec::new();
    let mut cmp = |name: &str, exact: bool, args: String, ours: u32, theirs: u32| {
        let extra_hard = ours & HARD & !theirs;
        // Also catch missing hard flags (INVALID, DIVBYZERO, OVERFLOW,
        // UNDERFLOW), allowing only functions where fastmaths produced an
        // exact subnormal (no INEXACT) on inputs where glibc raises a
        // spurious UNDERFLOW (exact subnormal powers in exp2/pow, or exact
        // cubes in cbrt).
        let exact_subnormal = matches!(name, "exp2" | "pow" | "cbrt") && (ours & INEXACT == 0);
        let missing_hard = (theirs & HARD & !ours)
            & if exact_subnormal {
                !UNDERFLOW
            } else {
                u32::MAX
            };
        let extra_inexact = exact && ours & INEXACT != 0 && theirs & INEXACT == 0;
        let require_all = matches!(name, "fma" | "nextafter" | "ldexp" | "scalbn" | "scalbln");
        if (extra_hard != 0
            || missing_hard != 0
            || extra_inexact
            || (require_all && ours != theirs))
            && bad.len() < 40
        {
            bad.push(format!("{name}({args}): ours {ours:#x}, glibc {theirs:#x}"));
        }
    };
    type Unary = (&'static str, &'static [u8], fn(f64) -> f64, bool);
    let unary: [Unary; 38] = [
        ("exp", b"exp", fastmaths::exp, false),
        ("exp2", b"exp2", fastmaths::exp2, false),
        ("exp10", b"exp10", fastmaths::exp10, false),
        ("expm1", b"expm1", fastmaths::expm1, false),
        ("ln", b"log", fastmaths::ln, false),
        ("log2", b"log2", fastmaths::log2, false),
        ("log10", b"log10", fastmaths::log10, false),
        ("log1p", b"log1p", fastmaths::log1p, false),
        ("sin", b"sin", fastmaths::sin, false),
        ("cos", b"cos", fastmaths::cos, false),
        ("tan", b"tan", fastmaths::tan, false),
        ("asin", b"asin", fastmaths::asin, false),
        ("acos", b"acos", fastmaths::acos, false),
        ("atan", b"atan", fastmaths::atan, false),
        ("sinh", b"sinh", fastmaths::sinh, false),
        ("cosh", b"cosh", fastmaths::cosh, false),
        ("tanh", b"tanh", fastmaths::tanh, false),
        ("asinh", b"asinh", fastmaths::asinh, false),
        ("acosh", b"acosh", fastmaths::acosh, false),
        ("atanh", b"atanh", fastmaths::atanh, false),
        ("cbrt", b"cbrt", fastmaths::cbrt, false),
        ("sqrt", b"sqrt", fastmaths::sqrt, false),
        ("erf", b"erf", fastmaths::erf, false),
        ("erfc", b"erfc", fastmaths::erfc, false),
        ("tgamma", b"tgamma", fastmaths::tgamma, false),
        ("lgamma", b"lgamma", fastmaths::lgamma, false),
        ("j0", b"j0", fastmaths::j0, false),
        ("j1", b"j1", fastmaths::j1, false),
        ("y0", b"y0", fastmaths::y0, false),
        ("y1", b"y1", fastmaths::y1, false),
        ("logb", b"logb", fastmaths::logb, true),
        ("floor", b"floor", fastmaths::floor, true),
        ("ceil", b"ceil", fastmaths::ceil, true),
        ("trunc", b"trunc", fastmaths::trunc, true),
        ("round", b"round", fastmaths::round, true),
        ("rint", b"rint", fastmaths::rint, true),
        ("nearbyint", b"nearbyint", fastmaths::nearbyint, true),
        ("sincos.sin", b"sin", |x| fastmaths::sincos(x).0, false),
    ];
    for (name, sym, f, exact) in unary {
        let g = get1(sym);
        for &x in &vals {
            let (_, ours) = with_ieee_flags(|| f(black_box(x)));
            let (_, theirs) = with_ieee_flags(|| unsafe { g(black_box(x)) });
            cmp(name, exact, format!("{x:e}"), ours, theirs);
        }
    }
    type Binary = (&'static str, &'static [u8], fn(f64, f64) -> f64, bool);
    let binary: [Binary; 9] = [
        ("pow", b"pow", fastmaths::pow, false),
        ("atan2", b"atan2", fastmaths::atan2, false),
        ("hypot", b"hypot", fastmaths::hypot, false),
        ("fmod", b"fmod", fastmaths::fmod, true),
        ("remainder", b"remainder", fastmaths::remainder, true),
        ("fdim", b"fdim", fastmaths::fdim, false),
        ("fmax", b"fmax", fastmaths::fmax, true),
        ("fmin", b"fmin", fastmaths::fmin, true),
        ("nextafter", b"nextafter", fastmaths::nextafter, true),
    ];
    for (name, sym, f, exact) in binary {
        let g = get2(sym);
        for &(x, y) in &pairs {
            let (_, ours) = with_ieee_flags(|| f(black_box(x), black_box(y)));
            let (_, theirs) = with_ieee_flags(|| unsafe { g(black_box(x), black_box(y)) });
            cmp(name, exact, format!("{x:e}, {y:e}"), ours, theirs);
        }
    }
    // The functions with other signatures: fma, the scaling and
    // decomposition functions, remquo, ilogb, the lrint family (with
    // in-range and out-of-range arguments), copysign, fabs and sincos.
    let flags = |f: &dyn Fn()| with_ieee_flags(f).1;
    unsafe {
        let fma: unsafe extern "C" fn(f64, f64, f64) -> f64 = *lib.get(b"fma").unwrap();
        for (i, &(x, y)) in pairs.iter().enumerate() {
            let z = vals[i % specials];
            let ours = flags(&|| {
                black_box(fastmaths::fma(black_box(x), black_box(y), black_box(z)));
            });
            let theirs = flags(&|| {
                black_box(fma(black_box(x), black_box(y), black_box(z)));
            });
            cmp("fma", false, format!("{x:e}, {y:e}, {z:e}"), ours, theirs);
        }
        let frexp: unsafe extern "C" fn(f64, *mut i32) -> f64 = *lib.get(b"frexp").unwrap();
        let modf: unsafe extern "C" fn(f64, *mut f64) -> f64 = *lib.get(b"modf").unwrap();
        let ilogb: unsafe extern "C" fn(f64) -> i32 = *lib.get(b"ilogb").unwrap();
        let fabs: unsafe extern "C" fn(f64) -> f64 = *lib.get(b"fabs").unwrap();
        let sincos: unsafe extern "C" fn(f64, *mut f64, *mut f64) = *lib.get(b"sincos").unwrap();
        type ToInt = (
            &'static str,
            fn(f64) -> i64,
            unsafe extern "C" fn(f64) -> i64,
        );
        let to_int: [ToInt; 4] = [
            ("lrint", fastmaths::lrint, *lib.get(b"lrint").unwrap()),
            ("llrint", fastmaths::llrint, *lib.get(b"llrint").unwrap()),
            ("lround", fastmaths::lround, *lib.get(b"lround").unwrap()),
            ("llround", fastmaths::llround, *lib.get(b"llround").unwrap()),
        ];
        for &x in &vals {
            let args = format!("{x:e}");
            let (mut e, mut ip, mut s, mut c) = (0i32, 0f64, 0f64, 0f64);
            let (e, ip, s, c): (*mut i32, *mut f64, *mut f64, *mut f64) =
                (&mut e, &mut ip, &mut s, &mut c);
            let ours = flags(&|| {
                black_box(fastmaths::frexp(black_box(x)));
            });
            let theirs = flags(&|| {
                black_box(frexp(black_box(x), e));
            });
            cmp("frexp", true, args.clone(), ours, theirs);
            let ours = flags(&|| {
                black_box(fastmaths::modf(black_box(x)));
            });
            let theirs = flags(&|| {
                black_box(modf(black_box(x), ip));
            });
            cmp("modf", true, args.clone(), ours, theirs);
            let ours = flags(&|| {
                black_box(fastmaths::ilogb(black_box(x)));
            });
            let theirs = flags(&|| {
                black_box(ilogb(black_box(x)));
            });
            cmp("ilogb", true, args.clone(), ours, theirs);
            let ours = flags(&|| {
                black_box(fastmaths::fabs(black_box(x)));
            });
            let theirs = flags(&|| {
                black_box(fabs(black_box(x)));
            });
            cmp("fabs", true, args.clone(), ours, theirs);
            let ours = flags(&|| {
                black_box(fastmaths::sincos(black_box(x)));
            });
            let theirs = flags(&|| {
                sincos(black_box(x), s, c);
                black_box((*s, *c));
            });
            cmp("sincos", false, args.clone(), ours, theirs);
            for (name, f, g) in to_int {
                let ours = flags(&|| {
                    black_box(f(black_box(x)));
                });
                let theirs = flags(&|| {
                    black_box(g(black_box(x)));
                });
                cmp(name, false, args.clone(), ours, theirs);
            }
        }
        let ldexp: unsafe extern "C" fn(f64, i32) -> f64 = *lib.get(b"ldexp").unwrap();
        let scalbn: unsafe extern "C" fn(f64, i32) -> f64 = *lib.get(b"scalbn").unwrap();
        let scalbln: unsafe extern "C" fn(f64, i64) -> f64 = *lib.get(b"scalbln").unwrap();
        for &x in &vals[..specials] {
            for n in [-3000i64, -1100, -1075, -1074, -60, -1, 0, 1, 60, 1024, 3000] {
                let args = format!("{x:e}, {n}");
                let m = n as i32;
                let ours = flags(&|| {
                    black_box(fastmaths::ldexp(black_box(x), black_box(m)));
                });
                let theirs = flags(&|| {
                    black_box(ldexp(black_box(x), black_box(m)));
                });
                cmp("ldexp", true, args.clone(), ours, theirs);
                let ours = flags(&|| {
                    black_box(fastmaths::scalbn(black_box(x), black_box(m)));
                });
                let theirs = flags(&|| {
                    black_box(scalbn(black_box(x), black_box(m)));
                });
                cmp("scalbn", true, args.clone(), ours, theirs);
                let ours = flags(&|| {
                    black_box(fastmaths::scalbln(black_box(x), black_box(n)));
                });
                let theirs = flags(&|| {
                    black_box(scalbln(black_box(x), black_box(n)));
                });
                cmp("scalbln", true, args, ours, theirs);
            }
        }
        let remquo: unsafe extern "C" fn(f64, f64, *mut i32) -> f64 = *lib.get(b"remquo").unwrap();
        let copysign: unsafe extern "C" fn(f64, f64) -> f64 = *lib.get(b"copysign").unwrap();
        for &(x, y) in &pairs {
            let args = format!("{x:e}, {y:e}");
            let mut q = 0i32;
            let q: *mut i32 = &mut q;
            let ours = flags(&|| {
                black_box(fastmaths::remquo(black_box(x), black_box(y)));
            });
            let theirs = flags(&|| {
                black_box(remquo(black_box(x), black_box(y), q));
            });
            cmp("remquo", true, args.clone(), ours, theirs);
            let ours = flags(&|| {
                black_box(fastmaths::copysign(black_box(x), black_box(y)));
            });
            let theirs = flags(&|| {
                black_box(copysign(black_box(x), black_box(y)));
            });
            cmp("copysign", true, args, ours, theirs);
        }
    }
    assert!(bad.is_empty(), "flags beyond glibc's:\n{}", bad.join("\n"));
}

#[test]
fn exp_matches_glibc_ulps() {
    let Some(lib) = glibc_for_test("FASTMATHS_GLIBC_TEST") else {
        return;
    };
    let exp: libloading::Symbol<unsafe extern "C" fn(f64) -> f64> =
        unsafe { lib.get(b"exp").expect("load exp") };

    for &x in &exp_inputs() {
        let expected = unsafe { exp(x) };
        let actual = fastmaths::exp(x);
        let context = format!("glibc exp({x})");
        assert_ulp_eq_glibc(actual, expected, MAX_ULP_TOL, &context);
    }
}

#[test]
fn ln_matches_glibc_ulps() {
    let Some(lib) = glibc_for_test("FASTMATHS_GLIBC_TEST") else {
        return;
    };
    let log: libloading::Symbol<unsafe extern "C" fn(f64) -> f64> =
        unsafe { lib.get(b"log").expect("load log") };

    for &x in &ln_inputs() {
        let expected = unsafe { log(x) };
        let actual = fastmaths::ln(x);
        let context = format!("glibc log({x})");
        assert_ulp_eq_glibc(actual, expected, MAX_ULP_TOL, &context);
    }
}

#[test]
fn sin_cos_match_glibc_ulps() {
    let Some(lib) = glibc_for_test("FASTMATHS_GLIBC_TEST") else {
        return;
    };
    let sin: libloading::Symbol<unsafe extern "C" fn(f64) -> f64> =
        unsafe { lib.get(b"sin").expect("load sin") };
    let cos: libloading::Symbol<unsafe extern "C" fn(f64) -> f64> =
        unsafe { lib.get(b"cos").expect("load cos") };

    for &x in &trig_inputs() {
        let sin_expected = unsafe { sin(x) };
        let cos_expected = unsafe { cos(x) };
        let sin_actual = fastmaths::sin(x);
        let cos_actual = fastmaths::cos(x);
        assert_ulp_eq_glibc(
            sin_actual,
            sin_expected,
            MAX_ULP_TOL,
            &format!("glibc sin({x})"),
        );
        assert_ulp_eq_glibc(
            cos_actual,
            cos_expected,
            MAX_ULP_TOL,
            &format!("glibc cos({x})"),
        );
    }
}

/// Prints a table of glibc's and fastmaths' bits at a few inputs (asserts
/// nothing): `FASTMATHS_GLIBC_TEST=1 cargo test compare_glibc_fastmaths
/// -- --ignored --nocapture`.
#[test]
#[ignore = "report only, asserts nothing"]
fn compare_glibc_fastmaths() {
    let Some(lib) = glibc_for_test("FASTMATHS_GLIBC_TEST") else {
        return;
    };
    unsafe {
        let g_exp: libloading::Symbol<unsafe extern "C" fn(f64) -> f64> = lib.get(b"exp").unwrap();
        let g_log: libloading::Symbol<unsafe extern "C" fn(f64) -> f64> = lib.get(b"log").unwrap();
        let g_sin: libloading::Symbol<unsafe extern "C" fn(f64) -> f64> = lib.get(b"sin").unwrap();
        let g_cos: libloading::Symbol<unsafe extern "C" fn(f64) -> f64> = lib.get(b"cos").unwrap();

        let test_inputs = [1.0, 2.0, PI, 1e10, -6.5684415251369026e19, 0.0, -0.0];

        std::println!("| Input | Func | glibc (bits) | fastmaths (bits) | ULP Delta |");
        std::println!("| :--- | :--- | :--- | :--- | :--- |");
        for &x in &test_inputs {
            type CFn = unsafe extern "C" fn(f64) -> f64;
            type RustFn = fn(f64) -> f64;
            type FnSpec = (&'static str, CFn, RustFn);

            let fns: [FnSpec; 4] = [
                ("exp", *g_exp, fastmaths::exp),
                ("log", *g_log, fastmaths::ln),
                ("sin", *g_sin, fastmaths::sin),
                ("cos", *g_cos, fastmaths::cos),
            ];
            for (name, gf, ff) in fns {
                let gv = gf(x);
                let fv = ff(x);
                let delta = ulp_error(fv, gv);
                std::println!(
                    "| {:e} | {} | {:016x} | {:016x} | {:.4} |",
                    x,
                    name,
                    gv.to_bits(),
                    fv.to_bits(),
                    delta
                );
            }
        }
    }
}

/// For glibc_distribution_ulps: fastmaths' `f` within 1 step of glibc's
/// `g`. With MPFR (`$mp`, only evaluated then), a larger difference is
/// accepted when `f` is within 1 ULP of the exact value and at least as
/// close to it as `g`: results may differ from glibc where they are
/// closer to MPFR (glibc's lgamma, tgamma, cbrt, tanh, ... err by more
/// than 1 ULP). Without MPFR there is no reference to say which is off.
macro_rules! assert_glibc_parity {
    ($f:expr, $g:expr, $mp:expr, $ctx:expr) => {{
        let (f, g): (f64, f64) = ($f, $g);
        #[cfg(feature = "mpfr")]
        if f.is_finite() && g.is_finite() && ulp_error(f, g) > 1.0 {
            let mp = Reference::from($mp);
            let (ef, eg) = (mp.error(f), mp.error(g));
            assert!(
                mp.within(f, 1.0) && ef <= eg,
                "{}: fast {f} (error {ef:.3} ULP) vs glibc {g} ({eg:.3} ULP)",
                $ctx
            );
        } else {
            assert_ulp_eq_glibc(f, g, 1.0, $ctx);
        }
        #[cfg(not(feature = "mpfr"))]
        assert_ulp_eq_glibc(f, g, 1.0, $ctx);
    }};
}

#[test]
fn glibc_distribution_ulps() {
    let Some(lib) = glibc_for_test("FASTMATHS_GLIBC_DIST") else {
        return;
    };

    type CFn = unsafe extern "C" fn(f64) -> f64;
    type CFn2 = unsafe extern "C" fn(f64, f64) -> f64;

    let mut state = 0x1234_5678_9abc_def0u64;
    let samples = 256usize;

    macro_rules! run_unary_range {
        ($name:literal, $sym:literal, $f:path, $mp:ident, $lo:expr, $hi:expr, $skip:expr) => {{
            let g_fn: libloading::Symbol<CFn> = unsafe { lib.get($sym).unwrap() };
            for _ in 0..samples {
                let x = rand_range(&mut state, $lo, $hi);
                if $skip && x <= 0.0 && x == x.trunc() {
                    continue;
                }
                assert_glibc_parity!(
                    $f(x),
                    unsafe { g_fn(x) },
                    $mp(x),
                    &format!("glibc dist {}({x})", $name)
                );
            }
        }};
    }
    macro_rules! run_unary_pos {
        ($name:literal, $sym:literal, $f:path, $mp:ident) => {{
            let g_fn: libloading::Symbol<CFn> = unsafe { lib.get($sym).unwrap() };
            for _ in 0..samples {
                let x = rand_f64_pos(&mut state);
                assert_glibc_parity!(
                    $f(x),
                    unsafe { g_fn(x) },
                    $mp(x),
                    &format!("glibc dist {}({x})", $name)
                );
            }
        }};
    }
    macro_rules! run_binary_range {
        ($name:literal, $sym:literal, $f:path, $mp:ident, $a:expr, $b:expr, $skip_origin:expr) => {{
            let g_fn: libloading::Symbol<CFn2> = unsafe { lib.get($sym).unwrap() };
            let (a0, a1) = $a;
            let (b0, b1) = $b;
            for _ in 0..samples {
                let a = rand_range(&mut state, a0, a1);
                let b = rand_range(&mut state, b0, b1);
                if $skip_origin && a == 0.0 && b == 0.0 {
                    continue;
                }
                assert_glibc_parity!(
                    $f(a, b),
                    unsafe { g_fn(a, b) },
                    $mp(a, b),
                    &format!("glibc dist {}({a},{b})", $name)
                );
            }
        }};
    }
    macro_rules! run_binary_div {
        ($name:literal, $sym:literal, $f:path, $mp:ident) => {{
            let g_fn: libloading::Symbol<CFn2> = unsafe { lib.get($sym).unwrap() };
            for _ in 0..samples {
                let x = rand_range(&mut state, -1e6, 1e6);
                let mut y = rand_range(&mut state, 1e-6, 1e6);
                if rand_u64(&mut state) & 1 == 0 {
                    y = -y;
                }
                assert_glibc_parity!(
                    $f(x, y),
                    unsafe { g_fn(x, y) },
                    $mp(x, y),
                    &format!("glibc dist {}({x},{y})", $name)
                );
            }
        }};
    }

    run_unary_range!(
        "exp",
        b"exp",
        fastmaths::exp,
        mpfr_exp,
        -100.0,
        100.0,
        false
    );
    run_unary_range!(
        "exp2",
        b"exp2",
        fastmaths::exp2,
        mpfr_exp2,
        -100.0,
        100.0,
        false
    );
    run_unary_range!(
        "expm1",
        b"expm1",
        fastmaths::expm1,
        mpfr_expm1,
        -1.0,
        1.0,
        false
    );
    run_unary_pos!("ln", b"log", fastmaths::ln, mpfr_ln);
    run_unary_pos!("log2", b"log2", fastmaths::log2, mpfr_log2);
    run_unary_pos!("log10", b"log10", fastmaths::log10, mpfr_log10);
    run_unary_range!(
        "log1p",
        b"log1p",
        fastmaths::log1p,
        mpfr_log1p,
        -0.9,
        1e6,
        false
    );
    run_unary_range!(
        "lgamma",
        b"lgamma",
        fastmaths::lgamma,
        mpfr_lgamma,
        -20.0,
        20.0,
        true
    );
    run_unary_range!(
        "tgamma",
        b"tgamma",
        fastmaths::tgamma,
        mpfr_tgamma,
        -20.0,
        20.0,
        true
    );
    run_unary_range!("sin", b"sin", fastmaths::sin, mpfr_sin, -1e6, 1e6, false);
    run_unary_range!("cos", b"cos", fastmaths::cos, mpfr_cos, -1e6, 1e6, false);
    run_unary_range!("tan", b"tan", fastmaths::tan, mpfr_tan, -1e6, 1e6, false);
    run_unary_range!(
        "asin",
        b"asin",
        fastmaths::asin,
        mpfr_asin,
        -1.0,
        1.0,
        false
    );
    run_unary_range!(
        "acos",
        b"acos",
        fastmaths::acos,
        mpfr_acos,
        -1.0,
        1.0,
        false
    );
    run_unary_range!(
        "atan",
        b"atan",
        fastmaths::atan,
        mpfr_atan,
        -1e6,
        1e6,
        false
    );
    run_unary_range!(
        "sinh",
        b"sinh",
        fastmaths::sinh,
        mpfr_sinh,
        -20.0,
        20.0,
        false
    );
    run_unary_range!(
        "cosh",
        b"cosh",
        fastmaths::cosh,
        mpfr_cosh,
        -20.0,
        20.0,
        false
    );
    run_unary_range!(
        "tanh",
        b"tanh",
        fastmaths::tanh,
        mpfr_tanh,
        -20.0,
        20.0,
        false
    );
    run_binary_range!(
        "atan2",
        b"atan2",
        fastmaths::atan2,
        mpfr_atan2,
        (-1e6, 1e6),
        (-1e6, 1e6),
        true
    );
    run_binary_range!(
        "hypot",
        b"hypot",
        fastmaths::hypot,
        mpfr_hypot,
        (-1e200, 1e200),
        (-1e200, 1e200),
        false
    );
    run_binary_div!("fmod", b"fmod", fastmaths::fmod, mpfr_fmod_f64);
    run_binary_div!(
        "remainder",
        b"remainder",
        fastmaths::remainder,
        mpfr_remainder_f64
    );
    run_binary_range!(
        "pow",
        b"pow",
        fastmaths::pow,
        mpfr_pow,
        (0.1, 10.0),
        (-10.0, 10.0),
        false
    );
    run_unary_range!(
        "sqrt",
        b"sqrt",
        fastmaths::sqrt,
        mpfr_sqrt,
        0.0,
        1e300,
        false
    );
    run_unary_range!(
        "cbrt",
        b"cbrt",
        fastmaths::cbrt,
        mpfr_cbrt,
        -1e300,
        1e300,
        false
    );
}

/// For glibc_distribution_accuracy: per-function tallies of fastmaths
/// and glibc against MPFR. Every fastmaths result must be within 1 ULP
/// (true error); over the sample, fastmaths must also be at least as
/// close to MPFR as glibc: no more misrounded results, no more inputs
/// where it is further from the exact value than glibc's result (than
/// the reverse), and no larger maximum error (unless at most 1/2 ULP).
///
/// A per-input "never worse than glibc" rule cannot hold for two
/// different, nearly correctly rounded implementations, and the counts
/// of two equally good ones differ by chance: the count comparisons
/// allow a 3-sigma margin (a sign test; e.g. 3 vs 2 misrounded passes,
/// 271 vs 14 fails), and the maximum 0.01 ULP.
#[cfg(feature = "mpfr")]
#[derive(Default)]
struct GlibcCmp {
    funcs: std::collections::BTreeMap<&'static str, GlibcTally>,
}

#[cfg(feature = "mpfr")]
#[derive(Default)]
struct GlibcTally {
    n: usize,
    f_wrong: usize,
    g_wrong: usize,
    f_worse: usize,
    g_worse: usize,
    f_max: f64,
    g_max: f64,
    f_max_at: String,
    f_worse_at: String,
}

#[cfg(feature = "mpfr")]
impl GlibcCmp {
    /// Records fastmaths' `f` and glibc's `g` at one input, with `mp`
    /// the correctly rounded MPFR result just computed (its exact value
    /// gives the true errors).
    fn add(
        &mut self,
        name: &'static str,
        at: core::fmt::Arguments,
        f: f64,
        g: f64,
        mp: impl Into<Reference>,
    ) {
        let mp = mp.into();
        let (err_f, err_g) = (mp.error(f), mp.error(g));
        assert!(
            mp.within(f, 1.0),
            "mpfr {name} true error {err_f} reaches or exceeds 1 ULP at {at}"
        );
        let mp = mp.rounded(Round::Nearest);
        let same = |v: f64| v.to_bits() == mp.to_bits() || (v.is_nan() && mp.is_nan());
        let t = self.funcs.entry(name).or_default();
        t.n += 1;
        t.f_wrong += usize::from(!same(f));
        t.g_wrong += usize::from(!same(g));
        if err_f > err_g {
            t.f_worse += 1;
            if t.f_worse_at.is_empty() {
                t.f_worse_at = format!("{at} (fast {err_f:.4}, glibc {err_g:.4})");
            }
        } else if err_g > err_f {
            t.g_worse += 1;
        }
        if err_f > t.f_max {
            t.f_max = err_f;
            t.f_max_at = format!("{at}");
        }
        t.g_max = t.g_max.max(err_g);
    }

    /// Asserts the per-function criteria, listing every failure.
    fn finish(&self) {
        let mut failures = Vec::new();
        // a exceeds b by more than chance allows (3 sigma, sign test).
        let beyond_noise = |a: usize, b: usize| a as f64 - b as f64 > 3.0 * ((a + b) as f64).sqrt();
        for (name, t) in &self.funcs {
            if beyond_noise(t.f_wrong, t.g_wrong) {
                failures.push(format!(
                    "{name}: {} of {} misrounded, glibc {}",
                    t.f_wrong, t.n, t.g_wrong
                ));
            }
            if beyond_noise(t.f_worse, t.g_worse) {
                failures.push(format!(
                    "{name}: further from MPFR than glibc at {} inputs, closer at {} (e.g. {})",
                    t.f_worse, t.g_worse, t.f_worse_at
                ));
            }
            if t.f_max > t.g_max.max(0.5) + 0.01 {
                failures.push(format!(
                    "{name}: max error {:.4} ULP at {} > glibc's {:.4}",
                    t.f_max, t.f_max_at, t.g_max
                ));
            }
        }
        assert!(
            failures.is_empty(),
            "fastmaths less accurate than glibc:\n{}",
            failures.join("\n")
        );
    }
}

#[cfg(feature = "mpfr")]
#[test]
fn glibc_distribution_accuracy() {
    let Some(lib) = glibc_for_test("FASTMATHS_GLIBC_DIST") else {
        return;
    };

    type CFn = unsafe extern "C" fn(f64) -> f64;
    type CFn2 = unsafe extern "C" fn(f64, f64) -> f64;

    enum AccSpec {
        UnaryRange(
            &'static str,
            &'static [u8],
            fn(f64) -> f64,
            fn(f64) -> Reference,
            f64,
            f64,
            bool,
        ),
        UnaryPos(
            &'static str,
            &'static [u8],
            fn(f64) -> f64,
            fn(f64) -> Reference,
        ),
        BinaryRange(
            &'static str,
            &'static [u8],
            fn(f64, f64) -> f64,
            fn(f64, f64) -> Reference,
            (f64, f64),
            (f64, f64),
            bool,
        ),
        BinaryDiv(
            &'static str,
            &'static [u8],
            fn(f64, f64) -> f64,
            fn(f64, f64) -> f64,
        ),
    }

    let specs = [
        AccSpec::UnaryRange(
            "exp",
            b"exp",
            fastmaths::exp,
            mpfr_exp,
            -100.0,
            100.0,
            false,
        ),
        AccSpec::UnaryPos("ln", b"log", fastmaths::ln, mpfr_ln),
        AccSpec::UnaryRange("sin", b"sin", fastmaths::sin, mpfr_sin, -1e6, 1e6, false),
        AccSpec::UnaryRange("cos", b"cos", fastmaths::cos, mpfr_cos, -1e6, 1e6, false),
        AccSpec::UnaryRange("tan", b"tan", fastmaths::tan, mpfr_tan, -1e6, 1e6, false),
        AccSpec::UnaryRange(
            "exp2",
            b"exp2",
            fastmaths::exp2,
            mpfr_exp2,
            -100.0,
            100.0,
            false,
        ),
        AccSpec::UnaryRange(
            "expm1",
            b"expm1",
            fastmaths::expm1,
            mpfr_expm1,
            -1.0,
            1.0,
            false,
        ),
        AccSpec::UnaryPos("log2", b"log2", fastmaths::log2, mpfr_log2),
        AccSpec::UnaryPos("log10", b"log10", fastmaths::log10, mpfr_log10),
        AccSpec::UnaryRange(
            "log1p",
            b"log1p",
            fastmaths::log1p,
            mpfr_log1p,
            -0.9,
            1e6,
            false,
        ),
        AccSpec::UnaryRange(
            "lgamma",
            b"lgamma",
            fastmaths::lgamma,
            mpfr_lgamma,
            -20.0,
            20.0,
            true,
        ),
        AccSpec::UnaryRange(
            "tgamma",
            b"tgamma",
            fastmaths::tgamma,
            mpfr_tgamma,
            -20.0,
            20.0,
            true,
        ),
        AccSpec::BinaryRange(
            "pow",
            b"pow",
            fastmaths::pow,
            mpfr_pow,
            (0.1, 10.0),
            (-10.0, 10.0),
            false,
        ),
        AccSpec::UnaryRange(
            "atan",
            b"atan",
            fastmaths::atan,
            mpfr_atan,
            -1e6,
            1e6,
            false,
        ),
        AccSpec::UnaryRange(
            "asin",
            b"asin",
            fastmaths::asin,
            mpfr_asin,
            -1.0,
            1.0,
            false,
        ),
        AccSpec::UnaryRange(
            "acos",
            b"acos",
            fastmaths::acos,
            mpfr_acos,
            -1.0,
            1.0,
            false,
        ),
        AccSpec::BinaryRange(
            "atan2",
            b"atan2",
            fastmaths::atan2,
            mpfr_atan2,
            (-1e6, 1e6),
            (-1e6, 1e6),
            true,
        ),
        AccSpec::UnaryRange(
            "sinh",
            b"sinh",
            fastmaths::sinh,
            mpfr_sinh,
            -20.0,
            20.0,
            false,
        ),
        AccSpec::UnaryRange(
            "cosh",
            b"cosh",
            fastmaths::cosh,
            mpfr_cosh,
            -20.0,
            20.0,
            false,
        ),
        AccSpec::UnaryRange(
            "tanh",
            b"tanh",
            fastmaths::tanh,
            mpfr_tanh,
            -20.0,
            20.0,
            false,
        ),
        AccSpec::UnaryRange(
            "asinh",
            b"asinh",
            fastmaths::asinh,
            mpfr_asinh,
            -20.0,
            20.0,
            false,
        ),
        AccSpec::UnaryRange(
            "acosh",
            b"acosh",
            fastmaths::acosh,
            mpfr_acosh,
            1.0,
            1e6,
            false,
        ),
        AccSpec::UnaryRange(
            "atanh",
            b"atanh",
            fastmaths::atanh,
            mpfr_atanh,
            -0.99,
            0.99,
            false,
        ),
        AccSpec::UnaryRange("erf", b"erf", fastmaths::erf, mpfr_erf, -3.0, 3.0, false),
        AccSpec::UnaryRange(
            "erfc",
            b"erfc",
            fastmaths::erfc,
            mpfr_erfc,
            -3.0,
            3.0,
            false,
        ),
        AccSpec::UnaryRange(
            "exp10",
            b"exp10",
            fastmaths::exp10,
            mpfr_exp10,
            -50.0,
            50.0,
            false,
        ),
        AccSpec::BinaryRange(
            "hypot",
            b"hypot",
            fastmaths::hypot,
            mpfr_hypot,
            (-1e200, 1e200),
            (-1e200, 1e200),
            false,
        ),
        AccSpec::BinaryDiv("fmod", b"fmod", fastmaths::fmod, mpfr_fmod_f64),
        AccSpec::BinaryDiv(
            "remainder",
            b"remainder",
            fastmaths::remainder,
            mpfr_remainder_f64,
        ),
        AccSpec::UnaryRange(
            "sqrt",
            b"sqrt",
            fastmaths::sqrt,
            mpfr_sqrt,
            0.0,
            1e300,
            false,
        ),
        AccSpec::UnaryRange(
            "cbrt",
            b"cbrt",
            fastmaths::cbrt,
            mpfr_cbrt,
            -1e300,
            1e300,
            false,
        ),
    ];

    let mut state = 0xdead_beef_cafe_f00du64;
    let samples = 2000usize;
    let mut cmp = GlibcCmp::default();

    for spec in specs {
        match spec {
            AccSpec::UnaryRange(name, sym, f_fn, mp_fn, lo, hi, skip_nonpos_int) => {
                let g_fn: libloading::Symbol<CFn> = unsafe { lib.get(sym).unwrap() };
                for _ in 0..samples {
                    let x = rand_range(&mut state, lo, hi);
                    if skip_nonpos_int && x <= 0.0 && x == x.trunc() {
                        continue;
                    }
                    cmp.add(
                        name,
                        format_args!("{x}"),
                        f_fn(x),
                        unsafe { g_fn(x) },
                        mp_fn(x),
                    );
                }
            }
            AccSpec::UnaryPos(name, sym, f_fn, mp_fn) => {
                let g_fn: libloading::Symbol<CFn> = unsafe { lib.get(sym).unwrap() };
                for _ in 0..samples {
                    let x = rand_f64_pos(&mut state);
                    cmp.add(
                        name,
                        format_args!("{x}"),
                        f_fn(x),
                        unsafe { g_fn(x) },
                        mp_fn(x),
                    );
                }
            }
            AccSpec::BinaryRange(name, sym, f_fn, mp_fn, (a0, a1), (b0, b1), skip_origin) => {
                let g_fn: libloading::Symbol<CFn2> = unsafe { lib.get(sym).unwrap() };
                for _ in 0..samples {
                    let a = rand_range(&mut state, a0, a1);
                    let b = rand_range(&mut state, b0, b1);
                    if skip_origin && b == 0.0 && a == 0.0 {
                        continue;
                    }
                    cmp.add(
                        name,
                        format_args!("{a},{b}"),
                        f_fn(a, b),
                        unsafe { g_fn(a, b) },
                        mp_fn(a, b),
                    );
                }
            }
            AccSpec::BinaryDiv(name, sym, f_fn, mp_fn) => {
                let g_fn: libloading::Symbol<CFn2> = unsafe { lib.get(sym).unwrap() };
                for _ in 0..samples {
                    let x = rand_range(&mut state, -1e6, 1e6);
                    let mut y = rand_range(&mut state, 1e-6, 1e6);
                    if rand_u64(&mut state) & 1 == 0 {
                        y = -y;
                    }
                    cmp.add(
                        name,
                        format_args!("{x},{y}"),
                        f_fn(x, y),
                        unsafe { g_fn(x, y) },
                        mp_fn(x, y),
                    );
                }
            }
        }
    }

    // The same functions over their whole domains, log-uniform (the
    // uniform samples above mostly have the range's largest exponents).
    type Logged = (
        &'static str,
        &'static [u8],
        fn(f64) -> f64,
        fn(f64) -> Reference,
        f64,
        f64,
        bool,
    );
    let logged: [Logged; 24] = [
        ("exp", b"exp", fastmaths::exp, mpfr_exp, 1e-20, 709.0, true),
        (
            "exp2",
            b"exp2",
            fastmaths::exp2,
            mpfr_exp2,
            1e-20,
            1023.0,
            true,
        ),
        (
            "exp10",
            b"exp10",
            fastmaths::exp10,
            mpfr_exp10,
            1e-20,
            308.0,
            true,
        ),
        (
            "expm1",
            b"expm1",
            fastmaths::expm1,
            mpfr_expm1,
            1e-20,
            709.0,
            true,
        ),
        ("ln", b"log", fastmaths::ln, mpfr_ln, 1e-307, 1e308, false),
        (
            "log1p",
            b"log1p",
            fastmaths::log1p,
            mpfr_log1p,
            1e-20,
            1e300,
            false,
        ),
        ("sin", b"sin", fastmaths::sin, mpfr_sin, 1e-20, 1e6, true),
        ("cos", b"cos", fastmaths::cos, mpfr_cos, 1e-20, 1e6, true),
        ("tan", b"tan", fastmaths::tan, mpfr_tan, 1e-20, 1e6, true),
        (
            "asin",
            b"asin",
            fastmaths::asin,
            mpfr_asin,
            1e-20,
            1.0,
            true,
        ),
        (
            "acos",
            b"acos",
            fastmaths::acos,
            mpfr_acos,
            1e-20,
            1.0,
            true,
        ),
        (
            "atan",
            b"atan",
            fastmaths::atan,
            mpfr_atan,
            1e-20,
            1e20,
            true,
        ),
        (
            "sinh",
            b"sinh",
            fastmaths::sinh,
            mpfr_sinh,
            1e-20,
            709.0,
            true,
        ),
        (
            "cosh",
            b"cosh",
            fastmaths::cosh,
            mpfr_cosh,
            1e-20,
            709.0,
            true,
        ),
        (
            "tanh",
            b"tanh",
            fastmaths::tanh,
            mpfr_tanh,
            1e-20,
            20.0,
            true,
        ),
        (
            "asinh",
            b"asinh",
            fastmaths::asinh,
            mpfr_asinh,
            1e-20,
            1e300,
            true,
        ),
        (
            "acosh",
            b"acosh",
            fastmaths::acosh,
            mpfr_acosh,
            1.0,
            1e300,
            false,
        ),
        (
            "atanh",
            b"atanh",
            fastmaths::atanh,
            mpfr_atanh,
            1e-20,
            1.0,
            true,
        ),
        ("erf", b"erf", fastmaths::erf, mpfr_erf, 1e-20, 6.0, true),
        (
            "erfc",
            b"erfc",
            fastmaths::erfc,
            mpfr_erfc,
            1e-20,
            27.0,
            true,
        ),
        (
            "cbrt",
            b"cbrt",
            fastmaths::cbrt,
            mpfr_cbrt,
            1e-300,
            1e300,
            true,
        ),
        (
            "sqrt",
            b"sqrt",
            fastmaths::sqrt,
            mpfr_sqrt,
            1e-300,
            1e300,
            false,
        ),
        (
            "lgamma",
            b"lgamma",
            fastmaths::lgamma,
            mpfr_lgamma,
            1e-20,
            1e300,
            true,
        ),
        (
            "tgamma",
            b"tgamma",
            fastmaths::tgamma,
            mpfr_tgamma,
            1e-20,
            171.0,
            true,
        ),
    ];
    for (name, sym, f, mp, lo, hi, signed) in logged {
        let g: libloading::Symbol<CFn> = unsafe { lib.get(sym).unwrap() };
        for _ in 0..samples {
            let u = rand_f64_unit(&mut state);
            let mut x = (lo.ln() + u * (hi.ln() - lo.ln())).exp().min(hi);
            if signed && rand_f64_unit(&mut state) < 0.5 {
                x = -x;
            }
            let m = mp(x);
            if !m.rounded(Round::Nearest).is_finite()
                || (x <= 0.0 && x == x.floor() && name.ends_with("gamma"))
            {
                continue;
            }
            let g = unsafe { g(x) };
            cmp.add(name, format_args!("{x}"), f(x), g, m);
        }
    }
    cmp.finish();
}

/// remquo (remainder and quotient bits) is glibc's, at random and
/// special arguments. Opt-in: needs the glibc libm (FASTMATHS_GLIBC_DIST).
#[test]
fn remquo_matches_glibc() {
    let Some(lib) = glibc_for_test("FASTMATHS_GLIBC_DIST") else {
        return;
    };
    let remquo: unsafe extern "C" fn(f64, f64, *mut i32) -> f64 =
        unsafe { *lib.get(b"remquo").unwrap() };
    let mut cases = remquo_inputs();
    let mut state = 0x7265_6d71_756f_0001u64;
    for _ in 0..20000 {
        let x = rand_range(&mut state, -1e6, 1e6);
        let y = rand_range(&mut state, -1e3, 1e3);
        cases.push((x, y));
        let r = rand_u64(&mut state);
        let s = rand_u64(&mut state);
        let any = |r: u64| f64::from_bits(r & !(0x7ffu64 << 52) | ((r >> 7) % 0x7ff) << 52);
        cases.push((any(r), any(s)));
        cases.push((f64::from(r as u16) * 0.25, f64::from((s % 64) as u8 + 1)));
    }
    for (x, y) in cases {
        let (r, q) = fastmaths::remquo(x, y);
        let mut gq = 0;
        let g = unsafe { remquo(x, y, &mut gq) };
        assert_bits_eq(r, g, &format!("remquo({x:e}, {y:e})"));
        if !g.is_nan() {
            assert_eq!(q, gq, "remquo({x:e}, {y:e}) quotient");
        }
    }
}

/// `f32::remquo`, `f32::lgamma_r`, `f32::scalbn`, `f32::rint`, `f32::nearbyint`,
/// and `f32::nextafter` match glibc's `*f` routines in value, extra outputs, and flags.
/// Opt-in: needs the glibc libm (`FASTMATHS_GLIBC_DIST`).
#[cfg(all(target_arch = "x86_64", target_os = "linux"))]
#[test]
fn f32_parity_matches_glibc() {
    use crate::math::test_fenv::with_ieee_flags;
    use core::hint::black_box;
    let Some(lib) = glibc_for_test("FASTMATHS_GLIBC_DIST") else {
        return;
    };
    unsafe {
        let remquof: unsafe extern "C" fn(f32, f32, *mut i32) -> f32 =
            *lib.get(b"remquof").unwrap();
        let lgammaf_r: unsafe extern "C" fn(f32, *mut i32) -> f32 = *lib.get(b"lgammaf_r").unwrap();
        let scalbnf: unsafe extern "C" fn(f32, i32) -> f32 = *lib.get(b"scalbnf").unwrap();
        let rintf: unsafe extern "C" fn(f32) -> f32 = *lib.get(b"rintf").unwrap();
        let nearbyintf: unsafe extern "C" fn(f32) -> f32 = *lib.get(b"nearbyintf").unwrap();
        let nextafterf: unsafe extern "C" fn(f32, f32) -> f32 = *lib.get(b"nextafterf").unwrap();

        let mut pairs = vec![
            (15.0f32, 2.0f32),
            (-15.0, 2.0),
            (15.0, -2.0),
            (-15.0, -2.0),
            (31.0, 2.0),
            (1.0, 0.0),
            (0.0, 1.0),
            (-0.0, 1.0),
            (f32::MAX, f32::from_bits(1)),
            (f32::from_bits(1), f32::MAX),
            (f32::INFINITY, 1.0),
            (1.0, f32::INFINITY),
            (f32::NAN, 1.0),
        ];
        let mut state = 0x3266_7265_6d71_0001u64;
        for _ in 0..5000 {
            let r = rand_u64(&mut state);
            let x = f32::from_bits(r as u32);
            let y = f32::from_bits((r >> 32) as u32);
            pairs.push((x, y));
            pairs.push(((r & 0x1ff) as f32 * 0.25, ((r >> 16) % 32 + 1) as f32));
        }
        let assert_f32_flags = |label: &str, (r, of): (f32, u32), (g, gf): (f32, u32)| {
            if g.is_nan() {
                assert!(r.is_nan(), "{label}: got {r:e}");
            } else {
                assert_eq!(r.to_bits(), g.to_bits(), "{label}");
            }
            assert_eq!(of, gf, "{label} flags");
        };

        for (x, y) in pairs {
            let ((r, q), of) =
                with_ieee_flags(|| fastmaths::f32::remquo(black_box(x), black_box(y)));
            let mut gq = 0;
            let (g, gf) = with_ieee_flags(|| remquof(black_box(x), black_box(y), &mut gq));
            let label = format!("remquof({x:e}, {y:e})");
            assert_f32_flags(&label, (r, of), (g, gf));
            if !g.is_nan() {
                assert_eq!(q, gq, "{label} quotient");
            }

            assert_f32_flags(
                &format!("nextafterf({x:e}, {y:e})"),
                with_ieee_flags(|| fastmaths::f32::nextafter(black_box(x), black_box(y))),
                with_ieee_flags(|| nextafterf(black_box(x), black_box(y))),
            );
        }

        let f32_vals = [
            0.0f32,
            -0.0,
            1.0,
            2.0,
            -1.0,
            -2.0,
            -0.5,
            -1.5,
            -2.5,
            0.25,
            12.5,
            100.0,
            f32::from_bits(1),
            f32::MIN_POSITIVE,
            f32::MAX,
            -f32::MAX,
            f32::INFINITY,
            f32::NEG_INFINITY,
            f32::NAN,
            f32::from_bits(0x7fa0_0001),
        ];
        for &x in &f32_vals {
            let (r, s) = fastmaths::f32::lgamma_r(black_box(x));
            let mut gs = 0;
            let g = lgammaf_r(black_box(x), &mut gs);
            if g.is_nan() {
                assert!(r.is_nan(), "lgammaf_r({x:e})");
            } else if g.is_infinite() {
                assert_eq!(r.to_bits(), g.to_bits(), "lgammaf_r({x:e})");
            } else {
                assert!(
                    (r.to_bits() as i64 - g.to_bits() as i64).abs() <= 1,
                    "lgammaf_r({x:e}): got {r:e}, glibc {g:e}"
                );
            }
            if !g.is_nan() && !(x < 0.0 && x.is_finite() && x == x.trunc()) {
                assert_eq!(s, gs, "lgammaf_r({x:e}) sign");
            }

            for n in [-300, -150, -126, -25, -1, 0, 1, 25, 127, 300] {
                assert_f32_flags(
                    &format!("scalbnf({x:e}, {n})"),
                    with_ieee_flags(|| fastmaths::f32::scalbn(black_box(x), black_box(n))),
                    with_ieee_flags(|| scalbnf(black_box(x), black_box(n))),
                );
            }

            for (name, f, gf) in [
                ("rintf", fastmaths::f32::rint as fn(f32) -> f32, rintf),
                ("nearbyintf", fastmaths::f32::nearbyint, nearbyintf),
            ] {
                assert_f32_flags(
                    &format!("{name}({x:e})"),
                    with_ieee_flags(|| f(black_box(x))),
                    with_ieee_flags(|| gf(black_box(x))),
                );
            }
        }
    }
}
