//! Exhaustive 2^32 verification of the unary `fastmaths::f32` functions in
//! all four rounding modes, and the generator of their hard-case tables.
//!
//! Opt-in (`--ignored`, `mpfr` feature, release mode):
//!
//! ```text
//! cargo test --release --features mpfr --test exhaustive_f32 -- --ignored --nocapture \
//!     --exact exhaustive::exhaustive_f32_all_modes
//! ```
//!
//! (Name the test: without the filter `--ignored` also runs the table
//! generator below, which rewrites `hard_cases.rs`.) Run it with and without
//! `soft-fma`: the fast kernels have a form for each.
//!
//! * `exhaustive_f32_all_modes` checks every input in every rounding mode.
//!   For each input, the binary64 routine's result `r` (error below one
//!   binary64 ulp) is compared with the `f32` result: when `r` is more than
//!   16 binary64 ulps from every `f32` rounding boundary, both must narrow to
//!   the same value (and raise the same flags, checked on every 61st input);
//!   otherwise, or on any difference, the exact value is computed with MPFR
//!   and the `f32` result must be its correct rounding, with INEXACT exactly
//!   when it is inexact, UNDERFLOW for inexact subnormal results, and no
//!   flag the exact result does not call for. Inputs
//!   on the analytic special-case paths (tiny arguments, saturated tails),
//!   whose `r` is next to a boundary by construction (`1 + x`), are
//!   MPFR-checked on a 1/4099 sample and otherwise compared with `r` first.
//!   `FASTMATHS_F32_FUNCS=exp,sin` restricts the functions;
//!   `FASTMATHS_F32_FULL_MPFR=1` compares every input with MPFR instead
//!   (much slower).
//! * `sqrt_portable_exhaustive` (in the library) covers the software sqrt.
//! * `generate_f32_hard_cases` rewrites `src/math/f32/hard_cases.rs` (see
//!   `scripts/generate_f32_hard_cases.sh`).

#[cfg(all(
    feature = "mpfr",
    any(target_os = "linux", target_os = "macos"),
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
#[path = "support/rounding.rs"]
#[allow(dead_code)]
mod rounding;

#[cfg(all(
    feature = "mpfr",
    any(target_os = "linux", target_os = "macos"),
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
mod exhaustive {
    use super::rounding::{
        FE_DOWNWARD, FE_TONEAREST, FE_TOWARDZERO, FE_UPWARD, with_rounding_mode,
    };
    use core::cmp::Ordering;
    use core::hint::black_box;
    use fastmaths::f32 as m;
    use rug::Float;
    use rug::float::Round;
    use rug::ops::AssignRound;
    use std::fmt::Write as _;
    use std::sync::Mutex;
    use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};

    // ---- IEEE flags (same bit layout as the library's test helper) ----

    #[cfg(target_arch = "x86_64")]
    const FLAGS: u32 = 0x3d; // IE, ZE, OE, UE, PE (not DE)
    #[cfg(target_arch = "aarch64")]
    const FLAGS: u32 = 0x1f; // IOC, DZC, OFC, UFC, IXC
    /// The status bits to clear: the exception flags, and on AArch64 the
    /// input-denormal flag (bit 7, which in MXCSR is the invalid-operation
    /// mask and must stay set).
    #[cfg(target_arch = "x86_64")]
    const STATUS: u32 = 0x3f;
    #[cfg(target_arch = "aarch64")]
    const STATUS: u32 = 0x9f;
    #[cfg(target_arch = "x86_64")]
    const INEXACT: u32 = 1 << 5;
    #[cfg(target_arch = "x86_64")]
    const UNDERFLOW: u32 = 1 << 4;
    #[cfg(target_arch = "aarch64")]
    const UNDERFLOW: u32 = 1 << 3;
    #[cfg(target_arch = "aarch64")]
    const INEXACT: u32 = 1 << 4;
    #[cfg(target_arch = "x86_64")]
    const OVERFLOW: u32 = 1 << 3;
    #[cfg(target_arch = "aarch64")]
    const OVERFLOW: u32 = 1 << 2;
    #[cfg(target_arch = "x86_64")]
    const DIVBYZERO: u32 = 1 << 2;
    #[cfg(target_arch = "aarch64")]
    const DIVBYZERO: u32 = 1 << 1;
    const INVALID: u32 = 1 << 0;

    #[cfg(target_arch = "x86_64")]
    fn read_status() -> u32 {
        let mut v: u32 = 0;
        // SAFETY: stmxcsr writes 4 bytes to a valid, aligned u32.
        unsafe { core::arch::asm!("stmxcsr [{}]", in(reg) &mut v, options(nostack)) };
        v
    }
    #[cfg(target_arch = "x86_64")]
    fn write_status(v: u32) {
        // SAFETY: ldmxcsr reads a valid u32; only status bits change.
        unsafe { core::arch::asm!("ldmxcsr [{}]", in(reg) &v, options(nostack)) };
    }
    #[cfg(target_arch = "aarch64")]
    fn read_status() -> u32 {
        let s: u64;
        // SAFETY: MRS reads FPSR.
        unsafe { core::arch::asm!("mrs {}, fpsr", out(reg) s, options(nostack)) };
        s as u32
    }
    #[cfg(target_arch = "aarch64")]
    fn write_status(v: u32) {
        // SAFETY: MSR writes FPSR status bits.
        unsafe { core::arch::asm!("msr fpsr, {}", in(reg) u64::from(v), options(nostack)) };
    }

    /// `f(x)` with the IEEE flags it raised.
    #[inline(always)]
    fn flagged<T>(f: impl FnOnce() -> T) -> (T, u32) {
        let saved = read_status();
        write_status(saved & !STATUS);
        let r = black_box(f());
        let raised = read_status() & FLAGS;
        write_status(saved);
        (r, raised)
    }

    // ---- Boundary test (mirror of `utils::near_boundary`) ----

    fn near_boundary(r: f64, band: u64) -> bool {
        let a = r.to_bits() & !(1u64 << 63);
        if a >= 0x47f0_0000_0000_0000 {
            // |r| >= 2^128 (or inf, NaN): overflows in every mode, like the
            // exact value, since r is within an ulp of it.
            return false;
        }
        if a >= 0x3810_0000_0000_0000 {
            return (a.wrapping_add(band) & 0x0fff_ffff) <= 2 * band;
        }
        let biased = (a >> 52) as i32;
        if biased == 0 {
            return false;
        }
        let shift = -98 - (biased - 1023);
        if shift > 53 {
            return false;
        }
        let m = (a & ((1u64 << 52) - 1)) | (1u64 << 52);
        let low = m & ((1u64 << shift) - 1);
        low <= band || (1u64 << shift) - low <= band
    }

    // ---- Function table ----

    #[derive(Clone, Copy, PartialEq)]
    enum Sym {
        None,
        Odd,
        Even,
    }

    type MpfrOp = fn(&mut Float, Round) -> Ordering;

    struct Func {
        name: &'static str,
        table: &'static str,
        f32: fn(f32) -> f32,
        f64: fn(f64) -> f64,
        mpfr: MpfrOp,
        sym: Sym,
        /// Inputs (|x| for symmetric functions) that reach the table lookup.
        domain: fn(f32) -> bool,
    }

    fn ax(x: f32) -> u32 {
        x.to_bits() & 0x7fff_ffff
    }
    fn is_int(x: f32) -> bool {
        x.is_finite() && x == x.trunc()
    }
    fn lgamma64(x: f64) -> f64 {
        fastmaths::lgamma_r(x).0
    }
    fn lgamma32(x: f32) -> f32 {
        m::lgamma_r(x).0
    }
    fn sincos_sin(x: f32) -> f32 {
        m::sincos(x).0
    }
    fn sincos_cos(x: f32) -> f32 {
        m::sincos(x).1
    }

    fn funcs() -> Vec<Func> {
        macro_rules! f {
            ($name:literal, $table:literal, $f32:expr, $f64:expr, $op:expr, $sym:ident, $dom:expr) => {
                Func {
                    name: $name,
                    table: $table,
                    f32: $f32,
                    f64: $f64,
                    mpfr: $op,
                    sym: Sym::$sym,
                    domain: $dom,
                }
            };
        }
        const T25: u32 = 0x3300_0000; // 2^-25
        const T12: u32 = 0x3980_0000; // 2^-12
        vec![
            f!(
                "exp",
                "EXP",
                m::exp,
                fastmaths::exp,
                Float::exp_round,
                None,
                |x| ax(x) >= T25 && (-104.0..=89.0).contains(&x)
            ),
            f!(
                "exp2",
                "EXP2",
                m::exp2,
                fastmaths::exp2,
                Float::exp2_round,
                None,
                |x| ax(x) >= T25 && (-150.0..128.0).contains(&x)
            ),
            f!(
                "exp10",
                "EXP10",
                m::exp10,
                fastmaths::exp10,
                Float::exp10_round,
                None,
                |x| ax(x) >= 0x3200_0000 && (-46.0..=39.0).contains(&x)
            ),
            f!(
                "expm1",
                "EXPM1",
                m::expm1,
                fastmaths::expm1,
                Float::exp_m1_round,
                None,
                |x| ax(x) >= T25 && (-18.0..=89.0).contains(&x)
            ),
            f!(
                "ln",
                "LN",
                m::ln,
                fastmaths::ln,
                Float::ln_round,
                None,
                |x| x > 0.0 && x.is_finite()
            ),
            f!(
                "log2",
                "LOG2",
                m::log2,
                fastmaths::log2,
                Float::log2_round,
                None,
                |x| x > 0.0 && x.is_finite()
            ),
            f!(
                "log10",
                "LOG10",
                m::log10,
                fastmaths::log10,
                Float::log10_round,
                None,
                |x| x > 0.0 && x.is_finite()
            ),
            f!(
                "log1p",
                "LOG1P",
                m::log1p,
                fastmaths::log1p,
                Float::ln_1p_round,
                None,
                |x| ax(x) >= T25 && x > -1.0 && x.is_finite()
            ),
            f!(
                "sin",
                "SIN",
                m::sin,
                fastmaths::sin,
                Float::sin_round,
                Odd,
                |x| ax(x) >= T12 && x.is_finite()
            ),
            f!(
                "cos",
                "COS",
                m::cos,
                fastmaths::cos,
                Float::cos_round,
                Even,
                |x| ax(x) >= T12 && x.is_finite()
            ),
            f!(
                "tan",
                "TAN",
                m::tan,
                fastmaths::tan,
                Float::tan_round,
                Odd,
                |x| ax(x) >= T12 && x.is_finite()
            ),
            f!(
                "asin",
                "ASIN",
                m::asin,
                fastmaths::asin,
                Float::asin_round,
                Odd,
                |x| ax(x) >= T12 && x.abs() <= 1.0
            ),
            f!(
                "acos",
                "ACOS",
                m::acos,
                fastmaths::acos,
                Float::acos_round,
                None,
                |x| x.abs() <= 1.0 && x != 1.0
            ),
            f!(
                "atan",
                "ATAN",
                m::atan,
                fastmaths::atan,
                Float::atan_round,
                Odd,
                |x| ax(x) >= T12 && !x.is_nan()
            ),
            f!(
                "sinh",
                "SINH",
                m::sinh,
                fastmaths::sinh,
                Float::sinh_round,
                Odd,
                |x| ax(x) >= T12 && x.abs() <= 90.0
            ),
            f!(
                "cosh",
                "COSH",
                m::cosh,
                fastmaths::cosh,
                Float::cosh_round,
                Even,
                |x| ax(x) >= T12 && x.abs() <= 90.0
            ),
            f!(
                "tanh",
                "TANH",
                m::tanh,
                fastmaths::tanh,
                Float::tanh_round,
                Odd,
                |x| ax(x) >= T12 && x.abs() <= 10.0
            ),
            f!(
                "asinh",
                "ASINH",
                m::asinh,
                fastmaths::asinh,
                Float::asinh_round,
                Odd,
                |x| ax(x) >= T12 && x.is_finite()
            ),
            f!(
                "acosh",
                "ACOSH",
                m::acosh,
                fastmaths::acosh,
                Float::acosh_round,
                None,
                |x| x > 1.0 && x.is_finite()
            ),
            f!(
                "atanh",
                "ATANH",
                m::atanh,
                fastmaths::atanh,
                Float::atanh_round,
                Odd,
                |x| ax(x) >= T12 && x.abs() < 1.0
            ),
            f!(
                "erf",
                "ERF",
                m::erf,
                fastmaths::erf,
                Float::erf_round,
                Odd,
                |x| ax(x) != 0 && x.abs() < 4.0
            ),
            f!(
                "erfc",
                "ERFC",
                m::erfc,
                fastmaths::erfc,
                Float::erfc_round,
                None,
                |x| ax(x) >= 0x3280_0000 && x > -4.0 && x <= 11.0
            ),
            f!(
                "tgamma",
                "TGAMMA",
                m::tgamma,
                fastmaths::tgamma,
                Float::gamma_round,
                None,
                |x| x != 0.0 && x <= 36.0 && (x > 0.0 || (x >= -42.0 && !is_int(x)))
            ),
            f!(
                "lgamma",
                "LGAMMA",
                lgamma32,
                lgamma64,
                |f, r| f.ln_abs_gamma_round(r).1,
                None,
                |x| x.is_finite() && x != 0.0 && x != 1.0 && x != 2.0 && !(x < 0.0 && is_int(x))
            ),
            f!(
                "j0",
                "J0",
                m::j0,
                fastmaths::j0,
                Float::j0_round,
                Even,
                |x| ax(x) >= 0x3900_0000 && x.is_finite()
            ),
            f!(
                "j1",
                "J1",
                m::j1,
                fastmaths::j1,
                Float::j1_round,
                Odd,
                |x| ax(x) >= 0x3900_0000 && x.is_finite()
            ),
            f!(
                "y0",
                "Y0",
                m::y0,
                fastmaths::y0,
                Float::y0_round,
                None,
                |x| x > 0.0 && x.is_finite()
            ),
            f!(
                "y1",
                "Y1",
                m::y1,
                fastmaths::y1,
                Float::y1_round,
                None,
                |x| x > 0.0 && x.is_finite()
            ),
            f!(
                "sincos.0",
                "",
                sincos_sin,
                fastmaths::sin,
                Float::sin_round,
                Odd,
                |x| ax(x) >= T12 && x.is_finite()
            ),
            f!(
                "sincos.1",
                "",
                sincos_cos,
                fastmaths::cos,
                Float::cos_round,
                Even,
                |x| ax(x) >= T12 && x.is_finite()
            ),
            f!(
                "cbrt",
                "",
                m::cbrt,
                fastmaths::cbrt,
                Float::cbrt_round,
                Odd,
                |x| x != 0.0 && x.is_finite()
            ),
        ]
    }

    fn selected() -> Vec<Func> {
        let all = funcs();
        let Ok(only) = std::env::var("FASTMATHS_F32_FUNCS") else {
            return all;
        };
        // A name that matches nothing would otherwise pass without having
        // checked anything.
        for name in only.split(',') {
            assert!(
                all.iter().any(|f| f.name == name),
                "FASTMATHS_F32_FUNCS: no function named {name:?}"
            );
        }
        all.into_iter()
            .filter(|f| only.split(',').any(|n| n == f.name))
            .collect()
    }

    /// The exact value at enough precision, nudged toward the exact value
    /// when inexact so that rounding it to any format is correct.
    fn exact(x: f32, op: MpfrOp) -> (Float, bool) {
        let mut v = Float::with_val(320, x);
        let dir = op(&mut v, Round::Nearest);
        if dir != Ordering::Equal {
            v.set_prec(322);
            if dir == Ordering::Less {
                v.next_up();
            } else {
                v.next_down();
            }
        }
        (v, dir == Ordering::Equal)
    }

    /// Round-to-odd binary64 value of an inexact `v` (exact `v` as is).
    fn round_to_odd(v: &Float, is_exact: bool) -> f64 {
        let z = v.to_f64_round(Round::Zero);
        if is_exact || z.to_bits() & 1 == 1 {
            return z;
        }
        f64::from_bits(z.to_bits() + 1)
    }

    fn parallel(range: std::ops::Range<u64>, body: impl Fn(std::ops::Range<u64>) + Sync) {
        let threads = std::thread::available_parallelism().map_or(8, |n| n.get()) as u64;
        let chunk = (range.end - range.start).div_ceil(threads * 16).max(1);
        let next = AtomicU64::new(range.start);
        std::thread::scope(|s| {
            for _ in 0..threads {
                s.spawn(|| {
                    loop {
                        let start = next.fetch_add(chunk, AtomicOrdering::Relaxed);
                        if start >= range.end {
                            break;
                        }
                        body(start..(start + chunk).min(range.end));
                    }
                });
            }
        });
    }

    const MODES: [(i32, Round, &str); 4] = [
        (FE_TONEAREST, Round::Nearest, "RN"),
        (FE_DOWNWARD, Round::Down, "RD"),
        (FE_UPWARD, Round::Up, "RU"),
        (FE_TOWARDZERO, Round::Zero, "RZ"),
    ];

    #[test]
    #[ignore]
    fn exhaustive_f32_all_modes() {
        let full = std::env::var("FASTMATHS_F32_FULL_MPFR").is_ok();
        let mut failures = 0u64;
        for func in selected() {
            let t0 = std::time::Instant::now();
            let bad = AtomicU64::new(0);
            let checked = AtomicU64::new(0);
            let sampled_out = AtomicU64::new(0);
            let report = Mutex::new(String::new());
            parallel(0..1u64 << 32, |chunk| {
                for (mode, round, mname) in MODES {
                    with_rounding_mode(mode, || {
                        let mut mpfr_checks = 0u64;
                        let mut skipped = 0u64;
                        for bits in chunk.clone() {
                            let x = f32::from_bits(bits as u32);
                            // Flags are compared on every 61st input and on
                            // every MPFR-checked input (reading and writing
                            // the status register dominates the cost).
                            let with_flags = bits % 61 == 0;
                            let (got, gflags) = if with_flags {
                                flagged(|| (func.f32)(black_box(x)))
                            } else {
                                ((func.f32)(black_box(x)), 0)
                            };
                            let ((r64, r), rflags) = if with_flags {
                                flagged(|| {
                                    let v = (func.f64)(black_box(x as f64));
                                    (v, v as f32)
                                })
                            } else {
                                let v = (func.f64)(black_box(x as f64));
                                ((v, v as f32), 0)
                            };
                            // Verdict from MPFR: bit-exact result, INEXACT
                            // exactly when inexact, UNDERFLOW for an inexact
                            // subnormal result. sin/cos/tan(|x| < 2^-12) in
                            // round-to-nearest return x (or 1) like glibc's
                            // sinf/cosf/tanf: no INEXACT.
                            let mut mpfr_verdict = || {
                                mpfr_checks += 1;
                                let (v, is_exact) = exact(x, func.mpfr);
                                let want = v.to_f32_round(round);
                                let (_, fl) = flagged(|| (func.f32)(black_box(x)));
                                let representable = is_exact && v == want;
                                let mut r24 = Float::new(24);
                                r24.assign_round(&v, round);
                                let finite_overflow = v.is_finite()
                                    && *r24.as_abs() >= f64::from_bits(0x47f0_0000_0000_0000);
                                let glibc_tiny = matches!(
                                    func.name,
                                    "sin" | "cos" | "tan" | "sincos.0" | "sincos.1"
                                ) && (x.to_bits() & 0x7fff_ffff) < 0x3980_0000
                                    && mode == FE_TONEAREST;
                                let subnormal = want != 0.0 && want.abs() < f32::MIN_POSITIVE;
                                // Nothing spurious: UNDERFLOW only for an
                                // inexact result below the least normal
                                // (before rounding, which covers both
                                // tininess rules), OVERFLOW only on
                                // overflow, DIVBYZERO only at a pole and
                                // INVALID only with a NaN result.
                                let tiny = !v.is_zero() && *v.as_abs() < f32::MIN_POSITIVE;
                                let pole = v.is_infinite() && x.is_finite();
                                let underflow_zero = !v.is_zero() && want == 0.0;
                                let mut allowed = 0;
                                if !representable {
                                    allowed |= INEXACT;
                                    if tiny {
                                        allowed |= UNDERFLOW;
                                    }
                                }
                                if finite_overflow {
                                    allowed |= OVERFLOW | INEXACT;
                                }
                                if pole {
                                    allowed |= DIVBYZERO;
                                }
                                if want.is_nan() {
                                    allowed |= INVALID;
                                }
                                // The cosine half of sincos also carries the
                                // sine's UNDERFLOW, where that is tiny.
                                if func.name.starts_with("sincos")
                                    && x != 0.0
                                    && x.abs() <= f32::MIN_POSITIVE
                                {
                                    allowed |= UNDERFLOW;
                                }
                                let nan_flags_ok = !want.is_nan()
                                    || if x.is_nan() {
                                        let snan = (x.to_bits() & 0x0040_0000) == 0;
                                        (fl & INVALID != 0) == snan
                                    } else {
                                        fl & INVALID != 0
                                    };
                                (got.to_bits() == want.to_bits() || (got.is_nan() && want.is_nan()))
                                    && nan_flags_ok
                                    && (want.is_nan()
                                        || finite_overflow
                                        || glibc_tiny
                                        || ((fl & INEXACT != 0) == !representable))
                                    && (!finite_overflow
                                        || fl & (OVERFLOW | INEXACT) == (OVERFLOW | INEXACT))
                                    && (!pole || fl & DIVBYZERO != 0)
                                    && ((!subnormal && !underflow_zero)
                                        || representable
                                        || fl & UNDERFLOW != 0)
                                    && fl & !allowed == 0
                            };
                            // Inputs outside the table domain take analytic
                            // special-case paths (e.g. 1 + x for tiny x, next
                            // to the boundary 1 by construction): MPFR checks a
                            // 1/4099 sample, the rest are compared with the
                            // narrowed f64 result and go to MPFR on any
                            // difference (which is then not counted as an f32
                            // error when MPFR agrees with the f32 result).
                            let special = !(func.domain)(x) && bits % 4099 != 0;
                            let near = near_boundary(r64, 16);
                            let ok = if !full && (special || !near) && !r64.is_nan() {
                                if special && near {
                                    skipped += 1;
                                }
                                (got.to_bits() == r.to_bits() && gflags == rflags) || mpfr_verdict()
                            } else if r64.is_nan() && got.is_nan() {
                                !with_flags || gflags == rflags
                            } else {
                                mpfr_verdict()
                            };
                            let sign_ok = if func.name == "lgamma" && mode == FE_TONEAREST {
                                m::lgamma_r(black_box(x)).1
                                    == fastmaths::lgamma_r(black_box(x as f64)).1
                            } else {
                                true
                            };
                            if !ok || !sign_ok {
                                let n = bad.fetch_add(1, AtomicOrdering::Relaxed);
                                if n < 20 {
                                    let (v, _) = exact(x, func.mpfr);
                                    let _ = writeln!(
                                        report.lock().unwrap(),
                                        "  {}({x:e} / {bits:#010x}) {mname}: got {got:e} [{:#010x}] flags {gflags:#x}; f64 {r:e} flags {rflags:#x}; want {:e}",
                                        func.name,
                                        got.to_bits(),
                                        v.to_f32_round(round)
                                    );
                                }
                            }
                        }
                        checked.fetch_add(mpfr_checks, AtomicOrdering::Relaxed);
                        sampled_out.fetch_add(skipped, AtomicOrdering::Relaxed);
                    });
                }
            });
            let b = bad.load(AtomicOrdering::Relaxed);
            failures += b;
            print!("{}", report.lock().unwrap());
            println!(
                "{}: {} mismatches over 2^32 inputs x 4 modes ({} MPFR checks, {} special-path inputs compared with f64 only, {:.0?})",
                func.name,
                b,
                checked.load(AtomicOrdering::Relaxed),
                sampled_out.load(AtomicOrdering::Relaxed),
                t0.elapsed()
            );
        }
        assert_eq!(failures, 0);
    }

    /// Regenerate `src/math/f32/hard_cases.rs`: for every input reaching a
    /// table lookup whose exact result is inexact and within 4 binary64 ulps
    /// of an `f32` rounding boundary, store its round-to-odd binary64 value.
    #[test]
    #[ignore]
    fn generate_f32_hard_cases() {
        let mut out = String::from(
            "//! Generated by `tests/exhaustive_f32.rs` (`generate_f32_hard_cases`,\n\
             //! see `scripts/generate_f32_hard_cases.sh`); do not edit.\n\
             //!\n\
             //! Inputs whose exact result is inexact and lies within 4 binary64 ulps\n\
             //! of an `f32` rounding boundary, with its round-to-odd binary64 value.\n\n\
             use super::utils::{HardCases, Symmetry};\n",
        );
        for func in funcs() {
            if func.table.is_empty() {
                continue;
            }
            let t0 = std::time::Instant::now();
            let cands = Mutex::new(Vec::new());
            let end = if func.sym == Sym::None {
                1u64 << 32
            } else {
                1u64 << 31
            };
            parallel(0..end, |chunk| {
                let mut local = Vec::new();
                for bits in chunk {
                    let x = f32::from_bits(bits as u32);
                    if !(func.domain)(x) {
                        continue;
                    }
                    let r = (func.f64)(x as f64);
                    if near_boundary(r, 12) {
                        local.push(bits as u32);
                    }
                }
                cands.lock().unwrap().extend(local);
            });
            let mut cands = cands.into_inner().unwrap();
            cands.sort_unstable();
            let entries = Mutex::new(Vec::new());
            let n = cands.len() as u64;
            parallel(0..n, |chunk| {
                let mut local = Vec::new();
                for i in chunk {
                    let bits = cands[i as usize];
                    let (v, is_exact) = exact(f32::from_bits(bits), func.mpfr);
                    if is_exact {
                        continue;
                    }
                    let ro = round_to_odd(&v, false);
                    if near_boundary(ro, 4) {
                        local.push((bits, ro.to_bits()));
                    }
                }
                entries.lock().unwrap().extend(local);
            });
            let mut entries = entries.into_inner().unwrap();
            entries.sort_unstable();
            println!(
                "{}: {} candidates, {} hard cases ({:.0?})",
                func.name,
                cands.len(),
                entries.len(),
                t0.elapsed()
            );
            let sym = match func.sym {
                Sym::None => "None",
                Sym::Odd => "Odd",
                Sym::Even => "Even",
            };
            let _ = write!(
                out,
                "\n/// `{}` ({} entries).\n#[rustfmt::skip]\npub(super) static {}: HardCases = HardCases {{\n    symmetry: Symmetry::{sym},\n    keys: &[",
                func.name,
                entries.len(),
                func.table
            );
            for (i, (k, _)) in entries.iter().enumerate() {
                let sep = if i % 6 == 0 { "\n        " } else { " " };
                let _ = write!(out, "{sep}0x{k:08x},");
            }
            out.push_str("\n    ],\n    values: &[");
            for (i, (_, v)) in entries.iter().enumerate() {
                let sep = if i % 3 == 0 { "\n        " } else { " " };
                let _ = write!(out, "{sep}0x{v:016x},");
            }
            out.push_str("\n    ],\n};\n");
        }
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/src/math/f32/hard_cases.rs");
        std::fs::write(path, out).unwrap();
        println!("wrote {path}");
    }
}
