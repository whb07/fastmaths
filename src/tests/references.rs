//! MPFR, system libm, and exact bit-level reference implementations for tests.
use super::*;
#[cfg(feature = "mpfr")]
use rug::ops::PowAssignRound;

#[cfg(feature = "mpfr")]
macro_rules! mpfr_unary_refs {
    ($($name:ident => $method:path),* $(,)?) => {
        $(
            pub(super) fn $name(x: f64) -> Reference {
                Reference::unary(x, $method)
            }
        )*
    };
}

#[cfg(feature = "mpfr")]
macro_rules! mpfr_binary_refs {
    ($($name:ident => $method:ident),* $(,)?) => {
        $(
            pub(super) fn $name(x: f64, y: f64) -> Reference {
                Reference::binary(x, y, |a, b, round| a.$method(b, round))
            }
        )*
    };
}

#[cfg(feature = "mpfr")]
macro_rules! mpfr_round_f64_refs {
    ($($name:ident => $method:ident),* $(,)?) => {
        $(
            pub(super) fn $name(x: f64) -> f64 {
                let mut v = Float::with_val(MPFR_PREC, x);
                v.$method();
                v.to_f64()
            }
        )*
    };
}

macro_rules! dual_ref {
    ($(
        $name:ident($($arg:ident : $ty:ty),+) -> $ret:ty {
            mpfr: $mpfr:expr,
            fallback: $fallback:expr $(,)?
        }
    )*) => {
        $(
            #[cfg(feature = "mpfr")]
            pub(super) fn $name($($arg: $ty),+) -> $ret {
                $mpfr
            }

            #[cfg(not(feature = "mpfr"))]
            pub(super) fn $name($($arg: $ty),+) -> $ret {
                $fallback
            }
        )*
    };
}

#[cfg(feature = "mpfr")]
macro_rules! mpfr_only_refs {
    ($($name:ident => $target:ident),* $(,)?) => {
        $(
            pub(super) fn $name(x: f64) -> ApproxRef {
                $target(x)
            }
        )*
    };
}

#[cfg(feature = "mpfr")]
mpfr_unary_refs! {
    mpfr_exp => Float::exp_round,
    mpfr_exp2 => Float::exp2_round,
    mpfr_expm1 => Float::exp_m1_round,
    mpfr_exp10 => Float::exp10_round,
    mpfr_ln => Float::ln_round,
    mpfr_log2 => Float::log2_round,
    mpfr_log10 => Float::log10_round,
    mpfr_log1p => Float::ln_1p_round,
    mpfr_sin => Float::sin_round,
    mpfr_cos => Float::cos_round,
    mpfr_tan => Float::tan_round,
    mpfr_asin => Float::asin_round,
    mpfr_acos => Float::acos_round,
    mpfr_atan => Float::atan_round,
    mpfr_sqrt => Float::sqrt_round,
    mpfr_cbrt => Float::cbrt_round,
    mpfr_sinh => Float::sinh_round,
    mpfr_cosh => Float::cosh_round,
    mpfr_tanh => Float::tanh_round,
    mpfr_asinh => Float::asinh_round,
    mpfr_acosh => Float::acosh_round,
    mpfr_atanh => Float::atanh_round,
    mpfr_erf => Float::erf_round,
    mpfr_erfc => Float::erfc_round,
    mpfr_tgamma => Float::gamma_round,
    mpfr_j0 => Float::j0_round,
    mpfr_j1 => Float::j1_round,
    mpfr_y0 => Float::y0_round,
    mpfr_y1 => Float::y1_round,
}

#[cfg(feature = "mpfr")]
pub(super) fn mpfr_jn(n: i32, x: f64) -> Reference {
    Reference::unary(x, |f, r| f.jn_round(n, r))
}

#[cfg(feature = "mpfr")]
pub(super) fn mpfr_yn(n: i32, x: f64) -> Reference {
    Reference::unary(x, |f, r| f.yn_round(n, r))
}

#[cfg(feature = "mpfr")]
mpfr_binary_refs! {
    mpfr_atan2 => atan2_round,
    mpfr_hypot => hypot_round,
    mpfr_pow => pow_assign_round,
}

#[cfg(feature = "mpfr")]
mpfr_round_f64_refs! {
    mpfr_floor_f64 => floor_mut,
    mpfr_ceil_f64 => ceil_mut,
    mpfr_trunc_f64 => trunc_mut,
    mpfr_round_f64 => round_mut,
    mpfr_rint_f64 => round_even_mut,
}

#[cfg(feature = "mpfr")]
pub(super) fn mpfr_trig(name: &str, x: f64) -> Reference {
    match name {
        "sin" | "sincos.sin" => mpfr_sin(x),
        "cos" | "sincos.cos" => mpfr_cos(x),
        "tan" => mpfr_tan(x),
        _ => panic!("no trig function {name}"),
    }
}

#[cfg(feature = "mpfr")]
pub(super) fn mpfr_fma_f64(x: f64, y: f64, z: f64) -> f64 {
    // The lowest possible product bit is 2^-2148 and the largest
    // product is below 2^2048. This holds the exact finite sum.
    let mut a = Float::with_val(4200, x);
    let b = Float::with_val(MPFR_PREC, y);
    let c = Float::with_val(MPFR_PREC, z);
    a.mul_add_mut(&b, &c);
    a.to_f64()
}

#[cfg(feature = "mpfr")]
pub(super) fn mpfr_frexp_f64(x: f64) -> (f64, i32) {
    let mut v = Float::with_val(MPFR_PREC, x);
    let exp = v.frexp_mut();
    (v.to_f64(), exp)
}

#[cfg(feature = "mpfr")]
pub(super) fn mpfr_ldexp_f64(x: f64, n: i32) -> f64 {
    let v = Float::with_val(MPFR_PREC, x);
    v.as_shl(n).to_f64()
}

#[cfg(feature = "mpfr")]
pub(super) fn mpfr_scalbln_f64(x: f64, n: i64) -> f64 {
    if !x.is_finite() || x == 0.0 {
        return x + x;
    }
    if n > i32::MAX as i64 {
        return if x.is_sign_negative() {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        };
    }
    if n < i32::MIN as i64 {
        return 0.0_f64.copysign(x);
    }
    mpfr_ldexp_f64(x, n as i32)
}

#[cfg(feature = "mpfr")]
pub(super) fn mpfr_lgamma_r(x: f64) -> (Reference, i32) {
    let mut value = Float::with_val(MPFR_PREC, x);
    let (sign, direction) = value.ln_abs_gamma_round(Round::Nearest);
    let signgam = if sign == core::cmp::Ordering::Less {
        -1
    } else {
        1
    };
    (Reference::new(value, direction), signgam)
}

#[cfg(feature = "mpfr")]
pub(super) fn mpfr_lgamma(x: f64) -> Reference {
    mpfr_lgamma_r(x).0
}

#[cfg(feature = "mpfr")]
pub(super) fn mpfr_logb_f64(x: f64) -> f64 {
    if x == 0.0 {
        return f64::NEG_INFINITY;
    }
    if x.is_infinite() {
        return f64::INFINITY;
    }
    if x.is_nan() {
        return f64::NAN;
    }
    let v = Float::with_val(MPFR_PREC, x);
    let Some((int, exp)) = v.to_integer_exp() else {
        return f64::NAN;
    };
    if int == 0 {
        return f64::NEG_INFINITY;
    }
    let bits = int.significant_bits() as i32;
    (exp + bits - 1) as f64
}

#[cfg(feature = "mpfr")]
pub(super) fn mpfr_ilogb_i32(x: f64) -> i32 {
    // Special values follow glibc's target-specific FP_ILOGB0/FP_ILOGBNAN.
    #[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
    let (ilogb0, ilogbnan) = (i32::MIN, i32::MIN);
    #[cfg(not(any(target_arch = "x86_64", target_arch = "x86")))]
    let (ilogb0, ilogbnan) = (-i32::MAX, i32::MAX);
    if x == 0.0 {
        return ilogb0;
    }
    if x.is_nan() {
        return ilogbnan;
    }
    if x.is_infinite() {
        return i32::MAX;
    }
    let v = Float::with_val(MPFR_PREC, x);
    let Some((int, exp)) = v.to_integer_exp() else {
        return i32::MAX;
    };
    if int == 0 {
        return i32::MIN;
    }
    let bits = int.significant_bits() as i32;
    exp + bits - 1
}

#[cfg(feature = "mpfr")]
pub(super) fn mpfr_modf_f64(x: f64) -> (f64, f64) {
    let mut v = Float::with_val(MPFR_PREC, x);
    let mut fract = Float::new(MPFR_PREC);
    v.trunc_fract_mut(&mut fract);
    (fract.to_f64(), v.to_f64())
}

#[cfg(feature = "mpfr")]
pub(super) fn mpfr_fmod_f64(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() || y == 0.0 || x.is_infinite() {
        return f64::NAN;
    }
    let mut vx = Float::with_val(MPFR_PREC, x);
    let vy = Float::with_val(MPFR_PREC, y);
    vx %= vy;
    vx.to_f64()
}

#[cfg(feature = "mpfr")]
pub(super) fn mpfr_remainder_f64(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() || y == 0.0 || x.is_infinite() {
        return f64::NAN;
    }
    let mut vx = Float::with_val(MPFR_PREC, x);
    let vy = Float::with_val(MPFR_PREC, y);
    vx.remainder_mut(&vy);
    vx.to_f64()
}

// ---- non-MPFR references from the system libm ----

/// glibc, loaded with dlopen so that a libm function the Rust toolchain
/// bundles cannot stand in for it.
#[cfg(all(
    not(feature = "mpfr"),
    not(any(target_family = "wasm", target_os = "macos"))
))]
mod system_libm {
    use libloading::Library;
    use std::sync::OnceLock;

    fn library() -> Option<&'static Library> {
        static LIB: OnceLock<Option<Library>> = OnceLock::new();
        LIB.get_or_init(|| {
            if let Ok(path) = std::env::var("FASTMATHS_GLIBC_LIBM") {
                if let Ok(lib) = unsafe { Library::new(&path) } {
                    return Some(lib);
                }
            }
            let candidates = [
                "/lib/x86_64-linux-gnu/libm.so.6",
                "/usr/lib/x86_64-linux-gnu/libm.so.6",
                "/lib/aarch64-linux-gnu/libm.so.6",
                "/usr/lib/aarch64-linux-gnu/libm.so.6",
                "libm.so.6",
            ];
            candidates
                .into_iter()
                .find_map(|path| unsafe { Library::new(path) }.ok())
        })
        .as_ref()
    }

    fn sym<T: Copy>(name: &'static [u8]) -> Option<T> {
        unsafe { library()?.get::<T>(name).ok().map(|s| *s) }
    }

    pub(super) fn sym_f64(name: &'static [u8]) -> Option<unsafe extern "C" fn(f64) -> f64> {
        sym(name)
    }

    pub(super) fn sym_f64_f64(
        name: &'static [u8],
    ) -> Option<unsafe extern "C" fn(f64, f64) -> f64> {
        sym(name)
    }

    pub(super) fn sym_i64(name: &'static [u8]) -> Option<unsafe extern "C" fn(f64) -> i64> {
        sym(name)
    }
}

/// wasi-libc (musl) on wasm and libSystem on macOS, linked directly. Rust
/// std's own asinh/acosh/atanh are too inaccurate near the domain edges to be
/// references.
#[cfg(all(
    not(feature = "mpfr"),
    any(target_family = "wasm", target_os = "macos")
))]
mod system_libm {
    unsafe extern "C" {
        fn rint(x: f64) -> f64;
        fn nearbyint(x: f64) -> f64;
        fn tanh(x: f64) -> f64;
        fn asinh(x: f64) -> f64;
        fn acosh(x: f64) -> f64;
        fn atanh(x: f64) -> f64;
        fn remainder(x: f64, y: f64) -> f64;
    }

    pub(super) fn sym_f64(name: &'static [u8]) -> Option<unsafe extern "C" fn(f64) -> f64> {
        match name {
            b"rint" => Some(rint),
            b"nearbyint" => Some(nearbyint),
            b"tanh" => Some(tanh),
            b"asinh" => Some(asinh),
            b"acosh" => Some(acosh),
            b"atanh" => Some(atanh),
            _ => None,
        }
    }

    pub(super) fn sym_f64_f64(
        name: &'static [u8],
    ) -> Option<unsafe extern "C" fn(f64, f64) -> f64> {
        (name == b"remainder").then_some(remainder as _)
    }

    // musl's and libSystem's lrint family return other out-of-range values
    // than glibc's (which fastmaths follows): the std-based references
    // encode glibc's.
    pub(super) fn sym_i64(_: &'static [u8]) -> Option<unsafe extern "C" fn(f64) -> i64> {
        None
    }
}

#[cfg(not(feature = "mpfr"))]
fn libm_or_fallback_f64(sym: &'static [u8], x: f64, fallback: fn(f64) -> f64) -> f64 {
    if let Some(f) = system_libm::sym_f64(sym) {
        // Safety: symbol is loaded from libm with correct signature.
        return unsafe { f(x) };
    }
    fallback(x)
}

#[cfg(not(feature = "mpfr"))]
fn libm_or_fallback_i64(sym: &'static [u8], x: f64, fallback: fn(f64) -> i64) -> i64 {
    if let Some(f) = system_libm::sym_i64(sym) {
        // Safety: symbol is loaded from libm with correct signature.
        return unsafe { f(x) };
    }
    fallback(x)
}

// ---- exact bit-level references ----
//
// Independent of fastmaths and of MPFR: the references for the exact
// functions without the mpfr feature (exact_bit_references_match_mpfr checks
// them against MPFR with it).

/// The i64 that glibc's lrint/lround family return for an integral `x`:
/// out of range (|x| >= 2^63 but x = -2^63, NaN, inf) Arm saturates
/// (NaN gives 0) and x86 gives the "integer indefinite" i64::MIN.
/// (`i64::MAX as f64` is 2^63 itself, which is out of range.)
pub(super) fn clamp_f64_to_i64(x: f64) -> i64 {
    #[cfg(any(target_arch = "aarch64", target_arch = "arm"))]
    {
        if x.is_nan() {
            return 0;
        }
        if x.is_infinite() {
            return if x.is_sign_negative() {
                i64::MIN
            } else {
                i64::MAX
            };
        }
        if x >= i64::MAX as f64 {
            return i64::MAX;
        }
        if x < i64::MIN as f64 {
            return i64::MIN;
        }
        x as i64
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "arm")))]
    {
        if !x.is_finite() {
            return i64::MIN;
        }
        if x >= i64::MAX as f64 || x < i64::MIN as f64 {
            i64::MIN
        } else {
            x as i64
        }
    }
}

/// nextafter by bit stepping (exact; no MPFR needed).
pub(super) fn nextafter_bits(x: f64, y: f64) -> f64 {
    const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;
    if x.is_nan() || y.is_nan() {
        return f64::NAN;
    }
    if x == y {
        return y;
    }
    if x == 0.0 {
        let sign = y.to_bits() & SIGN_MASK;
        return f64::from_bits(sign | 1);
    }
    let mut ux = x.to_bits();
    let sx = ux & SIGN_MASK;
    if x > y {
        if sx == 0 {
            ux -= 1;
        } else {
            ux += 1;
        }
    } else if sx == 0 {
        ux += 1;
    } else {
        ux -= 1;
    }
    f64::from_bits(ux)
}

/// 2^e exactly, for e in [-1074, 1023].
pub(super) fn pow2(e: i32) -> f64 {
    assert!((-1074..=1023).contains(&e), "pow2({e})");
    if e >= -1022 {
        f64::from_bits(((e + 1023) as u64) << 52)
    } else {
        f64::from_bits(1u64 << (e + 1074))
    }
}

/// frexp by bit manipulation: x = m 2^e with |m| in [0.5, 1).
pub(super) fn frexp_bits(x: f64) -> (f64, i32) {
    if x == 0.0 || !x.is_finite() {
        return (x, 0);
    }
    let (y, adj) = if x.is_subnormal() {
        (x * pow2(54), -54)
    } else {
        (x, 0)
    };
    let b = y.to_bits();
    let e = ((b >> 52) & 0x7ff) as i32 - 1022;
    (
        f64::from_bits((b & !(0x7ffu64 << 52)) | (1022u64 << 52)),
        e + adj,
    )
}

/// x 2^n with one rounding (in the current rounding mode): the exact
/// powers of two are applied first, the final product rounds once.
pub(super) fn ldexp_bits(x: f64, n: i64) -> f64 {
    if x == 0.0 || !x.is_finite() {
        return x;
    }
    let (m, e) = frexp_bits(x);
    // x 2^n = y 2^k with |y| in [1, 2). Beyond these bounds every value
    // rounds like the bound in every mode (overflow, or below half the
    // smallest subnormal).
    let y = m * 2.0;
    let k = (i64::from(e) - 1).saturating_add(n).clamp(-1200, 2000) as i32;
    if k > 1023 {
        y * pow2(1023) * pow2(k - 1023)
    } else if k >= -1022 {
        y * pow2(k)
    } else {
        y * pow2(k + 1074) * pow2(-1074)
    }
}

pub(super) fn logb_bits(x: f64) -> f64 {
    if x.is_nan() {
        return x;
    }
    if x == 0.0 {
        return f64::NEG_INFINITY;
    }
    if x.is_infinite() {
        return f64::INFINITY;
    }
    f64::from(frexp_bits(x).1 - 1)
}

pub(super) fn ilogb_bits(x: f64) -> i32 {
    // glibc's FP_ILOGB0 / FP_ILOGBNAN are target-specific.
    #[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
    let (ilogb0, ilogbnan) = (i32::MIN, i32::MIN);
    #[cfg(not(any(target_arch = "x86_64", target_arch = "x86")))]
    let (ilogb0, ilogbnan) = (-i32::MAX, i32::MAX);
    if x.is_nan() {
        return ilogbnan;
    }
    if x == 0.0 {
        return ilogb0;
    }
    if x.is_infinite() {
        return i32::MAX;
    }
    frexp_bits(x).1 - 1
}

/// (fractional, integral) parts; the fraction has x's sign.
pub(super) fn modf_bits(x: f64) -> (f64, f64) {
    if x.is_nan() {
        return (x, x);
    }
    if x.is_infinite() {
        return (0.0f64.copysign(x), x);
    }
    let int = x.trunc();
    ((x - int).copysign(x), int)
}

/// glibc's remquo quotient bits: sign(x/y) ((trunc(|x/y|) mod 8) + 1 if
/// rounding the quotient to nearest (ties to even) went up), so 8 rather
/// than 0 when the rounded quotient is a nonzero multiple of 8 reached by
/// rounding up, matching glibc's remquo convention.
fn remquo_quo(trunc_mod8: u32, rounded_up: bool, x: f64, y: f64) -> i32 {
    let q = trunc_mod8 as i32 + i32::from(rounded_up);
    if x.is_sign_negative() != y.is_sign_negative() {
        -q
    } else {
        q
    }
}

/// remquo by long division of the significands (exact).
pub(super) fn remquo_bits(x: f64, y: f64) -> (f64, i32) {
    if x.is_nan() || y.is_nan() || y == 0.0 || x.is_infinite() {
        return (f64::NAN, 0);
    }
    if y.is_infinite() {
        return (x, 0);
    }
    // |v| = m 2^e with integer m < 2^53.
    let sig_exp = |v: f64| {
        let b = v.to_bits() & !(1u64 << 63);
        let (e, m) = ((b >> 52) as i32, b & ((1u64 << 52) - 1));
        if e == 0 {
            (m, -1074)
        } else {
            (m | (1u64 << 52), e - 1075)
        }
    };
    let ((mx, ex), (my, ey)) = (sig_exp(x), sig_exp(y));
    // Truncated quotient (mod 16) and remainder r, both in units of
    // 2^unit; dy is |y| in those units.
    let (q, r, unit, dy) = if ex >= ey {
        let (mut q, mut r) = ((mx / my) & 0xf, u128::from(mx % my));
        for _ in 0..ex - ey {
            r <<= 1;
            q = (q << 1) & 0xf;
            if r >= u128::from(my) {
                r -= u128::from(my);
                q |= 1;
            }
        }
        (q, r, ey, u128::from(my))
    } else {
        // |x| < |y|; beyond a 70-bit gap 2|x| < |y| certainly.
        let s = (ey - ex) as u32;
        let dy = if s <= 70 {
            u128::from(my) << s
        } else {
            u128::MAX
        };
        (0, u128::from(mx), ex, dy)
    };
    let up = 2 * r > dy || (2 * r == dy && q & 1 == 1);
    let mag = if up { dy - r } else { r };
    // mag < 2^53, and mag 2^unit is representable: exact.
    let mut rem = ldexp_bits(mag as f64, i64::from(unit));
    if up {
        rem = -rem;
    }
    if x.is_sign_negative() {
        rem = -rem;
    }
    if rem == 0.0 {
        rem = 0.0f64.copysign(x);
    }
    (rem, remquo_quo(q as u32 & 7, up, x, y))
}

fn is_snan(x: f64) -> bool {
    x.is_nan() && x.to_bits() & 0x0008_0000_0000_0000 == 0
}

// ---- paired MPFR / fallback reference wrappers ----

dual_ref! {
    // MPFR is correctly rounded for any argument (its own argument
    // reduction), so it is the reference at every magnitude.
    ln_reference(x: f64) -> ApproxRef { mpfr: mpfr_ln(x), fallback: x.ln() }
    exp2_reference(x: f64) -> ApproxRef { mpfr: mpfr_exp2(x), fallback: x.exp2() }
    expm1_reference(x: f64) -> ApproxRef { mpfr: mpfr_expm1(x), fallback: x.exp_m1() }
    exp10_reference(x: f64) -> ApproxRef { mpfr: mpfr_exp10(x), fallback: 10.0f64.powf(x) }
    log2_reference(x: f64) -> ApproxRef { mpfr: mpfr_log2(x), fallback: x.log2() }
    log1p_reference(x: f64) -> ApproxRef { mpfr: mpfr_log1p(x), fallback: x.ln_1p() }
    sin_reference(x: f64) -> ApproxRef { mpfr: mpfr_sin(x), fallback: x.sin() }
    cos_reference(x: f64) -> ApproxRef { mpfr: mpfr_cos(x), fallback: x.cos() }
    tan_reference(x: f64) -> ApproxRef { mpfr: mpfr_tan(x), fallback: x.tan() }
    asin_reference(x: f64) -> ApproxRef { mpfr: mpfr_asin(x), fallback: x.asin() }
    acos_reference(x: f64) -> ApproxRef { mpfr: mpfr_acos(x), fallback: x.acos() }
    atan_reference(x: f64) -> ApproxRef { mpfr: mpfr_atan(x), fallback: x.atan() }
    atan2_reference(y: f64, x: f64) -> ApproxRef { mpfr: mpfr_atan2(y, x), fallback: y.atan2(x) }
    cosh_reference(x: f64) -> ApproxRef { mpfr: mpfr_cosh(x), fallback: x.cosh() }
    tanh_reference(x: f64) -> ApproxRef {
        mpfr: mpfr_tanh(x),
        fallback: libm_or_fallback_f64(b"tanh", x, f64::tanh),
    }
    asinh_reference(x: f64) -> ApproxRef {
        mpfr: mpfr_asinh(x),
        fallback: libm_or_fallback_f64(b"asinh", x, f64::asinh),
    }
    acosh_reference(x: f64) -> ApproxRef {
        mpfr: mpfr_acosh(x),
        fallback: libm_or_fallback_f64(b"acosh", x, f64::acosh),
    }
    atanh_reference(x: f64) -> ApproxRef {
        mpfr: mpfr_atanh(x),
        fallback: libm_or_fallback_f64(b"atanh", x, f64::atanh),
    }
    hypot_reference(x: f64, y: f64) -> ApproxRef { mpfr: mpfr_hypot(x, y), fallback: x.hypot(y) }
    pow_reference(x: f64, y: f64) -> ApproxRef { mpfr: mpfr_pow(x, y), fallback: x.powf(y) }

    floor_reference(x: f64) -> f64 { mpfr: mpfr_floor_f64(x), fallback: x.floor() }
    ceil_reference(x: f64) -> f64 { mpfr: mpfr_ceil_f64(x), fallback: x.ceil() }
    trunc_reference(x: f64) -> f64 { mpfr: mpfr_trunc_f64(x), fallback: x.trunc() }
    round_reference(x: f64) -> f64 { mpfr: mpfr_round_f64(x), fallback: x.round() }
    rint_reference(x: f64) -> f64 {
        mpfr: mpfr_rint_f64(x),
        fallback: libm_or_fallback_f64(b"rint", x, f64::round_ties_even),
    }
    nearbyint_reference(x: f64) -> f64 {
        mpfr: mpfr_rint_f64(x),
        fallback: libm_or_fallback_f64(b"nearbyint", x, rint_reference),
    }
    lrint_reference(x: f64) -> i64 {
        mpfr: clamp_f64_to_i64(mpfr_rint_f64(x)),
        fallback: libm_or_fallback_i64(b"lrint", x, |v| clamp_f64_to_i64(v.round_ties_even())),
    }
    llrint_reference(x: f64) -> i64 {
        mpfr: lrint_reference(x),
        fallback: libm_or_fallback_i64(b"llrint", x, lrint_reference),
    }
    lround_reference(x: f64) -> i64 {
        mpfr: clamp_f64_to_i64(mpfr_round_f64(x)),
        fallback: libm_or_fallback_i64(b"lround", x, |v| clamp_f64_to_i64(v.round())),
    }
    llround_reference(x: f64) -> i64 {
        mpfr: lround_reference(x),
        fallback: libm_or_fallback_i64(b"llround", x, |v| clamp_f64_to_i64(v.round())),
    }
    fma_reference(x: f64, y: f64, z: f64) -> f64 {
        mpfr: mpfr_fma_f64(x, y, z),
        fallback: x.mul_add(y, z),
    }
    frexp_reference(x: f64) -> (f64, i32) { mpfr: mpfr_frexp_f64(x), fallback: frexp_bits(x) }
    ldexp_reference(x: f64, n: i32) -> f64 {
        mpfr: mpfr_ldexp_f64(x, n),
        fallback: ldexp_bits(x, i64::from(n)),
    }
    scalbn_reference(x: f64, n: i32) -> f64 {
        mpfr: mpfr_ldexp_f64(x, n),
        fallback: ldexp_bits(x, i64::from(n)),
    }
    scalbln_reference(x: f64, n: i64) -> f64 {
        mpfr: mpfr_scalbln_f64(x, n),
        fallback: ldexp_bits(x, n),
    }
    logb_reference(x: f64) -> f64 { mpfr: mpfr_logb_f64(x), fallback: logb_bits(x) }
    ilogb_reference(x: f64) -> i32 { mpfr: mpfr_ilogb_i32(x), fallback: ilogb_bits(x) }
    modf_reference(x: f64) -> (f64, f64) { mpfr: mpfr_modf_f64(x), fallback: modf_bits(x) }
    fmod_reference(x: f64, y: f64) -> f64 { mpfr: mpfr_fmod_f64(x, y), fallback: x % y }
    sqrt_reference(x: f64) -> f64 {
        mpfr: mpfr_sqrt(x).rounded(Round::Nearest),
        fallback: x.sqrt(),
    }
    cbrt_reference(x: f64) -> f64 {
        mpfr: mpfr_cbrt(x).rounded(Round::Nearest),
        fallback: x.cbrt(),
    }
}

#[cfg(feature = "mpfr")]
mpfr_only_refs! {
    erf_reference => mpfr_erf,
    erfc_reference => mpfr_erfc,
    lgamma_reference => mpfr_lgamma,
    tgamma_reference => mpfr_tgamma,
}

// ---- custom reference implementations ----

#[cfg(feature = "mpfr")]
pub(super) fn log10_reference(x: f64) -> ApproxRef {
    mpfr_log10(x)
}

#[cfg(not(feature = "mpfr"))]
pub(super) fn log10_reference(x: f64) -> f64 {
    if (0.5..=2.0).contains(&x) {
        // Some platform log10 implementations miss by more than one
        // step near 1. Use 2 * atanh((x - 1) / (x + 1)) / ln(10).
        const HI: f64 = f64::from_bits(0x3feb_cb7b_1526_e50e);
        const LO: f64 = f64::from_bits(0x3c79_5355_baaa_fad3);
        let n = x - 1.0;
        let d = x + 1.0;
        let dl = (x.max(1.0) - d) + x.min(1.0);
        let r = n / d;
        let rl = ((-r).mul_add(d, n) - r * dl) / d;
        let z = r * r;
        // |r| <= 1/3. The first omitted term is r^41 / 41.
        let mut s = 0.0;
        for k in (3..40).step_by(2).rev() {
            s = z.mul_add(s, 1.0 / f64::from(k));
        }
        let q = r * HI;
        let e = r.mul_add(HI, -q) + r * LO;
        return q + (e + (q * z * s + HI * (rl / (1.0 - z))));
    }
    x.log10()
}

#[cfg(feature = "mpfr")]
pub(super) fn sinh_reference(x: f64) -> ApproxRef {
    mpfr_sinh(x)
}

#[cfg(not(feature = "mpfr"))]
pub(super) fn sinh_reference(x: f64) -> f64 {
    let ax = x.abs();
    if (EXP_OVERFLOW..=SINH_OVERFLOW).contains(&ax) {
        // The platform sinh can miss by two steps here. Its reciprocal
        // exponential term is negligible, so use exp(710.125) / 2^1024
        // as a split constant and evaluate only the small displacement.
        const HI: f64 = f64::from_bits(0x3ff6_87d7_887e_aba6);
        const LO: f64 = f64::from_bits(0xbc76_1cef_c3f2_2196);
        const SCALE: f64 = f64::from_bits(0x7fe0_0000_0000_0000);
        let r = (ax - 710.125).exp_m1();
        let p = HI * r;
        let e = HI.mul_add(r, -p) + LO * (1.0 + r);
        let hi = HI + p;
        let lo = (HI - hi) + p;
        return ((hi + (lo + e)) * SCALE).copysign(x);
    }
    x.sinh()
}

#[cfg(feature = "mpfr")]
pub(super) fn remquo_reference(x: f64, y: f64) -> (f64, i32) {
    if x.is_nan() || y.is_nan() || y == 0.0 || x.is_infinite() {
        return (f64::NAN, 0);
    }
    if y.is_infinite() {
        // x - round(x / inf) * inf would be x - 0 * inf = NaN in MPFR.
        return (x, 0);
    }
    // Exact rational arithmetic, independent of the implementation: the
    // truncated quotient t = floor(|x| / |y|), rounded to nearest (ties
    // to even) to n, and the remainder x - sign(x/y) * n * y (exactly
    // representable, so to_f64 is exact). (MPFR at a fixed precision
    // cannot hold n exactly for huge |x/y|.)
    let ax = rug::Rational::from_f64(x.abs()).expect("finite");
    let ay = rug::Rational::from_f64(y.abs()).expect("finite");
    let q = rug::Rational::from(&ax / &ay);
    let (num, den) = q.into_numer_denom();
    let (mut n, rem) = num.div_rem_floor(den.clone());
    let trunc_mod8 = rug::Integer::from(&n % 8u32).to_u32().expect("< 8");
    let twice_rem = rug::Integer::from(&rem * 2u32);
    let up = twice_rem > den || (twice_rem == den && n.is_odd());
    if up {
        n += 1u32;
    }
    let mut r = ax - rug::Rational::from(&n * &ay);
    if x.is_sign_negative() {
        r = -r;
    }
    let r = if r == 0 {
        0.0f64.copysign(x)
    } else {
        r.to_f64()
    };
    (r, remquo_quo(trunc_mod8, up, x, y))
}

#[cfg(not(feature = "mpfr"))]
pub(super) fn remquo_reference(x: f64, y: f64) -> (f64, i32) {
    remquo_bits(x, y)
}

#[cfg(feature = "mpfr")]
pub(super) fn remainder_reference(x: f64, y: f64) -> f64 {
    mpfr_remainder_f64(x, y)
}

#[cfg(not(feature = "mpfr"))]
pub(super) fn remainder_reference(x: f64, y: f64) -> f64 {
    if let Some(f) = system_libm::sym_f64_f64(b"remainder") {
        // Safety: symbol is loaded from libm with correct signature.
        return unsafe { f(x, y) };
    }
    if !x.is_finite() || !y.is_finite() || y == 0.0 {
        return f64::NAN;
    }
    let ay = y.abs();
    let mut r = (x % (y + y)).abs();
    if r + r > ay {
        r -= ay;
        if r + r >= ay {
            r -= ay;
        } else if r == 0.0 {
            r = 0.0;
        }
    }
    if x.is_sign_negative() { -r } else { r }
}

pub(super) fn copysign_reference(x: f64, y: f64) -> f64 {
    x.copysign(y)
}

pub(super) fn fabs_reference(x: f64) -> f64 {
    x.abs()
}

pub(super) fn nextafter_reference(x: f64, y: f64) -> f64 {
    nextafter_bits(x, y)
}

pub(super) fn fdim_reference(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        return f64::NAN;
    }
    if x > y { x - y } else { 0.0 }
}

pub(super) fn fmax_reference(x: f64, y: f64) -> f64 {
    // glibc: a signaling NaN argument gives a (quiet) NaN.
    if is_snan(x) || is_snan(y) {
        return f64::NAN;
    }
    if x.is_nan() {
        return y;
    }
    if y.is_nan() {
        return x;
    }
    if x == 0.0 && y == 0.0 {
        let sx = x.to_bits() & 0x8000_0000_0000_0000u64;
        let sy = y.to_bits() & 0x8000_0000_0000_0000u64;
        if sx == 0 || sy == 0 {
            0.0
        } else {
            f64::from_bits(0x8000_0000_0000_0000u64)
        }
    } else if x > y {
        x
    } else {
        y
    }
}

pub(super) fn fmin_reference(x: f64, y: f64) -> f64 {
    // glibc: a signaling NaN argument gives a (quiet) NaN.
    if is_snan(x) || is_snan(y) {
        return f64::NAN;
    }
    if x.is_nan() {
        return y;
    }
    if y.is_nan() {
        return x;
    }
    if x == 0.0 && y == 0.0 {
        let sx = x.to_bits() & 0x8000_0000_0000_0000u64;
        let sy = y.to_bits() & 0x8000_0000_0000_0000u64;
        if sx != 0 || sy != 0 {
            f64::from_bits(0x8000_0000_0000_0000u64)
        } else {
            0.0
        }
    } else if x < y {
        x
    } else {
        y
    }
}
