//! Fast `f32` kernels evaluated in binary64 arithmetic.
//!
//! Each kernel exists in two forms, selected by `HW` like the `f64` routines
//! (see `utils::mla`): with fused multiply-adds and a round-to-nearest
//! instruction where the CPU has them (AArch64, x86 with FMA), and in plain
//! arithmetic otherwise (also with `soft-fma`). Each form gives the same
//! results on every target that uses it.
//!
//! A kernel returns an approximation whose error, in every rounding mode, is
//! below its band ([`EXP_BAND`], [`LOG_BAND`], [`TRIG_BAND`], ...) in
//! binary64 ulps of the result (several times the analytic bound; both forms
//! are checked on all 2^32 inputs in all four modes by
//! `tests/exhaustive_f32.rs`, with and without `soft-fma`). Callers narrow
//! the result unless it is that close to an `f32` rounding boundary; then
//! they recompute it with the `f64` routine and the hard-case table, so the
//! final `f32` is correctly rounded.

use super::kernel_data::*;
use crate::math::trig_data::{INV_STEP, SINCOS64, STEP_HI, STEP_LO, STEP_MID};
use crate::math::utils::mla;

/// [`exp2_64`]: degree-4 Taylor series of `2^(r/64)`, `|r| < 1`: truncation
/// below 1.25e-12 relative (2^13.5 binary64 ulps).
pub(super) const EXP_BAND: u64 = 1 << 15;
/// [`ln`], [`log2`], [`log10`]: degree-5 Taylor series of `ln(1 + r)`,
/// `|r| < 2^-8 (1 + 2^-19)`: truncation below 2^-42.5 relative.
pub(super) const LOG_BAND: u64 = 1 << 13;

/// [`sin`], [`cos`], [`sincos`]: the short series are good to 2^-52.7
/// (`sin r`) and 2^-44.5 (`cos r`) absolute, the latter against a result of
/// at least `sin(pi/128)` with a table sine of twice that: below 2^-43.5
/// relative (2^9.5 binary64 ulps).
pub(super) const TRIG_BAND: u64 = 1 << 12;
/// [`tan`]: the quotient of two such values.
pub(super) const TAN_BAND: u64 = 1 << 13;

/// [`expm1`]: the table value's rounding (2^-53 of `e^x`) against a result
/// as small as `e^x / 185`, and the rounding of `64 x / ln 2` (2^-46.5).
pub(super) const EXPM1_BAND: u64 = 1 << 10;
/// [`sinh`], [`cosh`], [`tanh`]: a few operations on such values.
pub(super) const HYP_BAND: u64 = 1 << 11;
/// [`cbrt`]: exact reduction, degree-5 series (truncation below 2^-53).
pub(super) const CBRT_BAND: u64 = 1 << 6;

/// [`atan`]: one table value, an exact reduction and a degree-7 series.
pub(super) const ATAN_BAND: u64 = 1 << 6;
/// [`atan2`]: [`atan`] of a rounded quotient, possibly subtracted from `pi`.
pub(super) const ATAN2_BAND: u64 = 1 << 7;
/// [`log1p`] and the inverse hyperbolic functions built on it: the reduced
/// argument is good to 2^-53 absolute against a result of at least 2^-8.5
/// (or to 2^-52 relative when the result is smaller).
pub(super) const LOG1P_BAND: u64 = 1 << 10;

/// [`asin`], [`acos`]: a degree-9 polynomial good to 2^-45.9 relative.
pub(super) const ASIN_BAND: u64 = 1 << 10;
/// The Bessel table expansions in binary64 (`bessel::j_table_f64`,
/// `bessel::y_table_f64`).
pub(super) const BESSEL_BAND: u64 = 1 << 10;

/// [`erf`]: a degree-9 Taylor polynomial (truncation below 2^-57).
pub(super) const ERF_BAND: u64 = 1 << 6;
/// `1 - erf(x)` from [`erf`] for `0 < x < 2`, where it is at least 2^-7.8.
pub(super) const ERFC_BAND: u64 = 1 << 12;

/// [`erfc_tail`]: the rounding of `64 x^2 / ln 2` (up to 2^-46 relative).
pub(super) const ERFC_TAIL_BAND: u64 = 1 << 12;
/// [`tgamma`]: a degree-12 interpolant and up to 35 exact-factor products.
pub(super) const TGAMMA_BAND: u64 = 1 << 9;

/// [`lgamma`]: the logarithm of [`tgamma`]'s value (good to 2^-47) where
/// it is at least 2^-6 in magnitude.
pub(super) const LGAMMA_BAND: u64 = 1 << 13;

/// An integer within 1/2 (to the left of zero, within 1) of `z`, `|z| < 2^31`,
/// the same in every rounding mode and zero for `-1/2 < z < 1/2`; as a
/// binary64 and as an integer.
///
/// With `HW`, one instruction that rounds to nearest whatever the mode and
/// raises nothing (FRINTN; VROUNDSD, which every CPU with FMA has), keeping
/// the integer conversion off the dependency chain. Otherwise a truncating
/// conversion.
#[inline(always)]
fn round_fixed<const HW: bool>(z: f64) -> (f64, i64) {
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2"),
        target_arch = "aarch64"
    ))]
    if HW {
        let mut kf = z;
        // SAFETY: HW is only true when the CPU supports FMA (see `mla`),
        // hence AVX on x86; FRINTN is a baseline AArch64 instruction.
        unsafe {
            #[cfg(target_arch = "aarch64")]
            core::arch::asm!("frintn {0:d}, {0:d}", inout(vreg) kf, options(pure, nomem, nostack));
            #[cfg(not(target_arch = "aarch64"))]
            core::arch::asm!(
                "vroundsd {0}, {0}, {0}, 8",
                inout(xmm_reg) kf,
                options(pure, nomem, nostack),
            );
        }
        // SAFETY: |kf| <= 2^31.
        return (kf, unsafe { kf.to_int_unchecked::<i64>() });
    }
    // SAFETY: |2 z| < 2^32. floor((trunc(2 z) + 1) / 2).
    let k = (unsafe { (z + z).to_int_unchecked::<i64>() } + 1) >> 1;
    (k as f64, k)
}

/// `2^(z / 64)` for `|z| < 2^14`, where `z` is computed by the caller: the
/// table value for `k mod 64` times a degree-4 series in `r = z - k`,
/// `|r| < 1` ([`round_fixed`]). An integer `z / 64` gives an exact power of
/// two without INEXACT.
#[inline(always)]
pub(super) fn exp2_64<const HW: bool>(z: f64) -> f64 {
    let (kf, k) = round_fixed::<HW>(z);
    let r = z - kf; // exact
    let t = EXP2_64[(k & 63) as usize];
    // Scale 2^(i/64) by 2^(k >> 6) through its exponent field (always normal).
    let s = f64::from_bits(t.wrapping_add(((k >> 6) as u64) << 52));
    // The terms in pairs: one multiplication more than Horner's rule, for a
    // dependency chain two operations shorter.
    let p = mla::<HW>(
        r * r,
        mla::<HW>(r, EXP_C4, EXP_C3),
        mla::<HW>(r, EXP_C2, EXP_C1),
    );
    s * mla::<HW>(r, p, 1.0)
}

/// Splits a positive finite nonzero `f32` bit pattern into its unbiased
/// exponent plus 150 (so it is positive) and its 23 fraction bits, with
/// subnormals normalized.
#[inline(always)]
pub(super) fn split_exponent(ix: u32) -> (u32, u32) {
    let e = ix >> 23;
    let mant = ix & 0x007f_ffff;
    if e == 0 {
        let s = mant.leading_zeros() - 8;
        return (24 - s, (mant << s) & 0x007f_ffff);
    }
    (e + 23, mant)
}

/// The reduction shared by the logarithms and the cube root: for fraction
/// bits `mant` of `m` in `[1, 2)`, the table index `i` and `r` with
/// `m = c_i (1 + r)`. A 24-bit significand times a 28-bit reciprocal is
/// exact, and so is the subtraction (Sterbenz): `r` is exact, with
/// `|r| < 2^-8 + 2^-27`.
#[inline(always)]
fn reduce_mantissa<const HW: bool>(mant: u32) -> (usize, f64) {
    let i = ((mant + (1 << 15)) >> 16) as usize; // 0..=128
    let m = f64::from_bits(0x3ff0_0000_0000_0000 | (u64::from(mant) << 29));
    (i, mla::<HW>(m, f64::from_bits(LOG_INVC[i]), -1.0))
}

/// `q` with `ln(1 + r) = r + r^2 q` for `|r| < 2^-8 (1 + 2^-19)`: degree 5
/// overall (truncation below 2^-42.5 relative to `ln(1 + r)`), or degree 6
/// when `ACCURATE` (2^-50.8).
#[inline(always)]
fn log_series<const HW: bool, const ACCURATE: bool>(r: f64, r2: f64) -> f64 {
    let lo = mla::<HW>(r, LOG_C3, LOG_C2);
    let mid = mla::<HW>(r, LOG_C5, LOG_C4);
    let hi = if ACCURATE {
        mla::<HW>(r2, LOG_C6, mid)
    } else {
        mid
    };
    mla::<HW>(r2, hi, lo)
}

/// `ln(x)`-style decomposition `x = 2^e c (1 + r)` of a positive finite
/// nonzero `f32` bit pattern. Returns `(e, i, r, r^2, q)`: the exponent, the
/// `LOG_*` table index, the exact reduced argument and the series `q` of
/// [`log_series`].
#[inline(always)]
fn log_reduce<const HW: bool, const ACCURATE: bool>(ix: u32) -> (f64, usize, f64, f64, f64) {
    let (eb, mant) = split_exponent(ix);
    let (i, r) = reduce_mantissa::<HW>(mant);
    let r2 = r * r;
    (
        (eb as i32 - 150) as f64,
        i,
        r,
        r2,
        log_series::<HW, ACCURATE>(r, r2),
    )
}

/// Approximate `ln(x)` for a positive finite nonzero `f32` bit pattern.
#[inline(always)]
pub(super) fn ln<const HW: bool>(ix: u32) -> f64 {
    let (e, i, r, r2, q) = log_reduce::<HW, false>(ix);
    mla::<HW>(r2, q, mla::<HW>(e, LN2, f64::from_bits(LOG_LNC[i])) + r)
}

/// Approximate `log2(x)` for a positive finite nonzero `f32` bit pattern
/// (exact for a power of two).
#[inline(always)]
pub(super) fn log2<const HW: bool>(ix: u32) -> f64 {
    let (e, i, r, r2, q) = log_reduce::<HW, false>(ix);
    mla::<HW>(
        mla::<HW>(r2, q, r),
        INV_LN2,
        e + f64::from_bits(LOG_LOG2C[i]),
    )
}

/// Approximate `64 log2(x)` for a positive finite nonzero `f32` bit pattern
/// (exact for a power of two), for `pow`: the degree-6 series (relative
/// error below 2^-46), arranged as `(r + r^2 (c2 + c3 r)) + r^4 (c4 + c5 r +
/// c6 r^2)` to keep the dependency chain short.
#[inline(always)]
pub(super) fn log2_times_64<const HW: bool>(ix: u32) -> f64 {
    const INV_LN2_64: f64 = INV_LN2 * 64.0;
    let (eb, mant) = split_exponent(ix);
    let (i, r) = reduce_mantissa::<HW>(mant);
    let r2 = r * r;
    let low = mla::<HW>(r2, mla::<HW>(r, LOG_C3, LOG_C2), r);
    let high = mla::<HW>(r2, LOG_C6, mla::<HW>(r, LOG_C5, LOG_C4));
    let base = ((eb as i32 - 150) as f64 + f64::from_bits(LOG_LOG2C[i])) * 64.0;
    mla::<HW>(mla::<HW>(r2 * r2, high, low), INV_LN2_64, base)
}

/// Approximate `log10(x)` for a positive finite nonzero `f32` bit pattern.
#[inline(always)]
pub(super) fn log10<const HW: bool>(ix: u32) -> f64 {
    let (e, i, r, r2, q) = log_reduce::<HW, false>(ix);
    mla::<HW>(
        mla::<HW>(r2, q, r),
        INV_LN10,
        mla::<HW>(e, LOG10_2, f64::from_bits(LOG_LOG10C[i])),
    )
}

/// `|x| = k pi/64 + r + tail` for `2^-12 <= |x| < 2^16` (an `f32` value):
/// returns `(k, r, tail)` with `|r| <= pi/128` up to rounding and
/// `|tail| < 2^-48`. `k` is the nearest integer in every rounding mode (with
/// the mode-dependent rounding of the usual shift trick, `r` could reach
/// `pi/64` in the directed modes and cancel against the table value).
/// `k STEP_HI` and `k STEP_MID` are exact products (32-bit constants,
/// `k < 2^21`) and `|x| - k STEP_HI` is an exact difference (a multiple of
/// 2^-36 below 2^-5), so `r` is rounded once, relative to itself also next
/// to a multiple of `pi`; `tail = -k STEP_LO` is left to the caller, off the
/// path from `x` to `r`.
#[inline(always)]
fn trig_reduce<const HW: bool>(ax: f64) -> (u64, f64, f64) {
    let (kf, k) = round_fixed::<HW>(ax * INV_STEP);
    let r = mla::<HW>(kf, -STEP_HI, ax) + kf * -STEP_MID;
    (k as u64, r, kf * -STEP_LO)
}

const SIGN64: u64 = 1 << 63;

/// `[sin, cos](i pi/64)` for `i = 0..128`, a full period: the binary64
/// values of [`SINCOS64`], negated in the second half, so the kernels need
/// no sign fix-up after the evaluation.
#[repr(C, align(64))]
struct SinCos128([[f64; 2]; 128]);

static SINCOS128: SinCos128 = {
    let mut table = [[0.0f64; 2]; 128];
    let mut i = 0;
    while i < 64 {
        let [s, _, c, _] = SINCOS64.0[i];
        table[i] = [s, c];
        table[i + 64] = [-s, -c];
        i += 1;
    }
    SinCos128(table)
};

/// `(cos(r + tail), sin(r + tail))` for the reduced argument of
/// [`trig_reduce`]: `1 + r^2 (c0 + c1 r^2)` and `(r + tail) + r^3 (s0 + s1 r^2)`
/// (`tail` only matters in the leading term). Neither needs the table, whose
/// index takes longer to produce than `r`.
#[inline(always)]
fn cos_sin_reduced<const HW: bool>(r: f64, tail: f64) -> (f64, f64) {
    let r2 = r * r;
    let cos = mla::<HW>(r2, mla::<HW>(r2, COSF_C1, COSF_C0), 1.0);
    let sin = mla::<HW>(r * r2, mla::<HW>(r2, SINF_S1, SINF_S0), r + tail);
    (cos, sin)
}

/// `sin(k pi/64 + r) = s cos(r) + c sin(r)` for the table entry
/// `(s, c) = (sin, cos)(k pi/64)`. Where `s = 0` this is `sin(r)` itself, with
/// its full relative accuracy; elsewhere the result is at least
/// `sin(pi/128)`, half of the least nonzero `|s|`.
#[inline(always)]
fn sin_at<const HW: bool>(k: u64, (cos_r, sin_r): (f64, f64)) -> f64 {
    let [s, c] = SINCOS128.0[(k & 127) as usize];
    mla::<HW>(s, cos_r, c * sin_r)
}

/// 64 steps (`pi`) for a negative `x`: `sin(-a) = sin(a + pi)`.
#[inline(always)]
fn half_turn_if_negative(x: f64) -> u64 {
    (x.to_bits() >> 63) << 6
}

/// Approximate `sin(x)` for `2^-12 <= |x| < 2^16`.
#[inline(always)]
pub(super) fn sin<const HW: bool>(x: f64) -> f64 {
    let (k, r, tail) = trig_reduce::<HW>(x.abs());
    sin_at::<HW>(k + half_turn_if_negative(x), cos_sin_reduced::<HW>(r, tail))
}

/// Approximate `cos(x) = sin(|x| + pi/2)` for `2^-12 <= |x| < 2^16`.
#[inline(always)]
pub(super) fn cos<const HW: bool>(x: f64) -> f64 {
    let (k, r, tail) = trig_reduce::<HW>(x.abs());
    sin_at::<HW>(k + 32, cos_sin_reduced::<HW>(r, tail))
}

/// Approximate `(sin(x), cos(x))` for `2^-12 <= |x| < 2^16`, each identical
/// to [`sin`] and [`cos`].
#[inline(always)]
pub(super) fn sincos<const HW: bool>(x: f64) -> (f64, f64) {
    let (k, r, tail) = trig_reduce::<HW>(x.abs());
    let parts = cos_sin_reduced::<HW>(r, tail);
    (
        sin_at::<HW>(k + half_turn_if_negative(x), parts),
        sin_at::<HW>(k + 32, parts),
    )
}

/// Approximate `tan(x)` for `2^-12 <= |x| < 2^16`: the sine as in [`sin`]
/// over the cosine as in [`cos`].
#[inline(always)]
pub(super) fn tan<const HW: bool>(x: f64) -> f64 {
    let (s, c) = sincos::<HW>(x);
    s / c
}

/// `2^(z / 64) = s (1 + q)` for `|z| < 2^14`: returns `(s, q)` with `q` good
/// to about 2^-51 relative. The split `z = k + r` ([`round_fixed`]) is the
/// same in every rounding mode, with `k = 0` for `|z| < 1/2`, and `r` never
/// has the sign and size that would make `s - 1` and `s q` cancel by more
/// than a factor of two (`|r| <= 1/2`, or `-1 < r <= 0` with `k <= 0`).
#[inline(always)]
fn exp2_64_parts<const HW: bool>(z: f64) -> (f64, f64) {
    let (kf, k) = round_fixed::<HW>(z);
    let r = z - kf; // exact
    let t = EXP2_64[(k & 63) as usize];
    let s = f64::from_bits(t.wrapping_add(((k >> 6) as u64) << 52));
    let r2 = r * r;
    let r4 = r2 * r2;
    let lo = mla::<HW>(
        r2,
        mla::<HW>(r, EXP_C4, EXP_C3),
        mla::<HW>(r, EXP_C2, EXP_C1),
    );
    let q = r * mla::<HW>(r4, mla::<HW>(r, EXP_C6, EXP_C5), lo);
    (s, q)
}

/// Approximate `e^x - 1` for `2^-25 <= |x| < 128`.
#[inline(always)]
pub(super) fn expm1<const HW: bool>(x: f64) -> f64 {
    let (s, q) = exp2_64_parts::<HW>(x * EXP_SCALE_E);
    mla::<HW>(s, q, s - 1.0)
}

/// Approximate `sinh(x)` for `2^-12 <= x < 128`:
/// `(e + e / (e + 1)) / 2` with `e = e^x - 1`.
#[inline(always)]
pub(super) fn sinh<const HW: bool>(x: f64) -> f64 {
    let e = expm1::<HW>(x);
    0.5 * (e + e / (e + 1.0))
}

/// Approximate `cosh(x)` for `|x| < 128`.
#[inline(always)]
pub(super) fn cosh<const HW: bool>(x: f64) -> f64 {
    let (s, q) = exp2_64_parts::<HW>(x * EXP_SCALE_E);
    let e = mla::<HW>(s, q, s);
    0.5 * e + 0.5 / e
}

/// Approximate `tanh(x)` for `2^-12 <= x < 64`: `e / (e + 2)` with
/// `e = e^(2x) - 1`.
#[inline(always)]
pub(super) fn tanh<const HW: bool>(x: f64) -> f64 {
    let e = expm1::<HW>(x + x);
    e / (e + 2.0)
}

/// Multiplier of a perfect hash, into 1024 slots, of the 24-bit
/// significands of the `f32` values that are exact cubes (found by search;
/// the table construction checks it).
const CUBE_HASH: u32 = 0xcff0_6753;

/// The significands `n^3 2^s` (bit 23 set) of the exact cubes, `n` odd below
/// 256, each in its [`CUBE_HASH`] slot; zero elsewhere.
static CUBE_SIGNIFICANDS: [u32; 1024] = {
    let mut table = [0u32; 1024];
    let mut n = 1u32;
    while n < 256 {
        let cube = n * n * n;
        let sig = cube << (cube.leading_zeros() - 8);
        let slot = (sig.wrapping_mul(CUBE_HASH) >> 22) as usize;
        assert!(table[slot] == 0);
        table[slot] = sig;
        n += 2;
    }
    table
};

/// Whether the value can be the cube of an `f32`: its significand is that of
/// `n^3` for an odd `n < 256` (the exponent is not looked at). Integer-only;
/// true for every exact cube and for about one input in 2^16.
#[inline(always)]
pub(super) fn maybe_cube(mant: u32) -> bool {
    let sig = mant | 0x0080_0000;
    CUBE_SIGNIFICANDS[(sig.wrapping_mul(CUBE_HASH) >> 22) as usize] == sig
}

/// Approximate `cbrt(x)`: `x = 2^(3 q + j) c (1 + r)` with the logarithms'
/// exact reduction and a degree-5 series of `(1 + r)^(1/3)`.
#[inline(always)]
pub(super) fn cbrt<const HW: bool>((eb, mant): (u32, u32)) -> f64 {
    let (i, r) = reduce_mantissa::<HW>(mant);
    let (q, j) = (eb / 3, (eb % 3) as usize);
    // 2^(q - 50) cbrt(2^j c): the scaling is an exponent adjustment.
    let t = f64::from_bits(CBRT_C[129 * j + i].wrapping_add((u64::from(q).wrapping_sub(50)) << 52));
    let r2 = r * r;
    let lo = mla::<HW>(r, CBRT_P1, 1.0);
    let hi = mla::<HW>(
        r2,
        mla::<HW>(r, CBRT_P5, CBRT_P4),
        mla::<HW>(r, CBRT_P3, CBRT_P2),
    );
    t * mla::<HW>(r2, hi, lo)
}

/// `atan(a)` for `a > 0` (any binary64): `atan(c) + atan((a - c) / (1 + a c))`
/// with `c` the midpoint of the 1/16-binade cell of `a`, so the reduced
/// argument is below 1/64; `a` itself below 2^-6 and `pi/2 - atan(1/a)` from
/// 2^6 on. `a - c` is exact.
#[inline(always)]
fn atan_pos<const HW: bool>(a: f64) -> f64 {
    /// Upper 16 bits of 2^-6.
    const LOW: u64 = 0x3f90;
    let cell = (a.to_bits() >> 48).wrapping_sub(LOW);
    let (t, base) = if cell < 192 {
        let [c, atan_c] = ATAN_TAB[cell as usize];
        let c = f64::from_bits(c);
        ((a - c) / mla::<HW>(a, c, 1.0), f64::from_bits(atan_c))
    } else if (cell as i64) < 0 {
        (a, 0.0)
    } else {
        (-1.0 / a, FRAC_PI_2)
    };
    let t2 = t * t;
    let p = mla::<HW>(t2, mla::<HW>(t2, ATAN_C7, ATAN_C5), ATAN_C3);
    base + mla::<HW>(t * t2, p, t)
}

/// Approximate `atan(x)` for `|x| >= 2^-12`.
#[inline(always)]
pub(super) fn atan<const HW: bool>(x: f64) -> f64 {
    atan_pos::<HW>(x.abs()).copysign(x)
}

/// Approximate `atan2(y, x)` for finite nonzero `f32` values `y` and `x`.
#[inline(always)]
pub(super) fn atan2<const HW: bool>(y: f64, x: f64) -> f64 {
    let v = atan_pos::<HW>(y.abs() / x.abs());
    let v = if x < 0.0 { PI - v } else { v };
    v.copysign(y)
}

/// Approximate `ln(1 + t)` for a binary64 `t > -1` with `1 + t >= 2^-30`
/// and `|t| >= 2^-30` or `t` an `f32` value. With `1 + t ~ 2^e c (1 + r)`
/// and `s = 2^-e / c`, the reduced argument is `r = (s - 1) + t s`: `s - 1`
/// is exact (28-bit `s`) up to `e = 24`, so `r` keeps the accuracy of `t`
/// when `1 + t` is close to 1.
#[inline(always)]
pub(super) fn log1p<const HW: bool>(t: f64) -> f64 {
    let ub = (1.0 + t).to_bits();
    let e = (ub >> 52) as i64 - 1023;
    let i = (((ub & ((1 << 52) - 1)) + (1 << 44)) >> 45) as usize; // 0..=128
    let s = f64::from_bits(LOG_INVC[i].wrapping_sub((e as u64) << 52));
    let r = mla::<HW>(t, s, s - 1.0);
    let r2 = r * r;
    let q = log_series::<HW, true>(r, r2);
    mla::<HW>(
        r2,
        q,
        mla::<HW>(e as f64, LN2, f64::from_bits(LOG_LNC[i])) + r,
    )
}

/// Approximate `asinh(a)` for `a >= 2^-12`:
/// `ln(1 + a + a^2 / (1 + sqrt(1 + a^2)))` (`a^2` is exact).
#[inline(always)]
pub(super) fn asinh<const HW: bool>(a: f64) -> f64 {
    let a2 = a * a;
    let s = crate::math::sqrt(1.0 + a2);
    if a >= 0.125 {
        // a + sqrt(1 + a^2) - 1 >= 1/8: the rounding of the sum (2^-53 of a
        // value below 2 a + 1) is small against it, and no division is needed.
        return log1p::<HW>((a + s) - 1.0);
    }
    log1p::<HW>(a + a2 / (1.0 + s))
}

/// Approximate `acosh(x)` for `x > 1`: `ln(1 + d + sqrt(d (x + 1)))` with
/// `d = x - 1` exact.
#[inline(always)]
pub(super) fn acosh<const HW: bool>(x: f64) -> f64 {
    let d = x - 1.0;
    log1p::<HW>(d + crate::math::sqrt(d * (x + 1.0)))
}

/// Approximate `atanh(a)` for `2^-12 <= a < 1`: `ln(1 + 2a / (1 - a)) / 2`
/// (`1 - a` is exact).
#[inline(always)]
pub(super) fn atanh<const HW: bool>(a: f64) -> f64 {
    0.5 * log1p::<HW>((a + a) / (1.0 - a))
}

/// Approximate `erf(a)` for an `f32` value `0 < a < 4`: the Taylor
/// polynomial about the nearest multiple `c` of 1/16 (`a - c` is exact and
/// the choice of `c` does not depend on the rounding mode).
#[inline(always)]
pub(super) fn erf<const HW: bool>(a: f64) -> f64 {
    // SAFETY: 0.5 <= 16 a + 0.5 < 64.5; the conversion truncates.
    let i = unsafe { (a * 16.0 + 0.5).to_int_unchecked::<i64>() } as usize;
    let t = a - i as f64 * 0.0625;
    let row = &ERF_TAB[i];
    let d = |k: usize| f64::from_bits(row[k]);
    let t2 = t * t;
    let t4 = t2 * t2;
    let p12 = mla::<HW>(t, d(2), d(1));
    let p34 = mla::<HW>(t, d(4), d(3));
    let p56 = mla::<HW>(t, d(6), d(5));
    let p78 = mla::<HW>(t, d(8), d(7));
    let low = mla::<HW>(t4, mla::<HW>(t2, p78, p56), mla::<HW>(t2, p34, p12));
    mla::<HW>(t, mla::<HW>(t4 * t4, d(9), low), d(0))
}

/// `asin(s)` for `s = a` when `a < 1/2`, else `s = sqrt((1 - a) / 2)`, with
/// `0 < a < 1` an `f32` value: `s + s z P(z)`, `z = s^2 <= 1/4`. Both forms
/// of `z` are exact, and `sqrt(z)` returns `a` itself in the first, so one
/// evaluation serves both ranges without a branch.
#[inline(always)]
fn asin_reduced<const HW: bool>(a: f64) -> f64 {
    let z = if a < 0.5 { a * a } else { (1.0 - a) * 0.5 };
    let s = crate::math::sqrt(z);
    let p = |k: usize| mla::<HW>(z, ASIN_P[k + 1], ASIN_P[k]);
    let z2 = z * z;
    let z4 = z2 * z2;
    let low = mla::<HW>(z4, mla::<HW>(z2, p(6), p(4)), mla::<HW>(z2, p(2), p(0)));
    let poly = mla::<HW>(z4 * z4, p(8), low);
    mla::<HW>(s * z, poly, s)
}

/// `[base, m]` with `asin(x) = base + m asin_reduced(|x|)`, indexed by
/// `2 (x < 0) + (|x| >= 1/2)`.
static ASIN_FORM: [[f64; 2]; 4] = [
    [0.0, 1.0],
    [FRAC_PI_2, -2.0],
    [0.0, -1.0],
    [-FRAC_PI_2, 2.0],
];

/// The same for `acos(x) = base + m asin_reduced(|x|)`.
static ACOS_FORM: [[f64; 2]; 4] = [[FRAC_PI_2, -1.0], [0.0, 2.0], [FRAC_PI_2, 1.0], [PI, -2.0]];

/// Index into [`ASIN_FORM`] / [`ACOS_FORM`] for a binary64 `x`.
#[inline(always)]
fn asin_form(x: f64) -> usize {
    let bits = x.to_bits();
    let large = (bits & !SIGN64) >= 0x3fe0_0000_0000_0000;
    ((bits >> 62) & 2) as usize | usize::from(large)
}

/// Approximate `asin(x)` for an `f32` value `2^-12 <= |x| < 1`.
#[inline(always)]
pub(super) fn asin<const HW: bool>(x: f64) -> f64 {
    let [base, m] = ASIN_FORM[asin_form(x)];
    mla::<HW>(m, asin_reduced::<HW>(x.abs()), base)
}

/// Approximate `acos(x)` for an `f32` value `2^-18 <= |x| < 1`.
#[inline(always)]
pub(super) fn acos<const HW: bool>(x: f64) -> f64 {
    let [base, m] = ACOS_FORM[asin_form(x)];
    mla::<HW>(m, asin_reduced::<HW>(x.abs()), base)
}

/// Approximate `erfc(x)` for an `f32` value `2 <= x < 10.1875`:
/// `g(x) exp(-x^2)` with the Taylor polynomial of `g(x) = erfc(x) exp(x^2)`
/// about the nearest multiple of 1/8 (`x^2` is exact).
#[inline(always)]
pub(super) fn erfc_tail<const HW: bool>(x: f64) -> f64 {
    // SAFETY: 0.5 <= 8 (x - 2) + 0.5 < 66; the conversion truncates.
    let i = unsafe { ((x - 2.0) * 8.0 + 0.5).to_int_unchecked::<usize>() };
    let t = x - (2.0 + i as f64 * 0.125);
    let row = &ERFCX_TAB[i];
    let d = |k: usize| f64::from_bits(row[k]);
    let pair = |k: usize| mla::<HW>(d(k + 1), t, d(k));
    let t2 = t * t;
    let t4 = t2 * t2;
    let low = mla::<HW>(
        mla::<HW>(pair(6), t2, pair(4)),
        t4,
        mla::<HW>(pair(2), t2, pair(0)),
    );
    let g = mla::<HW>(mla::<HW>(d(10), t2, pair(8)), t4 * t4, low);
    let (s, q) = exp2_64_parts::<HW>(-(x * x) * EXP_SCALE_E);
    g * mla::<HW>(s, q, s)
}

/// Approximate `Gamma(x)` for a non-integer `f32` value `0 < x < 36`:
/// the interpolant on `[1, 2)` at `f = x - n`, times `f (f + 1) ... (x - 1)`
/// (each factor exact), or divided by `x` below 1.
#[inline(always)]
pub(super) fn tgamma<const HW: bool>(x: f64) -> f64 {
    let (f, n) = if x < 1.0 {
        (x + 1.0, 0)
    } else {
        // SAFETY: 1 <= x < 36.
        let k = unsafe { x.to_int_unchecked::<i32>() } - 1;
        (x - f64::from(k), k)
    };
    // SAFETY: 0 <= 16 (f - 1) < 16.
    let i = unsafe { ((f - 1.0) * 16.0).to_int_unchecked::<usize>() };
    let t = f - (1.0 + (2 * i + 1) as f64 * 0.03125);
    let row = &GAMMA_TAB[i];
    let d = |k: usize| f64::from_bits(row[k]);
    let pair = |k: usize| mla::<HW>(d(k + 1), t, d(k));
    let t2 = t * t;
    let t4 = t2 * t2;
    let low = mla::<HW>(
        mla::<HW>(pair(6), t2, pair(4)),
        t4,
        mla::<HW>(pair(2), t2, pair(0)),
    );
    let high = mla::<HW>(d(12), t4, mla::<HW>(pair(10), t2, pair(8)));
    let g = mla::<HW>(high, t4 * t4, low);
    if x < 1.0 {
        return g / x;
    }
    let (mut p, mut m) = (g, f);
    for _ in 0..n {
        p *= m;
        m += 1.0;
    }
    p
}

/// Approximate `ln(Gamma(x))` for an `f32` value `0 < x < 12` away from the
/// zeros at 1 and 2 (where the logarithm would cancel).
#[inline(always)]
pub(super) fn lgamma<const HW: bool>(x: f64) -> f64 {
    log1p::<HW>(tgamma::<HW>(x) - 1.0)
}

/// Approximate `ln(Gamma(x))` for an `f32` value `12 <= x < 2^120` (bit
/// pattern `ix`) by Stirling's series
/// `(x - 1/2) ln x - x + ln(2 pi)/2 + 1/(12 x) - 1/(360 x^3) + ...`, whose
/// first omitted term is below 2^-53 there.
#[inline(always)]
pub(super) fn lgamma_stirling<const HW: bool>(ix: u32) -> f64 {
    const HALF_LN_2PI: f64 = f64::from_bits(0x3fed_67f1_c864_beb5);
    const S: [f64; 6] = [
        1.0 / 12.0,
        -1.0 / 360.0,
        1.0 / 1260.0,
        -1.0 / 1680.0,
        1.0 / 1188.0,
        -691.0 / 360_360.0,
    ];
    // A volatile read: the powers of 1/x below must stay on this path. Run
    // speculatively on other arguments (the optimizer did, in builds that
    // inline this kernel into its caller) they raise UNDERFLOW next to the
    // largest values and OVERFLOW next to zero.
    let x = crate::math::utils::opaque(f64::from(f32::from_bits(ix)));
    let (e, i, r, r2, q) = log_reduce::<HW, true>(ix);
    let ln_x = mla::<HW>(r2, q, mla::<HW>(e, LN2, f64::from_bits(LOG_LNC[i])) + r);
    let inv = 1.0 / x;
    let w = inv * inv;
    let w2 = w * w;
    // Nested in w2 rather than forming w2 * w2 = x^-8, which would underflow
    // binary64 at the top of the f32 range (or overflow next to zero).
    let hi = mla::<HW>(w, S[5], S[4]);
    let mid = mla::<HW>(w, S[3], S[2]);
    let lo = mla::<HW>(w, S[1], S[0]);
    let series = mla::<HW>(w2, mla::<HW>(w2, hi, mid), lo);
    mla::<HW>(x - 0.5, ln_x, HALF_LN_2PI - x) + inv * series
}
