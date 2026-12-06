//! Shared trigonometric range reduction and kernels for `sin`, `cos`, `sincos`, and `tan`.
//!
//! Uses a unified single-step reduction `x = k * (pi / 64) + r + dr` with
//! `|r| <= pi / 128`:
//! - For `|x| < 65536`: exact 3-part Cody-Waite reduction (`STEP_HI` and
//!   `STEP_MID` have 32 significant bits so `k * STEP_HI` and `k * STEP_MID`
//!   are exact in `f64` with or without FMA).
//! - For `|x| >= 65536` (and the rare near-grid fallback `|r| < 2^-15`):
//!   64-bit integer Payne-Hanek reduction against `TWO_OVER_PI_U64` (3 limbs
//!   for 128-bit fraction on the common path, 5 limbs for 256-bit fraction on
//!   deep cancellation).
//! - On the reduced `(k, r, dr)`, a single 32-byte cache-line lookup into
//!   `SINCOS64` plus short degree-7/6 minimax polynomials evaluate `sin(x)`
//!   and `cos(x)` in double-double form for ~0.501 ULP accuracy in all four
//!   IEEE-754 rounding modes.

use super::mla;
use super::trig_data::{
    COS_C4, COS_C6, HALF_STEP, INV_STEP, SIN_C3, SIN_C5, SIN_C7, SINCOS64, STEP_F_HI, STEP_F_LO,
    STEP_HI, STEP_LO, STEP_MID, TWO_OVER_PI_U64,
};
use super::utils::{mul_err_approx, rounds_to_nearest};

const SIGN_BIT: u64 = 0x8000_0000_0000_0000u64;
const EXP_MASK: u64 = 0x7ff0_0000_0000_0000u64;
/// `1.5 * 2^52`: adding and subtracting rounds `|v| < 2^51` to an integer in
/// round-to-nearest mode, leaving the two's-complement integer in the low bits.
const SHIFT_52: f64 = f64::from_bits(0x4338_0000_0000_0000);
/// Fast Cody-Waite range limit: `|x| < 65536` guarantees `|k| < 2^21`, so
/// `k * STEP_HI` and `k * STEP_MID` (32-bit constants) are exact in `f64`.
const FAST_LIMIT: u64 = 0x40f0_0000_0000_0000u64; // 65536.0
/// Near-grid guard for the fast reducer: `|r| >= 2^-15` guarantees
/// `|r1| > |k * STEP_MID|` so `FastTwoSum(r1, -p2)` is exact in every mode.
const NEAR_GRID_LIMIT: f64 = f64::from_bits(0x3f00_0000_0000_0000); // 2^-15

// ---- Rounding to nearest in every rounding mode ----
//
// Like glibc, which evaluates sin, cos, sincos, and tan in round-to-nearest
// whatever the caller's rounding mode, each function checks `rounds_to_nearest`
// once and in directed modes delegates to a cold copy (`DIR = true`) whose
// final sums round to nearest from their exact error term.

/// `hi + lo`, rounded to nearest also in directed rounding modes (`DIR`).
/// Requires `exp(hi) >= exp(lo)` and normal `hi + lo`.
#[inline(always)]
pub(super) fn add_nearest<const DIR: bool>(hi: f64, lo: f64) -> f64 {
    if DIR {
        return add_nearest_directed(hi, lo);
    }
    hi + lo
}

#[inline(always)]
fn add_nearest_directed(hi: f64, lo: f64) -> f64 {
    let r = hi + lo;
    // r - hi is exact in every mode when exp(hi) >= exp(lo).
    let err = lo - (r - hi);
    if err == 0.0 {
        return r;
    }
    let bits = r.to_bits();
    let away = (err > 0.0) == (r > 0.0);
    let next = f64::from_bits(if away { bits + 1 } else { bits - 1 });
    // next - r (one ULP) and 2 * err are exact.
    if (2.0 * err).abs() > (next - r).abs() {
        next
    } else {
        r
    }
}

// ---- Exact 64-bit integer Payne-Hanek reduction ----

/// Convert a normalized 128-bit fraction `un` (MSB at bit 127, value
/// `un * 2^(-128 - lz)`) with signs `neg_f` and `neg_x` into `(r, dr) =
/// ±(un * 2^(-128 - lz)) * (pi / 64)`.
#[inline(always)]
fn scale_ph_fraction<const HW: bool>(
    un: u128,
    lz: u32,
    neg_f: bool,
    neg_x: bool,
    mut k: usize,
) -> (usize, f64, f64) {
    let hi_mant = (un >> 75) as u64;
    let lo_bits = ((un >> 22) as u64) & ((1u64 << 53) - 1);

    // Value = hi_mant * 2^(-53 - lz) + lo_bits * 2^(-106 - lz).
    // hi_mant has bit 52 set, so adding (1021 - lz) << 52 sets biased exp 1022 - lz.
    let f_hi = f64::from_bits(hi_mant + (((1021 - lz) as u64) << 52));
    let scale_lo = f64::from_bits(((1023 - 106 - lz) as u64) << 52);
    let f_lo = (lo_bits as f64) * scale_lo;

    let r_hi = f_hi * STEP_F_HI;
    let r_lo =
        mul_err_approx::<HW>(f_hi, STEP_F_HI, r_hi) + mla::<HW>(f_hi, STEP_F_LO, f_lo * STEP_F_HI);
    let r_abs = r_hi + r_lo;
    let dr_abs = (r_hi - r_abs) + r_lo;

    let flip_r = neg_f ^ neg_x;
    let (r, dr) = if flip_r {
        (-r_abs, -dr_abs)
    } else {
        (r_abs, dr_abs)
    };
    if neg_x {
        k = k.wrapping_neg() & 127;
    }
    (k, r, dr)
}

/// 5-limb (320-bit) Payne-Hanek fallback for inputs with >= 56 bits of
/// cancellation near a multiple of `pi / 64`.
#[cold]
#[inline(never)]
fn reduce_ph_deep<const HW: bool>(m: u64, idx: usize, sh: u32, neg_x: bool) -> (usize, f64, f64) {
    let (w0, w1, w2, w3, w4) = if sh == 0 {
        (
            TWO_OVER_PI_U64[idx],
            TWO_OVER_PI_U64[idx + 1],
            TWO_OVER_PI_U64[idx + 2],
            TWO_OVER_PI_U64[idx + 3],
            TWO_OVER_PI_U64[idx + 4],
        )
    } else {
        let rsh = 64 - sh;
        (
            (TWO_OVER_PI_U64[idx] << sh) | (TWO_OVER_PI_U64[idx + 1] >> rsh),
            (TWO_OVER_PI_U64[idx + 1] << sh) | (TWO_OVER_PI_U64[idx + 2] >> rsh),
            (TWO_OVER_PI_U64[idx + 2] << sh) | (TWO_OVER_PI_U64[idx + 3] >> rsh),
            (TWO_OVER_PI_U64[idx + 3] << sh) | (TWO_OVER_PI_U64[idx + 4] >> rsh),
            (TWO_OVER_PI_U64[idx + 4] << sh) | (TWO_OVER_PI_U64[idx + 5] >> rsh),
        )
    };

    let m128 = m as u128;
    let p4 = m128 * (w4 as u128);
    let p3 = m128 * (w3 as u128) + (p4 >> 64);
    let p2 = m128 * (w2 as u128) + (p3 >> 64);
    let p1 = m128 * (w1 as u128) + (p2 >> 64);
    let p0 = m128 * (w0 as u128) + (p1 >> 64);

    let p0_lo = p0 as u64;
    let p1_lo = p1 as u64;
    let p2_lo = p2 as u64;
    let p3_lo = p3 as u64;
    let p4_lo = p4 as u64;

    let q_floor = (p0_lo >> 57) as usize;
    let mask57 = (1u64 << 57) - 1;
    let f_hi =
        (((p0_lo & mask57) as u128) << 71) | ((p1_lo as u128) << 7) | ((p2_lo >> 57) as u128);
    let f_lo =
        (((p2_lo & mask57) as u128) << 71) | ((p3_lo as u128) << 7) | ((p4_lo >> 57) as u128);

    let round_up = (f_hi >> 127) as usize;
    let k = (q_floor + round_up) & 127;
    let neg_f = round_up != 0;
    let (u_hi, u_lo) = if neg_f {
        let (lo, borrow) = 0u128.overflowing_sub(f_lo);
        let hi = 0u128.wrapping_sub(f_hi).wrapping_sub(borrow as u128);
        (hi, lo)
    } else {
        (f_hi, f_lo)
    };

    let (un, lz) = if u_hi != 0 {
        let z = u_hi.leading_zeros();
        let shifted = if z == 0 {
            u_hi
        } else {
            (u_hi << z) | (u_lo >> (128 - z))
        };
        (shifted, z)
    } else {
        let z = u_lo.leading_zeros();
        (u_lo << z, 128 + z)
    };

    scale_ph_fraction::<HW>(un, lz, neg_f, neg_x, k)
}

/// 64-bit integer Payne-Hanek reduction for any finite `|x| >= 2^-10`.
/// Returns `(k_mod128, r, dr)` such that `x = k * (pi / 64) + r + dr` with
/// `|r| <= pi / 128` to >105 bits of precision in every rounding mode.
#[inline(always)]
pub(super) fn reduce_ph_u64<const HW: bool>(x: f64) -> (usize, f64, f64) {
    let bits = x.to_bits();
    let neg_x = (bits >> 63) != 0;
    let exp = ((bits >> 52) & 0x7ff) as usize;
    let m = (bits & ((1u64 << 52) - 1)) | (1u64 << 52);

    debug_assert!((1013..2047).contains(&exp));
    let bit_pos = exp - 1013;
    let idx = bit_pos >> 6;
    let sh = (bit_pos & 63) as u32;

    let (w0, w1, w2) = if sh == 0 {
        (
            TWO_OVER_PI_U64[idx],
            TWO_OVER_PI_U64[idx + 1],
            TWO_OVER_PI_U64[idx + 2],
        )
    } else {
        let rsh = 64 - sh;
        (
            (TWO_OVER_PI_U64[idx] << sh) | (TWO_OVER_PI_U64[idx + 1] >> rsh),
            (TWO_OVER_PI_U64[idx + 1] << sh) | (TWO_OVER_PI_U64[idx + 2] >> rsh),
            (TWO_OVER_PI_U64[idx + 2] << sh) | (TWO_OVER_PI_U64[idx + 3] >> rsh),
        )
    };

    let m128 = m as u128;
    let p2 = m128 * (w2 as u128);
    let p1 = m128 * (w1 as u128) + (p2 >> 64);
    let p0 = m128 * (w0 as u128) + (p1 >> 64);

    let p0_lo = p0 as u64;
    let q_floor = (p0_lo >> 57) as usize;
    let mask57 = (1u64 << 57) - 1;
    let frac_u = (((p0_lo & mask57) as u128) << 71)
        | (((p1 as u64) as u128) << 7)
        | (((p2 as u64) >> 57) as u128);

    let round_up = (frac_u >> 127) as usize;
    let k = (q_floor + round_up) & 127;
    let sf = frac_u as i128;
    let neg_f = sf < 0;
    let u = sf.unsigned_abs();
    let lz = u.leading_zeros();

    if lz >= 56 {
        return reduce_ph_deep::<HW>(m, idx, sh, neg_x);
    }

    scale_ph_fraction::<HW>(u << lz, lz, neg_f, neg_x, k)
}

/// Fast single-step Cody-Waite reduction for `|x| < 65536`.
/// Returns `(k_mod128, r, dr)` with `|r| <= pi / 128`. Falls back to
/// `reduce_ph_u64` only when `k != 0` and `|r| < 2^-15` (~0.12% of inputs).
#[inline(always)]
pub(super) fn reduce_fast<const HW: bool, const DIR: bool>(x: f64) -> (usize, f64, f64) {
    let t = mla::<HW>(x, INV_STEP, SHIFT_52);
    let mut kf = t - SHIFT_52;
    let mut ki = t.to_bits() as i32;
    let mut r1 = mla::<HW>(-kf, STEP_HI, x);
    if DIR {
        if r1 > HALF_STEP {
            kf += 1.0;
            ki += 1;
            r1 = mla::<HW>(-kf, STEP_HI, x);
        } else if r1 < -HALF_STEP {
            kf -= 1.0;
            ki -= 1;
            r1 = mla::<HW>(-kf, STEP_HI, x);
        }
    }
    let p2 = kf * STEP_MID;
    let r = r1 - p2;
    if ki != 0 && r.abs() < NEAR_GRID_LIMIT {
        return reduce_ph_u64::<HW>(x);
    }
    let dr = mla::<HW>(-kf, STEP_LO, (r1 - r) - p2);
    ((ki as usize) & 127, r, dr)
}

// ---- Unified pi/64 double-double kernels ----

/// Evaluate `sin(k * pi/64 + r + dr)` from `(k_mod128, r, dr)` with
/// `|r| <= pi / 128`. Also computes `cos(x)` when called with `k + 32`.
#[inline(always)]
fn eval_sin64<const HW: bool, const DIR: bool>(k: usize, r: f64, dr: f64) -> f64 {
    let idx = k & 63;
    let sign = ((k & 64) as u64) << 57;
    let [s_hi, s_lo, c_hi, c_lo] = SINCOS64.0[idx];

    let r2 = r * r;
    let cr_hi = c_hi * r;
    let cr_lo = mul_err_approx::<HW>(c_hi, r, cr_hi);

    // Exact FastTwoSum(s_hi, cr_hi): for j != 0, |s_hi| >= sin(pi/64) > 2|cr_hi|;
    // for j == 0, s_hi == 0 so t_hi = cr_hi and t_lo = 0 exactly in all modes.
    let t_hi = s_hi + cr_hi;
    let t_lo = (s_hi - t_hi) + cr_hi;

    let p_sin = mla::<HW>(r2, SIN_C7, SIN_C5);
    let p_sin = mla::<HW>(r2, p_sin, SIN_C3);
    let s_tail = mla::<HW>(r * r2, p_sin, dr);

    let p_cos = mla::<HW>(r2, COS_C6, COS_C4);
    let p_cos = mla::<HW>(r2, p_cos, -0.5);
    let c_m1 = mla::<HW>(r2, p_cos, -r * dr);

    let base_lo = (t_lo + cr_lo) + mla::<HW>(c_lo, r, s_lo);
    let cor = mla::<HW>(c_hi, s_tail, mla::<HW>(s_hi, c_m1, base_lo));
    let res = add_nearest::<DIR>(t_hi, cor);
    f64::from_bits(res.to_bits() ^ sign)
}

/// Evaluate `(sin, cos)` simultaneously as double-doubles `(sh, sl, ch, cl)`
/// for `j * pi/64 + r + dr` (`j = k & 63`, without the `k & 64` half-turn sign).
/// Shared by `sincos` and `tan`.
#[inline(always)]
pub(super) fn eval_sincos_dd<const HW: bool>(idx: usize, r: f64, dr: f64) -> (f64, f64, f64, f64) {
    let [s_hi, s_lo, c_hi, c_lo] = SINCOS64.0[idx];

    let r2 = r * r;
    let p_sin = mla::<HW>(r2, SIN_C7, SIN_C5);
    let p_sin = mla::<HW>(r2, p_sin, SIN_C3);
    let s_tail = mla::<HW>(r * r2, p_sin, dr);

    let p_cos = mla::<HW>(r2, COS_C6, COS_C4);
    let p_cos = mla::<HW>(r2, p_cos, -0.5);
    let c_m1 = mla::<HW>(r2, p_cos, -r * dr);

    // sin(a + r) = s_hi + c_hi * r + ...
    let cr_hi = c_hi * r;
    let cr_lo = mul_err_approx::<HW>(c_hi, r, cr_hi);
    let sh = s_hi + cr_hi;
    let st_lo = (s_hi - sh) + cr_hi;
    let s_base = (st_lo + cr_lo) + mla::<HW>(c_lo, r, s_lo);
    let sl = mla::<HW>(c_hi, s_tail, mla::<HW>(s_hi, c_m1, s_base));

    // cos(a + r) = c_hi - s_hi * r + ...
    let sr_hi = s_hi * r;
    let sr_lo = mul_err_approx::<HW>(s_hi, r, sr_hi);
    let ch = c_hi - sr_hi;
    let ct_lo = (c_hi - ch) - sr_hi;
    let c_base = (ct_lo - sr_lo) + mla::<HW>(-s_lo, r, c_lo);
    let cl = mla::<HW>(-s_hi, s_tail, mla::<HW>(c_hi, c_m1, c_base));

    (sh, sl, ch, cl)
}

// ---- Public entry points: sin, cos, sincos ----

#[inline(always)]
fn sin_large_body<const HW: bool, const DIR: bool>(x: f64, ax: u64) -> f64 {
    if ax >= EXP_MASK {
        return super::domain_nan(x);
    }
    if !DIR && !rounds_to_nearest() {
        return sin_large_body::<HW, true>(x, ax);
    }
    let (k, r, dr) = reduce_ph_u64::<HW>(x);
    eval_sin64::<HW, DIR>(k, r, dr)
}

#[cold]
#[inline(never)]
fn sin_large_soft<const DIR: bool>(x: f64, ax: u64) -> f64 {
    sin_large_body::<false, DIR>(x, ax)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[cold]
#[inline(never)]
#[target_feature(enable = "fma")]
unsafe fn sin_large_fma<const DIR: bool>(x: f64, ax: u64) -> f64 {
    sin_large_body::<true, DIR>(x, ax)
}

#[cfg(target_arch = "aarch64")]
#[cold]
#[inline(never)]
fn sin_large_hw<const DIR: bool>(x: f64, ax: u64) -> f64 {
    sin_large_body::<true, DIR>(x, ax)
}

#[cold]
#[inline(never)]
fn sin_directed_soft(x: f64) -> f64 {
    sin_impl::<false, true>(x)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[cold]
#[inline(never)]
#[target_feature(enable = "fma")]
unsafe fn sin_directed_fma(x: f64) -> f64 {
    sin_impl::<true, true>(x)
}

#[cfg(target_arch = "aarch64")]
#[cold]
#[inline(never)]
fn sin_directed_hw(x: f64) -> f64 {
    sin_impl::<true, true>(x)
}

#[inline(always)]
fn sin_impl<const HW: bool, const DIR: bool>(x: f64) -> f64 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax < 0x3e50_0000_0000_0000 {
        if ax != 0 && ax < f64::MIN_POSITIVE.to_bits() {
            super::utils::raise_underflow();
        }
        return x;
    }
    if ax >= FAST_LIMIT {
        if HW {
            #[cfg(any(
                target_arch = "x86_64",
                all(target_arch = "x86", target_feature = "sse2")
            ))]
            // SAFETY: HW is true only when FMA is available.
            return unsafe { sin_large_fma::<DIR>(x, ax) };
            #[cfg(target_arch = "aarch64")]
            return sin_large_hw::<DIR>(x, ax);
        }
        return sin_large_soft::<DIR>(x, ax);
    }
    if !DIR && !rounds_to_nearest() {
        if HW {
            #[cfg(any(
                target_arch = "x86_64",
                all(target_arch = "x86", target_feature = "sse2")
            ))]
            // SAFETY: HW is true only when FMA is available.
            return unsafe { sin_directed_fma(x) };
            #[cfg(target_arch = "aarch64")]
            return sin_directed_hw(x);
        }
        return sin_directed_soft(x);
    }
    let (k, r, dr) = reduce_fast::<HW, DIR>(x);
    eval_sin64::<HW, DIR>(k, r, dr)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn sin_fma(x: f64) -> f64 {
    sin_impl::<true, false>(x)
}

#[inline(always)]
fn sin_nearest<const HW: bool>(x: f64) -> f64 {
    sin_impl::<HW, false>(x)
}

#[inline(always)]
pub(super) fn sin(x: f64) -> f64 {
    dispatch_fma!(sin_nearest, sin_fma, x)
}

#[inline(always)]
fn cos_large_body<const HW: bool, const DIR: bool>(x: f64, ax: u64) -> f64 {
    if ax >= EXP_MASK {
        return super::domain_nan(x);
    }
    if !DIR && !rounds_to_nearest() {
        return cos_large_body::<HW, true>(x, ax);
    }
    let (k, r, dr) = reduce_ph_u64::<HW>(x);
    eval_sin64::<HW, DIR>(k.wrapping_add(32), r, dr)
}

#[cold]
#[inline(never)]
fn cos_large_soft<const DIR: bool>(x: f64, ax: u64) -> f64 {
    cos_large_body::<false, DIR>(x, ax)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[cold]
#[inline(never)]
#[target_feature(enable = "fma")]
unsafe fn cos_large_fma<const DIR: bool>(x: f64, ax: u64) -> f64 {
    cos_large_body::<true, DIR>(x, ax)
}

#[cfg(target_arch = "aarch64")]
#[cold]
#[inline(never)]
fn cos_large_hw<const DIR: bool>(x: f64, ax: u64) -> f64 {
    cos_large_body::<true, DIR>(x, ax)
}

#[cold]
#[inline(never)]
fn cos_directed_soft(x: f64) -> f64 {
    cos_impl::<false, true>(x)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[cold]
#[inline(never)]
#[target_feature(enable = "fma")]
unsafe fn cos_directed_fma(x: f64) -> f64 {
    cos_impl::<true, true>(x)
}

#[cfg(target_arch = "aarch64")]
#[cold]
#[inline(never)]
fn cos_directed_hw(x: f64) -> f64 {
    cos_impl::<true, true>(x)
}

#[inline(always)]
fn cos_impl<const HW: bool, const DIR: bool>(x: f64) -> f64 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax < 0x3e40_0000_0000_0000 {
        return 1.0;
    }
    if ax >= FAST_LIMIT {
        if HW {
            #[cfg(any(
                target_arch = "x86_64",
                all(target_arch = "x86", target_feature = "sse2")
            ))]
            // SAFETY: HW is true only when FMA is available.
            return unsafe { cos_large_fma::<DIR>(x, ax) };
            #[cfg(target_arch = "aarch64")]
            return cos_large_hw::<DIR>(x, ax);
        }
        return cos_large_soft::<DIR>(x, ax);
    }
    if !DIR && !rounds_to_nearest() {
        if HW {
            #[cfg(any(
                target_arch = "x86_64",
                all(target_arch = "x86", target_feature = "sse2")
            ))]
            // SAFETY: HW is true only when FMA is available.
            return unsafe { cos_directed_fma(x) };
            #[cfg(target_arch = "aarch64")]
            return cos_directed_hw(x);
        }
        return cos_directed_soft(x);
    }
    let (k, r, dr) = reduce_fast::<HW, DIR>(x);
    eval_sin64::<HW, DIR>(k.wrapping_add(32), r, dr)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn cos_fma(x: f64) -> f64 {
    cos_impl::<true, false>(x)
}

#[inline(always)]
fn cos_nearest<const HW: bool>(x: f64) -> f64 {
    cos_impl::<HW, false>(x)
}

#[inline(always)]
pub(super) fn cos(x: f64) -> f64 {
    dispatch_fma!(cos_nearest, cos_fma, x)
}

#[inline(always)]
fn sincos_large_body<const HW: bool, const DIR: bool>(x: f64, ax: u64) -> (f64, f64) {
    if ax >= EXP_MASK {
        let nan = super::domain_nan(x);
        return (nan, nan);
    }
    if !DIR && !rounds_to_nearest() {
        return sincos_large_body::<HW, true>(x, ax);
    }
    let (k, r, dr) = reduce_ph_u64::<HW>(x);
    let sign = ((k & 64) as u64) << 57;
    let (sh, sl, ch, cl) = eval_sincos_dd::<HW>(k & 63, r, dr);
    let s = f64::from_bits(add_nearest::<DIR>(sh, sl).to_bits() ^ sign);
    let c = f64::from_bits(add_nearest::<DIR>(ch, cl).to_bits() ^ sign);
    (s, c)
}

#[cold]
#[inline(never)]
fn sincos_large_soft<const DIR: bool>(x: f64, ax: u64) -> (f64, f64) {
    sincos_large_body::<false, DIR>(x, ax)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[cold]
#[inline(never)]
#[target_feature(enable = "fma")]
unsafe fn sincos_large_fma<const DIR: bool>(x: f64, ax: u64) -> (f64, f64) {
    sincos_large_body::<true, DIR>(x, ax)
}

#[cfg(target_arch = "aarch64")]
#[cold]
#[inline(never)]
fn sincos_large_hw<const DIR: bool>(x: f64, ax: u64) -> (f64, f64) {
    sincos_large_body::<true, DIR>(x, ax)
}

#[cold]
#[inline(never)]
fn sincos_directed_soft(x: f64) -> (f64, f64) {
    sincos_impl::<false, true>(x)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[cold]
#[inline(never)]
#[target_feature(enable = "fma")]
unsafe fn sincos_directed_fma(x: f64) -> (f64, f64) {
    sincos_impl::<true, true>(x)
}

#[cfg(target_arch = "aarch64")]
#[cold]
#[inline(never)]
fn sincos_directed_hw(x: f64) -> (f64, f64) {
    sincos_impl::<true, true>(x)
}

#[inline(always)]
fn sincos_impl<const HW: bool, const DIR: bool>(x: f64) -> (f64, f64) {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax < 0x3e50_0000_0000_0000 {
        if ax != 0 && ax < f64::MIN_POSITIVE.to_bits() {
            super::utils::raise_underflow();
        }
        let c = if ax < 0x3e40_0000_0000_0000 {
            1.0
        } else {
            if !DIR && !rounds_to_nearest() {
                if HW {
                    #[cfg(any(
                        target_arch = "x86_64",
                        all(target_arch = "x86", target_feature = "sse2")
                    ))]
                    // SAFETY: HW is true only when FMA is available.
                    return unsafe { sincos_directed_fma(x) };
                    #[cfg(target_arch = "aarch64")]
                    return sincos_directed_hw(x);
                }
                return sincos_directed_soft(x);
            }
            eval_sin64::<HW, DIR>(32, x, 0.0)
        };
        return (x, c);
    }
    if ax >= FAST_LIMIT {
        if HW {
            #[cfg(any(
                target_arch = "x86_64",
                all(target_arch = "x86", target_feature = "sse2")
            ))]
            // SAFETY: HW is true only when FMA is available.
            return unsafe { sincos_large_fma::<DIR>(x, ax) };
            #[cfg(target_arch = "aarch64")]
            return sincos_large_hw::<DIR>(x, ax);
        }
        return sincos_large_soft::<DIR>(x, ax);
    }
    if !DIR && !rounds_to_nearest() {
        if HW {
            #[cfg(any(
                target_arch = "x86_64",
                all(target_arch = "x86", target_feature = "sse2")
            ))]
            // SAFETY: HW is true only when FMA is available.
            return unsafe { sincos_directed_fma(x) };
            #[cfg(target_arch = "aarch64")]
            return sincos_directed_hw(x);
        }
        return sincos_directed_soft(x);
    }
    let (k, r, dr) = reduce_fast::<HW, DIR>(x);
    let sign = ((k & 64) as u64) << 57;
    let (sh, sl, ch, cl) = eval_sincos_dd::<HW>(k & 63, r, dr);
    let s = f64::from_bits(add_nearest::<DIR>(sh, sl).to_bits() ^ sign);
    let c = f64::from_bits(add_nearest::<DIR>(ch, cl).to_bits() ^ sign);
    (s, c)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn sincos_fma(x: f64) -> (f64, f64) {
    sincos_impl::<true, false>(x)
}

#[inline(always)]
fn sincos_nearest<const HW: bool>(x: f64) -> (f64, f64) {
    sincos_impl::<HW, false>(x)
}

/// `(sin(x), cos(x))`, sharing the argument reduction and table lookup.
#[inline(always)]
pub fn sincos(x: f64) -> (f64, f64) {
    dispatch_fma!(sincos_nearest, sincos_fma, x)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Verify large argument reduction across the band `2^20 * pi/2 < |x| < 2^23`
    /// and extreme cancellation cases near multiples of pi/2.
    #[test]
    fn large_reduction_band_is_correct() {
        // (x, sin, cos, tan) as correctly rounded bits, from MPFR.
        let cases: [(f64, u64, u64, u64); 6] = [
            (
                1700000.0,
                0x3fe2468b4fe40abc,
                0xbfea44969d28fe08,
                0xbfe6437a03a84f09,
            ),
            (
                -2000000.0,
                0x3fe4fb9c969ba6ef,
                0x3fe82908d6687144,
                0x3febcaa1b8b65645,
            ),
            (
                4000000.0,
                0xbfefaf3b3a27faf1,
                0x3fc1ee0f022432c4,
                0xc01c462a5918b048,
            ),
            (
                8000000.0,
                0xbfd1c0cd9ba85507,
                0xbfeebe84a1ce54b3,
                0x3fd27a71171f52b9,
            ),
            (
                8388607.0,
                0x3fefc14a7f82c4ee,
                0xbfbf9d6bdd62473d,
                0xc02012273d4500b4,
            ),
            (
                -3141590.0,
                0x3fde01d927938938,
                0xbfec43c18d73df8b,
                0xbfe0fc85d87ee600,
            ),
        ];
        for (x, s, c, t) in cases {
            assert_eq!(sin(x).to_bits(), s, "sin({x})");
            assert_eq!(cos(x).to_bits(), c, "cos({x})");
            assert_eq!(crate::math::tan(x).to_bits(), t, "tan({x})");
            assert_eq!(sincos(x), (sin(x), cos(x)), "sincos({x})");
        }
        let lo = f64::from_bits(0x4139_21fc_0000_0000);
        let hi = f64::from_bits(0x415f_ffff_ffff_ffff);
        let mut x = lo;
        while x <= hi {
            let (s, c) = sincos(x);
            assert!((s * s + c * c - 1.0).abs() < 1e-15, "sincos({x})");
            x = f64::from_bits(x.to_bits() + 0x0000_0123_4567_89ab);
        }
    }

    #[test]
    fn deep_cancellation_and_seam_cases() {
        // Includes Kahan/Ng worst-case near-multiple of pi/2 (~61 bits of
        // cancellation, exercising reduce_ph_deep), sh == 0 boundaries,
        // f64::MAX, FAST_LIMIT seam, and nearest f64 to pi/2 and pi.
        let cases: [(u64, u64, u64, u64); 11] = [
            (
                0x7506ac5b262ca1ff,
                0x3ff0000000000000,
                0xbc214ae72e6ba22f,
                0xc3bd9ba9a7975636,
            ),
            (
                0x6146ac5b262ca1ff,
                0x3fedef4dc617c805,
                0xbfd69e8eb316426f,
                0xc0052cb3fc5ac95e,
            ),
            (
                0x7fe921fb54442d18,
                0x3fe85bd7e7a60dc2,
                0xbfe4c08b34d42540,
                0xbff2c7de7630721f,
            ),
            (
                0x4350000000000000,
                0x3fecb6f75f360b74,
                0xbfdc3f1688d11440,
                0xc00043e77b07c4df,
            ),
            (
                0x4750000000000000,
                0xbfe8b5aa134fb8a8,
                0x3fe455451654fcdc,
                0xbff371a1f498483d,
            ),
            (
                0x4b50000000000000,
                0x3fb9df0eaf16a01d,
                0x3fefd60f50898595,
                0x3fba0123bc0207e2,
            ),
            (
                0x7fefffffffffffff,
                0x3f7452fc98b34e97,
                0xbfefffe62ecfab75,
                0xbf74530cfe729484,
            ),
            (
                0x3ff921fb54442d18,
                0x3ff0000000000000,
                0x3c91a62633145c07,
                0x434d02967c31cdb5,
            ),
            (
                0x400921fb54442d18,
                0x3ca1a62633145c07,
                0xbff0000000000000,
                0xbca1a62633145c07,
            ),
            (
                0x40f0000000000000,
                0x3fe62566735b8513,
                0xbfe719453109288b,
                0xbfeeae2708cf5425,
            ),
            (
                0x40efffffffffffff,
                0x3fe62566735c3ddd,
                0xbfe7194531087760,
                0xbfeeae2708d13f77,
            ),
        ];
        for (xb, sb, cb, tb) in cases {
            let x = f64::from_bits(xb);
            assert_eq!(sin(x).to_bits(), sb, "sin({xb:#018x})");
            assert_eq!(cos(x).to_bits(), cb, "cos({xb:#018x})");
            assert_eq!(crate::math::tan(x).to_bits(), tb, "tan({xb:#018x})");
            assert_eq!(sincos(x), (sin(x), cos(x)), "sincos({xb:#018x})");
            let nx = -x;
            assert_eq!(sin(nx).to_bits(), sb ^ SIGN_BIT, "sin(-{xb:#018x})");
            assert_eq!(cos(nx).to_bits(), cb, "cos(-{xb:#018x})");
            assert_eq!(
                crate::math::tan(nx).to_bits(),
                tb ^ SIGN_BIT,
                "tan(-{xb:#018x})"
            );
        }
    }

    #[test]
    fn test_sin_cos_identity() {
        for i in 0..1000 {
            let x = (i as f64) * 0.1;
            let s = sin(x);
            let c = cos(x);
            let identity = s * s + c * c;
            assert!(
                (identity - 1.0).abs() < 1e-15,
                "Identity failed for x={x}: got {identity}"
            );
        }
    }
}
