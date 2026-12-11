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

use super::trig_data::{
    COS_C4, COS_C6, HALF_STEP, INV_STEP, SIN_C3, SIN_C5, SIN_C7, SINCOS64, STEP_F_HI, STEP_F_LO,
    STEP_HI, STEP_LO, STEP_MID, TWO_OVER_PI_U64,
};
use super::utils::{round_tiny, rounds_to_nearest};
use super::{mla, mul_err};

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
    let r_lo = mul_err::<HW>(f_hi, STEP_F_HI, r_hi) + mla::<HW>(f_hi, STEP_F_LO, f_lo * STEP_F_HI);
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
fn eval_sin64<const HW: bool>(k: usize, r: f64, dr: f64) -> f64 {
    let idx = k & 63;
    let sign = ((k & 64) as u64) << 57;
    let [s_hi, s_lo, c_hi, c_lo] = SINCOS64.0[idx];

    let r2 = r * r;
    let cr_hi = c_hi * r;
    let cr_lo = mul_err::<HW>(c_hi, r, cr_hi);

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
    let res = t_hi + cor;
    f64::from_bits(res.to_bits() ^ sign)
}

/// Evaluate `(sin, cos)` simultaneously for `k * pi/64 + r + dr` with
/// `|r| <= pi / 128` in round-to-nearest mode.
#[inline(always)]
fn eval_sincos64<const HW: bool>(k: usize, r: f64, dr: f64) -> (f64, f64) {
    let idx = k & 63;
    let sign = ((k & 64) as u64) << 57;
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
    let cr_lo = mul_err::<HW>(c_hi, r, cr_hi);
    let sh = s_hi + cr_hi;
    let st_lo = (s_hi - sh) + cr_hi;
    let s_base = (st_lo + cr_lo) + mla::<HW>(c_lo, r, s_lo);
    let sl = mla::<HW>(c_hi, s_tail, mla::<HW>(s_hi, c_m1, s_base));

    // cos(a + r) = c_hi - s_hi * r + ...
    let sr_hi = s_hi * r;
    let sr_lo = mul_err::<HW>(s_hi, r, sr_hi);
    let ch = c_hi - sr_hi;
    let ct_lo = (c_hi - ch) - sr_hi;
    let c_base = (ct_lo - sr_lo) + mla::<HW>(-s_lo, r, c_lo);
    let cl = mla::<HW>(-s_hi, s_tail, mla::<HW>(c_hi, c_m1, c_base));

    let s = f64::from_bits((sh + sl).to_bits() ^ sign);
    let c = f64::from_bits((ch + cl).to_bits() ^ sign);
    (s, c)
}

/// 5-limb (320-bit) Payne-Hanek reduction returning `(k_mod128, (f0, f1, f2))`
/// such that `x = (k + f0 + f1 + f2) * (pi / 64)` (mod `2*pi`) with `|f| <= 0.5`
/// to ~159 bits of precision, for cold triple-double Bessel root cancellation.
#[cold]
#[inline(never)]
pub(super) fn reduce_ph_frac_td(x: f64) -> (usize, (f64, f64, f64)) {
    let bits = x.to_bits();
    let neg_x = (bits >> 63) != 0;
    let exp = ((bits >> 52) & 0x7ff) as usize;
    let m = (bits & ((1u64 << 52) - 1)) | (1u64 << 52);
    debug_assert!((1013..2047).contains(&exp));
    let bit_pos = exp - 1013;
    let idx = bit_pos >> 6;
    let sh = (bit_pos & 63) as u32;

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
    let mut k = (q_floor + round_up) & 127;
    let neg_f = round_up != 0;
    let (u_hi, u_lo) = if neg_f {
        let (lo, borrow) = 0u128.overflowing_sub(f_lo);
        let hi = 0u128.wrapping_sub(f_hi).wrapping_sub(borrow as u128);
        (hi, lo)
    } else {
        (f_hi, f_lo)
    };

    // Normalize (u_hi, u_lo) to have MSB at bit 127 of `n_hi`, tracking total leading zeros `lz`.
    let (n_hi, n_lo, lz) = if u_hi != 0 {
        let z = u_hi.leading_zeros();
        if z == 0 {
            (u_hi, u_lo, 0)
        } else {
            ((u_hi << z) | (u_lo >> (128 - z)), u_lo << z, z)
        }
    } else if u_lo != 0 {
        let z = u_lo.leading_zeros();
        (u_lo << z, 0u128, 128 + z)
    } else {
        if neg_x {
            k = k.wrapping_neg() & 127;
        }
        return (k, (0.0, 0.0, 0.0));
    };

    // Extract three non-overlapping 53-bit chunks from the 256-bit normalized fraction:
    // chunk0: bits [127..75] of n_hi -> scale 2^(-53 - lz)
    // chunk1: bits [74..22] of n_hi  -> scale 2^(-106 - lz)
    // chunk2: bits [21..0] of n_hi concatenated with top 31 bits of n_lo -> scale 2^(-159 - lz)
    let mask53 = (1u64 << 53) - 1;
    let c0 = (n_hi >> 75) as u64;
    let c1 = ((n_hi >> 22) as u64) & mask53;
    let c2 = ((((n_hi as u64) & ((1u64 << 22) - 1)) << 31) | ((n_lo >> 97) as u64)) & mask53;

    let f0 = f64::from_bits(c0 + (((1021 - lz) as u64) << 52));
    let f1 = (c1 as f64) * f64::from_bits(((1023 - 106 - lz) as u64) << 52);
    let f2 = (c2 as f64) * f64::from_bits(((1023 - 159 - lz) as u64) << 52);

    let flip = neg_f ^ neg_x;
    if neg_x {
        k = k.wrapping_neg() & 127;
    }
    if flip {
        (k, (-f0, -f1, -f2))
    } else {
        (k, (f0, f1, f2))
    }
}

/// Evaluate `((sin_hi, sin_lo), (cos_hi, cos_lo))` in full ~105-bit double-double
/// form for `k * pi/64 + r + dr` with `|r| <= pi / 128`, with half-turn sign applied
/// to both components so final `hi + lo` honors all four IEEE 754 rounding modes.
#[inline(always)]
pub(super) fn eval_sincos64_dd<const HW: bool>(
    k: usize,
    r: f64,
    dr: f64,
) -> ((f64, f64), (f64, f64)) {
    let idx = k & 63;
    let sign = ((k & 64) as u64) << 57;
    let [s_hi, s_lo, c_hi, c_lo] = SINCOS64.0[idx];

    let dd_add = |a: (f64, f64), b: (f64, f64)| -> (f64, f64) {
        let (s, e) = super::two_sum(a.0, b.0);
        super::two_sum(s, e + (a.1 + b.1))
    };
    let dd_mul = |a: (f64, f64), b: (f64, f64)| -> (f64, f64) {
        let p = a.0 * b.0;
        let pe = mul_err::<HW>(a.0, b.0, p);
        super::two_sum(p, pe + mla::<HW>(a.0, b.1, a.1 * b.0))
    };

    const S3: (f64, f64) = (
        f64::from_bits(0xbfc5_5555_5555_5555),
        f64::from_bits(0xbc65_5555_5555_5555),
    );
    const S5: (f64, f64) = (
        f64::from_bits(0x3f81_1111_1111_1111),
        f64::from_bits(0x3c01_1111_1111_1111),
    );
    const C4: (f64, f64) = (
        f64::from_bits(0x3fa5_5555_5555_5555),
        f64::from_bits(0x3c45_5555_5555_5555),
    );
    const C6: (f64, f64) = (
        f64::from_bits(0xbf56_c16c_16c1_6c17),
        f64::from_bits(0x3bef_49f4_9f49_f49f),
    );
    const S7: f64 = -1.0 / 5040.0;
    const S9: f64 = 1.0 / 362_880.0;
    const C8: f64 = 1.0 / 40_320.0;
    const C10: f64 = -1.0 / 3_628_800.0;

    let r_dd = (r, dr);
    let r2 = dd_mul(r_dd, r_dd);
    let r3 = dd_mul(r_dd, r2);
    let r4 = dd_mul(r2, r2);

    let ps = dd_add(S5, dd_mul(r2, (mla::<HW>(r2.0, S9, S7), 0.0)));
    let ps = dd_add(S3, dd_mul(r2, ps));
    let sin_r = dd_add(r_dd, dd_mul(r3, ps));

    let pc = dd_add(C6, dd_mul(r2, (mla::<HW>(r2.0, C10, C8), 0.0)));
    let pc = dd_add(C4, dd_mul(r2, pc));
    let cos_m1 = dd_add((-0.5 * r2.0, -0.5 * r2.1), dd_mul(r4, pc));
    let cos_r = if cos_m1.0.abs() < f64::from_bits(0x3c90_0000_0000_0000) {
        (1.0, cos_m1.0)
    } else {
        dd_add((1.0, 0.0), cos_m1)
    };

    let (sin_t, cos_t) = if idx == 0 {
        (sin_r, cos_r)
    } else if idx == 32 {
        (cos_r, (-sin_r.0, -sin_r.1))
    } else {
        let s_k = (s_hi, s_lo);
        let c_k = (c_hi, c_lo);
        (
            dd_add(dd_mul(s_k, cos_r), dd_mul(c_k, sin_r)),
            dd_add(dd_mul(c_k, cos_r), dd_mul((-s_hi, -s_lo), sin_r)),
        )
    };

    let apply_sign = |v: f64| f64::from_bits(v.to_bits() ^ sign);
    (
        (apply_sign(sin_t.0), apply_sign(sin_t.1)),
        (apply_sign(cos_t.0), apply_sign(cos_t.1)),
    )
}

/// Reduce any finite `x` (`|x| >= 2^-27`) and return `((sin_hi, sin_lo), (cos_hi, cos_lo))`
/// to ~104 bits in every rounding mode.
#[inline(always)]
pub(super) fn sincos_dd_any<const HW: bool>(x: f64) -> ((f64, f64), (f64, f64)) {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax < 0x3f50_0000_0000_0000 {
        // |x| < 2^-10 < pi / 128: no range reduction needed.
        eval_sincos64_dd::<HW>(0, x, 0.0)
    } else {
        let (k, r, dr) = reduce_ph_u64::<HW>(x);
        eval_sincos64_dd::<HW>(k, r, dr)
    }
}

/// Reduce `x` (finite, non-negative, `x >= 2^-10`) modulo `pi / 64`, add `k_shift`
/// steps of `pi / 64`, and return `((sin_hi, sin_lo), (cos_hi, cos_lo))` in full
/// ~105-bit double-double form across the entire finite `f64` range.
#[inline(always)]
pub(super) fn reduce_and_sincos_shifted_dd<const HW: bool>(
    x: f64,
    k_shift: usize,
) -> ((f64, f64), (f64, f64)) {
    let (k, r, dr) = reduce_ph_u64::<HW>(x);
    eval_sincos64_dd::<HW>(k.wrapping_add(k_shift) & 127, r, dr)
}

/// Defines a `#[cold] #[inline(never)]` `{soft, fma, hw}` wrapper triplet and
/// an `#[inline(always)]` dispatcher `fn $dispatch<const HW: bool>(...)` that
/// invokes `$body::<HW>(...)` while keeping `#[target_feature(enable = "fma")]`
/// on x86 cold callees (avoiding AVX-SSE transitions).
macro_rules! cold_trig_dispatch {
    ($dispatch:ident, $soft:ident, $fma:ident, $hw:ident, $body:ident ($($arg:ident : $ty:ty),*) -> $ret:ty) => {
        #[cold]
        #[inline(never)]
        fn $soft($($arg: $ty),*) -> $ret {
            $body::<false>($($arg),*)
        }

        #[cfg(any(
            target_arch = "x86_64",
            all(target_arch = "x86", target_feature = "sse2")
        ))]
        #[cold]
        #[inline(never)]
        #[target_feature(enable = "fma")]
        unsafe fn $fma($($arg: $ty),*) -> $ret {
            $body::<true>($($arg),*)
        }

        #[cfg(target_arch = "aarch64")]
        #[cold]
        #[inline(never)]
        fn $hw($($arg: $ty),*) -> $ret {
            $body::<true>($($arg),*)
        }

        #[inline(always)]
        fn $dispatch<const HW: bool>($($arg: $ty),*) -> $ret {
            if HW {
                #[cfg(any(
                    target_arch = "x86_64",
                    all(target_arch = "x86", target_feature = "sse2")
                ))]
                // SAFETY: HW is true only when FMA is available.
                return unsafe { $fma($($arg),*) };
                #[cfg(target_arch = "aarch64")]
                return $hw($($arg),*);
            }
            $soft($($arg),*)
        }
    };
}
pub(super) use cold_trig_dispatch;

// ---- Public entry points: sin, cos, sincos ----

#[inline(always)]
fn sin_large_body<const HW: bool>(x: f64, ax: u64) -> f64 {
    if ax >= EXP_MASK {
        return super::domain_nan(x);
    }
    let (k, r, dr) = reduce_ph_u64::<HW>(x);
    if rounds_to_nearest() {
        eval_sin64::<HW>(k, r, dr)
    } else {
        let (s, _) = eval_sincos64_dd::<HW>(k, r, dr);
        s.0 + s.1
    }
}

#[inline(always)]
fn sin_directed_body<const HW: bool>(x: f64) -> f64 {
    let (s, _) = sincos_dd_any::<HW>(x);
    s.0 + s.1
}

cold_trig_dispatch!(sin_large, sin_large_soft, sin_large_fma, sin_large_hw, sin_large_body(x: f64, ax: u64) -> f64);
cold_trig_dispatch!(sin_directed, sin_directed_soft, sin_directed_fma, sin_directed_hw, sin_directed_body(x: f64) -> f64);

#[inline(always)]
fn sin_impl<const HW: bool>(x: f64) -> f64 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax < 0x3e50_0000_0000_0000 {
        if ax == 0 {
            return x;
        }
        if !rounds_to_nearest() {
            return round_tiny(x, -x);
        }
        if ax < f64::MIN_POSITIVE.to_bits() {
            super::utils::raise_underflow();
        }
        return x;
    }
    if ax >= FAST_LIMIT {
        return sin_large::<HW>(x, ax);
    }
    if !rounds_to_nearest() {
        return sin_directed::<HW>(x);
    }
    let (k, r, dr) = reduce_fast::<HW, false>(x);
    eval_sin64::<HW>(k, r, dr)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn sin_fma(x: f64) -> f64 {
    sin_impl::<true>(x)
}

#[inline(always)]
pub(super) fn sin(x: f64) -> f64 {
    dispatch_fma!(sin_impl, sin_fma, x)
}

#[inline(always)]
fn cos_large_body<const HW: bool>(x: f64, ax: u64) -> f64 {
    if ax >= EXP_MASK {
        return super::domain_nan(x);
    }
    let (k, r, dr) = reduce_ph_u64::<HW>(x);
    if rounds_to_nearest() {
        eval_sin64::<HW>(k.wrapping_add(32), r, dr)
    } else {
        let (_, c) = eval_sincos64_dd::<HW>(k, r, dr);
        c.0 + c.1
    }
}

#[inline(always)]
fn cos_directed_body<const HW: bool>(x: f64) -> f64 {
    let (_, c) = sincos_dd_any::<HW>(x);
    c.0 + c.1
}

cold_trig_dispatch!(cos_large, cos_large_soft, cos_large_fma, cos_large_hw, cos_large_body(x: f64, ax: u64) -> f64);
cold_trig_dispatch!(cos_directed, cos_directed_soft, cos_directed_fma, cos_directed_hw, cos_directed_body(x: f64) -> f64);

#[inline(always)]
fn cos_impl<const HW: bool>(x: f64) -> f64 {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax < 0x3e40_0000_0000_0000 {
        if ax == 0 {
            return 1.0;
        }
        if !rounds_to_nearest() {
            return round_tiny(1.0, -1.0);
        }
        return 1.0;
    }
    if ax >= FAST_LIMIT {
        return cos_large::<HW>(x, ax);
    }
    if !rounds_to_nearest() {
        return cos_directed::<HW>(x);
    }
    let (k, r, dr) = reduce_fast::<HW, false>(x);
    eval_sin64::<HW>(k.wrapping_add(32), r, dr)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn cos_fma(x: f64) -> f64 {
    cos_impl::<true>(x)
}

#[inline(always)]
pub(super) fn cos(x: f64) -> f64 {
    dispatch_fma!(cos_impl, cos_fma, x)
}

#[inline(always)]
fn sincos_large_body<const HW: bool>(x: f64, ax: u64) -> (f64, f64) {
    if ax >= EXP_MASK {
        let nan = super::domain_nan(x);
        return (nan, nan);
    }
    let (k, r, dr) = reduce_ph_u64::<HW>(x);
    if rounds_to_nearest() {
        eval_sincos64::<HW>(k, r, dr)
    } else {
        let (s, c) = eval_sincos64_dd::<HW>(k, r, dr);
        (s.0 + s.1, c.0 + c.1)
    }
}

#[inline(always)]
fn sincos_directed_body<const HW: bool>(x: f64) -> (f64, f64) {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax < 0x3e50_0000_0000_0000 {
        let s = round_tiny(x, -x);
        let c = if ax < 0x3e40_0000_0000_0000 {
            round_tiny(1.0, -1.0)
        } else {
            let (_, c_dd) = eval_sincos64_dd::<HW>(0, x, 0.0);
            c_dd.0 + c_dd.1
        };
        return (s, c);
    }
    let (s, c) = sincos_dd_any::<HW>(x);
    (s.0 + s.1, c.0 + c.1)
}

cold_trig_dispatch!(sincos_large, sincos_large_soft, sincos_large_fma, sincos_large_hw, sincos_large_body(x: f64, ax: u64) -> (f64, f64));
cold_trig_dispatch!(sincos_directed, sincos_directed_soft, sincos_directed_fma, sincos_directed_hw, sincos_directed_body(x: f64) -> (f64, f64));

#[inline(always)]
fn sincos_impl<const HW: bool>(x: f64) -> (f64, f64) {
    let ax = x.to_bits() & !SIGN_BIT;
    if ax < 0x3e50_0000_0000_0000 {
        if ax == 0 {
            return (x, 1.0);
        }
        if !rounds_to_nearest() {
            return sincos_directed::<HW>(x);
        }
        if ax < f64::MIN_POSITIVE.to_bits() {
            super::utils::raise_underflow();
        }
        let c = if ax < 0x3e40_0000_0000_0000 {
            1.0
        } else {
            eval_sin64::<HW>(32, x, 0.0)
        };
        return (x, c);
    }
    if ax >= FAST_LIMIT {
        return sincos_large::<HW>(x, ax);
    }
    if !rounds_to_nearest() {
        return sincos_directed::<HW>(x);
    }
    let (k, r, dr) = reduce_fast::<HW, false>(x);
    eval_sincos64::<HW>(k, r, dr)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn sincos_fma(x: f64) -> (f64, f64) {
    sincos_impl::<true>(x)
}

/// `(sin(x), cos(x))`, sharing the argument reduction and table lookup.
#[inline(always)]
pub fn sincos(x: f64) -> (f64, f64) {
    dispatch_fma!(sincos_impl, sincos_fma, x)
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
