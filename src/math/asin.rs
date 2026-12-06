//! asin(x) implementation, and the double-double core shared with acos.
//!
//! asin(s) = s g(s^2) with g(w) = asin(sqrt(w)) / sqrt(w), which is smooth
//! on [0, 1/4]: a degree-6 Taylor polynomial around the nearest w_j = j/256
//! (|w - w_j| <= 1/512) with the leading two terms in double-double.
//! - |x| < 1/2: asin(x) = x g(x^2), with no division or square root.
//! - |x| >= 1/2: asin(|x|) = pi/2 - 2 asin(s), s = sqrt(z), z = (1 - |x|)/2
//!   exact; g(z) is evaluated while the square root is in flight.
//!
//! The products and final sums are double-double, so the result is rounded
//! once. Directed rounding uses fixed-point arithmetic when the table
//! approximation straddles a rounding boundary.

use super::arc_precision::{finish, finish_half_angle};
use super::invtrig_data::ASIN_G;
#[cfg(target_arch = "x86_64")]
use super::invtrig_data::ASIN_G_GRID;
use super::utils::{mul_err_approx, round_constant_away, round_tiny, rounds_to_nearest, split_26};
use super::{PIO2_HI, PIO2_LO, fasttwosum, mla, residual, sqrt};

const TWO44: f64 = 17_592_186_044_416.0;
const SIGN: u64 = 1 << 63;

#[inline(always)]
fn square_residual<const HW: bool>(h: f64, z: f64) -> f64 {
    if HW {
        return residual::<HW>(h, h, z);
    }
    // The leading square and cross term are exact. The difference
    // z - hh^2 is exact by Sterbenz, and subtracting 2 hh hl leaves
    // a small multiple of the cross term's spacing.
    let (hh, hl) = split_26(h);
    ((z - hh * hh) - (hh + hh) * hl) - hl * hl
}

/// g(w) = asin(sqrt(w)) / sqrt(w) for w = wh + wl in [0, 1/4] (|wl| <=
/// ULP(wh)), as an unevaluated sum (h, l).
///
/// `s` is wh + 2^44 rounded (the caller may fold the addition into an
/// earlier operation): with ULP(2^44) = 2^-8 it rounds wh to c, a multiple
/// of 1/256, and its low mantissa bits are the table index j = 256 c in
/// 0..=64. In a directed rounding mode c can be a neighbour of the nearest
/// point; it is moved back, since the polynomial is accurate enough for
/// |wh - c| <= 1/512 but not for 1/256.
#[inline(always)]
fn asin_g_dd<const HW: bool, const RN: bool>(wh: f64, wl: f64, s: f64) -> (f64, f64) {
    let mut c = s - TWO44;
    let mut j = (s.to_bits() & 0x7f) as usize;
    let mut d = wh - c;
    // At distance at most half a step, the subtraction is exact by
    // Sterbenz (and also when c is zero). Include equality in this check:
    // a directed rounding can hide a slightly larger distance to c = 1/256
    // when wh is just below 1/512. At an exact tie either point works.
    if !RN && d.abs() >= 1.0 / 512.0 {
        (c, j) = nearest_point(wh, c, j);
        d = wh - c;
    }
    asin_g_at::<HW>(d, wl, j.min(64))
}

#[inline(always)]
fn asin_g_at<const HW: bool>(d: f64, wl: f64, j: usize) -> (f64, f64) {
    #[cfg(target_arch = "x86_64")]
    if HW {
        return asin_g_grid(d, wl, j);
    }
    let d2 = d * d;
    let g = &ASIN_G[j];
    // G2 + G3 d + ... + G6 d^4 (Estrin).
    let q = mla::<HW>(
        d2,
        mla::<HW>(d2, g[8], mla::<HW>(d, g[7], g[6])),
        mla::<HW>(d, g[5], g[4]),
    );
    // G0 + G1 d in double-double (G0 >= 1 > |G1 d|, so the fast two-sum is
    // exact); wl enters through the derivative G1 + 2 G2 d. The low
    // terms not depending on q are summed first, so only one operation
    // follows the polynomial.
    let low = wl * (g[2] + 2.0 * g[4] * d);
    let (hi, early) = if HW {
        let hi = mla::<HW>(g[2], d, g[0]);
        // Since g[0] and hi differ only by the small linear term, the
        // subtraction is exact. Recover the error of the first FMA.
        let e = mla::<HW>(g[2], d, g[0] - hi);
        (hi, e + (g[1] + mla::<HW>(g[3], d, low)))
    } else {
        let p1 = g[2] * d;
        let mut e = 0.0;
        let hi = fasttwosum(g[0], p1, &mut e);
        let early = e + (g[1] + (mul_err_approx::<HW>(g[2], d, p1) + mla::<HW>(g[3], d, low)));
        (hi, early)
    };
    (hi, mla::<HW>(d2, q, early))
}

#[cfg(target_arch = "x86_64")]
#[inline(always)]
fn asin_g_grid(d: f64, wl: f64, j: usize) -> (f64, f64) {
    // The bias rounds d to the 2^-14 grid in the active mode.
    // The slope is a multiple of 2^-11, making the product and its
    // sum with the leading constant exact on the 2^-25 grid.
    const BIAS: f64 = 412_316_860_416.0; // 1.5 * 2^38
    let dh = (d + BIAS) - BIAS;
    let dl = d - dh;
    let g = &ASIN_G_GRID[j];
    let hi = mla::<true>(g[2], dh, g[0]);
    let early = mla::<true>(g[2], dl, mla::<true>(g[3], d, g[1]));
    let d2 = d * d;
    let q = mla::<true>(
        d2,
        mla::<true>(d2, g[8], mla::<true>(d, g[7], g[6])),
        mla::<true>(d, g[5], g[4]),
    );
    let derivative = wl * mla::<true>(2.0 * g[4], d, g[2] + g[3]);
    (hi, mla::<true>(d2, q, early + derivative))
}

/// The table point next to c towards w (one step from c, which is one step
/// from the nearest point). Only a directed rounding mode (or a tie broken
/// the other way) leads here; as a branch the check adds no latency to the
/// common path, and inline it needs no call frame there (`cold` still lays
/// the common path out as the fall-through).
#[cold]
#[inline(always)]
fn nearest_point(w: f64, c: f64, j: usize) -> (f64, usize) {
    if w > c {
        (c + 1.0 / 256.0, j + 1)
    } else {
        (c - 1.0 / 256.0, j.saturating_sub(1))
    }
}

/// asin(a) for 2^-60 <= |a| < 1/2 as the unevaluated sum a g(a^2).
#[inline(always)]
pub(super) fn asin_small_dd<const HW: bool, const RN: bool>(a: f64) -> (f64, f64) {
    let p = a * a;
    let (gh, gl) = asin_g_dd::<HW, RN>(p, mul_err_approx::<HW>(a, a, p), mla::<HW>(a, a, TWO44));
    let h = a * gh;
    (h, mla::<HW>(a, gl, mul_err_approx::<HW>(a, gh, h)))
}

#[cfg(target_arch = "x86_64")]
#[inline(always)]
fn recip_sqrt_half(z: f64) -> f64 {
    use core::arch::x86_64::{_mm_cvtss_f32, _mm_rsqrt_ss, _mm_set_ss};
    // RSQRTSS has relative error at most 1.5 * 2^-12. The argument
    // 4 z is in [2^-52, 1], so binary32 conversion adds at most 2^-23
    // relative error before taking the reciprocal square root.
    // SAFETY: x86-64 always has SSE.
    f64::from(unsafe { _mm_cvtss_f32(_mm_rsqrt_ss(_mm_set_ss((4.0 * z) as f32))) })
}

/// asin(s) for s = sqrt((1 - a) / 2), 1/2 <= a < 1, as an unevaluated sum.
/// asin(a) = pi/2 - 2 asin(s) and acos(a) = 2 asin(s).
#[inline(always)]
pub(super) fn asin_half_angle_dd<const HW: bool>(a: f64) -> (f64, f64) {
    // z = (1 - a) / 2 is exact in every rounding mode.
    let z = mla::<HW>(-0.5, a, 0.5);
    // In this binade, the encoding is spaced by 2^-53. Round
    // z * 256 = distance * 2^-46 to the nearest index, ties upwards.
    let distance = 1.0f64.to_bits() - a.to_bits();
    let j = ((distance + (1 << 45)) >> 46) as u32;
    let d = z - f64::from(j) * (1.0 / 256.0);
    let (gh, gl) = asin_g_at::<HW>(d, 0.0, j.min(64) as usize);
    #[cfg(target_arch = "x86_64")]
    if HW {
        // Start the reciprocal estimate in parallel with the square root.
        // Only the small correction (z - sh^2) / (2 sh) uses the estimate.
        let scale = recip_sqrt_half(z) * gh;
        let sh = sqrt(z);
        let resid = square_residual::<HW>(sh, z);
        let h = sh * gh;
        let low = mla::<HW>(sh, gl, mul_err_approx::<HW>(sh, gh, h));
        return (h, mla::<HW>(resid, scale, low));
    }

    let sh = sqrt(z);
    // Dividing by 2 sh after the square root: dividing by 2 z while it is in
    // flight (sl = (z - sh^2) sh / (2 z)) shortened the latency a little but
    // cost more throughput, the divider being shared with the square root.
    let sl = square_residual::<HW>(sh, z) / (sh + sh);
    let h = sh * gh;
    (
        h,
        mla::<HW>(sh, gl, mul_err_approx::<HW>(sh, gh, h) + sl * gh),
    )
}

/// Arcsine, in [-pi/2, pi/2]; NaN for |x| > 1.
#[inline]
pub fn asin(x: f64) -> f64 {
    dispatch_fma!(asin_impl, asin_fma, x)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn asin_fma(x: f64) -> f64 {
    asin_impl::<true>(x)
}

#[inline(always)]
fn asin_impl<const HW: bool>(x: f64) -> f64 {
    let ux = x.to_bits();
    let ax = f64::from_bits(ux & !SIGN);
    let ix = (ax.to_bits() >> 32) as u32;
    if ix >= 0x3ff0_0000 {
        if ax == 1.0 {
            // +-pi/2 rounded in the current rounding mode without constant folding.
            return round_constant_away(PIO2_HI.copysign(x));
        }
        // NaN (returned quieted, payload kept) or |x| > 1 (INVALID).
        return super::domain_nan(x);
    }
    if ix < 0x3e50_0000 {
        // |x| < 2^-26: the correction is smaller than half an ULP.
        return round_tiny(x, x);
    }
    if ax >= 0.5 {
        return asin_large::<HW>(x, ax, ux);
    }
    if rounds_to_nearest() {
        asin_small::<HW, true>(x)
    } else {
        asin_small::<HW, false>(x)
    }
}

#[inline(always)]
fn asin_small<const HW: bool, const RN: bool>(x: f64) -> f64 {
    if HW && RN {
        let p = x * x;
        let (gh, gl) =
            asin_g_dd::<HW, RN>(p, mul_err_approx::<HW>(x, x, p), mla::<HW>(x, x, TWO44));
        return mla::<HW>(x, gh, x * gl);
    }
    let (h, l) = asin_small_dd::<HW, RN>(x);
    finish::<false, RN>(x, h, l)
}

#[inline(always)]
fn asin_large<const HW: bool>(x: f64, ax: f64, ux: u64) -> f64 {
    // Apply the sign before rounding pi/2 - 2 asin(s). Since
    // 2 asin(s) <= pi/3 < pi/2, the fast two-sum is exact.
    let (h, l) = asin_half_angle_dd::<HW>(ax);
    let sign = ux & SIGN;
    let scale = f64::from_bits((-2.0f64).to_bits() ^ sign);
    let pio2_hi = f64::from_bits(PIO2_HI.to_bits() ^ sign);
    let pio2_lo = f64::from_bits(PIO2_LO.to_bits() ^ sign);
    let mut e = 0.0;
    let rh = fasttwosum(pio2_hi, scale * h, &mut e);
    let rl = mla::<HW>(scale, l, e + pio2_lo);
    finish_half_angle::<false, HW>(x, rh, rl)
}
