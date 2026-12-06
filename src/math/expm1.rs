//! expm1(x) implementation.
//!
//! For |x| > 1, use exp's reduction x = (k N + i) ln2/N + r with N = 128
//! and 2^(i/N) = H_i (1 + T_i). With S = 2^k H_i (an exact
//! double) and 1 + w = (1 + T_i)(1 + q), q = e^r - 1,
//!
//!   e^x - 1 = (S - 1) + S w.
//!
//! For large inputs without FMA, a rounding interval allows the correction
//! to use single doubles for most inputs. Near a rounding boundary, use the
//! compensated evaluation. For |x| <= 1, use a Taylor series directly or
//! around an exact multiple of 1/256 and refine in fixed point as needed.

use super::arch::{Rounding, rounding_mode};
use super::exp::{EXP_TAB_U64, INV_LN2_N, NEG_LN2_HI_N, NEG_LN2_LO_N, SHIFT};
use super::exp_precision::exp_series;
use super::fixed::Fixed;
use super::utils::{mul_err_approx, round_tiny, square_err_approx};
use super::{fasttwosum, mla, two_sum};

static TINY: f64 = 1.0e-300;
const O_THRESHOLD: f64 = f64::from_bits(0x4086_2e42_fefa_39ef);
/// |x| < 2^-54: expm1(x) is strictly between x and its upper midpoint.
const TINY_BITS: u64 = 0x3c90_0000_0000_0000;
/// |x| >= 38.8 (hi word 0x4043687a): for x < 0, expm1(x) rounds to -1.
const BIG_BITS: u64 = 0x4043_687a_0000_0000;
const TWO64: f64 = 18_446_744_073_709_551_616.0;

const DYADIC_SHIFT: f64 = SHIFT / 256.0;
const DYADIC_MIN: u64 = (2.0f64 / 256.0).to_bits();
const DYADIC_MAX: u64 = 1.0f64.to_bits();
// The MPFR table contains expm1(c) and exp(c) as high and low parts
// for c = k / 256, k = -256 through 256. Re-split both constants to
// make the leading sum in the kernel exact.
#[repr(align(32))]
struct DyadicTable([[f64; 4]; 513]);
static DYADIC: DyadicTable = {
    const A_GRID: f64 = 4_503_599_627_370_496.0; // 2^52
    const SCALE_GRID: f64 = 67_108_864.0; // 2^26
    let mut rows: [[f64; 4]; 513] = include!("expm1_dyadic_data.rs");
    let mut i = 0;
    while i < rows.len() {
        let [a, al, s, sl] = rows[i];
        let ah = ((a * A_GRID) as i64 as f64) * (1.0 / A_GRID);
        let sh = (((s + sl) * SCALE_GRID) as i32 as f64) * (1.0 / SCALE_GRID);
        rows[i] = [ah, (a - ah) + al, sh, (s - sh) + sl];
        i += 1;
    }
    DyadicTable(rows)
};

// Taylor coefficients of e^r - 1 beyond r + r^2/2. For |r| <= 2^-7,
// the remainder is below 2^-64 relative to r.
const E3: f64 = 1.0 / 6.0;
const E4: f64 = 1.0 / 24.0;
const E5: f64 = 1.0 / 120.0;
const E6: f64 = 1.0 / 720.0;
const E7: f64 = 1.0 / 5040.0;

/// e^x - 1, accurate also for x near 0.
#[inline(always)]
pub fn expm1(x: f64) -> f64 {
    let ax = x.to_bits() & 0x7fff_ffff_ffff_ffff;
    if ax.wrapping_sub(DYADIC_MIN) <= DYADIC_MAX - DYADIC_MIN {
        return expm1_dyadic(x);
    }
    if ax < DYADIC_MIN {
        if ax < TINY_BITS {
            return round_tiny(x, x.abs());
        }
        return expm1_small(x);
    }
    dispatch_fma!(expm1_impl, expm1_fma, x)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn expm1_fma(x: f64) -> f64 {
    expm1_impl::<true>(x)
}

#[inline(always)]
fn expm1_impl<const HW: bool>(x: f64) -> f64 {
    let ax = x.to_bits() & 0x7fff_ffff_ffff_ffff;
    if ax >= BIG_BITS {
        if let Some(r) = expm1_special(x) {
            return r;
        }
    }
    expm1_main::<HW>(x)
}

/// expm1 for 2^-54 <= |x| < 1/128.
#[inline(always)]
fn expm1_small(x: f64) -> f64 {
    let r2 = x * x;
    let q = r2 * expm1_quadratic(x, r2);
    // The first omitted term is below 2^-55 of q. Allow 2^-49 for
    // that term and roundoff in q and in the interval endpoints.
    const ERROR: f64 = f64::from_bits(0x3ce0_0000_0000_0000);
    let error = q * ERROR;
    let lower = x + (q - error);
    if lower == x + (q + error) {
        return lower;
    }
    expm1_small_refine(x)
}

#[cold]
#[inline(never)]
fn expm1_small_refine(x: f64) -> f64 {
    let (h, l) = expm1_q::<false>(x, 0.0);
    // The compensated evaluation keeps the leading square and sum
    // residuals. The Taylor remainder is below 2^-64 * |x|.
    const ERROR: f64 = f64::from_bits(0x3c10_0000_0000_0000);
    let error = x.abs() * ERROR;
    let lower = h + (l - error);
    if lower == h + (l + error) {
        return lower;
    }
    expm1_fixed(x)
}

/// (exp(r) - 1 - r) / r² through degree five, for |r| <= 1/128.
#[inline(always)]
fn expm1_quadratic(r: f64, r2: f64) -> f64 {
    let left = E3 + r * E4;
    let right = E5 + r * (E6 + r * E7);
    0.5 + r * (left + r2 * right)
}

#[inline(always)]
fn expm1_quadratic_short(r: f64, r2: f64) -> f64 {
    0.5 + r * ((E3 + r * E4) + r2 * (E5 + r * E6))
}

/// q = e^r - 1 for r = rh + rl, |r| <= 2^-7, as qh + ql with qh =
/// rh + rh^2/2 rounded.
#[inline(always)]
fn expm1_q<const HW: bool>(rh: f64, rl: f64) -> (f64, f64) {
    // q = r + r^2/2 + r^3 (1/6 + r/24 + ...), with r + r^2/2 in
    // double-double (|r| >= r^2/2, so the fast two-sum is exact).
    let r2 = rh * rh;
    let mut e0 = 0.0;
    let qh = fasttwosum(rh, 0.5 * r2, &mut e0);
    let poly = mla::<HW>(
        r2,
        mla::<HW>(rh, mla::<HW>(rh, E7, E6), E5),
        mla::<HW>(rh, E4, E3),
    );
    let ql = mla::<HW>(
        rh * r2,
        poly,
        e0 + mla::<HW>(rh, rl, rl + 0.5 * square_err_approx::<HW>(rh, r2)),
    );
    (qh, ql)
}

/// Handle negative saturation, overflow and nonfinite arguments.
#[cold]
#[inline(never)]
fn expm1_special(x: f64) -> Option<f64> {
    let ax = x.to_bits() & 0x7fff_ffff_ffff_ffff;
    if ax >= 0x7ff0_0000_0000_0000 {
        if ax > 0x7ff0_0000_0000_0000 {
            return Some(x + x);
        }
        return Some(if x > 0.0 { x } else { -1.0 });
    }
    if x < 0.0 {
        // e^x < 2^-55: -1 + e^x rounds to -1 (or its neighbour toward zero),
        // raising INEXACT. The volatile read keeps LLVM from folding it.
        // SAFETY: a read of a valid static.
        return Some(unsafe { core::ptr::read_volatile(&TINY) } - 1.0);
    }
    if x > O_THRESHOLD {
        return Some(super::overflow(false));
    }
    None
}

/// expm1 for |x| > 1 with a finite, nonsaturated result.
#[inline(always)]
fn expm1_main<const HW: bool>(x: f64) -> f64 {
    const ADDEND: f64 = -1.0 / TWO64;
    if HW {
        let (h, l) = exp_add_dd::<HW, 64>(x, ADDEND);
        return (h + l) * TWO64;
    }

    let (r1, p, s, tail) = exp_add_reduce::<HW, 64>(x);
    let r = r1 + p;
    let r2 = r * r;
    let w = r + (tail + r2 * expm1_quadratic_short(r, r2));
    let correction = s * w;
    let (hi, lo, error) = if x < -16.0 {
        // Here exp(x) is below 2^-23. Round the scaled exponential
        // as one double before subtracting one. Its interval covers
        // that rounding as well as the endpoints of the subtraction.
        let error = s * f64::from_bits(0x3cd0_0000_0000_0000); // 2^-50
        (ADDEND, s + correction, error)
    } else {
        let (hi, low) = two_sum(s, ADDEND);
        // |r| < 0.00542 and |w| < 0.0055. The errors in r and w are
        // each below 2^-60, as is the omitted tail * expm1(r). Scaling
        // w, adding the two low parts, and forming the endpoints each
        // cost at most 0.0055 * 2^-52 relative to s, plus any roundoff
        // due to the low part of s + ADDEND. The absolute term covers
        // the latter when the addend is larger than s.
        let error = s * f64::from_bits(0x3c60_0000_0000_0000) // 2^-57
            + f64::from_bits(0x3590_0000_0000_0000); // 2^-166
        (hi, low + correction, error)
    };
    let lower = hi + (lo - error);
    if lower == hi + (lo + error) {
        return lower * TWO64;
    }
    expm1_main_refine(r1, p, s, tail)
}

#[cold]
#[inline(never)]
fn expm1_main_refine(r1: f64, p: f64, s: f64, tail: f64) -> f64 {
    let (ah, al) = two_sum(s, -1.0 / TWO64);
    let (h, l) = exp_add_compensated::<false>(r1, p, s, tail, ah, al);
    (h + l) * TWO64
}

/// expm1(c + r) = expm1(c) + exp(c) * expm1(r) for c on the dyadic grid.
#[inline(always)]
fn expm1_dyadic(x: f64) -> f64 {
    // The offset's ulp is 1/256, so one addition selects c in any
    // rounding mode. The subtractions forming c and r are exact.
    let z = x + DYADIC_SHIFT;
    let k = z.to_bits() as i32;
    let index = (k + 256) as usize;
    // SAFETY: rounding x within [-1, 1] keeps c in that range. The low
    // word of z is 256*c as a signed integer, so index is in 0..513.
    let [a, a_tail, scale, scale_tail] = unsafe { *DYADIC.0.get_unchecked(index) };
    let r = x - (z - DYADIC_SHIFT);
    // Round r to a multiple of 2^-26. The product with scale is a
    // multiple of 2^-52, as is a. Their sum stays within (-2, 2).
    const BIAS: f64 = 100_663_296.0; // 1.5 * 2^26
    let rh = (r + BIAS) - BIAS;
    let rl = r - rh;
    let r2 = r * r;
    let h = a + scale * rh;
    // At |r| <= 2^-8 the terms beyond r^6 contribute less than 2^-68
    // before scaling, within the interval bound below.
    let q = (scale + scale_tail) * (r2 * expm1_quadratic_short(r, r2));
    let correction = scale * rl + (a_tail + scale_tail * r);
    let l = correction + q;

    // Over |r| <= 2^-8, the nonlinear terms are below 2^-16 times
    // the scale. Allow 2^-65 times the scale for their roundoff,
    // the Taylor remainder, and rounding the interval endpoints.
    const ERROR: f64 = f64::from_bits(0x3be0_0000_0000_0000);
    let error = scale * ERROR;
    let lower = h + (l - error);
    if lower == h + (l + error) {
        return lower;
    }
    expm1_dyadic_refine(x, h, l, scale, r2)
}

#[cold]
#[inline(never)]
fn expm1_dyadic_refine(x: f64, h: f64, l: f64, scale: f64, r2: f64) -> f64 {
    // Near the center of the bin, the nonlinear terms need a smaller
    // bound than the one for the full bin. Allow 2^-49 * r^2 for those
    // terms and 2^-76 for the constant and linear corrections.
    const NONLINEAR_ERROR: f64 = f64::from_bits(0x3ce0_0000_0000_0000);
    const LINEAR_ERROR: f64 = f64::from_bits(0x3b30_0000_0000_0000);
    let error = scale * (r2 * NONLINEAR_ERROR + LINEAR_ERROR);
    let lower = h + (l - error);
    if lower == h + (l + error) {
        return lower;
    }
    expm1_fixed(x)
}

/// Resolve rounding for 2^-54 <= |x| <= 1.
#[cold]
#[inline(never)]
fn expm1_fixed(x: f64) -> f64 {
    let mode = rounding_mode();
    let negative = x.is_sign_negative();
    let up = matches!(
        (negative, mode),
        (true, Rounding::Down) | (false, Rounding::Up)
    );
    let nearest = mode == Rounding::Nearest;
    let (lo, hi) = expm1_interval::<3>(x, nearest, up);
    let bits = if lo == hi {
        lo
    } else {
        let (lo, hi) = expm1_interval::<4>(x, nearest, up);
        // If a directed boundary still intersects the interval, the
        // boundary is the faithful result.
        if up { lo } else { hi }
    };
    f64::from_bits(bits | (x.to_bits() & (1 << 63)))
}

fn expm1_interval<const M: usize>(x: f64, nearest: bool, up: bool) -> (u64, u64) {
    let one = Fixed::<M>::shifted(1, Fixed::<M>::FRAC);
    let negative = x.is_sign_negative();
    let ex = exp_series(Fixed::from_float(x.abs()), negative);
    let magnitude = if negative {
        one.sub(ex).0
    } else {
        ex.sub(one).0
    };
    // For |x| <= 1 each Taylor term costs fewer than four units of
    // truncation, including propagation. The remainder after 80 terms
    // is below one unit at 192 fractional bits.
    let error = Fixed::<M>::shifted(512, 0);
    let round = |value: Fixed<M>| {
        let lo = value.rounded_bits(0, up);
        if !nearest {
            return lo;
        }
        let midpoint = Fixed::from_float(f64::from_bits(lo))
            .add(Fixed::from_float(f64::from_bits(lo + 1)))
            .shr(1);
        let (delta, below) = value.sub(midpoint);
        lo + u64::from(!below && (delta.0 != [0; M] || lo & 1 != 0))
    };
    (round(magnitude.sub(error).0), round(magnitude.add(error)))
}

/// e^x * 2^-SCALE + addend as a high part and a lower-order correction.
/// The scale must keep the intermediate products and splits in range.
/// Callers use |x| >= 1/2 and an addend of ±2^-SCALE.
#[inline(always)]
pub(crate) fn exp_add_dd<const HW: bool, const SCALE: u64>(x: f64, addend: f64) -> (f64, f64) {
    let (r1, p, s, tail) = exp_add_reduce::<HW, SCALE>(x);
    let (ah, al) = two_sum(s, addend);
    exp_add_compensated::<HW>(r1, p, s, tail, ah, al)
}

#[inline(always)]
fn exp_add_reduce<const HW: bool, const SCALE: u64>(x: f64) -> (f64, f64, f64, f64) {
    let z = x * INV_LN2_N;
    let kd = z + SHIFT;
    let ki = kd.to_bits();
    let kd = kd - SHIFT;
    // r = x - kd ln2/N as rh + rl. The product with the 36-bit high part
    // is exact for |kd| < 2^17. Typically the subtraction is exact by
    // Sterbenz. At the first nonzero reduction index, where Sterbenz can
    // fail, the difference is in x's binade or below and the grid of the
    // high part is coarser than the grid of x. The subtraction is still exact.
    let r1 = mla::<HW>(kd, NEG_LN2_HI_N, x);
    // The low part is less than 2^-38 of the high part. Rounding its
    // product contributes less than 2^-81 absolute error over the whole
    // input range, or less than 2^-88 |x| for small x where expm1 cancels.
    let p = kd * NEG_LN2_LO_N;

    // S = 2^k H_i. expm1 scales it by 2^-64 to keep both it and Dekker's
    // split finite up to the overflow threshold. Bounded callers can use 0.
    let idx = ((ki & 127) << 1) as usize;
    let tail = f64::from_bits(EXP_TAB_U64[idx]);
    let s = f64::from_bits(
        EXP_TAB_U64[idx + 1]
            .wrapping_add(ki << 45)
            .wrapping_sub(SCALE << 52),
    );

    (r1, p, s, tail)
}

#[inline(always)]
fn exp_add_compensated<const HW: bool>(
    r1: f64,
    p: f64,
    s: f64,
    tail: f64,
    ah: f64,
    al: f64,
) -> (f64, f64) {
    let (rh, rl) = two_sum(r1, p);
    let (qh, ql) = expm1_q::<HW>(rh, rl);
    // w = T + q + T q, with w's high part qh.
    let wl = ql + mla::<HW>(tail, qh, tail);

    // (S + addend) + S w.
    let bh = s * qh;
    let bl = mla::<HW>(s, wl, mul_err_approx::<HW>(s, qh, bh));
    // For a negative addend, |S + addend| / S exceeds 2^-8 except when
    // they cancel exactly. For a positive addend it exceeds 1. Both
    // bounds exceed |qh|, so the fast two-sum recovers the error.
    let mut e1 = 0.0;
    let h = fasttwosum(ah, bh, &mut e1);
    (h, e1 + (al + bl))
}
