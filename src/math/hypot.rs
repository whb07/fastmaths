//! hypot(x,y) implementation.
//!
//! Scales inputs to avoid overflow and underflow, then computes sqrt(x^2+y^2)
//! with a correction for the rounding of the sum of squares,
//! which is formed exactly (double-double) with or without FMA.

use super::utils::{split_26, square_err_approx};
use super::{mla, mul_err, residual, sqrt};

const SCALE: f64 = f64::from_bits(0x1a70_0000_0000_0000); // 2^-600
const LARGE_VAL: f64 = f64::from_bits(0x5fe0_0000_0000_0000); // 2^511
const TINY_VAL: f64 = f64::from_bits(0x2340_0000_0000_0000); // 2^-459
const R27: f64 = f64::from_bits(0x3e40_0000_0000_0000); // 2^-27
const TWO29: f64 = f64::from_bits(0x41c0_0000_0000_0000); // 2^29
const EPS60: f64 = f64::from_bits(0x3c30_0000_0000_0000); // 2^-60
// The smaller ordered kernel benchmarks faster on scalar WebAssembly.
const UNORDERED_KERNEL: bool = !cfg!(all(target_arch = "wasm32", not(target_feature = "simd128")));

/// sqrt(x^2 + y^2) as h + n / (2h) with h = sqrt(sh) rounded and n the
/// residual x^2 + y^2 - h^2, returned as (h, n, sh). The squares must be far
/// from overflow and underflow. `ORDERED` means |x| >= |y|.
///
/// x^2 + y^2 is formed exactly as sh + sl (FMA, or a masked split,
/// recovers the products' errors) and n to ~2^-104 h^2 (exactly with FMA),
/// so h + n / (2h) is within ~2^-100 of the true value. (sqrt(fma(ax, ax,
/// ay * ay)) alone misrounded ~13% of inputs; glibc's non-FMA correction
/// terms reached 0.56 ULP rounding to nearest and 1.05 in the directed
/// modes.)
#[inline(always)]
fn kernel_parts<const HW: bool, const ORDERED: bool>(x: f64, y: f64) -> (f64, f64, f64) {
    let p = x * x;
    let q = y * y;
    let sh = p + q;
    // Only the sum residual needs the larger square first. The
    // square root and the square residuals are independent of this order.
    let (hi, lo) = if ORDERED {
        (p, q)
    } else {
        ordered_squares(p, q)
    };
    // sh - hi is exact by Sterbenz in every rounding mode.
    let se = lo - (sh - hi);
    let h = sqrt(sh);
    if HW {
        let sl = se + (mul_err::<HW>(x, x, p) + mul_err::<HW>(y, y, q));
        return (h, residual::<HW>(h, h, sh) + sl, sh);
    }
    let sl = se + (square_err_approx::<false>(x, p) + square_err_approx::<false>(y, q));
    // sh - h^2 = ((sh - hh^2) - 2 hh hl) - hl^2: the first two steps are
    // exact (Sterbenz, then a multiple of ulp(hh hl) below 2^26 of them);
    // hl^2 joins sl off the critical path. (Written hl (hh - h) = -hl^2 so
    // that LLVM does not pair it with hh^2 in a vector, which lengthened
    // the chain by a quarter.)
    let (hh, hl) = split_26(h);
    (
        h,
        ((sh - hh * hh) - (hh + hh) * hl) + (sl + hl * (hh - h)),
        sh,
    )
}

// Return the larger square first. Both squares are normal in the unscaled
// kernel, so scalar min and max need no NaN or signed-zero handling.
#[inline(always)]
fn ordered_squares(p: f64, q: f64) -> (f64, f64) {
    #[cfg(target_arch = "x86_64")]
    {
        use core::arch::x86_64::{_mm_cvtsd_f64, _mm_max_sd, _mm_min_sd, _mm_set_sd};

        // SAFETY: scalar double-precision min and max are part of SSE2.
        unsafe {
            let p = _mm_set_sd(p);
            let q = _mm_set_sd(q);
            (
                _mm_cvtsd_f64(_mm_max_sd(p, q)),
                _mm_cvtsd_f64(_mm_min_sd(p, q)),
            )
        }
    }
    #[cfg(not(target_arch = "x86_64"))]
    if p >= q { (p, q) } else { (q, p) }
}

/// sqrt(x^2 + y^2) = h + n / (2h), rounded once (one FMA when `HW`).
///
/// h / (2 sh) approximates 1 / (2 h) and starts its division alongside the
/// square root. Compute this as (h / 4) * (2 / sh) so the reciprocal stays
/// normal even when sh reaches 2^1023. Callers check for exact norms
/// before entering the kernel when INEXACT needs to be preserved.
///
/// Bias the reciprocal by 1 + 2^-48. This covers the rounding of h and the
/// reciprocal, so the correction exceeds n / (2h) in magnitude. Where h
/// is an ULP or two off an exactly representable
/// result r (x^2 + y^2 = r^2 with x^2 or y^2 rounded: h is below r rounding
/// down and above it rounding up), the corrected value then lands just
/// past r on the far side from h, and the final rounding returns r. With a
/// plain 0.5 / h (or a division) it could stop just short of r: one ULP
/// off, in 70-80% of such cases when rounding down or up. Elsewhere 2^-47
/// of the correction is far below the distance to a rounding boundary.
#[inline(always)]
fn kernel<const HW: bool, const ORDERED: bool>(x: f64, y: f64) -> f64 {
    let (h, n, sh) = kernel_parts::<HW, ORDERED>(x, y);
    let reciprocal = (4.0 * HALF_UP) / sh;
    mla::<HW>(n, (0.25 * h) * reciprocal, h)
}

const HALF_UP: f64 = f64::from_bits(0x3fe0_0000_0000_0010); // 0.5 + 2^-49

#[cold]
#[inline(never)]
fn exact(h: f64) -> f64 {
    h
}

/// Screen for an exactly representable norm before doing floating-point
/// arithmetic. An input's exponent plus its trailing significand zeros
/// gives the exponent of its lowest set bit. Both legs must align to the
/// larger input's ulp. After factoring out the common power of two, one
/// leg must be odd and the other divisible by four, by the squares mod 8.
#[inline(always)]
fn possible_exact_norm(x: u64, y: u64) -> bool {
    const IMPLICIT: u64 = 1 << 52;
    let xe = (x >> 52) as u32;
    let ye = (y >> 52) as u32;
    let xl = xe + (x | IMPLICIT).trailing_zeros();
    let yl = ye + (y | IMPLICIT).trailing_zeros();
    let separated = xl.wrapping_sub(yl).wrapping_add(1) > 2;
    separated && xl >= ye && yl >= xe
}

/// Check the two normal input magnitudes in units of the larger leg's ulp.
#[cold]
#[inline(never)]
fn exact_norm(x: u64, y: u64) -> Option<f64> {
    if !possible_exact_norm(x, y) {
        return None;
    }
    const IMPLICIT: u64 = 1 << 52;
    let hi = x.max(y);
    let lo = x.min(y);
    let xe = (hi >> 52) as u32;
    let shift = xe - (lo >> 52) as u32;
    let m = (hi & (IMPLICIT - 1)) | IMPLICIT;
    let n = ((lo & (IMPLICIT - 1)) | IMPLICIT) >> shift;
    let m = u128::from(m);
    let n = u128::from(n);
    let sum = m * m + n * n;
    // Eliminate nonsquares modulo 2^12 - 1 before isqrt. Since 2^60
    // is 1 modulo the same divisor, folding at bit 60 preserves the residue.
    const MODULUS: u64 = (1 << 12) - 1;
    const SQUARE_RESIDUES: [u64; 64] = {
        let mut result = [0; 64];
        let mut n = 0;
        while n <= MODULUS / 2 {
            let r = n * n % MODULUS;
            result[(r >> 6) as usize] |= 1u64 << (r & 63);
            n += 1;
        }
        result
    };
    let folded = (sum as u64 & ((1 << 60) - 1)) + ((sum >> 60) as u64);
    let r = folded % MODULUS;
    if (SQUARE_RESIDUES[(r >> 6) as usize] >> (r & 63)) & 1 == 0 {
        return None;
    }
    let root = sum.isqrt();
    // A 54-bit root is representable only on the next binade's grid.
    if root * root != sum || (root >> 53 != 0 && root & 1 != 0) {
        return None;
    }
    let ulp = f64::from_bits(u64::from(xe - 52) << 52);
    Some(root as u64 as f64 * ulp)
}

/// kernel(ax, ay) * SCALE for ax, ay scaled up by 1/SCALE, rounded once.
/// A result in the subnormal range rounded first to 53 bits and then to
/// the subnormal grid could be off by 0.75 ULP rounding to nearest; there
/// h + c is instead rounded directly to the (scaled) grid, as an addend of
/// C = 2^-422, whose ULP is the scaled subnormal ULP 2^-474.
#[cold]
fn kernel_tiny<const HW: bool>(ax: f64, ay: f64) -> f64 {
    const C: f64 = f64::from_bits(0x2590_0000_0000_0000); // 2^-422
    if let Some(norm) = exact_norm(ax.to_bits(), ay.to_bits()) {
        return norm * SCALE;
    }
    let (h, n, _) = kernel_parts::<HW, true>(ax, ay);
    if n == 0.0 {
        return exact(h) * SCALE; // h * SCALE is the result, rounded once
    }
    // Rounding the squares, their sum, and the root can place h on the
    // other side of the tininess boundary. Resolve this small interval
    // using the exact squared norm.
    if h.to_bits().wrapping_sub(C.to_bits() - 4) <= 8 {
        return hypot_tininess_boundary(ax, ay);
    }
    let c = n * (HALF_UP / h);
    if h >= C {
        return (h + c) * SCALE; // a normal result: the scaling is exact
    }
    // s = h rounded to the grid; e = h - (s - C) and v - s are exact.
    // Exact norms and the tininess boundary have already returned above, so
    // any result reaching this subnormal path is inexact and must raise
    // UNDERFLOW (since (v - C) * SCALE is exact).
    let s = C + h;
    let e = h - (s - C);
    let t = e + c;
    let v = s + t;
    super::utils::raise_underflow();
    (v - C) * SCALE
}

/// Both input magnitudes are near or below the least normal value, so
/// their scaled encodings describe exact integer coordinates on the
/// scaled subnormal grid.
#[cold]
#[inline(never)]
fn hypot_tininess_boundary(ax: f64, ay: f64) -> f64 {
    const TO_GRID_UNITS: f64 = f64::from_bits(1497u64 << 52); // 2^474
    hypot_grid((ax * TO_GRID_UNITS) as u64, (ay * TO_GRID_UNITS) as u64)
}

// Squared coordinates fit in u128, and the rounded length in units of
// 2^-1074 is also its binary64 encoding throughout the first normal binade.
#[inline]
fn hypot_grid(x: u64, y: u64) -> f64 {
    use super::arch::{Rounding, rounding_mode};
    const MIN_NORMAL: u128 = 1 << 52;
    const MIN_NORMAL_SQUARED: u128 = MIN_NORMAL * MIN_NORMAL;
    let x = u128::from(x);
    let y = u128::from(y);
    let sum = x * x + y * y;
    let root = sum.isqrt();
    let rem = sum - root * root;
    if rem == 0 {
        return f64::from_bits(root as u64);
    }
    let mode = rounding_mode();
    let tiny = if cfg!(any(target_arch = "x86", target_arch = "x86_64")) {
        // x86 detects tininess with an unbounded exponent after rounding
        // to full precision, where the spacing below MIN_NORMAL is 1/2.
        // The nearest and upward cutoffs are MIN_NORMAL - 1/4 and
        // MIN_NORMAL - 1/2, respectively. Compare the exact integer sum
        // to the floors of their squares.
        match mode {
            Rounding::Nearest => sum <= MIN_NORMAL_SQUARED - MIN_NORMAL / 2,
            Rounding::Up => sum <= MIN_NORMAL_SQUARED - MIN_NORMAL,
            Rounding::Down | Rounding::TowardZero => sum < MIN_NORMAL_SQUARED,
        }
    } else {
        sum < MIN_NORMAL_SQUARED
    };
    if tiny {
        super::utils::raise_underflow();
    }
    // The square root of an integer cannot be halfway between integers.
    let up = match mode {
        Rounding::Nearest => rem > root,
        Rounding::Up => true,
        Rounding::Down | Rounding::TowardZero => false,
    };
    f64::from_bits(root as u64 + u64::from(up))
}

#[inline(always)]
fn inexact_is_masked_and_set() -> bool {
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2")
    ))]
    {
        super::arch::inexact_is_masked_and_set()
    }
    #[cfg(not(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2")
    )))]
    {
        false
    }
}

/// sqrt(x^2 + y^2) without undue overflow or underflow.
#[inline]
pub fn hypot(x: f64, y: f64) -> f64 {
    dispatch_fma!(hypot_impl, hypot_fma, x, y)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn hypot_fma(x: f64, y: f64) -> f64 {
    hypot_impl::<true>(x, y)
}

#[inline(always)]
fn hypot_impl<const HW: bool>(x: f64, y: f64) -> f64 {
    let ix = x.abs().to_bits();
    let iy = y.abs().to_bits();
    const SPAN: u64 = LARGE_VAL.to_bits() - TINY_VAL.to_bits();
    // Unsigned offsets above SPAN include values below TINY_VAL.
    let x_offset = ix.wrapping_sub(TINY_VAL.to_bits());
    let y_offset = iy.wrapping_sub(TINY_VAL.to_bits());
    // Subtracting 27 exponent steps is exact in these normal binades.
    // The magnitude encodings therefore also test ay > ax * 2^-27.
    if UNORDERED_KERNEL && x_offset.max(y_offset) <= SPAN && ix.abs_diff(iy) < (27u64 << 52) {
        // If INEXACT is masked and already set, intermediate rounding
        // on an exact norm cannot change the flags. WASM exposes no flags.
        if !cfg!(target_family = "wasm")
            && possible_exact_norm(ix, iy)
            && !inexact_is_masked_and_set()
        {
            if let Some(norm) = exact_norm(ix, iy) {
                return norm;
            }
        }
        return kernel::<HW, false>(x, y);
    }
    hypot_special::<HW>(x, y, ix, iy)
}

#[cfg_attr(not(target_family = "wasm"), cold, inline(never))]
#[cfg_attr(target_family = "wasm", inline(always))]
fn hypot_special<const HW: bool>(x: f64, y: f64, ix: u64, iy: u64) -> f64 {
    // NaNs and infinities sort above all finite magnitudes.
    let hi = ix.max(iy);
    if hi >= f64::INFINITY.to_bits() {
        return hypot_nonfinite(x, y);
    }
    let (ax, ay) = (f64::from_bits(hi), f64::from_bits(ix.min(iy)));
    if ay == 0.0 {
        return ax;
    }
    // Both coordinates are already integers on the subnormal grid. Below
    // half the least normal, every inexact norm must raise UNDERFLOW.
    if hi < (1 << 51) {
        return hypot_small_subnormal::<HW>(hi, ix.min(iy));
    }
    // For ay <= 2^-27 ax, hypot(ax, ay) = ax (1 + d) with 0 <= d < 2^-55,
    // which rounds in every mode as ax plus any positive amount below
    // ulp(ax)/2 does (to ax, or to its successor rounding up; ay == 0 gives
    // ax exactly). A computed correction, ~2^-53 relative, could land on the
    // wrong side of ax there in the directed modes.
    let min_pos = |a: f64, b: f64| if a < b { a } else { b };
    if ax > LARGE_VAL {
        if ay <= ax * R27 {
            return ax + min_pos(ay, ax * EPS60);
        }
        let (ax, ay) = (ax * SCALE, ay * SCALE);
        if let Some(norm) = exact_norm(ax.to_bits(), ay.to_bits()) {
            return norm / SCALE;
        }
        return kernel::<HW, true>(ax, ay) / SCALE;
    }
    if ay < TINY_VAL {
        if ax > TINY_VAL * TWO29 {
            return ax + min_pos(ay, ax * EPS60); // ay < 2^-29 ax
        }
        // In the scaled domain, where ay is normal (rounding up, to the
        // successor of ax there, which the scaling takes to its successor in
        // any range).
        let (axs, ays) = (ax / SCALE, ay / SCALE);
        if ays <= axs * R27 {
            if ax < f64::MIN_POSITIVE {
                // The exact norm is less than 1/8 subnormal ULP above
                // ax. It is tiny even at the top of the subnormal
                // range. The scaling can be exact, so raise the flags.
                super::utils::raise_underflow();
            }
            return (axs + min_pos(ays, axs * EPS60)) * SCALE;
        }
        return kernel_tiny::<HW>(axs, ays);
    }
    if !UNORDERED_KERNEL && ay > ax * R27 {
        return kernel::<HW, true>(ax, ay);
    }
    ax + min_pos(ay, ax * EPS60)
}

/// Both legs are nonzero integers below 2^51 in units of 2^-1074.
#[cold]
#[inline(never)]
fn hypot_small_subnormal<const HW: bool>(x: u64, y: u64) -> f64 {
    use super::arch::{Rounding, rounding_mode};
    // An integer hypotenuse requires one odd leg and one divisible by
    // four after cancelling powers of two. Preserve clear INEXACT and
    // enabled traps on these candidates by avoiding the floating estimate.
    if x.trailing_zeros().abs_diff(y.trailing_zeros()) >= 2 && !inexact_is_masked_and_set() {
        return hypot_grid(x, y);
    }
    let (a, b) = (x as i64 as f64, y as i64 as f64);
    let mut root = sqrt(mla::<HW>(a, a, b * b)) as i64;
    // The two squares, sum and square root introduce less than two grid
    // units of error. The residual therefore fits in i64 even when the
    // individual squares need 102 bits.
    let mut rem = x
        .wrapping_mul(x)
        .wrapping_add(y.wrapping_mul(y))
        .wrapping_sub((root as u64).wrapping_mul(root as u64)) as i64;
    while rem < 0 {
        root -= 1;
        rem += 2 * root + 1;
    }
    while rem > 2 * root {
        rem -= 2 * root + 1;
        root += 1;
    }
    if rem == 0 {
        return f64::from_bits(root as u64);
    }
    super::utils::raise_underflow();
    let up = match rounding_mode() {
        Rounding::Nearest => rem > root,
        Rounding::Up => true,
        Rounding::Down | Rounding::TowardZero => false,
    };
    f64::from_bits(root as u64 + u64::from(up))
}

#[cold]
#[inline(never)]
fn hypot_nonfinite(x: f64, y: f64) -> f64 {
    // Infinity wins over a quiet NaN, but a signaling NaN raises INVALID.
    if (x.is_infinite() || y.is_infinite()) && !super::is_snan(x) && !super::is_snan(y) {
        return f64::INFINITY;
    }
    x + y
}

#[cfg(test)]
mod special_case_tests {
    use super::hypot;

    #[test]
    fn hypot_infinity_beats_nan() {
        for inf in [f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(hypot(inf, f64::NAN), f64::INFINITY);
            assert_eq!(hypot(f64::NAN, inf), f64::INFINITY);
            assert_eq!(hypot(inf, 1.0), f64::INFINITY);
        }
        assert!(hypot(f64::NAN, 1.0).is_nan());
        assert!(hypot(1.0, f64::NAN).is_nan());
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn hypot_with_zero_keeps_the_magnitude_without_flags() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;

        for x in [-0.0, -f64::from_bits(1), -3.0, -f64::MAX] {
            for (a, b) in [(x, -0.0), (-0.0, x)] {
                let (got, flags) = with_ieee_flags(|| hypot(black_box(a), black_box(b)));
                assert_eq!(got.to_bits(), x.abs().to_bits(), "hypot({a:e}, {b:e})");
                assert_eq!(flags, 0, "hypot({a:e}, {b:e})");
            }
        }
    }
}

#[cfg(all(
    test,
    target_os = "linux",
    any(target_arch = "x86_64", target_arch = "aarch64")
))]
mod directed_tests {
    use super::hypot;
    use core::hint::black_box;

    unsafe extern "C" {
        fn fesetround(round: i32) -> i32;
    }
    // to nearest, downward, upward, toward zero (glibc's <fenv.h> values)
    #[cfg(target_arch = "x86_64")]
    const MODES: [i32; 4] = [0, 0x400, 0x800, 0xc00];
    #[cfg(target_arch = "aarch64")]
    const MODES: [i32; 4] = [0, 0x80_0000, 0x40_0000, 0xc0_0000];

    fn in_mode(mode: i32, x: f64, y: f64) -> f64 {
        unsafe { fesetround(mode) };
        let r = black_box(hypot(black_box(x), black_box(y)));
        unsafe { fesetround(MODES[0]) };
        r
    }

    #[test]
    fn hypot_exact_results_in_every_mode() {
        // (m^2 - k^2, 2mk, m^2 + k^2): the squares need more than 53 bits,
        // so h is off r by an ULP or two before the correction. Scaled into
        // the plain, scaled-up and scaled-down paths.
        for (m, k) in [(35553u64, 31509u64), (44812, 41361), (55290, 10864)] {
            for e in [-539, -60, 0, 900] {
                let s = 2f64.powi(e);
                let x = (m * m - k * k) as f64 * s;
                let y = (2 * m * k) as f64 * s;
                let r = (m * m + k * k) as f64 * s;
                for mode in MODES {
                    assert_eq!(in_mode(mode, x, y), r, "hypot({x:e}, {y:e}) mode {mode:#x}");
                    assert_eq!(
                        in_mode(mode, -y, x),
                        r,
                        "hypot({:e}, {x:e}) mode {mode:#x}",
                        -y
                    );
                }
            }
        }
        for x in [f64::from_bits(0x0009_3540_a9ca_1f17), 3.0, 1e300] {
            for mode in MODES {
                assert_eq!(in_mode(mode, x, 0.0), x);
            }
        }
    }

    #[test]
    fn hypot_exact_norms_raise_no_flags() {
        use crate::math::test_fenv::with_ieee_flags;

        for (m, k) in [(35553u64, 31509u64), (44812, 41361)] {
            for scale in [
                f64::from_bits(1),
                2f64.powi(-539),
                2f64.powi(-60),
                1.0,
                2f64.powi(450),
                2f64.powi(900),
            ] {
                let x = (m * m - k * k) as f64 * scale;
                let y = (2 * m * k) as f64 * scale;
                let norm = (m * m + k * k) as f64 * scale;
                for mode in MODES {
                    unsafe { fesetround(mode) };
                    let (got, flags) = with_ieee_flags(|| hypot(black_box(x), black_box(y)));
                    unsafe { fesetround(MODES[0]) };
                    assert_eq!(
                        got.to_bits(),
                        norm.to_bits(),
                        "hypot({x:e}, {y:e}) mode {mode:#x}"
                    );
                    assert_eq!(flags, 0, "hypot({x:e}, {y:e}) mode {mode:#x}");
                }
            }
        }
    }

    #[test]
    fn hypot_correction_preserves_flags_in_the_unscaled_range() {
        use crate::math::test_fenv::with_ieee_flags;

        #[cfg(target_arch = "x86_64")]
        let inexact = 1 << 5;
        #[cfg(target_arch = "aarch64")]
        let inexact = 1 << 4;

        let lower = f64::from_bits(0x3ff6_a09e_667f_3bcc + (511u64 << 52));
        let upper = lower.next_up();
        for (mode, result) in MODES.into_iter().zip([upper, lower, upper, lower]) {
            unsafe { fesetround(mode) };
            let x = super::LARGE_VAL;
            let (largest, flags) = with_ieee_flags(|| hypot(black_box(x), black_box(x)));
            let (exact, exact_flags) = with_ieee_flags(|| hypot(black_box(3.0), black_box(4.0)));
            unsafe { fesetround(MODES[0]) };

            assert_eq!(
                largest.to_bits(),
                result.to_bits(),
                "largest unscaled norm, mode {mode:#x}"
            );
            assert_eq!(flags, inexact, "largest unscaled norm, mode {mode:#x}");
            assert_eq!(
                exact.to_bits(),
                5.0f64.to_bits(),
                "hypot(3, 4), mode {mode:#x}"
            );
            assert_eq!(exact_flags, 0, "hypot(3, 4), mode {mode:#x}");
        }
    }

    #[test]
    fn hypot_far_apart_rounds_like_the_larger() {
        // y <= 2^-27 x: hypot(x, y) = x (1 + d) with 0 < d < 2^-55.
        let tiny = f64::from_bits(1);
        for (x, y) in [
            (1.0, 2f64.powi(-28)),
            (1.0, 2f64.powi(-53)),
            (1.5, 2f64.powi(-80)),
            (1e300, 1e290),
            (f64::from_bits(0x0010_0000_0000_0003), tiny),
            (f64::from_bits(0x0000_0000_1000_0001), tiny),
        ] {
            let up = x.next_up();
            for (mode, want) in MODES.into_iter().zip([x, x, up, x]) {
                assert_eq!(
                    in_mode(mode, x, y),
                    want,
                    "hypot({x:e}, {y:e}) mode {mode:#x}"
                );
            }
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn hypot_far_apart_tiny_inputs_raise_expected_flags() {
        use crate::math::test_fenv::with_ieee_flags;

        const INEXACT: u32 = 32;
        const UNDERFLOW: u32 = 16;
        let y = f64::from_bits(1);
        for (x, want_flags) in [
            (f64::from_bits(1 << 40), UNDERFLOW | INEXACT),
            (f64::MIN_POSITIVE.next_down(), UNDERFLOW | INEXACT),
            (f64::MIN_POSITIVE, INEXACT),
        ] {
            for (mode, want) in MODES.into_iter().zip([x, x, x.next_up(), x]) {
                unsafe { fesetround(mode) };
                let (got, flags) = with_ieee_flags(|| hypot(black_box(x), black_box(y)));
                unsafe { fesetround(MODES[0]) };
                assert_eq!(
                    got.to_bits(),
                    want.to_bits(),
                    "hypot({x:e}, {y:e}) in mode {mode:#x}"
                );
                assert_eq!(flags, want_flags, "hypot({x:e}, {y:e}) in mode {mode:#x}");
            }
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn hypot_flags_at_the_least_normal_result() {
        use crate::math::test_fenv::with_ieee_flags;

        const INEXACT: u32 = 32;
        const UNDERFLOW: u32 = 16;
        const MIN: u64 = 1 << 52;
        let x = f64::from_bits(0x000f_c335_720e_6ad5);
        // These exact norms are about -0.669, -0.326, -0.154, and +0.018
        // subnormal ULPs from MIN_POSITIVE, respectively.
        for (y, results, tiny) in [
            (
                0x0002_bf11_b102_916c,
                [MIN - 1, MIN - 1, MIN, MIN - 1],
                [true; 4],
            ),
            (
                0x0002_bf11_b102_916e,
                [MIN, MIN - 1, MIN, MIN - 1],
                [true, true, false, true],
            ),
            (
                0x0002_bf11_b102_916f,
                [MIN, MIN - 1, MIN, MIN - 1],
                [false, true, false, true],
            ),
            (0x0002_bf11_b102_9170, [MIN, MIN, MIN + 1, MIN], [false; 4]),
        ] {
            let y = f64::from_bits(y);
            for ((mode, want), tiny) in MODES.into_iter().zip(results).zip(tiny) {
                let (got, flags) = with_ieee_flags(|| in_mode(mode, x, y));
                assert_eq!(got.to_bits(), want, "hypot({x:e}, {y:e}) in mode {mode:#x}");
                assert_eq!(
                    flags,
                    if tiny { UNDERFLOW | INEXACT } else { INEXACT },
                    "hypot({x:e}, {y:e}) in mode {mode:#x}"
                );
            }
        }
    }

    #[test]
    fn hypot_subnormal_results_round_once() {
        // Correctly rounded (MPFR); rounding to 53 bits and then to the
        // subnormal grid gave the neighbour.
        for (x, y, r) in [
            (
                0x0003_f57b_b28d_91d5,
                0x0006_3340_ebda_5fb6,
                0x0007_5b38_a1fc_e771,
            ),
            (
                0x0001_9ef3_9b4a_e4c6,
                0x000d_76fa_f343_808f,
                0x000d_8fdd_dadc_d2dd,
            ),
            (
                0x000a_6489_bd30_7c7c,
                0x0000_be3c_ead2_8384,
                0x000a_6b54_a9ef_7221,
            ),
        ] {
            let got = in_mode(MODES[0], f64::from_bits(x), f64::from_bits(y));
            assert_eq!(got.to_bits(), r, "hypot({x:#x}, {y:#x})");
        }
    }
}
