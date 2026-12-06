//! Shared math helpers and constants.

use super::rint;

pub(crate) const PIO2_HI: f64 = f64::from_bits(0x3ff9_21fb_5444_2d18);
pub(crate) const PIO2_LO: f64 = f64::from_bits(0x3c91_a626_3314_5c07);

// Split ln2 = LN2_HI + LN2_LO with LN2_HI chosen so n*LN2_HI is
// exact for moderately sized integer n (used by expm1/log1p style algorithms).
pub(crate) const LN2_HI: f64 = f64::from_bits(0x3fe6_2e42_fee0_0000);
pub(crate) const LN2_LO: f64 = f64::from_bits(0x3dea_39ef_3579_3c76);

#[inline(always)]
pub(crate) fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    let err = (a - (s - bb)) + (b - bb);
    (s, err)
}

#[inline(always)]
pub(crate) fn fasttwosum(x: f64, y: f64, e: &mut f64) -> f64 {
    let s = x + y;
    let z = s - x;
    *e = y - z;
    s
}

// Double-double kernels specialised on whether a hardware FMA may be used
// (`HW`), so that code built without the `fma` target feature dispatches once
// per call (see `fma_available`) instead of once per operation, and without
// FMA uses Dekker's exact product rather than the slow software FMA.
// `HW = true` may only be instantiated when `fma_available()` holds.

/// a * b + c: one fused operation when `HW`, else a multiply and an add. For
/// polynomial terms, where last-bit differences stay below the final rounding.
#[inline(always)]
pub(crate) fn mla<const HW: bool>(a: f64, b: f64, c: f64) -> f64 {
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2"),
        target_arch = "aarch64"
    ))]
    if HW {
        // SAFETY: HW is only true when the CPU supports FMA (see above).
        return unsafe { super::fma_hw(a, b, c) };
    }
    a * b + c
}

/// The rounding error a * b - p of p = RN(a * b): exact FMA when `HW`,
/// else Dekker's product using a bit-masked 26-bit split (`split_26`),
/// which stays accurate to ~2^-103 in all four IEEE rounding modes and never
/// overflows for large operands.
#[inline(always)]
pub(crate) fn mul_err<const HW: bool>(a: f64, b: f64, p: f64) -> f64 {
    #[cfg(target_arch = "aarch64")]
    if HW {
        return super::arch::mul_sub_hw(a, b, p);
    }
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2")
    ))]
    if HW {
        // SAFETY: HW is only true when the CPU supports FMA (see above).
        return unsafe { super::fma_hw(a, b, -p) };
    }
    let (ah, al) = split_26(a);
    let (bh, bl) = split_26(b);
    ((ah * bh - p) + ah * bl + al * bh) + al * bl
}

/// c - a * b, accurately when the result is representable and c - RN(a * b)
/// is exact (a division or square-root residual): one FMA when `HW`.
#[inline(always)]
pub(crate) fn residual<const HW: bool>(a: f64, b: f64, c: f64) -> f64 {
    #[cfg(target_arch = "aarch64")]
    if HW {
        return super::arch::sub_mul_hw(a, b, c);
    }
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2")
    ))]
    if HW {
        // SAFETY: HW is only true when the CPU supports FMA (see above).
        return unsafe { super::fma_hw(-a, b, c) };
    }
    let p = a * b;
    (c - p) - mul_err::<false>(a, b, p)
}

/// Split a normal number at its top 26 significand bits. The subtraction
/// is exact in every rounding mode. Both the high square and the product
/// of the two parts are exact when they stay in the normal range.
#[inline(always)]
pub(super) fn split_26(a: f64) -> (f64, f64) {
    const MASK: u64 = 0xffff_ffff_f800_0000;
    #[cfg(target_arch = "x86_64")]
    let hi = {
        use core::arch::x86_64::{
            _mm_and_pd, _mm_castsi128_pd, _mm_cvtsd_f64, _mm_set_sd, _mm_set1_epi64x,
        };
        // SAFETY: SSE2 is part of the x86_64 baseline. ANDPD keeps the
        // significand in the FP registers for the following subtraction.
        unsafe {
            _mm_cvtsd_f64(_mm_and_pd(
                _mm_set_sd(a),
                _mm_castsi128_pd(_mm_set1_epi64x(MASK as i64)),
            ))
        }
    };
    #[cfg(not(target_arch = "x86_64"))]
    let hi = f64::from_bits(a.to_bits() & MASK);
    (hi, a - hi)
}

/// Product residual for polynomial paths with room in the error bound.
/// With a masked split each low half can have 27 bits. The low-low product
/// and final sum can round, by at most 2^-103 of |a * b| when the products
/// stay far from underflow.
#[inline(always)]
pub(super) fn mul_err_approx<const HW: bool>(a: f64, b: f64, p: f64) -> f64 {
    if HW {
        return mul_err::<HW>(a, b, p);
    }
    let (ah, al) = split_26(a);
    let (bh, bl) = split_26(b);
    ((ah * bh - p) + ah * bl + al * bh) + al * bl
}

/// Like `mul_err_approx` for a square. Combining the two cross terms
/// saves a product and an addition when FMA is unavailable.
#[inline(always)]
pub(super) fn square_err_approx<const HW: bool>(x: f64, square: f64) -> f64 {
    if HW {
        return mul_err::<HW>(x, x, square);
    }
    let (hi, lo) = split_26(x);
    ((hi * hi - square) + (hi + hi) * lo) + lo * lo
}

/// x rounded to an integer r with |x - r| <= 1/2 in every rounding mode
/// (ties to even when rounding to nearest), for finite x.
///
/// `rint` rounds in the current mode, so a directed mode can return a
/// neighbour up to 1 away, outside the reduced range callers' polynomials
/// cover (tgamma was 10^15 ULP off rounding upward); that is stepped back.
#[inline(always)]
pub(crate) fn roundeven_finite(x: f64) -> f64 {
    let r = rint(x);
    if (x - r).abs() > 0.5 {
        return nearest_integer_from(x, r);
    }
    r
}

/// The integer one step from r towards x. Only a directed rounding mode
/// leads here; as a branch the check adds no latency to the common path.
#[cold]
#[inline(always)]
fn nearest_integer_from(x: f64, r: f64) -> f64 {
    if x > r { r + 1.0 } else { r - 1.0 }
}

#[inline(always)]
pub(crate) fn asdouble(x: u64) -> f64 {
    f64::from_bits(x)
}

/// The NaN of a domain error, raising INVALID: 0/0 for finite x, inf - inf
/// for infinite x; a NaN x comes back quieted.
#[allow(clippy::eq_op)]
#[inline(always)]
pub(crate) fn domain_nan(x: f64) -> f64 {
    (x - x) / (x - x)
}

/// domain_nan for two arguments (fmod, remainder): (x y) / (x y) is NaN,
/// raising INVALID, for x infinite or y zero, and a NaN argument quieted.
#[allow(clippy::eq_op)]
#[inline(always)]
pub(crate) fn domain_nan2(x: f64, y: f64) -> f64 {
    (x * y) / (x * y)
}

static OVERFLOW_SCALE: f64 = f64::from_bits(0x7e70_0000_0000_0000); // 2^999
static UNDERFLOW_SCALE: f64 = f64::from_bits(0x0170_0000_0000_0000); // 2^-999
static ZERO: f64 = 0.0;

/// Divide a finite nonzero value by zero, preserving its sign and raising DIVBYZERO.
#[inline(always)]
pub(super) fn div_by_zero(x: f64) -> f64 {
    // SAFETY: a read of a valid static. Keep the division at run time.
    x / unsafe { core::ptr::read_volatile(&ZERO) }
}

// A volatile load prevents constant folding. The store preserves the
// floating-point exceptions if the caller discards the returned value.
#[inline(always)]
fn range_product(scale: &'static f64, negative: bool) -> f64 {
    let mut sink = 0.0;
    // SAFETY: both pointers refer to valid initialized storage.
    unsafe {
        let x = core::ptr::read_volatile(scale);
        let product = (if negative { -x } else { x }) * *scale;
        core::ptr::write_volatile(&mut sink, product);
        product
    }
}

/// An overflowing result, rounded in the current mode (+-inf, or +-DBL_MAX
/// when rounding toward zero), raising OVERFLOW and INEXACT. The volatile
/// read keeps LLVM from folding the product to inf, which raises nothing.
#[cold]
pub(crate) fn overflow(negative: bool) -> f64 {
    range_product(&OVERFLOW_SCALE, negative)
}

/// A result too small for any subnormal, rounded in the current mode (+-0,
/// or +-2^-1074 when rounding away from zero), raising UNDERFLOW and INEXACT.
#[cold]
pub(crate) fn underflow(negative: bool) -> f64 {
    range_product(&UNDERFLOW_SCALE, negative)
}

/// Raise INVALID when returning a result determined without FP arithmetic.
#[cold]
#[inline(never)]
pub(super) fn raise_invalid() {
    let mut sink = 0.0;
    // SAFETY: the load and store access valid initialized storage.
    // Volatile accesses keep the division that raises INVALID at run time.
    unsafe {
        let zero = core::ptr::read_volatile(&ZERO);
        core::ptr::write_volatile(&mut sink, domain_nan(zero));
    }
}

/// Raise UNDERFLOW and INEXACT when the result was rounded separately.
#[cold]
#[inline(never)]
pub(super) fn raise_underflow() {
    underflow(false);
}

/// Raise INEXACT when an inexact result was rounded in integer arithmetic.
#[cold]
#[inline(never)]
#[allow(dead_code)]
pub(super) fn raise_inexact() {
    static ONE: f64 = 1.0;
    static TINY: f64 = f64::from_bits(0x3c30_0000_0000_0000); // 2^-60
    let mut sink = 0.0;
    // SAFETY: volatile load/store keep the inexact addition at run time.
    unsafe {
        let one = core::ptr::read_volatile(&ONE);
        let tiny = core::ptr::read_volatile(&TINY);
        core::ptr::write_volatile(&mut sink, one + tiny);
    }
}

/// Round a result less than half a step from x in the direction of `delta`.
/// Callers pass a perturbation with magnitude |x|, scaled here by 2^-64.
#[cold]
#[inline(never)]
pub(super) fn round_tiny(x: f64, delta: f64) -> f64 {
    use super::arch::{Rounding, rounding_mode};

    let ax = x.to_bits() & !(1 << 63);
    if ax == 0 {
        return x;
    }
    // A subnormal input stays tiny at full precision. An inward correction
    // at the least normal input is tiny before rounding. On x86 it stays
    // tiny after full-precision rounding only in a mode that rounds inward.
    if ax < f64::MIN_POSITIVE.to_bits()
        || (ax == f64::MIN_POSITIVE.to_bits()
            && x.is_sign_negative() != delta.is_sign_negative()
            && (!cfg!(any(target_arch = "x86", target_arch = "x86_64"))
                || matches!(
                    (x.is_sign_negative(), rounding_mode()),
                    (_, Rounding::TowardZero) | (false, Rounding::Down) | (true, Rounding::Up)
                )))
    {
        raise_underflow();
    }
    const SCALE: f64 = f64::from_bits(0x43f0_0000_0000_0000); // 2^64
    // The scaled addition raises INEXACT and rounds x (1 ± 2^-64)
    // like the true result. If scaling back is inexact, rounding twice
    // in the same directed mode preserves the result.
    (x * SCALE + delta) * (1.0 / SCALE)
}

/// Round a signed constant whose exact magnitude is between `hi.abs()`
/// and the next midpoint, such as pi and its quarter turns.
#[cold]
#[inline(never)]
pub(super) fn round_constant_away(hi: f64) -> f64 {
    static TINY: f64 = f64::from_bits(0x3870_0000_0000_0000); // 2^-120
    // SAFETY: reading a valid static. The volatile load keeps the add
    // from folding so it uses the active rounding mode and raises INEXACT.
    let offset = unsafe { core::ptr::read_volatile(&TINY) };
    hi + offset.copysign(hi)
}

/// Add a double-double after applying a sign bit to both parts.
#[inline(always)]
pub(super) fn signed_sum(hi: f64, lo: f64, sign: u64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    {
        use core::arch::x86_64::{_mm_cvtsd_f64, _mm_set_sd, _mm_xor_pd};
        // SAFETY: SSE2 is part of the x86_64 baseline. Keep the parts
        // in FP registers while applying the sign before the addition.
        unsafe {
            let sign = _mm_set_sd(f64::from_bits(sign));
            _mm_cvtsd_f64(_mm_xor_pd(_mm_set_sd(hi), sign))
                + _mm_cvtsd_f64(_mm_xor_pd(_mm_set_sd(lo), sign))
        }
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        f64::from_bits(hi.to_bits() ^ sign) + f64::from_bits(lo.to_bits() ^ sign)
    }
}

/// Exact fused multiply-add for code specialised on `HW` (see `mla`): the
/// hardware instruction when `HW`, else the exact software fma (unlike
/// `mla`, never a separately rounded multiply and add).
#[inline(always)]
pub(crate) fn fma_t<const HW: bool>(a: f64, b: f64, c: f64) -> f64 {
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2"),
        target_arch = "aarch64"
    ))]
    if HW {
        // SAFETY: HW is only true when the CPU supports FMA (see above).
        return unsafe { super::fma_hw(a, b, c) };
    }
    super::fma::fma_soft(a, b, c)
}

/// Whether the current rounding mode is round-to-nearest, tested with two
/// additions: 1 + 3/4 ULP and 1 + 1/4 ULP round to different neighbours
/// only when rounding to nearest. Raises INEXACT, so only for paths whose
/// result is inexact anyway. Targets without directed rounding (or whose
/// mode the crate cannot read, see `arch::rounding_mode`) report true.
#[inline(always)]
pub(super) fn rounds_to_nearest() -> bool {
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2"),
        target_arch = "aarch64"
    ))]
    {
        // An opaque 1.0, so that the additions are not folded (at compile
        // time they would round to nearest).
        let mut one = 1.0f64;
        // SAFETY: an empty asm block: it only makes `one` opaque.
        unsafe {
            #[cfg(not(target_arch = "aarch64"))]
            core::arch::asm!(
                "/* {0} */",
                inout(xmm_reg) one,
                options(pure, nomem, nostack, preserves_flags)
            );
            #[cfg(target_arch = "aarch64")]
            core::arch::asm!(
                "/* {0:d} */",
                inout(vreg) one,
                options(pure, nomem, nostack, preserves_flags)
            );
        }
        const QUARTER_ULP: f64 = f64::from_bits(0x3c90_0000_0000_0000); // 2^-54
        const THREE_QUARTER_ULP: f64 = f64::from_bits(0x3ca8_0000_0000_0000); // 3 * 2^-54
        one + THREE_QUARTER_ULP > one + QUARTER_ULP
    }
    #[cfg(not(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2"),
        target_arch = "aarch64"
    )))]
    {
        true
    }
}

#[cfg(test)]
mod tests {
    #[cfg(all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ))]
    #[test]
    fn mul_err_soft_accurate_in_all_rounding_modes() {
        use super::mul_err;
        use core::hint::black_box;

        #[cfg(target_arch = "x86_64")]
        const MODES: [i32; 4] = [0x000, 0x400, 0x800, 0xc00];
        #[cfg(target_arch = "aarch64")]
        const MODES: [i32; 4] = [0x0000_0000, 0x0080_0000, 0x0040_0000, 0x00c0_0000];
        unsafe extern "C" {
            fn fesetround(round: i32) -> i32;
        }

        // Inputs that broke Veltkamp splitting in directed modes or overflowed
        // when |a| >= 2^995, plus pseudo-random pairs.
        let mut pairs = std::vec![
            (f64::from_bits(0x3fff_ffff_ffff_ffff), 1.5 + 2f64.powi(-25)),
            (f64::from_bits(0x3fff_ffff_ffff_ffff), -1.5 - 2f64.powi(-25)),
            (f64::from_bits(0x7e40_0000_0000_0001), 1.5 + 2f64.powi(-25)),
            (f64::from_bits(0x7e8f_ffff_ffff_ffff), 2f64.powi(-500)),
            (1.0 + 2f64.powi(-26), 1.0 + 2f64.powi(-27)),
        ];
        let mut s = 0x517c_c1b7_2722_0a95u64;
        for _ in 0..2000 {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            let ea = ((s % 800) as i32 - 400 + 1023) as u64;
            let a = f64::from_bits((s & (1u64 << 63)) | (ea << 52) | (s & ((1u64 << 52) - 1)));
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            let eb = ((s % 800) as i32 - 400 + 1023) as u64;
            let b = f64::from_bits((s & (1u64 << 63)) | (eb << 52) | (s & ((1u64 << 52) - 1)));
            pairs.push((a, b));
        }

        for mode in MODES {
            unsafe { fesetround(mode) };
            for &(a, b) in &pairs {
                let p = black_box(a) * black_box(b);
                if !p.is_finite() || p == 0.0 {
                    continue;
                }
                let got = mul_err::<false>(black_box(a), black_box(b), black_box(p));
                let exact = super::super::fma::fma_soft(a, b, -p);
                let tol = p.abs() * 2f64.powi(-101);
                assert!(
                    (got - exact).abs() <= tol,
                    "mul_err::<false>({a:e}, {b:e}) in mode {mode:#x}: got {got:e}, exact {exact:e}"
                );
            }
            unsafe { fesetround(MODES[0]) };
        }
    }
}
