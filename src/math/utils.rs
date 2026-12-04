//! Shared math helpers and constants.

use super::rint;

pub(crate) const PIO2_HI: f64 = f64::from_bits(0x3ff9_21fb_5444_2d18);
pub(crate) const PIO2_LO: f64 = f64::from_bits(0x3c91_a626_3314_5c07);

// fdlibm/glibc split: ln2 = LN2_HI + LN2_LO with LN2_HI chosen so n*LN2_HI is
// exact for moderately sized integer n (used by expm1/log1p style algorithms).
pub(crate) const LN2_HI: f64 = f64::from_bits(0x3fe6_2e42_fee0_0000);
pub(crate) const LN2_LO: f64 = f64::from_bits(0x3dea_39ef_3579_3c76);

pub(crate) const SPLIT: f64 = 134_217_729.0; // 2^27 + 1
pub(crate) const TWO54: f64 = f64::from_bits(0x4350_0000_0000_0000);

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
    #[cfg(any(target_arch = "x86_64", target_arch = "x86", target_arch = "aarch64"))]
    if HW {
        // SAFETY: HW is only true when the CPU supports FMA (see above).
        return unsafe { super::fma_hw(a, b, c) };
    }
    a * b + c
}

/// The exact rounding error a * b - p of p = RN(a * b): one FMA when `HW`,
/// else Dekker's product (for |a|, |b| < 2^995 and a * b far from underflow).
#[inline(always)]
pub(crate) fn mul_err<const HW: bool>(a: f64, b: f64, p: f64) -> f64 {
    #[cfg(any(target_arch = "x86_64", target_arch = "x86", target_arch = "aarch64"))]
    if HW {
        // SAFETY: HW is only true when the CPU supports FMA (see above).
        return unsafe { super::fma_hw(a, b, -p) };
    }
    let (ah, al) = split(a);
    let (bh, bl) = split(b);
    ((ah * bh - p) + ah * bl + al * bh) + al * bl
}

/// c - a * b, exactly when the result is representable and c - RN(a * b)
/// is exact (a division or square-root residual): one FMA when `HW`.
#[inline(always)]
pub(crate) fn residual<const HW: bool>(a: f64, b: f64, c: f64) -> f64 {
    #[cfg(any(target_arch = "x86_64", target_arch = "x86", target_arch = "aarch64"))]
    if HW {
        // SAFETY: HW is only true when the CPU supports FMA (see above).
        return unsafe { super::fma_hw(-a, b, c) };
    }
    let p = a * b;
    (c - p) - mul_err::<false>(a, b, p)
}

/// Veltkamp split of a into 26- and 27-bit halves, a = hi + lo exactly.
#[inline(always)]
fn split(a: f64) -> (f64, f64) {
    let t = SPLIT * a;
    let hi = t - (t - a);
    (hi, a - hi)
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

/// The NaN of a domain error, raising INVALID: super::domain_nan(x) is 0/0 for
/// finite x and NaN from inf - inf otherwise; a NaN x comes back quieted.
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

/// Exact fused multiply-add for code specialised on `HW` (see `mla`): the
/// hardware instruction when `HW`, else the exact software fma (unlike
/// `mla`, never a separately rounded multiply and add).
#[inline(always)]
pub(crate) fn fma_t<const HW: bool>(a: f64, b: f64, c: f64) -> f64 {
    #[cfg(any(target_arch = "x86_64", target_arch = "x86", target_arch = "aarch64"))]
    if HW {
        // SAFETY: HW is only true when the CPU supports FMA (see above).
        return unsafe { super::fma_hw(a, b, c) };
    }
    super::fma::fma_soft(a, b, c)
}
