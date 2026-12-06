//! log2(x) implementation.
//!
//! k + log2(1/invc) + log2(1 + r) on ln's table reduction, rounded once (see
//! `log::log2_or_log10`).

/// Base-2 logarithm.
#[inline]
pub fn log2(x: f64) -> f64 {
    dispatch_fma!(log2_impl, log2_fma, x)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn log2_fma(x: f64) -> f64 {
    log2_impl::<true>(x)
}

#[inline(always)]
fn log2_impl<const HW: bool>(x: f64) -> f64 {
    super::log::log2_or_log10::<HW, false>(x)
}
