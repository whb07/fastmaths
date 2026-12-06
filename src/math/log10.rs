//! log10(x) implementation.
//!
//! k log10(2) + log10(1/invc) + log10(1 + r) on ln's table reduction, rounded
//! once (see `log::log2_or_log10`).

/// Base-10 logarithm.
#[inline]
pub fn log10(x: f64) -> f64 {
    dispatch_fma!(log10_impl, log10_fma, x)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn log10_fma(x: f64) -> f64 {
    log10_impl::<true>(x)
}

#[inline(always)]
fn log10_impl<const HW: bool>(x: f64) -> f64 {
    super::log::log2_or_log10::<HW, true>(x)
}
