// Architecture-specific helpers (e.g., FMA).

#[cfg(target_arch = "aarch64")]
mod aarch64;
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
mod x86;

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
pub(crate) use x86::inexact_is_masked_and_set;
#[cfg(all(
    any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2")
    ),
    not(target_feature = "sse4.1")
))]
pub(crate) use x86::sse41_detected;
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
pub(crate) use x86::{fma_detected, fma_hw, fma_hw_with_flags};

#[cfg(target_arch = "aarch64")]
pub(crate) use aarch64::{fma_hw, fma_hw as fma_hw_with_flags, mul_sub_hw, sub_mul_hw};

/// A rounding direction of the floating-point environment.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
#[cfg_attr(
    not(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2"),
        target_arch = "aarch64"
    )),
    allow(dead_code)
)]
pub(crate) enum Rounding {
    Nearest,
    Down,
    Up,
    TowardZero,
}

pub(crate) const HAS_ROUNDING_MODE: bool = cfg!(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2"),
    target_arch = "aarch64"
));

/// The current rounding direction, read from the control register (no
/// floating-point operation, so no exception flag is raised). Targets
/// without a readable mode (e.g. wasm, which only rounds to nearest)
/// report round-to-nearest.
#[inline(always)]
pub(crate) fn rounding_mode() -> Rounding {
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2")
    ))]
    {
        x86::rounding_mode()
    }
    #[cfg(target_arch = "aarch64")]
    {
        aarch64::rounding_mode()
    }
    #[cfg(not(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2"),
        target_arch = "aarch64"
    )))]
    {
        Rounding::Nearest
    }
}
