// Architecture-specific helpers (e.g., FMA).

#[cfg(target_arch = "aarch64")]
mod aarch64;
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
mod x86;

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

/// Whether the FP environment reports the INEXACT exception as both masked and
/// already set (used to skip redundant flag-preservation work). Returns false
/// on targets without an MXCSR check.
#[inline(always)]
pub(crate) fn inexact_is_masked_and_set() -> bool {
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2")
    ))]
    {
        x86::inexact_is_masked_and_set()
    }
    #[cfg(not(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2")
    )))]
    {
        false
    }
}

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

impl Rounding {
    /// Whether this mode rounds a value of the given sign away from zero.
    #[inline(always)]
    pub(crate) fn rounds_away(self, negative: bool) -> bool {
        self == if negative { Self::Down } else { Self::Up }
    }

    /// Whether this mode rounds a value of the given sign toward zero.
    #[inline(always)]
    pub(crate) fn rounds_inward(self, negative: bool) -> bool {
        self == Self::TowardZero || self.rounds_away(!negative)
    }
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
