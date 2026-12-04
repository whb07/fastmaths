/// Hardware fused multiply-add. `#[inline]` lets it inline into callers in
/// other modules that are compiled with (or are themselves marked) `fma`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "fma")]
#[inline]
pub(crate) unsafe fn fma_hw(a: f64, b: f64, c: f64) -> f64 {
    use core::arch::x86_64::{_mm_cvtsd_f64, _mm_fmadd_sd, _mm_set_sd};
    _mm_cvtsd_f64(_mm_fmadd_sd(_mm_set_sd(a), _mm_set_sd(b), _mm_set_sd(c)))
}

#[cfg(target_arch = "x86")]
#[target_feature(enable = "fma")]
#[inline]
pub(crate) unsafe fn fma_hw(a: f64, b: f64, c: f64) -> f64 {
    use core::arch::x86::{_mm_cvtsd_f64, _mm_fmadd_sd, _mm_set_sd};
    _mm_cvtsd_f64(_mm_fmadd_sd(_mm_set_sd(a), _mm_set_sd(b), _mm_set_sd(c)))
}

/// Run-time FMA detection for builds without the `fma` target feature.
/// The result is cached; racing first calls just detect twice.
#[cold]
fn detect_fma() -> bool {
    #[cfg(target_arch = "x86")]
    use core::arch::x86::{__cpuid, _xgetbv, has_cpuid};
    #[cfg(target_arch = "x86_64")]
    use core::arch::x86_64::{__cpuid, _xgetbv};

    #[cfg(target_arch = "x86")]
    if !has_cpuid() {
        return false;
    }
    // SAFETY: CPUID is available (always on x86_64, checked above on x86).
    // (`__cpuid` is a safe fn on newer toolchains, hence the allow.)
    #[allow(unused_unsafe)]
    let leaf1 = unsafe { __cpuid(1) };
    let fma = leaf1.ecx & (1 << 12) != 0;
    let osxsave = leaf1.ecx & (1 << 27) != 0;
    let avx = leaf1.ecx & (1 << 28) != 0;
    if !(fma && osxsave && avx) {
        return false;
    }
    // VEX-encoded instructions also need the OS to save XMM and YMM state.
    // SAFETY: OSXSAVE is set, so XGETBV is supported.
    let xcr0 = unsafe { _xgetbv(0) };
    xcr0 & 0b110 == 0b110
}

#[inline]
pub(crate) fn fma_detected() -> bool {
    use core::sync::atomic::{AtomicU8, Ordering};
    const UNKNOWN: u8 = 0;
    const NO: u8 = 1;
    const YES: u8 = 2;
    static STATE: AtomicU8 = AtomicU8::new(UNKNOWN);
    match STATE.load(Ordering::Relaxed) {
        YES => true,
        NO => false,
        _ => {
            let found = detect_fma();
            STATE.store(if found { YES } else { NO }, Ordering::Relaxed);
            found
        }
    }
}

/// Run-time SSE4.1 detection (for `roundsd`), cached like `fma_detected`.
#[cfg(not(target_feature = "sse4.1"))]
#[inline]
pub(crate) fn sse41_detected() -> bool {
    use core::sync::atomic::{AtomicU8, Ordering};
    const UNKNOWN: u8 = 0;
    const NO: u8 = 1;
    const YES: u8 = 2;
    static STATE: AtomicU8 = AtomicU8::new(UNKNOWN);
    match STATE.load(Ordering::Relaxed) {
        YES => true,
        NO => false,
        _ => {
            let found = detect_sse41();
            STATE.store(if found { YES } else { NO }, Ordering::Relaxed);
            found
        }
    }
}

#[cfg(not(target_feature = "sse4.1"))]
#[cold]
fn detect_sse41() -> bool {
    #[cfg(target_arch = "x86")]
    use core::arch::x86::{__cpuid, has_cpuid};
    #[cfg(target_arch = "x86_64")]
    use core::arch::x86_64::__cpuid;

    #[cfg(target_arch = "x86")]
    if !has_cpuid() {
        return false;
    }
    // SAFETY: CPUID is available (always on x86_64, checked above on x86).
    #[allow(unused_unsafe)]
    let leaf1 = unsafe { __cpuid(1) };
    leaf1.ecx & (1 << 19) != 0
}

/// The rounding direction in MXCSR (bits 13-14), which governs SSE
/// arithmetic.
#[cfg(any(target_arch = "x86_64", target_feature = "sse2"))]
#[inline(always)]
pub(crate) fn rounding_mode() -> super::Rounding {
    let mut csr: u32 = 0;
    // SAFETY: STMXCSR only stores MXCSR to the given address (SSE is
    // available per the cfg).
    unsafe {
        core::arch::asm!(
            "stmxcsr [{p}]",
            p = in(reg) &mut csr as *mut u32,
            options(nostack, preserves_flags)
        );
    }
    match (csr >> 13) & 3 {
        0 => super::Rounding::Nearest,
        1 => super::Rounding::Down,
        2 => super::Rounding::Up,
        _ => super::Rounding::TowardZero,
    }
}
