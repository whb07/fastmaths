#[cfg(target_arch = "x86")]
use core::arch::x86 as arch_intr;
#[cfg(target_arch = "x86_64")]
use core::arch::x86_64 as arch_intr;

/// Hardware fused multiply-add, for builds with the `fma` target feature:
/// the intrinsic, which LLVM schedules and folds like any other operation.
#[cfg(target_feature = "fma")]
#[inline(always)]
pub(crate) unsafe fn fma_hw(a: f64, b: f64, c: f64) -> f64 {
    // SAFETY: FMA (and SSE2) are enabled for the whole build (see the cfg).
    unsafe {
        arch_intr::_mm_cvtsd_f64(arch_intr::_mm_fmadd_sd(
            arch_intr::_mm_set_sd(a),
            arch_intr::_mm_set_sd(b),
            arch_intr::_mm_set_sd(c),
        ))
    }
}

#[cfg(not(target_feature = "fma"))]
pub(crate) use self::fma_hw_with_flags as fma_hw;

/// Hardware FMA with observable exception flags. Inline assembly also lets
/// generic builds inline FMA into callers after detecting support at run time.
#[inline(always)]
pub(crate) unsafe fn fma_hw_with_flags(a: f64, b: f64, c: f64) -> f64 {
    let mut r = a;
    // SAFETY (caller): the CPU supports FMA. vfmadd213sd r, b, c computes
    // r = b * r + c with a single rounding.
    unsafe {
        core::arch::asm!(
            "vfmadd213sd {r}, {b}, {c}",
            r = inout(xmm_reg) r,
            b = in(xmm_reg) b,
            c = in(xmm_reg) c,
            options(nomem, nostack)
        );
    }
    r
}

const FEAT_INIT: u8 = 1 << 0;
const FEAT_FMA: u8 = 1 << 1;
const FEAT_SSE41: u8 = 1 << 2;

/// Run-time CPUID feature detection for builds without `fma` / `sse4.1`.
/// The bitmask is cached; racing first calls just detect twice.
#[cold]
fn detect_features() -> u8 {
    let mut flags = FEAT_INIT;
    #[cfg(target_arch = "x86")]
    if !arch_intr::has_cpuid() {
        return flags;
    }
    // SAFETY: CPUID is available (always on x86_64, checked above on x86).
    // (`__cpuid` is a safe fn on newer toolchains, hence the allow.)
    #[allow(unused_unsafe)]
    let leaf1 = unsafe { arch_intr::__cpuid(1) };
    if leaf1.ecx & (1 << 19) != 0 {
        flags |= FEAT_SSE41;
    }
    let fma = leaf1.ecx & (1 << 12) != 0;
    let osxsave = leaf1.ecx & (1 << 27) != 0;
    let avx = leaf1.ecx & (1 << 28) != 0;
    if fma && osxsave && avx {
        // VEX-encoded instructions also need the OS to save XMM and YMM state.
        // SAFETY: OSXSAVE is set, so XGETBV is supported.
        let xcr0 = unsafe { arch_intr::_xgetbv(0) };
        if xcr0 & 0b110 == 0b110 {
            flags |= FEAT_FMA;
        }
    }
    flags
}

#[inline]
fn features() -> u8 {
    use core::sync::atomic::{AtomicU8, Ordering};
    static STATE: AtomicU8 = AtomicU8::new(0);
    let state = STATE.load(Ordering::Relaxed);
    if state != 0 {
        return state;
    }
    let flags = detect_features();
    STATE.store(flags, Ordering::Relaxed);
    flags
}

#[inline]
pub(crate) fn fma_detected() -> bool {
    features() & FEAT_FMA != 0
}

/// Run-time SSE4.1 detection (for `roundsd`), sharing the cached CPUID bitmask.
#[cfg(not(target_feature = "sse4.1"))]
#[inline]
pub(crate) fn sse41_detected() -> bool {
    features() & FEAT_SSE41 != 0
}

#[inline(always)]
fn mxcsr() -> u32 {
    let mut csr = core::mem::MaybeUninit::<u32>::uninit();
    // SAFETY: STMXCSR only stores MXCSR to the given address (SSE is
    // available per the cfg).
    unsafe {
        core::arch::asm!(
            "stmxcsr [{p}]",
            p = in(reg) csr.as_mut_ptr(),
            options(nostack, preserves_flags)
        );
        csr.assume_init()
    }
}

#[inline(always)]
pub(crate) fn inexact_is_masked_and_set() -> bool {
    const MASK_AND_STATUS: u32 = (1 << 12) | (1 << 5);
    mxcsr() & MASK_AND_STATUS == MASK_AND_STATUS
}

/// The rounding direction in MXCSR (bits 13-14), which governs SSE
/// arithmetic.
#[inline(always)]
pub(crate) fn rounding_mode() -> super::Rounding {
    match (mxcsr() >> 13) & 3 {
        0 => super::Rounding::Nearest,
        1 => super::Rounding::Down,
        2 => super::Rounding::Up,
        _ => super::Rounding::TowardZero,
    }
}
