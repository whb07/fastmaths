#[inline(always)]
pub(crate) unsafe fn fma_hw(a: f64, b: f64, c: f64) -> f64 {
    let out: f64;
    unsafe {
        core::arch::asm!(
            "fmadd {out:d}, {a:d}, {b:d}, {c:d}",
            out = out(vreg) out,
            a = in(vreg) a,
            b = in(vreg) b,
            c = in(vreg) c,
            options(pure, nomem, nostack)
        );
    }
    out
}

/// The rounding direction in FPCR (bits 22-23).
#[inline(always)]
pub(crate) fn rounding_mode() -> super::Rounding {
    let fpcr: u64;
    // SAFETY: reading FPCR has no side effects.
    unsafe {
        core::arch::asm!(
            "mrs {r}, fpcr",
            r = out(reg) fpcr,
            options(nomem, nostack, preserves_flags)
        );
    }
    match (fpcr >> 22) & 3 {
        0 => super::Rounding::Nearest,
        1 => super::Rounding::Up,
        2 => super::Rounding::Down,
        _ => super::Rounding::TowardZero,
    }
}
