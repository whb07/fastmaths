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

/// a * b - c with one rounding. For a product residual, c is the result
/// of rounding a * b. Pass it intact so LLVM cannot replace its negation
/// with FNMUL, which rounds the negated product in a different direction.
#[inline(always)]
pub(crate) fn mul_sub_hw(a: f64, b: f64, c: f64) -> f64 {
    let out: f64;
    // SAFETY: FNMSUB uses the scalar FP registers and the current FPCR.
    unsafe {
        core::arch::asm!(
            "fnmsub {out:d}, {a:d}, {b:d}, {c:d}",
            out = lateout(vreg) out,
            a = in(vreg) a,
            b = in(vreg) b,
            c = in(vreg) c,
            options(pure, nomem, nostack, preserves_flags)
        );
    }
    out
}

/// c - a * b with one rounding. Keep the sign change inside the FMA when
/// a is itself a rounded result, such as a quotient.
#[inline(always)]
pub(crate) fn sub_mul_hw(a: f64, b: f64, c: f64) -> f64 {
    let out: f64;
    // SAFETY: FMSUB uses the scalar FP registers and the current FPCR.
    unsafe {
        core::arch::asm!(
            "fmsub {out:d}, {a:d}, {b:d}, {c:d}",
            out = lateout(vreg) out,
            a = in(vreg) a,
            b = in(vreg) b,
            c = in(vreg) c,
            options(pure, nomem, nostack, preserves_flags)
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
