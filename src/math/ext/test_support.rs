//! Test helpers shared by the `f80` / `f128` test suites: IEEE flag access,
//! rounding-mode lists, and MPFR reference rounding to an arbitrary binary format.

#![allow(dead_code, clippy::type_complexity)]

unsafe extern "C" {
    fn feclearexcept(flags: i32) -> i32;
    fn fetestexcept(flags: i32) -> i32;
}

pub(crate) const FE_INVALID: i32 = 1;
#[cfg(target_arch = "x86_64")]
pub(crate) const FE_DIVBYZERO: i32 = 4;
#[cfg(target_arch = "x86_64")]
pub(crate) const FE_OVERFLOW: i32 = 8;
#[cfg(target_arch = "x86_64")]
pub(crate) const FE_UNDERFLOW: i32 = 16;
#[cfg(target_arch = "x86_64")]
pub(crate) const FE_INEXACT: i32 = 32;
#[cfg(target_arch = "x86_64")]
pub(crate) const FE_ALL: i32 = 0x3d;
#[cfg(target_arch = "aarch64")]
pub(crate) const FE_DIVBYZERO: i32 = 2;
#[cfg(target_arch = "aarch64")]
pub(crate) const FE_OVERFLOW: i32 = 4;
#[cfg(target_arch = "aarch64")]
pub(crate) const FE_UNDERFLOW: i32 = 8;
#[cfg(target_arch = "aarch64")]
pub(crate) const FE_INEXACT: i32 = 16;
#[cfg(target_arch = "aarch64")]
pub(crate) const FE_ALL: i32 = 0x1f;

/// Run `f` in rounding mode `mode` and return its result and the raised flags.
pub(crate) fn with_flags<T>(mode: i32, f: impl FnOnce() -> T) -> (T, i32) {
    crate::test_rounding::with_rounding_mode(mode, || unsafe {
        assert_eq!(feclearexcept(FE_ALL), 0);
        let r = core::hint::black_box(f());
        (r, fetestexcept(FE_ALL))
    })
}

pub(crate) use crate::test_rounding::{FE_DOWNWARD, FE_TONEAREST, FE_TOWARDZERO, FE_UPWARD};

/// All four rounding modes.
pub(crate) const MODES: [i32; 4] = [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO];

/// Small deterministic xorshift generator for reproducible fuzzing.
pub(crate) struct XorShift(pub u64);

impl XorShift {
    pub(crate) fn next(&mut self) -> u64 {
        let mut s = self.0;
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        self.0 = s;
        s
    }

    /// Random significand bits with long runs of ones/zeros (stress for sticky bits).
    pub(crate) fn pattern(&mut self) -> u128 {
        let r = ((self.next() as u128) << 64) | self.next() as u128;
        match self.next() % 6 {
            0 => r,
            1 => r | ((1u128 << (self.next() % 100)) - 1),
            2 => r & !((1u128 << (self.next() % 120)) - 1),
            3 => r & 0xff,
            4 => !0u128 << (self.next() % 110),
            _ => (r >> (self.next() % 120)) ^ (!0u128 >> 20),
        }
    }
}

#[cfg(feature = "mpfr")]
pub(crate) mod mpfr {
    use rug::float::Round;
    use rug::{Float, Integer};

    pub(crate) const REF_PREC: u32 = 1200;

    pub(crate) fn round_of(mode: i32) -> Round {
        match mode {
            m if m == super::FE_DOWNWARD => Round::Down,
            m if m == super::FE_UPWARD => Round::Up,
            m if m == super::FE_TOWARDZERO => Round::Zero,
            _ => Round::Nearest,
        }
    }

    /// Exact `a + b` (precision grows with the exponent gap, so nothing is lost).
    pub(crate) fn exact_add(a: &Float, b: &Float) -> Float {
        let (Some(ea), Some(eb)) = (a.get_exp(), b.get_exp()) else {
            return Float::with_val(REF_PREC.max(a.prec()).max(b.prec()), a + b);
        };
        let p = a.prec().max(b.prec()) + ea.abs_diff(eb) + 8;
        Float::with_val(p, a + b)
    }

    /// Correctly round `v` to a binary format with `prec` significand bits and
    /// exponent range `[emin, emax]` (gradual underflow, IEEE overflow rules).
    /// Returns `None` for a NaN, otherwise `(negative, kind)` where `kind` is
    /// `Err(())` for infinity or `Ok((integer significand, quantum exponent))`
    /// with value `sig * 2^q` (`sig == 0` for zero).
    pub(crate) fn round_to_format(
        v: &Float,
        prec: u32,
        emin: i32,
        emax: i32,
        round: Round,
    ) -> Option<(bool, Result<(u128, i32), ()>)> {
        if v.is_nan() {
            return None;
        }
        let neg = v.is_sign_negative();
        if v.is_infinite() {
            return Some((neg, Err(())));
        }
        if v.is_zero() {
            return Some((neg, Ok((0, emin - (prec as i32 - 1)))));
        }
        let e = v.get_exp().unwrap() - 1;
        let q = e.max(emin) - (prec as i32 - 1);
        let scaled = Float::with_val(v.prec(), v >> q);
        let (n, _) = scaled.to_integer_round(round).unwrap();
        let mut sig: u128 = Integer::from(n.abs_ref()).to_u128().unwrap();
        let mut q = q;
        if sig >> prec != 0 {
            sig >>= 1;
            q += 1;
        }
        let max_q = emax - (prec as i32 - 1);
        if q > max_q {
            let to_max = match round {
                Round::Zero => true,
                Round::Down => !neg,
                Round::Up => neg,
                _ => false,
            };
            return Some((
                neg,
                if to_max {
                    Ok(((1u128 << prec) - 1, max_q))
                } else {
                    Err(())
                },
            ));
        }
        Some((neg, Ok((sig, q))))
    }
}
