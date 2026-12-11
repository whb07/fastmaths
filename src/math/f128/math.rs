//! The `F128` routine family (glibc `*l` on `aarch64-unknown-linux-gnu`): the
//! encoding-specific pieces here, everything else from the shared implementation
//! in `ext::libm`.

use super::super::ext::ExtFloat;
use super::super::ext::libm::{Format, ext_libm_api, format_forwarding};
use super::super::utils::raise_underflow;
use super::{EXP_MASK, F128, FRAC_MASK, SIGN_BIT};

/// Classification constants matching `fastmaths`.
pub use super::super::{
    FP_ILOGB0, FP_ILOGBNAN, FP_INFINITE, FP_NAN, FP_NORMAL, FP_SUBNORMAL, FP_ZERO,
};

impl Format for F128 {
    const PREC: u32 = 113;
    const TINY_EXP: i32 = -120;
    const SMALL_EXP: i32 = -60;
    const EXP_FLOOR: i32 = -16550;
    const EXP_UNDERFLOW: f64 = -11440.0;
    const EXP2_UNDERFLOW: f64 = -16500.0;
    const EXP10_UNDERFLOW: f64 = -4970.0;
    const POW_UNDERFLOW: f64 = -11445.0;
    const ERF_SATURATE: f64 = 9.5;
    const ERFC_UNDERFLOW: f64 = 107.5;
    const ERFC_SATURATE: f64 = -10.0;
    const TGAMMA_UNDERFLOW: f64 = -1775.0;
    const TGAMMA_EXACT_MAX: f64 = 35.0;

    format_forwarding!(F128);

    #[inline(always)]
    fn from_parts(sign: bool, exp: i32, sig: u128) -> Self {
        let sign_bit = if sign { SIGN_BIT } else { 0 };
        F128::from_bits(sign_bit | (((exp + 16383) as u128) << 112) | (sig & FRAC_MASK))
    }

    /// AArch64 soft-float conversion: saturates by sign (a NaN by its sign bit).
    #[inline]
    fn invalid_i64(negative: bool) -> i64 {
        if negative { i64::MIN } else { i64::MAX }
    }

    #[inline]
    fn fpclassify(self) -> i32 {
        let u = self.to_bits();
        let exp = u & EXP_MASK;
        let frac = u & FRAC_MASK;
        if exp == EXP_MASK {
            if frac == 0 { FP_INFINITE } else { FP_NAN }
        } else if exp == 0 {
            if frac == 0 { FP_ZERO } else { FP_SUBNORMAL }
        } else {
            FP_NORMAL
        }
    }

    #[inline]
    fn copysign(self, sign: Self) -> Self {
        F128::from_bits((self.to_bits() & !SIGN_BIT) | (sign.to_bits() & SIGN_BIT))
    }

    fn nextafter(self, toward: Self) -> Self {
        if self.is_nan() || toward.is_nan() {
            return F128::nan2(self, toward);
        }
        if self == toward {
            return toward;
        }
        let ux = self.to_bits();
        let ax = ux & !SIGN_BIT;
        if ax == 0 {
            raise_underflow();
            return F128::from_bits((toward.to_bits() & SIGN_BIT) | 1);
        }
        let step_up = (!self.is_sign_negative() && toward > self)
            || (self.is_sign_negative() && toward < self);
        let next_u = if step_up { ux + 1 } else { ux - 1 };
        let next_ax = next_u & !SIGN_BIT;
        if next_ax == EXP_MASK {
            let _ = F128::overflow(self.is_sign_negative());
            return F128::from_bits(next_u);
        }
        if next_ax < (1u128 << 112) {
            raise_underflow();
        }
        F128::from_bits(next_u)
    }
}

ext_libm_api!(F128);
