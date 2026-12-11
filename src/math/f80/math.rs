//! The `F80` routine family (glibc `*l` on `x86_64`): the encoding-specific
//! pieces here, everything else from the shared implementation in `ext::libm`.

use super::super::ext::ExtFloat;
use super::super::ext::libm::{Format, ext_libm_api, format_forwarding};
use super::super::utils::raise_underflow;
use super::{F80, Kind80};

/// Classification constants matching `fastmaths`.
pub use super::super::{
    FP_ILOGB0, FP_ILOGBNAN, FP_INFINITE, FP_NAN, FP_NORMAL, FP_SUBNORMAL, FP_ZERO,
};

impl Format for F80 {
    const PREC: u32 = 64;
    const TINY_EXP: i32 = -70;
    const SMALL_EXP: i32 = -35;
    const EXP_FLOOR: i32 = -16500;
    const EXP_UNDERFLOW: f64 = -11405.0;
    const EXP2_UNDERFLOW: f64 = -16450.0;
    const EXP10_UNDERFLOW: f64 = -4955.0;
    const POW_UNDERFLOW: f64 = -11410.0;
    const ERF_SATURATE: f64 = 7.5;
    const ERFC_UNDERFLOW: f64 = 107.0;
    const ERFC_SATURATE: f64 = -8.0;
    const TGAMMA_UNDERFLOW: f64 = -1765.0;
    const TGAMMA_EXACT_MAX: f64 = 21.0;

    format_forwarding!(F80);

    #[inline(always)]
    fn from_parts(sign: bool, exp: i32, sig: u128) -> Self {
        let sign_bit = if sign { 0x8000u16 } else { 0 };
        F80::from_bits(sig as u64, sign_bit | ((exp + 16383) as u16))
    }

    /// x87 `fistp`: the "integer indefinite" for every invalid conversion.
    #[inline]
    fn invalid_i64(_negative: bool) -> i64 {
        i64::MIN
    }

    #[inline]
    fn fpclassify(self) -> i32 {
        match self.kind() {
            Kind80::Zero => FP_ZERO,
            Kind80::Normal => FP_NORMAL,
            Kind80::Subnormal => FP_SUBNORMAL,
            Kind80::Infinity => FP_INFINITE,
            Kind80::QuietNan | Kind80::SignalingNan | Kind80::Unsupported => FP_NAN,
        }
    }

    #[inline]
    fn copysign(self, sign: Self) -> Self {
        F80::from_bits(
            self.mantissa(),
            (self.sign_exp() & 0x7fff) | (sign.sign_exp() & 0x8000),
        )
    }

    fn nextafter(self, toward: Self) -> Self {
        if self.is_nan() || toward.is_nan() {
            return F80::nan2(self, toward);
        }
        if self == toward {
            return toward;
        }
        if self.is_zero() {
            let sign = toward.sign_exp() & 0x8000;
            raise_underflow();
            return F80::from_bits(1, sign);
        }
        // Canonicalize pseudo-denormals (exp == 0 && int_bit == 1) to exp == 1.
        let mut exp = self.biased_exp();
        let mut mant = self.mantissa();
        let sign = self.sign_exp() & 0x8000;
        if exp == 0 && (mant >> 63) != 0 {
            exp = 1;
        }
        let away = (!self.is_sign_negative() && toward > self)
            || (self.is_sign_negative() && toward < self);
        if away {
            if exp == 0 {
                mant += 1;
                if (mant >> 63) != 0 {
                    exp = 1;
                }
            } else if mant == u64::MAX {
                mant = 0x8000_0000_0000_0000;
                exp += 1;
                if exp == 0x7fff {
                    let _ = F80::overflow(sign != 0);
                    return F80::from_bits(0x8000_0000_0000_0000, sign | 0x7fff);
                }
            } else {
                mant += 1;
            }
        } else if exp == 0 {
            mant -= 1;
            raise_underflow();
            return F80::from_bits(mant, sign);
        } else if exp == 0x7fff {
            return F80::from_bits(u64::MAX, sign | 0x7ffe);
        } else if mant == 0x8000_0000_0000_0000 {
            exp -= 1;
            if exp == 0 {
                mant = 0x7fff_ffff_ffff_ffff;
                raise_underflow();
            } else {
                mant = u64::MAX;
            }
        } else {
            mant -= 1;
        }
        if exp == 0 {
            raise_underflow();
        }
        F80::from_bits(mant, sign | exp)
    }
}

ext_libm_api!(F80);
