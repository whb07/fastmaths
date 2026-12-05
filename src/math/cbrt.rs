//! cbrt(x): CORE-MATH's correctly rounded cube root.
//!
//! SPDX-License-Identifier: MIT. Origin: core-math/src/binary64/cbrt/cbrt.c,
//! Copyright (c) 2021-2022 Alexei Sibidanov; via the Rust port in rust-lang
//! libm by Trevor Gross (2025). Adapted here: the products' rounding errors
//! use the crate's per-build FMA dispatch, and the rounding mode is read
//! only in the rare hard-case path (the fast path's rounding test checks the
//! boundaries of every mode at once).
//!
//! x = zz 2^(3 et) with 1 <= |zz| < 8; a cubic polynomial and a cubic
//! Newton step give cbrt(zz) to ~50 bits, a second (linear) step in
//! double-double to ~100 bits as y1 + dy, and y1 is the rounded result
//! unless dy is within 2^-75 of a rounding boundary (then a further step,
//! and a short list of exceptional cases).

use super::arch::{Rounding, rounding_mode};
use super::mul_err;
use super::utils::{mul_err_approx, square_err_approx};

const ESCALE: [f64; 3] = [
    1.0,
    f64::from_bits(0x3ff4_28a2_f98d_728b), // 2^(1/3)
    f64::from_bits(0x3ff9_65fe_a53d_6e3d), // 2^(2/3)
];
// c0 + c1 z + c2 z^2 + c3 z^3 approximates z^(1/3) on [1, 2] (error < 9.2e-5).
const C: [f64; 4] = [
    f64::from_bits(0x3fe1_b0ba_bccf_ef9c),
    f64::from_bits(0x3fe2_c9a3_e94d_1da5),
    f64::from_bits(0xbfc4_dc30_b1a1_ddba),
    f64::from_bits(0x3f97_a8d3_e4ec_9b07),
];
const U0: f64 = f64::from_bits(0x3fd5_5555_5555_5555); // 1/3
const U1: f64 = f64::from_bits(0x3fcc_71c7_1c71_c71c); // 2/9
const RSC: [f64; 6] = [1.0, -1.0, 0.5, -0.5, 0.25, -0.25];
const TWO_M52: f64 = f64::from_bits(0x3cb0_0000_0000_0000);
const TWO_M53: f64 = f64::from_bits(0x3ca0_0000_0000_0000);
const TWO_M60: f64 = f64::from_bits(0x3c30_0000_0000_0000);
const TWO_M75: f64 = f64::from_bits(0x3b40_0000_0000_0000);
const TWO_M98: f64 = f64::from_bits(0x39d0_0000_0000_0000);
const SIG_MASK: u64 = (1 << 52) - 1;

// Low nine bits of the cube root of every odd residue modulo 512,
// packed alongside the inverse of its derivative modulo 512.
const ROOT_MOD_512: [u32; 256] = {
    let mut table = [0; 256];
    let mut root = 1u32;
    while root < 512 {
        let derivative = 3 * root * root;
        let mut inverse = 1u32;
        let mut i = 0;
        while i < 4 {
            inverse = inverse.wrapping_mul(2u32.wrapping_sub(derivative.wrapping_mul(inverse)));
            i += 1;
        }
        let cube = (root * root * root) & 511;
        table[(cube >> 1) as usize] = root | ((inverse & 511) << 9);
        root += 2;
    }
    table
};

const CUBE_RESIDUES_MOD_63: u64 = {
    let mut mask = 0;
    let mut i = 0;
    while i < 63 {
        mask |= 1 << ((i * i * i) % 63);
        i += 1;
    }
    mask
};

#[cold]
#[inline(never)]
fn exact_cube(odd: u64, exponent: i32, sign: u64) -> Option<f64> {
    let entry = ROOT_MOD_512[((odd & 511) >> 1) as usize];
    let root = u64::from(entry & 511);
    // Lift the root modulo 512 to a root modulo 512^2. A true root has
    // at most 18 significant bits and must equal this residue.
    let correction = odd.wrapping_sub(root * root * root) >> 9;
    let root = root + (((correction.wrapping_mul(u64::from(entry >> 9))) & 511) << 9);
    if root * root * root != odd {
        return None;
    }
    let binade = 63 - root.leading_zeros();
    let mantissa = (root << (52 - binade)) & SIG_MASK;
    let exponent = (exponent / 3 + binade as i32 + 1023) as u64;
    Some(f64::from_bits((sign << 63) | (exponent << 52) | mantissa))
}

/// Cube root, correctly rounded in every rounding mode.
#[inline]
pub fn cbrt(x: f64) -> f64 {
    dispatch_fma!(cbrt_impl, cbrt_fma, x)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
unsafe fn cbrt_fma(x: f64) -> f64 {
    cbrt_impl::<true>(x)
}

#[inline(always)]
fn cbrt_impl<const HW: bool>(x: f64) -> f64 {
    let hx = x.to_bits();
    let mut mant = hx & SIG_MASK;
    let sign = hx >> 63;
    let mut e = (hx >> 52) as u32 & 0x7ff;

    if ((e + 1) & 0x7ff) < 2 {
        let ix = hx & !(1 << 63);
        if e == 0x7ff || ix == 0 {
            // inf, NaN (quieted) or +-0.
            return x + x;
        }
        // Subnormal: normalize the mantissa.
        let nz = ix.leading_zeros() - 11;
        mant <<= nz;
        mant &= SIG_MASK;
        e = e.wrapping_sub(nz - 1);
    }

    e = e.wrapping_add(3072);
    let et = e / 3;
    let it = e % 3;

    // An exact cube has an exponent divisible by three after removing
    // all powers of two. The exponent of the odd significand is
    // e - 4147 + zeros, so it + zeros must be 1 modulo 3.
    const CUBE_EXPONENTS: u64 = 0x2492_4924_9249_2492;
    let significand = (1 << 52) | mant;
    let zeros = significand.trailing_zeros();
    if (CUBE_EXPONENTS >> (it + zeros)) & 1 != 0 {
        let odd = significand >> zeros;
        if (CUBE_RESIDUES_MOD_63 >> (odd % 63)) & 1 != 0 {
            let exponent = e as i32 - 4147 + zeros as i32;
            if let Some(exact) = exact_cube(odd, exponent, sign) {
                return exact;
            }
        }
    }

    let cvt1 = mant | (0x3ff << 52);
    // zz = x 2^-(3 et') in [1, 8) with x's sign: 2^it times z in [1, 2).
    let zz = f64::from_bits((cvt1 + (u64::from(it) << 52)) | (sign << 63));
    let isc = f64::from_bits(ESCALE[it as usize].to_bits() | (sign << 63));
    let z = f64::from_bits(cvt1);

    // y ~ z^(1/3), then a cubic Newton step on f(y) = 1 - z/y^3.
    let r = 1.0 / z;
    let rr = r * RSC[((it as usize) << 1) | sign as usize];
    let z2 = z * z;
    let c0 = C[0] + z * C[1];
    let c2 = C[2] + z * C[3];
    let mut y = c0 + z2 * c2;
    let mut y2 = y * y;
    let mut h = y2 * (y * r) - 1.0;
    y -= (h * y) * (U0 - U1 * h);
    // y ~ zz^(1/3) and rr ~ 1/zz: a linear Newton step with y^3 in
    // double-double (about 106 bits).
    y *= isc;
    y2 = y * y;
    let y2l = square_err_approx::<HW>(y, y2);
    let y3 = y2 * y;
    let y3l = mul_err_approx::<HW>(y, y2, y3) + y * y2l;
    h = ((y3 - zz) + y3l) * rr;
    let mut dy = h * (y * U0);
    let mut y1 = y - dy;
    dy = (y - y1) - dy;

    // zz^(1/3) ~ y1 + dy: y1 is correctly rounded unless dy is close to a
    // rounding boundary, 1/2 or 3/2 ULP(1) when rounding to nearest, 0 or
    // 1 ULP(1) in the directed modes. All four are checked, so the mode is
    // read only past this rare test.
    let ady = dy.to_bits() & !(1 << 63);
    // The nonzero boundaries have significands 1 or 1.5. Within 2^-75
    // of those values the encoding differs by at most 2^31 steps, even
    // below 2^-53 where the grid is finest. Masking off the exponent and
    // high fraction bit checks both significands in every binade.
    const WINDOW: u64 = 1 << 31;
    let offset = (ady + WINDOW) & ((1 << 51) - 1);
    if ady < TWO_M75.to_bits() || offset <= 2 * WINDOW {
        (y1, dy) = cbrt_hard_case::<HW>(y1, zz, rr, sign);
    }

    let mut cvt3 = y1.to_bits();
    cvt3 = cvt3.wrapping_add((et.wrapping_sub(342).wrapping_sub(1023) as u64) << 52);
    // The low 34 bits of y1 within 2^30 of a multiple of 2^34 (either side:
    // m1 is all ones when m0 is just below one): y1 may be an exact cube
    // root carrying a rounding error, so snap it to the 2^16 grid.
    let m0 = cvt3 << 30;
    let m1 = ((m0 as i64) >> 63) as u64;
    if (m0 ^ m1) <= (1 << 30) {
        let cvt4 = (y1.to_bits() + (1 << 15)) & 0xffff_ffff_ffff_0000;
        if ((f64::from_bits(cvt4) - y1) - dy).abs() < TWO_M60 || zz.abs() == 1.0 {
            cvt3 = (cvt3 + (1 << 15)) & 0xffff_ffff_ffff_0000;
        }
    }
    f64::from_bits(cvt3)
}

/// One more Newton step, and the exceptional cases where even that is too
/// close to a rounding boundary (for the current rounding mode).
#[cold]
#[inline(never)]
fn cbrt_hard_case<const HW: bool>(y1: f64, zz: f64, rr: f64, sign: u64) -> (f64, f64) {
    let mode = rounding_mode();
    let off = if mode == Rounding::Nearest {
        TWO_M53
    } else {
        0.0
    };
    let y2 = y1 * y1;
    let y2l = mul_err::<HW>(y1, y1, y2);
    let y3 = y2 * y1;
    let y3l = mul_err::<HW>(y1, y2, y3) + y1 * y2l;
    let h = ((y3 - zz) + y3l) * rr;
    let mut dy = h * (y1 * U0);
    let y = y1 - dy;
    dy = (y1 - y) - dy;
    let mut y1 = y;
    let ady = dy.abs();
    let ady0 = (ady - off).abs();
    let ady1 = (ady - (TWO_M52 + off)).abs();
    if ady0 < TWO_M98 || ady1 < TWO_M98 {
        let azz = zz.abs();
        // Cube roots this close to a rounding boundary, with the result.
        if azz == f64::from_bits(0x4009_b782_23aa_307c) {
            y1 = f64::from_bits(0x3ff7_9d15_d0e8_d59c).copysign(zz);
        }
        if azz == f64::from_bits(0x401a_202b_fc89_ddff) {
            y1 = f64::from_bits(0x3ffd_e87a_a837_820f).copysign(zz);
        }
        if mode != Rounding::Nearest {
            // Cube roots just above b (by under 2^-100): b rounded towards
            // zero, b + ULP rounded away from it.
            const WLIST: [(u64, u64); 7] = [
                (0x3ff3_a9cc_d7f0_22db, 0x3ff1_2361_60ba_9b93),
                (0x3ff7_845d_2faa_c6fe, 0x3ff2_3115_e657_e49c),
                (0x3ffd_1ef8_1cbb_be71, 0x3ff3_88fb_44cd_cf5a),
                (0x4000_a201_4f62_987c, 0x3ff4_6bcb_f47d_c1e8),
                (0x400f_e18a_044a_5501, 0x3ff9_5dec_fec9_c904),
                (0x401a_6bb8_c803_147b, 0x3ffe_0533_5a64_01de),
                (0x401a_c853_8a03_1cbd, 0x3ffe_281d_8709_8de8),
            ];
            let away = (mode == Rounding::Up && sign == 0) || (mode == Rounding::Down && sign == 1);
            for (a, b) in WLIST {
                if azz == f64::from_bits(a) {
                    let tmp = if away { TWO_M52 } else { 0.0 };
                    y1 = (f64::from_bits(b) + tmp).copysign(zz);
                }
            }
        }
    }
    (y1, dy)
}

#[cfg(test)]
mod tests {
    use super::cbrt;

    #[test]
    fn cbrt_near_dbl_max_is_finite_and_signed() {
        // cbrt(DBL_MAX) = 5.643803094122362e102 (correctly rounded, MPFR).
        let expected = f64::from_bits(0x5544_28a2_f98d_728b);
        assert_eq!(cbrt(f64::MAX), expected);
        assert_eq!(cbrt(-f64::MAX), -expected);
        let mut x = f64::MAX;
        for _ in 0..64 {
            let y = cbrt(x);
            assert!(y.is_finite() && y > 0.0, "cbrt({x:e}) = {y:e}");
            assert_eq!(cbrt(-x), -y, "cbrt(-{x:e})");
            x = f64::from_bits(x.to_bits() - 1);
        }
    }
}
