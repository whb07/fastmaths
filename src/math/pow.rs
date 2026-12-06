//! pow(x,y) implementation.
//!
//! SPDX-License-Identifier: MIT
//! Algorithm structure adapted from Arm `optimized-routines`
//! (Copyright (c) 2018-2024, Arm Limited.). See `THIRD_PARTY_NOTICES`.
//!
//! Table-driven exp(y log|x|) with log|x| in double-double from its own
//! 128-entry MPFR-generated table (`POW_LOG_*`, see
//! `scripts/generate_exp_log_tables.c`) and exp's core taking the low part as
//! a tail (`exp::exp_with_tail`). Negative x with |y| <= 64 an integer uses
//! exact double-double repeated multiplication (`powi`).

use super::{LN2_HI, LN2_LO, f64_from_bits, f64_to_bits, fma_internal};

const POW_LOG_TABLE_BITS: u32 = 7;
const POW_LOG_N: u64 = 1u64 << POW_LOG_TABLE_BITS;
const POW_LOG_OFF: u64 = 0x3fe6_9555_0000_0000u64;

const POWI_EXP_CUTOFF: i64 = 64;
const TWO_POW_M65: f64 = f64::from_bits(0x3be0_0000_0000_0000);
const TWO_POW_63: f64 = f64::from_bits(0x43e0_0000_0000_0000);
const POW_LOG_A: [f64; 7] = [
    f64::from_bits(0xbfe0000000000000),
    f64::from_bits(0xbfe5555555555558),
    f64::from_bits(0x3fe0000000000002),
    f64::from_bits(0x3fe999999972dcbb),
    f64::from_bits(0xbfe5555555327825),
    f64::from_bits(0xbff24953841bcaf9),
    f64::from_bits(0x3ff0002a400bf841),
];

const POW_LOG_INVC: [u64; 128] = [
    0x3ff6a00000000000u64,
    0x3ff6800000000000u64,
    0x3ff6600000000000u64,
    0x3ff6400000000000u64,
    0x3ff6200000000000u64,
    0x3ff6000000000000u64,
    0x3ff5e00000000000u64,
    0x3ff5c00000000000u64,
    0x3ff5a00000000000u64,
    0x3ff5800000000000u64,
    0x3ff5600000000000u64,
    0x3ff5600000000000u64,
    0x3ff5400000000000u64,
    0x3ff5200000000000u64,
    0x3ff5000000000000u64,
    0x3ff4e00000000000u64,
    0x3ff4c00000000000u64,
    0x3ff4a00000000000u64,
    0x3ff4a00000000000u64,
    0x3ff4800000000000u64,
    0x3ff4600000000000u64,
    0x3ff4400000000000u64,
    0x3ff4200000000000u64,
    0x3ff4000000000000u64,
    0x3ff4000000000000u64,
    0x3ff3e00000000000u64,
    0x3ff3c00000000000u64,
    0x3ff3a00000000000u64,
    0x3ff3a00000000000u64,
    0x3ff3800000000000u64,
    0x3ff3600000000000u64,
    0x3ff3400000000000u64,
    0x3ff3400000000000u64,
    0x3ff3200000000000u64,
    0x3ff3000000000000u64,
    0x3ff3000000000000u64,
    0x3ff2e00000000000u64,
    0x3ff2c00000000000u64,
    0x3ff2c00000000000u64,
    0x3ff2a00000000000u64,
    0x3ff2800000000000u64,
    0x3ff2600000000000u64,
    0x3ff2600000000000u64,
    0x3ff2400000000000u64,
    0x3ff2400000000000u64,
    0x3ff2200000000000u64,
    0x3ff2000000000000u64,
    0x3ff2000000000000u64,
    0x3ff1e00000000000u64,
    0x3ff1c00000000000u64,
    0x3ff1c00000000000u64,
    0x3ff1a00000000000u64,
    0x3ff1a00000000000u64,
    0x3ff1800000000000u64,
    0x3ff1600000000000u64,
    0x3ff1600000000000u64,
    0x3ff1400000000000u64,
    0x3ff1400000000000u64,
    0x3ff1200000000000u64,
    0x3ff1000000000000u64,
    0x3ff1000000000000u64,
    0x3ff0e00000000000u64,
    0x3ff0e00000000000u64,
    0x3ff0c00000000000u64,
    0x3ff0c00000000000u64,
    0x3ff0a00000000000u64,
    0x3ff0a00000000000u64,
    0x3ff0800000000000u64,
    0x3ff0800000000000u64,
    0x3ff0600000000000u64,
    0x3ff0400000000000u64,
    0x3ff0400000000000u64,
    0x3ff0200000000000u64,
    0x3ff0200000000000u64,
    0x3ff0000000000000u64,
    0x3ff0000000000000u64,
    0x3fefc00000000000u64,
    0x3fef800000000000u64,
    0x3fef400000000000u64,
    0x3fef000000000000u64,
    0x3feec00000000000u64,
    0x3fee800000000000u64,
    0x3fee400000000000u64,
    0x3fee200000000000u64,
    0x3fede00000000000u64,
    0x3feda00000000000u64,
    0x3fed600000000000u64,
    0x3fed400000000000u64,
    0x3fed000000000000u64,
    0x3fecc00000000000u64,
    0x3feca00000000000u64,
    0x3fec600000000000u64,
    0x3fec400000000000u64,
    0x3fec000000000000u64,
    0x3febe00000000000u64,
    0x3feba00000000000u64,
    0x3feb800000000000u64,
    0x3feb400000000000u64,
    0x3feb200000000000u64,
    0x3feae00000000000u64,
    0x3feac00000000000u64,
    0x3feaa00000000000u64,
    0x3fea600000000000u64,
    0x3fea400000000000u64,
    0x3fea000000000000u64,
    0x3fe9e00000000000u64,
    0x3fe9c00000000000u64,
    0x3fe9a00000000000u64,
    0x3fe9600000000000u64,
    0x3fe9400000000000u64,
    0x3fe9200000000000u64,
    0x3fe9000000000000u64,
    0x3fe8c00000000000u64,
    0x3fe8a00000000000u64,
    0x3fe8800000000000u64,
    0x3fe8600000000000u64,
    0x3fe8400000000000u64,
    0x3fe8200000000000u64,
    0x3fe7e00000000000u64,
    0x3fe7c00000000000u64,
    0x3fe7a00000000000u64,
    0x3fe7800000000000u64,
    0x3fe7600000000000u64,
    0x3fe7400000000000u64,
    0x3fe7200000000000u64,
    0x3fe7000000000000u64,
    0x3fe6e00000000000u64,
    0x3fe6c00000000000u64,
];

const POW_LOG_LOGC: [u64; 128] = [
    0xbfd62c82f2b9c000u64,
    0xbfd5d1bdbf581000u64,
    0xbfd5767717456000u64,
    0xbfd51aad872e0000u64,
    0xbfd4be5f95778000u64,
    0xbfd4618bc21c6000u64,
    0xbfd404308686a000u64,
    0xbfd3a64c55694000u64,
    0xbfd347dd9a988000u64,
    0xbfd2e8e2bae12000u64,
    0xbfd2895a13de8000u64,
    0xbfd2895a13de8000u64,
    0xbfd22941fbcf8000u64,
    0xbfd1c898c169a000u64,
    0xbfd1675cababa000u64,
    0xbfd1058bf9ae5000u64,
    0xbfd0a324e2739000u64,
    0xbfd0402594b4d000u64,
    0xbfd0402594b4d000u64,
    0xbfcfb9186d5e4000u64,
    0xbfcef0adcbdc6000u64,
    0xbfce27076e2b0000u64,
    0xbfcd5c216b4fc000u64,
    0xbfcc8ff7c79aa000u64,
    0xbfcc8ff7c79aa000u64,
    0xbfcbc286742d8000u64,
    0xbfcaf3c94e80c000u64,
    0xbfca23bc1fe2c000u64,
    0xbfca23bc1fe2c000u64,
    0xbfc9525a9cf46000u64,
    0xbfc87fa06520c000u64,
    0xbfc7ab890210e000u64,
    0xbfc7ab890210e000u64,
    0xbfc6d60fe719e000u64,
    0xbfc5ff3070a7a000u64,
    0xbfc5ff3070a7a000u64,
    0xbfc526e5e3a1c000u64,
    0xbfc44d2b6ccb8000u64,
    0xbfc44d2b6ccb8000u64,
    0xbfc371fc201e8000u64,
    0xbfc29552f8200000u64,
    0xbfc1b72ad52f6000u64,
    0xbfc1b72ad52f6000u64,
    0xbfc0d77e7cd08000u64,
    0xbfc0d77e7cd08000u64,
    0xbfbfec9131dc0000u64,
    0xbfbe27076e2b0000u64,
    0xbfbe27076e2b0000u64,
    0xbfbc5e548f5bc000u64,
    0xbfba926d3a4ac000u64,
    0xbfba926d3a4ac000u64,
    0xbfb8c345d6318000u64,
    0xbfb8c345d6318000u64,
    0xbfb6f0d28ae58000u64,
    0xbfb51b073f060000u64,
    0xbfb51b073f060000u64,
    0xbfb341d7961bc000u64,
    0xbfb341d7961bc000u64,
    0xbfb16536eea38000u64,
    0xbfaf0a30c0118000u64,
    0xbfaf0a30c0118000u64,
    0xbfab42dd71198000u64,
    0xbfab42dd71198000u64,
    0xbfa77458f6330000u64,
    0xbfa77458f6330000u64,
    0xbfa39e87b9fe8000u64,
    0xbfa39e87b9fe8000u64,
    0xbf9f829b0e780000u64,
    0xbf9f829b0e780000u64,
    0xbf97b91b07d60000u64,
    0xbf8fc0a8b0fc0000u64,
    0xbf8fc0a8b0fc0000u64,
    0xbf7fe02a6b100000u64,
    0xbf7fe02a6b100000u64,
    0x8000000000000000u64,
    0x8000000000000000u64,
    0x3f80101575880000u64,
    0x3f90205658930000u64,
    0x3f98492528c90000u64,
    0x3fa0415d89e78000u64,
    0x3fa466aed42e0000u64,
    0x3fa894aa149f8000u64,
    0x3faccb73cddd8000u64,
    0x3faeea31c0068000u64,
    0x3fb1973bd1464000u64,
    0x3fb3bdf5a7d20000u64,
    0x3fb5e95a4d978000u64,
    0x3fb700d30aeac000u64,
    0x3fb9335e5d594000u64,
    0x3fbb6ac88dad4000u64,
    0x3fbc885801bc4000u64,
    0x3fbec739830a0000u64,
    0x3fbfe89139dbc000u64,
    0x3fc1178e8227e000u64,
    0x3fc1aa2b7e240000u64,
    0x3fc2d1610c868000u64,
    0x3fc365fcb015a000u64,
    0x3fc4913d8333c000u64,
    0x3fc527e5e4a1c000u64,
    0x3fc6574ebe8c2000u64,
    0x3fc6f0128b756000u64,
    0x3fc7898d85444000u64,
    0x3fc8beafeb390000u64,
    0x3fc95a5adcf70000u64,
    0x3fca93ed3c8ae000u64,
    0x3fcb31d8575bc000u64,
    0x3fcbd087383be000u64,
    0x3fcc6ffbc6f00000u64,
    0x3fcdb13db0d48000u64,
    0x3fce530effe72000u64,
    0x3fcef5ade4dd0000u64,
    0x3fcf991c6cb3c000u64,
    0x3fd07138604d6000u64,
    0x3fd0c42d67616000u64,
    0x3fd1178e8227e000u64,
    0x3fd16b5ccbad0000u64,
    0x3fd1bf99635a7000u64,
    0x3fd214456d0ec000u64,
    0x3fd2bef07cdc9000u64,
    0x3fd314f1e1d36000u64,
    0x3fd36b6776be1000u64,
    0x3fd3c25277333000u64,
    0x3fd419b423d5f000u64,
    0x3fd4718dc271c000u64,
    0x3fd4c9e09e173000u64,
    0x3fd522ae0738a000u64,
    0x3fd57bf753c8d000u64,
    0x3fd5d5bddf596000u64,
];

const POW_LOG_LOGCTAIL: [u64; 128] = [
    0xbd3e54bdbd7c8a98u64,
    0x3d38d6bdc9c7c238u64,
    0x3d364ead9524d7cau64,
    0x3d3f4bd8db0a7cc1u64,
    0x3d3d7c92cd9ad824u64,
    0x3d13d82f484c84ccu64,
    0xbd3f8ef43049f7d3u64,
    0xbd37a71cbcd735d0u64,
    0x3d25594dd4c58092u64,
    0x3d267b1e99b72bd8u64,
    0xbd3a8d7ad24c13f0u64,
    0xbd3a8d7ad24c13f0u64,
    0x3d3a6976f5eb0963u64,
    0x3d381410e5c62affu64,
    0xbd38380e731f55c4u64,
    0x3d34ab9d817d52cdu64,
    0xbd0c6bee7ef4030eu64,
    0xbcf036b89ef42d7fu64,
    0xbcf036b89ef42d7fu64,
    0x3d0d572aab993c87u64,
    0x3d2b26b79c86af24u64,
    0x3d3a342c2af0003cu64,
    0x3d21ba91bbca681bu64,
    0x3d27794f689f8434u64,
    0x3d27794f689f8434u64,
    0xbd39ac53f39d121cu64,
    0x3cba4e633fcd9066u64,
    0x3d3539cd91dc9f0bu64,
    0x3d3539cd91dc9f0bu64,
    0x3d3297137d9f158fu64,
    0xbd322120401202fcu64,
    0x3d2bdb9072534a58u64,
    0x3d2bdb9072534a58u64,
    0x3d3bc6e557134767u64,
    0x3d38586f183bebf2u64,
    0x3d38586f183bebf2u64,
    0x3d3790ba37fc5238u64,
    0x3d170cc16135783cu64,
    0x3d170cc16135783cu64,
    0xbd3ee8779b2d8abcu64,
    0x3d35b967f4471dfcu64,
    0xbd2e80a41811a396u64,
    0xbd2e80a41811a396u64,
    0xbd3cb2cd2ee2f482u64,
    0xbd3cb2cd2ee2f482u64,
    0x3d354555d1ae6607u64,
    0x3d2a342c2af0003cu64,
    0x3d2a342c2af0003cu64,
    0xbd1d0c57585fbe06u64,
    0xbd3563650bd22a9cu64,
    0xbd3563650bd22a9cu64,
    0xbd3b20f5acb42a66u64,
    0xbd3b20f5acb42a66u64,
    0x3d34b4641b664613u64,
    0xbd383f69278e686au64,
    0xbd383f69278e686au64,
    0xbd31d09299837610u64,
    0xbd31d09299837610u64,
    0x3d147c5e768fa309u64,
    0x3d2d599e83368e91u64,
    0x3d2d599e83368e91u64,
    0x3d1c827ae5d6704cu64,
    0x3d1c827ae5d6704cu64,
    0x3d3181dce586af09u64,
    0x3d3181dce586af09u64,
    0xbd3eafd480ad9015u64,
    0xbd3eafd480ad9015u64,
    0xbd2980267c7e09e4u64,
    0xbd2980267c7e09e4u64,
    0x3d33b955b602ace4u64,
    0xbcdf1e7cf6d3a69cu64,
    0xbcdf1e7cf6d3a69cu64,
    0xbd19e23f0dda40e4u64,
    0xbd19e23f0dda40e4u64,
    0x0000000000000000u64,
    0x0000000000000000u64,
    0x3d3bce251998b506u64,
    0x3d3611d27c8e8417u64,
    0xbd2aa0ba325a0c34u64,
    0xbd3dddc7f461c516u64,
    0xbd2c167375bdfd28u64,
    0x3d39a19a8be97661u64,
    0x3d3965c36e09f5feu64,
    0x3d3c3dd83606d891u64,
    0x3d3566d154f930b3u64,
    0xbd319bd0ad125895u64,
    0x3d31cb7ce1d17171u64,
    0x3cec1e8da99ded32u64,
    0x3d23115c3abd47dau64,
    0x3d3b1bdff50225c7u64,
    0x3d2646d1c65aacd3u64,
    0x3d311fcba80cdd10u64,
    0x3d356594d82f7a82u64,
    0x3d21ef78ce2d07f2u64,
    0xbd31ac38dde3b366u64,
    0x3d039d6ccb81b4a1u64,
    0xbd3fd3a0afb9691bu64,
    0xbd353e43558124c4u64,
    0xbd34e60b8d4b411du64,
    0xbd398c1d34f0f462u64,
    0x3d3577390d31ef0fu64,
    0x3d38e67be3dbaf3fu64,
    0xbd073d54aae92cd1u64,
    0x3d07f22858a0ff6fu64,
    0xbd28724350562169u64,
    0x3d3c794e562a63cbu64,
    0xbd2d4bc4595412b6u64,
    0x3d3ee138d3a69d43u64,
    0x3d32806a847527e6u64,
    0xbd3fdbdbb13f7c18u64,
    0xbcca211565bb8e11u64,
    0xbd390d04cd7cc834u64,
    0xbd3e76324e912b17u64,
    0x3d27188b163ceae9u64,
    0x3d31ef78ce2d07f2u64,
    0xbd323299042d74bfu64,
    0xbd31ac89575c2125u64,
    0xbd3caf0428b728a3u64,
    0x3d2a9cfa4a5004f4u64,
    0xbd28e27ad3213cb8u64,
    0x3d116ecdb0f177c8u64,
    0x3d183b54b606bd5cu64,
    0xbd3ce379226de3ecu64,
    0x3d306c18fb4c14c5u64,
    0xbd2e20891b0ad8a4u64,
    0x3d2ebe708164c759u64,
    0x3d1fadedee5d40efu64,
    0xbd0a0b2a08a465dcu64,
];

#[inline]
fn classify_integer(x: f64) -> (bool, bool) {
    if !x.is_finite() {
        return (false, false);
    }
    let ux = f64_to_bits(x) & 0x7fff_ffff_ffff_ffffu64;
    let exp = ((ux >> 52) & 0x7ff) as i32;
    if exp < 1023 {
        return (x == 0.0, false);
    }
    if exp > 1075 {
        return (true, false);
    }
    let frac_bits = 52 - (exp - 1023);
    if frac_bits == 0 {
        let odd = (ux & 1) != 0;
        return (true, odd);
    }
    let mask = (1u64 << frac_bits) - 1;
    if (ux & mask) != 0 {
        return (false, false);
    }
    let odd = ((ux >> frac_bits) & 1) != 0;
    (true, odd)
}

#[inline]
fn dd_mul(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> (f64, f64) {
    let p = a_hi * b_hi;
    if !p.is_finite() || !a_hi.is_finite() || !b_hi.is_finite() {
        return (p, 0.0);
    }
    let e = fma_internal(a_hi, b_hi, -p) + (a_hi * b_lo + a_lo * b_hi) + (a_lo * b_lo);
    let hi = p + e;
    let lo = (p - hi) + e;
    (hi, lo)
}

#[inline]
fn dd_recip(a_hi: f64, a_lo: f64) -> f64 {
    if a_hi == 0.0 {
        if a_lo == 0.0 {
            return f64::INFINITY;
        }
        return 1.0 / a_lo;
    }
    // Newton refinement of reciprocal using double-double product.
    let mut r = 1.0 / a_hi;
    // For very small a_hi, the naive reciprocal can overflow to inf and the
    // Newton step would turn into inf + (-inf) = NaN. In that regime the true
    // reciprocal overflows too (a_lo is only a tiny correction), so return +inf.
    if !r.is_finite() {
        return f64::INFINITY;
    }
    for _ in 0..2 {
        let (p_hi, p_lo) = dd_mul(a_hi, a_lo, r, 0.0);
        let mut err = 1.0 - p_hi;
        err -= p_lo;
        r = r + r * err;
    }
    r
}

fn powi(base: f64, mut exp: i64) -> f64 {
    if exp == 0 {
        return 1.0;
    }
    let neg = exp < 0;
    if neg {
        exp = -exp;
    }
    let mut acc_hi = 1.0;
    let mut acc_lo = 0.0;
    let mut b_hi = base;
    let mut b_lo = 0.0;
    let mut e = exp as u64;
    while e != 0 {
        if (e & 1) != 0 {
            let (hi, lo) = dd_mul(acc_hi, acc_lo, b_hi, b_lo);
            acc_hi = hi;
            acc_lo = lo;
        }
        e >>= 1;
        if e == 0 {
            // Don't square once more after the last bit: that value is
            // unused and could overflow (pow(-DBL_MAX, 1) raised OVERFLOW).
            break;
        }
        let (hi, lo) = dd_mul(b_hi, b_lo, b_hi, b_lo);
        b_hi = hi;
        b_lo = lo;
    }
    if !neg {
        return acc_hi + acc_lo;
    }

    dd_recip(acc_hi, acc_lo)
}

#[inline]
fn log_inline_generic(ix: u64, tail: &mut f64) -> f64 {
    let tmp = ix.wrapping_sub(POW_LOG_OFF);
    let i = ((tmp >> (52 - POW_LOG_TABLE_BITS)) & (POW_LOG_N - 1)) as usize;
    let k = ((tmp as i64) >> 52) as i32;
    let iz = ix.wrapping_sub(tmp & (0x0fffu64 << 52));
    let z = f64_from_bits(iz);
    let kd = k as f64;

    let invc = f64_from_bits(POW_LOG_INVC[i]);
    let logc = f64_from_bits(POW_LOG_LOGC[i]);
    let logctail = f64_from_bits(POW_LOG_LOGCTAIL[i]);

    let zhi = f64_from_bits((iz.wrapping_add(1u64 << 31)) & (!0u64 << 32));
    let zlo = z - zhi;
    let rhi = zhi * invc - 1.0;
    let rlo = zlo * invc;
    let r = rhi + rlo;

    let t1 = kd * LN2_HI + logc;
    let t2 = t1 + r;
    let lo1 = kd * LN2_LO + logctail;
    let lo2 = t1 - t2 + r;

    let ar = POW_LOG_A[0] * r;
    let ar2 = r * ar;
    let ar3 = r * ar2;

    let arhi = POW_LOG_A[0] * rhi;
    let arhi2 = rhi * arhi;
    let hi = t2 + arhi2;
    let lo3 = rlo * (ar + arhi);
    let lo4 = t2 - hi + arhi2;

    let p = ar3
        * (POW_LOG_A[1]
            + r * POW_LOG_A[2]
            + ar2 * (POW_LOG_A[3] + r * POW_LOG_A[4] + ar2 * (POW_LOG_A[5] + r * POW_LOG_A[6])));
    let lo = lo1 + lo2 + lo3 + lo4 + p;
    let y = hi + lo;
    *tail = hi - y + lo;
    y
}

#[inline(always)]
fn log_inline_fma(ix: u64, tail: &mut f64) -> f64 {
    let tmp = ix.wrapping_sub(POW_LOG_OFF);
    let i = ((tmp >> (52 - POW_LOG_TABLE_BITS)) & (POW_LOG_N - 1)) as usize;
    let k = ((tmp as i64) >> 52) as i32;
    let iz = ix.wrapping_sub(tmp & (0x0fffu64 << 52));
    let z = f64_from_bits(iz);
    let kd = k as f64;

    let invc = f64_from_bits(POW_LOG_INVC[i]);
    let logc = f64_from_bits(POW_LOG_LOGC[i]);
    let logctail = f64_from_bits(POW_LOG_LOGCTAIL[i]);

    let r = super::fma_t::<true>(z, invc, -1.0);

    let t1 = kd * LN2_HI + logc;
    let t2 = t1 + r;
    let lo1 = kd * LN2_LO + logctail;
    let lo2 = t1 - t2 + r;

    let ar = POW_LOG_A[0] * r;
    let ar2 = r * ar;
    let ar3 = r * ar2;

    let hi = t2 + ar2;
    let lo3 = super::mul_err::<true>(ar, r, ar2);
    let lo4 = t2 - hi + ar2;

    let p = ar3
        * (POW_LOG_A[1]
            + r * POW_LOG_A[2]
            + ar2 * (POW_LOG_A[3] + r * POW_LOG_A[4] + ar2 * (POW_LOG_A[5] + r * POW_LOG_A[6])));
    let lo = lo1 + lo2 + lo3 + lo4 + p;
    let y = hi + lo;
    *tail = hi - y + lo;
    y
}

#[inline]
fn mul_log_generic(y: f64, hi: f64, lo: f64) -> (f64, f64) {
    let yhi = f64_from_bits(f64_to_bits(y) & (!0u64 << 27));
    let ylo = y - yhi;
    let lhi = f64_from_bits(f64_to_bits(hi) & (!0u64 << 27));
    let llo = hi - lhi + lo;
    let ehi = yhi * lhi;
    let elo = ylo * lhi + y * llo;
    (ehi, elo)
}

#[inline(always)]
fn mul_log_fma(y: f64, hi: f64, lo: f64) -> (f64, f64) {
    let ehi = y * hi;
    let elo = y * lo + super::mul_err::<true>(y, hi, ehi);
    (ehi, elo)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn pow_exp_fma(ix: u64, y: f64, negative: bool) -> f64 {
    pow_exp_impl::<true>(ix, y, negative)
}

#[inline(always)]
fn pow_exp_impl<const HW: bool>(ix: u64, y: f64, negative: bool) -> f64 {
    if !super::utils::rounds_to_nearest() {
        return pow_exp_directed::<HW>(ix, y, negative);
    }
    let (ehi, elo) = pow_argument::<HW>(ix, y);
    let nearest = super::arch::HAS_ROUNDING_MODE || cfg!(target_family = "wasm");
    super::exp::exp_with_tail::<HW>(ehi, elo, negative, nearest)
}

#[inline(always)]
fn pow_argument<const HW: bool>(ix: u64, y: f64) -> (f64, f64) {
    let mut lo = 0.0;
    if HW {
        let hi = log_inline_fma(ix, &mut lo);
        mul_log_fma(y, hi, lo)
    } else {
        let hi = log_inline_generic(ix, &mut lo);
        mul_log_generic(y, hi, lo)
    }
}

#[cold]
#[inline(never)]
fn pow_exp_directed<const HW: bool>(ix: u64, y: f64, negative: bool) -> f64 {
    let (ehi, elo) = pow_argument::<HW>(ix, y);
    super::exp_precision::pow_directed::<HW>(ix, y, ehi, elo, negative)
}

/// |x|^y for the positive, normalized encoding `ix`. Apply the result's
/// sign inside exp so that it rounds in the right direction.
#[inline]
fn pow_exp(ix: u64, y: f64, negative: bool) -> f64 {
    dispatch_fma!(pow_exp_impl, pow_exp_fma, ix, y, negative)
}

/// Encode a positive finite nonzero base for the logarithm reduction,
/// extending the exponent into the sign bit for subnormal inputs.
fn normalized_bits(ax: f64) -> u64 {
    let ix = ax.to_bits();
    if ix < f64::MIN_POSITIVE.to_bits() {
        // Normalize on the bits. A floating-point multiply could be
        // speculated for large inputs and raise spurious OVERFLOW.
        return super::subnormal_times_2p54_bits(ix).wrapping_sub(54u64 << 52);
    }
    ix
}

/// Write the magnitude of a finite nonzero binary64 as odd * 2^exponent.
fn odd_significand(x: f64) -> (u64, i32) {
    let bits = x.abs().to_bits();
    let field = (bits >> 52) as i32;
    let fraction = bits & ((1 << 52) - 1);
    let (significand, exponent) = if field == 0 {
        (fraction, -1074)
    } else {
        (fraction | (1 << 52), field - 1075)
    };
    let trailing = significand.trailing_zeros();
    (significand >> trailing, exponent + trailing as i32)
}

#[cold]
#[inline(never)]
fn exact_power(x: f64, y: f64) -> Option<f64> {
    let (mut odd, mut x_scale) = odd_significand(x);
    let (numerator, y_scale) = odd_significand(y);
    if x.is_sign_negative() && y_scale < 0 {
        return None;
    }
    let sign = if x.is_sign_negative() && y_scale == 0 {
        1u64 << 63
    } else {
        0
    };

    if odd == 1 {
        if x_scale == 0 {
            return Some(f64::from_bits(sign | 1.0f64.to_bits()));
        }
        // (2^k)^y is exact when k*y is an integer in the exponent range.
        // A nonzero |k| <= 1074 cannot absorb more than ten divisions by 2.
        if !(-10..=10).contains(&y_scale) {
            return None;
        }
        let mut e = i128::from(x_scale) * i128::from(numerator);
        if y_scale < 0 {
            let denominator = 1 << -y_scale;
            if e % denominator != 0 {
                return None;
            }
            e /= denominator;
        } else {
            e <<= y_scale;
        }
        if y.is_sign_negative() {
            e = -e;
        }
        return pack_exact_power(1, e, sign);
    }

    // Negative exponents leave an odd denominator. Positive fractional
    // exponents require both the odd part and the exponent to admit the
    // same exact dyadic root.
    if y.is_sign_negative() || !(-5..=5).contains(&y_scale) || numerator > 33 {
        return None;
    }
    if y_scale < 0 {
        let root_degree = 1 << -y_scale;
        if x_scale % root_degree != 0 {
            return None;
        }
        x_scale /= root_degree;
        for _ in y_scale..0 {
            let root = odd.isqrt();
            if root * root != odd {
                return None;
            }
            odd = root;
        }
    }
    let power = (numerator as u32) << y_scale.max(0);
    let odd_power = odd.checked_pow(power)?;
    pack_exact_power(odd_power, i128::from(x_scale) * i128::from(power), sign)
}

fn pack_exact_power(odd: u64, scale: i128, sign: u64) -> Option<f64> {
    let binade = 63 - odd.leading_zeros();
    let exponent = scale + i128::from(binade);
    if binade > 52 || scale < -1074 || exponent > 1023 {
        return None;
    }
    let bits = if exponent < -1022 {
        odd << (scale + 1074) as u32
    } else {
        let fraction = (odd << (52 - binade)) & ((1 << 52) - 1);
        (((exponent + 1023) as u64) << 52) | fraction
    };
    Some(f64::from_bits(bits | sign))
}

/// x^y (C99 Annex F special cases).
#[inline]
pub fn pow(x: f64, y: f64) -> f64 {
    let ix = x.to_bits();
    let iy = y.to_bits();
    let y_exp = (iy >> 52) as u32 & 0x7ff;
    const MIN_Y_EXP: u32 = (TWO_POW_M65.to_bits() >> 52) as u32;
    const MAX_Y_EXP: u32 = (TWO_POW_63.to_bits() >> 52) as u32;
    // Positive normal base, finite non-extreme exponent, and no candidate
    // for an exact power. Inspect their encodings before doing arithmetic.
    if ix.wrapping_sub(f64::MIN_POSITIVE.to_bits())
        < f64::INFINITY.to_bits() - f64::MIN_POSITIVE.to_bits()
        && ix != 1.0f64.to_bits()
        && y_exp.wrapping_sub(MIN_Y_EXP) < MAX_Y_EXP - MIN_Y_EXP
        && iy as u32 != 0
    {
        return pow_exp(ix, y, false);
    }
    pow_special(x, y)
}

#[cold]
#[inline(never)]
fn pow_special(x: f64, y: f64) -> f64 {
    // One multiply handles every base for this exponent, including
    // signaling NaNs and the sign of zero.
    if y.to_bits() == 2.0f64.to_bits() {
        return square(x);
    }

    if y == 0.0 {
        return if super::is_snan(x) { x + x } else { 1.0 };
    }
    if x == 1.0 {
        return if super::is_snan(y) { y + y } else { 1.0 };
    }
    if x.is_nan() || y.is_nan() {
        // A NaN argument, quieted.
        return x + y;
    }
    if y.is_infinite() {
        let ax = x.abs();
        if ax == 1.0 {
            // Only x = -1 gets here (x = 1 returned above); C99 F.9.4.4:
            // pow(-1, +-inf) = 1.
            return 1.0;
        }
        if ax > 1.0 {
            return if y.is_sign_positive() {
                f64::INFINITY
            } else {
                0.0
            };
        }
        return if y.is_sign_positive() {
            0.0
        } else {
            f64::INFINITY
        };
    }
    if x == 0.0 {
        let (_, y_is_odd) = classify_integer(y);
        let negative = x.is_sign_negative() && y_is_odd;
        if y.is_sign_positive() {
            return if negative { -0.0 } else { 0.0 };
        }
        return super::utils::div_by_zero(if negative { -1.0 } else { 1.0 });
    }
    if x.is_infinite() {
        let (_, y_is_odd) = classify_integer(y);
        return if y.is_sign_positive() {
            if x.is_sign_negative() && y_is_odd {
                f64::NEG_INFINITY
            } else {
                f64::INFINITY
            }
        } else if x.is_sign_negative() && y_is_odd {
            -0.0
        } else {
            0.0
        };
    }

    // Extreme |y|, before any y * log(x) is formed.
    let ay = y.abs();
    if ay < TWO_POW_M65 {
        // |y * log|x|| < 2^-55: the result rounds to 1. (A non-integer y
        // with x < 0 is still NaN.)
        if x > 0.0 {
            return if x > 1.0 { 1.0 + y } else { 1.0 - y };
        }
        return super::domain_nan(x);
    }
    if ay >= TWO_POW_63 {
        // y is an even integer, so pow(-1, y) = 1; for any other x,
        // |y * ln|x|| >= 2^63 * 2^-53 = 1024 and the result overflows or
        // underflows. Returning directly avoids y * log(x) overflowing, which
        // raised OVERFLOW even where the result underflows.
        if x == -1.0 {
            return 1.0;
        }
        return if (x.abs() > 1.0) == (y > 0.0) {
            super::overflow(false)
        } else {
            super::underflow(false)
        };
    }

    // An exact power of a non-unit base requires |y| <= 1074 with
    // at most ten fractional bits. Such y have 32 trailing zero bits.
    if y.to_bits() as u32 == 0 {
        if let Some(exact) = exact_power(x, y) {
            return exact;
        }
    }

    if x > 0.0 {
        return pow_exp(normalized_bits(x), y, false);
    }

    let (y_is_int, y_is_odd) = classify_integer(y);
    if !y_is_int {
        return super::domain_nan(x); // NaN, raising INVALID
    }
    if x == -1.0 {
        return if y_is_odd { -1.0 } else { 1.0 };
    }
    let sign_neg = y_is_odd;
    let ax = -x;
    let y_abs = y.abs();
    if y_abs < (1u64 << 53) as f64 {
        let yi = y as i64;
        // powi's intermediates are powers |x|^k with k <= |y|, plus
        // double-double error terms ~2^-106 smaller. Use it only when all of
        // them stay within 2^+-900; otherwise intermediate overflow/underflow
        // raises spurious flags (and loses accuracy), so use exp/log instead.
        let field = (ax.to_bits() >> 52) as i64;
        let e = if field == 0 { -1075 } else { field - 1023 };
        if yi.abs() > POWI_EXP_CUTOFF
            || (e.abs() + 1) * yi.abs() > 900
            || !super::utils::rounds_to_nearest()
        {
            return pow_exp(normalized_bits(ax), y, sign_neg);
        }
        // In round-to-nearest, `powi` evaluates the exact integer power in
        // double-double with `x`'s sign carried through every partial product.
        return powi(x, yi);
    }

    pow_exp(normalized_bits(ax), y, sign_neg)
}

// Keep the multiplication on the selected path. For other exponents it
// could raise flags even when the requested power is representable.
#[cold]
#[inline(never)]
fn square(x: f64) -> f64 {
    x * x
}

#[cfg(test)]
mod special_case_tests {
    use super::pow;

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn pow_identity_cases_quiet_signaling_nan_and_preserve_exact_squares() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;

        let snan = f64::from_bits(0x7ff0_0000_0000_0123);
        for (x, y) in [(snan, 0.0), (1.0, snan), (snan, 2.0)] {
            let (got, flags) = with_ieee_flags(|| pow(black_box(x), black_box(y)));
            assert_eq!(got.to_bits(), 0x7ff8_0000_0000_0123);
            assert_eq!(flags, 1);
        }
        for (x, want) in [
            (3.0, 9.0_f64),
            (-3.0, 9.0),
            (-0.0, 0.0),
            (f64::NEG_INFINITY, f64::INFINITY),
        ] {
            let (got, flags) = with_ieee_flags(|| pow(black_box(x), black_box(2.0)));
            assert_eq!(got.to_bits(), want.to_bits());
            assert_eq!(flags, 0);
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn pow_exact_binary_and_dyadic_powers_raise_no_flags() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;

        for (x, y, expected) in [
            (3.0, 3.0, 27.0f64),
            (-3.0, 3.0, -27.0),
            (81.0, 0.25, 3.0),
            (81.0, 0.75, 27.0),
            (9.0, 0.5, 3.0),
            (4.0, -0.5, 0.5),
            (2.0, 1023.0, f64::from_bits(2046u64 << 52)),
            (2.0, -1074.0, f64::from_bits(1)),
            (f64::from_bits(1), 0.5, f64::from_bits(486u64 << 52)),
            (-1.0, 1_048_577.0, -1.0),
        ] {
            let (got, flags) = with_ieee_flags(|| pow(black_box(x), black_box(y)));
            assert_eq!(got.to_bits(), expected.to_bits(), "{x}^{y}");
            assert_eq!(flags, 0, "{x}^{y}");
        }
    }

    #[test]
    fn pow_minus_one_to_infinity_is_one() {
        // C99 F.9.4.4; this used to return NaN.
        assert_eq!(pow(-1.0, f64::INFINITY), 1.0);
        assert_eq!(pow(-1.0, f64::NEG_INFINITY), 1.0);
        assert_eq!(pow(1.0, f64::INFINITY), 1.0);
        assert_eq!(pow(1.0, f64::NAN), 1.0);
    }
}
