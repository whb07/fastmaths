//! Shared trig range reduction and kernels.
//!
//! sin/cos/sincos/tan reduce like glibc (`reduce_for_sincos`): the 4-part
//! Cody-Waite `reduce_sincos` below |x| ~ 1.05e8 and IBM's `branred` above,
//! with fdlibm's `rem_pio2` (fast paths plus Payne-Hanek via
//! `kernel_rem_pio2`) as the fallback next to multiples of pi/2 and in
//! directed rounding modes. Kernel sin/cos polynomials are evaluated on
//! |x| <= pi/4; FMA is used where available.

#![allow(
    clippy::collapsible_if,
    clippy::needless_late_init,
    clippy::needless_range_loop
)]

use super::sincos_tab::SINCOS_TAB;
use super::{floor_f64, hi_word, lo_word, mla, scalbn_internal, with_hi_lo};

// ========= fdlibm/glibc-grade sin/cos =========
//
// Implements:
// - __ieee754_rem_pio2 (argument reduction)
// - __kernel_rem_pio2 (Payne–Hanek core, 24-bit limbs)
// - __kernel_sin / __kernel_cos (accurate kernels with tail)

const TWO_OVER_PI: [u32; 66] = [
    0xa2f983u32,
    0x6e4e44u32,
    0x1529fcu32,
    0x2757d1u32,
    0xf534ddu32,
    0xc0db62u32,
    0x95993cu32,
    0x439041u32,
    0xfe5163u32,
    0xabdebbu32,
    0xc561b7u32,
    0x246e3au32,
    0x424dd2u32,
    0xe00649u32,
    0x2eea09u32,
    0xd1921cu32,
    0xfe1debu32,
    0x1cb129u32,
    0xa73ee8u32,
    0x8235f5u32,
    0x2ebb44u32,
    0x84e99cu32,
    0x7026b4u32,
    0x5f7e41u32,
    0x3991d6u32,
    0x398353u32,
    0x39f49cu32,
    0x845f8bu32,
    0xbdf928u32,
    0x3b1ff8u32,
    0x97ffdeu32,
    0x05980fu32,
    0xef2f11u32,
    0x8b5a0au32,
    0x6d1f6du32,
    0x367ecfu32,
    0x27cb09u32,
    0xb74f46u32,
    0x3f669eu32,
    0x5fea2du32,
    0x7527bau32,
    0xc7ebe5u32,
    0xf17b3du32,
    0x0739f7u32,
    0x8a5292u32,
    0xea6bfbu32,
    0x5fb11fu32,
    0x8d5d08u32,
    0x560330u32,
    0x46fc7bu32,
    0x6babf0u32,
    0xcfbc20u32,
    0x9af436u32,
    0x1da9e3u32,
    0x91615eu32,
    0xe61b08u32,
    0x659985u32,
    0x5f14a0u32,
    0x68408du32,
    0xffd880u32,
    0x4d7327u32,
    0x310606u32,
    0x1556cau32,
    0x73a8c9u32,
    0x60e27bu32,
    0xc08c6bu32,
];

const NPIO2_HW: [u32; 32] = [
    0x3ff921fbu32,
    0x400921fbu32,
    0x4012d97cu32,
    0x401921fbu32,
    0x401f6a7au32,
    0x4022d97cu32,
    0x4025fdbbu32,
    0x402921fbu32,
    0x402c463au32,
    0x402f6a7au32,
    0x4031475cu32,
    0x4032d97cu32,
    0x40346b9cu32,
    0x4035fdbbu32,
    0x40378fdbu32,
    0x403921fbu32,
    0x403ab41bu32,
    0x403c463au32,
    0x403dd85au32,
    0x403f6a7au32,
    0x40407e4cu32,
    0x4041475cu32,
    0x4042106cu32,
    0x4042d97cu32,
    0x4043a28cu32,
    0x40446b9cu32,
    0x404534acu32,
    0x4045fdbbu32,
    0x4046c6cbu32,
    0x40478fdbu32,
    0x404858ebu32,
    0x404921fbu32,
];

// invpio2: 53 bits of 2/pi, and split pi/2 pieces (fdlibm)
const HALF: f64 = 5.00000000000000000000e-01;
const TWO24: f64 = 1.67772160000000000000e+07; // 2^24
const INVPIO2: f64 = f64::from_bits(0x3fe4_5f30_6dc9_c883);

const PIO2_1: f64 = 1.57079632673412561417e+00; // 0x3FF921FB54400000
const PIO2_1T: f64 = 6.07710050650619224932e-11; // 0x3DD0B4611A626331
const PIO2_2: f64 = 6.07710050630396597660e-11; // 0x3DD0B4611A600000
const PIO2_2T: f64 = 2.02226624879595063154e-21; // 0x3BA3198A2E037073
const PIO2_3: f64 = 2.02226624871116645580e-21; // 0x3BA3198A2E000000
const PIO2_3T: f64 = 8.47842766036889956997e-32; // 0x397B839A252049C1

// __kernel_sin coefficients (fdlibm)
const KS_HALF: f64 = 5.00000000000000000000e-01;
const S1: f64 = -1.66666666666666324348e-01;
const S2: f64 = 8.33333333332248946124e-03;
const S3: f64 = -1.98412698298579493134e-04;
const S4: f64 = 2.75573137070700676789e-06;
const S5: f64 = -2.50507602534068634195e-08;
const S6: f64 = 1.58969099521155010221e-10;

// __kernel_cos coefficients (fdlibm)
const KC_ONE: f64 = 1.00000000000000000000e+00;
const C1: f64 = 4.16666666666666019037e-02;
const C2: f64 = -1.38888888888741095749e-03;
const C3: f64 = 2.48015872894767294178e-05;
const C4: f64 = -2.75573143513906633035e-07;
const C5: f64 = 2.08757232129817482790e-09;
const C6: f64 = -1.13596475577881948265e-11;

// ========= IBM Accurate Mathematical Library sin/cos =========
const IBM_SN3: f64 = -1.66666666666664880952546298448555E-01;
const IBM_SN5: f64 = 8.33333214285722277379541354343671E-03;
const IBM_CS2: f64 = 4.99999999999999999999950396842453E-01;
const IBM_CS4: f64 = -4.16666666666664434524222570944589E-02;
const IBM_CS6: f64 = 1.38888874007937613028114285595617E-03;

const IBM_S1: f64 = f64::from_bits(0xbfc5_5555_5555_5555);
const IBM_S2: f64 = f64::from_bits(0x3f81_1111_1111_0ece);
const IBM_S3: f64 = f64::from_bits(0xbf2a_01a0_19db_08b8);
const IBM_S4: f64 = f64::from_bits(0x3ec7_1de2_7b9a_7ed9);
const IBM_S5: f64 = f64::from_bits(0xbe5a_ddff_c2fc_df59);

const IBM_BIG: f64 = f64::from_bits(0x42c8_0000_0000_0000);
const IBM_HP0: f64 = f64::from_bits(0x3ff9_21fb_5444_2d18);
const IBM_HP1: f64 = f64::from_bits(0x3c91_a626_3314_5c07);
const IBM_MP1: f64 = f64::from_bits(0x3ff9_21fb_5800_0000);
const IBM_MP2: f64 = f64::from_bits(0xbe4d_de97_3c00_0000);
const IBM_PP3: f64 = f64::from_bits(0xbc8c_b3b3_9800_0000);
const IBM_PP4: f64 = f64::from_bits(0xbacd_747f_23e3_2ed7);
const IBM_HPINV: f64 = f64::from_bits(0x3fe4_5f30_6dc9_c883);
const IBM_TOINT: f64 = f64::from_bits(0x4338_0000_0000_0000);
// 2^27 + 1 (exact). Used by branred.c to split x into two numbers.
const IBM_SPLIT: f64 = f64::from_bits(0x41a0_0000_0200_0000);
const SIGN_BIT: u64 = 0x8000_0000_0000_0000u64;

const BR_T576: f64 = f64::from_bits(0x63f0_0000_0000_0000);
const BR_TM600: f64 = f64::from_bits(0x1a70_0000_0000_0000);
const BR_TM24: f64 = f64::from_bits(0x3e70_0000_0000_0000);
const BR_BIG: f64 = f64::from_bits(0x4338_0000_0000_0000);
const BR_BIG1: f64 = f64::from_bits(0x4358_0000_0000_0000);
const BR_MP2: f64 = f64::from_bits(0xbe4d_de97_4000_0000);

const TOVERP: [f64; 75] = [
    10680707.0, 7228996.0, 1387004.0, 2578385.0, 16069853.0, 12639074.0, 9804092.0, 4427841.0,
    16666979.0, 11263675.0, 12935607.0, 2387514.0, 4345298.0, 14681673.0, 3074569.0, 13734428.0,
    16653803.0, 1880361.0, 10960616.0, 8533493.0, 3062596.0, 8710556.0, 7349940.0, 6258241.0,
    3772886.0, 3769171.0, 3798172.0, 8675211.0, 12450088.0, 3874808.0, 9961438.0, 366607.0,
    15675153.0, 9132554.0, 7151469.0, 3571407.0, 2607881.0, 12013382.0, 4155038.0, 6285869.0,
    7677882.0, 13102053.0, 15825725.0, 473591.0, 9065106.0, 15363067.0, 6271263.0, 9264392.0,
    5636912.0, 4652155.0, 7056368.0, 13614112.0, 10155062.0, 1944035.0, 9527646.0, 15080200.0,
    6658437.0, 6231200.0, 6832269.0, 16767104.0, 5075751.0, 3212806.0, 1398474.0, 7579849.0,
    6349435.0, 12618859.0, 4703257.0, 12806093.0, 14477321.0, 2786137.0, 12875403.0, 9837734.0,
    14528324.0, 13719321.0, 343717.0,
];

#[inline(always)]
pub(crate) fn kernel_sin(x: f64, y: f64, iy: i32) -> f64 {
    let ix = hi_word(x) & 0x7fff_ffff;
    if ix < 0x3e40_0000 {
        if (x as i32) == 0 {
            return x;
        }
    }
    let z = x * x;
    let v = z * x;
    let r = S2 + z * (S3 + z * (S4 + z * (S5 + z * S6)));
    if iy == 0 {
        x + v * (S1 + z * r)
    } else {
        x - ((z * (KS_HALF * y - v * r) - y) - v * S1)
    }
}

#[inline(always)]
pub(crate) fn kernel_cos(x: f64, y: f64) -> f64 {
    let ix = hi_word(x) & 0x7fff_ffff;
    if ix < 0x3e40_0000 {
        if (x as i32) == 0 {
            return KC_ONE;
        }
    }
    let z = x * x;
    let r = z * (C1 + z * (C2 + z * (C3 + z * (C4 + z * (C5 + z * C6)))));
    if ix < 0x3fd3_3333 {
        KC_ONE - (0.5 * z - (z * r - x * y))
    } else {
        let qx: f64;
        if ix > 0x3fe9_0000 {
            qx = 0.28125;
        } else {
            // qx = x/4 with low 32 bits cleared
            let hi = ix - 0x0020_0000;
            qx = with_hi_lo(hi, 0);
        }
        let hz = 0.5 * z - qx;
        let a = KC_ONE - qx;
        a - (hz - (z * r - x * y))
    }
}

// ---- __kernel_rem_pio2 (Payne–Hanek core) ----
const INIT_JK: [i32; 4] = [2, 3, 4, 6];
const PIO2_CHUNKS: [f64; 8] = [
    1.57079625129699707031e+00,
    7.54978941586159635335e-08,
    5.39030252995776476554e-15,
    3.28200341580791294123e-22,
    1.27065575308067607349e-29,
    1.22933308981111328932e-36,
    2.73370053816464559624e-44,
    2.16741683877804819444e-51,
];
const KR_ZERO: f64 = 0.0;
const KR_ONE: f64 = 1.0;
const KR_TWO24: f64 = 1.67772160000000000000e+07;
const KR_TWON24: f64 = 5.96046447753906250000e-08;

#[inline(always)]
fn kernel_rem_pio2(x: &[f64; 3], y: &mut [f64; 2], e0: i32, nx: i32, prec: i32) -> i32 {
    let mut iq = [0i32; 20];
    let mut f = [0f64; 20];
    let mut fq = [0f64; 20];
    let mut q = [0f64; 20];

    let jk = INIT_JK[prec as usize];
    let jp = jk;

    let jx = nx - 1;
    let mut jv = (e0 - 3) / 24;
    if jv < 0 {
        jv = 0;
    }
    let mut q0 = e0 - 24 * (jv + 1);

    let m = jx + jk;
    let jx_us = jx as usize;

    for (j, i) in (jv - jx..).zip(0..=(m as usize)) {
        f[i] = if j < 0 {
            KR_ZERO
        } else {
            TWO_OVER_PI[j as usize] as f64
        };
    }

    for i in 0..=(jk as usize) {
        let mut fw = 0.0;
        for jj in 0..=jx_us {
            fw += x[jj] * f[(jx + (i as i32) - (jj as i32)) as usize];
        }
        q[i] = fw;
    }

    let mut jz = jk;

    'recompute: loop {
        // distill q[] into iq[] reversingly
        let mut z = q[jz as usize];
        let mut i = 0;
        let mut jj = jz;
        while jj > 0 {
            let fw = ((KR_TWON24 * z) as i32) as f64;
            iq[i] = (z - KR_TWO24 * fw) as i32;
            z = q[(jj - 1) as usize] + fw;
            i += 1;
            jj -= 1;
        }

        // compute n
        z = scalbn_internal(z, q0);
        z -= 8.0 * floor_f64(z * 0.125);
        let mut n = z as i32;
        z -= n as f64;

        let mut ih = 0;
        if q0 > 0 {
            let i2 = iq[(jz - 1) as usize] >> (24 - q0);
            n += i2;
            iq[(jz - 1) as usize] -= i2 << (24 - q0);
            ih = iq[(jz - 1) as usize] >> (23 - q0);
        } else if q0 == 0 {
            ih = iq[(jz - 1) as usize] >> 23;
        } else if z >= 0.5 {
            ih = 2;
        }

        if ih > 0 {
            n += 1;
            let mut carry = 0;
            for i in 0..(jz as usize) {
                let jv = iq[i];
                if carry == 0 {
                    if jv != 0 {
                        carry = 1;
                        iq[i] = 0x1_000000 - jv;
                    }
                } else {
                    iq[i] = 0x0ffffff - jv;
                }
            }
            if q0 > 0 {
                match q0 {
                    1 => iq[(jz - 1) as usize] &= 0x7fffff,
                    2 => iq[(jz - 1) as usize] &= 0x3fffff,
                    _ => {}
                }
            }
            if ih == 2 {
                z = KR_ONE - z;
                if carry != 0 {
                    z -= scalbn_internal(KR_ONE, q0);
                }
            }
        }

        // check if recomputation needed
        if z == KR_ZERO {
            let mut jacc = 0;
            for i in ((jk as usize)..=(jz as usize - 1)).rev() {
                jacc |= iq[i];
            }
            if jacc == 0 {
                // need recomputation
                let mut k = 1;
                while iq[(jk - k) as usize] == 0 {
                    k += 1;
                }
                for ii in (jz + 1)..=(jz + k) {
                    let idx = (jv + ii) as usize;
                    f[(jx + ii) as usize] = TWO_OVER_PI[idx] as f64;
                    let mut fw = 0.0;
                    for jj in 0..=jx_us {
                        fw += x[jj] * f[(jx + ii - (jj as i32)) as usize];
                    }
                    q[ii as usize] = fw;
                }
                jz += k;
                continue 'recompute;
            }
        }

        // chop off zero terms
        if z == 0.0 {
            jz -= 1;
            q0 -= 24;
            while iq[jz as usize] == 0 {
                jz -= 1;
                q0 -= 24;
            }
        } else {
            z = scalbn_internal(z, -q0);
            if z >= KR_TWO24 {
                let fw = ((KR_TWON24 * z) as i32) as f64;
                iq[jz as usize] = (z - KR_TWO24 * fw) as i32;
                jz += 1;
                q0 += 24;
                iq[jz as usize] = fw as i32;
            } else {
                iq[jz as usize] = z as i32;
            }
        }

        // convert iq[] chunks to q[]
        let mut fw = scalbn_internal(KR_ONE, q0);
        for i in (0..=(jz as usize)).rev() {
            q[i] = fw * (iq[i] as f64);
            fw *= KR_TWON24;
        }

        // compute PIo2 * q
        for i in (0..=(jz as usize)).rev() {
            let mut fw2 = 0.0;
            let mut k = 0usize;
            while k <= (jp as usize) && k <= (jz as usize - i) {
                fw2 += PIO2_CHUNKS[k] * q[i + k];
                k += 1;
            }
            fq[jz as usize - i] = fw2;
        }

        // compress fq into y (prec 2 -> 2 terms)
        let mut fw3 = 0.0;
        for i in (0..=(jz as usize)).rev() {
            fw3 += fq[i];
        }
        y[0] = if ih == 0 { fw3 } else { -fw3 };
        let mut fw4 = fq[0] - fw3;
        for i in 1..=(jz as usize) {
            fw4 += fq[i];
        }
        y[1] = if ih == 0 { fw4 } else { -fw4 };

        return n & 7;
    }
}

// ---- __ieee754_rem_pio2 wrapper ----
#[inline(always)]
pub(super) fn rem_pio2(x: f64) -> (i32, f64, f64) {
    let hx = hi_word(x) as i32;
    let ix = (hx & 0x7fff_ffff) as u32;

    // |x| <= pi/4
    if ix <= 0x3fe9_21fbu32 {
        return (0, x, 0.0);
    }

    // |x| < 3pi/4: special n=±1
    if ix < 0x4002_d97cu32 {
        if hx > 0 {
            let z = x - PIO2_1;
            if ix != 0x3ff9_21fbu32 {
                let y0 = z - PIO2_1T;
                let y1 = (z - y0) - PIO2_1T;
                return (1, y0, y1);
            } else {
                let z2 = z - PIO2_2;
                let y0 = z2 - PIO2_2T;
                let y1 = (z2 - y0) - PIO2_2T;
                return (1, y0, y1);
            }
        } else {
            let z = x + PIO2_1;
            if ix != 0x3ff9_21fbu32 {
                let y0 = z + PIO2_1T;
                let y1 = (z - y0) + PIO2_1T;
                return (-1, y0, y1);
            } else {
                let z2 = z + PIO2_2;
                let y0 = z2 + PIO2_2T;
                let y1 = (z2 - y0) + PIO2_2T;
                return (-1, y0, y1);
            }
        }
    }

    // medium: |x| <= 2^20*(pi/2)
    if ix <= 0x4139_21fbu32 {
        let t = x.abs();
        #[cfg(target_feature = "fma")]
        let n = (super::fma_internal(t, INVPIO2, HALF)) as i32;
        #[cfg(not(target_feature = "fma"))]
        let n = (t * INVPIO2 + HALF) as i32;
        let fn_ = n as f64;

        let mut r = t - fn_ * PIO2_1;
        let mut w = fn_ * PIO2_1T;

        let mut y0 = r - w;

        if n < 32 && ix != NPIO2_HW[(n - 1) as usize] {
            // quick path
        } else {
            let j = (ix >> 20) as i32;
            let mut i = j - (((hi_word(y0) >> 20) & 0x7ff) as i32);
            if i > 16 {
                // 2nd iteration
                let t2 = r;
                w = fn_ * PIO2_2;
                r = t2 - w;
                w = fn_ * PIO2_2T - ((t2 - r) - w);
                y0 = r - w;
                i = j - (((hi_word(y0) >> 20) & 0x7ff) as i32);
                if i > 49 {
                    // 3rd iteration
                    let t3 = r;
                    w = fn_ * PIO2_3;
                    r = t3 - w;
                    w = fn_ * PIO2_3T - ((t3 - r) - w);
                    y0 = r - w;
                }
            }
        }

        let y1 = (r - y0) - w;
        if hx < 0 {
            return (-n, -y0, -y1);
        } else {
            return (n, y0, y1);
        }
    }

    if ix >= 0x7ff0_0000u32 {
        return (0, f64::NAN, f64::NAN);
    }

    rem_pio2_large(x, hx, ix)
}

/// Reduce finite arguments beyond the medium Cody-Waite range.
///
/// Keeping the array-heavy Payne-Hanek reducer out of line is important: the
/// public sine and cosine entry points inline the common reductions, and
/// inlining this cold path would give every ordinary call its large stack
/// frame and several kilobytes of unreachable hot-path code.
#[inline(never)]
fn rem_pio2_large(x: f64, hx: i32, ix: u32) -> (i32, f64, f64) {
    debug_assert!(ix > 0x4139_21fb);
    debug_assert!(ix < 0x7ff0_0000);

    let e0 = ((ix >> 20) as i32) - 1046; // ilogb(z)-23

    // Rebias the exponent so that z = x * 2^-e0 lies in [2^23, 2^24).
    // e0 is negative for 2^20 * pi/2 < |x| < 2^23, so do this in signed
    // arithmetic (fdlibm relies on unsigned wraparound, which panics in debug
    // builds). ix < 0x7ff0_0000 and -3 <= e0 <= 1000, so nothing overflows.
    let hi = (ix as i32 - (e0 << 20)) as u32;
    let mut z = with_hi_lo(hi, lo_word(x));

    let mut tx = [0.0f64; 3];
    for i in 0..2 {
        tx[i] = (z as i32) as f64;
        z = (z - tx[i]) * TWO24;
    }
    tx[2] = z;

    let mut nx = 3;
    while nx > 0 && tx[nx - 1] == 0.0 {
        nx -= 1;
    }
    if nx == 0 {
        return (0, 0.0, 0.0);
    }

    let mut yy = [0.0f64; 2];
    let n = kernel_rem_pio2(&tx, &mut yy, e0, nx as i32, 2);
    if hx < 0 {
        (-n, -yy[0], -yy[1])
    } else {
        (n, yy[0], yy[1])
    }
}

// ---- Rounding to nearest in every rounding mode ----
//
// Like glibc, which evaluates sin, cos and tan in round-to-nearest whatever
// the caller's mode (SET_RESTORE_ROUND), these functions return results
// rounded to nearest in the directed modes too. There the kernels' final
// sums (table value + correction) rounded the wrong way about half the time,
// which on top of the approximation error came to 1.04 ULP. Each function
// tests the mode at the start of its inexact paths and in a directed mode
// reruns in a cold copy (`DIR`) whose final sums round to nearest, from
// their rounding error (exact, or almost, in every mode); the
// round-to-nearest code is unchanged. Reading the mode from the control
// register is slow (STMXCSR halved sin's throughput on Zen 3), so
// `rounds_to_nearest` tests two additions of constants instead, which
// resolve early, off the critical path.

/// Whether the current rounding mode is round-to-nearest, tested with two
/// additions: 1 + 3/4 ULP and 1 + 1/4 ULP round to different neighbours
/// only when rounding to nearest. Raises INEXACT, so only for paths whose
/// result is inexact anyway. Targets without directed rounding (or whose
/// mode the crate cannot read, see `arch::rounding_mode`) report true.
#[inline(always)]
pub(super) fn rounds_to_nearest() -> bool {
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2"),
        target_arch = "aarch64"
    ))]
    {
        // An opaque 1.0, so that the additions are not folded (at compile
        // time they would round to nearest).
        let mut one = 1.0f64;
        // SAFETY: an empty asm block: it only makes `one` opaque.
        unsafe {
            #[cfg(not(target_arch = "aarch64"))]
            core::arch::asm!(
                "/* {0} */",
                inout(xmm_reg) one,
                options(pure, nomem, nostack, preserves_flags)
            );
            #[cfg(target_arch = "aarch64")]
            core::arch::asm!(
                "/* {0:d} */",
                inout(vreg) one,
                options(pure, nomem, nostack, preserves_flags)
            );
        }
        const QUARTER_ULP: f64 = f64::from_bits(0x3c90_0000_0000_0000); // 2^-54
        const THREE_QUARTER_ULP: f64 = f64::from_bits(0x3ca8_0000_0000_0000); // 3 * 2^-54
        one + THREE_QUARTER_ULP > one + QUARTER_ULP
    }
    #[cfg(not(any(
        target_arch = "x86_64",
        all(target_arch = "x86", target_feature = "sse2"),
        target_arch = "aarch64"
    )))]
    {
        true
    }
}

/// hi + lo, rounded to nearest also in a directed rounding mode (`DIR`, see
/// `add_nearest_directed`).
#[inline(always)]
pub(super) fn add_nearest<const DIR: bool>(hi: f64, lo: f64) -> f64 {
    if DIR {
        return add_nearest_directed(hi, lo);
    }
    hi + lo
}

/// a * b + c (one fused operation when `HW`, else a multiply and an add),
/// rounded to nearest also in a directed rounding mode (`DIR`), for
/// |a * b| < |c| / 2.
#[inline(always)]
pub(super) fn mla_nearest<const HW: bool, const DIR: bool>(a: f64, b: f64, c: f64) -> f64 {
    if HW {
        let r = mla::<true>(a, b, c);
        if DIR {
            // c - r is exact (Sterbenz), so err is a * b + c - r, rounded
            // once.
            let err = mla::<true>(a, b, c - r);
            return step_to_nearest(r, err);
        }
        return r;
    }
    add_nearest::<DIR>(c, a * b)
}

/// hi + lo rounded to nearest in a directed rounding mode (up to the
/// rounding of the error term next to a halfway point), for |lo| < |hi| and
/// a normal result.
#[inline(always)]
fn add_nearest_directed(hi: f64, lo: f64) -> f64 {
    let r = hi + lo;
    // r - hi is exact in every mode, so err = (hi + lo) - r up to the
    // rounding of a value below ulp(r).
    let err = lo - (r - hi);
    step_to_nearest(r, err)
}

/// r, or its neighbour on err's side when r + err is nearer to that, for r
/// normal and |err| below ulp(r) (the error of a faithfully rounded sum).
#[inline(always)]
fn step_to_nearest(r: f64, err: f64) -> f64 {
    if err == 0.0 {
        return r;
    }
    let bits = r.to_bits();
    let away = (err > 0.0) == (r > 0.0);
    let next = f64::from_bits(if away { bits + 1 } else { bits - 1 });
    // next - r (one ULP) and 2 * err are exact.
    if (2.0 * err).abs() > (next - r).abs() {
        next
    } else {
        r
    }
}

#[inline(always)]
fn sincos_table_index_and_tail(absx: f64) -> (usize, f64) {
    // glibc's trick: adding 1.5 * 2^45 rounds |x| to a multiple of 1/128
    // (ties to even), and the low bits of the sum are that multiple's table
    // index. Both subtractions are exact.
    let u = IBM_BIG + absx;
    let k = (u.to_bits() & 0xffff_ffff) as usize;
    let tail = absx - (u - IBM_BIG);
    // In a directed rounding mode the sum can round to a neighbour of the
    // nearest multiple, leaving |tail| up to 1/128: beyond the kernels'
    // polynomials (sin reached 5 ULP rounding upward). Step back.
    if tail.abs() > 1.0 / 256.0 {
        return nearest_table_point(k, tail);
    }
    (k, tail)
}

/// The table point one step from k towards x = point k + tail (exact: the
/// new tail is smaller than the old one and a multiple of its ULP). Only a
/// directed rounding mode leads here; as a branch the check adds no latency
/// to the common path.
#[cold]
#[inline(always)]
fn nearest_table_point(k: usize, tail: f64) -> (usize, f64) {
    if tail > 0.0 {
        (k + 1, tail - 1.0 / 128.0)
    } else {
        (k.saturating_sub(1), tail + 1.0 / 128.0)
    }
}

#[inline(always)]
fn sincos_table_lookup(idx: usize) -> (f64, f64, f64, f64) {
    let base = idx << 2;
    let sn = SINCOS_TAB[base];
    let ssn = SINCOS_TAB[base + 1];
    let cs = SINCOS_TAB[base + 2];
    let ccs = SINCOS_TAB[base + 3];
    (sn, ssn, cs, ccs)
}

// The kernels are specialised on `HW` (hardware FMA, see `mla`): the two
// variants evaluate differently rounded formulas (glibc's ifunc variants),
// so each keeps its own expressions.

/// cos(x + dx), |x| < 0.855469 (the table range).
#[inline(always)]
fn do_cos<const HW: bool, const DIR: bool>(x: f64, mut dx: f64) -> f64 {
    if x < 0.0 {
        dx = -dx;
    }
    let absx = x.abs();
    let (tab_idx, tail) = sincos_table_index_and_tail(absx);
    if tab_idx >= (SINCOS_TAB.len() >> 2) {
        return kernel_cos(absx, dx);
    }
    let x = tail + dx;

    let xx = x * x;
    let (cs, cor) = if HW {
        let fma = mla::<true>;
        let t = fma(xx, IBM_SN5, IBM_SN3);
        let s = fma(x * xx, t, x);
        let t = fma(xx, IBM_CS6, IBM_CS4);
        let t = fma(xx, t, IBM_CS2);
        let c = xx * t;
        let (sn, ssn, cs, ccs) = sincos_table_lookup(tab_idx);
        (cs, fma(-sn, s, fma(-cs, c, fma(-s, ssn, ccs))))
    } else {
        let s = x + x * xx * (IBM_SN3 + xx * IBM_SN5);
        let c = xx * (IBM_CS2 + xx * (IBM_CS4 + xx * IBM_CS6));
        let (sn, ssn, cs, ccs) = sincos_table_lookup(tab_idx);
        (cs, (ccs - s * ssn - cs * c) - sn * s)
    };
    add_nearest::<DIR>(cs, cor)
}

/// sin(x + dx), |x| < 0.855469 (the table range).
#[inline(always)]
fn do_sin<const HW: bool, const DIR: bool>(x: f64, mut dx: f64) -> f64 {
    let sign = x.to_bits() & SIGN_BIT;
    let absx = x.abs();
    // Work with |x|: flip the tail's sign along with x's.
    if sign != 0 {
        dx = -dx;
    }
    if absx < 0.126 {
        let xx = absx * absx;
        let t = if HW {
            let fma = mla::<true>;
            let poly = fma(
                fma(fma(fma(IBM_S5, xx, IBM_S4), xx, IBM_S3), xx, IBM_S2),
                xx,
                IBM_S1,
            );
            fma(fma(poly, absx, -0.5 * dx), xx, dx)
        } else {
            let poly = (((IBM_S5 * xx + IBM_S4) * xx + IBM_S3) * xx + IBM_S2) * xx + IBM_S1;
            (poly * absx - 0.5 * dx) * xx + dx
        };
        let res = add_nearest::<DIR>(absx, t);
        return f64::from_bits(res.to_bits() ^ sign);
    }
    let (tab_idx, x) = sincos_table_index_and_tail(absx);
    if tab_idx >= (SINCOS_TAB.len() >> 2) {
        let res = kernel_sin(absx, dx, 1);
        return f64::from_bits(res.to_bits() ^ sign);
    }

    let xx = x * x;
    let (sn, cor) = if HW {
        let fma = mla::<true>;
        let t = fma(xx, IBM_SN5, IBM_SN3);
        let s = x + fma(x * xx, t, dx);
        let t = fma(xx, IBM_CS6, IBM_CS4);
        let t = fma(xx, t, IBM_CS2);
        let v = xx * t;
        let c = fma(x, dx, v);
        let (sn, ssn, cs, ccs) = sincos_table_lookup(tab_idx);
        (sn, fma(cs, s, fma(-sn, c, fma(s, ccs, ssn))))
    } else {
        let s = x + (dx + x * xx * (IBM_SN3 + xx * IBM_SN5));
        let c = x * dx + xx * (IBM_CS2 + xx * (IBM_CS4 + xx * IBM_CS6));
        let (sn, ssn, cs, ccs) = sincos_table_lookup(tab_idx);
        (sn, (ssn + s * ccs - sn * c) + cs * s)
    };
    let res = add_nearest::<DIR>(sn, cor);
    f64::from_bits(res.to_bits() ^ sign)
}

#[inline(always)]
fn do_sincos<const HW: bool, const DIR: bool>(a: f64, da: f64, n: i32) -> f64 {
    let mut retval = if (n & 1) != 0 {
        do_cos::<HW, DIR>(a, da)
    } else {
        do_sin::<HW, DIR>(a, da)
    };
    if (n & 2) != 0 {
        retval = -retval;
    }
    retval
}

/// Argument reduction for sin/cos/sincos/tan (glibc's choice of reducers):
/// the 4-part Cody-Waite `reduce_sincos` below |x| ~ 1.05e8, IBM's `branred`
/// above, with fdlibm's `rem_pio2` (Payne-Hanek, exact in every rounding
/// mode) as the fallback. `k` is the high word of |x|.
///
/// Both fast reducers assume round-to-nearest; `DIR` says the mode is a
/// directed one (the callers have tested it, see `rounds_to_nearest`). In
/// those modes Cody-Waite can land in the neighbouring quadrant (|a| > 0.8)
/// and its absolute error grows to ~2^-105, too much only when |a| < 2^-40;
/// `branred` can be off by two quadrants, so directed modes skip it. In
/// round-to-nearest, `branred`'s absolute error (~2^-93) is too large when
/// |a| < 2^-20 (sin/cos/tan were 1e5 ULP off next to multiples of pi/2, as in
/// glibc); about one random huge argument in a million takes the fallback
/// there.
#[inline(always)]
pub(super) fn reduce_for_sincos<const DIR: bool>(x: f64, k: u32) -> (i32, f64, f64) {
    if k < 0x4199_21fb {
        let (n, a, da) = reduce_sincos(x);
        if a.abs() <= 0.8 && (!DIR || a.abs() >= TWO_POW_M40) {
            return (n, a, da);
        }
    } else if !DIR {
        let (n, a, da) = branred(x);
        if a.abs() <= 0.8 && a.abs() >= TWO_POW_M20 {
            return (n, a, da);
        }
    }
    rem_pio2(x)
}

const TWO_POW_M40: f64 = f64::from_bits(0x3d70_0000_0000_0000);
const TWO_POW_M20: f64 = f64::from_bits(0x3eb0_0000_0000_0000);

#[inline(always)]
fn reduce_sincos(x: f64) -> (i32, f64, f64) {
    let t = x * IBM_HPINV + IBM_TOINT;
    let xn = t - IBM_TOINT;
    let n = (lo_word(t) & 3) as i32;

    let y = (x - xn * IBM_MP1) - xn * IBM_MP2;

    let t1 = xn * IBM_PP3;
    let t2 = y - t1;
    let mut db = (y - t2) - t1;

    let t1 = xn * IBM_PP4;
    let b = t2 - t1;
    db += (t2 - b) - t1;

    (n, b, db)
}

#[inline(always)]
fn adjust_gor(gor: f64, k: i32) -> f64 {
    let mut hi = hi_word(gor);
    hi = hi.wrapping_sub(((k * 24) as u32) << 20);
    let lo = lo_word(gor);
    f64::from_bits(((hi as u64) << 32) | (lo as u64))
}

/// IBM's Payne-Hanek reduction (glibc's `__branred`) for |x| >= ~1.05e8:
/// returns the quadrant and the reduced argument as a double-double. Used by
/// `reduce_for_sincos`.
#[inline(always)]
fn branred(x: f64) -> (i32, f64, f64) {
    let mut r = [0.0f64; 6];
    let mut sum = 0.0;

    let x = x * BR_TM600;
    let t = x * IBM_SPLIT;
    let x1 = t - (t - x);
    let x2 = x - x1;

    let mut k = (((hi_word(x1) >> 20) & 2047) as i32 - 450) / 24;
    if k < 0 {
        k = 0;
    }
    let mut gor = adjust_gor(BR_T576, k);
    for i in 0..6 {
        r[i] = x1 * TOVERP[k as usize + i] * gor;
        gor *= BR_TM24;
    }
    for i in 0..3 {
        let s = (r[i] + BR_BIG) - BR_BIG;
        sum += s;
        r[i] -= s;
    }
    let mut t = 0.0;
    for i in 0..6 {
        t += r[5 - i];
    }
    let mut bb = (((((r[0] - t) + r[1]) + r[2]) + r[3]) + r[4]) + r[5];
    let s = (t + BR_BIG) - BR_BIG;
    sum += s;
    t -= s;
    let mut b = t + bb;
    bb += t - b;
    let s = (sum + BR_BIG1) - BR_BIG1;
    sum -= s;

    let b1 = b;
    let bb1 = bb;
    let sum1 = sum;
    sum = 0.0;

    let mut k = (((hi_word(x2) >> 20) & 2047) as i32 - 450) / 24;
    if k < 0 {
        k = 0;
    }
    let mut gor = adjust_gor(BR_T576, k);
    for i in 0..6 {
        r[i] = x2 * TOVERP[k as usize + i] * gor;
        gor *= BR_TM24;
    }
    for i in 0..3 {
        let s = (r[i] + BR_BIG) - BR_BIG;
        sum += s;
        r[i] -= s;
    }
    t = 0.0;
    for i in 0..6 {
        t += r[5 - i];
    }
    bb = (((((r[0] - t) + r[1]) + r[2]) + r[3]) + r[4]) + r[5];
    let s = (t + BR_BIG) - BR_BIG;
    sum += s;
    t -= s;
    b = t + bb;
    bb += t - b;
    let s = (sum + BR_BIG1) - BR_BIG1;
    sum -= s;

    let b2 = b;
    let bb2 = bb;
    let sum2 = sum;

    let mut sum = sum1 + sum2;
    let mut b = b1 + b2;
    let bb = if b1.abs() > b2.abs() {
        (b1 - b) + b2
    } else {
        (b2 - b) + b1
    };

    if b > 0.5 {
        b -= 1.0;
        sum += 1.0;
    } else if b < -0.5 {
        b += 1.0;
        sum -= 1.0;
    }

    let s = b + (bb + bb1 + bb2);
    let t = ((b - s) + bb) + (bb1 + bb2);
    let b = s * IBM_SPLIT;
    let t1 = b - (b - s);
    let t2 = s - t1;
    let b = s * IBM_HP0;
    let bb = (((t1 * IBM_MP1 - b) + t1 * BR_MP2) + t2 * IBM_MP1)
        + (t2 * BR_MP2 + s * IBM_HP1 + t * IBM_HP0);
    let s = b + bb;
    let t = (b - s) + bb;
    let n = (sum as i32) & 3;
    (n, s, t)
}

/// pi/2 - IBM_HP0 - IBM_HP1.
const IBM_HP2: f64 = f64::from_bits(0xb91f_1976_b7ed_8fbc);

// The functions as `*_impl::<HW, false>`, which in a directed rounding mode
// hands over to the cold `*_impl::<HW, true>` (see `rounds_to_nearest`).

#[inline(always)]
fn sin_impl<const HW: bool, const DIR: bool>(x: f64) -> f64 {
    let k = hi_word(x) & 0x7fff_ffff;
    if k < 0x3e50_0000 {
        return x;
    }
    if k < 0x3feb_6000 {
        if !DIR && !rounds_to_nearest() {
            return sin_directed::<HW>(x);
        }
        return do_sin::<HW, DIR>(x, 0.0);
    }
    if k < 0x4003_68fd {
        if !DIR && !rounds_to_nearest() {
            return sin_directed::<HW>(x);
        }
        let t = IBM_HP0 - x.abs();
        let v = do_cos::<HW, DIR>(t, IBM_HP1);
        return if x.is_sign_negative() { -v } else { v };
    }
    if k < 0x7ff0_0000 {
        if !DIR && !rounds_to_nearest() {
            return sin_directed::<HW>(x);
        }
        let (n, a, da) = reduce_for_sincos::<DIR>(x, k);
        return do_sincos::<HW, DIR>(a, da, n);
    }
    x * 0.0
}

#[cold]
#[inline(never)]
fn sin_directed<const HW: bool>(x: f64) -> f64 {
    sin_impl::<HW, true>(x)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
unsafe fn sin_fma(x: f64) -> f64 {
    sin_impl::<true, false>(x)
}

#[inline(always)]
fn sin_nearest<const HW: bool>(x: f64) -> f64 {
    sin_impl::<HW, false>(x)
}

#[inline(always)]
pub(super) fn sin(x: f64) -> f64 {
    dispatch_fma!(sin_nearest, sin_fma, x)
}

/// pi/2 - |x| as a double-double, for 0.855469 <= |x| < 2.426265 (`k` is
/// the high word of |x|).
#[inline(always)]
fn pio2_minus(x: f64, k: u32) -> (f64, f64) {
    let y = IBM_HP0 - x.abs();
    let a = y + IBM_HP1;
    let mut da = (y - a) + IBM_HP1;
    // Within a few ULP of pi/2, cos(x) = a + da is so small that the next
    // part of pi/2 counts (0.56 ULP at 0x1.921fb54442d19p+0 without it).
    // Elsewhere it is far below da's ULP; a branch keeps the add off the
    // common path's latency.
    if k == 0x3ff9_21fb {
        da = add_pio2_third_part(da);
    }
    (a, da)
}

#[cold]
#[inline(never)]
fn add_pio2_third_part(da: f64) -> f64 {
    da + IBM_HP2
}

#[inline(always)]
fn cos_impl<const HW: bool, const DIR: bool>(x: f64) -> f64 {
    let k = hi_word(x) & 0x7fff_ffff;
    if k < 0x3e40_0000 {
        return 1.0;
    }
    if k < 0x3feb_6000 {
        if !DIR && !rounds_to_nearest() {
            return cos_directed::<HW>(x);
        }
        return do_cos::<HW, DIR>(x, 0.0);
    }
    if k < 0x4003_68fd {
        if !DIR && !rounds_to_nearest() {
            return cos_directed::<HW>(x);
        }
        let (a, da) = pio2_minus(x, k);
        return do_sin::<HW, DIR>(a, da);
    }
    if k < 0x7ff0_0000 {
        if !DIR && !rounds_to_nearest() {
            return cos_directed::<HW>(x);
        }
        let (n, a, da) = reduce_for_sincos::<DIR>(x, k);
        return do_sincos::<HW, DIR>(a, da, n + 1);
    }
    x * 0.0
}

#[cold]
#[inline(never)]
fn cos_directed<const HW: bool>(x: f64) -> f64 {
    cos_impl::<HW, true>(x)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
unsafe fn cos_fma(x: f64) -> f64 {
    cos_impl::<true, false>(x)
}

#[inline(always)]
fn cos_nearest<const HW: bool>(x: f64) -> f64 {
    cos_impl::<HW, false>(x)
}

#[inline(always)]
pub(super) fn cos(x: f64) -> f64 {
    dispatch_fma!(cos_nearest, cos_fma, x)
}

#[inline(always)]
fn sincos_impl<const HW: bool, const DIR: bool>(x: f64) -> (f64, f64) {
    let k = hi_word(x) & 0x7fff_ffff;
    if k < 0x3e50_0000 {
        // sin(x) rounds to x here; cos(x) to 1 only below 2^-27 (as in cos).
        let c = if k < 0x3e40_0000 {
            1.0
        } else {
            if !DIR && !rounds_to_nearest() {
                return sincos_directed::<HW>(x);
            }
            do_cos::<HW, DIR>(x, 0.0)
        };
        return (x, c);
    }
    if k < 0x3feb_6000 {
        if !DIR && !rounds_to_nearest() {
            return sincos_directed::<HW>(x);
        }
        return (do_sin::<HW, DIR>(x, 0.0), do_cos::<HW, DIR>(x, 0.0));
    }
    if k < 0x4003_68fd {
        if !DIR && !rounds_to_nearest() {
            return sincos_directed::<HW>(x);
        }
        let t = IBM_HP0 - x.abs();
        let sin_v = do_cos::<HW, DIR>(t, IBM_HP1);
        let sin_v = if x.is_sign_negative() { -sin_v } else { sin_v };
        let (a, da) = pio2_minus(x, k);
        let cos_v = do_sin::<HW, DIR>(a, da);
        return (sin_v, cos_v);
    }
    if k < 0x7ff0_0000 {
        if !DIR && !rounds_to_nearest() {
            return sincos_directed::<HW>(x);
        }
        let (n, a, da) = reduce_for_sincos::<DIR>(x, k);
        return (
            do_sincos::<HW, DIR>(a, da, n),
            do_sincos::<HW, DIR>(a, da, n + 1),
        );
    }
    let nan = x * 0.0;
    (nan, nan)
}

#[cold]
#[inline(never)]
fn sincos_directed<const HW: bool>(x: f64) -> (f64, f64) {
    sincos_impl::<HW, true>(x)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
unsafe fn sincos_fma(x: f64) -> (f64, f64) {
    sincos_impl::<true, false>(x)
}

#[inline(always)]
fn sincos_nearest<const HW: bool>(x: f64) -> (f64, f64) {
    sincos_impl::<HW, false>(x)
}

/// (sin(x), cos(x)), sharing the argument reduction.
#[inline(always)]
pub fn sincos(x: f64) -> (f64, f64) {
    dispatch_fma!(sincos_nearest, sincos_fma, x)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 2^20 * pi/2 < |x| < 2^23 takes the Payne-Hanek path with a negative
    /// exponent shift; the fdlibm-style unsigned rebias overflowed there and
    /// panicked in debug builds (which `cargo test` uses).
    #[test]
    fn large_reduction_negative_shift_band_is_correct() {
        // (x, sin, cos, tan) as correctly rounded bits, from MPFR.
        let cases: [(f64, u64, u64, u64); 6] = [
            (
                1700000.0,
                0x3fe2468b4fe40abc,
                0xbfea44969d28fe08,
                0xbfe6437a03a84f09,
            ),
            (
                -2000000.0,
                0x3fe4fb9c969ba6ef,
                0x3fe82908d6687144,
                0x3febcaa1b8b65645,
            ),
            (
                4000000.0,
                0xbfefaf3b3a27faf1,
                0x3fc1ee0f022432c4,
                0xc01c462a5918b048,
            ),
            (
                8000000.0,
                0xbfd1c0cd9ba85507,
                0xbfeebe84a1ce54b3,
                0x3fd27a71171f52b9,
            ),
            (
                8388607.0,
                0x3fefc14a7f82c4ee,
                0xbfbf9d6bdd62473d,
                0xc02012273d4500b4,
            ),
            (
                -3141590.0,
                0x3fde01d927938938,
                0xbfec43c18d73df8b,
                0xbfe0fc85d87ee600,
            ),
        ];
        for (x, s, c, t) in cases {
            assert_eq!(sin(x).to_bits(), s, "sin({x})");
            assert_eq!(cos(x).to_bits(), c, "cos({x})");
            assert_eq!(crate::math::tan(x).to_bits(), t, "tan({x})");
            assert_eq!(sincos(x), (sin(x), cos(x)), "sincos({x})");
        }
        // Sweep the whole band (including both ends) for panics.
        let lo = f64::from_bits(0x4139_21fc_0000_0000);
        let hi = f64::from_bits(0x415f_ffff_ffff_ffff);
        let mut x = lo;
        while x <= hi {
            let (s, c) = sincos(x);
            assert!((s * s + c * c - 1.0).abs() < 1e-15, "sincos({x})");
            x = f64::from_bits(x.to_bits() + 0x0000_0123_4567_89ab);
        }
    }

    #[test]
    fn test_sin_cos_identity() {
        for i in 0..1000 {
            let x = (i as f64) * 0.1;
            let s = sin(x);
            let c = cos(x);
            let identity = s * s + c * c;
            assert!(
                (identity - 1.0).abs() < 1e-15,
                "Identity failed for x={x}: got {identity}"
            );
        }
    }
}
