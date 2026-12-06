//! exp(x) implementation.
//!
//! SPDX-License-Identifier: MIT
//! Algorithm structure adapted from Arm `optimized-routines`
//! (Copyright (c) 2018-2024, Arm Limited.). See `THIRD_PARTY_NOTICES`.
//!
//! Uses k+r decomposition: x ≈ k*ln2/N + r, with N=128 table entries of 2^(i/N).
//! The small remainder r is approximated with a degree-5 polynomial.
//! Tables and polynomial coefficients are generated with MPFR by
//! `scripts/generate_exp_log_tables.c`.

use super::{f64_from_bits, f64_to_bits, is_inf_bits, is_nan_bits, mla};

/// Biased exponents of 2^-54 and 512, for the single range test.
const TOP_TINY: u32 = 0x3c9;
const TOP_512: u32 = 0x408;

// ========= MPFR-generated exp table (N=128) =========

pub(super) const EXP_TAB_U64: [u64; 256] = [
    0x0000000000000000u64,
    0x3ff0000000000000u64,
    0x3c9b3b4f1a88bf6eu64,
    0x3feff63da9fb3335u64,
    0xbc7160139cd8dc5du64,
    0x3fefec9a3e778061u64,
    0xbc905e7a108766d1u64,
    0x3fefe315e86e7f85u64,
    0x3c8cd2523567f613u64,
    0x3fefd9b0d3158574u64,
    0xbc8bce8023f98efau64,
    0x3fefd06b29ddf6deu64,
    0x3c60f74e61e6c861u64,
    0x3fefc74518759bc8u64,
    0x3c90a3e45b33d399u64,
    0x3fefbe3ecac6f383u64,
    0x3c979aa65d837b6du64,
    0x3fefb5586cf9890fu64,
    0x3c8eb51a92fdeffcu64,
    0x3fefac922b7247f7u64,
    0x3c3ebe3d702f9cd1u64,
    0x3fefa3ec32d3d1a2u64,
    0xbc6a033489906e0bu64,
    0x3fef9b66affed31bu64,
    0xbc9556522a2fbd0eu64,
    0x3fef9301d0125b51u64,
    0xbc5080ef8c4eea55u64,
    0x3fef8abdc06c31ccu64,
    0xbc91c923b9d5f416u64,
    0x3fef829aaea92de0u64,
    0x3c80d3e3e95c55afu64,
    0x3fef7a98c8a58e51u64,
    0xbc801b15eaa59348u64,
    0x3fef72b83c7d517bu64,
    0xbc8f1ff055de323du64,
    0x3fef6af9388c8deau64,
    0x3c8b898c3f1353bfu64,
    0x3fef635beb6fcb75u64,
    0xbc96d99c7611eb26u64,
    0x3fef5be084045cd4u64,
    0x3c9aecf73e3a2f60u64,
    0x3fef54873168b9aau64,
    0xbc8fe782cb86389du64,
    0x3fef4d5022fcd91du64,
    0x3c8a6f4144a6c38du64,
    0x3fef463b88628cd6u64,
    0x3c807a05b0e4047du64,
    0x3fef3f49917ddc96u64,
    0x3c968efde3a8a894u64,
    0x3fef387a6e756238u64,
    0x3c875e18f274487du64,
    0x3fef31ce4fb2a63fu64,
    0x3c80472b981fe7f2u64,
    0x3fef2b4565e27cddu64,
    0xbc96b87b3f71085eu64,
    0x3fef24dfe1f56381u64,
    0x3c82f7e16d09ab31u64,
    0x3fef1e9df51fdee1u64,
    0xbc3d219b1a6fbffau64,
    0x3fef187fd0dad990u64,
    0x3c8b3782720c0ab4u64,
    0x3fef1285a6e4030bu64,
    0x3c6e149289cecb8fu64,
    0x3fef0cafa93e2f56u64,
    0x3c834d754db0abb6u64,
    0x3fef06fe0a31b715u64,
    0x3c864201e2ac744cu64,
    0x3fef0170fc4cd831u64,
    0x3c8fdd395dd3f84au64,
    0x3feefc08b26416ffu64,
    0xbc86a3803b8e5b04u64,
    0x3feef6c55f929ff1u64,
    0xbc924aedcc4b5068u64,
    0x3feef1a7373aa9cbu64,
    0xbc9907f81b512d8eu64,
    0x3feeecae6d05d866u64,
    0xbc71d1e83e9436d2u64,
    0x3feee7db34e59ff7u64,
    0xbc991919b3ce1b15u64,
    0x3feee32dc313a8e5u64,
    0x3c859f48a72a4c6du64,
    0x3feedea64c123422u64,
    0xbc9312607a28698au64,
    0x3feeda4504ac801cu64,
    0xbc58a78f4817895bu64,
    0x3feed60a21f72e2au64,
    0xbc7c2c9b67499a1bu64,
    0x3feed1f5d950a897u64,
    0x3c4363ed60c2ac11u64,
    0x3feece086061892du64,
    0x3c9666093b0664efu64,
    0x3feeca41ed1d0057u64,
    0x3c6ecce1daa10379u64,
    0x3feec6a2b5c13cd0u64,
    0x3c93ff8e3f0f1230u64,
    0x3feec32af0d7d3deu64,
    0x3c7690cebb7aafb0u64,
    0x3feebfdad5362a27u64,
    0x3c931dbdeb54e077u64,
    0x3feebcb299fddd0du64,
    0xbc8f94340071a38eu64,
    0x3feeb9b2769d2ca7u64,
    0xbc87deccdc93a349u64,
    0x3feeb6daa2cf6642u64,
    0xbc78dec6bd0f385fu64,
    0x3feeb42b569d4f82u64,
    0xbc861246ec7b5cf6u64,
    0x3feeb1a4ca5d920fu64,
    0x3c93350518fdd78eu64,
    0x3feeaf4736b527dau64,
    0x3c7b98b72f8a9b05u64,
    0x3feead12d497c7fdu64,
    0x3c9063e1e21c5409u64,
    0x3feeab07dd485429u64,
    0x3c34c7855019c6eau64,
    0x3feea9268a5946b7u64,
    0x3c9432e62b64c035u64,
    0x3feea76f15ad2148u64,
    0xbc8ce44a6199769fu64,
    0x3feea5e1b976dc09u64,
    0xbc8c33c53bef4da8u64,
    0x3feea47eb03a5585u64,
    0xbc845378892be9aeu64,
    0x3feea34634ccc320u64,
    0xbc93cedd78565858u64,
    0x3feea23882552225u64,
    0x3c5710aa807e1964u64,
    0x3feea155d44ca973u64,
    0xbc93b3efbf5e2228u64,
    0x3feea09e667f3bcdu64,
    0xbc6a12ad8734b982u64,
    0x3feea012750bdabfu64,
    0xbc6367efb86da9eeu64,
    0x3fee9fb23c651a2fu64,
    0xbc80dc3d54e08851u64,
    0x3fee9f7df9519484u64,
    0xbc781f647e5a3ecfu64,
    0x3fee9f75e8ec5f74u64,
    0xbc86ee4ac08b7db0u64,
    0x3fee9f9a48a58174u64,
    0xbc8619321e55e68au64,
    0x3fee9feb564267c9u64,
    0x3c909ccb5e09d4d3u64,
    0x3feea0694fde5d3fu64,
    0xbc7b32dcb94da51du64,
    0x3feea11473eb0187u64,
    0x3c94ecfd5467c06bu64,
    0x3feea1ed0130c132u64,
    0x3c65ebe1abd66c55u64,
    0x3feea2f336cf4e62u64,
    0xbc88a1c52fb3cf42u64,
    0x3feea427543e1a12u64,
    0xbc9369b6f13b3734u64,
    0x3feea589994cce13u64,
    0xbc805e843a19ff1eu64,
    0x3feea71a4623c7adu64,
    0xbc94d450d872576eu64,
    0x3feea8d99b4492edu64,
    0x3c90ad675b0e8a00u64,
    0x3feeaac7d98a6699u64,
    0x3c8db72fc1f0eab4u64,
    0x3feeace5422aa0dbu64,
    0xbc65b6609cc5e7ffu64,
    0x3feeaf3216b5448cu64,
    0x3c7bf68359f35f44u64,
    0x3feeb1ae99157736u64,
    0xbc93091fa71e3d83u64,
    0x3feeb45b0b91ffc6u64,
    0xbc5da9b88b6c1e29u64,
    0x3feeb737b0cdc5e5u64,
    0xbc6c23f97c90b959u64,
    0x3feeba44cbc8520fu64,
    0xbc92434322f4f9aau64,
    0x3feebd829fde4e50u64,
    0xbc85ca6cd7668e4bu64,
    0x3feec0f170ca07bau64,
    0x3c71affc2b91ce27u64,
    0x3feec49182a3f090u64,
    0x3c6dd235e10a73bbu64,
    0x3feec86319e32323u64,
    0xbc87c50422622263u64,
    0x3feecc667b5de565u64,
    0x3c8b1c86e3e231d5u64,
    0x3feed09bec4a2d33u64,
    0xbc91bbd1d3bcbb15u64,
    0x3feed503b23e255du64,
    0x3c90cc319cee31d2u64,
    0x3feed99e1330b358u64,
    0x3c8469846e735ab3u64,
    0x3feede6b5579fdbfu64,
    0xbc82dfcd978e9db4u64,
    0x3feee36bbfd3f37au64,
    0x3c8c1a7792cb3387u64,
    0x3feee89f995ad3adu64,
    0xbc907b8f4ad1d9fau64,
    0x3feeee07298db666u64,
    0xbc55c3d956dcaebau64,
    0x3feef3a2b84f15fbu64,
    0xbc90a40e3da6f640u64,
    0x3feef9728de5593au64,
    0xbc68d6f438ad9334u64,
    0x3feeff76f2fb5e47u64,
    0xbc91eee26b588a35u64,
    0x3fef05b030a1064au64,
    0x3c74ffd70a5fddcdu64,
    0x3fef0c1e904bc1d2u64,
    0xbc91bdfbfa9298acu64,
    0x3fef12c25bd71e09u64,
    0x3c736eae30af0cb3u64,
    0x3fef199bdd85529cu64,
    0x3c8ee3325c9ffd94u64,
    0x3fef20ab5fffd07au64,
    0x3c84e08fd10959acu64,
    0x3fef27f12e57d14bu64,
    0x3c63cdaf384e1a67u64,
    0x3fef2f6d9406e7b5u64,
    0x3c676b2c6c921968u64,
    0x3fef3720dcef9069u64,
    0xbc808a1883ccb5d2u64,
    0x3fef3f0b555dc3fau64,
    0xbc8fad5d3ffffa6fu64,
    0x3fef472d4a07897cu64,
    0xbc900dae3875a949u64,
    0x3fef4f87080d89f2u64,
    0x3c74a385a63d07a7u64,
    0x3fef5818dcfba487u64,
    0xbc82919e2040220fu64,
    0x3fef60e316c98398u64,
    0x3c8e5a50d5c192acu64,
    0x3fef69e603db3285u64,
    0x3c843a59ac016b4bu64,
    0x3fef7321f301b460u64,
    0xbc82d52107b43e1fu64,
    0x3fef7c97337b9b5fu64,
    0xbc892ab93b470dc9u64,
    0x3fef864614f5a129u64,
    0x3c74b604603a88d3u64,
    0x3fef902ee78b3ff6u64,
    0x3c83c5ec519d7271u64,
    0x3fef9a51fbc74c83u64,
    0xbc8ff7128fd391f0u64,
    0x3fefa4afa2a490dau64,
    0xbc8dae98e223747du64,
    0x3fefaf482d8e67f1u64,
    0x3c8ec3bc41aa2008u64,
    0x3fefba1bee615a27u64,
    0x3c842b94c3a9eb32u64,
    0x3fefc52b376bba97u64,
    0x3c8a64a931d185eeu64,
    0x3fefd0765b6e4540u64,
    0xbc8e37bae43be3edu64,
    0x3fefdbfdad9cbe14u64,
    0x3c77893b4d91cd9du64,
    0x3fefe7c1819e90d8u64,
    0x3c5305c14160cc89u64,
    0x3feff3c22b8f71f1u64,
];

// ========= exp(x) =========

pub(super) const EXP_TABLE_BITS: u32 = 7;
pub(super) const N: u64 = 1u64 << EXP_TABLE_BITS;
pub(super) const INV_LN2_N: f64 = f64::from_bits(0x3ff71547652b82fe) * 128.0;
pub(super) const NEG_LN2_HI_N: f64 = f64::from_bits(0xbf762e42fefa0000);
pub(super) const NEG_LN2_LO_N: f64 = f64::from_bits(0xbd0cf79abc9e3b3a);
pub(super) const SHIFT: f64 = f64::from_bits(0x4338000000000000);

const EXP_C2: f64 = f64::from_bits(0x3fdfffffffffff57);
const EXP_C3: f64 = f64::from_bits(0x3fc5555555555525);
const EXP_C4: f64 = f64::from_bits(0x3fa55555acf3adb4);
const EXP_C5: f64 = f64::from_bits(0x3f8111114322680d);

const EXP_HI: f64 = 709.782712893384;
const EXP_LO: f64 = -745.1332191019411;

/// The final scale * (1 + tmp) when the result is above 2^1023 or below
/// 2^-895: there, scale or scale * tmp would overflow or underflow on its
/// own (without FMA, scale * tmp rounded separately raised a spurious
/// UNDERFLOW just above 2^-1022), so scale the product into range and back.
#[cold]
#[inline(never)]
fn specialcase<const HW: bool>(tmp: f64, sbits: u64, k: i64) -> f64 {
    if k > 0 {
        let scale = f64_from_bits(sbits.wrapping_sub(1009u64 << 52));
        return f64::from_bits(0x7f00_0000_0000_0000) * mla::<HW>(scale, tmp, scale);
    }
    let sbits = sbits.wrapping_add(1022u64 << 52);
    let scale = f64_from_bits(sbits);
    let mut y = mla::<HW>(scale, tmp, scale);
    if y.abs() < 1.0 {
        // Subnormal result: round y once, in one + y, at the subnormal
        // precision (scaling y down would round it twice).
        let one = if y < 0.0 { -1.0 } else { 1.0 };
        let lo = mla::<HW>(scale, tmp, scale - y);
        let hi = one + y;
        let lo = one - hi + y + lo;
        y = (hi + lo) - one;
        if y.abs() < 1.0 || !cfg!(any(target_arch = "x86", target_arch = "x86_64")) {
            // The grid rounding above makes the final scaling exact. Its
            // subnormal result is still inexact for exp and for pow inputs
            // that reach this kernel after the exact-power check. Non-x86
            // targets detect tininess before rounding.
            super::utils::raise_underflow();
        }
        if y == 0.0 {
            y = f64_from_bits(sbits & SIGN_BIT);
        }
    }
    f64::from_bits(0x0010_0000_0000_0000) * y
}

const SIGN_BIT: u64 = 0x8000_0000_0000_0000;

/// Just above ln2/2N, the largest |r| with k = round(x N / ln2).
const R_MAX: f64 = 0.002_71;

/// In directed rounding modes `z + SHIFT` rounds x N / ln2 to its floor or
/// ceiling, leaving |r| up to ln2/N, twice the interval the polynomial is
/// designed for (exp was 1.24 ULP off rounding down): step k to the nearest
/// integer. A branch, so round-to-nearest pays no latency for it.
#[cold]
#[inline(always)]
fn nearest_k<const HW: bool>(x: f64, kd: f64, ki: u64, r: f64) -> (u64, f64) {
    let step = if r > 0.0 { 1.0 } else { -1.0 };
    let kd = kd + step;
    let r = mla::<HW>(kd, NEG_LN2_LO_N, mla::<HW>(kd, NEG_LN2_HI_N, x));
    (ki.wrapping_add(step as i64 as u64), r)
}

/// e^(x + xtail): x = k ln2/N + r, e^x = 2^(k/N) e^r.
/// `TAIL`: add a small `xtail` (pow's y log(x) tail) and negate the result
/// if `negative` (so that it rounds in the right direction); otherwise both
/// are ignored. `CHECK_TINY`: return 1 + x for |x| < 2^-54 (where the reduction
/// would raise a spurious UNDERFLOW); internal callers that never pass tiny
/// x skip it, which lets LLVM drop the range tests given the caller's range.
/// The public exp also selects a more accurate kernel for directed rounding.
/// Callers that have established round-to-nearest pass `nearest` to skip
/// checking whether the range reduction needs a one-step correction.
#[inline(always)]
fn exp_core<const HW: bool, const CHECK_TINY: bool, const TAIL: bool>(
    x: f64,
    xtail: f64,
    negative: bool,
    nearest: bool,
) -> f64 {
    let negative = TAIL && negative;
    let ux = f64_to_bits(x);
    let abstop = ((ux >> 52) & 0x7ff) as u32;
    // One test for everything unusual: special values,
    // overflow and underflow need |x| >= 512, tiny x |x| < 2^-54.
    let unusual = if TAIL {
        abstop >= TOP_512
    } else if CHECK_TINY {
        abstop.wrapping_sub(TOP_TINY) >= TOP_512 - TOP_TINY
    } else {
        true
    };
    if unusual {
        if CHECK_TINY && abstop < TOP_TINY {
            return 1.0 + x;
        }
        if is_nan_bits(ux) || (TAIL && xtail.is_nan()) {
            // x + x quiets x (LLVM folds x + 0.0 to x, sNaN included).
            return if TAIL { x + xtail } else { x + x };
        }
        if is_inf_bits(ux) {
            return if x.is_sign_negative() {
                0.0
            } else {
                f64::INFINITY
            };
        }
        // A pow product can straddle the range boundary with its tail.
        // Leave a guard band for the full reduction and final scaling.
        if x > (if TAIL { 710.0 } else { EXP_HI }) {
            return super::overflow(negative);
        }
        if x < (if TAIL { -746.0 } else { EXP_LO }) {
            return super::underflow(negative);
        }
    }

    let checks_mode = CHECK_TINY && super::arch::HAS_ROUNDING_MODE;
    if checks_mode && !super::utils::rounds_to_nearest() {
        return super::exp_precision::exp_directed::<HW>(x, super::fixed::Base::Natural);
    }

    // k ignores the tail (the split non-FMA product can leave about
    // 2^-25 |x| in it): the reduced argument just grows
    // by xtail, which the polynomial covers.
    let z = x * INV_LN2_N;
    let kd = z + SHIFT;
    let mut ki = f64_to_bits(kd);
    let kd = kd - SHIFT;
    let mut r = mla::<HW>(kd, NEG_LN2_HI_N, x);
    r = mla::<HW>(kd, NEG_LN2_LO_N, r);
    if !checks_mode && !nearest && r.abs() > R_MAX {
        (ki, r) = nearest_k::<HW>(x, kd, ki, r);
    }
    // The shift has zero low bits, so ki's low word is the signed k.
    let k = ki as i32;
    if TAIL {
        r += xtail;
    }

    let idx = ((ki as usize) & ((N - 1) as usize)) << 1;
    let top = ki << (52 - EXP_TABLE_BITS);
    // idx is masked by N and doubled, so idx+1 is in-bounds.
    let tail = f64_from_bits(unsafe { *EXP_TAB_U64.get_unchecked(idx) });
    // The sign is added, not or-ed: for k < -1022 N the
    // exponent field has wrapped into the sign bit, and specialcase's
    // rescaling carries it back out.
    let sign = if negative { SIGN_BIT } else { 0 };
    let sbits = unsafe { *EXP_TAB_U64.get_unchecked(idx + 1) }
        .wrapping_add(top)
        .wrapping_add(sign);
    let scale = f64_from_bits(sbits);

    let r2 = r * r;
    let p1 = mla::<HW>(r, EXP_C3, EXP_C2);
    let p2 = mla::<HW>(r, EXP_C5, EXP_C4);
    let tmp = mla::<HW>(r2, p1, tail + r);
    let tmp = mla::<HW>(r2 * r2, p2, tmp);
    let k_adj = k + (1023 * N as i32);
    if (k_adj as u32) >= (2047 * N as u32) || (k_adj as u32) < (128 * N as u32) {
        return specialcase::<HW>(tmp, sbits, k as i64);
    }
    mla::<HW>(tmp, scale, scale)
}

#[inline(always)]
fn exp_impl<const HW: bool>(x: f64) -> f64 {
    exp_core::<HW, true, false>(x, 0.0, false, false)
}

/// e^(x + xtail), negated if `negative`. The tail is small relative to x.
#[inline(always)]
pub(crate) fn exp_with_tail<const HW: bool>(
    x: f64,
    xtail: f64,
    negative: bool,
    nearest: bool,
) -> f64 {
    exp_core::<HW, false, true>(x, xtail, negative, nearest)
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "x86", target_feature = "sse2")
))]
#[target_feature(enable = "fma")]
unsafe fn exp_fma(x: f64) -> f64 {
    exp_impl::<true>(x)
}

/// e^x as a double-double `hi + lo` (relative error ~2^-60), for
/// |x| <= 708 (no overflow, underflow or special-value handling). Same
/// reduction and polynomial as `exp`, but the final `scale * (1 + tmp)` is
/// returned unrounded: `lo` is the exact rounding error of `hi`.
#[inline(always)]
pub(crate) fn exp_dd<const HW: bool>(x: f64) -> (f64, f64) {
    exp_dd_scaled::<HW>(x, 0)
}

/// `exp_dd(x)` times 2^`e` (exact: `e` is added to the scale's exponent),
/// for when e^x itself is near the subnormal range. The scaled result must
/// be normal.
#[inline(always)]
pub(crate) fn exp_dd_scaled<const HW: bool>(x: f64, e: i32) -> (f64, f64) {
    debug_assert!(x.abs() <= 745.2);
    let (ki, r) = exp_reduce::<HW>(x);
    exp_reduced_dd::<HW>(ki, r, e)
}

/// e^x and e^-x in double-double for |x| < 22. Their reductions use
/// opposite k and r. Only the low bits of ki enter the table index and
/// exponent, so wrapping negation supplies the encoding for -k.
#[inline(always)]
pub(super) fn exp_pair_dd<const HW: bool>(x: f64) -> ((f64, f64), (f64, f64)) {
    let (ki, r) = exp_reduce::<HW>(x);
    (
        exp_reduced_dd::<HW>(ki, r, 0),
        exp_reduced_dd::<HW>(ki.wrapping_neg(), -r, 0),
    )
}

#[inline(always)]
fn exp_reduce<const HW: bool>(x: f64) -> (u64, f64) {
    let z = x * INV_LN2_N;
    let kd = z + SHIFT;
    let mut ki = f64_to_bits(kd);
    let kd = kd - SHIFT;
    // kd * NEG_LN2_HI_N is exact (36-bit constant, |kd| < 2^18) and so is
    // the sum, so the multiply-add needs no fusing; the second product's
    // rounding (~2^-82) is far below the ~2^-62 of the polynomial.
    let mut r = mla::<HW>(kd, NEG_LN2_HI_N, x);
    r = mla::<HW>(kd, NEG_LN2_LO_N, r);
    if r.abs() > R_MAX {
        (ki, r) = nearest_k::<HW>(x, kd, ki, r);
    }

    (ki, r)
}

#[inline(always)]
fn exp_reduced_dd<const HW: bool>(ki: u64, r: f64, e: i32) -> (f64, f64) {
    let idx = ((ki as usize) & ((N - 1) as usize)) << 1;
    let top = ki << (52 - EXP_TABLE_BITS);
    let tail = f64_from_bits(EXP_TAB_U64[idx]);
    let sbits = EXP_TAB_U64[idx + 1]
        .wrapping_add(top)
        .wrapping_add((e as i64 as u64) << 52);
    let scale = f64_from_bits(sbits);

    // Polynomial terms: a separately rounded product adds at most ~2^-70
    // relative to the result.
    let r2 = r * r;
    let p1 = mla::<HW>(r, EXP_C3, EXP_C2);
    let p2 = mla::<HW>(r, EXP_C5, EXP_C4);
    let tmp = mla::<HW>(r2, p1, tail + r);
    let tmp = mla::<HW>(r2 * r2, p2, tmp);
    if HW {
        // |tmp| < 2^-7, so scale - hi is exact (Sterbenz) and the second fma
        // gives the exact error of the first.
        let hi = super::fma_t::<HW>(scale, tmp, scale);
        let lo = super::fma_t::<HW>(scale, tmp, scale - hi);
        return (hi, lo);
    }
    // Without FMA: scale = 2^m t with t in [1, 2); t (1 + tmp) as an exact
    // product (Dekker) and fast two-sum, then both parts scaled by 2^m, which
    // is exact as they are normal (the caller keeps the result normal). On
    // t rather than scale, the split cannot overflow (scale up to 2^1023) and
    // the product's low part cannot underflow (scale down to ~2^-940).
    let t = f64_from_bits((sbits & 0x000f_ffff_ffff_ffff) | 0x3ff0_0000_0000_0000);
    let s2 = f64_from_bits(sbits & 0xfff0_0000_0000_0000);
    let p = t * tmp;
    let pe = super::mul_err::<HW>(t, tmp, p);
    let mut e = 0.0;
    let hi = super::fasttwosum(t, p, &mut e);
    (hi * s2, (e + pe) * s2)
}

/// e^x.
#[inline(always)]
pub fn exp(x: f64) -> f64 {
    dispatch_fma!(exp_impl, exp_fma, x)
}

/// Signed exp for callers that have screened inputs with |x| < 2^-54.
/// Apply the sign before rounding so negative outputs use the caller's mode.
#[inline(always)]
pub(super) fn exp_nontiny<const HW: bool>(x: f64, negative: bool) -> f64 {
    debug_assert!(x.is_nan() || x.abs() >= f64::from_bits(0x3c90_0000_0000_0000));
    exp_with_tail::<HW>(x, -0.0, negative, false)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Distance in representable steps between two finite doubles.
    fn steps(a: f64, b: f64) -> u64 {
        let key = |v: f64| {
            let u = v.to_bits() as i64;
            if u < 0 { i64::MIN - u } else { u }
        };
        key(a).abs_diff(key(b))
    }

    // The reference is the platform libm (glibc's exp is within 0.51 ULP),
    // so a result within 1 ULP is at most one step away.
    #[test]
    fn test_exp_near_limits() {
        let values = [EXP_HI, EXP_HI - 1e-10, EXP_LO, EXP_LO + 1e-10];
        for &x in &values {
            let (actual, expected) = (exp(x), x.exp());
            assert!(
                steps(actual, expected) <= 1,
                "exp({x}) failed: got {actual:e}, expected {expected:e}"
            );
        }
        assert_eq!(exp(EXP_HI + 1e-10), f64::INFINITY);
        assert_eq!(exp(EXP_LO - 1e-10), 0.0);
    }

    #[test]
    fn test_exp_subnormals() {
        // e^x < 2^-1022 for x < -708.396: subnormal results down to 2^-1074.
        let mut x = -708.4;
        while x > EXP_LO {
            let (actual, expected) = (exp(x), x.exp());
            assert!(
                steps(actual, expected) <= 1,
                "exp({x}) subnormal failed: got {actual:e}, expected {expected:e}"
            );
            x -= 0.1;
        }
    }
}
