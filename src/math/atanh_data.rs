//! Auto-generated from glibc s_atanh_data.c (only the tables atanh uses:
//! the small-|x| polynomial coefficients CH / CL).
#![allow(clippy::excessive_precision)]

pub const CH: &[[f64; 2]] = &[
    [
        f64::from_bits(0x3fd5555555555555),
        f64::from_bits(0x3c75555555555555),
    ],
    [
        f64::from_bits(0x3fc999999999999a),
        f64::from_bits(0xbc6999999999611c),
    ],
    [
        f64::from_bits(0x3fc2492492492492),
        f64::from_bits(0x3c62492490f76b25),
    ],
    [
        f64::from_bits(0x3fbc71c71c71c71c),
        f64::from_bits(0x3c5c71cd5c38a112),
    ],
    [
        f64::from_bits(0x3fb745d1745d1746),
        f64::from_bits(0xbc47556c4165f4ca),
    ],
    [
        f64::from_bits(0x3fb3b13b13b13b14),
        f64::from_bits(0xbc4b893c3b36052e),
    ],
    [
        f64::from_bits(0x3fb1111111111105),
        f64::from_bits(0x3c44e1afd723ed1f),
    ],
    [
        f64::from_bits(0x3fae1e1e1e1e2678),
        f64::from_bits(0xbc4f86ea96fb1435),
    ],
    [
        f64::from_bits(0x3faaf286bc9f90cc),
        f64::from_bits(0x3c31e51a6e54fde9),
    ],
    [
        f64::from_bits(0x3fa8618618c779b6),
        f64::from_bits(0xbc2ab913de95c3bf),
    ],
    [
        f64::from_bits(0x3fa642c84aa383eb),
        f64::from_bits(0x3c4632e747641b12),
    ],
    [
        f64::from_bits(0x3fa47ae2d205013c),
        f64::from_bits(0xbc30c9617e7bcff2),
    ],
    [
        f64::from_bits(0x3fa2f664d60473f9),
        f64::from_bits(0x3c23adb3e2b7f35e),
    ],
];

pub const CL: &[f64] = &[
    f64::from_bits(0x3fa1a9a91fd692af),
    f64::from_bits(0x3fa06dfbb35e7f44),
    f64::from_bits(0x3fa037bed4d7588f),
    f64::from_bits(0x3f95aca6d6d720d6),
    f64::from_bits(0x3fa99ea5700d53a5),
];
