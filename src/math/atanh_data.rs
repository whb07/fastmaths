//! Polynomial coefficients for `atanh(x)` on `|x| < 0.25`.
//!
//! Generated with MPFR by `scripts/generate_exp_log_tables.c` (`./generate-exp-log atanh`).
#![allow(clippy::excessive_precision)]

pub const CH: &[[f64; 2]] = &[
    [
        f64::from_bits(0x3fd5555555555555),
        f64::from_bits(0x3c75555555555555),
    ],
    [
        f64::from_bits(0x3fc999999999999a),
        f64::from_bits(0xbc6999999999926b),
    ],
    [
        f64::from_bits(0x3fc2492492492492),
        f64::from_bits(0x3c6249249218d411),
    ],
    [
        f64::from_bits(0x3fbc71c71c71c71c),
        f64::from_bits(0x3c5c71c81de79885),
    ],
    [
        f64::from_bits(0x3fb745d1745d1746),
        f64::from_bits(0xbc4748a4a822dc45),
    ],
    [
        f64::from_bits(0x3fb3b13b13b13b14),
        f64::from_bits(0xbc527c63017288e6),
    ],
    [
        f64::from_bits(0x3fb111111111110e),
        f64::from_bits(0x3c55c25d9a4a59c6),
    ],
    [
        f64::from_bits(0x3fae1e1e1e1e2045),
        f64::from_bits(0xbc33872ea8a83303),
    ],
    [
        f64::from_bits(0x3faaf286bca111f5),
        f64::from_bits(0x3c3b08e7bda5f4e4),
    ],
    [
        f64::from_bits(0x3fa861861882c430),
        f64::from_bits(0x3c3e3f12adada442),
    ],
    [
        f64::from_bits(0x3fa642c853c25c3f),
        f64::from_bits(0x3c32bf9aebd86ae0),
    ],
    [
        f64::from_bits(0x3fa47ae1ea7500d7),
        f64::from_bits(0x3c1dc5af20e1c703),
    ],
    [
        f64::from_bits(0x3fa2f675eb0bed31),
        f64::from_bits(0x3c314e278c565513),
    ],
];

pub const CL: &[f64] = &[
    f64::from_bits(0x3fa1a8bcb280719b),
    f64::from_bits(0x3fa077141152afbf),
    f64::from_bits(0x3f9ff6d72795caf9),
    f64::from_bits(0x3f978fb0633cf1d2),
    f64::from_bits(0x3fa7e5be550de8d8),
];
