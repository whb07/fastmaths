//! Deterministic edge-case and sweep input generators for unit tests.
use super::*;

pub(super) fn push_unique(values: &mut Vec<f64>, x: f64) {
    if !values.iter().any(|v| v.to_bits() == x.to_bits()) {
        values.push(x);
    }
}

pub(super) fn exp_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        f64::from_bits(1),
        -f64::from_bits(1),
        f64::MIN_POSITIVE,
        -f64::MIN_POSITIVE,
        1e-300,
        -1e-300,
        1e-200,
        -1e-200,
        1e-100,
        -1e-100,
        std::f64::consts::LN_2,
        -std::f64::consts::LN_2,
        std::f64::consts::LN_2 / 128.0,
        -std::f64::consts::LN_2 / 128.0,
        std::f64::consts::LN_2 / 256.0,
        -std::f64::consts::LN_2 / 256.0,
        -745.133_219_101_941_1,
        -744.0,
        -720.0,
        -709.78,
        -100.0,
        -20.0,
        -10.0,
        -1.0,
        -0.5,
        -1e-12,
        -1e-6,
        -1e-16,
        0.0,
        1e-16,
        1e-12,
        1e-6,
        0.5,
        1.0,
        2.0,
        10.0,
        20.0,
        100.0,
        700.0,
        709.0,
        709.5,
        709.7,
        709.782_712_893_384,
        709.8,
        710.0,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for &x in &[
        0.0f64.next_up(),
        0.0f64.next_down(),
        1.0f64.next_up(),
        1.0f64.next_down(),
        (-1.0f64).next_up(),
        (-1.0f64).next_down(),
    ] {
        push_unique(&mut inputs, x);
    }
    for i in -200..=200 {
        push_unique(&mut inputs, (i as f64) * 0.25);
    }
    for i in -100..=100 {
        push_unique(&mut inputs, (i as f64) * 7.5);
    }
    for i in -70..=70 {
        push_unique(&mut inputs, (i as f64) * 10.0);
    }
    inputs
}

pub(super) fn exp_special_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        0.0,
        -0.0,
        1.0,
        -1.0,
        0.5,
        -0.5,
        std::f64::consts::LN_2,
        -std::f64::consts::LN_2,
        std::f64::consts::LN_2 / 128.0,
        -std::f64::consts::LN_2 / 128.0,
        -100.0,
        100.0,
        -700.0,
        700.0,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    inputs
}

pub(super) fn ln_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let min_sub = f64::from_bits(1);
    let max_sub = f64::from_bits(0x000f_ffff_ffff_ffff);
    let specials = [
        min_sub,
        max_sub,
        f64::MIN_POSITIVE,
        f64::from_bits(0x03fe_ffff_ffff_ffff),
        f64::from_bits(0x3ff0000000000001),
        1e-308,
        1e-300,
        1e-200,
        1e-100,
        1e-50,
        1e-20,
        1e-10,
        1e-5,
        0.1,
        0.5,
        0.9,
        0.999_999_999_999,
        1.0,
        1.000_000_000_001,
        1.5,
        2.0,
        10.0,
        1e5,
        1e10,
        1e100,
        f64::MAX,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for &x in &[
        1.0f64.next_up(),
        1.0f64.next_down(),
        f64::MIN_POSITIVE.next_up(),
        f64::MIN_POSITIVE.next_down(),
    ] {
        if x > 0.0 {
            push_unique(&mut inputs, x);
        }
    }
    for i in -60..=60 {
        let x = 2f64.powi(i);
        push_unique(&mut inputs, x);
    }
    for i in -100..=100 {
        let x = 1.0 + (i as f64) * 1e-6;
        if x > 0.0 {
            push_unique(&mut inputs, x);
        }
    }
    inputs
}

pub(super) fn trig_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        0.0,
        1e-12,
        -1e-12,
        1e-6,
        -1e-6,
        0.5,
        -0.5,
        1.0,
        -1.0,
        PI / 7.0,
        -PI / 7.0,
        FRAC_PI_2,
        FRAC_PI_2 + 1e-15,
        FRAC_PI_2 - 1e-15,
        PI,
        PI + 1e-15,
        PI - 1e-15,
        3.0 * FRAC_PI_2,
        TAU,
        10.0,
        -10.0,
        1e6,
        -1e6,
        1e12,
        -1e12,
        1e20,
        -1e20,
        1e100,
        -1e100,
        1e300,
        -1e300,
        f64::from_bits(0x5dce_24ef_c842_0203),
        f64::from_bits(0x550a_8e76_3949_1c7d),
        f64::from_bits(0xc3cb_6953_516f_f6b6),
        f64::from_bits(0x7660_ee38_91ca_8622),
        f64::from_bits(0x4113_2ce9_0b32_173e),
        f64::from_bits(0xc0fe_2d0a_dd56_84a0),
        f64::from_bits(0x7fec_071b_22fb_bafa),
        (1u64 << 53) as f64,
        (1u64 << 62) as f64,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for &base in &[0.0, FRAC_PI_2, PI, 3.0 * PI / 2.0, TAU] {
        push_unique(&mut inputs, base);
        push_unique(&mut inputs, base.next_up());
        push_unique(&mut inputs, base.next_down());
        push_unique(&mut inputs, -base);
    }
    for i in -200..=200 {
        push_unique(&mut inputs, (i as f64) * 0.25);
    }
    for i in -100..=100 {
        push_unique(&mut inputs, (i as f64) * 2.5);
    }
    for i in 1..=64 {
        let x = (i as f64) * PI / 32.0;
        push_unique(&mut inputs, x);
        push_unique(&mut inputs, -x);
    }
    inputs
}

pub(super) fn exp2_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        -1074.0,
        -1022.0,
        -100.0,
        -10.0,
        -1.0,
        -0.5,
        -1e-6,
        0.0,
        1e-6,
        0.5,
        1.0,
        2.0,
        10.0,
        100.0,
        1023.0,
        1024.0,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for i in -16..=16 {
        push_unique(&mut inputs, (i as f64) * 0.125);
    }
    inputs
}

pub(super) fn expm1_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        -1e-12,
        -1e-6,
        -1e-3,
        -0.1,
        -1.0,
        -10.0,
        0.0,
        1e-12,
        1e-6,
        1e-3,
        0.1,
        1.0,
        10.0,
        50.0,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    inputs
}

pub(super) fn tan_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        0.0,
        -0.0,
        1e-12,
        -1e-12,
        FRAC_PI_6,
        FRAC_PI_4,
        PI / 3.0,
        FRAC_PI_2 - 1e-12,
        FRAC_PI_2 + 1e-12,
        -FRAC_PI_2 + 1e-12,
        -FRAC_PI_2 - 1e-12,
        PI,
        2.0 * PI,
        10.0,
        -10.0,
        f64::from_bits(0x550a_8e76_3949_1c7d),
        f64::from_bits(0xc3cb_6953_516f_f6b6),
        f64::from_bits(0x7660_ee38_91ca_8622),
        f64::from_bits(0x3fec_8afe_2727_5484),
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for i in -64..=64 {
        push_unique(&mut inputs, (i as f64) * PI / 32.0);
    }
    inputs
}

pub(super) fn atan_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        0.0,
        -0.0,
        1e-12,
        -1e-12,
        0.5,
        -0.5,
        1.0,
        -1.0,
        10.0,
        -10.0,
        1e6,
        -1e6,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    inputs
}

pub(super) fn atan2_inputs() -> Vec<(f64, f64)> {
    vec![
        (0.0, 0.0),
        (-0.0, 0.0),
        (0.0, -0.0),
        (-0.0, -0.0),
        (1.0, 0.0),
        (-1.0, 0.0),
        (0.0, 1.0),
        (0.0, -1.0),
        (1.0, 1.0),
        (1.0, -1.0),
        (-1.0, 1.0),
        (-1.0, -1.0),
        (1e-12, 1.0),
        (-1e-12, 1.0),
        (1.0, 1e-12),
        (1.0, -1e-12),
        (1e6, 1.0),
        (-1e6, 1.0),
        (1.0, 1e6),
        (1.0, -1e6),
        (f64::INFINITY, 1.0),
        (-f64::INFINITY, 1.0),
        (1.0, f64::INFINITY),
        (1.0, f64::NEG_INFINITY),
    ]
}

pub(super) fn hypot_inputs() -> Vec<(f64, f64)> {
    vec![
        (0.0, 0.0),
        (3.0, 4.0),
        (1e-300, 1e-300),
        (1e-200, -1e-200),
        (1e-50, 1e-60),
        (1e100, -1e100),
        (1e300, 1e300),
        (f64::INFINITY, 1.0),
        (f64::NAN, 1.0),
    ]
}

pub(super) fn pow_inputs() -> Vec<(f64, f64)> {
    vec![
        (2.0, 3.0),
        (2.0, -3.0),
        (10.0, 0.5),
        (0.5, 2.0),
        (-2.0, 3.0),
        (-2.0, 4.0),
        (-2.0, 0.5),
        (0.0, 2.0),
        (0.0, -2.0),
        (1e-300, 2.0),
        (1e300, 2.0),
        (-1.0, 1e6),
    ]
}

pub(super) fn sqrt_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        f64::NAN,
        f64::INFINITY,
        0.0,
        -0.0,
        1.0,
        2.0,
        4.0,
        1e-300,
        1e300,
        -1.0,
        -0.5,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    inputs
}

pub(super) fn cbrt_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        0.0,
        -0.0,
        1.0,
        -1.0,
        8.0,
        -8.0,
        1e-300,
        -1e-300,
        1e300,
        -1e300,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    inputs
}

pub(super) fn log1p_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        -1.0,
        -0.999_999_999_999,
        -0.9,
        -0.5,
        -0.25,
        -1e-12,
        -1e-6,
        -0.0,
        0.0,
        1e-12,
        1e-6,
        0.25,
        0.5,
        1.0,
        2.0,
        10.0,
        1e6,
        1e12,
        1e20,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for &x in &[
        (-1.0f64).next_up(),
        (-1.0f64).next_down(),
        0.0f64.next_up(),
        0.0f64.next_down(),
    ] {
        push_unique(&mut inputs, x);
    }
    for i in -100..=100 {
        push_unique(&mut inputs, (i as f64) * 1e-3);
    }
    inputs
}

pub(super) fn asin_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        -1.0,
        -0.999_999_999_999,
        -0.75,
        -0.5,
        -0.25,
        -1e-12,
        -1e-6,
        -0.0,
        0.0,
        1e-12,
        1e-6,
        0.25,
        0.5,
        0.75,
        0.999_999_999_999,
        1.0,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for i in -100..=100 {
        let x = (i as f64) / 100.0;
        if (-1.0..=1.0).contains(&x) {
            push_unique(&mut inputs, x);
        }
    }
    inputs
}

pub(super) fn sinh_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        -710.475_860_073_934,
        -700.0,
        -100.0,
        -50.0,
        -20.0,
        -10.0,
        -1.0,
        -0.5,
        -1e-6,
        -1e-12,
        -0.0,
        0.0,
        1e-12,
        1e-6,
        0.5,
        0.839_264_735_768_179_8,
        1.0,
        10.0,
        20.0,
        50.0,
        100.0,
        700.0,
        710.475_860_073_934,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for i in -100..=100 {
        push_unique(&mut inputs, (i as f64) * 0.25);
    }
    inputs
}

pub(super) fn cosh_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        0.0, 1e-12, 1e-6, 0.5, 1.0, 2.0, 10.0, 20.0, 50.0, 100.0, 700.0,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
        push_unique(&mut inputs, -x);
    }
    for i in -100..=100 {
        push_unique(&mut inputs, (i as f64) * 0.25);
    }
    inputs
}

pub(super) fn tanh_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        -50.0, -20.0, -10.0, -3.0, -1.0, -0.5, -1e-6, -1e-12, -0.0, 0.0, 1e-12, 1e-6, 0.5, 1.0,
        3.0, 10.0, 20.0, 50.0,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for i in -100..=100 {
        push_unique(&mut inputs, (i as f64) * 0.1);
    }
    inputs
}

pub(super) fn asinh_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        -1e20, -1e10, -100.0, -10.0, -2.0, -1.0, -1e-6, -1e-12, -0.0, 0.0, 1e-12, 1e-6, 1.0, 2.0,
        10.0, 100.0, 1e10, 1e20,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for i in -100..=100 {
        push_unique(&mut inputs, (i as f64) * 0.1);
    }
    inputs
}

pub(super) fn acosh_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        1.0,
        1.0 + 1e-12,
        1.0 + 1e-6,
        1.125,
        1.111_059_132_586_820_9,
        1.5,
        2.0,
        10.0,
        100.0,
        1e6,
        1e20,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for i in 0..=200 {
        push_unique(&mut inputs, 1.0 + (i as f64) * 0.01);
    }
    inputs
}

pub(super) fn atanh_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        -0.999_999_999_999,
        -0.99,
        -0.9,
        -0.5,
        -1e-6,
        -1e-12,
        -0.0,
        0.0,
        1e-12,
        1e-6,
        0.5,
        0.9,
        0.99,
        0.999_999_999_999,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for i in -99..=99 {
        push_unique(&mut inputs, (i as f64) / 100.0);
    }
    inputs
}

#[cfg(feature = "mpfr")]
pub(super) fn erf_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        -6.0, -3.0, -2.0, -1.0, -0.5, -1e-6, -1e-12, -0.0, 0.0, 1e-12, 1e-6, 0.5, 1.0, 2.0, 3.0,
        6.0,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for i in -60..=60 {
        push_unique(&mut inputs, (i as f64) * 0.1);
    }
    inputs
}

#[cfg(feature = "mpfr")]
pub(super) fn erfc_inputs() -> Vec<f64> {
    erf_inputs()
}

pub(super) fn exp10_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        -308.0, -300.0, -100.0, -10.0, -1.0, -1e-6, 0.0, 1e-6, 1.0, 2.0, 10.0, 100.0, 300.0,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for i in -20..=20 {
        push_unique(&mut inputs, (i as f64) * 0.5);
    }
    inputs
}

#[cfg(feature = "mpfr")]
pub(super) fn gamma_test_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        -10.5, -9.5, -4.5, -3.5, -2.5, -1.5, -0.5, -4.0, -3.0, -2.0, -1.0, -0.0, 0.0, 0.1, 0.5,
        1.0, 1.5, 2.0, 3.0, 10.0, 50.0, 100.0, 170.0,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for i in -20..=20 {
        let base = i as f64;
        push_unique(&mut inputs, base + 0.25);
        push_unique(&mut inputs, base + 0.5);
        push_unique(&mut inputs, base + 0.75);
    }
    inputs
}

pub(super) fn logb_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        f64::MIN_POSITIVE,
        -f64::MIN_POSITIVE,
        f64::from_bits(1),
        -f64::from_bits(1),
        1e-300,
        -1e-300,
        1e-10,
        -1e-10,
        1.0,
        -1.0,
        2.0,
        -2.0,
        1024.0,
        -1024.0,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for i in -100..=100 {
        let x = (i as f64) * 0.25;
        if x != 0.0 {
            push_unique(&mut inputs, x);
        }
    }
    inputs
}

pub(super) fn ilogb_inputs() -> Vec<f64> {
    logb_inputs()
}

pub(super) fn modf_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        0.0,
        -0.0,
        0.5,
        -0.5,
        1.5,
        -1.5,
        10.25,
        -10.25,
        1e20,
        -1e20,
        f64::MIN_POSITIVE,
        -f64::MIN_POSITIVE,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for i in -100..=100 {
        push_unique(&mut inputs, (i as f64) * 0.1);
    }
    inputs
}

pub(super) fn rounding_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        -3.5,
        -2.5,
        -1.5,
        -1.0,
        -0.9,
        -0.5,
        -0.1,
        -0.0,
        0.0,
        0.1,
        0.5,
        0.9,
        1.0,
        1.5,
        2.5,
        3.5,
        1e6,
        -1e6,
        2f64.powi(52),
        -2f64.powi(52),
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for i in -100..=100 {
        push_unique(&mut inputs, (i as f64) * 0.25);
    }
    // The i64 range edges: -2^63 is in range, 2^63 is not.
    let two63 = pow2(63);
    for x in [two63, two63.next_down(), two63.next_up(), pow2(62)] {
        push_unique(&mut inputs, x);
        push_unique(&mut inputs, -x);
    }
    inputs
}

pub(super) fn scaling_inputs() -> Vec<f64> {
    let mut inputs = Vec::new();
    let specials = [
        0.0,
        -0.0,
        f64::MIN_POSITIVE,
        -f64::MIN_POSITIVE,
        1e-300,
        -1e-300,
        1e-10,
        -1e-10,
        1.0,
        -1.0,
        2.0,
        -2.0,
        1024.0,
        -1024.0,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ];
    for &x in &specials {
        push_unique(&mut inputs, x);
    }
    for i in -100..=100 {
        push_unique(&mut inputs, (i as f64) * 0.5);
    }
    inputs
}

pub(super) fn scalbn_inputs() -> Vec<(f64, i32)> {
    vec![
        (1.0, 0),
        (1.0, 1),
        (1.0, -1),
        (1e-300, 10),
        (1e-300, -10),
        (1e300, -10),
        (-2.5, 3),
        (-2.5, -3),
    ]
}

pub(super) fn scalbln_inputs() -> Vec<(f64, i64)> {
    vec![
        (1.0, 0),
        (1.0, 1),
        (1.0, -1),
        (1e-300, 10),
        (1e-300, -10),
        (1e300, -10),
        (-2.5, 3),
        (-2.5, -3),
        (1.0, i64::from(i32::MAX)),
        (1.0, i64::from(i32::MIN)),
    ]
}

pub(super) fn remquo_inputs() -> Vec<(f64, f64)> {
    vec![
        (5.3, 2.0),
        (-5.3, 2.0),
        (5.3, -2.0),
        (-5.3, -2.0),
        (1.0, 0.5),
        (10.0, 3.0),
        (1e-10, 1e-3),
        (1e10, 3.0),
        (-23762.75, 374.0),
        (15.5, 2.0),
        (1e300, 3.0),
        (f64::MAX, f64::from_bits(1)),
        (f64::from_bits(0x000f_ffff_ffff_ffff), f64::from_bits(3)),
        (1.0, f64::INFINITY),
        (-0.0, 1.0),
        (f64::INFINITY, 1.0),
        (1.0, 0.0),
        (f64::NAN, 1.0),
    ]
}

pub(super) fn fma_inputs() -> Vec<(f64, f64, f64)> {
    vec![
        (0.0, 0.0, 0.0),
        (1.0, 2.0, 3.0),
        (-1.0, 2.0, 3.0),
        (1e300, 1e-300, 1.0),
        (1e200, 1e200, f64::NEG_INFINITY),
        (1.2345, 6.789, -3.21),
    ]
}

pub(super) fn fdim_inputs() -> Vec<(f64, f64)> {
    vec![
        (0.0, 0.0),
        (-0.0, 0.0),
        (1.0, 2.0),
        (2.0, 1.0),
        (-1.0, -2.0),
        (5.3, 2.1),
        (-5.3, 2.1),
        (1e20, 3.0),
    ]
}

pub(super) fn fmax_fmin_inputs() -> Vec<(f64, f64)> {
    vec![
        (0.0, -0.0),
        (-0.0, 0.0),
        (1.0, 2.0),
        (-1.0, -2.0),
        (f64::NAN, 1.0),
        (1.0, f64::NAN),
        (f64::NAN, f64::NAN),
    ]
}

pub(super) fn nextafter_inputs() -> Vec<(f64, f64)> {
    vec![
        (0.0, 1.0),
        (0.0, -1.0),
        (-0.0, 1.0),
        (1.0, 2.0),
        (1.0, 0.0),
        (-1.0, -2.0),
        (-1.0, 0.0),
        (1e-300, 0.0),
        (-1e-300, 0.0),
    ]
}

pub(super) fn fmod_inputs() -> Vec<(f64, f64)> {
    vec![
        (0.0, 1.0),
        (-0.0, 1.0),
        (1.0, 0.5),
        (1.5, 0.5),
        (-1.5, 0.5),
        (5.3, 2.1),
        (-5.3, 2.1),
        (1e20, 3.0),
        (1e-10, 1e-12),
        (1e-10, 1e-6),
        (1.0, 1.0),
        (2.0, 3.0),
        (-2.0, 3.0),
    ]
}

pub(super) fn remainder_inputs() -> Vec<(f64, f64)> {
    vec![
        (0.0, 1.0),
        (-0.0, 1.0),
        (1.0, 0.5),
        (1.5, 0.5),
        (-1.5, 0.5),
        (5.3, 2.1),
        (-5.3, 2.1),
        (1e20, 3.0),
        (1e-10, 1e-12),
        (1.0, 1.0),
        (2.0, 3.0),
        (-2.0, 3.0),
    ]
}
