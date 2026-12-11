//! Property-based tests and input strategies.
use super::*;

use proptest::prelude::*;
use proptest::strategy::BoxedStrategy;

const F64_EXP_BIAS: i32 = 1023;
const F64_EXP_MIN: i32 = -1022;
const F64_EXP_MAX: i32 = 1023;
const F64_MANTISSA_MASK: u64 = (1u64 << 52) - 1;
const NEAR_ONE_MAX_POW: u32 = 52;
const TINY_MAX_POW: u32 = 1074;
#[cfg(feature = "mpfr")]
const EXP_UNDERFLOW_TO_ZERO: f64 = -745.133_219_101_941_1;
const LN_TABLE_BITS: u32 = 7;
const LN_TABLE_N: u64 = 1u64 << LN_TABLE_BITS;
const LN_TABLE_OFF: u64 = 0x3fe6_0000_0000_0000u64;
const LN_NEAR_ONE_LO: u64 = 0x3fee_0000_0000_0000u64;
const LN_NEAR_ONE_HI: u64 = 0x3ff1_0900_0000_0000u64;
#[cfg(feature = "mpfr")]
const LN2_DIV_N: f64 = core::f64::consts::LN_2 / 128.0;
const HYPOT_LARGE_VAL: f64 = f64::from_bits(0x5fe0_0000_0000_0000); // 2^511
const HYPOT_TINY_VAL: f64 = f64::from_bits(0x2340_0000_0000_0000); // 2^-459
const HYPOT_EPS: f64 = f64::from_bits(0x3c90_0000_0000_0000); // 2^-54

fn normal_f64_with_exp(min_exp: i32, max_exp: i32) -> BoxedStrategy<f64> {
    let min = min_exp.max(F64_EXP_MIN);
    let max = max_exp.min(F64_EXP_MAX);
    (any::<bool>(), min..=max, any::<u64>())
        .prop_map(|(neg, exp, mant)| {
            let sign = if neg { 1u64 << 63 } else { 0 };
            let exp_bits = ((exp + F64_EXP_BIAS) as u64) << 52;
            let mant_bits = mant & F64_MANTISSA_MASK;
            f64::from_bits(sign | exp_bits | mant_bits)
        })
        .boxed()
}

fn normal_pos_f64_with_exp(min_exp: i32, max_exp: i32) -> BoxedStrategy<f64> {
    let min = min_exp.max(F64_EXP_MIN);
    let max = max_exp.min(F64_EXP_MAX);
    (min..=max, any::<u64>())
        .prop_map(|(exp, mant)| {
            let exp_bits = ((exp + F64_EXP_BIAS) as u64) << 52;
            let mant_bits = mant & F64_MANTISSA_MASK;
            f64::from_bits(exp_bits | mant_bits)
        })
        .boxed()
}

fn subnormal_f64() -> BoxedStrategy<f64> {
    (any::<bool>(), 1u64..(1u64 << 52))
        .prop_map(|(neg, mant)| {
            let sign = if neg { 1u64 << 63 } else { 0 };
            f64::from_bits(sign | mant)
        })
        .boxed()
}

fn subnormal_pos_f64() -> BoxedStrategy<f64> {
    (1u64..(1u64 << 52)).prop_map(f64::from_bits).boxed()
}

// Powers of two 2^-k from bits (2.0.powi(-k) is 0 for k >= 1024), down
// to the smallest subnormal 2^-1074.
fn tiny_positive() -> BoxedStrategy<f64> {
    (1u32..=TINY_MAX_POW)
        .prop_map(|k| pow2(-(k as i32)))
        .boxed()
}

fn tiny_signed() -> BoxedStrategy<f64> {
    (1u32..=TINY_MAX_POW, any::<bool>())
        .prop_map(|(k, neg)| {
            let x = pow2(-(k as i32));
            if neg { -x } else { x }
        })
        .boxed()
}

fn near_one_signed_open() -> BoxedStrategy<f64> {
    (1u32..=NEAR_ONE_MAX_POW, any::<bool>())
        .prop_map(|(k, neg)| {
            let delta = 2.0f64.powi(-(k as i32));
            let x = 1.0 - delta;
            if neg { -x } else { x }
        })
        .boxed()
}

fn near_one_above() -> BoxedStrategy<f64> {
    (1u32..=NEAR_ONE_MAX_POW)
        .prop_map(|k| 1.0 + 2.0f64.powi(-(k as i32)))
        .boxed()
}

fn near_one_both() -> BoxedStrategy<f64> {
    (1u32..=NEAR_ONE_MAX_POW, any::<bool>())
        .prop_map(|(k, up)| {
            let delta = 2.0f64.powi(-(k as i32));
            if up { 1.0 + delta } else { 1.0 - delta }
        })
        .boxed()
}

fn near_minus_one_open() -> BoxedStrategy<f64> {
    (1u32..=NEAR_ONE_MAX_POW)
        .prop_map(|k| -1.0 + 2.0f64.powi(-(k as i32)))
        .boxed()
}

fn ulp_steps_range(
    value: f64,
    range: core::ops::RangeInclusive<u32>,
    toward_positive: bool,
) -> BoxedStrategy<f64> {
    range
        .prop_map(move |steps| {
            let mut v = value;
            for _ in 0..steps {
                v = if toward_positive {
                    v.next_up()
                } else {
                    v.next_down()
                };
            }
            v
        })
        .boxed()
}

fn ulp_steps(value: f64, max_steps: u32, toward_positive: bool) -> BoxedStrategy<f64> {
    ulp_steps_range(value, 0..=max_steps, toward_positive)
}

fn ulp_steps_exclusive(value: f64, max_steps: u32, toward_positive: bool) -> BoxedStrategy<f64> {
    ulp_steps_range(value, 1..=max_steps, toward_positive)
}

fn around(value: f64, max_steps: u32) -> BoxedStrategy<f64> {
    prop_oneof![
        1 => Just(value),
        1 => ulp_steps(value, max_steps, true),
        1 => ulp_steps(value, max_steps, false),
    ]
    .boxed()
}

fn around_signed(value: f64, max_steps: u32) -> BoxedStrategy<f64> {
    prop_oneof![
        1 => around(value, max_steps),
        1 => around(-value, max_steps),
    ]
    .boxed()
}

fn around_signed_below(value: f64, max_steps: u32) -> BoxedStrategy<f64> {
    prop_oneof![
        1 => ulp_steps_exclusive(value, max_steps, false),
        1 => ulp_steps_exclusive(-value, max_steps, true),
    ]
    .boxed()
}

fn clamp_below_sinh_overflow(x: f64) -> f64 {
    if !x.is_finite() || x.abs() >= SINH_OVERFLOW {
        let edge = SINH_OVERFLOW.next_down();
        return if x.is_sign_negative() { -edge } else { edge };
    }
    x
}

fn tiny_signed_below_tiny() -> BoxedStrategy<f64> {
    (29u32..=TINY_MAX_POW, any::<bool>())
        .prop_map(|(k, neg)| {
            let x = pow2(-(k as i32));
            if neg { -x } else { x }
        })
        .boxed()
}

#[cfg(feature = "mpfr")]
fn tagged<S>(label: &'static str, strat: S) -> BoxedStrategy<(S::Value, &'static str)>
where
    S: Strategy + 'static,
{
    strat.prop_map(move |v| (v, label)).boxed()
}

#[cfg(feature = "mpfr")]
fn exp_table_boundary_inputs() -> BoxedStrategy<f64> {
    let m_range = -150_000i32..=150_000i32;
    (m_range, any::<bool>())
        .prop_flat_map(|(m, up)| {
            let base = (m as f64) * LN2_DIV_N;
            ulp_steps(base, 32, up)
        })
        .boxed()
}

fn ln_table_boundary_inputs() -> BoxedStrategy<f64> {
    (0u32..(LN_TABLE_N as u32), -32i32..=32i32)
        .prop_map(|(i, offset)| {
            let base = LN_TABLE_OFF + ((i as u64) << (52 - LN_TABLE_BITS));
            let ix = if offset >= 0 {
                base + (offset as u64)
            } else {
                base - ((-offset) as u64)
            };
            f64::from_bits(ix)
        })
        .boxed()
}

/// Around 1 and the edges of the near-1 window ([NEAR1_LO, NEAR1_HI) in
/// src/math/log.rs) where ln, log2 and log10 switch paths.
fn ln_near_one_boundary_inputs() -> BoxedStrategy<f64> {
    prop_oneof![
        2 => around(f64::from_bits(LN_NEAR_ONE_LO), 256),
        2 => around(f64::from_bits(LN_NEAR_ONE_HI), 256),
        2 => around(1.0, 256),
    ]
    .boxed()
}

fn log_subnormal_boundary_inputs() -> BoxedStrategy<f64> {
    let min_sub = f64::from_bits(1);
    let min_pos = f64::MIN_POSITIVE;
    prop_oneof![
        1 => Just(min_sub),
        1 => Just(min_sub.next_up()),
        1 => Just(min_pos),
        1 => Just(min_pos.next_down()),
    ]
    .boxed()
}

fn pow_near_integer_exponent() -> BoxedStrategy<f64> {
    (-1000i32..=1000i32, 1u32..=NEAR_ONE_MAX_POW, any::<bool>())
        .prop_map(|(n, k, up)| {
            let delta = 2.0f64.powi(-(k as i32));
            let base = n as f64;
            if up { base + delta } else { base - delta }
        })
        .boxed()
}

#[cfg(feature = "mpfr")]
fn pow_exp_boundary_inputs() -> BoxedStrategy<(f64, f64)> {
    let delta = (20u32..=40u32).prop_map(|k| 2.0f64.powi(-(k as i32)));
    let target = prop_oneof![
        1 => (EXP_OVERFLOW * 0.99)..(EXP_OVERFLOW * 1.01),
        1 => (EXP_UNDERFLOW_TO_ZERO * 1.01)..(EXP_UNDERFLOW_TO_ZERO * 0.99),
    ];
    (delta, target, any::<bool>())
        .prop_map(|(d, t, above_one)| {
            let x = if above_one { 1.0 + d } else { 1.0 - d };
            let lx = x.ln();
            let y = if lx == 0.0 { 0.0 } else { t / lx };
            (x, y)
        })
        .boxed()
}

fn atan2_axis_inputs() -> BoxedStrategy<(f64, f64)> {
    prop_oneof![
        3 => (
            prop_oneof![
                2 => tiny_signed(),
                2 => subnormal_f64(),
                1 => Just(0.0),
                1 => Just(-0.0),
            ],
            normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
        ),
        3 => (
            normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
            prop_oneof![
                2 => tiny_signed(),
                2 => subnormal_f64(),
                1 => Just(0.0),
                1 => Just(-0.0),
            ],
        ),
    ]
    .boxed()
}

fn atan2_ratio_stress_inputs() -> BoxedStrategy<(f64, f64)> {
    prop_oneof![
        2 => (normal_f64_with_exp(200, 600), normal_f64_with_exp(-20, 20)),
        2 => (normal_f64_with_exp(-20, 20), normal_f64_with_exp(200, 600)),
    ]
    .boxed()
}

fn hypot_threshold_inputs() -> BoxedStrategy<(f64, f64)> {
    let large_boundary =
        (any::<bool>(), 0u32..=32u32, any::<bool>()).prop_map(|(neg, steps, above)| {
            let mut v = HYPOT_LARGE_VAL;
            for _ in 0..steps {
                v = if above { v.next_up() } else { v.next_down() };
            }
            let v = if neg { -v } else { v };
            let ay = v.abs()
                * HYPOT_EPS
                * if above {
                    1.0 + 2.0f64.powi(-20)
                } else {
                    1.0 - 2.0f64.powi(-20)
                };
            (v, ay.copysign(v))
        });
    let tiny_boundary =
        (any::<bool>(), 0u32..=32u32, any::<bool>()).prop_map(|(neg, steps, above)| {
            let mut v = HYPOT_TINY_VAL;
            for _ in 0..steps {
                v = if above { v.next_up() } else { v.next_down() };
            }
            let v = if neg { -v } else { v };
            let ax = (v.abs() / HYPOT_EPS)
                * if above {
                    1.0 + 2.0f64.powi(-20)
                } else {
                    1.0 - 2.0f64.powi(-20)
                };
            (ax.copysign(v), v)
        });
    let subnormals = (subnormal_f64(), subnormal_f64());
    prop_oneof![
        3 => large_boundary,
        3 => tiny_boundary,
        2 => subnormals,
    ]
    .boxed()
}

fn pow2_exact() -> BoxedStrategy<f64> {
    (F64_EXP_MIN..=F64_EXP_MAX)
        .prop_map(|k| 2.0f64.powi(k))
        .boxed()
}

fn pow2_neighbors() -> BoxedStrategy<f64> {
    (F64_EXP_MIN..=F64_EXP_MAX, 0u32..=8u32, any::<bool>())
        .prop_map(|(k, steps, up)| {
            let mut v = 2.0f64.powi(k);
            for _ in 0..steps {
                v = if up { v.next_up() } else { v.next_down() };
            }
            v
        })
        .boxed()
}

fn pow10_exact() -> BoxedStrategy<f64> {
    (-308i32..=308i32).prop_map(|k| 10.0f64.powi(k)).boxed()
}

fn wide_signed_inputs() -> BoxedStrategy<f64> {
    prop_oneof![
        2 => subnormal_f64(),
        2 => tiny_signed(),
        6 => normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
        1 => Just(0.0),
        1 => Just(-0.0),
    ]
    .boxed()
}

fn range_with_edges(min: f64, max: f64) -> BoxedStrategy<f64> {
    prop_oneof![
        6 => min..max,
        2 => ulp_steps(min, 256, true),
        2 => ulp_steps(max, 256, false),
        2 => tiny_signed(),
        1 => Just(0.0),
        1 => Just(-0.0),
    ]
    .boxed()
}

#[cfg(feature = "mpfr")]
fn ptest_exp_inputs() -> BoxedStrategy<f64> {
    let wide = (EXP_UNDERFLOW_TO_ZERO - 5.0)..(EXP_OVERFLOW + 5.0);
    let mid = -50.0..50.0_f64;
    let boundaries = prop_oneof![
        2 => around(EXP_OVERFLOW, 256),
        2 => around(EXP_UNDERFLOW_TO_ZERO, 256),
    ];
    prop_oneof![
        3 => wide,
        2 => mid,
        2 => tiny_signed(),
        2 => exp_table_boundary_inputs(),
        1 => boundaries,
    ]
    .boxed()
}

fn ptest_exp2_inputs() -> BoxedStrategy<f64> {
    let wide = -1074.0..1024.0_f64;
    let mid = -20.0..20.0_f64;
    prop_oneof![
        4 => wide,
        2 => mid,
        2 => tiny_signed(),
        1 => ulp_steps(-1074.0, 256, true),
        1 => ulp_steps(1024.0, 256, false),
    ]
    .boxed()
}

fn ptest_expm1_inputs() -> BoxedStrategy<f64> {
    let mid = -50.0..50.0_f64;
    let wide = -710.0..710.0_f64;
    prop_oneof![
        4 => mid,
        2 => wide,
        2 => tiny_signed(),
        1 => around(EXP_OVERFLOW, 128),
        1 => ulp_steps(-50.0, 256, true),
        1 => ulp_steps(50.0, 256, false),
    ]
    .boxed()
}

fn ptest_exp10_inputs() -> BoxedStrategy<f64> {
    let wide = -325.0..309.0_f64;
    let mid = -10.0..10.0_f64;
    prop_oneof![
        4 => wide,
        2 => mid,
        2 => tiny_signed(),
        1 => around(-323.607_245_338_779_8, 256),
        1 => ulp_steps(-308.0, 256, true),
        1 => ulp_steps(308.0, 256, false),
    ]
    .boxed()
}

fn ptest_ln_inputs() -> BoxedStrategy<f64> {
    prop_oneof![
        2 => subnormal_pos_f64(),
        2 => log_subnormal_boundary_inputs(),
        3 => tiny_positive(),
        3 => near_one_both(),
        2 => ln_near_one_boundary_inputs(),
        2 => pow2_exact(),
        2 => pow10_exact(),
        2 => ln_table_boundary_inputs(),
        6 => normal_pos_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
    ]
    .boxed()
}

fn ptest_log2_inputs() -> BoxedStrategy<f64> {
    prop_oneof![
        2 => subnormal_pos_f64(),
        2 => log_subnormal_boundary_inputs(),
        3 => tiny_positive(),
        3 => near_one_both(),
        2 => ln_near_one_boundary_inputs(),
        4 => pow2_neighbors(),
        2 => ln_table_boundary_inputs(),
        4 => normal_pos_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
    ]
    .boxed()
}

fn ptest_log10_inputs() -> BoxedStrategy<f64> {
    prop_oneof![
        2 => subnormal_pos_f64(),
        2 => log_subnormal_boundary_inputs(),
        3 => tiny_positive(),
        3 => near_one_both(),
        3 => ln_near_one_boundary_inputs(),
        3 => pow10_exact(),
        2 => ln_table_boundary_inputs(),
        4 => normal_pos_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
    ]
    .boxed()
}

fn ptest_log1p_inputs() -> BoxedStrategy<f64> {
    let mid = -0.9..0.9_f64;
    prop_oneof![
        4 => mid,
        2 => near_minus_one_open(),
        2 => tiny_signed(),
        2 => normal_pos_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
        1 => ulp_steps(-1.0, 256, true),
    ]
    .boxed()
}

fn ptest_trig_inputs() -> BoxedStrategy<f64> {
    let mid = -1.0e6..1.0e6_f64;
    let large = -1.0e20..1.0e20_f64;
    let huge = normal_f64_with_exp(65, F64_EXP_MAX);
    let near_half_pi = (
        -1_000_000i32..=1_000_000i32,
        1u32..=NEAR_ONE_MAX_POW,
        any::<bool>(),
    )
        .prop_map(|(k, p, sign)| {
            let delta = 2.0f64.powi(-(p as i32));
            let base = (k as f64) * (PI / 2.0);
            if sign { base + delta } else { base - delta }
        });
    prop_oneof![
        4 => mid,
        2 => large,
        2 => huge,
        2 => near_half_pi,
        1 => tiny_signed(),
        1 => Just(0.0),
    ]
    .boxed()
}

fn ptest_tan_inputs() -> BoxedStrategy<f64> {
    let mid = -1.0e6..1.0e6_f64;
    let large = -1.0e20..1.0e20_f64;
    let huge = normal_f64_with_exp(65, F64_EXP_MAX);
    let near_singular = (
        -300_000i32..=300_000i32,
        1u32..=NEAR_ONE_MAX_POW,
        any::<bool>(),
    )
        .prop_map(|(k, p, sign)| {
            let delta = 2.0f64.powi(-(p as i32));
            let base = (k as f64) * PI + FRAC_PI_2;
            if sign { base + delta } else { base - delta }
        });
    prop_oneof![
        4 => mid,
        2 => large,
        2 => huge,
        2 => near_singular,
        2 => tiny_signed(),
        1 => ulp_steps(-1.0e6, 256, true),
        1 => ulp_steps(1.0e6, 256, false),
    ]
    .boxed()
}

fn ptest_atan_inputs() -> BoxedStrategy<f64> {
    prop_oneof![
        5 => -1.0e6..1.0e6_f64,
        2 => tiny_signed(),
        2 => normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
        1 => ulp_steps(-1.0e6, 256, true),
        1 => ulp_steps(1.0e6, 256, false),
    ]
    .boxed()
}

fn unit_inputs() -> BoxedStrategy<f64> {
    prop_oneof![
        4 => -1.0..1.0_f64,
        2 => near_one_signed_open(),
        2 => tiny_signed(),
        1 => Just(1.0),
        1 => Just(-1.0),
    ]
    .boxed()
}

fn ptest_atan2_inputs() -> BoxedStrategy<(f64, f64)> {
    let mid = (-1.0e6..1.0e6_f64, -1.0e6..1.0e6_f64);
    let axes = prop_oneof![
        1 => (tiny_signed(), Just(0.0)),
        1 => (Just(0.0), tiny_signed()),
        1 => (tiny_signed(), tiny_signed()),
    ];
    let wide = (
        normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
        normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
    );
    let specials = proptest::sample::select(vec![
        (0.0, 0.0),
        (-0.0, 0.0),
        (0.0, -0.0),
        (-0.0, -0.0),
        (f64::INFINITY, 1.0),
        (f64::NEG_INFINITY, 1.0),
        (1.0, f64::INFINITY),
        (1.0, f64::NEG_INFINITY),
        (f64::INFINITY, f64::INFINITY),
        (f64::INFINITY, f64::NEG_INFINITY),
        (f64::NEG_INFINITY, f64::INFINITY),
        (f64::NEG_INFINITY, f64::NEG_INFINITY),
    ]);
    prop_oneof![
        4 => mid,
        2 => axes,
        2 => wide,
        2 => atan2_axis_inputs(),
        1 => atan2_ratio_stress_inputs(),
        1 => specials,
    ]
    .boxed()
}

fn hypot_arg_inputs() -> BoxedStrategy<f64> {
    prop_oneof![
        4 => -1.0e200..1.0e200_f64,
        2 => tiny_signed(),
        2 => normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
        1 => Just(0.0),
        1 => Just(-0.0),
    ]
    .boxed()
}

fn ptest_hypot_inputs() -> BoxedStrategy<(f64, f64)> {
    prop_oneof![
        4 => (hypot_arg_inputs(), hypot_arg_inputs()),
        2 => hypot_threshold_inputs(),
    ]
    .boxed()
}

fn ptest_roundtrip_pos_inputs() -> BoxedStrategy<f64> {
    prop_oneof![
        4 => normal_pos_f64_with_exp(-1, 1),
        2 => near_one_both(),
    ]
    .boxed()
}

fn ptest_roundtrip_exp_inputs() -> BoxedStrategy<f64> {
    let neg = -1.0..-ROUNDTRIP_EXP_MIN_ABS;
    let pos = ROUNDTRIP_EXP_MIN_ABS..1.0_f64;
    prop_oneof![
        4 => neg,
        4 => pos,
        1 => around(-1.0, 256),
        1 => Just(-ROUNDTRIP_EXP_MIN_ABS),
        1 => ulp_steps_exclusive(-ROUNDTRIP_EXP_MIN_ABS, 256, false),
        1 => Just(ROUNDTRIP_EXP_MIN_ABS),
        1 => ulp_steps_exclusive(ROUNDTRIP_EXP_MIN_ABS, 256, true),
        1 => around(1.0, 256),
    ]
    .boxed()
}

fn ptest_hypot_similar_inputs() -> BoxedStrategy<(f64, f64)> {
    (
        normal_pos_f64_with_exp(-100, 100),
        0.5..2.0_f64,
        any::<bool>(),
        any::<bool>(),
    )
        .prop_map(|(base, ratio, neg_x, neg_y)| {
            let x = if neg_x { -base } else { base };
            let y = if neg_y { -(base * ratio) } else { base * ratio };
            (x, y)
        })
        .boxed()
}

fn ptest_sinh_inputs() -> BoxedStrategy<f64> {
    let mid = range_with_edges(-100.0, 100.0);
    let thresholds = prop_oneof![
        2 => around_signed(3.725_290_298_461_914e-09, 256),
        2 => around_signed(0.5, 256),
        2 => around_signed(1.0, 256),
        2 => around_signed(22.0, 256),
        2 => around_signed(EXP_OVERFLOW, 256),
        2 => around_signed(SINH_OVERFLOW, 256),
    ];
    let tiny = prop_oneof![
        2 => tiny_signed(),
        2 => subnormal_f64(),
        1 => Just(0.0),
        1 => Just(-0.0),
    ];
    let wide = prop_oneof![
        2 => normal_f64_with_exp(-20, 20),
        1 => normal_f64_with_exp(21, 200),
    ];
    prop_oneof![
        4 => mid,
        4 => thresholds,
        2 => tiny,
        1 => wide,
    ]
    .boxed()
}

fn ptest_sinh_nonneg_inputs() -> BoxedStrategy<f64> {
    let mid = range_with_edges(0.0, 100.0);
    let thresholds = prop_oneof![
        2 => around(3.725_290_298_461_914e-09, 256),
        2 => around(0.5, 256),
        2 => around(1.0, 256),
        2 => around(22.0, 256),
        2 => around(EXP_OVERFLOW, 256),
        2 => around_signed_below(SINH_OVERFLOW, 256),
    ];
    let tiny = prop_oneof![
        2 => tiny_positive(),
        2 => subnormal_pos_f64(),
        1 => Just(0.0),
    ];
    let wide = prop_oneof![
        2 => normal_pos_f64_with_exp(-20, 9),
        1 => normal_pos_f64_with_exp(10, 10),
    ];
    prop_oneof![
        4 => mid,
        4 => thresholds,
        2 => tiny,
        1 => wide,
    ]
    .boxed()
}

fn ptest_sinh_below_overflow_inputs() -> BoxedStrategy<f64> {
    let mid = range_with_edges(-100.0, 100.0);
    let thresholds = prop_oneof![
        2 => around_signed(3.725_290_298_461_914e-09, 256),
        2 => around_signed(0.5, 256),
        2 => around_signed(1.0, 256),
        2 => around_signed(22.0, 256),
        2 => around_signed(EXP_OVERFLOW, 256),
        2 => around_signed_below(SINH_OVERFLOW, 512),
    ];
    let tiny = prop_oneof![
        2 => tiny_signed(),
        2 => subnormal_f64(),
        1 => Just(0.0),
        1 => Just(-0.0),
    ];
    let wide = (any::<bool>(), normal_pos_f64_with_exp(-20, 9))
        .prop_map(|(neg, val)| if neg { -val } else { val })
        .boxed();
    prop_oneof![
        4 => mid,
        4 => thresholds,
        2 => tiny,
        1 => wide,
    ]
    .prop_map(clamp_below_sinh_overflow)
    .boxed()
}
fn ptest_cosh_inputs() -> BoxedStrategy<f64> {
    prop_oneof![
        4 => range_with_edges(-100.0, 100.0),
        2 => range_with_edges(-711.0, 711.0),
        2 => around_signed(SINH_OVERFLOW, 256),
        1 => tiny_signed(),
    ]
    .boxed()
}

fn ptest_tanh_inputs() -> BoxedStrategy<f64> {
    prop_oneof![
        4 => range_with_edges(-20.0, 20.0),
        2 => normal_f64_with_exp(-55, -13),
        2 => range_with_edges(-0.25, 0.25),
        1 => tiny_signed(),
    ]
    .boxed()
}

fn ptest_pow_inputs() -> BoxedStrategy<(f64, f64)> {
    let base = prop_oneof![
        4 => -10.0..10.0_f64,
        2 => normal_f64_with_exp(-200, 200),
        2 => tiny_signed(),
        2 => near_one_signed_open(),
        1 => subnormal_f64(),
        1 => Just(-1.0),
        1 => Just(1.0),
        1 => Just(0.0),
    ];
    let exp = prop_oneof![
        3 => -10.0..10.0_f64,
        2 => (-1000i32..=1000i32).prop_map(|k| k as f64),
        2 => pow_near_integer_exponent(),
        1 => (-10i32..=10i32).prop_map(|k| k as f64 + 0.5),
        1 => tiny_signed(),
    ];
    (base, exp).boxed()
}

#[cfg(feature = "mpfr")]
fn ptest_sinh_threshold_inputs() -> BoxedStrategy<(f64, &'static str)> {
    prop_oneof![
        2 => tagged("tiny", around_signed(3.725_290_298_461_914e-09, 512)),
        2 => tagged("half", around_signed(0.5, 512)),
        2 => tagged("one", around_signed(1.0, 512)),
        2 => tagged("small", around_signed(22.0, 512)),
        2 => tagged("exp_hi", around_signed(EXP_OVERFLOW, 512)),
        2 => tagged("sinh_overflow", around_signed(SINH_OVERFLOW, 512)),
    ]
    .boxed()
}

#[cfg(feature = "mpfr")]
fn ptest_exp_threshold_inputs() -> BoxedStrategy<(f64, &'static str)> {
    prop_oneof![
        3 => tagged("table_boundary", exp_table_boundary_inputs()),
        2 => tagged("overflow", around(EXP_OVERFLOW, 512)),
        2 => tagged("underflow", around(EXP_UNDERFLOW_TO_ZERO, 512)),
        1 => tagged("tiny", tiny_signed()),
    ]
    .boxed()
}

#[cfg(feature = "mpfr")]
fn ptest_ln_threshold_inputs() -> BoxedStrategy<(f64, &'static str)> {
    prop_oneof![
        3 => tagged("table_boundary", ln_table_boundary_inputs()),
        2 => tagged("near_one", ln_near_one_boundary_inputs()),
        2 => tagged("pow2_neighbors", pow2_neighbors()),
        1 => tagged("subnormal_boundary", log_subnormal_boundary_inputs()),
    ]
    .boxed()
}

#[cfg(feature = "mpfr")]
fn ptest_log10_threshold_inputs() -> BoxedStrategy<(f64, &'static str)> {
    prop_oneof![
        3 => tagged("near_one", ln_near_one_boundary_inputs()),
        2 => tagged("k_branch", normal_pos_f64_with_exp(-1, 0)),
        2 => tagged("subnormal_boundary", log_subnormal_boundary_inputs()),
        1 => tagged("table_boundary", ln_table_boundary_inputs()),
    ]
    .boxed()
}

#[cfg(feature = "mpfr")]
fn ptest_pow_threshold_inputs() -> BoxedStrategy<((f64, f64), &'static str)> {
    let neg_base_int = (-10.0..-0.0_f64, (-100i32..=100i32).prop_map(|k| k as f64));
    let near_one_base = prop_oneof![
        2 => near_one_both(),
        2 => 0.5..2.0_f64,
        1 => tiny_positive(),
    ];
    prop_oneof![
        3 => tagged("near_integer_exp", (near_one_base, pow_near_integer_exponent())),
        2 => tagged("neg_base_int", neg_base_int),
        2 => tagged("exp_boundary", pow_exp_boundary_inputs()),
    ]
    .boxed()
}

#[cfg(feature = "mpfr")]
fn ptest_atan2_threshold_inputs() -> BoxedStrategy<((f64, f64), &'static str)> {
    let specials = proptest::sample::select(vec![
        (0.0, 0.0),
        (-0.0, 0.0),
        (0.0, -0.0),
        (-0.0, -0.0),
        (f64::INFINITY, 1.0),
        (f64::NEG_INFINITY, 1.0),
        (1.0, f64::INFINITY),
        (1.0, f64::NEG_INFINITY),
        (f64::INFINITY, f64::INFINITY),
        (f64::INFINITY, f64::NEG_INFINITY),
        (f64::NEG_INFINITY, f64::INFINITY),
        (f64::NEG_INFINITY, f64::NEG_INFINITY),
    ]);
    prop_oneof![
        3 => tagged("axis", atan2_axis_inputs()),
        2 => tagged("ratio_stress", atan2_ratio_stress_inputs()),
        1 => tagged("specials", specials),
    ]
    .boxed()
}

#[cfg(feature = "mpfr")]
fn ptest_hypot_threshold_inputs() -> BoxedStrategy<((f64, f64), &'static str)> {
    let mixed = (subnormal_f64(), normal_f64_with_exp(-20, 20));
    prop_oneof![
        3 => tagged("thresholds", hypot_threshold_inputs()),
        1 => tagged("mixed_subnormal", mixed),
    ]
    .boxed()
}

fn ptest_sqrt_inputs() -> BoxedStrategy<f64> {
    prop_oneof![
        4 => normal_pos_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
        2 => subnormal_pos_f64(),
        2 => range_with_edges(0.0, 1.0e6),
        1 => range_with_edges(-1.0e6, 0.0),
    ]
    .boxed()
}

fn ptest_cbrt_inputs() -> BoxedStrategy<f64> {
    prop_oneof![
        4 => normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
        2 => subnormal_f64(),
        2 => range_with_edges(-1.0e6, 1.0e6),
        1 => range_with_edges(-1.0e300, 1.0e300),
    ]
    .boxed()
}

fn nonzero_divisor_inputs() -> BoxedStrategy<f64> {
    prop_oneof![
        4 => 1.0e-6..1.0e6_f64,
        4 => -1.0e6..-1.0e-6_f64,
        2 => tiny_signed(),
        2 => subnormal_f64(),
        2 => normal_f64_with_exp(-20, 20),
        2 => normal_f64_with_exp(-500, 500),
    ]
    .boxed()
}

fn ptest_rem_inputs() -> BoxedStrategy<(f64, f64)> {
    let x = prop_oneof![
        4 => range_with_edges(-1.0e6, 1.0e6),
        2 => normal_f64_with_exp(-500, 500),
        1 => subnormal_f64(),
    ];
    (x, nonzero_divisor_inputs()).boxed()
}

fn ptest_asinh_inputs() -> BoxedStrategy<f64> {
    prop_oneof![
        4 => -1.0e20..1.0e20_f64,
        2 => tiny_signed(),
        2 => normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
        1 => ulp_steps(-1.0e20, 256, true),
        1 => ulp_steps(1.0e20, 256, false),
    ]
    .boxed()
}

fn ptest_acosh_inputs() -> BoxedStrategy<f64> {
    prop_oneof![
        4 => 1.0..1.0e20_f64,
        2 => near_one_above(),
        2 => normal_pos_f64_with_exp(0, F64_EXP_MAX),
        1 => Just(1.0),
        1 => ulp_steps(1.0, 256, true),
    ]
    .boxed()
}

fn ptest_atanh_inputs() -> BoxedStrategy<f64> {
    let mid = -0.999_999..0.999_999_f64;
    prop_oneof![
        5 => mid,
        3 => near_one_signed_open(),
        2 => tiny_signed(),
        1 => Just(0.0),
    ]
    .boxed()
}

#[cfg(feature = "mpfr")]
fn ptest_erf_inputs() -> BoxedStrategy<f64> {
    prop_oneof![
        5 => range_with_edges(-6.0, 6.0),
        2 => range_with_edges(6.0, 28.0),
        1 => subnormal_f64(),
    ]
    .boxed()
}

#[cfg(feature = "mpfr")]
fn gamma_inputs() -> BoxedStrategy<f64> {
    let pos = f64::MIN_POSITIVE..20.0_f64;
    let tails = -184.0..172.0_f64;
    let offset_int = |range: core::ops::RangeInclusive<i32>| {
        (range, 1u32..=NEAR_ONE_MAX_POW, any::<bool>()).prop_map(|(n, k, sign)| {
            let delta = 2.0f64.powi(-(k as i32));
            let base = n as f64;
            let mut x = if sign { base + delta } else { base - delta };
            if x <= 0.0 && x == x.trunc() {
                x = nextafter_reference(x, f64::INFINITY);
            }
            x
        })
    };
    let neg_non_int = offset_int(-184..=-1);
    let near_int = offset_int(-20..=20);
    prop_oneof![
        4 => pos,
        2 => tails,
        3 => neg_non_int,
        2 => near_int,
        1 => near_one_both(),
        1 => tiny_signed(),
    ]
    .boxed()
}

fn ptest_logb_inputs() -> BoxedStrategy<f64> {
    prop_oneof![
        2 => tiny_signed(),
        2 => subnormal_f64(),
        4 => normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX),
        1 => Just(f64::MIN_POSITIVE),
        1 => Just(-f64::MIN_POSITIVE),
    ]
    .boxed()
}

fn ptest_rounding_inputs() -> BoxedStrategy<f64> {
    let mid = -1.0e6..1.0e6_f64;
    let near_int = (
        -1_000_000i64..=1_000_000i64,
        1u32..=NEAR_ONE_MAX_POW,
        any::<bool>(),
    )
        .prop_map(|(n, k, sign)| {
            let delta = 2.0f64.powi(-(k as i32));
            let base = n as f64;
            if sign { base + delta } else { base - delta }
        });
    let half_int = (
        -1_000_000i64..=1_000_000i64,
        1u32..=NEAR_ONE_MAX_POW,
        any::<bool>(),
    )
        .prop_map(|(n, k, sign)| {
            let delta = 2.0f64.powi(-(k as i32));
            let base = n as f64 + 0.5;
            if sign { base + delta } else { base - delta }
        });
    prop_oneof![
        4 => mid,
        2 => near_int,
        2 => half_int,
        1 => tiny_signed(),
        1 => normal_f64_with_exp(20, F64_EXP_MAX),
    ]
    .boxed()
}

fn ptest_fma_inputs() -> BoxedStrategy<(f64, f64, f64)> {
    let mid = (-1.0e3..1.0e3_f64, -1.0e3..1.0e3_f64, -1.0e3..1.0e3_f64);
    let tiny = (tiny_signed(), tiny_signed(), tiny_signed());
    let subnormals = (
        subnormal_f64(),
        normal_f64_with_exp(-20, 20),
        subnormal_f64(),
    );
    let mismatched = (
        normal_f64_with_exp(-400, 400),
        normal_f64_with_exp(-400, 400),
        normal_f64_with_exp(-800, 800),
    );
    // Product overflows 2^1024 while z cancels it back into normal range.
    let huge_cancel = (
        1.0_f64..1.414_f64,
        1.0_f64..1.414_f64,
        any::<bool>(),
        any::<bool>(),
    )
        .prop_map(|(a, b, neg_x, neg_y)| {
            let scale = pow2(512);
            let x = if neg_x { -(a * scale) } else { a * scale };
            let y = if neg_y { -(b * scale) } else { b * scale };
            let z = if neg_x == neg_y { -f64::MAX } else { f64::MAX };
            (x, y, z)
        });
    let cancellation = (
        -1.0e3..1.0e3_f64,
        -1.0e3..1.0e3_f64,
        1u32..=NEAR_ONE_MAX_POW,
        any::<bool>(),
    )
        .prop_map(|(x, y, k, sign)| {
            let delta = 2.0f64.powi(-(k as i32));
            let z = -(x * y) + if sign { delta } else { -delta };
            (x, y, z)
        });
    prop_oneof![
        4 => mid,
        2 => tiny,
        2 => subnormals,
        2 => mismatched,
        1 => huge_cancel,
        2 => cancellation,
    ]
    .boxed()
}

fn frexp_inputs() -> BoxedStrategy<f64> {
    wide_signed_inputs()
}

fn scalbn_x_inputs() -> BoxedStrategy<f64> {
    wide_signed_inputs()
}

fn scalbn_n_inputs() -> BoxedStrategy<i32> {
    prop_oneof![
        4 => -3000i32..3000i32,
        2 => -10i32..10i32,
        1 => Just(0i32),
        1 => Just(i32::MAX),
        1 => Just(i32::MIN),
    ]
    .boxed()
}

fn scalbln_n_inputs() -> BoxedStrategy<i64> {
    prop_oneof![
        4 => -3000i64..3000i64,
        2 => -10i64..10i64,
        1 => Just(0i64),
        1 => Just(i64::MAX),
        1 => Just(i64::MIN),
    ]
    .boxed()
}

fn ptest_fdim_inputs() -> BoxedStrategy<(f64, f64)> {
    (
        range_with_edges(-1.0e6, 1.0e6),
        range_with_edges(-1.0e6, 1.0e6),
    )
        .boxed()
}

fn ptest_nextafter_inputs() -> BoxedStrategy<(f64, f64)> {
    prop_oneof![
        4 => (wide_signed_inputs(), wide_signed_inputs()),
        2 => (tiny_signed(), Just(0.0)),
        2 => (Just(0.0), tiny_signed()),
        1 => (subnormal_f64(), subnormal_f64()),
        1 => (normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX), normal_f64_with_exp(F64_EXP_MIN, F64_EXP_MAX)),
    ]
    .boxed()
}
proptest! {
    #[test]
    fn ptest_exp_special(x in proptest::sample::select(exp_special_inputs())) {
        let actual = fastmaths::exp(x);
        assert_ulp_eq_exp(actual, x, PROPTEST_ULP_TOL, &format!("exp special({x})"));
    }

    #[cfg(feature = "mpfr")]
    #[test]
    fn ptest_exp(x in ptest_exp_inputs()) {
        let actual = fastmaths::exp(x);
        assert_ulp_eq_exp(actual, x, PROPTEST_ULP_TOL, &format!("exp({x})"));
    }

    #[cfg(feature = "mpfr")]
    #[test]
    fn ptest_exp_thresholds((x, bucket) in ptest_exp_threshold_inputs()) {
        let actual = fastmaths::exp(x);
        assert_ulp_eq_exp(actual, x, PROPTEST_ULP_TOL, &format_case("exp", x, bucket));
    }

    #[test]
    fn ptest_exp_ln_roundtrip(x in ptest_roundtrip_pos_inputs()) {
        prop_assume!(x.is_finite() && x > 0.0);
        let y = fastmaths::ln(x);
        prop_assume!(y.is_finite());
        prop_assume!(y.abs() <= 20.0);
        let r = fastmaths::exp(y);
        prop_assume!(r.is_normal());
        assert_ulp_eq(r, x, COMPOSED_ULP_TOL, &format_case("exp_ln_roundtrip", x, "compose"));
    }

    #[test]
    fn ptest_ln_exp_roundtrip(x in ptest_roundtrip_exp_inputs()) {
        prop_assume!(x.is_finite());
        prop_assume!(x.abs() >= ROUNDTRIP_EXP_MIN_ABS);
        prop_assume!(x.abs() <= 20.0);
        let y = fastmaths::exp(x);
        prop_assume!(y.is_normal());
        let r = fastmaths::ln(y);
        assert_ulp_eq(r, x, COMPOSED_ULP_TOL, &format_case("ln_exp_roundtrip", x, "compose"));
    }

    #[test]
    fn ptest_ln(x in ptest_ln_inputs()) {
        if x.is_finite() && x > 0.0 {
            let actual = fastmaths::ln(x);
            let expected = ln_reference(x);
            assert_ulp_eq(
                actual,
                expected,
                PROPTEST_ULP_TOL,
                &format!("ln({x})"),
            );
        }
    }

    #[cfg(feature = "mpfr")]
    #[test]
    fn ptest_ln_thresholds((x, bucket) in ptest_ln_threshold_inputs()) {
        if x.is_finite() && x > 0.0 {
            let actual = fastmaths::ln(x);
            let expected = ln_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format_case("ln", x, bucket));
        }
    }

    #[test]
    fn ptest_sin(x in ptest_trig_inputs()) {
        let actual = fastmaths::sin(x);
        let expected = sin_reference(x);
        assert_ulp_eq(
            actual,
            expected,
            PROPTEST_ULP_TOL,
            &format!("sin({x})"),
        );
    }

    #[test]
    fn ptest_cos(x in ptest_trig_inputs()) {
        let actual = fastmaths::cos(x);
        let expected = cos_reference(x);
        assert_ulp_eq(
            actual,
            expected,
            PROPTEST_ULP_TOL,
            &format!("cos({x})"),
        );
    }

    #[test]
    fn ptest_sincos(x in ptest_trig_inputs()) {
        let (s_actual, c_actual) = fastmaths::sincos(x);
        assert_ulp_eq(
            s_actual,
            sin_reference(x),
            PROPTEST_ULP_TOL,
            &format!("sincos sin({x})"),
        );
        assert_ulp_eq(
            c_actual,
            cos_reference(x),
            PROPTEST_ULP_TOL,
            &format!("sincos cos({x})"),
        );
    }

    #[test]
    fn ptest_exp2(x in ptest_exp2_inputs()) {
        let actual = fastmaths::exp2(x);
        let expected = exp2_reference(x);
        assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("exp2({x})"));
    }

    #[test]
    fn ptest_expm1(x in ptest_expm1_inputs()) {
        let actual = fastmaths::expm1(x);
        let expected = expm1_reference(x);
        assert_ulp_eq(
            actual,
            expected,
            PROPTEST_ULP_TOL,
            &format!("expm1({x})"),
        );
    }

    #[test]
    fn ptest_log2(x in ptest_log2_inputs()) {
        if x.is_finite() && x > 0.0 {
            let actual = fastmaths::log2(x);
            let expected = log2_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("log2({x})"));
        }
    }

    #[test]
    fn ptest_log2_roundtrip(x in ptest_roundtrip_pos_inputs()) {
        prop_assume!(x.is_finite() && x > 0.0);
        let y = fastmaths::log2(x);
        prop_assume!(y.is_finite());
        let r = fastmaths::exp2(y);
        prop_assume!(r.is_normal());
        assert_ulp_eq(r, x, COMPOSED_ULP_TOL, &format_case("exp2_log2_roundtrip", x, "compose"));
    }

    #[test]
    fn ptest_log10(x in ptest_log10_inputs()) {
        if x.is_finite() && x > 0.0 {
            let actual = fastmaths::log10(x);
            let expected = log10_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("log10({x})"));
        }
    }

    #[cfg(feature = "mpfr")]
    #[test]
    fn ptest_log10_thresholds((x, bucket) in ptest_log10_threshold_inputs()) {
        if x.is_finite() && x > 0.0 {
            let actual = fastmaths::log10(x);
            let expected = log10_reference(x);
            assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format_case("log10", x, bucket));
        }
    }

    #[test]
    fn ptest_log1p(x in ptest_log1p_inputs()) {
        let actual = fastmaths::log1p(x);
        let expected = log1p_reference(x);
        assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("log1p({x})"));
    }

    #[test]
    fn ptest_tan(x in ptest_tan_inputs()) {
        let actual = fastmaths::tan(x);
        let expected = tan_reference(x);
        assert_ulp_eq(
            actual,
            expected,
            TAN_ULP_TOL,
            &format!("tan({x})"),
        );
    }

    #[test]
    fn ptest_atan(x in ptest_atan_inputs()) {
        let actual = fastmaths::atan(x);
        let expected = atan_reference(x);
        assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("atan({x})"));
    }

    #[test]
    fn ptest_asin(x in unit_inputs()) {
        let actual = fastmaths::asin(x);
        let expected = asin_reference(x);
        assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("asin({x})"));
    }

    #[test]
    fn ptest_acos(x in unit_inputs()) {
        let actual = fastmaths::acos(x);
        let expected = acos_reference(x);
        assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("acos({x})"));
    }

    #[test]
    fn ptest_atan2((y, x) in ptest_atan2_inputs()) {
        let actual = fastmaths::atan2(y, x);
        let expected = atan2_reference(y, x);
        assert_ulp_eq(
            actual,
            expected,
            PROPTEST_ULP_TOL,
            &format_case2("atan2", y, x, "proptest"),
        );
    }

    #[cfg(feature = "mpfr")]
    #[test]
    fn ptest_atan2_thresholds(((y, x), bucket) in ptest_atan2_threshold_inputs()) {
        let actual = fastmaths::atan2(y, x);
        let expected = atan2_reference(y, x);
        assert_ulp_eq(
            actual,
            expected,
            PROPTEST_ULP_TOL,
            &format_case2("atan2", y, x, bucket),
        );
    }

    #[test]
    fn ptest_hypot((x, y) in ptest_hypot_inputs()) {
        let actual = fastmaths::hypot(x, y);
        let expected = hypot_reference(x, y);
        assert_ulp_eq(
            actual,
            expected,
            PROPTEST_ULP_TOL,
            &format_case2("hypot", x, y, "proptest"),
        );
    }

    #[cfg(feature = "mpfr")]
    #[test]
    fn ptest_hypot_thresholds(((x, y), bucket) in ptest_hypot_threshold_inputs()) {
        let actual = fastmaths::hypot(x, y);
        let expected = hypot_reference(x, y);
        assert_ulp_eq(
            actual,
            expected,
            PROPTEST_ULP_TOL,
            &format_case2("hypot", x, y, bucket),
        );
    }

    #[test]
    fn ptest_hypot_sqrt_identity((x, y) in ptest_hypot_similar_inputs()) {
        prop_assume!(x.is_finite() && y.is_finite());
        prop_assume!(x.abs() <= 1.0e150 && y.abs() <= 1.0e150);
        let sum = x * x + y * y;
        prop_assume!(sum.is_finite());
        let expected = fastmaths::sqrt(sum);
        let actual = fastmaths::hypot(x, y);
        assert_ulp_eq(
            actual,
            expected,
            COMPOSED_ULP_TOL,
            &format_case2("hypot_sqrt", x, y, "compose"),
        );
    }

    #[test]
    fn ptest_hypot_scaling_identity((x, y) in ptest_hypot_similar_inputs(), k in -10i32..=10i32) {
        prop_assume!(x.is_finite() && y.is_finite());
        let sx = fastmaths::scalbn(x, k);
        let sy = fastmaths::scalbn(y, k);
        prop_assume!(sx.is_finite() && sy.is_finite());
        let actual = fastmaths::hypot(sx, sy);
        let base = fastmaths::hypot(x, y);
        let expected = fastmaths::scalbn(base, k);
        prop_assume!(actual.is_finite() && expected.is_finite());
        assert_ulp_eq(
            actual,
            expected,
            COMPOSED_ULP_TOL,
            &format_case2("hypot_scaling", sx, sy, "compose"),
        );
    }

    #[test]
    fn ptest_sinh(x in ptest_sinh_inputs()) {
        let actual = fastmaths::sinh(x);
        let expected = sinh_reference(x);
        assert_ulp_eq(
            actual,
            expected,
            PROPTEST_ULP_TOL,
            &format_case("sinh", x, "proptest"),
        );
    }

    #[cfg(feature = "mpfr")]
    #[test]
    fn ptest_sinh_thresholds((x, bucket) in ptest_sinh_threshold_inputs()) {
        let actual = fastmaths::sinh(x);
        let expected = sinh_reference(x);
        assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format_case("sinh", x, bucket));
    }

    #[test]
    fn ptest_sinh_odd_symmetry(x in ptest_sinh_inputs()) {
        prop_assume!(x.is_finite());
        let a = fastmaths::sinh(x);
        let b = fastmaths::sinh(-x);
        prop_assume!(!a.is_nan() && !b.is_nan());
        assert_eq!(
            b.to_bits(),
            (-a).to_bits(),
            "{}",
            format_case("sinh_odd", x, "property")
        );
    }

    #[test]
    fn ptest_sinh_monotonic_nonneg(x in ptest_sinh_nonneg_inputs()) {
        let x2 = x.next_up();
        prop_assume!(x2.is_finite());
        let s1 = fastmaths::sinh(x);
        let s2 = fastmaths::sinh(x2);
        prop_assume!(!s1.is_nan() && !s2.is_nan());
        assert!(
            s2 >= s1,
            "{}",
            format_case("sinh_monotonic", x, "property")
        );
    }

    #[test]
    fn ptest_sinh_no_premature_overflow(x in ptest_sinh_below_overflow_inputs()) {
        let s = fastmaths::sinh(x);
        assert!(
            s.is_finite(),
            "{}",
            format_case("sinh_no_overflow", x, "property")
        );
    }

    #[test]
    fn ptest_sinh_tiny_exact(x in tiny_signed_below_tiny()) {
        let s = fastmaths::sinh(x);
        assert_eq!(
            s.to_bits(),
            x.to_bits(),
            "{}",
            format_case("sinh_tiny_exact", x, "property")
        );
    }

    #[test]
    fn ptest_cosh(x in ptest_cosh_inputs()) {
        let actual = fastmaths::cosh(x);
        let expected = cosh_reference(x);
        assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("cosh({x})"));
    }

    #[test]
    fn ptest_tanh(x in ptest_tanh_inputs()) {
        let actual = fastmaths::tanh(x);
        let expected = tanh_reference(x);
        assert_ulp_eq(actual, expected, TANH_ULP_TOL, &format!("tanh({x})"));
    }

    #[test]
    fn ptest_pow((x, y) in ptest_pow_inputs()) {
        let actual = fastmaths::pow(x, y);
        let expected = pow_reference(x, y);
        assert_ulp_eq(
            actual,
            expected,
            PROPTEST_ULP_TOL,
            &format_case2("pow", x, y, "proptest"),
        );
    }

    #[cfg(feature = "mpfr")]
    #[test]
    fn ptest_pow_thresholds(((x, y), bucket) in ptest_pow_threshold_inputs()) {
        let actual = fastmaths::pow(x, y);
        let expected = pow_reference(x, y);
        assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format_case2("pow", x, y, bucket));
    }

    #[test]
    fn ptest_pow_exp_ln_roundtrip((x, y) in (ptest_roundtrip_pos_inputs(), -2.0..2.0_f64)) {
        prop_assume!(x.is_finite() && x > 0.0 && y.is_finite());
        let lx = fastmaths::ln(x);
        prop_assume!(lx.is_finite());
        let t = lx * y;
        prop_assume!(t.is_finite());
        prop_assume!(t.abs() <= 20.0);
        let expected = fastmaths::exp(t);
        prop_assume!(expected.is_normal());
        let actual = fastmaths::pow(x, y);
        prop_assume!(actual.is_finite());
        assert_ulp_eq(
            actual,
            expected,
            COMPOSED_ULP_TOL,
            &format_case2("pow_exp_ln_roundtrip", x, y, "compose"),
        );
    }

    #[test]
    fn ptest_sqrt(x in ptest_sqrt_inputs()) {
        let actual = fastmaths::sqrt(x);
        let expected = sqrt_reference(x);
        assert_bits_eq(actual, expected, &format!("sqrt({x})"));
    }

    #[test]
    fn ptest_cbrt(x in ptest_cbrt_inputs()) {
        let actual = fastmaths::cbrt(x);
        let expected = cbrt_reference(x);
        assert_cbrt(actual, expected, &format!("cbrt({x})"));
    }

    #[test]
    fn ptest_fmod((x, y) in ptest_rem_inputs()) {
        let actual = fastmaths::fmod(x, y);
        let expected = fmod_reference(x, y);
        assert_bits_eq(actual, expected, &format!("fmod({x},{y})"));
    }

    #[test]
    fn ptest_remainder((x, y) in ptest_rem_inputs()) {
        let actual = fastmaths::remainder(x, y);
        let expected = remainder_reference(x, y);
        assert_bits_eq(actual, expected, &format!("remainder({x},{y})"));
    }

    #[test]
    fn ptest_asinh(x in ptest_asinh_inputs()) {
        let actual = fastmaths::asinh(x);
        let expected = asinh_reference(x);
        assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("asinh({x})"));
    }

    #[test]
    fn ptest_acosh(x in ptest_acosh_inputs()) {
        let actual = fastmaths::acosh(x);
        let expected = acosh_reference(x);
        assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("acosh({x})"));
    }

    #[test]
    fn ptest_atanh(x in ptest_atanh_inputs()) {
        let actual = fastmaths::atanh(x);
        let expected = atanh_reference(x);
        assert_ulp_eq(actual, expected, ATANH_ULP_TOL, &format!("atanh({x})"));
    }

    #[cfg(feature = "mpfr")]
    #[test]
    fn ptest_erf(x in ptest_erf_inputs()) {
        let actual = fastmaths::erf(x);
        let expected = erf_reference(x);
        assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("erf({x})"));
    }

    #[cfg(feature = "mpfr")]
    #[test]
    fn ptest_erfc(x in ptest_erf_inputs()) {
        let actual = fastmaths::erfc(x);
        let expected = erfc_reference(x);
        assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("erfc({x})"));
    }

    #[test]
    fn ptest_exp10(x in ptest_exp10_inputs()) {
        let actual = fastmaths::exp10(x);
        let expected = exp10_reference(x);
        assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("exp10({x})"));
    }

    #[cfg(feature = "mpfr")]
    #[test]
    fn ptest_lgamma(x in gamma_inputs()) {
        prop_assume!(!(x <= 0.0 && x == x.trunc()));
        let actual = fastmaths::lgamma(x);
        let (actual_r, actual_sign) = fastmaths::lgamma_r(x);
        assert_eq!(actual.to_bits(), actual_r.to_bits(), "lgamma_r({x}) val");
        let (_, mp_sign) = Float::with_val(MPFR_PREC, x).ln_abs_gamma();
        let want_sign = if mp_sign == core::cmp::Ordering::Less { -1 } else { 1 };
        assert_eq!(actual_sign, want_sign, "lgamma_r({x}) sign");
        let expected = lgamma_reference(x);
        assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("lgamma({x})"));
    }

    #[cfg(feature = "mpfr")]
    #[test]
    fn ptest_lgamma_large(x in prop_oneof![
        4 => normal_pos_f64_with_exp(8, 1000),
        1 => around(2.556_348_163_871_691e305, 128),
    ]) {
        let actual = fastmaths::lgamma(x);
        let expected = lgamma_reference(x);
        assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("lgamma_large({x})"));
    }

    #[cfg(feature = "mpfr")]
    #[test]
    fn ptest_tgamma(x in gamma_inputs()) {
        prop_assume!(!(x <= 0.0 && x == x.trunc()));
        let actual = fastmaths::tgamma(x);
        let expected = tgamma_reference(x);
        assert_ulp_eq(actual, expected, PROPTEST_ULP_TOL, &format!("tgamma({x})"));
    }

    #[test]
    fn ptest_logb(x in ptest_logb_inputs()) {
        if x != 0.0 {
            let actual = fastmaths::logb(x);
            let expected = logb_reference(x);
            assert_bits_eq(actual, expected, &format!("logb({x})"));
        }
    }

    #[test]
    fn ptest_ilogb(x in ptest_logb_inputs()) {
        if x != 0.0 {
            let actual = fastmaths::ilogb(x);
            let expected = ilogb_reference(x);
            assert_eq!(actual, expected, "ilogb({x}) expected {expected}, got {actual}");
        }
    }

    #[test]
    fn ptest_modf(x in ptest_rounding_inputs()) {
        let (frac, int) = fastmaths::modf(x);
        let (frac_e, int_e) = modf_reference(x);
        assert_bits_eq(frac, frac_e, &format!("modf frac({x})"));
        assert_bits_eq(int, int_e, &format!("modf int({x})"));
    }

    #[test]
    fn ptest_floor(x in ptest_rounding_inputs()) {
        let actual = fastmaths::floor(x);
        let expected = floor_reference(x);
        assert_bits_eq(actual, expected, &format!("floor({x})"));
    }

    #[test]
    fn ptest_ceil(x in ptest_rounding_inputs()) {
        let actual = fastmaths::ceil(x);
        let expected = ceil_reference(x);
        assert_bits_eq(actual, expected, &format!("ceil({x})"));
    }

    #[test]
    fn ptest_trunc(x in ptest_rounding_inputs()) {
        let actual = fastmaths::trunc(x);
        let expected = trunc_reference(x);
        assert_bits_eq(actual, expected, &format!("trunc({x})"));
    }

    #[test]
    fn ptest_round(x in ptest_rounding_inputs()) {
        let actual = fastmaths::round(x);
        let expected = round_reference(x);
        assert_bits_eq(actual, expected, &format!("round({x})"));
    }

    #[test]
    fn ptest_rint(x in ptest_rounding_inputs()) {
        let actual = fastmaths::rint(x);
        let expected = rint_reference(x);
        assert_bits_eq(actual, expected, &format!("rint({x})"));
    }

    #[test]
    fn ptest_nearbyint(x in ptest_rounding_inputs()) {
        let actual = fastmaths::nearbyint(x);
        let expected = nearbyint_reference(x);
        assert_bits_eq(actual, expected, &format!("nearbyint({x})"));
    }

    #[test]
    fn ptest_lrint(x in ptest_rounding_inputs()) {
        let actual = fastmaths::lrint(x);
        let expected = lrint_reference(x);
        assert_eq!(actual, expected, "lrint({x})");
    }

    #[test]
    fn ptest_llrint(x in ptest_rounding_inputs()) {
        let actual = fastmaths::llrint(x);
        let expected = llrint_reference(x);
        assert_eq!(actual, expected, "llrint({x})");
    }

    #[test]
    fn ptest_lround(x in ptest_rounding_inputs()) {
        let actual = fastmaths::lround(x);
        let expected = lround_reference(x);
        assert_eq!(actual, expected, "lround({x})");
    }

    #[test]
    fn ptest_llround(x in ptest_rounding_inputs()) {
        let actual = fastmaths::llround(x);
        let expected = llround_reference(x);
        assert_eq!(actual, expected, "llround({x})");
    }

    #[test]
    fn ptest_fma((x, y, z) in ptest_fma_inputs()) {
        let actual = fastmaths::fma(x, y, z);
        let expected = fma_reference(x, y, z);
        assert_bits_eq(actual, expected, &format!("fma({x},{y},{z})"));
    }

    #[test]
    fn ptest_frexp(x in frexp_inputs()) {
        let (m_a, e_a) = fastmaths::frexp(x);
        let (m_e, e_e) = frexp_reference(x);
        assert_bits_eq(m_a, m_e, &format!("frexp({x}) mantissa"));
        assert_eq!(e_a, e_e, "frexp({x}) exponent");
    }

    #[test]
    fn ptest_scalbn(x in scalbn_x_inputs(), n in scalbn_n_inputs()) {
        let actual = fastmaths::scalbn(x, n);
        let expected = scalbn_reference(x, n);
        assert_bits_eq(actual, expected, &format!("scalbn({x},{n})"));
    }

    #[test]
    fn ptest_scalbln(x in scalbn_x_inputs(), n in scalbln_n_inputs()) {
        let actual = fastmaths::scalbln(x, n);
        let expected = scalbln_reference(x, n);
        assert_bits_eq(actual, expected, &format!("scalbln({x},{n})"));
    }

    #[test]
    fn ptest_remquo((x, y) in ptest_rem_inputs()) {
        prop_assume!(y != 0.0);
        let (actual_r, actual_q) = fastmaths::remquo(x, y);
        let (expected_r, expected_q) = remquo_reference(x, y);
        assert_bits_eq(actual_r, expected_r, &format!("remquo({x},{y})"));
        assert_eq!(actual_q, expected_q, "remquo({x},{y}) quotient");
    }

    #[test]
    fn ptest_fdim((x, y) in ptest_fdim_inputs()) {
        let actual = fastmaths::fdim(x, y);
        let expected = fdim_reference(x, y);
        assert_bits_eq(actual, expected, &format!("fdim({x},{y})"));
    }

    #[test]
    fn ptest_fmax((x, y) in ptest_fdim_inputs()) {
        let actual = fastmaths::fmax(x, y);
        let expected = fmax_reference(x, y);
        assert_bits_eq(actual, expected, &format!("fmax({x},{y})"));
    }

    #[test]
    fn ptest_fmin((x, y) in ptest_fdim_inputs()) {
        let actual = fastmaths::fmin(x, y);
        let expected = fmin_reference(x, y);
        assert_bits_eq(actual, expected, &format!("fmin({x},{y})"));
    }

    #[test]
    fn ptest_ldexp((x, n) in (scalbn_x_inputs(), scalbn_n_inputs())) {
        let actual = fastmaths::ldexp(x, n);
        let expected = ldexp_reference(x, n);
        assert_bits_eq(actual, expected, &format!("ldexp({x},{n})"));
    }

    #[test]
    fn ptest_copysign_fabs((x, y) in (wide_signed_inputs(), wide_signed_inputs())) {
        let cs = fastmaths::copysign(x, y);
        let expected_cs = f64::from_bits((x.to_bits() & !(1u64 << 63)) | (y.to_bits() & (1u64 << 63)));
        assert_eq!(cs.to_bits(), expected_cs.to_bits(), "copysign({x},{y})");
        let fa = fastmaths::fabs(x);
        let expected_fa = f64::from_bits(x.to_bits() & !(1u64 << 63));
        assert_eq!(fa.to_bits(), expected_fa.to_bits(), "fabs({x})");
    }

    #[test]
    fn ptest_classify(x in wide_signed_inputs()) {
        assert_eq!(fastmaths::signbit(x), (x.to_bits() >> 63) != 0);
        assert_eq!(fastmaths::isnan(x), x.is_nan());
        assert_eq!(fastmaths::isinf(x), x.is_infinite());
        assert_eq!(fastmaths::isfinite(x), x.is_finite());
        let cls = fastmaths::fpclassify(x);
        let expected = if x.is_nan() {
            fastmaths::FP_NAN
        } else if x.is_infinite() {
            fastmaths::FP_INFINITE
        } else if x == 0.0 {
            fastmaths::FP_ZERO
        } else if x.is_subnormal() {
            fastmaths::FP_SUBNORMAL
        } else {
            fastmaths::FP_NORMAL
        };
        assert_eq!(cls, expected, "fpclassify({x})");
    }

    #[test]
    fn ptest_nextafter((x, y) in ptest_nextafter_inputs()) {
        let actual = fastmaths::nextafter(x, y);
        let expected = nextafter_reference(x, y);
        if actual.is_nan() {
            assert!(expected.is_nan(), "nextafter expected NaN");
        } else {
            assert_eq!(
                actual.to_bits(),
                expected.to_bits(),
                "nextafter({x},{y}) expected {expected}, got {actual}"
            );
        }
    }
}

#[cfg(feature = "mpfr")]
fn ptest_bessel_inputs(allow_negative: bool) -> BoxedStrategy<f64> {
    let pos = prop_oneof![
        4 => range_with_edges(1e-6, 60.0),
        2 => range_with_edges(0.0, 2.0),
        2 => normal_pos_f64_with_exp(-100, 100),
        1 => normal_pos_f64_with_exp(-1022, 1023),
        1 => subnormal_pos_f64(),
    ];
    if allow_negative {
        (pos, any::<bool>())
            .prop_map(|(x, neg)| if neg { -x } else { x })
            .boxed()
    } else {
        pos.boxed()
    }
}

#[cfg(feature = "mpfr")]
proptest! {
    #[test]
    fn ptest_j0(x in ptest_bessel_inputs(true)) {
        let actual = fastmaths::j0(x);
        assert_ulp_eq(actual, mpfr_j0(x), PROPTEST_ULP_TOL, &format!("j0({x:e})"));
    }

    #[test]
    fn ptest_j1(x in ptest_bessel_inputs(true)) {
        let actual = fastmaths::j1(x);
        assert_ulp_eq(actual, mpfr_j1(x), PROPTEST_ULP_TOL, &format!("j1({x:e})"));
    }

    #[test]
    fn ptest_y0(x in ptest_bessel_inputs(false)) {
        let actual = fastmaths::y0(x);
        assert_ulp_eq(actual, mpfr_y0(x), PROPTEST_ULP_TOL, &format!("y0({x:e})"));
    }

    #[test]
    fn ptest_y1(x in ptest_bessel_inputs(false)) {
        let actual = fastmaths::y1(x);
        assert_ulp_eq(actual, mpfr_y1(x), PROPTEST_ULP_TOL, &format!("y1({x:e})"));
    }

    #[test]
    fn ptest_jn(n in -40i32..=40i32, x in range_with_edges(-80.0, 80.0)) {
        let actual = fastmaths::jn(n, x);
        assert_ulp_eq(actual, mpfr_jn(n, x), PROPTEST_ULP_TOL, &format!("jn({n}, {x:e})"));
    }

    #[test]
    fn ptest_yn(n in -40i32..=40i32, x in range_with_edges(1e-4, 80.0)) {
        let actual = fastmaths::yn(n, x);
        assert_ulp_eq(actual, mpfr_yn(n, x), PROPTEST_ULP_TOL, &format!("yn({n}, {x:e})"));
    }
}
