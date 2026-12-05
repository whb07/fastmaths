//! Check the optimized public calls, including operands with a known sign.
#![cfg(all(
    target_os = "linux",
    any(target_arch = "x86_64", target_arch = "aarch64")
))]

#[path = "support/rounding.rs"]
mod rounding;
use rounding::*;
use std::hint::black_box;

unsafe extern "C" {
    fn feclearexcept(flags: i32) -> i32;
    fn fetestexcept(flags: i32) -> i32;
}

#[cfg(target_arch = "x86_64")]
const FLAGS: (i32, i32, i32, i32) = (8, 16, 32, 0x3d);
#[cfg(target_arch = "aarch64")]
const FLAGS: (i32, i32, i32, i32) = (4, 8, 16, 0x1f);

fn check(call: impl FnOnce() -> f64, expected: f64, flags: i32, mode: i32, name: &str) {
    let (_, _, _, all) = FLAGS;
    let (actual, raised) = with_rounding_mode(mode, || unsafe {
        assert_eq!(feclearexcept(all), 0);
        let result = black_box(call());
        (result, fetestexcept(all))
    });
    assert_eq!(
        actual.to_bits(),
        expected.to_bits(),
        "{name} mode {mode:#x}"
    );
    assert_eq!(raised, flags, "{name} mode {mode:#x}");
}

#[test]
fn scaling_with_known_sign_uses_runtime_rounding() {
    let (overflow, underflow, inexact, _) = FLAGS;
    for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
        for sign in [1.0f64, -1.0] {
            let away = if sign > 0.0 {
                mode == FE_UPWARD
            } else {
                mode == FE_DOWNWARD
            };
            let huge = if away || mode == FE_TONEAREST {
                f64::INFINITY
            } else {
                f64::MAX
            };
            let tiny = f64::from_bits(u64::from(away));
            for (n, mag, flags) in [(2000, huge, overflow), (-2000, tiny, underflow)] {
                // Keep n dynamic and let each inlined call see its input sign.
                let n = black_box(n);
                let expected = mag.copysign(sign);
                check(
                    || {
                        if sign > 0.0 {
                            fastmaths::scalbn(1.0, n)
                        } else {
                            fastmaths::scalbn(-1.0, n)
                        }
                    },
                    expected,
                    flags | inexact,
                    mode,
                    "scalbn",
                );
                check(
                    || {
                        if sign > 0.0 {
                            fastmaths::ldexp(black_box(1.0f64).abs(), n)
                        } else {
                            fastmaths::ldexp(-black_box(1.0f64).abs(), n)
                        }
                    },
                    expected,
                    flags | inexact,
                    mode,
                    "ldexp",
                );
                check(
                    || {
                        if sign > 0.0 {
                            fastmaths::scalbln(1.0, i64::from(n))
                        } else {
                            fastmaths::scalbln(-1.0, i64::from(n))
                        }
                    },
                    expected,
                    flags | inexact,
                    mode,
                    "scalbln",
                );
            }
        }
    }
}

#[test]
fn adjacent_values_raise_only_the_required_range_flags() {
    let (overflow, underflow, inexact, _) = FLAGS;
    let sub = f64::from_bits(1);
    for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
        for sign in [-1.0f64, 1.0] {
            for (x, y, result, flags) in [
                (0.0, 1.0, sub, underflow | inexact),
                (sub, 0.0, 0.0, underflow | inexact),
                (
                    f64::MIN_POSITIVE,
                    0.0,
                    f64::MIN_POSITIVE.next_down(),
                    underflow | inexact,
                ),
                (f64::MIN_POSITIVE.next_down(), 1.0, f64::MIN_POSITIVE, 0),
                (sub, sub, sub, 0),
                (f64::MAX, f64::INFINITY, f64::INFINITY, overflow | inexact),
                (f64::INFINITY, 0.0, f64::MAX, 0),
            ] {
                check(
                    || fastmaths::nextafter(black_box(x * sign), black_box(y * sign)),
                    result * sign,
                    flags,
                    mode,
                    "nextafter",
                );
            }
        }
    }
}

#[test]
fn fused_subnormal_ties_raise_underflow_only_when_inexact() {
    let (_, underflow, inexact, _) = FLAGS;
    let sub = f64::from_bits(1);
    for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
        for sign in [-1.0f64, 1.0] {
            let away = if sign > 0.0 {
                mode == FE_UPWARD
            } else {
                mode == FE_DOWNWARD
            };
            let hi = u64::from(away || mode == FE_TONEAREST);
            for (factor, units, flags) in [
                (f64::MIN_POSITIVE, (1 << 51) + 1, 0),
                (
                    f64::MIN_POSITIVE.next_up(),
                    (1 << 51) + 1 + hi,
                    underflow | inexact,
                ),
            ] {
                check(
                    || {
                        fastmaths::fma(
                            black_box(0.5 * sign),
                            black_box(factor),
                            black_box(sub * sign),
                        )
                    },
                    f64::from_bits(units) * sign,
                    flags,
                    mode,
                    "fma",
                );
            }
        }
    }
}

#[test]
fn unused_scaling_range_results_still_raise_flags() {
    let (overflow, underflow, inexact, _) = FLAGS;
    for (n, flags) in [(2000, overflow), (-2000, underflow)] {
        check(
            || {
                let _ = fastmaths::scalbn(1.0, black_box(n));
                0.0
            },
            0.0,
            flags | inexact,
            FE_TONEAREST,
            "unused scalbn",
        );
    }
}

#[test]
fn fused_rounding_to_the_least_normal_observes_target_tininess() {
    let (_, underflow, inexact, _) = FLAGS;
    let min = f64::MIN_POSITIVE;
    let sub = f64::from_bits(1);
    for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
        for eighths in 1..8 {
            let delta = -f64::from(eighths) * 0.125;
            let normal = mode == FE_UPWARD || (mode == FE_TONEAREST && eighths <= 4);
            // x86 tests tininess after rounding with an unbounded exponent.
            // The grid immediately below the least normal has half-unit spacing.
            let tiny = cfg!(target_arch = "aarch64")
                || match mode {
                    FE_TONEAREST => eighths > 2,
                    FE_UPWARD => eighths >= 4,
                    _ => true,
                };
            check(
                || fastmaths::fma(black_box(delta), black_box(sub), black_box(min)),
                if normal { min } else { min.next_down() },
                inexact | if tiny { underflow } else { 0 },
                mode,
                "fma at least normal",
            );
        }
    }
}

#[test]
fn subnormal_hypot_preserves_exact_flags_at_the_grid_cutoff() {
    let (_, underflow, inexact, _) = FLAGS;
    for k in [(1u64 << 49) - 1, 1 << 49, (1 << 49) + 1] {
        let x = f64::from_bits(3 * k);
        let y = f64::from_bits(4 * k);
        for mode in [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO] {
            check(
                || fastmaths::hypot(black_box(x), black_box(y)),
                f64::from_bits(5 * k),
                0,
                mode,
                "exact hypot",
            );
            // Extending the shorter leg by one subnormal unit increases
            // the length by just over 3/5 of one unit.
            let up = u64::from(mode == FE_UPWARD || mode == FE_TONEAREST);
            check(
                || fastmaths::hypot(black_box(x.next_up()), black_box(y)),
                f64::from_bits(5 * k + up),
                underflow | inexact,
                mode,
                "inexact hypot",
            );
        }
    }
}
