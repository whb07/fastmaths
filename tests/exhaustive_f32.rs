//! Exhaustive $2^{32}$ verification harness for unary `fastmaths::f32` functions.
//!
//! Opt-in (`--ignored`): iterates every single `u32` bit pattern across all CPU
//! cores and checks `< 1.0 ULP` (bit-exact for `sqrt` and `cbrt`) against MPFR.
//!
//! Run with:
//!   `cargo test --release --features mpfr --test exhaustive_f32 -- --ignored --nocapture`

#[cfg(feature = "mpfr")]
mod exhaustive {
    use core::cmp::Ordering;
    use fastmaths::f32 as m;
    use rug::Assign;
    use rug::Float;
    use rug::float::Round;

    fn sweep_unary(
        name: &str,
        exact_bits: bool,
        f: fn(f32) -> f32,
        op: fn(&mut Float, Round) -> Ordering,
    ) {
        let threads = std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(4);
        let total: u64 = 1u64 << 32;
        let chunk = total.div_ceil(threads as u64);

        std::thread::scope(|s| {
            let mut handles = Vec::with_capacity(threads);
            for t in 0..threads {
                let start = t as u64 * chunk;
                let end = ((t as u64 + 1) * chunk).min(total);
                handles.push(s.spawn(move || {
                    let mut v = Float::new(128);
                    for bits in start..end {
                        let x = f32::from_bits(bits as u32);
                        let got = f(x);
                        v.assign(x);
                        let dir = op(&mut v, Round::Nearest);
                        if exact_bits {
                            let want = v.to_f32_round(Round::Nearest);
                            if want.is_nan() {
                                assert!(got.is_nan(), "{name}({x:e} / {bits:#010x}) expected NaN");
                            } else {
                                assert_eq!(
                                    got.to_bits(),
                                    want.to_bits(),
                                    "{name}({x:e} / {bits:#010x}): got {got:e}, want {want:e}"
                                );
                            }
                        } else {
                            let nearest = v.to_f32_round(Round::Nearest);
                            if !got.is_finite() || !nearest.is_finite() {
                                assert!(
                                    got == nearest || (got.is_nan() && nearest.is_nan()),
                                    "{name}({x:e}): got {got:e}, want {nearest:e}"
                                );
                            } else if got.to_bits() != nearest.to_bits() {
                                if dir != Ordering::Equal {
                                    v.set_prec(130);
                                    if dir == Ordering::Less {
                                        v.next_up();
                                    } else {
                                        v.next_down();
                                    }
                                }
                                let exp = (v.get_exp().unwrap_or(-125) - 1).max(-126) - 23;
                                let diff = Float::with_val(130, &v - got);
                                let err = (diff.abs() >> exp).to_f64();
                                assert!(
                                    err < 1.0,
                                    "{name}({x:e} / {bits:#010x}): got {got:e}, err {err:.4} ULP"
                                );
                            }
                        }
                    }
                }));
            }
            for h in handles {
                h.join().unwrap();
            }
        });
    }

    #[test]
    #[ignore]
    fn exhaustive_f32_sqrt_and_cbrt() {
        sweep_unary("sqrt", true, m::sqrt, Float::sqrt_round);
        sweep_unary("cbrt", true, m::cbrt, Float::cbrt_round);
    }

    #[test]
    #[ignore]
    fn exhaustive_f32_exp_log_trig() {
        sweep_unary("exp", false, m::exp, Float::exp_round);
        sweep_unary("exp2", false, m::exp2, Float::exp2_round);
        sweep_unary("exp10", false, m::exp10, Float::exp10_round);
        sweep_unary("expm1", false, m::expm1, Float::exp_m1_round);
        sweep_unary("ln", false, m::ln, Float::ln_round);
        sweep_unary("log2", false, m::log2, Float::log2_round);
        sweep_unary("log10", false, m::log10, Float::log10_round);
        sweep_unary("log1p", false, m::log1p, Float::ln_1p_round);
        sweep_unary("sin", false, m::sin, Float::sin_round);
        sweep_unary("cos", false, m::cos, Float::cos_round);
        sweep_unary("tan", false, m::tan, Float::tan_round);
    }
}
