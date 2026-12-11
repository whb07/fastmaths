#!/bin/sh
# Regenerate src/math/f32/hard_cases.rs (the f32 hard-case tables) with MPFR,
# then verify every f32 unary function on all 2^32 inputs in all four
# rounding modes. Run on x86_64 or aarch64 Linux/macOS; takes a while.
#
#   scripts/generate_f32_hard_cases.sh            # generate + verify
#   VERIFY=0 scripts/generate_f32_hard_cases.sh   # generate only
set -eu
cd "$(dirname "$0")/.."
cargo test --release --features mpfr --test exhaustive_f32 -- \
    --ignored --nocapture --exact exhaustive::generate_f32_hard_cases
cargo fmt -- src/math/f32/hard_cases.rs
if [ "${VERIFY:-1}" != 0 ]; then
    cargo test --release --features mpfr --test exhaustive_f32 -- \
        --ignored --nocapture --exact exhaustive::exhaustive_f32_all_modes
fi
