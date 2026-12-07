#!/usr/bin/env bash
# Runs the test binaries (MPFR proptests included) repeatedly, in parallel,
# stopping at the first failure.
#   scripts/run_mpfr_proptest_loop.sh [RUNS (default 10)] [TEST_FILTER]
# Environment: PARALLEL (default: half the CPUs), PROPTEST_CASES (default
# 100000), MODE (release or debug; default release), FEATURES (extra cargo
# features besides mpfr, e.g. soft-fma), LOG_DIR (default proptest-runs).
set -euo pipefail

runs="${1:-10}"
test_filter="${2:-}"
log_dir="${LOG_DIR:-proptest-runs}"
if [[ -n "${PARALLEL:-}" ]]; then
    parallel="$PARALLEL"
else
    if command -v nproc >/dev/null 2>&1; then
        cpu_count="$(nproc)"
    else
        cpu_count="$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)"
    fi
    if [[ "$cpu_count" -lt 1 ]]; then
        cpu_count=1
    fi
    parallel="$((cpu_count / 2))"
    if [[ "$parallel" -lt 1 ]]; then
        parallel=1
    fi
fi
proptest_cases="${PROPTEST_CASES:-100000}"

mkdir -p "$log_dir"

mode="${MODE:-release}"
# Extra cargo features (comma-separated), e.g. FEATURES=soft-fma.
features="mpfr${FEATURES:+,$FEATURES}"
build_cmd=(cargo test --features "$features" --no-run --message-format=json)
if [[ "$mode" == "release" ]]; then
    build_cmd=(cargo test --release --features "$features" --no-run --message-format=json)
fi
fail_file="$(mktemp)"
build_log="$log_dir/build.json"

cleanup() {
    local code=$?
    jobs -pr | xargs -r kill || true
    rm -f "$fail_file"
    exit "$code"
}

trap cleanup INT TERM EXIT

echo "Building test binaries (mode=$mode, features=$features)..."
if ! "${build_cmd[@]}" >"$build_log" 2>&1; then
    echo "Build failed. Showing errors from $build_log:" >&2
    if command -v rg >/dev/null 2>&1; then
        rg -n -C 2 "error:|error\\[" "$build_log" || true
    else
        tail -n 200 "$build_log" || true
    fi
    exit 1
fi

mapfile -t test_bins < <(
    python3 - "$build_log" <<'PY'
import json
import sys

path = sys.argv[1]
bins = []
with open(path, "r", encoding="utf-8") as f:
    for line in f:
        try:
            obj = json.loads(line)
        except json.JSONDecodeError:
            continue
        if obj.get("reason") != "compiler-artifact":
            continue
        prof = obj.get("profile") or {}
        if not prof.get("test"):
            continue
        exe = obj.get("executable")
        if exe:
            bins.append(exe)
for exe in bins:
    print(exe)
PY
)

if [[ "${#test_bins[@]}" -eq 0 ]]; then
    echo "No test binaries found in $build_log" >&2
    exit 1
fi

run_one() {
    local i="$1"
    local log="$log_dir/run_${i}.log"
    local -a env_vars=("PROPTEST_CASES=$proptest_cases")
    echo "=== Run $i/$runs ==="
    if ! (
        set +e
        status=0
        for exe in "${test_bins[@]}"; do
            echo ">>> $exe"
            env "${env_vars[@]}" "$exe" "$test_filter"
            rc=$?
            if [[ "$rc" -ne 0 ]]; then
                echo ">>> $exe exited with $rc"
                status="$rc"
                break
            fi
        done
        exit "$status"
    ) 2>&1 | tee "$log"; then
        echo "$i" >> "$fail_file"
    elif grep -E -q "test result: FAILED|failures:|panicked at|error: test failed" "$log" 2>/dev/null; then
        echo "$i" >> "$fail_file"
    fi
}

stop_in_flight() {
    jobs -pr | xargs -r kill 2>/dev/null || true
}

running=0
for i in $(seq 1 "$runs"); do
    if [[ -s "$fail_file" ]]; then
        stop_in_flight
        break
    fi
    run_one "$i" &
    running=$((running + 1))
    if [[ "$running" -ge "$parallel" ]]; then
        wait -n || true
        running=$((running - 1))
        if [[ -s "$fail_file" ]]; then
            stop_in_flight
            break
        fi
    fi
done

while [[ "$running" -gt 0 ]]; do
    wait -n || true
    running=$((running - 1))
    if [[ -s "$fail_file" ]]; then
        stop_in_flight
        break
    fi
done
wait 2>/dev/null || true

if [[ -s "$fail_file" ]]; then
    while IFS= read -r i; do
        log="$log_dir/run_${i}.log"
        echo "FAILED on run $i"
        echo "Saved full log to $log"
        echo "---- failure excerpt ----"
        if command -v rg >/dev/null 2>&1; then
            rg -n -C 2 "minimal failing input|assertion failed|expected|left:|right:|proptest|panic" "$log" || true
        else
            grep -n -E -C 2 "minimal failing input|assertion failed|expected|left:|right:|proptest|panic" "$log" || true
        fi
        echo "---- last 200 lines ----"
        tail -n 200 "$log"
    done < "$fail_file"
    exit 1
fi

echo "All $runs runs passed."
