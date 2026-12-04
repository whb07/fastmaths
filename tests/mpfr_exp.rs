#![cfg(feature = "mpfr")]

use rug::Float;
use std::env;

const MPFR_PREC: u32 = 256;

fn mpfr_exp_f64(x: f64) -> f64 {
    let mut v = Float::with_val(MPFR_PREC, x);
    v.exp_mut();
    v.to_f64()
}

fn ulp_size(x: f64) -> f64 {
    if x == 0.0 {
        return f64::from_bits(1);
    }
    if x.is_nan() || x.is_infinite() {
        return f64::NAN;
    }
    let next = if x.is_sign_negative() {
        x.next_down()
    } else {
        x.next_up()
    };
    (next - x).abs()
}

fn ulp_error(actual: f64, expected: f64) -> f64 {
    let diff = (actual - expected).abs();
    if diff == 0.0 {
        return 0.0;
    }
    let ulp = ulp_size(expected);
    if !ulp.is_finite() || ulp == 0.0 {
        return f64::INFINITY;
    }
    diff / ulp
}

struct LibmFns {
    exp: unsafe extern "C" fn(f64) -> f64,
}

fn glibc_exp_opt() -> Option<LibmFns> {
    let path = env::var("FASTMATHS_GLIBC_LIBM")
        .ok()
        .filter(|v| !v.trim().is_empty())
        .or_else(|| {
            let default = "/tmp/maths/glibc-build/math/libm.so";
            if std::path::Path::new(default).exists() {
                Some(default.to_string())
            } else {
                None
            }
        })?;

    let lib = unsafe { libloading::Library::new(&path).ok()? };
    let lib = Box::leak(Box::new(lib));
    unsafe {
        let exp: libloading::Symbol<unsafe extern "C" fn(f64) -> f64> = lib.get(b"exp").ok()?;
        Some(LibmFns { exp: *exp })
    }
}

fn sweep_offsets(radius: i64, stride: i64) -> Vec<i64> {
    let mut offsets = Vec::new();
    let mut off = -radius;
    while off <= radius {
        offsets.push(off);
        off = off.saturating_add(stride);
        if off == i64::MAX {
            break;
        }
    }
    offsets
}

struct ReportRow {
    label: &'static str,
    x: f64,
    mpfr: f64,
    fast: f64,
    fast_ulps: f64,
    glibc: Option<(f64, f64)>,
}

fn push_report(rows: &mut Vec<ReportRow>, label: &'static str, x: f64, glibc: Option<&LibmFns>) {
    let mpfr = mpfr_exp_f64(x);
    let fast = fastmaths::exp(x);
    let fast_ulps = ulp_error(fast, mpfr);
    let glibc_row = glibc
        .map(|g| unsafe { (g.exp)(x) })
        .map(|v| (v, ulp_error(v, mpfr)));
    rows.push(ReportRow {
        label,
        x,
        mpfr,
        fast,
        fast_ulps,
        glibc: glibc_row,
    });
}

fn print_report(rows: &[ReportRow]) {
    println!("| Case | x | mpfr bits | fast bits | fast ulp | glibc bits | glibc ulp |");
    println!("| :--- | ---: | :--- | :--- | ---: | :--- | ---: |");
    for row in rows {
        let mpfr_bits = format!("{:016x}", row.mpfr.to_bits());
        let fast_bits = format!("{:016x}", row.fast.to_bits());
        let (glibc_bits, glibc_ulps) = match row.glibc {
            Some((v, ulps)) => (format!("{:016x}", v.to_bits()), format!("{ulps:.3}")),
            None => ("n/a".to_string(), "n/a".to_string()),
        };
        println!(
            "| {} | {:.17e} | {} | {} | {:.3} | {} | {} |",
            row.label, row.x, mpfr_bits, fast_bits, row.fast_ulps, glibc_bits, glibc_ulps
        );
    }
}

/// Sweeps the inputs around x0 (FASTMATHS_MPFR_X, radius
/// FASTMATHS_MPFR_RADIUS, stride FASTMATHS_MPFR_STRIDE; by default a few
/// centers: near 0, the table and path boundaries, the overflow and
/// underflow thresholds) and asserts fastmaths' exp is within one step of
/// MPFR's correctly rounded result everywhere. With FASTMATHS_MPFR_X set it
/// also prints a report (FASTMATHS_MPFR_REPORT=0 disables it).
#[test]
fn mpfr_exp_sweep() {
    let custom = env::var("FASTMATHS_MPFR_X")
        .ok()
        .map(|v| v.parse::<f64>().expect("FASTMATHS_MPFR_X must be f64"));
    let radius = env::var("FASTMATHS_MPFR_RADIUS")
        .ok()
        .and_then(|v| v.parse::<i64>().ok())
        .unwrap_or(if custom.is_some() { 10_000 } else { 2_000 });
    let stride = env::var("FASTMATHS_MPFR_STRIDE")
        .ok()
        .and_then(|v| v.parse::<i64>().ok())
        .unwrap_or(1);
    let centers = match custom {
        Some(x0) => vec![x0],
        None => vec![
            1e-300,
            -1e-10,
            0.5,
            -1.0,
            core::f64::consts::LN_2 / 256.0,
            88.7,
            -708.39,
            709.78,
            -745.13,
        ],
    };
    for x0 in centers {
        let max_ulps = sweep(x0, radius, stride, custom.is_some());
        assert!(
            max_ulps <= 1.0,
            "exp around {x0}: {max_ulps} ULP from MPFR's correctly rounded result"
        );
    }
}

/// Largest error (in representable steps' size of the correctly rounded
/// result) of fastmaths' exp over the sweep around x0.
fn sweep(x0: f64, radius: i64, stride: i64, report: bool) -> f64 {
    // glibc's errors are only for the report.
    let glibc = if report { glibc_exp_opt() } else { None };
    let base_bits = x0.to_bits();
    let mut max_ulps = 0.0f64;
    let mut max_x = x0;
    let mut first_mismatch: Option<(f64, f64, f64)> = None;
    let mut max_glibc_ulps = 0.0f64;
    let mut max_glibc_x = x0;
    let mut report_rows = Vec::new();

    push_report(&mut report_rows, "x0", x0, glibc.as_ref());

    for offset in sweep_offsets(radius, stride.max(1)) {
        let bits = if offset < 0 {
            base_bits.wrapping_sub((-offset) as u64)
        } else {
            base_bits.wrapping_add(offset as u64)
        };
        let x = f64::from_bits(bits);
        let expected = mpfr_exp_f64(x);
        let actual = fastmaths::exp(x);
        let ulps = ulp_error(actual, expected);
        if ulps > max_ulps {
            max_ulps = ulps;
            max_x = x;
        }
        if first_mismatch.is_none() && ulps != 0.0 {
            first_mismatch = Some((x, actual, expected));
        }

        if let Some(ref glibc) = glibc {
            let g = unsafe { (glibc.exp)(x) };
            let gulps = ulp_error(g, expected);
            if gulps > max_glibc_ulps {
                max_glibc_ulps = gulps;
                max_glibc_x = x;
            }
        }
    }

    if !report {
        return max_ulps;
    }
    println!("MPFR sweep around x0={x0} (radius={radius} stride={stride})");
    println!("fastmaths max ulp error vs MPFR: ulps={max_ulps} at x={max_x}");
    if let Some((x, actual, expected)) = first_mismatch {
        println!(
            "first fastmaths mismatch: x={x} actual={actual:.17e} expected={expected:.17e} ulps={}",
            ulp_error(actual, expected)
        );
    } else {
        println!("no mismatches against MPFR in sweep range");
    }

    if glibc.is_some() {
        println!("glibc max ulp error vs MPFR: ulps={max_glibc_ulps} at x={max_glibc_x}");
    }

    push_report(&mut report_rows, "fastmaths_max", max_x, glibc.as_ref());
    if glibc.is_some() {
        push_report(&mut report_rows, "glibc_max", max_glibc_x, glibc.as_ref());
    }
    if let Some((x, _, _)) = first_mismatch {
        push_report(&mut report_rows, "fastmaths_first", x, glibc.as_ref());
    }

    let report_enabled = env::var("FASTMATHS_MPFR_REPORT")
        .ok()
        .map(|v| v != "0")
        .unwrap_or(true);
    if report_enabled {
        print_report(&report_rows);
    }
    max_ulps
}
