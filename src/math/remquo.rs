//! remquo(x,y) implementation.
//!
//! Exact IEEE 754 remainder and low quotient bits by integer long division of
//! the 53-bit significands, returning `(r, quo)` where `quo` carries the
//! quotient's sign and magnitude `(|trunc(x / y)| mod 8) + rounded_up`
//! (matching glibc's convention).

use super::f64_from_bits;

const EXP_MASK: u64 = 0x7ff0_0000_0000_0000u64;
const SIGN_MASK: u64 = 0x8000_0000_0000_0000u64;
const IMPLICIT_BIT: u64 = 1u64 << 52;
const MANT_MASK: u64 = IMPLICIT_BIT - 1;

/// Largest exponent gap `ex - ey` handled by [`remquo_small_gap`].
const FAST_MAX_GAP: i32 = 52;

/// Gaps up to this use shift-and-subtract instead of a hardware divide.
const BITWISE_MAX_GAP: u32 = 4;
/// Largest shift for which `r << d` fits in a u64, given `r < 2^53`.
const U64_MAX_SHIFT: u32 = 11;

/// Returns `((r << d) / m, (r << d) % m)` for `r < m < 2^53` and
/// `1 <= d <= 52`. The quotient is `< 2^d`, so it fits in a u64.
#[inline(always)]
fn div_shifted(r: u64, d: u32, m: u64) -> (u64, u64) {
    if d <= BITWISE_MAX_GAP {
        let mut q = 0u64;
        let mut r = r;
        for _ in 0..d {
            r <<= 1;
            let t = (r >= m) as u64;
            r -= m & t.wrapping_neg();
            q = (q << 1) | t;
        }
        (q, r)
    } else if d <= U64_MAX_SHIFT {
        let n = r << d;
        (n / m, n % m)
    } else {
        // SAFETY: `r < m`, `m != 0`, and `d <= 52 <= 64`.
        unsafe { div_shifted_wide(r, d, m) }
    }
}

/// `((r << d) / m, (r << d) % m)` as one 128/64 `div`, for `r < m` and
/// `d <= 64` (so the quotient fits in 64 bits). Used by [`div_shifted`],
/// [`remquo_general`], and fmod's long reduction.
///
/// # Safety
/// Caller must ensure `m != 0`, `d <= 64`, and `r < m` (so `(r << d) / m`
/// fits in 64 bits and x86_64 `div` cannot fault with `#DE`).
#[cfg(target_arch = "x86_64")]
#[inline(always)]
pub(super) unsafe fn div_shifted_wide(r: u64, d: u32, m: u64) -> (u64, u64) {
    let n = (r as u128) << d;
    let (q, rem): (u64, u64);
    // SAFETY: guaranteed by caller precondition (`r < m`, `d <= 64`, `m != 0`).
    unsafe {
        core::arch::asm!(
            "div {m}",
            m = in(reg) m,
            inout("rax") n as u64 => q,
            inout("rdx") (n >> 64) as u64 => rem,
            options(pure, nomem, nostack),
        );
    }
    (q, rem)
}

#[cfg(not(target_arch = "x86_64"))]
#[inline(always)]
unsafe fn div_shifted_wide(r: u64, d: u32, m: u64) -> (u64, u64) {
    div_shifted_chunked(r, d, m)
}

/// Portable [`div_shifted`]: bring down up to 11 bits per u64 divide.
#[cfg(any(not(target_arch = "x86_64"), test))]
#[inline(always)]
fn div_shifted_chunked(mut r: u64, mut d: u32, m: u64) -> (u64, u64) {
    let mut q = 0u64;
    while d > 0 {
        let k = d.min(U64_MAX_SHIFT);
        let n = r << k;
        q = (q << k) | (n / m);
        r = n % m;
        d -= k;
    }
    (q, r)
}

/// Normalize a nonzero finite unsigned IEEE-754 bit pattern into `(m, be)`
/// such that `value = m * 2^(be - 1075)` with `2^52 <= m < 2^53`.
/// Normal numbers have `be in 1..=2046`; subnormals have `be in -51..=0`.
#[inline(always)]
fn normalize_nonzero(bits: u64) -> (u64, i32) {
    let exp = (bits >> 52) as i32;
    let mant = bits & MANT_MASK;
    if exp != 0 {
        (mant | IMPLICIT_BIT, exp)
    } else {
        let s = mant.leading_zeros() - 11;
        (mant << s, 1 - s as i32)
    }
}

/// Round the reduced remainder `(r, my)` with low quotient bits `q_low`
/// (ties to even) and encode the signed remainder and quotient.
/// When `NORMAL_Y` is true, `be_y >= 1` is known statically (eliminating the
/// subnormal branch on the hot path).
#[inline(always)]
fn finish_remquo<const NORMAL_Y: bool>(
    r: u64,
    my: u64,
    q_low: u64,
    be_y: i32,
    sx: u64,
    qs: u64,
) -> (f64, i32) {
    let twice_r = r << 1;
    let round_up = twice_r > my || (twice_r == my && (q_low & 1) != 0);
    let mut quo = (q_low & 7) as i32 + round_up as i32;
    let (m, neg) = if round_up {
        (my - r, SIGN_MASK)
    } else {
        (r, 0)
    };

    if qs != 0 {
        quo = -quo;
    }
    if m == 0 {
        return (f64_from_bits(sx), quo);
    }

    let bits = if !NORMAL_Y && be_y <= 0 {
        // Subnormal y: my = mant_y << s with s = 1 - be_y, so m is an exact
        // multiple of 2^s and m >> s is the subnormal remainder significand.
        let s = (1 - be_y) as u32;
        debug_assert_eq!(m & ((1u64 << s) - 1), 0);
        m >> s
    } else {
        // Remainder magnitude is m * 2^(ey - 1074) with m < 2^52: normalize m,
        // falling back to a subnormal encoding when the exponent runs out.
        let ey = (be_y - 1) as u32;
        let ilog = 63 - m.leading_zeros();
        let shift = ey.min(52 - ilog);
        (m << shift) + (((ey - shift) as u64) << 52)
    };
    (f64_from_bits(bits | (sx ^ neg)), quo)
}

/// Exact remquo for normal `|x| >= |y|/2` with exponent gap `d` in
/// `0..=FAST_MAX_GAP`, by long division of the 53-bit significands.
///
/// `sx` is the sign bit of x and `qs` the sign bit of the quotient.
#[inline(always)]
fn remquo_small_gap(ax: u64, ay: u64, d: u32, sx: u64, qs: u64) -> (f64, i32) {
    let mx = (ax & MANT_MASK) | IMPLICIT_BIT;
    let my = (ay & MANT_MASK) | IMPLICIT_BIT;

    // mx, my in [2^52, 2^53): the leading quotient digit is 0 or 1.
    let mut q = (mx >= my) as u64;
    let mut r = if q != 0 { mx - my } else { mx };
    // Bring down the remaining d bits of the dividend. The full quotient is
    // < 2^(d+1) <= 2^53, so q never overflows.
    if d > 0 {
        let (qd, rd) = div_shifted(r, d, my);
        q = (q << d) | qd;
        r = rd;
    }

    finish_remquo::<true>(r, my, q, (ay >> 52) as i32, sx, qs)
}

/// General exact integer remquo for any finite `x` and finite nonzero `y`.
/// Handles subnormal divisors and arbitrarily large exponent gaps with zero
/// floating-point exceptions.
#[cold]
#[inline(never)]
fn remquo_general(ax: u64, ay: u64, sx: u64, qs: u64) -> (f64, i32) {
    if ax == 0 {
        return (f64_from_bits(sx), 0);
    }

    let (mx, be_x) = normalize_nonzero(ax);
    let (my, be_y) = normalize_nonzero(ay);
    let d = be_x - be_y;

    if d < -1 {
        return (f64_from_bits(ax | sx), 0);
    }
    if d == -1 {
        // |y|/4 <= |x| < |y|; quotient is 0 (if |x| <= |y|/2, tie rounds to
        // even 0) or 1 (if |x| > |y|/2).
        if mx <= my {
            return (f64_from_bits(ax | sx), 0);
        }
        // Exact remainder magnitude is (2*my - mx) * 2^(be_y - 1 - 1075),
        // computed purely in integer arithmetic.
        let m = (my << 1) - mx;
        let bits = if be_y <= 1 {
            // Both x and y are subnormal (or y is smallest normal and x is
            // subnormal), so the remainder is strictly subnormal.
            let s = (2 - be_y) as u32;
            debug_assert_eq!(m & ((1u64 << s) - 1), 0);
            m >> s
        } else {
            let ey = (be_y - 2) as u32;
            let ilog = 63 - m.leading_zeros();
            let shift = ey.min(52 - ilog);
            (m << shift) + (((ey - shift) as u64) << 52)
        };
        let quo = if qs != 0 { -1 } else { 1 };
        return (f64_from_bits(bits | (sx ^ SIGN_MASK)), quo);
    }

    // d >= 0: long-divide mx * 2^d by my, keeping r and the low 3 bits of the
    // truncated quotient.
    let mut rem_d = d as u32;
    let mut q_low = (mx >= my) as u64;
    let mut r = if q_low != 0 { mx - my } else { mx };

    #[cfg(target_arch = "x86_64")]
    const STEP_MAX: u32 = 64;
    #[cfg(not(target_arch = "x86_64"))]
    const STEP_MAX: u32 = U64_MAX_SHIFT;

    while rem_d > 0 && r != 0 {
        let k = rem_d.min(STEP_MAX);
        #[cfg(target_arch = "x86_64")]
        let (qk, rk) = if k <= U64_MAX_SHIFT {
            let n = r << k;
            (n / my, n % my)
        } else {
            // SAFETY: `r < my`, `my >= 2^52 != 0`, and `k <= STEP_MAX = 64`.
            unsafe { div_shifted_wide(r, k, my) }
        };
        #[cfg(not(target_arch = "x86_64"))]
        let (qk, rk) = {
            let n = r << k;
            (n / my, n % my)
        };
        q_low = if k >= 3 {
            qk & 7
        } else {
            ((q_low << k) | qk) & 7
        };
        r = rk;
        rem_d -= k;
    }

    if rem_d > 0 {
        // r == 0: remaining quotient bits are all zero.
        q_low = if rem_d >= 3 { 0 } else { (q_low << rem_d) & 7 };
    }

    finish_remquo::<false>(r, my, q_low, be_y, sx, qs)
}

/// `remainder(x, y)` and the low quotient bits with sign (glibc's convention).
///
/// Returns `(r, quo)` where `r = x - n * y` is the exact IEEE 754 remainder
/// (ties to even) and `quo` carries the sign of `x / y` with magnitude
/// `(|trunc(x / y)| mod 8) + rounded_up` (so `quo` is in `-8..=8`, matching
/// glibc's convention where rounding up from `7 mod 8` yields `±8`).
#[inline(always)]
pub fn remquo(x: f64, y: f64) -> (f64, i32) {
    let hx = x.to_bits();
    let hy = y.to_bits();
    let sx = hx & SIGN_MASK;
    let qs = sx ^ (hy & SIGN_MASK);
    let ax = hx & 0x7fff_ffff_ffff_ffffu64;
    let ay = hy & 0x7fff_ffff_ffff_ffffu64;

    if ay == 0 || ax >= EXP_MASK || ay > EXP_MASK {
        // A NaN argument (quieted), or x infinite or y zero (NaN, INVALID).
        return (super::domain_nan2(x, y), 0);
    }

    // Fast path for normal y. Everything here is exact (integer arithmetic or
    // Sterbenz subtraction), so unlike an `x / y` + `rint` + `fma` approach it
    // raises no spurious INEXACT/OVERFLOW/UNDERFLOW, matching glibc.
    let eyf = (ay >> 52) as i32;
    if eyf == 0x7ff {
        // y = +-inf (NaN was handled above) and x is finite: the remainder is
        // x itself. Returning early also keeps the |x| < 2^1023 bound that
        // the gap -1 branch below relies on.
        return (x, 0);
    }
    if eyf != 0 {
        let d = (ax >> 52) as i32 - eyf;
        if d < -1 {
            // |x| < 2^(ex-1022) <= 2^(ey-1024) <= |y|/2: remainder is x itself.
            return (x, 0);
        }
        if d == -1 {
            // |y|/4 <= |x| < |y|: quotient is 0 or 1. y is finite, so
            // |x| < 2^1023 and x + x cannot overflow; |x| - |y| is exact by
            // Sterbenz.
            let xa = f64_from_bits(ax);
            let ya = f64_from_bits(ay);
            if xa + xa > ya {
                let r = f64_from_bits((xa - ya).to_bits() ^ sx);
                return (r, if qs != 0 { -1 } else { 1 });
            }
            return (x, 0);
        }
        if d <= FAST_MAX_GAP {
            return remquo_small_gap(ax, ay, d as u32, sx, qs);
        }
    }

    remquo_general(ax, ay, sx, qs)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn xorshift(state: &mut u64) -> u64 {
        *state ^= *state << 13;
        *state ^= *state >> 7;
        *state ^= *state << 17;
        *state
    }

    /// Random finite x and normal y with exponent gap in -3..=60, so the fast
    /// path, its boundaries and the general path are all exercised.
    fn gap_pair(state: &mut u64) -> (f64, f64) {
        let ey = 1 + xorshift(state) % 2045;
        let gap = (xorshift(state) % 64) as i64 - 3;
        let ex = (ey as i64 + gap).clamp(0, 2046) as u64;
        let mant = |v: u64| v & ((1u64 << 52) - 1);
        let x = f64::from_bits(mant(xorshift(state)) | (ex << 52) | (xorshift(state) & SIGN_MASK));
        let y = f64::from_bits(mant(xorshift(state)) | (ey << 52) | (xorshift(state) & SIGN_MASK));
        (x, y)
    }

    #[test]
    fn remquo_fast_path_matches_general_path() {
        let mut state = 0x2545_f491_4f6c_dd1du64;
        for _ in 0..200_000 {
            let (x, y) = gap_pair(&mut state);
            let (r, q) = remquo(x, y);
            let hx = x.to_bits();
            let hy = y.to_bits();
            let sx = hx & SIGN_MASK;
            let qs = sx ^ (hy & SIGN_MASK);
            let (r_ref, q_ref) = remquo_general(hx & !SIGN_MASK, hy & !SIGN_MASK, sx, qs);
            assert_eq!(
                (r.to_bits(), q),
                (r_ref.to_bits(), q_ref),
                "remquo({x:e}, {y:e}): fast ({r:e}, {q}) vs general path ({r_ref:e}, {q_ref})"
            );
        }
    }

    #[test]
    fn remquo_ties_round_to_even_quotient() {
        // x = (k + 0.5) * y: remainder is +-y/2, quotient rounds to even k.
        for k in 0..64u32 {
            let y = 3.0;
            let x = (k as f64 + 0.5) * y;
            let even = if k % 2 == 0 { k } else { k + 1 };
            let (r, q) = remquo(x, y);
            assert_eq!(r, x - even as f64 * y, "remquo({x}, {y})");
            // glibc's bits: trunc(x / y) mod 8, plus 1 when rounded up.
            let bits = (k & 7) + (even - k);
            assert_eq!(q, bits as i32, "remquo({x}, {y}) quotient");
            let (rn, qn) = remquo(-x, y);
            assert_eq!(rn, -r, "remquo({}, {y})", -x);
            assert_eq!(qn, -(bits as i32), "remquo({}, {y}) quotient", -x);
        }
    }

    #[test]
    fn remquo_huge_and_tiny_ratio_values() {
        assert_eq!(remquo(f64::MAX, f64::MIN_POSITIVE), (0.0, 0));
        let (r, q) = remquo(-f64::MAX, f64::MIN_POSITIVE);
        assert_eq!((r.to_bits(), q), ((-0.0f64).to_bits(), 0));
        assert_eq!(remquo(1e-300, 1e300), (1e-300, 0));
        assert_eq!(remquo(-1e-300, 1e300).0.to_bits(), (-1e-300f64).to_bits());
        assert_eq!(remquo(5.3, 2.1).1, 3);
        assert_eq!(remquo(1e6, 3.0), (1.0, 5));
        assert_eq!(remquo(7.0, 2.0), (-1.0, 4));
        assert_eq!(remquo(-7.0, 2.0), (1.0, -4));
        assert_eq!(remquo(7.0, -2.0), (-1.0, -4));
        // |x| just above |y|/2 (gap -1) and exactly |y|/2 (tie -> quotient 0).
        assert_eq!(remquo(1.5, 2.0), (-0.5, 1));
        assert_eq!(remquo(1.0, 2.0), (1.0, 0));
        // Subnormal gap -1 cases (x just above y/2 and at tie).
        let sub = f64::from_bits(1);
        assert_eq!(remquo(3.0 * sub, 4.0 * sub), (-sub, 1));
        assert_eq!(remquo(2.0 * sub, 4.0 * sub), (2.0 * sub, 0));
        // Infinite divisor: remainder is x, quotient 0.
        for x in [f64::MAX, -f64::MAX, 1e308, 1.0, -0.0, f64::MIN_POSITIVE] {
            for y in [f64::INFINITY, f64::NEG_INFINITY] {
                let (r, q) = remquo(x, y);
                assert_eq!((r.to_bits(), q), (x.to_bits(), 0), "remquo({x:e}, {y})");
            }
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn div_shifted_matches_chunked_division() {
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        for d in 1..=FAST_MAX_GAP as u32 {
            for _ in 0..2_000 {
                let m = (xorshift(&mut state) & ((1u64 << 52) - 1)) | (1u64 << 52);
                let r = xorshift(&mut state) % m;
                assert_eq!(
                    div_shifted(r, d, m),
                    div_shifted_chunked(r, d, m),
                    "r={r} d={d} m={m}"
                );
            }
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn remquo_raises_no_ieee_flags() {
        use crate::math::test_fenv::with_ieee_flags;
        use core::hint::black_box;

        let tiny = f64::MIN_POSITIVE;
        let sub = f64::from_bits(1);
        let fixed = [
            (5.3, 2.1),
            (7.0, 2.0),
            (1e6, 3.0),
            (1.5, 2.0),
            (f64::MAX, tiny),
            (-f64::MAX, tiny),
            (f64::MAX, -tiny),
            (1e300, 1e-300),
            (1e-300, 1e300),
            (f64::MAX, 3.0),
            (f64::MAX, f64::MAX),
            (1.0, sub),
            (3.0 * sub, 2.0 * sub),
            (3.0 * sub, 4.0 * sub),
            (sub, tiny),
            (0.0, 1.0),
            (-0.0, tiny),
            (f64::MAX, f64::INFINITY),
            (-f64::MAX, f64::NEG_INFINITY),
            (1e308, f64::INFINITY),
        ];
        let mut state = 0x0123_4567_89ab_cdefu64;
        let random = core::iter::repeat_with(move || gap_pair(&mut state)).take(10_000);
        for (x, y) in fixed.into_iter().chain(random) {
            let ((r, q), raised) = with_ieee_flags(|| remquo(black_box(x), black_box(y)));
            assert_eq!(
                raised, 0,
                "remquo({x:e}, {y:e}) = ({r:e}, {q}) raised MXCSR flags {raised:#08b}"
            );
        }
    }
}
