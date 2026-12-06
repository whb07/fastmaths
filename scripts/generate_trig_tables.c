/*
 * MPFR generator for fastmaths's trigonometric lookup tables, polynomials,
 * and Payne-Hanek constants (pi/64 direct reduction + 64-bit integer 2/pi).
 *
 * Build & run:
 *   cc -O2 scripts/generate_trig_tables.c -lmpfr -lgmp -lm -o /tmp/generate-trig
 *   /tmp/generate-trig > src/math/trig_data.rs
 */

#include <math.h>
#include <mpfr.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PREC 2048

static uint64_t f64_to_bits(double x) {
    uint64_t u;
    memcpy(&u, &x, sizeof(u));
    return u;
}

static double bits_to_f64(uint64_t u) {
    double x;
    memcpy(&x, &u, sizeof(x));
    return x;
}

/* Round an MPFR value to f64 with only the top `keep_bits` significant bits
 * nonzero (bottom 53 - keep_bits mantissa bits zeroed, rounded to nearest). */
static double mpfr_to_f64_trunc(const mpfr_t x, int keep_bits) {
    mpfr_t t;
    mpfr_init2(t, keep_bits);
    mpfr_set(t, x, MPFR_RNDN);
    double d = mpfr_get_d(t, MPFR_RNDN);
    mpfr_clear(t);
    return d;
}

/* Split an MPFR value into (hi, lo) double-double in f64. */
static void mpfr_to_dd(const mpfr_t x, double *hi, double *lo) {
    mpfr_t rem;
    mpfr_init2(rem, PREC);
    *hi = mpfr_get_d(x, MPFR_RNDN);
    mpfr_set_d(rem, *hi, MPFR_RNDN);
    mpfr_sub(rem, x, rem, MPFR_RNDN);
    *lo = mpfr_get_d(rem, MPFR_RNDN);
    mpfr_clear(rem);
}

/* Solve an n x n linear system A * c = b in high-precision MPFR (Gaussian
 * elimination with partial pivoting). */
static void solve_linear(int n, mpfr_t *A, mpfr_t *b, mpfr_t *c) {
    mpfr_t tmp, factor, best;
    mpfr_init2(tmp, PREC);
    mpfr_init2(factor, PREC);
    mpfr_init2(best, PREC);

    for (int col = 0; col < n; col++) {
        int pivot = col;
        mpfr_abs(best, A[col * n + col], MPFR_RNDN);
        for (int row = col + 1; row < n; row++) {
            mpfr_abs(tmp, A[row * n + col], MPFR_RNDN);
            if (mpfr_cmp(tmp, best) > 0) {
                mpfr_set(best, tmp, MPFR_RNDN);
                pivot = row;
            }
        }
        if (pivot != col) {
            for (int j = col; j < n; j++) {
                mpfr_swap(A[col * n + j], A[pivot * n + j]);
            }
            mpfr_swap(b[col], b[pivot]);
        }
        for (int row = col + 1; row < n; row++) {
            mpfr_div(factor, A[row * n + col], A[col * n + col], MPFR_RNDN);
            for (int j = col; j < n; j++) {
                mpfr_mul(tmp, factor, A[col * n + j], MPFR_RNDN);
                mpfr_sub(A[row * n + j], A[row * n + j], tmp, MPFR_RNDN);
            }
            mpfr_mul(tmp, factor, b[col], MPFR_RNDN);
            mpfr_sub(b[row], b[row], tmp, MPFR_RNDN);
        }
    }

    for (int i = n - 1; i >= 0; i--) {
        mpfr_set(tmp, b[i], MPFR_RNDN);
        for (int j = i + 1; j < n; j++) {
            mpfr_mul(factor, A[i * n + j], c[j], MPFR_RNDN);
            mpfr_sub(tmp, tmp, factor, MPFR_RNDN);
        }
        mpfr_div(c[i], tmp, A[i * n + i], MPFR_RNDN);
    }

    mpfr_clear(tmp);
    mpfr_clear(factor);
    mpfr_clear(best);
}

/* Fit an even-power polynomial P(u) = sum_{k=0..deg-1} c[k] * u^k on
 * u in [0, h^2] at Chebyshev nodes of [0, h^2]. */
typedef void (*target_fn)(mpfr_t out, const mpfr_t r);

static void fit_even_chebyshev(int deg, const mpfr_t h, target_fn fn, double *coeffs_out) {
    mpfr_t pi, h2, angle, cs, u, r, powu;
    mpfr_init2(pi, PREC);
    mpfr_init2(h2, PREC);
    mpfr_init2(angle, PREC);
    mpfr_init2(cs, PREC);
    mpfr_init2(u, PREC);
    mpfr_init2(r, PREC);
    mpfr_init2(powu, PREC);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_mul(h2, h, h, MPFR_RNDN);

    mpfr_t *A = calloc(deg * deg, sizeof(mpfr_t));
    mpfr_t *b = calloc(deg, sizeof(mpfr_t));
    mpfr_t *c = calloc(deg, sizeof(mpfr_t));
    for (int i = 0; i < deg * deg; i++) mpfr_init2(A[i], PREC);
    for (int i = 0; i < deg; i++) {
        mpfr_init2(b[i], PREC);
        mpfr_init2(c[i], PREC);
    }

    for (int i = 0; i < deg; i++) {
        /* Chebyshev node on [0, h^2]: u_i = (h^2 / 2) * (1 - cos((2i+1)*pi/(2*deg))) */
        mpfr_mul_ui(angle, pi, (unsigned long)(2 * i + 1), MPFR_RNDN);
        mpfr_div_ui(angle, angle, (unsigned long)(2 * deg), MPFR_RNDN);
        mpfr_cos(cs, angle, MPFR_RNDN);
        mpfr_ui_sub(u, 1, cs, MPFR_RNDN);
        mpfr_mul(u, u, h2, MPFR_RNDN);
        mpfr_div_ui(u, u, 2, MPFR_RNDN);
        mpfr_sqrt(r, u, MPFR_RNDN);

        fn(b[i], r);
        mpfr_set_ui(powu, 1, MPFR_RNDN);
        for (int j = 0; j < deg; j++) {
            mpfr_set(A[i * deg + j], powu, MPFR_RNDN);
            mpfr_mul(powu, powu, u, MPFR_RNDN);
        }
    }

    solve_linear(deg, A, b, c);
    for (int i = 0; i < deg; i++) {
        coeffs_out[i] = mpfr_get_d(c[i], MPFR_RNDN);
    }

    for (int i = 0; i < deg * deg; i++) mpfr_clear(A[i]);
    for (int i = 0; i < deg; i++) {
        mpfr_clear(b[i]);
        mpfr_clear(c[i]);
    }
    free(A);
    free(b);
    free(c);
    mpfr_clear(pi);
    mpfr_clear(h2);
    mpfr_clear(angle);
    mpfr_clear(cs);
    mpfr_clear(u);
    mpfr_clear(r);
    mpfr_clear(powu);
}

/* (sin(r) - r) / r^3 */
static void fn_sin_tail(mpfr_t out, const mpfr_t r) {
    mpfr_t s, r3;
    mpfr_init2(s, PREC);
    mpfr_init2(r3, PREC);
    mpfr_sin(s, r, MPFR_RNDN);
    mpfr_sub(s, s, r, MPFR_RNDN);
    mpfr_mul(r3, r, r, MPFR_RNDN);
    mpfr_mul(r3, r3, r, MPFR_RNDN);
    mpfr_div(out, s, r3, MPFR_RNDN);
    mpfr_clear(s);
    mpfr_clear(r3);
}

/* (cos(r) - 1 + 0.5*r^2) / r^4 */
static void fn_cos_tail(mpfr_t out, const mpfr_t r) {
    mpfr_t c, r2, r4, half_r2;
    mpfr_init2(c, PREC);
    mpfr_init2(r2, PREC);
    mpfr_init2(r4, PREC);
    mpfr_init2(half_r2, PREC);
    mpfr_cos(c, r, MPFR_RNDN);
    mpfr_sub_ui(c, c, 1, MPFR_RNDN);
    mpfr_mul(r2, r, r, MPFR_RNDN);
    mpfr_div_ui(half_r2, r2, 2, MPFR_RNDN);
    mpfr_add(c, c, half_r2, MPFR_RNDN);
    mpfr_mul(r4, r2, r2, MPFR_RNDN);
    mpfr_div(out, c, r4, MPFR_RNDN);
    mpfr_clear(c);
    mpfr_clear(r2);
    mpfr_clear(r4);
    mpfr_clear(half_r2);
}

/* (tan(r) - r) / r^3 */
static void fn_tan_tail(mpfr_t out, const mpfr_t r) {
    mpfr_t t, r3;
    mpfr_init2(t, PREC);
    mpfr_init2(r3, PREC);
    mpfr_tan(t, r, MPFR_RNDN);
    mpfr_sub(t, t, r, MPFR_RNDN);
    mpfr_mul(r3, r, r, MPFR_RNDN);
    mpfr_mul(r3, r3, r, MPFR_RNDN);
    mpfr_div(out, t, r3, MPFR_RNDN);
    mpfr_clear(t);
    mpfr_clear(r3);
}

int main(void) {
    mpfr_t pi, step, inv_step, h, rem, t, ang, s, c, two_over_pi;
    mpfr_init2(pi, PREC);
    mpfr_init2(step, PREC);
    mpfr_init2(inv_step, PREC);
    mpfr_init2(h, PREC);
    mpfr_init2(rem, PREC);
    mpfr_init2(t, PREC);
    mpfr_init2(ang, PREC);
    mpfr_init2(s, PREC);
    mpfr_init2(c, PREC);
    mpfr_init2(two_over_pi, PREC);

    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_div_ui(step, pi, 64, MPFR_RNDN);
    mpfr_ui_div(inv_step, 64, pi, MPFR_RNDN);
    /* Slightly above pi/128 to cover rounding margin at the boundary */
    mpfr_div_ui(h, pi, 128, MPFR_RNDN);
    mpfr_mul_d(h, h, 1.0005, MPFR_RNDN);

    double inv_step_d = mpfr_get_d(inv_step, MPFR_RNDN);
    double step_hi = mpfr_to_f64_trunc(step, 32);
    mpfr_set_d(t, step_hi, MPFR_RNDN);
    mpfr_sub(rem, step, t, MPFR_RNDN);
    double step_mid = mpfr_to_f64_trunc(rem, 32);
    mpfr_set_d(t, step_mid, MPFR_RNDN);
    mpfr_sub(rem, rem, t, MPFR_RNDN);
    double step_lo = mpfr_get_d(rem, MPFR_RNDN);

    double step_f_hi, step_f_lo;
    mpfr_to_dd(step, &step_f_hi, &step_f_lo);

    double sin_c[3], cos_c[2], tan_c[4];
    fit_even_chebyshev(3, h, fn_sin_tail, sin_c);
    fit_even_chebyshev(2, h, fn_cos_tail, cos_c);
    fit_even_chebyshev(4, h, fn_tan_tail, tan_c);

    /* Verify max approximation errors on [0, pi/128] */
    double max_sin_rel = 0.0, max_cos_abs = 0.0, max_tan_rel = 0.0;
    mpfr_t half_step, r, exact, approx, diff;
    mpfr_init2(half_step, PREC);
    mpfr_init2(r, PREC);
    mpfr_init2(exact, PREC);
    mpfr_init2(approx, PREC);
    mpfr_init2(diff, PREC);
    mpfr_div_ui(half_step, pi, 128, MPFR_RNDN);
    for (int i = 1; i <= 4096; i++) {
        mpfr_mul_ui(r, half_step, (unsigned long)i, MPFR_RNDN);
        mpfr_div_ui(r, r, 4096, MPFR_RNDN);
        double rd = mpfr_get_d(r, MPFR_RNDN);
        double r2 = rd * rd;
        double ps = rd + rd * r2 * (sin_c[0] + r2 * (sin_c[1] + r2 * sin_c[2]));
        double pc = 1.0 + r2 * (-0.5 + r2 * (cos_c[0] + r2 * cos_c[1]));
        double pt = rd + rd * r2 * (tan_c[0] + r2 * (tan_c[1] + r2 * (tan_c[2] + r2 * tan_c[3])));
        mpfr_set_d(r, rd, MPFR_RNDN);

        mpfr_sin(exact, r, MPFR_RNDN);
        mpfr_set_d(approx, ps, MPFR_RNDN);
        mpfr_sub(diff, exact, approx, MPFR_RNDN);
        mpfr_div(diff, diff, exact, MPFR_RNDN);
        mpfr_abs(diff, diff, MPFR_RNDN);
        double er = mpfr_get_d(diff, MPFR_RNDN);
        if (er > max_sin_rel) max_sin_rel = er;

        mpfr_cos(exact, r, MPFR_RNDN);
        mpfr_set_d(approx, pc, MPFR_RNDN);
        mpfr_sub(diff, exact, approx, MPFR_RNDN);
        mpfr_abs(diff, diff, MPFR_RNDN);
        double ec = mpfr_get_d(diff, MPFR_RNDN);
        if (ec > max_cos_abs) max_cos_abs = ec;

        mpfr_tan(exact, r, MPFR_RNDN);
        mpfr_set_d(approx, pt, MPFR_RNDN);
        mpfr_sub(diff, exact, approx, MPFR_RNDN);
        mpfr_div(diff, diff, exact, MPFR_RNDN);
        mpfr_abs(diff, diff, MPFR_RNDN);
        double et = mpfr_get_d(diff, MPFR_RNDN);
        if (et > max_tan_rel) max_tan_rel = et;
    }
    fprintf(stderr, "Check poly errors on [0, pi/128] (including f64 eval):\n");
    fprintf(stderr, "  sin rel <= %.3e, cos abs <= %.3e, tan rel <= %.3e\n",
            max_sin_rel, max_cos_abs, max_tan_rel);

    /* Emit Rust source */
    printf("//! Lookup tables and constants for trigonometric routines (sin, cos, sincos, tan).\n");
    printf("//!\n");
    printf("//! Generated directly with MPFR by `scripts/generate_trig_tables.c`.\n\n");

    printf("/// `64 / pi` rounded to nearest f64.\n");
    printf("pub(super) const INV_STEP: f64 = f64::from_bits(0x%016lx);\n", f64_to_bits(inv_step_d));
    printf("/// `pi / 64` split into exact 32-bit `STEP_HI`, 32-bit `STEP_MID`, and 53-bit `STEP_LO`.\n");
    printf("pub(super) const STEP_HI: f64 = f64::from_bits(0x%016lx);\n", f64_to_bits(step_hi));
    printf("pub(super) const STEP_MID: f64 = f64::from_bits(0x%016lx);\n", f64_to_bits(step_mid));
    printf("pub(super) const STEP_LO: f64 = f64::from_bits(0x%016lx);\n", f64_to_bits(step_lo));
    printf("/// Full double-double `pi / 64 = STEP_F_HI + STEP_F_LO`.\n");
    printf("pub(super) const STEP_F_HI: f64 = f64::from_bits(0x%016lx);\n", f64_to_bits(step_f_hi));
    printf("pub(super) const STEP_F_LO: f64 = f64::from_bits(0x%016lx);\n", f64_to_bits(step_f_lo));
    printf("/// `pi / 128` rounded up slightly for directed-mode range clamping.\n");
    printf("pub(super) const HALF_STEP: f64 = f64::from_bits(0x%016lx);\n\n",
           f64_to_bits(mpfr_get_d(half_step, MPFR_RNDU)));

    printf("/// Minimax coefficients for `(sin(r) - r) / r^3` on `|r| <= pi/128`.\n");
    printf("pub(super) const SIN_C3: f64 = f64::from_bits(0x%016lx);\n", f64_to_bits(sin_c[0]));
    printf("pub(super) const SIN_C5: f64 = f64::from_bits(0x%016lx);\n", f64_to_bits(sin_c[1]));
    printf("pub(super) const SIN_C7: f64 = f64::from_bits(0x%016lx);\n\n", f64_to_bits(sin_c[2]));

    printf("/// Minimax coefficients for `(cos(r) - 1 + 0.5*r^2) / r^4` on `|r| <= pi/128`.\n");
    printf("pub(super) const COS_C4: f64 = f64::from_bits(0x%016lx);\n", f64_to_bits(cos_c[0]));
    printf("pub(super) const COS_C6: f64 = f64::from_bits(0x%016lx);\n\n", f64_to_bits(cos_c[1]));

    printf("/// Minimax coefficients for `(tan(r) - r) / r^3` on `|r| <= pi/128`.\n");
    printf("pub(super) const TAN_C3: f64 = f64::from_bits(0x%016lx);\n", f64_to_bits(tan_c[0]));
    printf("pub(super) const TAN_C5: f64 = f64::from_bits(0x%016lx);\n", f64_to_bits(tan_c[1]));
    printf("pub(super) const TAN_C7: f64 = f64::from_bits(0x%016lx);\n", f64_to_bits(tan_c[2]));
    printf("pub(super) const TAN_C9: f64 = f64::from_bits(0x%016lx);\n\n", f64_to_bits(tan_c[3]));

    /* 32-byte aligned table of [sin_hi, sin_lo, cos_hi, cos_lo] for j*pi/64, j = 0..64 */
    printf("#[repr(C, align(32))]\n");
    printf("pub(super) struct SinCos64Table(pub [[f64; 4]; 64]);\n\n");
    printf("/// Double-double `(sin(j*pi/64), cos(j*pi/64))` for `j = 0..64`.\n");
    printf("pub(super) static SINCOS64: SinCos64Table = SinCos64Table([\n");
    for (int j = 0; j < 64; j++) {
        double sh, sl, ch, cl;
        if (j == 0) {
            sh = 0.0; sl = 0.0; ch = 1.0; cl = 0.0;
        } else if (j == 32) {
            sh = 1.0; sl = 0.0; ch = 0.0; cl = 0.0;
        } else {
            mpfr_mul_ui(ang, step, (unsigned long)j, MPFR_RNDN);
            mpfr_sin_cos(s, c, ang, MPFR_RNDN);
            mpfr_to_dd(s, &sh, &sl);
            mpfr_to_dd(c, &ch, &cl);
        }
        printf("    [\n");
        printf("        f64::from_bits(0x%016lx),\n", f64_to_bits(sh));
        printf("        f64::from_bits(0x%016lx),\n", f64_to_bits(sl));
        printf("        f64::from_bits(0x%016lx),\n", f64_to_bits(ch));
        printf("        f64::from_bits(0x%016lx),\n", f64_to_bits(cl));
        printf("    ],\n");
    }
    printf("]);\n\n");

    /* 2/pi binary expansion in 64-bit chunks, preceded by one 0 word for uniform indexing. */
    mpfr_ui_div(two_over_pi, 2, pi, MPFR_RNDN);
    printf("/// Binary expansion of `2 / pi` in 64-bit big-endian words, with one leading\n");
    printf("/// zero word so `bit_pos = biased_exp - 1013` is non-negative for all `|x| >= 2^-10`.\n");
    printf("pub(super) const TWO_OVER_PI_U64: [u64; 24] = [\n");
    printf("    0x0000_0000_0000_0000,\n");
    mpfr_t cur, two32, chunk;
    mpfr_init2(cur, PREC);
    mpfr_init2(two32, PREC);
    mpfr_init2(chunk, PREC);
    mpfr_set(cur, two_over_pi, MPFR_RNDN);
    mpfr_set_ui_2exp(two32, 1, 32, MPFR_RNDN);
    for (int i = 1; i < 24; i++) {
        mpfr_mul(cur, cur, two32, MPFR_RNDN);
        mpfr_floor(chunk, cur);
        uint64_t hi = (uint64_t)mpfr_get_ui(chunk, MPFR_RNDZ);
        mpfr_sub(cur, cur, chunk, MPFR_RNDN);

        mpfr_mul(cur, cur, two32, MPFR_RNDN);
        mpfr_floor(chunk, cur);
        uint64_t lo = (uint64_t)mpfr_get_ui(chunk, MPFR_RNDZ);
        mpfr_sub(cur, cur, chunk, MPFR_RNDN);

        uint64_t w = (hi << 32) | lo;
        printf("    0x%04x_%04x_%04x_%04x,\n",
               (unsigned)((w >> 48) & 0xffff),
               (unsigned)((w >> 32) & 0xffff),
               (unsigned)((w >> 16) & 0xffff),
               (unsigned)(w & 0xffff));
    }
    printf("];\n");

    mpfr_clear(cur);
    mpfr_clear(two32);
    mpfr_clear(chunk);
    mpfr_clear(half_step);
    mpfr_clear(r);
    mpfr_clear(exact);
    mpfr_clear(approx);
    mpfr_clear(diff);
    mpfr_clear(pi);
    mpfr_clear(step);
    mpfr_clear(inv_step);
    mpfr_clear(h);
    mpfr_clear(rem);
    mpfr_clear(t);
    mpfr_clear(ang);
    mpfr_clear(s);
    mpfr_clear(c);
    mpfr_clear(two_over_pi);
    return 0;
}
