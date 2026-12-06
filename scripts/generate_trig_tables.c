/* Generate the sin/cos/tan lookup tables and polynomial constants with MPFR.
 *
 * Build:
 *   cc -O2 scripts/generate_trig_tables.c -lmpfr -lgmp -lm -o generate-trig
 * Usage:
 *   ./generate-trig sincos > src/math/sincos_tab.rs
 *   ./generate-trig tan    > src/math/tan_tables.rs
 *   ./generate-trig trig   # prints constants and TOVERP for src/math/trig.rs
 */
#include <inttypes.h>
#include <math.h>
#include <mpfr.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PREC 512
#define PI_PREC 2048

static uint64_t d2u(double x) {
    uint64_t u;
    memcpy(&u, &x, sizeof u);
    return u;
}

static double u2d(uint64_t u) {
    double x;
    memcpy(&x, &u, sizeof x);
    return x;
}

static void print_f64_bits(const char *indent, const char *name, double x) {
    printf("%sconst %s: f64 = f64::from_bits(0x%016" PRIx64 ");\n", indent, name, d2u(x));
}

/* Fit polynomial of degree n-1 to f(u) on [0, umax] via Chebyshev nodes in
 * 512-bit MPFR, returning monomial coefficients c[0..n-1]. */
typedef void (*eval_fn)(mpfr_t out, const mpfr_t u);

static void chebyshev_fit(eval_fn f, double umax_d, int n, double *coeffs_out, double *max_err_out) {
    mpfr_t xs[8], ys[8], dd[8], poly[8], tmp_poly[8], pi, umax, t, v;
    mpfr_inits2(PREC, pi, umax, t, v, (mpfr_ptr)0);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_set_d(umax, umax_d, MPFR_RNDN);

    for (int k = 0; k < n; k++) {
        mpfr_inits2(PREC, xs[k], ys[k], dd[k], poly[k], tmp_poly[k], (mpfr_ptr)0);
        /* Chebyshev node mapped to [0, umax]: (umax/2) * (1 + cos((2k+1)*pi/(2n))) */
        mpfr_mul_ui(t, pi, (unsigned long)(2 * k + 1), MPFR_RNDN);
        mpfr_div_ui(t, t, (unsigned long)(2 * n), MPFR_RNDN);
        mpfr_cos(t, t, MPFR_RNDN);
        mpfr_add_ui(t, t, 1, MPFR_RNDN);
        mpfr_mul(xs[k], t, umax, MPFR_RNDN);
        mpfr_div_2ui(xs[k], xs[k], 1, MPFR_RNDN);
        f(ys[k], xs[k]);
        mpfr_set(dd[k], ys[k], MPFR_RNDN);
    }

    /* Newton divided differences */
    for (int j = 1; j < n; j++) {
        for (int k = n - 1; k >= j; k--) {
            mpfr_sub(t, dd[k], dd[k - 1], MPFR_RNDN);
            mpfr_sub(v, xs[k], xs[k - j], MPFR_RNDN);
            mpfr_div(dd[k], t, v, MPFR_RNDN);
        }
    }

    /* Convert Newton form to monomial basis c[0..n-1] */
    for (int i = 0; i < n; i++) mpfr_set_ui(poly[i], 0, MPFR_RNDN);
    for (int k = n - 1; k >= 0; k--) {
        for (int i = 0; i < n; i++) mpfr_set(tmp_poly[i], poly[i], MPFR_RNDN);
        for (int i = n - 1; i >= 1; i--) {
            mpfr_mul(t, tmp_poly[i], xs[k], MPFR_RNDN);
            mpfr_sub(poly[i], tmp_poly[i - 1], t, MPFR_RNDN);
        }
        mpfr_mul(t, tmp_poly[0], xs[k], MPFR_RNDN);
        mpfr_sub(poly[0], dd[k], t, MPFR_RNDN);
    }

    for (int i = 0; i < n; i++) {
        coeffs_out[i] = mpfr_get_d(poly[i], MPFR_RNDN);
    }

    /* Verify max approximation error across 2000 sample points on [0, umax] */
    double max_err = 0.0;
    for (int s = 1; s <= 2000; s++) {
        mpfr_mul_ui(t, umax, (unsigned long)s, MPFR_RNDN);
        mpfr_div_ui(t, t, 2000, MPFR_RNDN);
        f(v, t);
        mpfr_t acc;
        mpfr_init2(acc, PREC);
        mpfr_set_d(acc, coeffs_out[n - 1], MPFR_RNDN);
        for (int i = n - 2; i >= 0; i--) {
            mpfr_mul(acc, acc, t, MPFR_RNDN);
            mpfr_add_d(acc, acc, coeffs_out[i], MPFR_RNDN);
        }
        mpfr_sub(acc, acc, v, MPFR_RNDN);
        double err = fabs(mpfr_get_d(acc, MPFR_RNDN));
        if (err > max_err) max_err = err;
        mpfr_clear(acc);
    }
    *max_err_out = max_err;

    for (int k = 0; k < n; k++) {
        mpfr_clears(xs[k], ys[k], dd[k], poly[k], tmp_poly[k], (mpfr_ptr)0);
    }
    mpfr_clears(pi, umax, t, v, (mpfr_ptr)0);
}

/* (sin(sqrt(u)) - sqrt(u)) / (u * sqrt(u)) */
static void eval_sin_rem(mpfr_t out, const mpfr_t u) {
    mpfr_t x, s;
    mpfr_inits2(PREC, x, s, (mpfr_ptr)0);
    mpfr_sqrt(x, u, MPFR_RNDN);
    mpfr_sin(s, x, MPFR_RNDN);
    mpfr_sub(s, s, x, MPFR_RNDN);
    mpfr_mul(x, x, u, MPFR_RNDN);
    mpfr_div(out, s, x, MPFR_RNDN);
    mpfr_clears(x, s, (mpfr_ptr)0);
}

/* (1 - cos(sqrt(u))) / u */
static void eval_cos_rem(mpfr_t out, const mpfr_t u) {
    mpfr_t x, c;
    mpfr_inits2(PREC, x, c, (mpfr_ptr)0);
    mpfr_sqrt(x, u, MPFR_RNDN);
    mpfr_cos(c, x, MPFR_RNDN);
    mpfr_ui_sub(c, 1, c, MPFR_RNDN);
    mpfr_div(out, c, u, MPFR_RNDN);
    mpfr_clears(x, c, (mpfr_ptr)0);
}

/* (tan(sqrt(u)) - sqrt(u)) / (u * sqrt(u)) */
static void eval_tan_rem(mpfr_t out, const mpfr_t u) {
    mpfr_t x, t;
    mpfr_inits2(PREC, x, t, (mpfr_ptr)0);
    mpfr_sqrt(x, u, MPFR_RNDN);
    mpfr_tan(t, x, MPFR_RNDN);
    mpfr_sub(t, t, x, MPFR_RNDN);
    mpfr_mul(x, x, u, MPFR_RNDN);
    mpfr_div(out, t, x, MPFR_RNDN);
    mpfr_clears(x, t, (mpfr_ptr)0);
}

static void generate_sincos(void) {
    mpfr_t x, s, c, rem;
    mpfr_inits2(PREC, x, s, c, rem, (mpfr_ptr)0);

    puts("//! Precomputed sin/cos table at multiples of 1/128.");
    puts("//!");
    puts("//! Generated with MPFR by `scripts/generate_trig_tables.c` (`./generate-trig sincos`).");
    puts("//! Entry `k` (`0 <= k < 110`) stores `(sin_hi, sin_lo, cos_hi, cos_lo)` for `x = k / 128`.");
    puts("");
    puts("pub(super) const SINCOS_TAB: [f64; 440] = [");
    for (unsigned k = 0; k < 110; k++) {
        mpfr_set_ui(x, k, MPFR_RNDN);
        mpfr_div_2ui(x, x, 7, MPFR_RNDN);
        mpfr_sin_cos(s, c, x, MPFR_RNDN);

        double sn = mpfr_get_d(s, MPFR_RNDN);
        mpfr_sub_d(rem, s, sn, MPFR_RNDN);
        double ssn = mpfr_get_d(rem, MPFR_RNDN);

        double cs = mpfr_get_d(c, MPFR_RNDN);
        mpfr_sub_d(rem, c, cs, MPFR_RNDN);
        double ccs = mpfr_get_d(rem, MPFR_RNDN);

        printf("    f64::from_bits(0x%016" PRIx64 "), f64::from_bits(0x%016" PRIx64 "),\n",
               d2u(sn), d2u(ssn));
        printf("    f64::from_bits(0x%016" PRIx64 "), f64::from_bits(0x%016" PRIx64 "),\n",
               d2u(cs), d2u(ccs));
    }
    puts("];");
    mpfr_clears(x, s, c, rem, (mpfr_ptr)0);
}

/* Convert fractional part of value/ulp into 64-bit unsigned fixed point
 * where 2^64 == 1 ULP, so signed distance to nearest integer is |(int64_t)q| / 2^64. */
static uint64_t to_frac_u64(const mpfr_t val, int ulp_exp) {
    mpfr_t q, r;
    mpfr_inits2(PREC, q, r, (mpfr_ptr)0);
    mpfr_mul_2si(q, val, -ulp_exp, MPFR_RNDN);
    mpfr_floor(r, q);
    mpfr_sub(q, q, r, MPFR_RNDN);
    mpfr_mul_2ui(q, q, 64, MPFR_RNDN);
    mpfr_rint(q, q, MPFR_RNDN);
    uint64_t out = (uint64_t)mpfr_get_uj(q, MPFR_RNDN);
    mpfr_clears(q, r, (mpfr_ptr)0);
    return out;
}

static void generate_tan(void) {
    double d_coeffs[5], e_coeffs[2], d_err, e_err;
    /* Small-angle polynomial for |x| <= 15.5/256 = 0.060546875 */
    double g2 = 15.5 / 256.0;
    chebyshev_fit(eval_tan_rem, g2 * g2, 5, d_coeffs, &d_err);
    /* Table-tail polynomial for |z| <= 1/512 + 1e-6 */
    double zmax = (1.0 / 512.0) + 1e-6;
    chebyshev_fit(eval_tan_rem, zmax * zmax, 2, e_coeffs, &e_err);

    fprintf(stderr, "tan D3..D11 max poly err on [0, %.6f]: %.3e (x^3*err <= %.3e)\n",
            g2, d_err, g2 * g2 * g2 * d_err);
    fprintf(stderr, "tan E0..E1  max poly err on [0, %.6f]: %.3e (z^3*err <= %.3e)\n",
            zmax, e_err, zmax * zmax * zmax * e_err);

    puts("//! Precomputed tan/cot accurate-table points and polynomial coefficients.");
    puts("//!");
    puts("//! Generated with MPFR by `scripts/generate_trig_tables.c` (`./generate-trig tan`).");
    puts("//! Entry `idx` (`0 <= idx < 186`) stores `(x_i, tan(x_i), cot(x_i))` for a binary64");
    puts("//! point `x_i` within `2^-29` of `(idx + 16) / 256` chosen so both `tan(x_i)` and");
    puts("//! `cot(x_i)` are simultaneously close to exact binary64 values.");
    puts("");
    print_f64_bits("pub(super) ", "TAN_D3", d_coeffs[0]);
    print_f64_bits("pub(super) ", "TAN_D5", d_coeffs[1]);
    print_f64_bits("pub(super) ", "TAN_D7", d_coeffs[2]);
    print_f64_bits("pub(super) ", "TAN_D9", d_coeffs[3]);
    print_f64_bits("pub(super) ", "TAN_D11", d_coeffs[4]);
    print_f64_bits("pub(super) ", "TAN_E0", e_coeffs[0]);
    print_f64_bits("pub(super) ", "TAN_E1", e_coeffs[1]);
    /* |x| <= 2^-27: x^3/3 < 2^-82 << ulp(x)/2 */
    print_f64_bits("pub(super) ", "TAN_G1", ldexp(1.0, -27));
    print_f64_bits("pub(super) ", "TAN_G2", g2);
    /* Covers [0, pi/4] while staying strictly below 201.5 / 256 */
    print_f64_bits("pub(super) ", "TAN_G3", 201.4 / 256.0);
    print_f64_bits("pub(super) ", "TAN_GY2", g2);
    puts("");
    puts("pub(super) const TAN_XFG: [[f64; 3]; 186] = [");

    mpfr_t xm, tm, gm, dt, dg, diff;
    mpfr_inits2(PREC, xm, tm, gm, dt, dg, diff, (mpfr_ptr)0);

    double worst_bin_err = 0.0;
    double worst_dx = 0.0;

    /* Search +-2^21 steps around (idx + 16) / 256 using 64-bit linear stepping
     * in blocks of 4096 steps (where quadratic term < 2^-75 * |f|), verifying
     * candidates in 512-bit MPFR. */
    const int64_t BLOCK = 4096;
    const int64_t HALF_BLOCKS = 2048; /* +-2048 * 4096 = +-8,388,608 steps (~+-2^-29 * c) */
    const uint64_t SCREEN = (UINT64_C(1) << 55); /* ~2^-9 ULP screen */

    for (int idx = 0; idx < 186; idx++) {
        double center = (double)(idx + 16) / 256.0;
        uint64_t cbits = d2u(center);
        int exp_x = (int)((cbits >> 52) & 0x7ff) - 1023;
        double ulp_x = ldexp(1.0, exp_x - 52);

        double best_err = 1.0;
        double best_x = center, best_f = 0.0, best_g = 0.0;

        for (int64_t blk = -HALF_BLOCKS; blk < HALF_BLOCKS; blk++) {
            int64_t start = blk * BLOCK;
            /* Stay strictly in the same binade when stepping downward from a power of 2 */
            if (start < 0 && (cbits & ((UINT64_C(1) << 52) - 1)) == 0) {
                continue;
            }
            uint64_t base_bits = (uint64_t)((int64_t)cbits + start);
            double x0 = u2d(base_bits);
            mpfr_set_d(xm, x0, MPFR_RNDN);
            mpfr_tan(tm, xm, MPFR_RNDN);
            mpfr_ui_div(gm, 1, tm, MPFR_RNDN);

            int ulp_t = (int)mpfr_get_exp(tm) - 53;
            int ulp_g = (int)mpfr_get_exp(gm) - 53;

            /* dt = (1 + tan^2) * ulp_x, dg = -(1 + cot^2) * ulp_x */
            mpfr_mul(dt, tm, tm, MPFR_RNDN);
            mpfr_add_ui(dt, dt, 1, MPFR_RNDN);
            mpfr_mul_d(dt, dt, ulp_x, MPFR_RNDN);

            mpfr_mul(dg, gm, gm, MPFR_RNDN);
            mpfr_add_ui(dg, dg, 1, MPFR_RNDN);
            mpfr_neg(dg, dg, MPFR_RNDN);
            mpfr_mul_d(dg, dg, ulp_x, MPFR_RNDN);

            uint64_t ft = to_frac_u64(tm, ulp_t);
            uint64_t dft = to_frac_u64(dt, ulp_t);
            uint64_t fg = to_frac_u64(gm, ulp_g);
            uint64_t dfg = to_frac_u64(dg, ulp_g);

            for (int64_t j = 0; j < BLOCK; j++) {
                if ((uint64_t)(ft + SCREEN) <= 2 * SCREEN &&
                    (uint64_t)(fg + SCREEN) <= 2 * SCREEN) {
                    double xc = u2d(base_bits + (uint64_t)j);
                    mpfr_set_d(xm, xc, MPFR_RNDN);
                    mpfr_tan(tm, xm, MPFR_RNDN);
                    mpfr_ui_div(gm, 1, tm, MPFR_RNDN);
                    double fd = mpfr_get_d(tm, MPFR_RNDN);
                    double gd = mpfr_get_d(gm, MPFR_RNDN);
                    mpfr_sub_d(diff, tm, fd, MPFR_RNDN);
                    double ef = fabs(mpfr_get_d(diff, MPFR_RNDN)) /
                                ldexp(1.0, (int)mpfr_get_exp(tm) - 53);
                    mpfr_sub_d(diff, gm, gd, MPFR_RNDN);
                    double eg = fabs(mpfr_get_d(diff, MPFR_RNDN)) /
                                ldexp(1.0, (int)mpfr_get_exp(gm) - 53);
                    double e = ef > eg ? ef : eg;
                    if (e < best_err) {
                        best_err = e;
                        best_x = xc;
                        best_f = fd;
                        best_g = gd;
                    }
                }
                ft += dft;
                fg += dfg;
            }
        }
        if (best_err > 1e-3) {
            fprintf(stderr, "WARNING: bin %d (center=%.6f) best_err=%.3e\n", idx, center, best_err);
        }
        if (best_err > worst_bin_err) worst_bin_err = best_err;
        double dx = fabs(best_x - center);
        if (dx > worst_dx) worst_dx = dx;

        puts("    [");
        printf("        f64::from_bits(0x%016" PRIx64 "),\n", d2u(best_x));
        printf("        f64::from_bits(0x%016" PRIx64 "),\n", d2u(best_f));
        printf("        f64::from_bits(0x%016" PRIx64 "),\n", d2u(best_g));
        puts("    ],");
    }
    puts("];");
    fprintf(stderr, "TAN_XFG worst Gal error across 186 bins: %.3e ULP, max |x_i - center|: %.3e\n",
            worst_bin_err, worst_dx);

    mpfr_clears(xm, tm, gm, dt, dg, diff, (mpfr_ptr)0);
}

static void generate_trig_constants(void) {
    double sn[2], cs[3], s[5], sn_err, cs_err, s_err;
    double half_step = 1.0 / 256.0;
    chebyshev_fit(eval_sin_rem, half_step * half_step, 2, sn, &sn_err);
    chebyshev_fit(eval_cos_rem, half_step * half_step, 3, cs, &cs_err);
    chebyshev_fit(eval_sin_rem, 0.126 * 0.126, 5, s, &s_err);

    fprintf(stderr, "SN3..SN5 max poly err: %.3e (x^3*err <= %.3e)\n",
            sn_err, pow(half_step, 3) * sn_err);
    fprintf(stderr, "CS2..CS6 max poly err: %.3e (x^2*err <= %.3e)\n",
            cs_err, pow(half_step, 2) * cs_err);
    fprintf(stderr, "S1..S5   max poly err: %.3e (x^3*err <= %.3e)\n",
            s_err, pow(0.126, 3) * s_err);

    puts("// Generated with MPFR by `scripts/generate_trig_tables.c` (`./generate-trig trig`).");
    print_f64_bits("", "TRIG_SN3", sn[0]);
    print_f64_bits("", "TRIG_SN5", sn[1]);
    print_f64_bits("", "TRIG_CS2", cs[0]);
    print_f64_bits("", "TRIG_CS4", cs[1]);
    print_f64_bits("", "TRIG_CS6", cs[2]);
    puts("");
    print_f64_bits("", "TRIG_S1", s[0]);
    print_f64_bits("", "TRIG_S2", s[1]);
    print_f64_bits("", "TRIG_S3", s[2]);
    print_f64_bits("", "TRIG_S4", s[3]);
    print_f64_bits("", "TRIG_S5", s[4]);
    puts("");

    /* High-precision pi/2 and 2/pi splits from MPFR */
    mpfr_t pi, pio2, rem, inv_pio2, digit;
    mpfr_inits2(PI_PREC, pi, pio2, rem, inv_pio2, digit, (mpfr_ptr)0);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_div_2ui(pio2, pi, 1, MPFR_RNDN);
    mpfr_ui_div(inv_pio2, 2, pi, MPFR_RNDN);

    double hp0 = mpfr_get_d(pio2, MPFR_RNDN);
    mpfr_sub_d(rem, pio2, hp0, MPFR_RNDN);
    double hp1 = mpfr_get_d(rem, MPFR_RNDN);
    mpfr_sub_d(rem, rem, hp1, MPFR_RNDN);
    double hp2 = mpfr_get_d(rem, MPFR_RNDN);

    /* 26-bit chunks of pi/2 for exact Cody-Waite products with 27-bit integers */
    uint64_t mask26 = ~((UINT64_C(1) << 27) - 1);
    mpfr_set(rem, pio2, MPFR_RNDN);
    double mp1 = u2d((d2u(mpfr_get_d(rem, MPFR_RNDN)) + (UINT64_C(1) << 26)) & mask26);
    mpfr_sub_d(rem, rem, mp1, MPFR_RNDN);
    double mp2 = u2d((d2u(mpfr_get_d(rem, MPFR_RNDN)) + (UINT64_C(1) << 26)) & mask26);
    mpfr_sub_d(rem, rem, mp2, MPFR_RNDN);
    double pp3 = u2d((d2u(mpfr_get_d(rem, MPFR_RNDN)) + (UINT64_C(1) << 26)) & mask26);
    mpfr_sub_d(rem, rem, pp3, MPFR_RNDN);
    double pp4 = mpfr_get_d(rem, MPFR_RNDN);

    /* 27-bit-rounded second chunk for HP0 = MP1 + REDUCE_MP2 exact split */
    double reduce_mp2 = hp0 - mp1;

    print_f64_bits("", "TRIG_HP0", hp0);
    print_f64_bits("", "TRIG_HP1", hp1);
    print_f64_bits("", "TRIG_HP2", hp2);
    print_f64_bits("", "TRIG_MP1", mp1);
    print_f64_bits("", "TRIG_MP2", mp2);
    print_f64_bits("", "TRIG_PP3", pp3);
    print_f64_bits("", "TRIG_PP4", pp4);
    print_f64_bits("", "TRIG_HPINV", mpfr_get_d(inv_pio2, MPFR_RNDN));
    print_f64_bits("", "REDUCE_MP2", reduce_mp2);
    puts("");

    /* 75 base-2^24 digits of 2/pi */
    puts("const TWO_OVER_PI_24: [f64; 75] = [");
    mpfr_set(rem, inv_pio2, MPFR_RNDN);
    for (int i = 0; i < 75; i++) {
        mpfr_mul_2ui(rem, rem, 24, MPFR_RNDN);
        mpfr_floor(digit, rem);
        unsigned long d = mpfr_get_ui(digit, MPFR_RNDN);
        mpfr_sub_ui(rem, rem, d, MPFR_RNDN);
        if (i % 8 == 0) fputs("   ", stdout);
        printf(" %lu.0,", d);
        if (i % 8 == 7 || i == 74) putchar('\n');
    }
    puts("];");

    mpfr_clears(pi, pio2, rem, inv_pio2, digit, (mpfr_ptr)0);
}

int main(int argc, char **argv) {
    if (argc != 2) {
        fprintf(stderr, "usage: %s sincos|tan|trig\n", argv[0]);
        return 1;
    }
    if (strcmp(argv[1], "sincos") == 0) {
        generate_sincos();
    } else if (strcmp(argv[1], "tan") == 0) {
        generate_tan();
    } else if (strcmp(argv[1], "trig") == 0) {
        generate_trig_constants();
    } else {
        fprintf(stderr, "unknown mode: %s\n", argv[1]);
        return 1;
    }
    return 0;
}
