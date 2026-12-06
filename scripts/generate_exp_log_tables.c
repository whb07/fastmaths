/* Generate exp, exp2, exp10, log, pow, and atanh tables and polynomials with MPFR.
 *
 * Build:
 *   cc -O2 scripts/generate_exp_log_tables.c -lmpfr -lgmp -lm -o generate-exp-log
 * Usage:
 *   ./generate-exp-log exp    # EXP_TAB_U64 and exp/exp2/exp10 polynomial constants
 *   ./generate-exp-log log    # LOG_INVC/LOGC/CHI/CLO, LOG2_C, LOG10_C, LOG_A*, LOG_B*
 *   ./generate-exp-log pow    # POW_LOG_INVC/LOGC/LOGCTAIL and POW_LOG_A
 *   ./generate-exp-log atanh  > src/math/atanh_data.rs
 */
#include <inttypes.h>
#include <math.h>
#include <mpfr.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PREC 512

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

typedef void (*eval_fn)(mpfr_t out, const mpfr_t x);

/* Chebyshev interpolation of f(x) on [a, b] with n nodes in 512-bit MPFR.
 * Writes monomial coefficients into mpfr array coeffs[0..n-1]. */
static void chebyshev_fit_mpfr(eval_fn f, double a_d, double b_d, int n,
                               mpfr_t *coeffs_out, double *max_err_out) {
    mpfr_t xs[24], ys[24], dd[24], poly[24], tmp_poly[24], pi, a, b, mid, half, t, v;
    mpfr_inits2(PREC, pi, a, b, mid, half, t, v, (mpfr_ptr)0);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_set_d(a, a_d, MPFR_RNDN);
    mpfr_set_d(b, b_d, MPFR_RNDN);
    mpfr_add(mid, a, b, MPFR_RNDN);
    mpfr_div_2ui(mid, mid, 1, MPFR_RNDN);
    mpfr_sub(half, b, a, MPFR_RNDN);
    mpfr_div_2ui(half, half, 1, MPFR_RNDN);

    for (int k = 0; k < n; k++) {
        mpfr_inits2(PREC, xs[k], ys[k], dd[k], poly[k], tmp_poly[k], (mpfr_ptr)0);
        mpfr_mul_ui(t, pi, (unsigned long)(2 * k + 1), MPFR_RNDN);
        mpfr_div_ui(t, t, (unsigned long)(2 * n), MPFR_RNDN);
        mpfr_cos(t, t, MPFR_RNDN);
        mpfr_mul(t, t, half, MPFR_RNDN);
        mpfr_add(xs[k], mid, t, MPFR_RNDN);
        f(ys[k], xs[k]);
        mpfr_set(dd[k], ys[k], MPFR_RNDN);
    }

    for (int j = 1; j < n; j++) {
        for (int k = n - 1; k >= j; k--) {
            mpfr_sub(t, dd[k], dd[k - 1], MPFR_RNDN);
            mpfr_sub(v, xs[k], xs[k - j], MPFR_RNDN);
            mpfr_div(dd[k], t, v, MPFR_RNDN);
        }
    }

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

    for (int i = 0; i < n; i++) mpfr_set(coeffs_out[i], poly[i], MPFR_RNDN);

    double max_err = 0.0;
    for (int s = 0; s <= 1000; s++) {
        mpfr_sub(t, b, a, MPFR_RNDN);
        mpfr_mul_ui(t, t, (unsigned long)s, MPFR_RNDN);
        mpfr_div_ui(t, t, 1000, MPFR_RNDN);
        mpfr_add(t, a, t, MPFR_RNDN);
        if (mpfr_zero_p(t)) continue;
        f(v, t);
        mpfr_t acc;
        mpfr_init2(acc, PREC);
        mpfr_set(acc, coeffs_out[n - 1], MPFR_RNDN);
        for (int i = n - 2; i >= 0; i--) {
            mpfr_mul(acc, acc, t, MPFR_RNDN);
            mpfr_add(acc, acc, coeffs_out[i], MPFR_RNDN);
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
    mpfr_clears(pi, a, b, mid, half, t, v, (mpfr_ptr)0);
}

/* (exp(r) - 1 - r) / r^2 */
static void eval_exp_rem(mpfr_t out, const mpfr_t r) {
    if (mpfr_cmp_d(r, 1e-80) < 0 && mpfr_cmp_d(r, -1e-80) > 0) {
        mpfr_set_d(out, 0.5, MPFR_RNDN);
        return;
    }
    mpfr_t t, r2;
    mpfr_inits2(PREC, t, r2, (mpfr_ptr)0);
    mpfr_expm1(t, r, MPFR_RNDN);
    mpfr_sub(t, t, r, MPFR_RNDN);
    mpfr_mul(r2, r, r, MPFR_RNDN);
    mpfr_div(out, t, r2, MPFR_RNDN);
    mpfr_clears(t, r2, (mpfr_ptr)0);
}

/* (2^r - 1) / r */
static void eval_exp2_rem(mpfr_t out, const mpfr_t r) {
    if (mpfr_cmp_d(r, 1e-80) < 0 && mpfr_cmp_d(r, -1e-80) > 0) {
        mpfr_const_log2(out, MPFR_RNDN);
        return;
    }
    mpfr_t t, ln2;
    mpfr_inits2(PREC, t, ln2, (mpfr_ptr)0);
    mpfr_const_log2(ln2, MPFR_RNDN);
    mpfr_mul(t, r, ln2, MPFR_RNDN);
    mpfr_expm1(t, t, MPFR_RNDN);
    mpfr_div(out, t, r, MPFR_RNDN);
    mpfr_clears(t, ln2, (mpfr_ptr)0);
}

/* (10^r - 1) / r */
static void eval_exp10_rem(mpfr_t out, const mpfr_t r) {
    if (mpfr_cmp_d(r, 1e-80) < 0 && mpfr_cmp_d(r, -1e-80) > 0) {
        mpfr_set_ui(out, 10, MPFR_RNDN);
        mpfr_log(out, out, MPFR_RNDN);
        return;
    }
    mpfr_t t, ln10;
    mpfr_inits2(PREC, t, ln10, (mpfr_ptr)0);
    mpfr_set_ui(ln10, 10, MPFR_RNDN);
    mpfr_log(ln10, ln10, MPFR_RNDN);
    mpfr_mul(t, r, ln10, MPFR_RNDN);
    mpfr_expm1(t, t, MPFR_RNDN);
    mpfr_div(out, t, r, MPFR_RNDN);
    mpfr_clears(t, ln10, (mpfr_ptr)0);
}

/* (ln(1 + r) - r) / r^2 */
static void eval_log_a(mpfr_t out, const mpfr_t r) {
    if (mpfr_cmp_d(r, 1e-80) < 0 && mpfr_cmp_d(r, -1e-80) > 0) {
        mpfr_set_d(out, -0.5, MPFR_RNDN);
        return;
    }
    mpfr_t t, r2;
    mpfr_inits2(PREC, t, r2, (mpfr_ptr)0);
    mpfr_log1p(t, r, MPFR_RNDN);
    mpfr_sub(t, t, r, MPFR_RNDN);
    mpfr_mul(r2, r, r, MPFR_RNDN);
    mpfr_div(out, t, r2, MPFR_RNDN);
    mpfr_clears(t, r2, (mpfr_ptr)0);
}

/* (ln(1 + r) - r + r^2/2) / r^3 */
static void eval_log_b(mpfr_t out, const mpfr_t r) {
    if (mpfr_cmp_d(r, 1e-80) < 0 && mpfr_cmp_d(r, -1e-80) > 0) {
        mpfr_set_ui(out, 1, MPFR_RNDN);
        mpfr_div_ui(out, out, 3, MPFR_RNDN);
        return;
    }
    mpfr_t t, r2, r3;
    mpfr_inits2(PREC, t, r2, r3, (mpfr_ptr)0);
    mpfr_log1p(t, r, MPFR_RNDN);
    mpfr_sub(t, t, r, MPFR_RNDN);
    mpfr_mul(r2, r, r, MPFR_RNDN);
    mpfr_div_2ui(r3, r2, 1, MPFR_RNDN);
    mpfr_add(t, t, r3, MPFR_RNDN);
    mpfr_mul(r3, r2, r, MPFR_RNDN);
    mpfr_div(out, t, r3, MPFR_RNDN);
    mpfr_clears(t, r2, r3, (mpfr_ptr)0);
}

/* (atanh(sqrt(u)) - sqrt(u)) / (u * sqrt(u)) */
static void eval_atanh_rem(mpfr_t out, const mpfr_t u) {
    mpfr_t x, a;
    mpfr_inits2(PREC, x, a, (mpfr_ptr)0);
    mpfr_sqrt(x, u, MPFR_RNDN);
    mpfr_atanh(a, x, MPFR_RNDN);
    mpfr_sub(a, a, x, MPFR_RNDN);
    mpfr_mul(x, x, u, MPFR_RNDN);
    mpfr_div(out, a, x, MPFR_RNDN);
    mpfr_clears(x, a, (mpfr_ptr)0);
}

static void generate_exp(void) {
    mpfr_t e, t, scale, tail, c[6];
    mpfr_inits2(PREC, e, t, scale, tail, (mpfr_ptr)0);
    for (int i = 0; i < 6; i++) mpfr_init2(c[i], PREC);

    puts("// Generated with MPFR by `scripts/generate_exp_log_tables.c` (`./generate-exp-log exp`).");
    puts("pub(super) const EXP_TAB_U64: [u64; 256] = [");
    for (unsigned i = 0; i < 128; i++) {
        mpfr_set_ui(e, i, MPFR_RNDN);
        mpfr_div_2ui(e, e, 7, MPFR_RNDN);
        mpfr_exp2(t, e, MPFR_RNDN);
        double sd = mpfr_get_d(t, MPFR_RNDN);
        mpfr_sub_d(tail, t, sd, MPFR_RNDN);
        mpfr_div_d(tail, tail, sd, MPFR_RNDN);
        double td = mpfr_get_d(tail, MPFR_RNDN);
        uint64_t sbits = d2u(sd) - ((uint64_t)i << 45);
        printf("    0x%016" PRIx64 "u64,\n", d2u(td));
        printf("    0x%016" PRIx64 "u64,\n", sbits);
    }
    puts("];\n");

    double err;
    double r_exp = 0.00271;
    chebyshev_fit_mpfr(eval_exp_rem, -r_exp, r_exp, 4, c, &err);
    fprintf(stderr, "exp C2..C5 max err: %.3e (r^2*err <= %.3e)\n", err, r_exp * r_exp * err);
    for (int i = 0; i < 4; i++) {
        printf("const EXP_C%d: f64 = f64::from_bits(0x%016" PRIx64 ");\n", i + 2, d2u(mpfr_get_d(c[i], MPFR_RNDN)));
    }
    puts("");

    double r_exp2 = 1.0 / 256.0;
    chebyshev_fit_mpfr(eval_exp2_rem, -r_exp2, r_exp2, 5, c, &err);
    fprintf(stderr, "exp2 C1..C5 max err: %.3e (r*err <= %.3e)\n", err, r_exp2 * err);
    for (int i = 0; i < 5; i++) {
        printf("const C%d: f64 = f64::from_bits(0x%016" PRIx64 ");\n", i + 1, d2u(mpfr_get_d(c[i], MPFR_RNDN)));
    }
    puts("");

    double r_exp10 = 0.001177;
    chebyshev_fit_mpfr(eval_exp10_rem, -r_exp10, r_exp10, 5, c, &err);
    fprintf(stderr, "exp10 C0..C4 max err: %.3e (r*err <= %.3e)\n", err, r_exp10 * err);
    for (int i = 0; i < 5; i++) {
        printf("const EXP10_C%d: f64 = f64::from_bits(0x%016" PRIx64 ");\n", i, d2u(mpfr_get_d(c[i], MPFR_RNDN)));
    }

    for (int i = 0; i < 6; i++) mpfr_clear(c[i]);
    mpfr_clears(e, t, scale, tail, (mpfr_ptr)0);
}

static void generate_log(void) {
    const uint64_t OFF = 0x3fe6000000000000ULL;
    uint64_t invc_tab[128], logc_tab[128], chi_tab[128], clo_tab[128];
    uint64_t log2_hi[128], log2_lo[128], log10_hi[128], log10_lo[128];

    mpfr_t z, lnz, lc, inv, c_exact, tmp, l2, l10, diff;
    mpfr_inits2(PREC, z, lnz, lc, inv, c_exact, tmp, l2, l10, diff, (mpfr_ptr)0);

    double worst_logc_err = 0.0;
    double worst_r = 0.0;

    for (unsigned i = 0; i < 128; i++) {
        uint64_t lo_bits = OFF + ((uint64_t)i << 45);
        uint64_t hi_bits = lo_bits + (UINT64_C(1) << 45);
        double zlo = u2d(lo_bits);
        double zhi = u2d(hi_bits);
        double zmid = 0.5 * (zlo + zhi);

        double best_invc = 1.0, best_logc = 0.0;
        {
            /* Choose logc = m * 2^-42 near ln(zmid) so k * LN2_HI + logc is exact
             * for all |k| <= 1075, and exp(-logc) is within < 2^-64 of a binary64 invc. */
            mpfr_set_d(z, zmid, MPFR_RNDN);
            mpfr_log(lnz, z, MPFR_RNDN);
            mpfr_mul_2ui(tmp, lnz, 42, MPFR_RNDN);
            mpfr_rint(tmp, tmp, MPFR_RNDN);
            int64_t m0 = (int64_t)mpfr_get_sj(tmp, MPFR_RNDN);

            double best_err = 1.0;
            for (int64_t dm = -32768; dm <= 32768; dm++) {
                int64_t m = m0 + dm;
                mpfr_set_sj(lc, m, MPFR_RNDN);
                mpfr_div_2ui(lc, lc, 42, MPFR_RNDN);
                mpfr_neg(tmp, lc, MPFR_RNDN);
                mpfr_exp(inv, tmp, MPFR_RNDN);
                double id = mpfr_get_d(inv, MPFR_RNDN);
                mpfr_sub_d(diff, inv, id, MPFR_RNDN);
                mpfr_div(diff, diff, inv, MPFR_RNDN);
                double rel = fabs(mpfr_get_d(diff, MPFR_RNDN));
                if (rel < best_err) {
                    best_err = rel;
                    best_invc = id;
                    best_logc = mpfr_get_d(lc, MPFR_RNDN);
                }
            }
            if (best_err > worst_logc_err) worst_logc_err = best_err;
        }

        {
            double r1 = fabs(zlo * best_invc - 1.0);
            double r2 = fabs(zhi * best_invc - 1.0);
            if (r1 > worst_r) worst_r = r1;
            if (r2 > worst_r) worst_r = r2;
        }

        invc_tab[i] = d2u(best_invc);
        logc_tab[i] = d2u(best_logc);

        /* c_exact = 1 / best_invc = chi + clo */
        mpfr_set_d(inv, best_invc, MPFR_RNDN);
        mpfr_ui_div(c_exact, 1, inv, MPFR_RNDN);
        double chi = mpfr_get_d(c_exact, MPFR_RNDN);
        mpfr_sub_d(tmp, c_exact, chi, MPFR_RNDN);
        double clo = mpfr_get_d(tmp, MPFR_RNDN);
        chi_tab[i] = d2u(chi);
        clo_tab[i] = d2u(clo);

        /* LOG2_C = -log2(best_invc) as double-double */
        mpfr_log2(l2, inv, MPFR_RNDN);
        mpfr_neg(l2, l2, MPFR_RNDN);
        double l2h = mpfr_get_d(l2, MPFR_RNDN);
        mpfr_sub_d(tmp, l2, l2h, MPFR_RNDN);
        double l2l = mpfr_get_d(tmp, MPFR_RNDN);
        log2_hi[i] = d2u(l2h);
        log2_lo[i] = d2u(l2l);

        /* LOG10_C = -log10(best_invc) as double-double */
        mpfr_log10(l10, inv, MPFR_RNDN);
        mpfr_neg(l10, l10, MPFR_RNDN);
        double l10h = mpfr_get_d(l10, MPFR_RNDN);
        mpfr_sub_d(tmp, l10, l10h, MPFR_RNDN);
        double l10l = mpfr_get_d(tmp, MPFR_RNDN);
        log10_hi[i] = d2u(l10h);
        log10_lo[i] = d2u(l10l);
    }

    fprintf(stderr, "log table: worst |-ln(invc) - logc| = %.3e, worst |r| = %.6f\n",
            worst_logc_err, worst_r);

    puts("// Generated with MPFR by `scripts/generate_exp_log_tables.c` (`./generate-exp-log log`).");
    puts("const LOG_INVC_U64: [u64; 128] = [");
    for (int i = 0; i < 128; i++) printf("    0x%016" PRIx64 "u64,\n", invc_tab[i]);
    puts("];\n");

    puts("const LOG_LOGC_U64: [u64; 128] = [");
    for (int i = 0; i < 128; i++) printf("    0x%016" PRIx64 "u64,\n", logc_tab[i]);
    puts("];\n");

    puts("const LOG_CHI_U64: [u64; 128] = [");
    for (int i = 0; i < 128; i++) printf("    0x%016" PRIx64 "u64,\n", chi_tab[i]);
    puts("];\n");

    puts("const LOG_CLO_U64: [u64; 128] = [");
    for (int i = 0; i < 128; i++) printf("    0x%016" PRIx64 "u64,\n", clo_tab[i]);
    puts("];\n");

    mpfr_t c[12];
    for (int i = 0; i < 12; i++) mpfr_init2(c[i], PREC);
    double err;
    chebyshev_fit_mpfr(eval_log_a, -worst_r * 1.01, worst_r * 1.01, 5, c, &err);
    fprintf(stderr, "LOG_A0..A4 max err: %.3e (r^2*err <= %.3e)\n", err, worst_r * worst_r * err);
    for (int i = 0; i < 5; i++) {
        printf("const LOG_A%d: f64 = f64::from_bits(0x%016" PRIx64 ");\n",
               i, d2u(mpfr_get_d(c[i], MPFR_RNDN)));
    }
    puts("");

    double lo_b = -0.0625;
    double hi_b = u2d(0x3fb0900000000000ULL); /* 0x1.09p-4 */
    chebyshev_fit_mpfr(eval_log_b, lo_b, hi_b, 10, c, &err);
    fprintf(stderr, "LOG_B1..B10 max err: %.3e (r^3*err <= %.3e)\n", err, hi_b * hi_b * hi_b * err);
    double b1 = mpfr_get_d(c[0], MPFR_RNDN);
    double b1_hi = u2d(d2u(b1) & ~((UINT64_C(1) << 28) - 1));
    double b1_lo = b1 - b1_hi;
    for (int i = 0; i < 10; i++) {
        printf("const LOG_B%d: f64 = f64::from_bits(0x%016" PRIx64 ");\n",
               i + 1, d2u(mpfr_get_d(c[i], MPFR_RNDN)));
    }
    printf("const LOG_B1_HI: f64 = f64::from_bits(0x%016" PRIx64 ");\n", d2u(b1_hi));
    printf("const LOG_B1_LO: f64 = f64::from_bits(0x%016" PRIx64 ");\n\n", d2u(b1_lo));

    puts("const LOG2_C: [(f64, f64); 128] = [");
    for (int i = 0; i < 128; i++) {
        printf("    (f64::from_bits(0x%016" PRIx64 "), f64::from_bits(0x%016" PRIx64 ")),\n",
               log2_hi[i], log2_lo[i]);
    }
    puts("];\n");

    puts("const LOG10_C: [(f64, f64); 128] = [");
    for (int i = 0; i < 128; i++) {
        printf("    (f64::from_bits(0x%016" PRIx64 "), f64::from_bits(0x%016" PRIx64 ")),\n",
               log10_hi[i], log10_lo[i]);
    }
    puts("];");

    for (int i = 0; i < 12; i++) mpfr_clear(c[i]);
    mpfr_clears(z, lnz, lc, inv, c_exact, tmp, l2, l10, diff, (mpfr_ptr)0);
}

static void generate_pow(void) {
    const uint64_t OFF = 0x3fe6955500000000ULL;
    uint64_t invc_tab[128], logc_tab[128], tail_tab[128];
    mpfr_t inv, lc, tmp;
    mpfr_inits2(PREC, inv, lc, tmp, (mpfr_ptr)0);

    double worst_r = 0.0;
    for (unsigned i = 0; i < 128; i++) {
        uint64_t lo_bits = OFF + ((uint64_t)i << 45);
        uint64_t hi_bits = lo_bits + (UINT64_C(1) << 45);
        double zlo = u2d(lo_bits);
        double zhi = u2d(hi_bits);
        double invc_d;
        if (zlo <= 1.0 && 1.0 < zhi) {
            invc_d = 1.0;
        } else {
            /* Midpoint reciprocal rounded to 8-bit significand (multiple of 2^-7
             * on [1,2) and 2^-8 on [0.5,1)) so z * invc has LSB >= 2^-60 and
             * z * invc - 1 (< 2^-7) fits in <= 53 bits (exact in binary64). */
            double target = 2.0 / (zlo + zhi);
            uint64_t mask = ~((UINT64_C(1) << 45) - 1);
            invc_d = u2d((d2u(target) + (UINT64_C(1) << 44)) & mask);
        }
        double r1 = fabs(zlo * invc_d - 1.0);
        double r2 = fabs(zhi * invc_d - 1.0);
        if (r1 > worst_r) worst_r = r1;
        if (r2 > worst_r) worst_r = r2;

        mpfr_set_d(inv, invc_d, MPFR_RNDN);
        mpfr_log(lc, inv, MPFR_RNDN);
        mpfr_neg(lc, lc, MPFR_RNDN);
        /* Round logc to multiple of 2^-42 so kd * LN2_HI + logc is exact */
        mpfr_mul_2ui(tmp, lc, 42, MPFR_RNDN);
        mpfr_rint(tmp, tmp, MPFR_RNDN);
        mpfr_div_2ui(tmp, tmp, 42, MPFR_RNDN);
        double logc_hi = mpfr_get_d(tmp, MPFR_RNDN);
        mpfr_sub_d(tmp, lc, logc_hi, MPFR_RNDN);
        double logc_lo = mpfr_get_d(tmp, MPFR_RNDN);

        invc_tab[i] = d2u(invc_d);
        logc_tab[i] = d2u(logc_hi);
        tail_tab[i] = d2u(logc_lo);
    }

    mpfr_t c[8];
    for (int i = 0; i < 8; i++) mpfr_init2(c[i], PREC);
    double err;
    chebyshev_fit_mpfr(eval_log_b, -worst_r * 1.01, worst_r * 1.01, 6, c, &err);
    fprintf(stderr, "pow log table: worst |r| = %.6f, poly max err = %.3e (r^3*err <= %.3e)\n",
            worst_r, err, worst_r * worst_r * worst_r * err);

    /* Convert c[0..5] for r^3 * (c0 + c1 r + c2 r^2 + c3 r^3 + c4 r^4 + c5 r^5)
     * into ar3 * (A1 + r A2 + ar2 * (A3 + r A4 + ar2 * (A5 + r A6)))
     * where ar2 = -0.5 r^2 and ar3 = -0.5 r^3:
     *   A1 = -2 c0, A2 = -2 c1, A3 = +4 c2, A4 = +4 c3, A5 = -8 c4, A6 = -8 c5 */
    double a[7];
    a[0] = -0.5;
    a[1] = -2.0 * mpfr_get_d(c[0], MPFR_RNDN);
    a[2] = -2.0 * mpfr_get_d(c[1], MPFR_RNDN);
    a[3] =  4.0 * mpfr_get_d(c[2], MPFR_RNDN);
    a[4] =  4.0 * mpfr_get_d(c[3], MPFR_RNDN);
    a[5] = -8.0 * mpfr_get_d(c[4], MPFR_RNDN);
    a[6] = -8.0 * mpfr_get_d(c[5], MPFR_RNDN);

    puts("// Generated with MPFR by `scripts/generate_exp_log_tables.c` (`./generate-exp-log pow`).");
    puts("const POW_LOG_A: [f64; 7] = [");
    for (int i = 0; i < 7; i++) printf("    f64::from_bits(0x%016" PRIx64 "),\n", d2u(a[i]));
    puts("];\n");

    puts("const POW_LOG_INVC: [u64; 128] = [");
    for (int i = 0; i < 128; i++) printf("    0x%016" PRIx64 "u64,\n", invc_tab[i]);
    puts("];\n");

    puts("const POW_LOG_LOGC: [u64; 128] = [");
    for (int i = 0; i < 128; i++) printf("    0x%016" PRIx64 "u64,\n", logc_tab[i]);
    puts("];\n");

    puts("const POW_LOG_LOGCTAIL: [u64; 128] = [");
    for (int i = 0; i < 128; i++) printf("    0x%016" PRIx64 "u64,\n", tail_tab[i]);
    puts("];");

    for (int i = 0; i < 8; i++) mpfr_clear(c[i]);
    mpfr_clears(inv, lc, tmp, (mpfr_ptr)0);
}

static void generate_atanh(void) {
    mpfr_t c[20], rem;
    for (int i = 0; i < 20; i++) mpfr_init2(c[i], PREC);
    mpfr_init2(rem, PREC);
    double err;
    /* Fit (atanh(x) - x) / x^3 on u = x^2 in [0, 1/16] with 18 terms (13 DD + 5 f64) */
    chebyshev_fit_mpfr(eval_atanh_rem, 0.0, 0.0625, 18, c, &err);
    fprintf(stderr, "atanh CH/CL max poly err on u in [0, 1/16]: %.3e (x^3*err <= %.3e)\n",
            err, 0.015625 * err);

    puts("//! Polynomial coefficients for `atanh(x)` on `|x| < 0.25`.");
    puts("//!");
    puts("//! Generated with MPFR by `scripts/generate_exp_log_tables.c` (`./generate-exp-log atanh`).");
    puts("#![allow(clippy::excessive_precision)]");
    puts("");
    puts("pub const CH: &[[f64; 2]] = &[");
    for (int i = 0; i < 13; i++) {
        double hi = mpfr_get_d(c[i], MPFR_RNDN);
        mpfr_sub_d(rem, c[i], hi, MPFR_RNDN);
        double lo = mpfr_get_d(rem, MPFR_RNDN);
        puts("    [");
        printf("        f64::from_bits(0x%016" PRIx64 "),\n", d2u(hi));
        printf("        f64::from_bits(0x%016" PRIx64 "),\n", d2u(lo));
        puts("    ],");
    }
    puts("];");
    puts("");
    puts("pub const CL: &[f64] = &[");
    for (int i = 13; i < 18; i++) {
        printf("    f64::from_bits(0x%016" PRIx64 "),\n", d2u(mpfr_get_d(c[i], MPFR_RNDN)));
    }
    puts("];");

    for (int i = 0; i < 20; i++) mpfr_clear(c[i]);
    mpfr_clear(rem);
}

int main(int argc, char **argv) {
    if (argc != 2) {
        fprintf(stderr, "usage: %s exp|log|pow|atanh\n", argv[0]);
        return 1;
    }
    if (strcmp(argv[1], "exp") == 0) {
        generate_exp();
    } else if (strcmp(argv[1], "log") == 0) {
        generate_log();
    } else if (strcmp(argv[1], "pow") == 0) {
        generate_pow();
    } else if (strcmp(argv[1], "atanh") == 0) {
        generate_atanh();
    } else {
        fprintf(stderr, "unknown mode: %s\n", argv[0]);
        return 1;
    }
    return 0;
}
