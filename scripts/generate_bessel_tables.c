/*
 * MPFR generator for fastmaths's Bessel function tables (src/math/bessel_data.rs).
 *
 * J0/J1 on [0, 38) and Y0/Y1 on [2, 38) are split into short intervals; each
 * interval stores the degree-16 Taylor expansion of the function about a center
 * c = c_hi + c_lo (double-double). An interval that contains a zero of the
 * function, or lies within half an interval width of one, is expanded about
 * that zero, so the evaluation keeps full relative accuracy next to the zeros.
 * Interval layouts (see bessel.rs):
 *   J: [i/4, (i+1)/4), i = 0..151 (interval 0 is expanded about 0).
 *   Y: [2 + i/16, 2 + (i+1)/16), i = 0..95, then [8 + j/4, 8 + (j+1)/4), j = 0..119.
 * Row layout: [c_hi, c_lo, a_0 .. a_16, lo(a_0) .. lo(a_5)] (25 doubles).
 *
 * Also emits, for 0 < x < 2, the power series of the non-logarithmic parts of
 * Y0 and Y1 in t = x^2/4, for x >= 38 the Hankel asymptotic polynomials
 * P(w) and Q(w) (w = 1/x^2) for orders 0 and 1, and the power-series
 * coefficients of J_n (2 <= n <= 22) for 0 < x <= 2.
 *
 * Build & run (Debian: apt-get install libmpfr-dev):
 *   cc -O2 scripts/generate_bessel_tables.c -lmpfr -lgmp -lm -o /tmp/generate-bessel
 *   /tmp/generate-bessel > src/math/bessel_data.rs
 */

#include <math.h>
#include <mpfr.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PREC 1024
#define DEG 16
#define NDD 6
#define ROW (2 + (DEG + 1) + NDD)

static uint64_t f64_to_bits(double x) {
    uint64_t u;
    memcpy(&u, &x, sizeof(u));
    return u;
}

/* C_m(x) for integer m (negative allowed), kind 'J' or 'Y'. */
static void bessel(mpfr_t r, char kind, long m, const mpfr_t x) {
    if (kind == 'J')
        mpfr_jn(r, m, x, MPFR_RNDN);
    else
        mpfr_yn(r, m, x, MPFR_RNDN);
}

/* a_k = C_nu^(k)(c) / k!, using C^(k)_nu = 2^-k sum_i (-1)^i binom(k,i) C_{nu-k+2i}. */
static void taylor_coeff(mpfr_t out, char kind, int nu, int k, const mpfr_t c) {
    mpfr_t sum, term, binom, fact;
    mpfr_inits2(PREC, sum, term, binom, fact, (mpfr_ptr)0);
    mpfr_set_ui(sum, 0, MPFR_RNDN);
    mpfr_set_ui(binom, 1, MPFR_RNDN);
    for (int i = 0; i <= k; i++) {
        bessel(term, kind, (long)nu - k + 2 * i, c);
        mpfr_mul(term, term, binom, MPFR_RNDN);
        if (i & 1)
            mpfr_sub(sum, sum, term, MPFR_RNDN);
        else
            mpfr_add(sum, sum, term, MPFR_RNDN);
        mpfr_mul_ui(binom, binom, (unsigned long)(k - i), MPFR_RNDN);
        mpfr_div_ui(binom, binom, (unsigned long)(i + 1), MPFR_RNDN);
    }
    mpfr_fac_ui(fact, (unsigned long)k, MPFR_RNDN);
    mpfr_div(out, sum, fact, MPFR_RNDN);
    mpfr_div_2ui(out, out, (unsigned long)k, MPFR_RNDN);
    mpfr_clears(sum, term, binom, fact, (mpfr_ptr)0);
}

#define MAXZ 64
static int nzeros;
static mpfr_t zeros[MAXZ];

static void clear_zeros(void) {
    for (int i = 0; i < nzeros; i++)
        mpfr_clear(zeros[i]);
    nzeros = 0;
}

static void find_zeros(char kind, int nu, double lo, double hi) {
    mpfr_t a, b, m, fa, fm;
    mpfr_inits2(PREC, a, b, m, fa, fm, (mpfr_ptr)0);
    clear_zeros();
    if (kind == 'J' && nu == 1) {
        mpfr_init2(zeros[nzeros], PREC);
        mpfr_set_ui(zeros[nzeros++], 0, MPFR_RNDN);
    }
    double step = 1.0 / 128;
    for (double x = lo; x < hi; x += step) {
        mpfr_set_d(a, x, MPFR_RNDN);
        mpfr_set_d(b, x + step, MPFR_RNDN);
        bessel(fa, kind, nu, a);
        bessel(fm, kind, nu, b);
        if (mpfr_sgn(fa) == 0 || mpfr_sgn(fa) * mpfr_sgn(fm) >= 0)
            continue;
        for (int it = 0; it < PREC + 8; it++) {
            mpfr_add(m, a, b, MPFR_RNDN);
            mpfr_div_2ui(m, m, 1, MPFR_RNDN);
            bessel(fm, kind, nu, m);
            if (mpfr_sgn(fm) * mpfr_sgn(fa) > 0) {
                mpfr_set(a, m, MPFR_RNDN);
                mpfr_set(fa, fm, MPFR_RNDN);
            } else {
                mpfr_set(b, m, MPFR_RNDN);
            }
        }
        if (nzeros >= MAXZ) {
            fprintf(stderr, "too many zeros\n");
            exit(1);
        }
        mpfr_init2(zeros[nzeros], PREC);
        mpfr_set(zeros[nzeros++], a, MPFR_RNDN);
    }
    mpfr_clears(a, b, m, fa, fm, (mpfr_ptr)0);
}

static void emit_row(char kind, int nu, double lo, double hi, int force_zero_center) {
    mpfr_t c, clo, coef, t, tmp;
    mpfr_inits2(PREC, c, clo, coef, t, tmp, (mpfr_ptr)0);
    double w = hi - lo;
    int zero_idx = -1;
    for (int z = 0; z < nzeros; z++) {
        double zd = mpfr_get_d(zeros[z], MPFR_RNDN);
        if (zd >= lo - 0.5 * w && zd <= hi + 0.5 * w)
            zero_idx = z;
    }
    if (force_zero_center)
        mpfr_set_ui(c, 0, MPFR_RNDN);
    else if (zero_idx >= 0)
        mpfr_set(c, zeros[zero_idx], MPFR_RNDN);
    else
        mpfr_set_d(c, 0.5 * (lo + hi), MPFR_RNDN);
    double c_hi = mpfr_get_d(c, MPFR_RNDN);
    mpfr_sub_d(clo, c, c_hi, MPFR_RNDN);
    double c_lo = mpfr_get_d(clo, MPFR_RNDN);
    /* The exact expansion point is c_hi + c_lo. */
    mpfr_set_d(c, c_hi, MPFR_RNDN);
    mpfr_add_d(c, c, c_lo, MPFR_RNDN);

    double hi_c[DEG + 1], lo_c[NDD];
    for (int k = 0; k <= DEG; k++) {
        taylor_coeff(coef, kind, nu, k, c);
        hi_c[k] = mpfr_get_d(coef, MPFR_RNDN);
        if (k < NDD) {
            mpfr_sub_d(tmp, coef, hi_c[k], MPFR_RNDN);
            lo_c[k] = mpfr_get_d(tmp, MPFR_RNDN);
        }
    }
    /* Truncation estimate: |a_17| tmax^17 + |a_18| tmax^18 relative to min |f| on the interval. */
    double tm = fmax(fabs(lo - c_hi), fabs(hi - c_hi));
    taylor_coeff(coef, kind, nu, DEG + 1, c);
    double a17 = fabs(mpfr_get_d(coef, MPFR_RNDN));
    taylor_coeff(coef, kind, nu, DEG + 2, c);
    double a18 = fabs(mpfr_get_d(coef, MPFR_RNDN));
    double trunc = a17 * pow(tm, DEG + 1) + a18 * pow(tm, DEG + 2);
    /* Minimum |f| sampled on the interval (excluding the zero itself). */
    double minf = INFINITY;
    for (int s = 0; s <= 64; s++) {
        double x = lo + w * s / 64.0;
        if (x == 0.0)
            continue;
        mpfr_set_d(t, x, MPFR_RNDN);
        bessel(tmp, kind, nu, t);
        double f = fabs(mpfr_get_d(tmp, MPFR_RNDN));
        double d = fabs(x - c_hi);
        /* Near a zero-centered expansion, compare with the linear term. */
        if (zero_idx >= 0 || force_zero_center)
            f = fmax(f, 1e-300) / fmax(d, 1e-300) * fmax(d, tm / 64);
        if (f < minf)
            minf = f;
    }
    double rel = trunc / minf;
    static double worst = 0;
    if (rel > worst) {
        worst = rel;
        fprintf(stderr, "%c%d [%g,%g) center %.17g: trunc %.3g rel %.3g (2^%.1f)\n", kind, nu, lo,
                hi, c_hi, trunc, rel, log2(rel));
    }

    printf("    [0x%016llx, 0x%016llx,", (unsigned long long)f64_to_bits(c_hi),
           (unsigned long long)f64_to_bits(c_lo));
    for (int k = 0; k <= DEG; k++)
        printf(" 0x%016llx,", (unsigned long long)f64_to_bits(hi_c[k]));
    for (int k = 0; k < NDD; k++)
        printf(" 0x%016llx%s", (unsigned long long)f64_to_bits(lo_c[k]), k + 1 < NDD ? "," : "");
    printf("],\n");
    mpfr_clears(c, clo, coef, t, tmp, (mpfr_ptr)0);
}

static void emit_j(const char *name, int nu) {
    find_zeros('J', nu, 0.0, 38.5);
    printf("/// J%d Taylor intervals [i/4, (i+1)/4), i = 0..151: [c_hi, c_lo, a_0..a_16, lo(a_0..a_5)].\n", nu);
    printf("#[rustfmt::skip]\npub(super) static %s: [[u64; %d]; 152] = [\n", name, ROW);
    for (int i = 0; i < 152; i++)
        emit_row('J', nu, i / 4.0, (i + 1) / 4.0, i == 0);
    printf("];\n\n");
}

static void emit_y(const char *name, int nu) {
    find_zeros('Y', nu, 1.5, 38.5);
    printf("/// Y%d Taylor intervals [2 + i/16, ...) (i < 96), then [8 + j/4, ...): [c_hi, c_lo, a_0..a_16, lo(a_0..a_5)].\n", nu);
    printf("#[rustfmt::skip]\npub(super) static %s: [[u64; %d]; 216] = [\n", name, ROW);
    for (int i = 0; i < 96; i++)
        emit_row('Y', nu, 2.0 + i / 16.0, 2.0 + (i + 1) / 16.0, 0);
    for (int j = 0; j < 120; j++)
        emit_row('Y', nu, 8.0 + j / 4.0, 8.0 + (j + 1) / 4.0, 0);
    printf("];\n\n");
}

static void print_f64_array(const char *doc, const char *name, mpfr_t *v, int start, int end) {
    printf("/// %s\n", doc);
    printf("#[rustfmt::skip]\npub(super) static %s: [u64; %d] = [\n", name, end - start);
    for (int k = start; k < end; k++) {
        double h = mpfr_get_d(v[k], MPFR_RNDN);
        printf("    0x%016llx, // %.17g\n", (unsigned long long)f64_to_bits(h), h);
    }
    printf("];\n\n");
}

static void print_packed_dd_array(const char *doc, const char *name, mpfr_t *v, int nhi, int nlo) {
    mpfr_t tmp;
    mpfr_init2(tmp, PREC);
    printf("/// %s\n", doc);
    printf("#[rustfmt::skip]\npub(super) static %s: [u64; %d] = [\n", name, nhi + nlo);
    for (int k = 0; k < nhi; k++) {
        double h = mpfr_get_d(v[k], MPFR_RNDN);
        printf("    0x%016llx, // hi[%d] %.17g\n", (unsigned long long)f64_to_bits(h), k, h);
    }
    for (int k = 0; k < nlo; k++) {
        double h = mpfr_get_d(v[k], MPFR_RNDN);
        mpfr_sub_d(tmp, v[k], h, MPFR_RNDN);
        double l = mpfr_get_d(tmp, MPFR_RNDN);
        printf("    0x%016llx, // lo[%d]\n", (unsigned long long)f64_to_bits(l), k);
    }
    printf("];\n\n");
    mpfr_clear(tmp);
}

#define NSER_S0 16
#define NSER_T1 17
#define NSER_DD 6

/* Y0 = (2/pi) [ (ln(x/2) + gamma) J0(x) - S0(t) ],  S0(t) = sum_{k>=1} (-1)^k H_k t^k / (k!)^2.
 * Y1 = (2/pi) [ (ln(x/2) + gamma) J1(x) - 1/x - (x/4) T1(t) ],
 *      T1(t) = sum_{k>=0} (-1)^k (H_k + H_{k+1}) t^k / (k! (k+1)!).
 * Emitted packed as [hi(0..N), lo(0..6)]. */
static void emit_log_series(void) {
    mpfr_t s0[NSER_S0], t1[NSER_T1], h, hk1, fk, fk1, tmp;
    mpfr_inits2(PREC, h, hk1, fk, fk1, tmp, (mpfr_ptr)0);
    for (int k = 0; k < NSER_S0; k++)
        mpfr_init2(s0[k], PREC);
    for (int k = 0; k < NSER_T1; k++)
        mpfr_init2(t1[k], PREC);
    /* S0 coefficients: index k-1 holds t^k. */
    mpfr_set_ui(h, 0, MPFR_RNDN);
    mpfr_set_ui(fk, 1, MPFR_RNDN);
    for (int k = 1; k <= NSER_S0; k++) {
        mpfr_set_ui(tmp, 1, MPFR_RNDN);
        mpfr_div_ui(tmp, tmp, (unsigned long)k, MPFR_RNDN);
        mpfr_add(h, h, tmp, MPFR_RNDN);
        mpfr_mul_ui(fk, fk, (unsigned long)k, MPFR_RNDN);
        mpfr_sqr(tmp, fk, MPFR_RNDN);
        mpfr_div(s0[k - 1], h, tmp, MPFR_RNDN);
        if (k & 1)
            mpfr_neg(s0[k - 1], s0[k - 1], MPFR_RNDN);
    }
    /* T1 coefficients: index k holds t^k. H_0 = 0. */
    mpfr_set_ui(h, 0, MPFR_RNDN);   /* H_k */
    mpfr_set_ui(fk, 1, MPFR_RNDN);  /* k! */
    mpfr_set_ui(fk1, 1, MPFR_RNDN); /* (k+1)! */
    for (int k = 0; k < NSER_T1; k++) {
        if (k > 0) {
            mpfr_set_ui(tmp, 1, MPFR_RNDN);
            mpfr_div_ui(tmp, tmp, (unsigned long)k, MPFR_RNDN);
            mpfr_add(h, h, tmp, MPFR_RNDN);
            mpfr_mul_ui(fk, fk, (unsigned long)k, MPFR_RNDN);
            mpfr_mul_ui(fk1, fk1, (unsigned long)(k + 1), MPFR_RNDN);
        }
        mpfr_set_ui(tmp, 1, MPFR_RNDN);
        mpfr_div_ui(tmp, tmp, (unsigned long)(k + 1), MPFR_RNDN);
        mpfr_add(hk1, h, tmp, MPFR_RNDN); /* H_{k+1} */
        mpfr_add(t1[k], h, hk1, MPFR_RNDN);
        mpfr_mul(tmp, fk, fk1, MPFR_RNDN);
        mpfr_div(t1[k], t1[k], tmp, MPFR_RNDN);
        if (k & 1)
            mpfr_neg(t1[k], t1[k], MPFR_RNDN);
    }
    print_packed_dd_array(
        "Y0 small-x series S0(t) = sum_{k>=1} (-1)^k H_k t^k/(k!)^2: [hi(s_1..s_16), lo(s_1..s_6)].",
        "Y0_S0", s0, NSER_S0, NSER_DD);
    print_packed_dd_array(
        "Y1 small-x series T1(t) = sum_{k>=0} (-1)^k (H_k + H_{k+1}) t^k/(k!(k+1)!): [hi(c_0..c_16), lo(c_0..c_5)].",
        "Y1_T1", t1, NSER_T1, NSER_DD);
    for (int k = 0; k < NSER_S0; k++)
        mpfr_clear(s0[k]);
    for (int k = 0; k < NSER_T1; k++)
        mpfr_clear(t1[k]);
    mpfr_clears(h, hk1, fk, fk1, tmp, (mpfr_ptr)0);
}

#define NASY 12

/* Hankel: a_k(nu) = prod_{j=1..k} (4 nu^2 - (2j-1)^2) / (k! 8^k);
 * P = sum_k (-1)^k a_{2k} w^k, Q = (1/x) sum_k (-1)^k a_{2k+1} w^k, w = 1/x^2. */
static void emit_hankel(int nu) {
    mpfr_t a[2 * NASY + 2], p[NASY], q[NASY];
    for (int k = 0; k < 2 * NASY + 2; k++)
        mpfr_init2(a[k], PREC);
    mpfr_set_ui(a[0], 1, MPFR_RNDN);
    for (int k = 1; k < 2 * NASY + 2; k++) {
        long f = 4L * nu * nu - (2L * k - 1) * (2L * k - 1);
        mpfr_mul_si(a[k], a[k - 1], f, MPFR_RNDN);
        mpfr_div_ui(a[k], a[k], 8UL * (unsigned long)k, MPFR_RNDN);
    }
    for (int k = 0; k < NASY; k++) {
        mpfr_init2(p[k], PREC);
        mpfr_init2(q[k], PREC);
        mpfr_set(p[k], a[2 * k], MPFR_RNDN);
        mpfr_set(q[k], a[2 * k + 1], MPFR_RNDN);
        if (k & 1) {
            mpfr_neg(p[k], p[k], MPFR_RNDN);
            mpfr_neg(q[k], q[k], MPFR_RNDN);
        }
    }
    /* First omitted terms at x = 38. */
    double x0 = 38.0;
    double tp = fabs(mpfr_get_d(a[2 * NASY], MPFR_RNDN)) / pow(x0, 2 * NASY);
    double tq = fabs(mpfr_get_d(a[2 * NASY + 1], MPFR_RNDN)) / pow(x0, 2 * NASY + 1);
    fprintf(stderr, "Hankel nu=%d: first omitted P term at 38: 2^%.1f, Q term 2^%.1f\n", nu,
            log2(tp), log2(tq));
    char name[32], doc[160];
    snprintf(name, sizeof name, "HANKEL_P%d", nu);
    snprintf(doc, sizeof doc, "Hankel P_%d(w) - 1 coefficients of w^1..w^11, w = 1/x^2.", nu);
    print_f64_array(doc, name, p, 1, NASY);
    snprintf(name, sizeof name, "HANKEL_Q%d", nu);
    snprintf(doc, sizeof doc, "Hankel x * Q_%d(w) coefficients of w^0..w^11, w = 1/x^2.", nu);
    print_f64_array(doc, name, q, 0, NASY);
    for (int k = 0; k < 2 * NASY + 2; k++)
        mpfr_clear(a[k]);
    for (int k = 0; k < NASY; k++) {
        mpfr_clear(p[k]);
        mpfr_clear(q[k]);
    }
}

#define JN_NMAX 22
#define JN_K 15
#define JN_DD 4

/* jn series for 0 < x <= 2: J_n(x) = (x/2)^n sum_k c_k t^k, t = x^2/4, with
 * c_k = (-1)^k / (n! k! (n+1)...(n+k)) (so c_0 = 1/n!), for 2 <= n <= 22. */
static void emit_jn_series(void) {
    mpfr_t c, tmp;
    mpfr_inits2(PREC, c, tmp, (mpfr_ptr)0);
    printf("/// `J_n(x) = (x/2)^n sum_k c_k (x^2/4)^k` for 2 <= n <= %d: row n - 2 holds\n", JN_NMAX);
    printf("/// `[hi(c_0)..hi(c_%d), lo(c_0)..lo(c_%d)]`, `c_k = (-1)^k / (n! k! (n+1)...(n+k))`.\n", JN_K - 1, JN_DD - 1);
    printf("#[rustfmt::skip]\npub(super) static JN_SERIES: [[u64; %d]; %d] = [\n", JN_K + JN_DD, JN_NMAX - 1);
    for (int n = 2; n <= JN_NMAX; n++) {
        double lo[JN_DD];
        mpfr_fac_ui(c, (unsigned long)n, MPFR_RNDN);
        mpfr_ui_div(c, 1, c, MPFR_RNDN);
        printf("    [");
        for (int k = 0; k < JN_K; k++) {
            if (k > 0) {
                mpfr_div_ui(c, c, (unsigned long)k, MPFR_RNDN);
                mpfr_div_ui(c, c, (unsigned long)(n + k), MPFR_RNDN);
                mpfr_neg(c, c, MPFR_RNDN);
            }
            double h = mpfr_get_d(c, MPFR_RNDN);
            if (k < JN_DD) {
                mpfr_sub_d(tmp, c, h, MPFR_RNDN);
                lo[k] = mpfr_get_d(tmp, MPFR_RNDN);
            }
            printf("0x%016llx, ", (unsigned long long)f64_to_bits(h));
        }
        for (int k = 0; k < JN_DD; k++) {
            printf("0x%016llx%s", (unsigned long long)f64_to_bits(lo[k]),
                   k + 1 < JN_DD ? ", " : "");
        }
        printf("],\n");
    }
    printf("];\n");
    mpfr_clears(c, tmp, (mpfr_ptr)0);
}

int main(void) {
    mpfr_set_default_prec(PREC);
    printf("//! Tables for the Bessel functions `j0`, `j1`, `y0`, `y1` (see `bessel.rs`).\n//!\n//! Generated with MPFR (%d bits) by `scripts/generate_bessel_tables.c`. Do not edit.\n\n", PREC);
    emit_j("J0_TAB", 0);
    emit_j("J1_TAB", 1);
    emit_y("Y0_TAB", 0);
    emit_y("Y1_TAB", 1);
    clear_zeros();
    emit_log_series();
    emit_hankel(0);
    emit_hankel(1);
    emit_jn_series();
    return 0;
}
