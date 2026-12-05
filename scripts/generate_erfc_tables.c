/* Generate the near, direct, or tail erfc Taylor table with MPFR.
 * cc -O2 scripts/generate_erfc_tables.c -lmpfr -lgmp -o generate-erfc
 * ./generate-erfc near > src/math/erfc_near_data.rs
 */
#include <inttypes.h>
#include <mpfr.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#ifndef GENERATOR_PRECISION
#define GENERATOR_PRECISION 512
#endif

static void print_coefficient(double value, unsigned *column)
{
    uint64_t bits;
    memcpy(&bits, &value, sizeof bits);
    fputs(*column == 0 ? "        " : " ", stdout);
    printf("f64::from_bits(0x%016" PRIx64 "),", bits);
    *column = (*column + 1) % 4;
    if (*column == 0)
        putchar('\n');
}

static void print_split(mpfr_t value, mpfr_t remainder, int chop, unsigned *column)
{
    double high;
    if (chop < 0) {
        unsigned fraction_bits = (unsigned)-chop;
        mpfr_mul_2ui(remainder, value, fraction_bits, MPFR_RNDN);
        mpfr_rint(remainder, remainder, MPFR_RNDN);
        mpfr_div_2ui(remainder, remainder, fraction_bits, MPFR_RNDN);
        high = mpfr_get_d(remainder, MPFR_RNDN);
    } else {
        uint64_t bits;
        high = mpfr_get_d(value, MPFR_RNDN);
        memcpy(&bits, &high, sizeof bits);
        bits &= ~((UINT64_C(1) << chop) - 1);
        memcpy(&high, &bits, sizeof high);
    }
    mpfr_sub_d(remainder, value, high, MPFR_RNDN);
    print_coefficient(high, column);
    print_coefficient(mpfr_get_d(remainder, MPFR_RNDN), column);
}

static void generate(unsigned first, unsigned rows, unsigned shift, int scaled)
{
    mpfr_t center, value, previous, current, next, remainder, sqrt_pi, scale;
    mpfr_inits2(GENERATOR_PRECISION, center, value, previous, current, next,
                remainder, sqrt_pi, scale, (mpfr_ptr)0);
    mpfr_const_pi(sqrt_pi, MPFR_RNDN);
    mpfr_sqrt(sqrt_pi, sqrt_pi, MPFR_RNDN);

    for (unsigned bin = 0; bin < rows; ++bin) {
        mpfr_set_ui(center, 2 * (first + bin) + 1, MPFR_RNDN);
        mpfr_div_2ui(center, center, shift + 1, MPFR_RNDN);
        mpfr_erfc(value, center, MPFR_RNDN);
        mpfr_exp_t exponent = scaled ? mpfr_get_exp(value) - 1 : 0;
        unsigned column = 0;
        puts("    [");
        if (scaled) {
            mpfr_set_ui_2exp(scale, 1, exponent, MPFR_RNDN);
            print_coefficient(mpfr_get_d(scale, MPFR_RNDN), &column);
        }
        mpfr_mul_2si(value, value, -exponent, MPFR_RNDN);
        print_split(value, remainder, scaled ? -51 : -53, &column);

        /* The derivative about the center is erfc'(center) exp(-2 cz - z²). */
        mpfr_sqr(current, center, MPFR_RNDN);
        mpfr_neg(current, current, MPFR_RNDN);
        mpfr_exp(current, current, MPFR_RNDN);
        mpfr_mul_2ui(current, current, 1, MPFR_RNDN);
        mpfr_div(current, current, sqrt_pi, MPFR_RNDN);
        mpfr_mul_2si(current, current, -exponent, MPFR_RNDN);
        mpfr_neg(current, current, MPFR_RNDN);
        mpfr_set_zero(previous, 1);
        unsigned degree = scaled ? 11 : 7;
        for (unsigned k = 0; k < degree; ++k) {
            mpfr_div_ui(value, current, k + 1, MPFR_RNDN);
            if (k == 0)
                print_split(value, remainder, scaled ? 18 : -27, &column);
            else if (k == 1 && scaled)
                print_split(value, remainder, 37, &column);
            else
                print_coefficient(mpfr_get_d(value, MPFR_RNDN), &column);

            mpfr_mul(next, center, current, MPFR_RNDN);
            mpfr_add(next, next, previous, MPFR_RNDN);
            mpfr_mul_2ui(next, next, 1, MPFR_RNDN);
            mpfr_neg(next, next, MPFR_RNDN);
            mpfr_div_ui(next, next, k + 1, MPFR_RNDN);
            mpfr_set(previous, current, MPFR_RNDN);
            mpfr_set(current, next, MPFR_RNDN);
        }
        if (column != 0)
            putchar('\n');
        puts("    ],");
    }
    mpfr_clears(center, value, previous, current, next, remainder, sqrt_pi,
                scale, (mpfr_ptr)0);
}

int main(int argc, char *argv[])
{
    if (argc != 2) {
        fputs("usage: generate-erfc near|direct|tail\n", stderr);
        return 1;
    }

    const char *table = argv[1];
    if (strcmp(table, "near") && strcmp(table, "direct") && strcmp(table, "tail")) {
        fprintf(stderr, "unknown erfc table: %s\n", table);
        return 1;
    }

    puts("[");
    if (strcmp(table, "near") == 0) {
        generate(8, 248, 7, 0);
    } else if (strcmp(table, "direct") == 0) {
        generate(64, 64, 5, 1);
        generate(256, 256, 6, 1);
    } else {
        generate(512, 128, 6, 1);
    }
    puts("]");
}
