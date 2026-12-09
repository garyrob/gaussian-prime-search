#include <gmp.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>

struct prime_workspace {
    mpz_t norm;
    mpz_t other;
};

struct prime_workspace *gauss_workspace_new(void) {
    struct prime_workspace *w = malloc(sizeof(*w));
    if (w != NULL) {
        mpz_init2(w->norm, 257);
        mpz_init2(w->other, 128);
    }
    return w;
}

void gauss_workspace_free(struct prime_workspace *w) {
    mpz_clear(w->other);
    mpz_clear(w->norm);
    free(w);
}

static void set_magnitude(mpz_t z, uint64_t hi, uint64_t lo) {
#if ULONG_MAX == UINT64_MAX
    if (hi == 0) {
        mpz_set_ui(z, (unsigned long)lo);
        return;
    }
#endif
    const uint64_t words[] = {lo, hi};
    mpz_import(z, hi == 0 ? 1 : 2, -1, sizeof(words[0]), 0, 0, words);
}

// Axis callers pass the nonzero magnitude in x and zero in y.
// For two nonzero coordinates the norm may exceed 128 bits.
int gauss_probable(struct prime_workspace *w, uint64_t xh, uint64_t xl,
                   uint64_t yh, uint64_t yl) {
    set_magnitude(w->norm, xh, xl);
    if (yh != 0 || yl != 0) {
        set_magnitude(w->other, yh, yl);
        mpz_mul(w->norm, w->norm, w->norm);
        mpz_addmul(w->norm, w->other, w->other);
    }
    return mpz_probab_prime_p(w->norm, 30) != 0;
}
