#include <stdlib.h>
#include <string.h>
#include "finite_field_arithmetic.h"
#include "poly.h"

uint32_t poly_eval(const uint32_t *f, int len, uint32_t x, uint32_t p)
{
    uint32_t r = 0;
    for (int i = len - 1; i >= 0; i--)
        r = ff_add(ff_mul(r, x, p), f[i], p);
    return r;
}

int poly_div_exact(const uint32_t *g, int len_g,
                   const uint32_t *e, int len_e,
                   uint32_t *q, uint32_t p)
{
    int len_q = len_g - len_e + 1;
    uint32_t *r = malloc(len_g * sizeof(uint32_t));
    memcpy(r, g, len_g * sizeof(uint32_t));

    for (int d = len_q - 1; d >= 0; d--) {
        uint32_t c = r[d + len_e - 1];   /* e est unitaire */
        q[d] = c;
        /* r -= c * x^d * e  (un seul % par ligne, pour aller vite) */
        for (int j = 0; j < len_e; j++)
            r[d + j] = (r[d + j] + (uint64_t)(p - c) * e[j]) % p;
    }

    int ok = 0;
    for (int i = 0; i < len_e - 1; i++)
        if (r[i] != 0)
            ok = -1;
    free(r);
    return ok;
}
