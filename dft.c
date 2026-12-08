#include "finite_field_arithmetic.h"
#include "dft.h"

void dft(uint32_t *a, int N, uint32_t alpha, uint32_t p)
{
    /* permutation par inversion de bits */
    for (int i = 1, j = 0; i < N; i++) {
        int bit = N >> 1;
        for (; j & bit; bit >>= 1)
            j ^= bit;
        j ^= bit;
        if (i < j) {
            uint32_t tmp = a[i];
            a[i] = a[j];
            a[j] = tmp;
        }
    }

    /* papillons : blocs de taille 2, 4, 8, ..., N */
    for (int len = 2; len <= N; len <<= 1) {
        uint32_t w_len = ff_pow(alpha, N / len, p);
        for (int i = 0; i < N; i += len) {
            uint32_t w = 1;
            for (int k = 0; k < len / 2; k++) {
                uint32_t u = a[i + k];
                uint32_t v = ff_mul(a[i + k + len / 2], w, p);
                a[i + k] = ff_add(u, v, p);
                a[i + k + len / 2] = ff_add(u, ff_neg(v, p), p);
                w = ff_mul(w, w_len, p);
            }
        }
    }
}

void idft(uint32_t *a, int N, uint32_t alpha, uint32_t p)
{
    dft(a, N, ff_inv(alpha, p), p);
    uint32_t n_inv = ff_inv(N, p);
    for (int i = 0; i < N; i++)
        a[i] = ff_mul(a[i], n_inv, p);
}
