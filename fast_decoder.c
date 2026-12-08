#include <stdlib.h>
#include <string.h>
#include "finite_field_arithmetic.h"
#include "dft.h"
#include "linalg.h"
#include "poly.h"
#include "fast_decoder.h"

void rs_encode_fast(const uint32_t *w, int n, int N, uint32_t alpha,
                    uint32_t *c, uint32_t p)
{
    memset(c, 0, N * sizeof(uint32_t));
    memcpy(c, w, n * sizeof(uint32_t));
    dft(c, N, alpha, p);
}

int wb_decode_fast(const uint32_t *y, int N, int n, uint32_t alpha,
                   uint32_t *w, uint32_t p)
{
    int e = (N - n) / 2;

    /* Y = polynôme d'interpolation de y (taille N) : Y = Omega^-1 * y */
    uint32_t *Y = malloc(N * sizeof(uint32_t));
    memcpy(Y, y, N * sizeof(uint32_t));
    idft(Y, N, alpha, p);

    /* On a G = Y * E mod (x^N - 1) et deg G < n + e.
     * Les coefficients de x^k, k >= n + e, de Y * E sont donc nuls :
     * c'est un système en les seuls coefficients de E (bloc bas). */
    int rows = N - n - e;
    uint32_t *A = malloc((size_t)rows * (e + 1) * sizeof(uint32_t));
    uint32_t *E = malloc((e + 1) * sizeof(uint32_t));
    for (int r = 0; r < rows; r++) {
        int k = n + e + r;
        for (int j = 0; j < e; j++)
            A[(size_t)r * (e + 1) + j] = Y[(k - j + N) % N];
        A[(size_t)r * (e + 1) + e] = ff_neg(Y[(k - e + N) % N], p);
    }

    int status = gauss_solve(A, rows, e, E, p);
    E[e] = 1;

    if (status == 0) {
        /* bloc haut : G = Y * E mod (x^N - 1), coefficients 0..n+e-1 */
        uint32_t *G = malloc((n + e) * sizeof(uint32_t));
        for (int k = 0; k < n + e; k++) {
            uint64_t s = 0;
            for (int j = 0; j <= e; j++)
                s = (s + (uint64_t)E[j] * Y[(k - j + N) % N]) % p;
            G[k] = (uint32_t)s;
        }
        status = poly_div_exact(G, n + e, E, e + 1, w, p);
        free(G);
    }
    free(Y);
    free(A);
    free(E);
    return status;
}
