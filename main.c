#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "finite_field_arithmetic.h"
#include "reed_solomon.h"
#include "welch_berlekamp.h"
#include "dft.h"
#include "fast_decoder.h"

static double now(void)
{
    return (double)clock() / CLOCKS_PER_SEC;
}

static int same(const uint32_t *x, const uint32_t *y, int len)
{
    return memcmp(x, y, len * sizeof(uint32_t)) == 0;
}

/* Change `count` positions distinctes de y en une valeur différente. */
static void add_errors(uint32_t *y, int N, int count, uint32_t p)
{
    int *idx = malloc(N * sizeof(int));
    for (int i = 0; i < N; i++)
        idx[i] = i;
    for (int k = 0; k < count; k++) {
        int j = k + rand() % (N - k);
        int tmp = idx[k]; idx[k] = idx[j]; idx[j] = tmp;
        y[idx[k]] = (y[idx[k]] + 1 + rand() % (p - 1)) % p;
    }
    free(idx);
}

/* Teste et chronomètre les décodeurs pour (N, n, alpha). */
static void run(int N, int n, uint32_t alpha, int with_slow, int reps)
{
    uint32_t p = N + 1;
    int e = (N - n) / 2;
    uint32_t *a = malloc(N * sizeof(uint32_t));
    uint32_t *w = malloc(n * sizeof(uint32_t));
    uint32_t *c = malloc(N * sizeof(uint32_t));
    uint32_t *y = malloc(N * sizeof(uint32_t));
    uint32_t *r = malloc(N * sizeof(uint32_t));

    for (int i = 0; i < N; i++)
        a[i] = ff_pow(alpha, i, p);
    for (int i = 0; i < n; i++)
        w[i] = rand() % p;

    rs_encode_fast(w, n, N, alpha, c, p);
    if (with_slow) {
        rs_encode(w, n, a, N, r, p);
        printf("  encodage naif == encodage DFT : %s\n", same(r, c, N) ? "ok" : "ECHEC");
        rs_decode(c, a, n, r, p);
        printf("  Lagrange sans erreur           : %s\n", same(r, w, n) ? "ok" : "ECHEC");
    }

    memcpy(y, c, N * sizeof(uint32_t));
    add_errors(y, N, e, p);
    printf("  N=%d n=%d p=%u, %d erreurs\n", N, n, p, e);

    if (with_slow) {
        double t = now();
        int st = 0;
        for (int k = 0; k < reps; k++)
            st = wb_decode(y, a, N, n, r, p);
        t = (now() - t) / reps;
        printf("  Welch-Berlekamp (Tache 3) : %s, %.6f s\n",
               (st == 0 && same(r, w, n)) ? "ok" : "ECHEC", t);
    }

    double t = now();
    int st = 0;
    for (int k = 0; k < reps; k++)
        st = wb_decode_fast(y, N, n, alpha, r, p);
    t = (now() - t) / reps;
    printf("  Welch-Berlekamp + DFT     : %s, %.6f s\n",
           (st == 0 && same(r, w, n)) ? "ok" : "ECHEC", t);

    /* moins d'erreurs que e : doit aussi marcher */
    memcpy(y, c, N * sizeof(uint32_t));
    add_errors(y, N, e / 3, p);
    st = wb_decode_fast(y, N, n, alpha, r, p);
    printf("  DFT avec %d erreurs seulement : %s\n", e / 3,
           (st == 0 && same(r, w, n)) ? "ok" : "ECHEC");

    free(a); free(w); free(c); free(y); free(r);
}

int main(void)
{
    srand(12345);
    puts("== N=16 ==");      run(16, 8, 3, 1, 2000);
    puts("== N=256 ==");     run(256, 64, 3, 1, 3);
    puts("== N=65536 ==");   run(65536, 64512, 3, 0, 1);
    return 0;
}
