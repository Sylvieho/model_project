/* test_wb.c -- random messages with 0..e random errors: check that G = W * E. */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "finite_field_arithmetic.h"

int encode(ff_elem *c, const ff_elem *w, size_t n, const ff_elem *a, size_t N, uint32_t p);
int wb_solve(ff_elem *G, ff_elem *E, const ff_elem *y, const ff_elem *a,
             size_t N, size_t n, uint32_t p);

int main(void)
{
    uint32_t p = 101;
    size_t n = 3, N = 9;
    size_t e = (N - n) / 2;                       /* = 3 errors at most */
    ff_elem a[9] = {0, 1, 2, 3, 4, 5, 6, 7, 8};   /* distinct points */
    ff_elem w[3], c[9], y[9], G[6], E[4], WE[6];
    int ok = 1;

    srand(time(NULL));
    for (int t = 0; t < 10; t++) {
        for (size_t i = 0; i < n; i++)
            w[i] = rand() % p;
        encode(c, w, n, a, N, p);

        /* y = c(w) with nb_err errors on consecutive positions */
        for (size_t j = 0; j < N; j++)
            y[j] = c[j];
        size_t nb_err = rand() % (e + 1);         /* 0, 1, ..., e */
        size_t start = rand() % N;
        for (size_t k = 0; k < nb_err; k++) {
            size_t pos = (start + k) % N;
            y[pos] = (c[pos] + 1 + rand() % (p - 1)) % p;   /* always != c[pos] */
        }

        int status = wb_solve(G, E, y, a, N, n, p);

        /* W * E, coefficient by coefficient */
        for (size_t k = 0; k < n + e; k++)
            WE[k] = 0;
        for (size_t i = 0; i < n; i++)
            for (size_t k = 0; k <= e; k++)
                WE[i + k] = ff_add(WE[i + k], ff_mul(w[i], E[k], p), p);

        int good = (status == 0);
        for (size_t k = 0; good && k < n + e; k++)
            if (G[k] != WE[k])
                good = 0;

        printf("%zu erreur(s) : G = W*E ? %s\n", nb_err, good ? "OK" : "ERREUR");
        if (!good)
            ok = 0;
    }

    printf(ok ? "OK\n" : "ERREUR\n");
    return !ok;
}
