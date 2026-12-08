#include <stdlib.h>
#include "finite_field_arithmetic.h"
#include "linalg.h"

int gauss_solve(uint32_t *A, int rows, int cols, uint32_t *x, uint32_t p)
{
    int w = cols + 1;
    int *pivot_col = malloc(rows * sizeof(int));
    int r = 0;   /* prochaine ligne pivot */

    for (int c = 0; c < cols && r < rows; c++) {
        /* cherche un pivot non nul dans la colonne c */
        int s = r;
        while (s < rows && A[s * w + c] == 0)
            s++;
        if (s == rows)
            continue;

        for (int j = 0; j < w; j++) {
            uint32_t tmp = A[s * w + j];
            A[s * w + j] = A[r * w + j];
            A[r * w + j] = tmp;
        }

        /* normalise la ligne pivot */
        uint32_t inv = ff_inv(A[r * w + c], p);
        for (int j = c; j < w; j++)
            A[r * w + j] = ff_mul(A[r * w + j], inv, p);

        /* élimine la colonne c dans toutes les autres lignes */
        for (int i = 0; i < rows; i++) {
            uint32_t f = A[i * w + c];
            if (i == r || f == 0)
                continue;
            for (int j = c; j < w; j++)
                A[i * w + j] = (A[i * w + j] + (uint64_t)(p - f) * A[r * w + j]) % p;
        }
        pivot_col[r++] = c;
    }

    /* les lignes restantes doivent être de la forme 0 = 0 */
    for (int i = r; i < rows; i++) {
        if (A[i * w + cols] != 0) {
            free(pivot_col);
            return -1;
        }
    }

    for (int j = 0; j < cols; j++)
        x[j] = 0;
    for (int k = 0; k < r; k++)
        x[pivot_col[k]] = A[k * w + cols];

    free(pivot_col);
    return 0;
}
