#ifndef LINALG_H
#define LINALG_H

#include <stdint.h>

/* Résout A x = b par pivot de Gauss-Jordan.
 * A est la matrice augmentée, rows x (cols + 1), stockée ligne par ligne,
 * la dernière colonne étant b. A est modifiée.
 * Les variables libres sont mises à 0.
 * Renvoie 0 si le système a une solution, -1 sinon. */
int gauss_solve(uint32_t *A, int rows, int cols, uint32_t *x, uint32_t p);

#endif
