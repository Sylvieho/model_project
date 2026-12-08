#ifndef DFT_H
#define DFT_H

#include <stdint.h>

/* Tâche 4.2 : DFT de taille N (puissance de 2), en place, par Cooley-Tukey.
 * a[i] <- somme_j a[j] * alpha^(i*j)   (alpha racine N-ième primitive) */
void dft(uint32_t *a, int N, uint32_t alpha, uint32_t p);

/* DFT inverse : multiplication par la matrice inverse de Omega_alpha. */
void idft(uint32_t *a, int N, uint32_t alpha, uint32_t p);

#endif
