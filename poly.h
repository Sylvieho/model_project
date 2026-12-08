#ifndef POLY_H
#define POLY_H

#include <stdint.h>

/* Un polynôme est un tableau de coefficients : f[i] = coefficient de x^i. */

/* Évalue f (len coefficients) en x, par la méthode de Horner. */
uint32_t poly_eval(const uint32_t *f, int len, uint32_t x, uint32_t p);

/* Division exacte g / e, avec e unitaire (dernier coefficient = 1).
 * Écrit le quotient dans q (len_g - len_e + 1 coefficients).
 * Renvoie 0 si le reste est nul, -1 sinon. */
int poly_div_exact(const uint32_t *g, int len_g,
                   const uint32_t *e, int len_e,
                   uint32_t *q, uint32_t p);

#endif
