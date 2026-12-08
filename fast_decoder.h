#ifndef FAST_DECODER_H
#define FAST_DECODER_H

#include <stdint.h>

/* Tâche 4.3 : encodage par DFT. Points a_i = alpha^i, N = p - 1.
 * c = DFT de w complété par des zéros. */
void rs_encode_fast(const uint32_t *w, int n, int N, uint32_t alpha,
                    uint32_t *c, uint32_t p);

/* Décodage de Welch-Berlekamp accéléré par la DFT.
 * Même contrat que wb_decode, avec a_i = alpha^i. */
int wb_decode_fast(const uint32_t *y, int N, int n, uint32_t alpha,
                   uint32_t *w, uint32_t p);

#endif
