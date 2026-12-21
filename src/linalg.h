#ifndef HPCSF_LINALG_H
#define HPCSF_LINALG_H

#include "modmath.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Sparse CSR GF(2) matrix:
 * `nrows` relations (columns of B), `ncols` factor-base primes + sign/QC bits (rows of B).
 * Block Lanczos finds non-zero vectors x in GF(2)^nrows with B * x == 0. */
typedef struct {
    uint32_t nrows;      /* number of relations */
    uint32_t ncols;      /* number of columns (primes + sign + QC bits) */
    uint32_t *col_off;   /* CSR offsets by relation r: size nrows + 1 */
    uint32_t *col_idx;   /* active column indices for relation r */
} hpcsf_sparse_mat;

/* Free buffers owned by a sparse matrix. */
void hpcsf_spmat_free(hpcsf_sparse_mat *sm);

/* AVX2 bit-packed GF(2) XOR helper: dst[0..nwords-1] ^= src[0..nwords-1]. */
void hpcsf_gf2_xor_rows(uint64_t *dst, const uint64_t *src, size_t nwords);

/* Solve B * x == 0 over GF(2) using 64-wide Montgomery Block Lanczos.
 * Returns heap-allocated uint64_t[sm->nrows] (caller frees), or NULL on failure.
 * *valid_mask_out holds bitmask of verified non-zero nullspace columns (0..63). */
uint64_t *hpcsf_block_lanczos(const hpcsf_sparse_mat *sm, uint64_t *valid_mask_out, bool verbose);

/* Self-test for sparse 64-wide GF(2) Block Lanczos linear algebra. */
bool hpcsf_linalg_selftest(void);

#ifdef __cplusplus
}
#endif

#endif /* HPCSF_LINALG_H */
