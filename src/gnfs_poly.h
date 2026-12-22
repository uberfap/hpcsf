#ifndef HPCSF_GNFS_POLY_H
#define HPCSF_GNFS_POLY_H

#include "bigint.h"
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

#define HPCSF_GNFS_MAX_DEG 7

typedef struct {
    int degree;                                /* d */
    hpcsf_value m;                             /* rational root: g(x) = x - m */
    hpcsf_value coeff[HPCSF_GNFS_MAX_DEG + 1]; /* f(x) = sum_{i=0}^{d} coeff[i] * x^i */
} hpcsf_gnfs_poly;

/* Select a nearby base-m expansion with f(m)==N, exact requested degree,
 * monic leading coefficient and an irreducible-mod-prime witness.
 * Bounded search; false means no supported candidate found. */
bool hpcsf_gnfs_poly_select_base_m(hpcsf_gnfs_poly *out,
                                   const hpcsf_value *n,
                                   int degree);

/* Baseline in slot zero, then up to cap-1 distinct better-scoring cubics. */
uint32_t hpcsf_gnfs_poly_shortlist(hpcsf_gnfs_poly *out, double *scores, uint32_t cap,
                                 const hpcsf_value *n, int degree, int32_t A,
                                 uint32_t B, uint32_t ba);

/* Experimental cubic scoring. Baseline retained if no candidate scores better. */
bool hpcsf_gnfs_poly_select_scored(hpcsf_gnfs_poly *out, const hpcsf_value *n,
                                  int degree, int32_t A, uint32_t B, uint32_t ba,
                                  double *before, double *after);
/* Test irreducibility modulo a prime p (caller guarantees p is prime). */
bool hpcsf_gnfs_poly_is_inert(const hpcsf_gnfs_poly *poly, uint32_t p);

/* Verify f(m) == N using Horner's method. */
bool hpcsf_gnfs_poly_verify(const hpcsf_gnfs_poly *poly,
                            const hpcsf_value *n);

/* Evaluate f(x) mod p (for prime p <= 2^32-1) using Horner's method. */
uint64_t hpcsf_gnfs_poly_eval_mod_u64(const hpcsf_gnfs_poly *poly,
                                      uint64_t x, uint64_t p);

/* Evaluate f'(x) mod p using Horner's method. */
uint64_t hpcsf_gnfs_poly_deriv_mod_u64(const hpcsf_gnfs_poly *poly,
                                       uint64_t x, uint64_t p);

bool hpcsf_gnfs_poly_selftest(void);

#ifdef __cplusplus
}
#endif

#endif /* HPCSF_GNFS_POLY_H */
