#ifndef HPCSF_GNFS_SQRT_H
#define HPCSF_GNFS_SQRT_H

#include "gnfs_poly.h"
#include "gnfs_fb.h"
#include "gnfs_sieve.h"
#include "bigint.h"
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Compute the rational side square root mod N for a dependency subset:
 *   rel_indices[0..n_rels-1] indexes into rs->rels[].
 *   On success, writes X mod N such that X^2 == prod (a_i - b_i * m) (mod N). */
bool hpcsf_gnfs_rational_sqrt(hpcsf_value *out_x,
                              const hpcsf_value *n,
                              const hpcsf_gnfs_poly *poly,
                              const hpcsf_gnfs_fb *fb,
                              const hpcsf_gnfs_rel_set *rs,
                              const uint32_t *rel_indices,
                              uint32_t n_rels);

/* Compute the algebraic side square root mod N using Couveignes' method
 * over inert primes p where f(x) is irreducible mod p, then reconstructs
 * via CRT (Garner's algorithm) and evaluates at m mod N.
 *
 * For non-monic f(x) with leading coefficient c_d, both sides are multiplied
 * by f'(m) to clear denominators (handled inside hpcsf_gnfs_extract_factor). */
bool hpcsf_gnfs_algebraic_sqrt(hpcsf_value *out_y,
                               const hpcsf_value *n,
                               const hpcsf_gnfs_poly *poly,
                               const hpcsf_prime_table *pt,
                               const hpcsf_gnfs_rel_set *rs,
                               const uint32_t *rel_indices,
                               uint32_t n_rels);

/* Try extracting a non-trivial factor of N from a GF(2) dependency.
 * Returns true and writes factor (1 < factor < N) into factor_out if found. */
bool hpcsf_gnfs_extract_factor(hpcsf_value *factor_out,
                               const hpcsf_value *n,
                               const hpcsf_gnfs_poly *poly,
                               const hpcsf_gnfs_fb *fb,
                               const hpcsf_prime_table *pt,
                               const hpcsf_gnfs_rel_set *rs,
                               const uint32_t *rel_indices,
                               uint32_t n_rels);

#ifdef __cplusplus
}
#endif

#endif /* HPCSF_GNFS_SQRT_H */
