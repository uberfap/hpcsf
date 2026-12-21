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

/* Select the algebraic square-root backend. AUTO uses norm-aligned CRT for
 * odd degrees and Hensel for even degrees; VERIFY compares both up to sign. */
typedef enum {
    HPCSF_GNFS_SQRT_AUTO = 0,
    HPCSF_GNFS_SQRT_CRT,
    HPCSF_GNFS_SQRT_HENSEL,
    HPCSF_GNFS_SQRT_VERIFY
} hpcsf_gnfs_sqrt_mode;

/* Check availability of inert primes before relation collection. */
bool hpcsf_gnfs_sqrt_preflight(const hpcsf_gnfs_poly *poly, const hpcsf_prime_table *pt,
                                hpcsf_gnfs_sqrt_mode mode, bool verbose);

bool hpcsf_gnfs_algebraic_sqrt_ex(hpcsf_value *out_y,
                                  const hpcsf_value *n,
                                  const hpcsf_gnfs_poly *poly,
                                  const hpcsf_gnfs_fb *fb,
                                  const hpcsf_prime_table *pt,
                                  const hpcsf_gnfs_rel_set *rs,
                                  const uint32_t *rel_indices,
                                  uint32_t n_rels, hpcsf_gnfs_sqrt_mode mode,
                                  unsigned threads);

/* Automatic backend, with a single CRT worker for callers of the legacy API. */
bool hpcsf_gnfs_algebraic_sqrt(hpcsf_value *out_y,
                               const hpcsf_value *n,
                               const hpcsf_gnfs_poly *poly,
                               const hpcsf_gnfs_fb *fb,
                               const hpcsf_prime_table *pt,
                               const hpcsf_gnfs_rel_set *rs,
                               const uint32_t *rel_indices,
                               uint32_t n_rels);

bool hpcsf_gnfs_extract_factor_ex(hpcsf_value *factor_out,
                                  const hpcsf_value *n,
                                  const hpcsf_gnfs_poly *poly,
                                  const hpcsf_gnfs_fb *fb,
                                  const hpcsf_prime_table *pt,
                                  const hpcsf_gnfs_rel_set *rs,
                                  const uint32_t *rel_indices,
                                  uint32_t n_rels, hpcsf_gnfs_sqrt_mode mode,
                                  unsigned threads);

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

/* Known-square, nonsquare and threaded CRT regression tests. */
bool hpcsf_gnfs_sqrt_selftest(void);

#ifdef __cplusplus
}
#endif

#endif /* HPCSF_GNFS_SQRT_H */