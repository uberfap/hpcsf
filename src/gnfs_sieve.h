#ifndef HPCSF_GNFS_SIEVE_H
#define HPCSF_GNFS_SIEVE_H

#include "gnfs_poly.h"
#include "gnfs_fb.h"
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    int64_t  a;
    uint32_t b;
    bool     r_neg;          /* sign of (a - b*m) */
    uint64_t qc_mask;        /* quadratic character parity bits (bit k = 1 iff Legendre == -1) */
    uint32_t *rfb_idx;       /* sparse odd-exponent rational FB indices */
    uint32_t rfb_n;
    uint32_t *afb_idx;       /* sparse odd-exponent algebraic FB indices */
    uint32_t afb_n;
    uint32_t rational_lp;    /* pending rational prime outside the base, or 0 */
    uint32_t algebraic_lp;   /* pending algebraic prime outside the base, or 0 */
    uint32_t algebraic_lp_r; /* simple root a/b mod algebraic_lp when algebraic_lp != 0 */
} hpcsf_gnfs_rel;

typedef struct {
    hpcsf_gnfs_rel *rels;
    uint32_t len;
    uint32_t cap;
    uint64_t cand_hits;
    uint32_t lines_sieved;
    uint32_t lp_partial, lp_distinct;
    uint32_t alp_partial, alp_distinct;
    uint32_t both_lp_partial;
} hpcsf_gnfs_rel_set;

typedef struct {
    int32_t  sieve_a;        /* sieve a in [-sieve_a, sieve_a] */
    uint32_t b_max;          /* sieve b in [1, b_max] */
    uint32_t target_rels;    /* stop once this many net relations are found */
    uint32_t skip_p;         /* skip primes < skip_p during log sieve (compensated by slack) */
    uint8_t  r_slack;        /* rational threshold slack (in quantized log2 units) */
    uint8_t  a_slack;        /* algebraic threshold slack (in quantized log2 units) */
    bool     verbose;
    uint32_t rational_lp_bound;  /* 0 = full smooth only */
    uint32_t algebraic_lp_bound; /* 0 = full smooth only */
} hpcsf_gnfs_sieve_params;

/* Full smooth and optional single-large-prime rows. */
bool hpcsf_gnfs_line_sieve(hpcsf_gnfs_rel_set *out,
                           const hpcsf_gnfs_poly *poly,
                           const hpcsf_gnfs_fb *fb,
                           const hpcsf_gnfs_sieve_params *params);

/* Append distinct pending rational primes to the base and to each row's
 * parity indices. Singleton filtering then removes unmatched rows. */
bool hpcsf_gnfs_promote_rational_lps(hpcsf_gnfs_rel_set *rs, hpcsf_gnfs_fb *fb,
                                     const hpcsf_gnfs_poly *poly);

/* Append distinct pending root-specific algebraic prime ideals (p, r) to
 * the algebraic base and to each row's parity indices. */
bool hpcsf_gnfs_promote_algebraic_lps(hpcsf_gnfs_rel_set *rs, hpcsf_gnfs_fb *fb,
                                      const hpcsf_gnfs_poly *poly);

void hpcsf_gnfs_rel_set_free(hpcsf_gnfs_rel_set *rs);

bool hpcsf_gnfs_sieve_selftest(void);

/* Compute rational norm |a - b*m| and sign flag (*is_neg = (a - b*m < 0)). */
void hpcsf_gnfs_rational_norm(hpcsf_value *out, bool *is_neg,
                              const hpcsf_gnfs_poly *poly,
                              int64_t a, uint32_t b);

/* Compute algebraic norm |b^d * f(a/b)| = |sum c_i * a^i * b^(d-i)|. */
void hpcsf_gnfs_algebraic_norm(hpcsf_value *out,
                               const hpcsf_gnfs_poly *poly,
                               int64_t a, uint32_t b);

#ifdef __cplusplus
}
#endif

#endif /* HPCSF_GNFS_SIEVE_H */
