#ifndef HPCSF_SIQS_H
#define HPCSF_SIQS_H

#include "modmath.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    int num_threads;
    bool verbose;
    double timeout_sec; /* 0 = no timeout */
} hpcsf_siqs_params;

typedef struct {
    uint32_t multiplier_k;
    uint32_t fb_size;
    uint32_t sieve_half;
    uint32_t full_rels;
    uint32_t partial_rels;
    uint32_t poly_a_count;
    double sieve_sec;
    double linalg_sec;
    uint32_t lp_cycles;
} hpcsf_siqs_stats;

/* Multi-threaded AVX2 Self-Initializing Quadratic Sieve with Double Large Prime (2LP) Variation.
 * Returns true if a non-trivial factor of n is found. */
bool hpcsf_factor_siqs(hpcsf_value *factor, const hpcsf_value *n, const hpcsf_prime_table *pt,
                 const hpcsf_siqs_params *params, hpcsf_siqs_stats *stats_out);

/* Self-test for sparse 64-wide GF(2) Block Lanczos linear algebra. */
bool hpcsf_siqs_selftest_linalg(void);

/* Self-test for Double Large Prime (2LP) cofactor splitter and cycle graph. */
bool hpcsf_siqs_selftest_2lp(void);

#ifdef __cplusplus
}
#endif

#endif /* HPCSF_SIQS_H */
