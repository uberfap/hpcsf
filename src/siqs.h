#ifndef PF_SIQS_H
#define PF_SIQS_H

#include "modmath.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    int num_threads;
    bool verbose;
    double timeout_sec; /* 0 = no timeout */
} SiqsParams;

typedef struct {
    uint32_t multiplier_k;
    uint32_t fb_size;
    uint32_t sieve_half;
    uint32_t full_rels;
    uint32_t partial_rels;
    uint32_t poly_a_count;
    double sieve_sec;
    double linalg_sec;
} SiqsStats;

/* Multi-threaded AVX2 Self-Initializing Quadratic Sieve with Single Large Prime Variation.
 * Returns true if a non-trivial factor of n is found. */
bool factor_siqs(BigInt *factor, const BigInt *n, const PrimeTable *pt,
                 const SiqsParams *params, SiqsStats *stats_out);

#ifdef __cplusplus
}
#endif

#endif /* PF_SIQS_H */
