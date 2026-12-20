#ifndef HPCSF_ECM_H
#define HPCSF_ECM_H

#include "modmath.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    uint32_t B1;
    uint32_t B2;
    uint32_t max_curves;
    int num_threads;
    uint64_t seed;
    bool verbose;
} hpcsf_ecm_params;

/* Runs multi-threaded CPU Montgomery ECM (Stage 1 + Stage 2 BSGS).
 * Returns true if a non-trivial factor of n is found and stored in *factor. */
bool hpcsf_factor_ecm_cpu(hpcsf_value *factor, const hpcsf_value *n, const hpcsf_prime_table *pt,
                    const hpcsf_ecm_params *params, uint32_t *curves_done_out);

#ifdef __cplusplus
}
#endif

#endif /* HPCSF_ECM_H */
