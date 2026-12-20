#ifndef PF_ECM_H
#define PF_ECM_H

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
} EcmParams;

/* Runs multi-threaded CPU Montgomery ECM (Stage 1 + Stage 2 BSGS).
 * Returns true if a non-trivial factor of n is found and stored in *factor. */
bool factor_ecm_cpu(BigInt *factor, const BigInt *n, const PrimeTable *pt,
                    const EcmParams *params, uint32_t *curves_done_out);

#ifdef __cplusplus
}
#endif

#endif /* PF_ECM_H */
