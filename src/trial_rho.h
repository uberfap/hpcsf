#ifndef PF_TRIAL_RHO_H
#define PF_TRIAL_RHO_H

#include "modmath.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Trial division up to pt->primes[i] <= limit. Returns true if a non-trivial factor is found. */
bool factor_trial(BigInt *factor, const BigInt *n, const PrimeTable *pt, uint32_t limit);

/* Fast 64-bit Brent Pollard's Rho using Montgomery arithmetic. */
uint64_t rho_brent_u64(uint64_t n, uint64_t max_iters);

/* Multi-limb Brent Pollard's Rho using Montgomery arithmetic. */
bool factor_rho_brent(BigInt *factor, const BigInt *n, uint64_t max_iters);

/* Pollard's p-1 Stage 1 (Montgomery exponentiation). */
bool factor_pm1(BigInt *factor, const BigInt *n, const PrimeTable *pt, uint32_t B1);

#ifdef __cplusplus
}
#endif

#endif /* PF_TRIAL_RHO_H */
