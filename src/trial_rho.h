#ifndef HPCSF_TRIAL_RHO_H
#define HPCSF_TRIAL_RHO_H

#include "modmath.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Trial division up to pt->primes[i] <= limit. Returns true if a non-trivial factor is found. */
bool hpcsf_factor_trial(hpcsf_value *factor, const hpcsf_value *n, const hpcsf_prime_table *pt, uint32_t limit);

/* Fast 64-bit Brent Pollard's Rho using Montgomery arithmetic. */
uint64_t hpcsf_rho_brent_u64(uint64_t n, uint64_t max_iters);

/* Multi-limb Brent Pollard's Rho using Montgomery arithmetic. */
bool hpcsf_factor_rho_brent(hpcsf_value *factor, const hpcsf_value *n, uint64_t max_iters);

/* Pollard's p-1 Stage 1 (Montgomery exponentiation). */
bool hpcsf_factor_pm1(hpcsf_value *factor, const hpcsf_value *n, const hpcsf_prime_table *pt, uint32_t B1);

#ifdef __cplusplus
}
#endif

#endif /* HPCSF_TRIAL_RHO_H */
