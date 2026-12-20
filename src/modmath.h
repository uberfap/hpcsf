#ifndef HPCSF_MODMATH_H
#define HPCSF_MODMATH_H

#include "bigint.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Precomputed prime table (sieved up to limit) */
typedef struct {
    uint32_t *primes;
    size_t count;
    uint32_t limit;
} hpcsf_prime_table;

bool hpcsf_primes_init(hpcsf_prime_table *pt, uint32_t limit);
void hpcsf_primes_free(hpcsf_prime_table *pt);

/* 64-bit modular helpers */
static inline uint64_t hpcsf_u64_mulmod(uint64_t a, uint64_t b, uint64_t m) {
    uint64_t hi, lo, rem;
    if (a >= m) a %= m;
    if (b >= m) b %= m;
    lo = _umul128(a, b, &hi);
    (void)_udiv128(hi, lo, m, &rem);
    return rem;
}

uint64_t hpcsf_u64_powmod(uint64_t base, uint64_t exp, uint64_t m);
int hpcsf_u64_legendre(uint64_t a, uint64_t p);
int hpcsf_u64_jacobi(uint64_t a, uint64_t n);
/* Returns r such that r^2 == n (mod p), assuming odd prime p and legendre(n,p)==1. Returns 0 if n==0. */
uint64_t hpcsf_u64_tonelli_shanks(uint64_t n, uint64_t p);

/* Primality testing */
bool hpcsf_u64_is_prime(uint64_t n);
bool hpcsf_is_prime(const hpcsf_value *n, int mr_rounds);

/* Fast thread-local PRNG (xoshiro256**) */
typedef struct {
    uint64_t s[4];
} hpcsf_rng;

void hpcsf_rng_seed(hpcsf_rng *r, uint64_t seed);
uint64_t hpcsf_rng_next(hpcsf_rng *r);
uint64_t hpcsf_rng_range(hpcsf_rng *r, uint64_t lo, uint64_t hi_excl);

/* High-resolution monotonic wall clock in seconds */
double hpcsf_now_sec(void);

#ifdef __cplusplus
}
#endif

#endif /* HPCSF_MODMATH_H */
