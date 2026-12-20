#ifndef PF_MODMATH_H
#define PF_MODMATH_H

#include "bigint.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Precomputed prime table (sieved up to limit) */
typedef struct {
    uint32_t *primes;
    size_t count;
    uint32_t limit;
} PrimeTable;

bool primes_init(PrimeTable *pt, uint32_t limit);
void primes_free(PrimeTable *pt);

/* 64-bit modular helpers */
static inline uint64_t mulmod_u64(uint64_t a, uint64_t b, uint64_t m) {
    uint64_t hi, lo, rem;
    if (a >= m) a %= m;
    if (b >= m) b %= m;
    lo = _umul128(a, b, &hi);
    (void)_udiv128(hi, lo, m, &rem);
    return rem;
}

uint64_t powmod_u64(uint64_t base, uint64_t exp, uint64_t m);
int legendre_u64(uint64_t a, uint64_t p);
int jacobi_u64(uint64_t a, uint64_t n);
/* Returns r such that r^2 == n (mod p), assuming odd prime p and legendre(n,p)==1. Returns 0 if n==0. */
uint64_t tonelli_shanks_u64(uint64_t n, uint64_t p);

/* Primality testing */
bool is_prime_u64(uint64_t n);
bool bg_is_prime(const BigInt *n, int mr_rounds);

/* Fast thread-local PRNG (xoshiro256**) */
typedef struct {
    uint64_t s[4];
} RngState;

void rng_seed(RngState *r, uint64_t seed);
uint64_t rng_next(RngState *r);
uint64_t rng_range(RngState *r, uint64_t lo, uint64_t hi_excl);

/* High-resolution monotonic wall clock in seconds */
double pf_now_sec(void);

#ifdef __cplusplus
}
#endif

#endif /* PF_MODMATH_H */
