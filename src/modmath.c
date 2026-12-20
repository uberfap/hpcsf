#include "modmath.h"
#include <stdlib.h>
#include <string.h>
#include <windows.h>

/* --------------------------------------------------------------------------
 * Prime sieve (odd-only bitset)
 * -------------------------------------------------------------------------- */
bool hpcsf_primes_init(hpcsf_prime_table *pt, uint32_t limit) {
    memset(pt, 0, sizeof(*pt));
    if (limit < 2) return true;
    pt->limit = limit;

    size_t half = (size_t)(limit / 2) + 1;
    uint8_t *is_comp = (uint8_t *)calloc(half, 1);
    if (!is_comp) return false;

    for (uint32_t p = 3; (uint64_t)p * p <= limit; p += 2) {
        if (!is_comp[p >> 1]) {
            uint32_t start = p * p;
            for (uint32_t j = start; j <= limit; j += 2 * p) {
                is_comp[j >> 1] = 1;
            }
        }
    }

    size_t count = 1; /* prime 2 */
    for (uint32_t p = 3; p <= limit; p += 2) {
        if (!is_comp[p >> 1]) count++;
    }

    uint32_t *arr = (uint32_t *)malloc(count * sizeof(uint32_t));
    if (!arr) {
        free(is_comp);
        return false;
    }

    size_t idx = 0;
    arr[idx++] = 2;
    for (uint32_t p = 3; p <= limit; p += 2) {
        if (!is_comp[p >> 1]) arr[idx++] = p;
    }

    free(is_comp);
    pt->primes = arr;
    pt->count = count;
    return true;
}

void hpcsf_primes_free(hpcsf_prime_table *pt) {
    free(pt->primes);
    memset(pt, 0, sizeof(*pt));
}

/* --------------------------------------------------------------------------
 * 64-bit modular arithmetic
 * -------------------------------------------------------------------------- */
uint64_t hpcsf_u64_powmod(uint64_t base, uint64_t exp, uint64_t m) {
    if (m == 1) return 0;
    base %= m;
    if (m & 1ULL) {
        hpcsf_mont64 ctx;
        hpcsf_mont64_init(&ctx, m);
        return hpcsf_mont64_from(&ctx, hpcsf_mont64_pow(&ctx, hpcsf_mont64_to(&ctx, base), exp));
    }
    uint64_t res = 1;
    while (exp) {
        if (exp & 1ULL) res = hpcsf_u64_mulmod(res, base, m);
        exp >>= 1;
        if (exp) base = hpcsf_u64_mulmod(base, base, m);
    }
    return res;
}

int hpcsf_u64_legendre(uint64_t a, uint64_t p) {
    a %= p;
    if (a == 0) return 0;
    uint64_t r = hpcsf_u64_powmod(a, (p - 1) >> 1, p);
    if (r == 1) return 1;
    if (r == p - 1) return -1;
    return 0;
}

int hpcsf_u64_jacobi(uint64_t a, uint64_t n) {
    if (n == 0 || (n & 1ULL) == 0) return 0;
    a %= n;
    int t = 1;
    while (a != 0) {
        while ((a & 1ULL) == 0) {
            a >>= 1;
            uint64_t r = n & 7ULL;
            if (r == 3 || r == 5) t = -t;
        }
        uint64_t tmp = a; a = n; n = tmp;
        if ((a & 3ULL) == 3 && (n & 3ULL) == 3) t = -t;
        a %= n;
    }
    return (n == 1) ? t : 0;
}

uint64_t hpcsf_u64_tonelli_shanks(uint64_t n, uint64_t p) {
    n %= p;
    if (n == 0) return 0;
    if (p == 2) return n;
    if ((p & 3ULL) == 3) {
        return hpcsf_u64_powmod(n, (p + 1) >> 2, p);
    }
    if ((p & 7ULL) == 5) {
        uint64_t v = hpcsf_u64_powmod(hpcsf_u64_mulmod(2, n, p), (p - 5) >> 3, p);
        uint64_t i = hpcsf_u64_mulmod(hpcsf_u64_mulmod(2, n, p), hpcsf_u64_mulmod(v, v, p), p);
        uint64_t im1 = (i == 0) ? (p - 1) : (i - 1);
        return hpcsf_u64_mulmod(hpcsf_u64_mulmod(n, v, p), im1, p);
    }

    /* General Tonelli-Shanks */
    uint64_t q = p - 1;
    uint64_t s = 0;
    while ((q & 1ULL) == 0) {
        q >>= 1;
        s++;
    }
    uint64_t z = 2;
    while (hpcsf_u64_legendre(z, p) != -1) z++;

    uint64_t m = s;
    uint64_t c = hpcsf_u64_powmod(z, q, p);
    uint64_t t = hpcsf_u64_powmod(n, q, p);
    uint64_t r = hpcsf_u64_powmod(n, (q + 1) >> 1, p);

    while (t != 1) {
        if (t == 0) return 0;
        uint64_t tt = t;
        uint64_t i = 0;
        while (tt != 1) {
            tt = hpcsf_u64_mulmod(tt, tt, p);
            i++;
            if (i == m) return 0;
        }
        uint64_t b = c;
        for (uint64_t k = 0; k < m - i - 1; k++) {
            b = hpcsf_u64_mulmod(b, b, p);
        }
        m = i;
        c = hpcsf_u64_mulmod(b, b, p);
        t = hpcsf_u64_mulmod(t, c, p);
        r = hpcsf_u64_mulmod(r, b, p);
    }
    return r;
}

/* --------------------------------------------------------------------------
 * Primality testing
 * -------------------------------------------------------------------------- */
bool hpcsf_u64_is_prime(uint64_t n) {
    if (n < 2) return false;
    static const uint32_t small_primes[] = {2,3,5,7,11,13,17,19,23,29,31,37};
    for (size_t i = 0; i < sizeof(small_primes)/sizeof(small_primes[0]); i++) {
        if (n == small_primes[i]) return true;
        if (n % small_primes[i] == 0) return false;
    }

    uint64_t d = n - 1;
    unsigned long s;
    _BitScanForward64(&s, d);
    d >>= s;

    hpcsf_mont64 ctx;
    hpcsf_mont64_init(&ctx, n);
    uint64_t one_m = ctx.one;
    uint64_t neg_one_m = n - one_m;

    /* Proven deterministic bases for all 64-bit unsigned integers */
    static const uint64_t bases[] = {
        2ULL, 325ULL, 9375ULL, 28178ULL, 450775ULL, 9780504ULL, 1795265022ULL
    };
    for (size_t i = 0; i < sizeof(bases)/sizeof(bases[0]); i++) {
        uint64_t a = bases[i] % n;
        if (a == 0) continue;
        uint64_t x = hpcsf_mont64_pow(&ctx, hpcsf_mont64_to(&ctx, a), d);
        if (x == one_m || x == neg_one_m) continue;
        bool composite = true;
        for (unsigned long r = 1; r < s; r++) {
            x = hpcsf_mont64_mul(&ctx, x, x);
            if (x == neg_one_m) { composite = false; break; }
        }
        if (composite) return false;
    }
    return true;
}

bool hpcsf_is_prime(const hpcsf_value *n, int mr_rounds) {
    if (hpcsf_fits_u64(n)) return hpcsf_u64_is_prime(hpcsf_to_u64(n));
    if (hpcsf_is_even(n)) return false;

    /* Fast small prime divisibility filter */
    static const uint32_t small_p[] = {
        3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,
        101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199
    };
    for (size_t i = 0; i < sizeof(small_p)/sizeof(small_p[0]); i++) {
        if (hpcsf_mod_u64(n, small_p[i]) == 0) return false;
    }

    if (mr_rounds < 10) mr_rounds = 10;

    hpcsf_value nm1, d;
    hpcsf_sub_u64(&nm1, n, 1);
    int s = hpcsf_ctz(&nm1);
    hpcsf_shr(&d, &nm1, s);

    hpcsf_mont_ctx ctx;
    hpcsf_mont_init(&ctx, n);
    hpcsf_value neg_one_m;
    hpcsf_sub(&neg_one_m, n, &ctx.one);

    hpcsf_rng rng;
    hpcsf_rng_seed(&rng, 0x9E3779B97F4A7C15ULL ^ n->d[0]);

    static const uint64_t det_bases[] = {2,3,5,7,11,13,17,19,23,29,31,37};
    for (int i = 0; i < mr_rounds; i++) {
        hpcsf_value a, a_m, x;
        if (i < (int)(sizeof(det_bases)/sizeof(det_bases[0]))) {
            hpcsf_set_u64(&a, det_bases[i]);
        } else {
            uint64_t av = hpcsf_rng_range(&rng, 41, UINT64_MAX - 1);
            hpcsf_set_u64(&a, av);
        }
        hpcsf_mont_to(&ctx, &a_m, &a);
        hpcsf_mont_pow(&ctx, &x, &a_m, &d);
        if (hpcsf_cmp(&x, &ctx.one) == 0 || hpcsf_cmp(&x, &neg_one_m) == 0) continue;
        bool composite = true;
        for (int r = 1; r < s; r++) {
            hpcsf_mont_sqr(&ctx, &x, &x);
            if (hpcsf_cmp(&x, &neg_one_m) == 0) { composite = false; break; }
            if (hpcsf_cmp(&x, &ctx.one) == 0) return false;
        }
        if (composite) return false;
    }
    return true;
}

/* --------------------------------------------------------------------------
 * PRNG (xoshiro256**)
 * -------------------------------------------------------------------------- */
static uint64_t _hpcsf_splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static inline uint64_t _hpcsf_rotl64(uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

void hpcsf_rng_seed(hpcsf_rng *r, uint64_t seed) {
    uint64_t sm = seed;
    r->s[0] = _hpcsf_splitmix64(&sm);
    r->s[1] = _hpcsf_splitmix64(&sm);
    r->s[2] = _hpcsf_splitmix64(&sm);
    r->s[3] = _hpcsf_splitmix64(&sm);
}

uint64_t hpcsf_rng_next(hpcsf_rng *r) {
    uint64_t *s = r->s;
    const uint64_t result = _hpcsf_rotl64(s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = _hpcsf_rotl64(s[3], 45);
    return result;
}

uint64_t hpcsf_rng_range(hpcsf_rng *r, uint64_t lo, uint64_t hi_excl) {
    if (hi_excl <= lo) return lo;
    uint64_t span = hi_excl - lo;
    uint64_t hi, lo_p;
    lo_p = _umul128(hpcsf_rng_next(r), span, &hi);
    (void)lo_p;
    return lo + hi;
}

/* --------------------------------------------------------------------------
 * High-resolution monotonic clock
 * -------------------------------------------------------------------------- */
double hpcsf_now_sec(void) {
    static LARGE_INTEGER freq = {0};
    if (freq.QuadPart == 0) QueryPerformanceFrequency(&freq);
    LARGE_INTEGER now;
    QueryPerformanceCounter(&now);
    return (double)now.QuadPart / (double)freq.QuadPart;
}
