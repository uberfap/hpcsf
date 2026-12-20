#include "trial_rho.h"
#include <string.h>

bool hpcsf_factor_trial(hpcsf_value *factor, const hpcsf_value *n, const hpcsf_prime_table *pt, uint32_t limit) {
    if (hpcsf_is_even(n) && hpcsf_cmp_u64(n, 2) > 0) {
        hpcsf_set_u64(factor, 2);
        return true;
    }
    for (size_t i = 1; i < pt->count; i++) {
        uint32_t p = pt->primes[i];
        if (p > limit) break;
        if (hpcsf_cmp_u64(n, p) <= 0) break;
        if (hpcsf_mod_u64(n, p) == 0) {
            hpcsf_set_u64(factor, p);
            return true;
        }
    }
    return false;
}

/* --------------------------------------------------------------------------
 * 64-bit Brent Pollard's Rho (Montgomery inner loop + batched GCD)
 * -------------------------------------------------------------------------- */
uint64_t hpcsf_rho_brent_u64(uint64_t n, uint64_t max_iters) {
    if ((n & 1ULL) == 0) return 2;
    if (n <= 3) return n;

    hpcsf_mont64 ctx;
    hpcsf_mont64_init(&ctx, n);
    hpcsf_rng rng;
    hpcsf_rng_seed(&rng, 0xD1B54A32D192ED03ULL ^ n);

    uint64_t iters = 0;
    for (int attempt = 0; attempt < 16 && iters < max_iters; attempt++) {
        uint64_t c = hpcsf_mont64_to(&ctx, 1 + (hpcsf_rng_next(&rng) % (n - 1)));
        uint64_t y = hpcsf_mont64_to(&ctx, 2 + (hpcsf_rng_next(&rng) % (n - 2)));
        uint64_t x = y, ys = y;
        uint64_t q = ctx.one;
        uint64_t g = 1;
        uint64_t r = 1;
        const uint64_t m = 128;

        while (g == 1 && iters < max_iters) {
            x = y;
            for (uint64_t i = 0; i < r; i++) {
                y = hpcsf_mont64_add(&ctx, hpcsf_mont64_mul(&ctx, y, y), c);
            }
            iters += r;
            uint64_t k = 0;
            while (k < r && g == 1 && iters < max_iters) {
                ys = y;
                uint64_t bound = (r - k < m) ? (r - k) : m;
                for (uint64_t i = 0; i < bound; i++) {
                    y = hpcsf_mont64_add(&ctx, hpcsf_mont64_mul(&ctx, y, y), c);
                    uint64_t diff = (x >= y) ? (x - y) : (y - x);
                    q = hpcsf_mont64_mul(&ctx, q, diff);
                }
                iters += bound;
                g = hpcsf_u64_gcd(hpcsf_mont64_from(&ctx, q), n);
                if (g == 0) g = n;
                k += m;
            }
            r <<= 1;
        }
        if (g == n) {
            do {
                ys = hpcsf_mont64_add(&ctx, hpcsf_mont64_mul(&ctx, ys, ys), c);
                uint64_t diff = (x >= ys) ? (x - ys) : (ys - x);
                g = hpcsf_u64_gcd(diff, n);
            } while (g == 1);
        }
        if (g > 1 && g < n) return g;
    }
    return 0;
}

/* --------------------------------------------------------------------------
 * Multi-limb Brent Pollard's Rho (raw Montgomery inner loop)
 * -------------------------------------------------------------------------- */
bool hpcsf_factor_rho_brent(hpcsf_value *factor, const hpcsf_value *n, uint64_t max_iters) {
    if (hpcsf_is_even(n) && hpcsf_cmp_u64(n, 2) > 0) {
        hpcsf_set_u64(factor, 2);
        return true;
    }
    if (hpcsf_fits_u64(n)) {
        uint64_t f = hpcsf_rho_brent_u64(hpcsf_to_u64(n), max_iters);
        if (f > 1 && f < hpcsf_to_u64(n)) {
            hpcsf_set_u64(factor, f);
            return true;
        }
        return false;
    }

    hpcsf_mont_ctx ctx;
    if (!hpcsf_mont_init(&ctx, n)) return false;
    const int limbs = ctx.n;

    hpcsf_rng rng;
    hpcsf_rng_seed(&rng, 0x94D049BB133111EBULL ^ n->d[0] ^ (n->d[n->n - 1] << 1));

    uint64_t iters = 0;
    for (int attempt = 0; attempt < 8 && iters < max_iters; attempt++) {
        uint64_t c_val = 1 + (hpcsf_rng_next(&rng) % 1000000ULL);
        hpcsf_value c_bg, y_bg, c, y, x, ys, q, tmp, diff, g;
        hpcsf_set_u64(&c_bg, c_val);
        hpcsf_set_u64(&y_bg, 2 + (hpcsf_rng_next(&rng) % 1000000ULL));
        hpcsf_mont_to(&ctx, &c, &c_bg);
        hpcsf_mont_to(&ctx, &y, &y_bg);
        hpcsf_copy(&q, &ctx.one);
        hpcsf_set_u64(&g, 1);

        uint64_t r = 1;
        const uint64_t m = 128;

        while (hpcsf_is_one(&g) && iters < max_iters) {
            hpcsf_copy(&x, &y);
            for (uint64_t i = 0; i < r; i++) {
                hpcsf_mont_sqr_raw(&ctx, tmp.d, y.d);
                hpcsf_mont_add_raw(&ctx, y.d, tmp.d, c.d);
            }
            iters += r;
            uint64_t k = 0;
            while (k < r && hpcsf_is_one(&g) && iters < max_iters) {
                hpcsf_copy(&ys, &y);
                uint64_t bound = (r - k < m) ? (r - k) : m;
                for (uint64_t i = 0; i < bound; i++) {
                    hpcsf_mont_sqr_raw(&ctx, tmp.d, y.d);
                    hpcsf_mont_add_raw(&ctx, y.d, tmp.d, c.d);

                    /* diff = |x - y| (raw limb compare) */
                    int cmp = 0;
                    for (int l = limbs - 1; l >= 0; l--) {
                        if (x.d[l] != y.d[l]) { cmp = x.d[l] > y.d[l] ? 1 : -1; break; }
                    }
                    if (cmp >= 0) {
                        unsigned char br = 0;
                        for (int l = 0; l < limbs; l++) br = _subborrow_u64(br, x.d[l], y.d[l], &diff.d[l]);
                    } else {
                        unsigned char br = 0;
                        for (int l = 0; l < limbs; l++) br = _subborrow_u64(br, y.d[l], x.d[l], &diff.d[l]);
                    }
                    hpcsf_mont_mul_raw(&ctx, tmp.d, q.d, diff.d);
                    memcpy(q.d, tmp.d, (size_t)limbs * sizeof(uint64_t));
                }
                iters += bound;
                q.n = limbs;
                hpcsf_norm(&q);
                hpcsf_gcd(&g, &q, n);
                k += m;
            }
            r <<= 1;
        }

        if (hpcsf_cmp(&g, n) == 0) {
            do {
                hpcsf_mont_sqr_raw(&ctx, tmp.d, ys.d);
                hpcsf_mont_add_raw(&ctx, ys.d, tmp.d, c.d);
                int cmp = 0;
                for (int l = limbs - 1; l >= 0; l--) {
                    if (x.d[l] != ys.d[l]) { cmp = x.d[l] > ys.d[l] ? 1 : -1; break; }
                }
                hpcsf_zero(&diff);
                if (cmp >= 0) {
                    unsigned char br = 0;
                    for (int l = 0; l < limbs; l++) br = _subborrow_u64(br, x.d[l], ys.d[l], &diff.d[l]);
                } else {
                    unsigned char br = 0;
                    for (int l = 0; l < limbs; l++) br = _subborrow_u64(br, ys.d[l], x.d[l], &diff.d[l]);
                }
                diff.n = limbs;
                hpcsf_norm(&diff);
                hpcsf_gcd(&g, &diff, n);
            } while (hpcsf_is_one(&g));
        }

        if (hpcsf_cmp_u64(&g, 1) > 0 && hpcsf_cmp(&g, n) < 0) {
            hpcsf_copy(factor, &g);
            return true;
        }
    }
    return false;
}

/* --------------------------------------------------------------------------
 * Pollard's p-1 Stage 1
 * -------------------------------------------------------------------------- */
bool hpcsf_factor_pm1(hpcsf_value *factor, const hpcsf_value *n, const hpcsf_prime_table *pt, uint32_t B1) {
    if (hpcsf_is_even(n) && hpcsf_cmp_u64(n, 2) > 0) {
        hpcsf_set_u64(factor, 2);
        return true;
    }
    hpcsf_mont_ctx ctx;
    if (!hpcsf_mont_init(&ctx, n)) return false;

    hpcsf_value a_bg, a, am1, g;
    hpcsf_set_u64(&a_bg, 2);
    hpcsf_mont_to(&ctx, &a, &a_bg);

    int batch = 0;
    for (size_t i = 0; i < pt->count; i++) {
        uint32_t p = pt->primes[i];
        if (p > B1) break;
        uint64_t pk = p;
        while (pk <= B1 / p) pk *= p;
        hpcsf_mont_pow_u64(&ctx, &a, &a, pk);
        batch++;
        if (batch == 64 || i + 1 == pt->count || pt->primes[i + 1] > B1) {
            batch = 0;
            hpcsf_mont_from(&ctx, &am1, &a);
            if (hpcsf_is_zero(&am1)) continue;
            hpcsf_sub_u64(&am1, &am1, 1);
            hpcsf_gcd(&g, &am1, n);
            if (hpcsf_cmp_u64(&g, 1) > 0 && hpcsf_cmp(&g, n) < 0) {
                hpcsf_copy(factor, &g);
                return true;
            }
            if (hpcsf_cmp(&g, n) == 0) {
                return false;
            }
        }
    }
    return false;
}
