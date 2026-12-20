#include "trial_rho.h"
#include <string.h>

bool factor_trial(BigInt *factor, const BigInt *n, const PrimeTable *pt, uint32_t limit) {
    if (bg_is_even(n) && bg_cmp_u64(n, 2) > 0) {
        bg_set_u64(factor, 2);
        return true;
    }
    for (size_t i = 1; i < pt->count; i++) {
        uint32_t p = pt->primes[i];
        if (p > limit) break;
        if (bg_cmp_u64(n, p) <= 0) break;
        if (bg_mod_u64(n, p) == 0) {
            bg_set_u64(factor, p);
            return true;
        }
    }
    return false;
}

/* --------------------------------------------------------------------------
 * 64-bit Brent Pollard's Rho (Montgomery inner loop + batched GCD)
 * -------------------------------------------------------------------------- */
uint64_t rho_brent_u64(uint64_t n, uint64_t max_iters) {
    if ((n & 1ULL) == 0) return 2;
    if (n <= 3) return n;

    Mont64 ctx;
    mont64_init(&ctx, n);
    RngState rng;
    rng_seed(&rng, 0xD1B54A32D192ED03ULL ^ n);

    uint64_t iters = 0;
    for (int attempt = 0; attempt < 16 && iters < max_iters; attempt++) {
        uint64_t c = mont64_to(&ctx, 1 + (rng_next(&rng) % (n - 1)));
        uint64_t y = mont64_to(&ctx, 2 + (rng_next(&rng) % (n - 2)));
        uint64_t x = y, ys = y;
        uint64_t q = ctx.one;
        uint64_t g = 1;
        uint64_t r = 1;
        const uint64_t m = 128;

        while (g == 1 && iters < max_iters) {
            x = y;
            for (uint64_t i = 0; i < r; i++) {
                y = mont64_add(&ctx, mont64_mul(&ctx, y, y), c);
            }
            iters += r;
            uint64_t k = 0;
            while (k < r && g == 1 && iters < max_iters) {
                ys = y;
                uint64_t bound = (r - k < m) ? (r - k) : m;
                for (uint64_t i = 0; i < bound; i++) {
                    y = mont64_add(&ctx, mont64_mul(&ctx, y, y), c);
                    uint64_t diff = (x >= y) ? (x - y) : (y - x);
                    q = mont64_mul(&ctx, q, diff);
                }
                iters += bound;
                g = gcd_u64(mont64_from(&ctx, q), n);
                if (g == 0) g = n;
                k += m;
            }
            r <<= 1;
        }
        if (g == n) {
            do {
                ys = mont64_add(&ctx, mont64_mul(&ctx, ys, ys), c);
                uint64_t diff = (x >= ys) ? (x - ys) : (ys - x);
                g = gcd_u64(diff, n);
            } while (g == 1);
        }
        if (g > 1 && g < n) return g;
    }
    return 0;
}

/* --------------------------------------------------------------------------
 * Multi-limb Brent Pollard's Rho (raw Montgomery inner loop)
 * -------------------------------------------------------------------------- */
bool factor_rho_brent(BigInt *factor, const BigInt *n, uint64_t max_iters) {
    if (bg_is_even(n) && bg_cmp_u64(n, 2) > 0) {
        bg_set_u64(factor, 2);
        return true;
    }
    if (bg_fits_u64(n)) {
        uint64_t f = rho_brent_u64(bg_to_u64(n), max_iters);
        if (f > 1 && f < bg_to_u64(n)) {
            bg_set_u64(factor, f);
            return true;
        }
        return false;
    }

    MontCtx ctx;
    if (!mont_init(&ctx, n)) return false;
    const int limbs = ctx.n;

    RngState rng;
    rng_seed(&rng, 0x94D049BB133111EBULL ^ n->d[0] ^ (n->d[n->n - 1] << 1));

    uint64_t iters = 0;
    for (int attempt = 0; attempt < 8 && iters < max_iters; attempt++) {
        uint64_t c_val = 1 + (rng_next(&rng) % 1000000ULL);
        BigInt c_bg, y_bg, c, y, x, ys, q, tmp, diff, g;
        bg_set_u64(&c_bg, c_val);
        bg_set_u64(&y_bg, 2 + (rng_next(&rng) % 1000000ULL));
        mont_to(&ctx, &c, &c_bg);
        mont_to(&ctx, &y, &y_bg);
        bg_copy(&q, &ctx.one);
        bg_set_u64(&g, 1);

        uint64_t r = 1;
        const uint64_t m = 128;

        while (bg_is_one(&g) && iters < max_iters) {
            bg_copy(&x, &y);
            for (uint64_t i = 0; i < r; i++) {
                mont_sqr_raw(&ctx, tmp.d, y.d);
                mont_add_raw(&ctx, y.d, tmp.d, c.d);
            }
            iters += r;
            uint64_t k = 0;
            while (k < r && bg_is_one(&g) && iters < max_iters) {
                bg_copy(&ys, &y);
                uint64_t bound = (r - k < m) ? (r - k) : m;
                for (uint64_t i = 0; i < bound; i++) {
                    mont_sqr_raw(&ctx, tmp.d, y.d);
                    mont_add_raw(&ctx, y.d, tmp.d, c.d);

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
                    mont_mul_raw(&ctx, tmp.d, q.d, diff.d);
                    memcpy(q.d, tmp.d, (size_t)limbs * sizeof(uint64_t));
                }
                iters += bound;
                q.n = limbs;
                bg_norm(&q);
                bg_gcd(&g, &q, n);
                k += m;
            }
            r <<= 1;
        }

        if (bg_cmp(&g, n) == 0) {
            do {
                mont_sqr_raw(&ctx, tmp.d, ys.d);
                mont_add_raw(&ctx, ys.d, tmp.d, c.d);
                int cmp = 0;
                for (int l = limbs - 1; l >= 0; l--) {
                    if (x.d[l] != ys.d[l]) { cmp = x.d[l] > ys.d[l] ? 1 : -1; break; }
                }
                bg_zero(&diff);
                if (cmp >= 0) {
                    unsigned char br = 0;
                    for (int l = 0; l < limbs; l++) br = _subborrow_u64(br, x.d[l], ys.d[l], &diff.d[l]);
                } else {
                    unsigned char br = 0;
                    for (int l = 0; l < limbs; l++) br = _subborrow_u64(br, ys.d[l], x.d[l], &diff.d[l]);
                }
                diff.n = limbs;
                bg_norm(&diff);
                bg_gcd(&g, &diff, n);
            } while (bg_is_one(&g));
        }

        if (bg_cmp_u64(&g, 1) > 0 && bg_cmp(&g, n) < 0) {
            bg_copy(factor, &g);
            return true;
        }
    }
    return false;
}

/* --------------------------------------------------------------------------
 * Pollard's p-1 Stage 1
 * -------------------------------------------------------------------------- */
bool factor_pm1(BigInt *factor, const BigInt *n, const PrimeTable *pt, uint32_t B1) {
    if (bg_is_even(n) && bg_cmp_u64(n, 2) > 0) {
        bg_set_u64(factor, 2);
        return true;
    }
    MontCtx ctx;
    if (!mont_init(&ctx, n)) return false;

    BigInt a_bg, a, am1, g;
    bg_set_u64(&a_bg, 2);
    mont_to(&ctx, &a, &a_bg);

    int batch = 0;
    for (size_t i = 0; i < pt->count; i++) {
        uint32_t p = pt->primes[i];
        if (p > B1) break;
        uint64_t pk = p;
        while (pk <= B1 / p) pk *= p;
        mont_pow_u64(&ctx, &a, &a, pk);
        batch++;
        if (batch == 64 || i + 1 == pt->count || pt->primes[i + 1] > B1) {
            batch = 0;
            mont_from(&ctx, &am1, &a);
            if (bg_is_zero(&am1)) continue;
            bg_sub_u64(&am1, &am1, 1);
            bg_gcd(&g, &am1, n);
            if (bg_cmp_u64(&g, 1) > 0 && bg_cmp(&g, n) < 0) {
                bg_copy(factor, &g);
                return true;
            }
            if (bg_cmp(&g, n) == 0) {
                return false;
            }
        }
    }
    return false;
}
