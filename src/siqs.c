#include "siqs.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <immintrin.h>
#include <windows.h>

/* --------------------------------------------------------------------------
 * Configuration constants (cache-hierarchy agnostic 64 KB sieve block)
 * -------------------------------------------------------------------------- */
#define SIQS_BLK_SHIFT   15u
#define SIQS_BLK_SZ      (1u << SIQS_BLK_SHIFT) /* 32768 bytes: fits L1 data cache */
#define SIQS_BLK_MASK    (SIQS_BLK_SZ - 1u)
#define SIQS_DENSE_LIMIT 2500u                  /* use dense GE <= 2500 rows, Block Lanczos above */

/* --------------------------------------------------------------------------
 * Signed hpcsf_value helper for SIQS polynomial coefficient b
 * -------------------------------------------------------------------------- */
typedef struct {
    hpcsf_value abs;
    bool neg;
} SBig;

static void _hpcsf_sbig_zero(SBig *x) { hpcsf_zero(&x->abs); x->neg = false; }

static void _hpcsf_sbig_add_value(SBig *out, const SBig *a, const hpcsf_value *b, bool b_neg) {
    if (hpcsf_is_zero(b)) { *out = *a; return; }
    if (hpcsf_is_zero(&a->abs)) { hpcsf_copy(&out->abs, b); out->neg = b_neg; return; }
    if (a->neg == b_neg) {
        hpcsf_add(&out->abs, &a->abs, b);
        out->neg = a->neg;
    } else {
        int c = hpcsf_cmp(&a->abs, b);
        if (c == 0) {
            _hpcsf_sbig_zero(out);
        } else if (c > 0) {
            hpcsf_sub(&out->abs, &a->abs, b);
            out->neg = a->neg;
        } else {
            hpcsf_sub(&out->abs, b, &a->abs);
            out->neg = b_neg;
        }
    }
}

/* Computes (a * x + b) mod N where x is signed int64_t */
static void _hpcsf_eval_ax_plus_b_mod(hpcsf_value *out, const hpcsf_value *a, const SBig *b,
                                      int64_t x, const hpcsf_value *n) {
    hpcsf_value ax;
    bool ax_neg = (x < 0);
    uint64_t xu = ax_neg ? (uint64_t)(-(x + 1)) + 1ULL : (uint64_t)x;
    hpcsf_mul_u64(&ax, a, xu);
    hpcsf_value ax_m, b_m;
    hpcsf_mod(&ax_m, &ax, n);
    hpcsf_mod(&b_m, &b->abs, n);

    if (ax_neg && !hpcsf_is_zero(&ax_m)) hpcsf_sub(&ax_m, n, &ax_m);
    if (b->neg && !hpcsf_is_zero(&b_m)) hpcsf_sub(&b_m, n, &b_m);
    hpcsf_addmod(out, &ax_m, &b_m, n);
}

/* Fast Lemire divisibility test:
 * Given c = UINT64_MAX / p + 1 (for odd prime 3 <= p < 2^31) and
 * pos < 2^31, returns true iff pos % p == r (where 0 <= r < p). */
static inline bool _hpcsf_fast_hit_u32(uint32_t pos, uint32_t r, uint32_t p, uint64_t c) {
    uint32_t d = pos + p - r;
    return ((uint64_t)d * c) < c;
}

/* --------------------------------------------------------------------------
 * Factor base & relation structures
 * -------------------------------------------------------------------------- */
typedef struct {
    uint32_t p;
    uint32_t root;     /* sqrt(kN) mod p */
    uint8_t  logp;     /* round(log2(p) * scale) */
    uint64_t recip;    /* UINT64_MAX / p + 1 for fast divisibility check */
} FbEntry;

typedef struct {
    uint32_t fb_idx;
    uint16_t exp;
} ExpPair;

typedef struct {
    hpcsf_value x_mod_n;
    bool neg;
    uint32_t n_pairs;
    ExpPair *pairs;
    uint32_t n_lps;
    uint64_t *lps;
} FullRel;

typedef struct {
    hpcsf_value x_mod_n;
    bool neg;
    uint32_t n_pairs;
    ExpPair *pairs;
    uint64_t lp;
    uint64_t next;     /* hash bucket chain (UINT64_MAX = end) */
} PartialRel;

/* Factor base + parameters shared read-only across workers */
typedef struct {
    hpcsf_value n;
    hpcsf_value kn;
    uint32_t k;
    FbEntry *fb;
    uint32_t fb_size;       /* index 0 is prime 2; odd primes start at 1 */
    uint32_t sieve_start;   /* index of first odd prime >= small_p_skip */
    uint32_t split_idx;     /* first index with p >= SIQS_BLK_SZ (bucket-sieved) */
    uint32_t sieve_half;    /* M (multiple of 32) */
    uint32_t s;             /* number of primes in polynomial 'a' */
    uint32_t a_min_idx;     /* FB index range for choosing q_j */
    uint32_t a_max_idx;
    uint64_t lp_bound;
    uint8_t  thresh;
    double   log_scale;
    uint32_t target_rels;
    uint32_t max_fb_p;
} SiqsCtx;

/* Shared mutable state across worker threads */
typedef struct {
    const SiqsCtx *ctx;
    CRITICAL_SECTION lock;
    FullRel *full_rels;
    uint32_t num_full;
    uint32_t cap_full;

    PartialRel *partials;
    uint32_t num_part;
    uint32_t cap_part;
    uint64_t *lp_buckets;
    uint32_t lp_bucket_mask;

    volatile LONG stop;
    volatile LONG poly_a_count;
    volatile LONG next_seed;
    volatile LONG pure_full_count;
    volatile LONG paired_full_count;
    volatile LONG cand_hits;
    double deadline_sec;
    volatile LONG64 t_setup_us;
    volatile LONG64 t_switch_us;
    volatile LONG64 t_sieve_us;
    volatile LONG64 t_check_us;
} SiqsCollector;

/* --------------------------------------------------------------------------
 * Knuth-Schroeppel multiplier selection
 * -------------------------------------------------------------------------- */
static uint32_t _hpcsf_choose_multiplier(const hpcsf_value *n, const hpcsf_prime_table *pt) {
    static const uint32_t cands[] = {
        1, 2, 3, 5, 6, 7, 10, 11, 13, 14, 15, 17, 19, 21, 22, 23,
        26, 29, 30, 31, 33, 34, 35, 37, 38, 39, 41, 43, 46, 47, 51,
        53, 55, 57, 58, 59, 61, 62, 65, 66, 67, 69, 70, 71, 73, 77, 79
    };
    uint32_t best_k = 1;
    double best_score = -1e9;
    uint64_t n8 = n->d[0] & 7ULL;

    for (size_t ci = 0; ci < sizeof(cands)/sizeof(cands[0]); ci++) {
        uint32_t k = cands[ci];
        double score = -0.5 * log((double)k);
        uint64_t kn8 = ((uint64_t)k * n8) & 7ULL;
        if (kn8 == 1) score += 2.0 * log(2.0);
        else if (kn8 == 5) score += log(2.0);
        else if ((kn8 & 1ULL) == 0) score += 0.5 * log(2.0);

        for (size_t i = 1; i < pt->count && pt->primes[i] <= 250; i++) {
            uint32_t p = pt->primes[i];
            uint64_t np = hpcsf_mod_u64(n, p);
            uint64_t knp = (np * (uint64_t)k) % p;
            if (knp == 0) {
                score += log((double)p) / (double)p;
            } else if (hpcsf_u64_legendre(knp, p) == 1) {
                score += (2.0 * log((double)p)) / (double)(p - 1);
            }
        }
        if (score > best_score) {
            best_score = score;
            best_k = k;
        }
    }
    return best_k;
}

/* --------------------------------------------------------------------------
 * Auto-tuned SIQS parameters up to ~330 bits (100 decimal digits)
 * -------------------------------------------------------------------------- */
static void _hpcsf_tune_siqs_params(int bits, uint32_t *fb_bound, uint32_t *sieve_half,
                                    uint32_t *s_out, uint32_t *lp_mult, double *fudge,
                                    uint32_t *small_skip) {
    double d = bits * 0.30103;
    if (d < 20) {
        *fb_bound = 300;     *sieve_half = 8192;    *s_out = 3;  *lp_mult = 20;  *fudge = 2.0; *small_skip = 0;
    } else if (d < 26) {
        *fb_bound = 700;     *sieve_half = 16384;   *s_out = 3;  *lp_mult = 30;  *fudge = 2.4; *small_skip = 0;
    } else if (d < 32) {
        *fb_bound = 1500;    *sieve_half = 24576;   *s_out = 4;  *lp_mult = 40;  *fudge = 2.8; *small_skip = 0;
    } else if (d < 38) {
        *fb_bound = 3000;    *sieve_half = 32768;   *s_out = 5;  *lp_mult = 50;  *fudge = 3.2; *small_skip = 12;
    } else if (d < 44) {
        *fb_bound = 6000;    *sieve_half = 49152;   *s_out = 6;  *lp_mult = 60;  *fudge = 3.6; *small_skip = 16;
    } else if (d < 50) {
        *fb_bound = 12000;   *sieve_half = 65536;   *s_out = 7;  *lp_mult = 80;  *fudge = 4.0; *small_skip = 20;
    } else if (d < 56) {
        *fb_bound = 26000;   *sieve_half = 98304;   *s_out = 7;  *lp_mult = 90;  *fudge = 4.3; *small_skip = 24;
    } else if (d < 62) {
        *fb_bound = 50000;   *sieve_half = 131072;  *s_out = 8;  *lp_mult = 110; *fudge = 4.6; *small_skip = 24;
    } else if (d < 68) {
        *fb_bound = 110000;  *sieve_half = 196608;  *s_out = 9;  *lp_mult = 120; *fudge = 4.2; *small_skip = 40;
    } else if (d < 74) {
        *fb_bound = 220000;  *sieve_half = 262144;  *s_out = 9;  *lp_mult = 140; *fudge = 4.5; *small_skip = 48;
    } else if (d < 80) {
        *fb_bound = 300000;  *sieve_half = 393216;  *s_out = 10; *lp_mult = 170; *fudge = 5.4; *small_skip = 36;
    } else if (d < 88) {
        *fb_bound = 550000;  *sieve_half = 524288;  *s_out = 11; *lp_mult = 190; *fudge = 5.6; *small_skip = 40;
    } else {
        *fb_bound = 900000;  *sieve_half = 786432;  *s_out = 11; *lp_mult = 200; *fudge = 5.8; *small_skip = 48;
    }
    /* Ensure sieve_half is a multiple of 32 for AVX2 scanning */
    *sieve_half = (*sieve_half + 31u) & ~31u;
}

/* --------------------------------------------------------------------------
 * Merging sparse exponent vectors (sorted by fb_idx)
 * -------------------------------------------------------------------------- */
static uint32_t _hpcsf_merge_exps(ExpPair *dst,
                                  const ExpPair *a, uint32_t na,
                                  const ExpPair *b, uint32_t nb) {
    uint32_t i = 0, j = 0, k = 0;
    while (i < na && j < nb) {
        if (a[i].fb_idx < b[j].fb_idx) {
            dst[k++] = a[i++];
        } else if (b[j].fb_idx < a[i].fb_idx) {
            dst[k++] = b[j++];
        } else {
            uint16_t e = (uint16_t)(a[i].exp + b[j].exp);
            dst[k].fb_idx = a[i].fb_idx;
            dst[k].exp = e;
            k++; i++; j++;
        }
    }
    while (i < na) dst[k++] = a[i++];
    while (j < nb) dst[k++] = b[j++];
    return k;
}

static void _hpcsf_add_full_rel_locked(SiqsCollector *col, const hpcsf_value *x_mod_n, bool neg,
                                       const ExpPair *pairs, uint32_t npairs, uint64_t paired_lp) {
    if (col->num_full >= col->ctx->target_rels) {
        InterlockedExchange(&col->stop, 1);
        return;
    }
    if (col->num_full >= col->cap_full) {
        uint32_t new_cap = col->cap_full ? col->cap_full * 2 : 1024;
        FullRel *nr = (FullRel *)realloc(col->full_rels, (size_t)new_cap * sizeof(FullRel));
        if (!nr) return;
        col->full_rels = nr;
        col->cap_full = new_cap;
    }
    FullRel *r = &col->full_rels[col->num_full++];
    hpcsf_copy(&r->x_mod_n, x_mod_n);
    r->neg = neg;
    r->n_pairs = npairs;
    r->pairs = (ExpPair *)malloc((size_t)npairs * sizeof(ExpPair));
    if (r->pairs && npairs > 0) memcpy(r->pairs, pairs, (size_t)npairs * sizeof(ExpPair));
    if (paired_lp > 1) {
        r->n_lps = 1;
        r->lps = (uint64_t *)malloc(sizeof(uint64_t));
        if (r->lps) r->lps[0] = paired_lp;
    } else {
        r->n_lps = 0;
        r->lps = NULL;
    }
    if (col->num_full >= col->ctx->target_rels) {
        InterlockedExchange(&col->stop, 1);
    }
}

static uint64_t _hpcsf_hash_u64(uint64_t x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

static void _hpcsf_submit_relation(SiqsCollector *col, const hpcsf_value *x_mod_n, bool neg,
                                   const ExpPair *pairs, uint32_t npairs, uint64_t lp) {
    if (InterlockedCompareExchange(&col->stop, 0, 0)) return;
    EnterCriticalSection(&col->lock);
    if (!col->stop) {
        if (lp == 1) {
            uint32_t before = col->num_full;
            _hpcsf_add_full_rel_locked(col, x_mod_n, neg, pairs, npairs, 1);
            if (col->num_full > before) InterlockedIncrement(&col->pure_full_count);
        } else {
            uint32_t bkt = (uint32_t)(_hpcsf_hash_u64(lp) & col->lp_bucket_mask);
            uint64_t idx = col->lp_buckets[bkt];
            bool paired = false;
            while (idx != UINT64_MAX) {
                PartialRel *pr = &col->partials[idx];
                if (pr->lp == lp) {
                    hpcsf_value combined_x;
                    hpcsf_mulmod(&combined_x, &pr->x_mod_n, x_mod_n, &col->ctx->n);
                    if (hpcsf_cmp(&pr->x_mod_n, x_mod_n) != 0) {
                        uint32_t max_p = pr->n_pairs + npairs;
                        ExpPair *merged = (ExpPair *)malloc((size_t)(max_p + 1) * sizeof(ExpPair));
                        if (merged) {
                            uint32_t mn = _hpcsf_merge_exps(merged, pr->pairs, pr->n_pairs, pairs, npairs);
                            uint32_t before = col->num_full;
                            _hpcsf_add_full_rel_locked(col, &combined_x, (bool)(pr->neg ^ neg), merged, mn, lp);
                            if (col->num_full > before) InterlockedIncrement(&col->paired_full_count);
                            free(merged);
                        }
                    }
                    paired = true;
                    break;
                }
                idx = pr->next;
            }
            if (!paired) {
                if (col->num_part >= col->cap_part) {
                    uint32_t new_cap = col->cap_part ? col->cap_part * 2 : 4096;
                    PartialRel *np = (PartialRel *)realloc(col->partials, (size_t)new_cap * sizeof(PartialRel));
                    if (np) { col->partials = np; col->cap_part = new_cap; }
                }
                if (col->num_part < col->cap_part) {
                    uint32_t pidx = col->num_part++;
                    PartialRel *pr = &col->partials[pidx];
                    hpcsf_copy(&pr->x_mod_n, x_mod_n);
                    pr->neg = neg;
                    pr->n_pairs = npairs;
                    pr->pairs = (ExpPair *)malloc((size_t)npairs * sizeof(ExpPair));
                    if (pr->pairs && npairs > 0) memcpy(pr->pairs, pairs, (size_t)npairs * sizeof(ExpPair));
                    pr->lp = lp;
                    pr->next = col->lp_buckets[bkt];
                    col->lp_buckets[bkt] = pidx;
                }
            }
        }
    }
    LeaveCriticalSection(&col->lock);
}

/* --------------------------------------------------------------------------
 * Fast root-hit trial division of Q(x) = a*x^2 + 2*b*x + c
 * Uses precomputed Lemire reciprocals against soln1[i]/soln2[i] so non-dividing
 * primes NEVER execute a division or multi-limb operation!
 * -------------------------------------------------------------------------- */
static void _hpcsf_check_candidate(SiqsCollector *col,
                                   const hpcsf_value *a, const SBig *b, const SBig *c,
                                   const uint32_t *a_fb_idx, uint32_t s,
                                   const uint8_t *is_a_prime,
                                   const uint32_t *soln1, const uint32_t *soln2,
                                   uint32_t pos) {
    const SiqsCtx *ctx = col->ctx;
    double _tc0 = hpcsf_now_sec();
    InterlockedIncrement(&col->cand_hits);
    int64_t x = (int64_t)pos - (int64_t)ctx->sieve_half;
    uint64_t xu = (x < 0) ? (uint64_t)(-(x + 1)) + 1ULL : (uint64_t)x;
    bool x_neg = (x < 0);

    hpcsf_value ax, ax2, b2, b2x;
    hpcsf_mul_u64(&ax, a, xu);
    hpcsf_mul_u64(&ax2, &ax, xu);

    SBig q;
    hpcsf_copy(&q.abs, &ax2);
    q.neg = false;

    hpcsf_shl(&b2, &b->abs, 1);
    hpcsf_mul_u64(&b2x, &b2, xu);
    bool t2_neg = (b->neg != x_neg) && !hpcsf_is_zero(&b2x);
    _hpcsf_sbig_add_value(&q, &q, &b2x, t2_neg);
    _hpcsf_sbig_add_value(&q, &q, &c->abs, c->neg);

    if (hpcsf_is_zero(&q.abs)) return;
    bool q_neg = q.neg;
    hpcsf_value rem;
    hpcsf_copy(&rem, &q.abs);

    ExpPair pairs[512];
    uint32_t np = 0;

    /* Factors from 'a' (each q_j contributes +1 to exponent vector) */
    for (uint32_t j = 0; j < s; j++) {
        pairs[np].fb_idx = a_fb_idx[j];
        pairs[np].exp = 1;
        np++;
    }

    /* Factor out prime 2 */
    uint32_t fb_start = 0;
    if (ctx->fb_size > 0 && ctx->fb[0].p == 2) {
        int tz = hpcsf_ctz(&rem);
        if (tz > 0) {
            hpcsf_shr(&rem, &rem, tz);
            if (np < 510) {
                pairs[np].fb_idx = 0;
                pairs[np].exp = (uint16_t)tz;
                np++;
            }
        }
        fb_start = 1;
    }

    bool rem_is_u64 = hpcsf_fits_u64(&rem);
    uint64_t rem64 = rem_is_u64 ? hpcsf_to_u64(&rem) : 0;

    /* Check all odd factor-base primes using fast root-hit test */
    const FbEntry *fb = ctx->fb;
    const uint32_t fb_size = ctx->fb_size;
    for (uint32_t i = fb_start; i < fb_size; i++) {
        uint32_t p = fb[i].p;
        if (!is_a_prime[i]) {
            uint64_t rec = fb[i].recip;
            if (!_hpcsf_fast_hit_u32(pos, soln1[i], p, rec) &&
                !_hpcsf_fast_hit_u32(pos, soln2[i], p, rec)) {
                continue;
            }
        } else {
            /* Rare q_j^2 | Q(x) check for the s primes dividing 'a' */
            if (rem_is_u64) {
                if (rem64 % p != 0) continue;
            } else {
                if (hpcsf_mod_u64(&rem, p) != 0) continue;
            }
        }

        /* Confirmed hit — divide out full power of p */
        uint16_t e = 0;
        if (rem_is_u64) {
            while (rem64 % p == 0) {
                rem64 /= p;
                e++;
            }
        } else {
            while (hpcsf_mod_u64(&rem, p) == 0) {
                hpcsf_div_u64(&rem, &rem, p);
                e++;
            }
            if (hpcsf_fits_u64(&rem)) {
                rem_is_u64 = true;
                rem64 = hpcsf_to_u64(&rem);
            }
        }

        if (e > 0) {
            if (np < 510) {
                pairs[np].fb_idx = i;
                pairs[np].exp = e;
                np++;
            } else {
                return;
            }
            if (rem_is_u64 && rem64 == 1) break;
        }
    }

    uint64_t lp = 1;
    if (rem_is_u64) {
        if (rem64 != 1) {
            if (rem64 > ctx->lp_bound) return;
            lp = rem64;
        }
    } else {
        return; /* > 64-bit cofactor exceeds lp_bound */
    }

    /* Sort pairs by fb_idx (insertion sort — np is tiny, ~10-50) */
    for (uint32_t i = 1; i < np; i++) {
        ExpPair key = pairs[i];
        int j = (int)i - 1;
        while (j >= 0 && pairs[j].fb_idx > key.fb_idx) {
            pairs[j + 1] = pairs[j];
            j--;
        }
        pairs[j + 1] = key;
    }
    /* Coalesce duplicate fb_idx (in case a prime q_j also divided Q(x)) */
    uint32_t out_n = 0;
    for (uint32_t i = 0; i < np; i++) {
        if (out_n > 0 && pairs[out_n - 1].fb_idx == pairs[i].fb_idx) {
            pairs[out_n - 1].exp = (uint16_t)(pairs[out_n - 1].exp + pairs[i].exp);
        } else {
            pairs[out_n++] = pairs[i];
        }
    }

    hpcsf_value x_mod_n;
    _hpcsf_eval_ax_plus_b_mod(&x_mod_n, a, b, x, &ctx->n);
    _hpcsf_submit_relation(col, &x_mod_n, q_neg, pairs, out_n, lp);
    InterlockedAdd64(&col->t_check_us, (LONG64)((hpcsf_now_sec() - _tc0) * 1e6));
}

/* --------------------------------------------------------------------------
 * Worker thread: Gray-code polynomial switching + L1/L2 segmented bucket sieve
 * -------------------------------------------------------------------------- */
static DWORD WINAPI _hpcsf_siqs_worker(LPVOID arg) {
    SiqsCollector *col = (SiqsCollector *)arg;
    const SiqsCtx *ctx = col->ctx;
    const uint32_t fb_size = ctx->fb_size;
    const uint32_t M = ctx->sieve_half;
    const uint32_t sieve_len = 2 * M;
    const uint32_t s = ctx->s;
    const uint32_t split_idx = ctx->split_idx;
    const uint32_t sieve_start = ctx->sieve_start;

    const uint32_t blk_sz = (sieve_len < SIQS_BLK_SZ) ? sieve_len : SIQS_BLK_SZ;
    const uint32_t nblocks = (sieve_len + blk_sz - 1u) / blk_sz;
    const bool use_buckets = (split_idx < fb_size && blk_sz == SIQS_BLK_SZ);

    LONG my_id = InterlockedIncrement(&col->next_seed);
    hpcsf_rng rng;
    hpcsf_rng_seed(&rng, 0xA0761D6478BD642FULL ^ ((uint64_t)my_id * 0xE7037ED1A0B428DBULL) ^ ctx->n.d[0]);

    uint8_t *blk = (uint8_t *)_aligned_malloc(blk_sz, 32);
    uint8_t *is_a_prime = (uint8_t *)calloc(fb_size, 1);
    uint32_t *soln1 = (uint32_t *)malloc(fb_size * sizeof(uint32_t));
    uint32_t *soln2 = (uint32_t *)malloc(fb_size * sizeof(uint32_t));
    uint32_t *cur1  = (uint32_t *)malloc(split_idx * sizeof(uint32_t));
    uint32_t *cur2  = (uint32_t *)malloc(split_idx * sizeof(uint32_t));
    uint32_t **Bainv2 = (uint32_t **)calloc(s, sizeof(uint32_t *));
    uint32_t *a_fb_idx = (uint32_t *)malloc(s * sizeof(uint32_t));
    uint64_t *gammas   = (uint64_t *)malloc(s * sizeof(uint64_t));
    hpcsf_value *B_vec = (hpcsf_value *)malloc(s * sizeof(hpcsf_value));

    /* Per-block packed buckets for large primes p >= SIQS_BLK_SZ:
     * entry = (logp << 16) | (pos & 0xFFFF) */
    uint32_t **buckets = NULL;
    uint32_t *bkt_len = NULL;
    uint32_t bkt_cap = 0;

    if (!blk || !is_a_prime || !soln1 || !soln2 || !cur1 || !cur2 ||
        !Bainv2 || !a_fb_idx || !gammas || !B_vec) {
        goto cleanup;
    }
    for (uint32_t j = 0; j < s; j++) {
        Bainv2[j] = (uint32_t *)malloc(fb_size * sizeof(uint32_t));
        if (!Bainv2[j]) goto cleanup;
    }
    if (use_buckets) {
        double exp_hits = 0.0;
        for (uint32_t i = split_idx; i < fb_size; i++) {
            exp_hits += (2.0 * (double)blk_sz) / (double)ctx->fb[i].p;
        }
        bkt_cap = (uint32_t)(exp_hits + 6.0 * sqrt(exp_hits) + 256.0);
        uint32_t max_possible = (fb_size - split_idx) * 2u;
        if (bkt_cap > max_possible) bkt_cap = max_possible;
        buckets = (uint32_t **)calloc(nblocks, sizeof(uint32_t *));
        bkt_len = (uint32_t *)calloc(nblocks, sizeof(uint32_t));
        if (!buckets || !bkt_len) goto cleanup;
        for (uint32_t bk = 0; bk < nblocks; bk++) {
            buckets[bk] = (uint32_t *)malloc((size_t)bkt_cap * sizeof(uint32_t));
            if (!buckets[bk]) goto cleanup;
        }
    }

    uint32_t num_b_polys = 1u << (s - 1);
    uint32_t span = (ctx->a_max_idx > ctx->a_min_idx) ? (ctx->a_max_idx - ctx->a_min_idx) : 1;
    __m256i vthresh = _mm256_set1_epi8((char)ctx->thresh);
    __m256i vzero = _mm256_setzero_si256();

    while (!InterlockedCompareExchange(&col->stop, 0, 0)) {
        if (col->deadline_sec > 0.0 && hpcsf_now_sec() >= col->deadline_sec) {
            InterlockedExchange(&col->stop, 1);
            break;
        }

        /* Choose s distinct primes from [a_min_idx, a_max_idx) */
        memset(is_a_prime, 0, fb_size);
        hpcsf_value a;
        hpcsf_set_u64(&a, 1);
        uint32_t picked = 0;
        int tries = 0;
        while (picked < s && tries < 2000) {
            tries++;
            uint32_t idx = ctx->a_min_idx + (uint32_t)(hpcsf_rng_next(&rng) % span);
            if (idx >= fb_size) idx = fb_size - 1;
            if (ctx->fb[idx].p == 2 || is_a_prime[idx]) continue;
            is_a_prime[idx] = 1;
            a_fb_idx[picked++] = idx;
            hpcsf_mul_u64(&a, &a, ctx->fb[idx].p);
        }
        if (picked < s) break;

        /* Compute B_j = gamma_j * (a / q_j) for j = 0..s-1 */
        SBig b;
        _hpcsf_sbig_zero(&b);
        bool ok_a = true;
        for (uint32_t j = 0; j < s; j++) {
            uint32_t qidx = a_fb_idx[j];
            uint32_t q = ctx->fb[qidx].p;
            uint32_t t = ctx->fb[qidx].root;
            hpcsf_value aq;
            hpcsf_div_u64(&aq, &a, q);
            uint64_t aq_mod = hpcsf_mod_u64(&aq, q);
            uint64_t inv = hpcsf_u64_modinv(aq_mod, q);
            if (inv == 0) { ok_a = false; break; }
            uint64_t gamma = hpcsf_u64_mulmod(t, inv, q);
            if (gamma > q / 2) gamma = q - gamma;
            gammas[j] = gamma;
            hpcsf_mul_u64(&B_vec[j], &aq, gamma);
            _hpcsf_sbig_add_value(&b, &b, &B_vec[j], false);
        }
        if (!ok_a) continue;

        /* Precompute soln1[i], soln2[i], and Bainv2[j][i] for ALL odd FB primes (i >= 1).
         * Key speedup:
         *   a mod p = prod(q_j mod p)                 (zero multi-limb division!)
         *   Bainv2[j][i] = 2 * gamma_j * q_j^{-1} mod p  (since a cancels!) */
        double _ts0 = hpcsf_now_sec();
        for (uint32_t i = 1; i < fb_size; i++) {
            if (is_a_prime[i]) {
                soln1[i] = 0;
                soln2[i] = 0;
                continue;
            }
            uint32_t p = ctx->fb[i].p;
            uint32_t t = ctx->fb[i].root;
            uint64_t am = 1;
            for (uint32_t j = 0; j < s; j++) {
                am = hpcsf_u64_mulmod(am, ctx->fb[a_fb_idx[j]].p % p, p);
            }
            uint64_t ai = hpcsf_u64_modinv(am, p);

            /* Compute b mod p using 64-bit math: sum_j gamma_j * (a / q_j) mod p */
            uint64_t bm = 0;
            for (uint32_t j = 0; j < s; j++) {
                uint64_t qm = ctx->fb[a_fb_idx[j]].p % p;
                uint64_t qinv = hpcsf_u64_modinv(qm, p);
                if (j < s - 1) {
                    uint64_t g2 = (gammas[j] * 2ULL) % p;
                    Bainv2[j][i] = (uint32_t)hpcsf_u64_mulmod(g2, qinv, p);
                }
                uint64_t aq_p = hpcsf_u64_mulmod(am, qinv, p);
                uint64_t bj_p = hpcsf_u64_mulmod(gammas[j] % p, aq_p, p);
                bm += bj_p;
                if (bm >= p) bm -= p;
            }

            uint64_t d1 = (t >= bm) ? (t - bm) : (t + p - bm);
            uint64_t nt = (t == 0) ? 0 : (p - t);
            uint64_t d2 = (nt >= bm) ? (nt - bm) : (nt + p - bm);

            uint64_t r1 = hpcsf_u64_mulmod(d1, ai, p);
            uint64_t r2 = hpcsf_u64_mulmod(d2, ai, p);
            uint64_t Mm = M % p;
            soln1[i] = (uint32_t)((r1 + Mm) % p);
            soln2[i] = (uint32_t)((r2 + Mm) % p);
        }
        InterlockedAdd64(&col->t_setup_us, (LONG64)((hpcsf_now_sec() - _ts0) * 1e6));

        InterlockedIncrement(&col->poly_a_count);

        /* Iterate through all 2^(s-1) polynomials using Gray code */
        for (uint32_t poly_i = 0; poly_i < num_b_polys; poly_i++) {
            if (InterlockedCompareExchange(&col->stop, 0, 0)) break;

            if (poly_i > 0) {
                double _tw0 = hpcsf_now_sec();
                unsigned long v;
                _BitScanForward(&v, poly_i);
                if (v >= s - 1) break;
                bool add_pos = (((poly_i >> (v + 1)) & 1u) != 0);

                hpcsf_value twoB;
                hpcsf_shl(&twoB, &B_vec[v], 1);
                _hpcsf_sbig_add_value(&b, &b, &twoB, !add_pos);

                const uint32_t *delta = Bainv2[v];
                if (add_pos) {
                    for (uint32_t i = 1; i < fb_size; i++) {
                        if (is_a_prime[i]) continue;
                        uint32_t p = ctx->fb[i].p;
                        uint32_t dv = delta[i];
                        uint32_t s1 = soln1[i];
                        uint32_t s2 = soln2[i];
                        soln1[i] = (s1 >= dv) ? (s1 - dv) : (s1 + p - dv);
                        soln2[i] = (s2 >= dv) ? (s2 - dv) : (s2 + p - dv);
                    }
                } else {
                    for (uint32_t i = 1; i < fb_size; i++) {
                        if (is_a_prime[i]) continue;
                        uint32_t p = ctx->fb[i].p;
                        uint32_t dv = delta[i];
                        uint32_t s1 = soln1[i] + dv;
                        uint32_t s2 = soln2[i] + dv;
                        soln1[i] = (s1 >= p) ? (s1 - p) : s1;
                        soln2[i] = (s2 >= p) ? (s2 - p) : s2;
                    }
                }
                InterlockedAdd64(&col->t_switch_us, (LONG64)((hpcsf_now_sec() - _tw0) * 1e6));
            }

            /* Compute c = (b^2 - kN) / a */
            hpcsf_value b2;
            if (!hpcsf_sqr(&b2, &b.abs)) continue;
            SBig c;
            if (hpcsf_cmp(&b2, &ctx->kn) >= 0) {
                hpcsf_value diff;
                hpcsf_sub(&diff, &b2, &ctx->kn);
                hpcsf_divmod(&c.abs, NULL, &diff, &a);
                c.neg = false;
            } else {
                hpcsf_value diff;
                hpcsf_sub(&diff, &ctx->kn, &b2);
                hpcsf_divmod(&c.abs, NULL, &diff, &a);
                c.neg = true;
            }

            /* Populate per-block buckets for large primes p >= SIQS_BLK_SZ */
            double _tsv0 = hpcsf_now_sec();
            if (use_buckets) {
                memset(bkt_len, 0, (size_t)nblocks * sizeof(uint32_t));
                for (uint32_t i = split_idx; i < fb_size; i++) {
                    if (is_a_prime[i]) continue;
                    uint32_t p = ctx->fb[i].p;
                    uint32_t lp_shift = (uint32_t)ctx->fb[i].logp << 16;
                    uint32_t r1 = soln1[i];
                    uint32_t r2 = soln2[i];
                    for (uint32_t pos = r1; pos < sieve_len; pos += p) {
                        uint32_t bk = pos >> SIQS_BLK_SHIFT;
                        uint32_t len = bkt_len[bk];
                        if (len < bkt_cap) {
                            buckets[bk][len] = lp_shift | (pos & SIQS_BLK_MASK);
                            bkt_len[bk] = len + 1u;
                        }
                    }
                    if (r2 != r1) {
                        for (uint32_t pos = r2; pos < sieve_len; pos += p) {
                            uint32_t bk = pos >> SIQS_BLK_SHIFT;
                            uint32_t len = bkt_len[bk];
                            if (len < bkt_cap) {
                                buckets[bk][len] = lp_shift | (pos & SIQS_BLK_MASK);
                                bkt_len[bk] = len + 1u;
                            }
                        }
                    }
                }
            }

            /* Initialize block-relative offsets for small/medium primes */
            for (uint32_t i = sieve_start; i < split_idx; i++) {
                cur1[i] = soln1[i];
                cur2[i] = soln2[i];
            }

            /* Process sieve in hot L1/L2 cache blocks */
            for (uint32_t bk = 0; bk < nblocks; bk++) {
                uint32_t blk_base = bk * blk_sz;
                uint32_t this_len = sieve_len - blk_base;
                if (this_len > blk_sz) this_len = blk_sz;

                memset(blk, 0, blk_sz);

                /* Direct sieve small/medium primes (4x unrolled for small p) */
                for (uint32_t i = sieve_start; i < split_idx; i++) {
                    if (is_a_prime[i]) continue;
                    uint32_t p = ctx->fb[i].p;
                    uint8_t lp = ctx->fb[i].logp;
                    uint32_t pos1 = cur1[i];
                    uint32_t pos2 = cur2[i];
                    uint32_t p4 = p << 2;
                    uint32_t lim = (this_len > p4) ? (this_len - p4) : 0;
                    if (pos1 == pos2) {
                        while (pos1 < lim) {
                            blk[pos1] = (uint8_t)(blk[pos1] + lp);
                            blk[pos1 + p] = (uint8_t)(blk[pos1 + p] + lp);
                            blk[pos1 + (p << 1)] = (uint8_t)(blk[pos1 + (p << 1)] + lp);
                            blk[pos1 + p + (p << 1)] = (uint8_t)(blk[pos1 + p + (p << 1)] + lp);
                            pos1 += p4;
                        }
                        while (pos1 < this_len) {
                            blk[pos1] = (uint8_t)(blk[pos1] + lp);
                            pos1 += p;
                        }
                        cur1[i] = pos1 - this_len;
                        cur2[i] = cur1[i];
                    } else {
                        while (pos1 < lim && pos2 < lim) {
                            blk[pos1] = (uint8_t)(blk[pos1] + lp);
                            blk[pos2] = (uint8_t)(blk[pos2] + lp);
                            blk[pos1 + p] = (uint8_t)(blk[pos1 + p] + lp);
                            blk[pos2 + p] = (uint8_t)(blk[pos2 + p] + lp);
                            blk[pos1 + (p << 1)] = (uint8_t)(blk[pos1 + (p << 1)] + lp);
                            blk[pos2 + (p << 1)] = (uint8_t)(blk[pos2 + (p << 1)] + lp);
                            blk[pos1 + p + (p << 1)] = (uint8_t)(blk[pos1 + p + (p << 1)] + lp);
                            blk[pos2 + p + (p << 1)] = (uint8_t)(blk[pos2 + p + (p << 1)] + lp);
                            pos1 += p4;
                            pos2 += p4;
                        }
                        while (pos1 < this_len) {
                            blk[pos1] = (uint8_t)(blk[pos1] + lp);
                            pos1 += p;
                        }
                        while (pos2 < this_len) {
                            blk[pos2] = (uint8_t)(blk[pos2] + lp);
                            pos2 += p;
                        }
                        cur1[i] = pos1 - this_len;
                        cur2[i] = pos2 - this_len;
                    }
                }

                /* Drain large-prime bucket for this block */
                if (use_buckets) {
                    const uint32_t *bp = buckets[bk];
                    uint32_t blen = bkt_len[bk];
                    for (uint32_t t = 0; t < blen; t++) {
                        uint32_t e = bp[t];
                        uint32_t off = e & SIQS_BLK_MASK;
                        blk[off] = (uint8_t)(blk[off] + (uint8_t)(e >> 16));
                    }
                }

                /* AVX2 unsigned >= threshold scan (32 slots per iter) */
                uint32_t scan_len = this_len & ~31u;
                for (uint32_t off = 0; off < scan_len; off += 32) {
                    __m256i v = _mm256_load_si256((const __m256i *)(blk + off));
                    __m256i d = _mm256_subs_epu8(vthresh, v);
                    __m256i eq = _mm256_cmpeq_epi8(d, vzero);
                    uint32_t mask = (uint32_t)_mm256_movemask_epi8(eq);
                    while (mask) {
                        unsigned long bit;
                        _BitScanForward(&bit, mask);
                        mask &= mask - 1u;
                        _hpcsf_check_candidate(col, &a, &b, &c, a_fb_idx, s,
                                               is_a_prime, soln1, soln2,
                                               blk_base + off + bit);
                    }
                }
            }
            InterlockedAdd64(&col->t_sieve_us, (LONG64)((hpcsf_now_sec() - _tsv0) * 1e6));
        }
    }

cleanup:
    if (buckets) {
        for (uint32_t bk = 0; bk < nblocks; bk++) free(buckets[bk]);
        free(buckets);
    }
    free(bkt_len);
    if (Bainv2) {
        for (uint32_t j = 0; j < s; j++) free(Bainv2[j]);
        free(Bainv2);
    }
    free(B_vec);
    free(gammas);
    free(a_fb_idx);
    free(cur2);
    free(cur1);
    free(soln2);
    free(soln1);
    free(is_a_prime);
    _aligned_free(blk);
    return 0;
}

/* --------------------------------------------------------------------------
 * AVX2 bit-packed GF(2) XOR helper (dense fallback for small matrices)
 * -------------------------------------------------------------------------- */
static void _hpcsf_xor_rows(uint64_t *dst, const uint64_t *src, size_t nwords) {
    size_t i = 0;
    for (; i + 4 <= nwords; i += 4) {
        __m256i a = _mm256_loadu_si256((const __m256i *)(dst + i));
        __m256i b = _mm256_loadu_si256((const __m256i *)(src + i));
        _mm256_storeu_si256((__m256i *)(dst + i), _mm256_xor_si256(a, b));
    }
    for (; i < nwords; i++) {
        dst[i] ^= src[i];
    }
}

/* --------------------------------------------------------------------------
 * Sparse CSR GF(2) matrix + 64-wide Montgomery Block Lanczos solver
 * Matrix B has `nrows` columns (relations) and `ncols` rows (primes + sign).
 * We find non-zero vectors x in GF(2)^nrows with B * x == 0.
 * -------------------------------------------------------------------------- */
typedef struct {
    uint32_t nrows;      /* number of relations */
    uint32_t ncols;      /* number of primes + sign bit */
    uint32_t *col_off;   /* CSR offsets by relation r: size nrows + 1 */
    uint32_t *col_idx;   /* factor-base column indices for relation r */
} SparseMat;

static void _hpcsf_spmat_free(SparseMat *sm) {
    free(sm->col_off);
    free(sm->col_idx);
    memset(sm, 0, sizeof(*sm));
}

/* y[0..ncols-1] = B * x[0..nrows-1] */
static void _hpcsf_sp_mul_b(const SparseMat *sm, uint64_t *y, const uint64_t *x) {
    memset(y, 0, (size_t)sm->ncols * sizeof(uint64_t));
    for (uint32_t r = 0; r < sm->nrows; r++) {
        uint64_t xr = x[r];
        if (xr == 0) continue;
        uint32_t start = sm->col_off[r];
        uint32_t end   = sm->col_off[r + 1];
        for (uint32_t k = start; k < end; k++) {
            y[sm->col_idx[k]] ^= xr;
        }
    }
}

/* z[0..nrows-1] = B^T * y[0..ncols-1] */
static void _hpcsf_sp_mul_bt(const SparseMat *sm, uint64_t *z, const uint64_t *y) {
    for (uint32_t r = 0; r < sm->nrows; r++) {
        uint64_t acc = 0;
        uint32_t start = sm->col_off[r];
        uint32_t end   = sm->col_off[r + 1];
        for (uint32_t k = start; k < end; k++) {
            acc ^= y[sm->col_idx[k]];
        }
        z[r] = acc;
    }
}

/* Multiply two 64x64 GF(2) matrices (row-major: m[row] holds 64 column bits) */
static void _hpcsf_mul_64x64(uint64_t out[64], const uint64_t a[64], const uint64_t b[64]) {
    for (int i = 0; i < 64; i++) {
        uint64_t row = a[i];
        uint64_t res = 0;
        while (row) {
            unsigned long bit;
            _BitScanForward64(&bit, row);
            row &= row - 1ULL;
            res ^= b[bit];
        }
        out[i] = res;
    }
}

/* Compute c = x^T * y where x, y are n x 64 matrices over GF(2) (row-major).
 * Result c[i] bit j = dot(column i of x, column j of y). */
static void _hpcsf_mul_trans_nx64(uint64_t c[64], const uint64_t *x, const uint64_t *y, uint32_t n) {
    memset(c, 0, 64 * sizeof(uint64_t));
    for (uint32_t r = 0; r < n; r++) {
        uint64_t xr = x[r];
        uint64_t yr = y[r];
        if (xr == 0 || yr == 0) continue;
        while (xr) {
            unsigned long bit;
            _BitScanForward64(&bit, xr);
            xr &= xr - 1ULL;
            c[bit] ^= yr;
        }
    }
}

/* Apply right-multiplication out[r] = sum_{j: x[r] has bit j} m[j] */
static void _hpcsf_accum_nx64_64x64(uint64_t *out, const uint64_t *x, const uint64_t m[64], uint32_t n) {
    for (uint32_t r = 0; r < n; r++) {
        uint64_t xr = x[r];
        if (xr == 0) continue;
        uint64_t acc = out[r];
        while (xr) {
            unsigned long bit;
            _BitScanForward64(&bit, xr);
            xr &= xr - 1ULL;
            acc ^= m[bit];
        }
        out[r] = acc;
    }
}

static void _hpcsf_mask_cols(uint64_t out[64], const uint64_t a[64], uint64_t mask) {
    for (int i = 0; i < 64; i++) out[i] = a[i] & mask;
}

/* Find maximal nonsingular principal submatrix S of symmetric 64x64 GF(2) matrix t
 * using 1x1 and 2x2 Bunch-Kaufman pivots (prioritizing ~s_prev), then invert S*t*S. */
static uint64_t _hpcsf_find_nonsingular_sub(const uint64_t t[64], uint64_t s_prev, uint64_t winv[64]) {
    uint64_t m[64];
    memcpy(m, t, sizeof(m));

    /* Priority order: indices NOT in s_prev first, then those IN s_prev */
    int ord[64];
    int pos = 0;
    for (int i = 0; i < 64; i++) if (!((s_prev >> i) & 1ULL)) ord[pos++] = i;
    for (int i = 0; i < 64; i++) if ( ((s_prev >> i) & 1ULL)) ord[pos++] = i;

    uint64_t rem = ~0ULL;
    uint64_t s = 0;

    while (rem) {
        /* 1. Try a 1x1 pivot (diagonal bit set) in priority order */
        int piv = -1;
        for (int idx = 0; idx < 64; idx++) {
            int i = ord[idx];
            if (((rem >> i) & 1ULL) && ((m[i] >> i) & 1ULL)) {
                piv = i;
                break;
            }
        }
        if (piv >= 0) {
            s |= (1ULL << piv);
            rem &= ~(1ULL << piv);
            uint64_t prow = m[piv] & rem;
            for (int r = 0; r < 64; r++) {
                if (((rem >> r) & 1ULL) && ((m[r] >> piv) & 1ULL)) {
                    m[r] ^= prow;
                }
            }
            continue;
        }

        /* 2. All remaining diagonals are 0: look for symmetric 2x2 pivot {a, b} */
        int pa = -1, pb = -1;
        for (int ia = 0; ia < 64 && pa < 0; ia++) {
            int a = ord[ia];
            if (!((rem >> a) & 1ULL)) continue;
            uint64_t row_a = m[a] & rem;
            if (row_a == 0) continue;
            for (int ib = ia + 1; ib < 64; ib++) {
                int b = ord[ib];
                if ((row_a >> b) & 1ULL) { pa = a; pb = b; break; }
            }
        }
        if (pa < 0) break; /* remaining Schur complement is identically zero */

        s |= (1ULL << pa) | (1ULL << pb);
        rem &= ~((1ULL << pa) | (1ULL << pb));
        uint64_t ra = m[pa] & rem;
        uint64_t rb = m[pb] & rem;
        for (int r = 0; r < 64; r++) {
            if (!((rem >> r) & 1ULL)) continue;
            bool ha = ((m[r] >> pa) & 1ULL) != 0;
            bool hb = ((m[r] >> pb) & 1ULL) != 0;
            /* Inverse of [[0,1],[1,0]] is itself: swap roles of ra and rb */
            if (ha) m[r] ^= rb;
            if (hb) m[r] ^= ra;
        }
    }

    /* Invert the exact principal submatrix S * t * S via Gauss-Jordan */
    memset(winv, 0, 64 * sizeof(uint64_t));
    if (s == 0) return 0;

    uint64_t a[64];
    for (int i = 0; i < 64; i++) {
        if ((s >> i) & 1ULL) {
            a[i] = t[i] & s;
            winv[i] = 1ULL << i;
        } else {
            a[i] = 0;
            winv[i] = 0;
        }
    }

    for (int c = 0; c < 64; c++) {
        if (!((s >> c) & 1ULL)) continue;
        int p = -1;
        for (int r = c; r < 64; r++) {
            if (((s >> r) & 1ULL) && ((a[r] >> c) & 1ULL)) { p = r; break; }
        }
        if (p < 0) continue;
        if (p != c) {
            uint64_t tmp = a[c]; a[c] = a[p]; a[p] = tmp;
            tmp = winv[c]; winv[c] = winv[p]; winv[p] = tmp;
        }
        uint64_t ac = a[c];
        uint64_t wc = winv[c];
        for (int r = 0; r < 64; r++) {
            if (r != c && ((s >> r) & 1ULL) && ((a[r] >> c) & 1ULL)) {
                a[r] ^= ac;
                winv[r] ^= wc;
            }
        }
    }
    return s;
}

/* Solve B * x == 0 using 64-wide Montgomery Block Lanczos.
 * Returns array of 64-bit packed solution vectors (up to 64 independent candidates
 * packed as bits 0..63 of sol[r], length sm->nrows). Caller must free(). */
static uint64_t *_hpcsf_block_lanczos(const SparseMat *sm, uint64_t *valid_mask_out, bool verbose) {
    uint32_t n = sm->nrows;
    uint32_t m = sm->ncols;
    *valid_mask_out = 0;

    uint64_t *v     = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *v1    = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *v2    = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *vnext = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *av    = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *av1   = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *av2   = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *v0    = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *y     = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *x     = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *btmp  = (uint64_t *)calloc(m, sizeof(uint64_t));
    if (!v || !v1 || !v2 || !vnext || !av || !av1 || !av2 || !v0 || !y || !x || !btmp) {
        free(v); free(v1); free(v2); free(vnext); free(av); free(av1); free(av2);
        free(v0); free(y); free(x); free(btmp);
        return NULL;
    }

    hpcsf_rng rng;
    hpcsf_rng_seed(&rng, 0x243F6A8885A308D3ULL ^ ((uint64_t)n << 16) ^ m);
    for (uint32_t r = 0; r < n; r++) y[r] = hpcsf_rng_next(&rng);

    /* v0 = v = A * y = B^T * (B * y) */
    _hpcsf_sp_mul_b(sm, btmp, y);
    _hpcsf_sp_mul_bt(sm, v0, btmp);
    memcpy(v, v0, (size_t)n * sizeof(uint64_t));

    uint64_t winv[64], winv1[64], winv2[64];
    memset(winv, 0, sizeof(winv));
    memset(winv1, 0, sizeof(winv1));
    memset(winv2, 0, sizeof(winv2));
    uint64_t s_prev = 0;

    uint32_t max_iter = n / 40u + 200u;
    uint32_t iter = 0;

    for (; iter < max_iter; iter++) {
        /* av = A * v */
        _hpcsf_sp_mul_b(sm, btmp, v);
        _hpcsf_sp_mul_bt(sm, av, btmp);

        uint64_t vtav[64], vta2v[64];
        _hpcsf_mul_trans_nx64(vtav, v, av, n);
        _hpcsf_mul_trans_nx64(vta2v, av, av, n);

        uint64_t s = _hpcsf_find_nonsingular_sub(vtav, s_prev, winv);
        if (s == 0) break;

        /* Accumulate solution: x ^= v * (winv * (v^T * v0)) */
        uint64_t vtv0[64], csol[64];
        _hpcsf_mul_trans_nx64(vtv0, v, v0, n);
        _hpcsf_mul_64x64(csol, winv, vtv0);
        _hpcsf_accum_nx64_64x64(x, v, csol, n);

        /* Compute D = I ^ (winv * (vta2v * S + vtav)) */
        uint64_t vta2v_s[64], sum_d[64], D[64];
        _hpcsf_mask_cols(vta2v_s, vta2v, s);
        for (int i = 0; i < 64; i++) sum_d[i] = vta2v_s[i] ^ vtav[i];
        _hpcsf_mul_64x64(D, winv, sum_d);
        for (int i = 0; i < 64; i++) D[i] ^= (1ULL << i);

        /* E = winv1 * (av1^T * (av * S))  and  F = winv2 * (av2^T * (av * S)) */
        uint64_t E[64], F[64];
        memset(E, 0, sizeof(E));
        memset(F, 0, sizeof(F));
        if (iter >= 1) {
            uint64_t t1[64], t1s[64];
            _hpcsf_mul_trans_nx64(t1, av1, av, n);
            _hpcsf_mask_cols(t1s, t1, s);
            _hpcsf_mul_64x64(E, winv1, t1s);
        }
        if (iter >= 2 && s_prev != ~0ULL) {
            uint64_t t2[64], t2s[64];
            _hpcsf_mul_trans_nx64(t2, av2, av, n);
            _hpcsf_mask_cols(t2s, t2, s);
            _hpcsf_mul_64x64(F, winv2, t2s);
        }

        /* vnext = av * S + v * D + v1 * E + v2 * F */
        for (uint32_t r = 0; r < n; r++) vnext[r] = av[r] & s;
        _hpcsf_accum_nx64_64x64(vnext, v, D, n);
        if (iter >= 1) _hpcsf_accum_nx64_64x64(vnext, v1, E, n);
        if (iter >= 2 && s_prev != ~0ULL) _hpcsf_accum_nx64_64x64(vnext, v2, F, n);

        /* Rotate history buffers */
        uint64_t *tmp_v = v2; v2 = v1; v1 = v; v = vnext; vnext = tmp_v;
        uint64_t *tmp_a = av2; av2 = av1; av1 = av; av = tmp_a;
        memcpy(winv2, winv1, sizeof(winv));
        memcpy(winv1, winv, sizeof(winv));
        s_prev = s;
    }

    /* Candidate nullspace vectors live in (x ^ y) */
    for (uint32_t r = 0; r < n; r++) x[r] ^= y[r];

    /* Verify which of the 64 columns satisfy B * col == 0 and are non-zero */
    _hpcsf_sp_mul_b(sm, btmp, x);
    uint64_t bad = 0;
    for (uint32_t c = 0; c < m; c++) bad |= btmp[c];
    uint64_t nonzero = 0;
    for (uint32_t r = 0; r < n; r++) nonzero |= x[r];
    uint64_t valid = nonzero & (~bad);
    *valid_mask_out = valid;

    if (verbose) {
        int nvalid = (int)__popcnt64(valid);
        printf("[LA] Block Lanczos: %u iters (dim %ux%u), %d/%d valid nullspace vectors\n",
               iter, n, m, nvalid, 64);
    }

    free(v); free(v1); free(v2); free(vnext); free(av); free(av1); free(av2);
    free(v0); free(y); free(btmp);
    return x;
}

/* Exposed internal self-test hook for Block Lanczos validation */
bool hpcsf_siqs_selftest_linalg(void) {
    const uint32_t n = 3000;
    const uint32_t m = 2950;
    const uint32_t w = 16; /* 16 random entries per row */
    SparseMat sm;
    sm.nrows = n;
    sm.ncols = m;
    sm.col_off = (uint32_t *)malloc((size_t)(n + 1) * sizeof(uint32_t));
    sm.col_idx = (uint32_t *)malloc((size_t)n * w * sizeof(uint32_t));
    if (!sm.col_off || !sm.col_idx) {
        _hpcsf_spmat_free(&sm);
        return false;
    }
    hpcsf_rng rng;
    hpcsf_rng_seed(&rng, 0x1337C0DECAFEBABEULL);
    for (uint32_t r = 0; r < n; r++) {
        sm.col_off[r] = r * w;
        for (uint32_t k = 0; k < w; k++) {
            sm.col_idx[r * w + k] = (uint32_t)(hpcsf_rng_next(&rng) % m);
        }
    }
    sm.col_off[n] = n * w;

    uint64_t valid = 0;
    uint64_t *sol = _hpcsf_block_lanczos(&sm, &valid, false);
    bool ok = (sol != NULL && valid != 0);
    if (ok) {
        /* Double-check one valid column directly */
        unsigned long bit;
        _BitScanForward64(&bit, valid);
        uint64_t col_mask = 1ULL << bit;
        uint8_t *chk = (uint8_t *)calloc(m, 1);
        uint32_t used = 0;
        for (uint32_t r = 0; r < n; r++) {
            if (sol[r] & col_mask) {
                used++;
                for (uint32_t k = sm.col_off[r]; k < sm.col_off[r + 1]; k++) {
                    chk[sm.col_idx[k]] ^= 1;
                }
            }
        }
        if (used == 0) ok = false;
        for (uint32_t c = 0; c < m; c++) {
            if (chk[c]) { ok = false; break; }
        }
        free(chk);
    }
    free(sol);
    _hpcsf_spmat_free(&sm);
    return ok;
}

/* --------------------------------------------------------------------------
 * Extract factor from a single dependency relation-index bitset
 * -------------------------------------------------------------------------- */
static bool _hpcsf_try_dependency_map(hpcsf_value *factor, const SiqsCtx *ctx,
                                      const FullRel *rels,
                                      const uint32_t *active_idx, uint32_t nactive,
                                      const uint64_t *dep_bits,
                                      const uint64_t *sol_block, uint64_t col_mask) {
    const hpcsf_value *n = &ctx->n;
    const uint32_t fb_size = ctx->fb_size;

    uint32_t *exp_sum = (uint32_t *)calloc(fb_size, sizeof(uint32_t));
    if (!exp_sum) return false;

    hpcsf_value X, Y;
    hpcsf_set_u64(&X, 1);
    hpcsf_set_u64(&Y, 1);
    int neg_count = 0;
    uint32_t used = 0;

    for (uint32_t i = 0; i < nactive; i++) {
        bool selected = dep_bits
            ? (((dep_bits[i >> 6] >> (i & 63)) & 1ULL) != 0)
            : ((sol_block[i] & col_mask) != 0);
        if (!selected) continue;
        used++;
        const FullRel *fr = &rels[active_idx[i]];
        hpcsf_mulmod(&X, &X, &fr->x_mod_n, n);
        if (fr->neg) neg_count++;
        for (uint32_t j = 0; j < fr->n_pairs; j++) {
            exp_sum[fr->pairs[j].fb_idx] += fr->pairs[j].exp;
        }
        for (uint32_t j = 0; j < fr->n_lps; j++) {
            hpcsf_value lp_bg;
            hpcsf_set_u64(&lp_bg, fr->lps[j]);
            hpcsf_mulmod(&Y, &Y, &lp_bg, n);
        }
    }

    if (used == 0 || (neg_count & 1)) {
        free(exp_sum);
        return false;
    }

    for (uint32_t i = 0; i < fb_size; i++) {
        uint32_t e = exp_sum[i];
        if (e == 0) continue;
        if (e & 1u) { free(exp_sum); return false; }
        hpcsf_value p_bg, pe;
        hpcsf_set_u64(&p_bg, ctx->fb[i].p);
        hpcsf_powmod_u64(&pe, &p_bg, (uint64_t)(e >> 1), n);
        hpcsf_mulmod(&Y, &Y, &pe, n);
    }
    free(exp_sum);

    hpcsf_value diff, sum, g;
    if (hpcsf_cmp(&X, &Y) >= 0) hpcsf_sub(&diff, &X, &Y);
    else hpcsf_sub(&diff, &Y, &X);
    hpcsf_gcd(&g, &diff, n);
    if (hpcsf_cmp_u64(&g, 1) > 0 && hpcsf_cmp(&g, n) < 0) {
        hpcsf_copy(factor, &g);
        return true;
    }

    hpcsf_add(&sum, &X, &Y);
    hpcsf_gcd(&g, &sum, n);
    if (hpcsf_cmp_u64(&g, 1) > 0 && hpcsf_cmp(&g, n) < 0) {
        hpcsf_copy(factor, &g);
        return true;
    }
    return false;
}

/* --------------------------------------------------------------------------
 * Public SIQS entry point
 * -------------------------------------------------------------------------- */
bool hpcsf_factor_siqs(hpcsf_value *factor, const hpcsf_value *n, const hpcsf_prime_table *pt,
                       const hpcsf_siqs_params *params, hpcsf_siqs_stats *stats_out) {
    if (stats_out) memset(stats_out, 0, sizeof(*stats_out));
    if (hpcsf_is_even(n)) { hpcsf_set_u64(factor, 2); return true; }

    hpcsf_value root;
    if (hpcsf_is_square(&root, n) && hpcsf_cmp_u64(&root, 1) > 0) {
        hpcsf_copy(factor, &root);
        return true;
    }

    double t_start = hpcsf_now_sec();
    SiqsCtx ctx;
    memset(&ctx, 0, sizeof(ctx));
    hpcsf_copy(&ctx.n, n);
    ctx.k = _hpcsf_choose_multiplier(n, pt);
    hpcsf_mul_u64(&ctx.kn, n, ctx.k);

    int bits = hpcsf_bitlen(&ctx.kn);
    uint32_t fb_bound, lp_mult, small_skip;
    double fudge;
    _hpcsf_tune_siqs_params(bits, &fb_bound, &ctx.sieve_half, &ctx.s, &lp_mult, &fudge, &small_skip);
    if (fb_bound > pt->limit) fb_bound = pt->limit;

    /* Overflow-safe adaptive log scaling: guarantees max smooth sum < 200 < 255 */
    double log2_kn = (double)bits;
    double est_q_log2 = log2((double)ctx.sieve_half) + 0.5 * (log2_kn - 1.0);
    double scale = 185.0 / est_q_log2;
    if (scale > 2.5) scale = 2.5;
    if (scale < 0.75) scale = 0.75;
    ctx.log_scale = scale;

    ctx.fb = (FbEntry *)malloc((pt->count + 1) * sizeof(FbEntry));
    if (!ctx.fb) return false;

    uint32_t fb_len = 0;
    ctx.fb[fb_len].p = 2;
    ctx.fb[fb_len].root = 1;
    ctx.fb[fb_len].logp = (uint8_t)floor(log2(2.0) * ctx.log_scale + 0.5);
    ctx.fb[fb_len].recip = 0;
    fb_len++;

    double skip_bias = 0.0;
    if (small_skip > 0) skip_bias += 1.0; /* expected contribution of prime 2 */

    for (size_t i = 1; i < pt->count; i++) {
        uint32_t p = pt->primes[i];
        if (p > fb_bound) break;
        uint64_t rmod = hpcsf_mod_u64(&ctx.kn, p);
        if (rmod == 0) {
            if (hpcsf_mod_u64(n, p) == 0 && hpcsf_cmp_u64(n, p) > 0) {
                free(ctx.fb);
                hpcsf_set_u64(factor, p);
                return true;
            }
            ctx.fb[fb_len].p = p;
            ctx.fb[fb_len].root = 0;
            ctx.fb[fb_len].logp = (uint8_t)floor(log2((double)p) * ctx.log_scale + 0.5);
            ctx.fb[fb_len].recip = UINT64_MAX / (uint64_t)p + 1ULL;
            if (p < small_skip) skip_bias += log2((double)p) / (double)p;
            fb_len++;
            continue;
        }
        if (hpcsf_u64_legendre(rmod, p) == 1) {
            uint64_t r = hpcsf_u64_tonelli_shanks(rmod, p);
            ctx.fb[fb_len].p = p;
            ctx.fb[fb_len].root = (uint32_t)r;
            ctx.fb[fb_len].logp = (uint8_t)floor(log2((double)p) * ctx.log_scale + 0.5);
            ctx.fb[fb_len].recip = UINT64_MAX / (uint64_t)p + 1ULL;
            if (p < small_skip) skip_bias += (2.0 * log2((double)p)) / (double)p;
            fb_len++;
        }
    }
    ctx.fb_size = fb_len;
    ctx.max_fb_p = ctx.fb[fb_len - 1].p;

    ctx.sieve_start = 1;
    while (ctx.sieve_start < fb_len && ctx.fb[ctx.sieve_start].p < small_skip) {
        ctx.sieve_start++;
    }
    if (ctx.sieve_start >= fb_len) ctx.sieve_start = 1;

    ctx.split_idx = ctx.sieve_start;
    while (ctx.split_idx < fb_len && ctx.fb[ctx.split_idx].p < SIQS_BLK_SZ) {
        ctx.split_idx++;
    }

    /* Target 'a' prime size: q_target = (sqrt(2*kN) / M)^(1/s) */
    double log2_a = 0.5 * (log2_kn + 1.0) - log2((double)ctx.sieve_half);
    if (log2_a < (double)ctx.s * 3.0 && ctx.s > 3) ctx.s = 3;
    double q_target = pow(2.0, log2_a / (double)ctx.s);
    double q_lo = q_target * 0.5;
    double q_hi = q_target * 2.0;
    if (q_lo < 11.0) q_lo = 11.0;

    ctx.a_min_idx = 1;
    ctx.a_max_idx = fb_len;
    for (uint32_t i = 1; i < fb_len; i++) {
        if (ctx.fb[i].p >= (uint32_t)q_lo) { ctx.a_min_idx = i; break; }
    }
    for (uint32_t i = ctx.a_min_idx; i < fb_len; i++) {
        if (ctx.fb[i].p > (uint32_t)q_hi) { ctx.a_max_idx = i; break; }
    }
    if (ctx.a_max_idx - ctx.a_min_idx < ctx.s * 4 + 8) {
        if (fb_len > ctx.s * 4 + 12) {
            ctx.a_min_idx = (ctx.a_min_idx > ctx.s * 2) ? (ctx.a_min_idx - ctx.s * 2) : 1;
            ctx.a_max_idx = (ctx.a_min_idx + ctx.s * 4 + 12 < fb_len) ? (ctx.a_min_idx + ctx.s * 4 + 12) : fb_len;
        } else {
            ctx.a_min_idx = 1;
            ctx.a_max_idx = fb_len;
        }
    }

    uint64_t lpb = (uint64_t)ctx.max_fb_p * (uint64_t)lp_mult;
    if (lpb > (uint64_t)ctx.max_fb_p * (uint64_t)ctx.max_fb_p / 2ULL) {
        lpb = (uint64_t)ctx.max_fb_p * 50ULL;
    }
    if (lpb > 0x7FFFFFFFULL) lpb = 0x7FFFFFFFULL;
    ctx.lp_bound = lpb;

    double lp_log2 = log2((double)ctx.lp_bound);
    double thr_f = (est_q_log2 - lp_log2 - skip_bias - fudge) * ctx.log_scale;
    if (thr_f < 10.0) thr_f = 10.0;
    if (thr_f > 220.0) thr_f = 220.0;
    ctx.thresh = (uint8_t)thr_f;

    ctx.target_rels = fb_len + 32;

    if (params && params->verbose) {
        printf("[SIQS] k=%u, bits(kN)=%d, FB=%u (B=%u, skip<%u, bkt>=%u), M=%u, s=%u, scale=%.2f, thresh=%u, LP=%llu, target=%u\n",
               ctx.k, bits, fb_len, ctx.max_fb_p, small_skip, SIQS_BLK_SZ,
               ctx.sieve_half, ctx.s, ctx.log_scale, (unsigned)ctx.thresh,
               (unsigned long long)ctx.lp_bound, ctx.target_rels);
    }

    /* Scale hash table size with factor base */
    uint32_t nbuckets = 1u << 18;
    while (nbuckets < fb_len * 32u && nbuckets < (1u << 21)) nbuckets <<= 1;

    SiqsCollector col;
    memset(&col, 0, sizeof(col));
    col.ctx = &ctx;
    InitializeCriticalSection(&col.lock);
    col.lp_buckets = (uint64_t *)malloc((size_t)nbuckets * sizeof(uint64_t));
    if (!col.lp_buckets) {
        DeleteCriticalSection(&col.lock);
        free(ctx.fb);
        return false;
    }
    for (uint32_t i = 0; i < nbuckets; i++) col.lp_buckets[i] = UINT64_MAX;
    col.lp_bucket_mask = nbuckets - 1u;
    col.deadline_sec = (params && params->timeout_sec > 0.0) ? (hpcsf_now_sec() + params->timeout_sec) : 0.0;

    int nthreads = (params && params->num_threads > 0) ? params->num_threads : 1;
    if (nthreads > 32) nthreads = 32;

    if (nthreads == 1) {
        _hpcsf_siqs_worker(&col);
    } else {
        HANDLE threads[32];
        for (int i = 0; i < nthreads; i++) {
            threads[i] = CreateThread(NULL, 0, _hpcsf_siqs_worker, &col, 0, NULL);
        }
        WaitForMultipleObjects((DWORD)nthreads, threads, TRUE, INFINITE);
        for (int i = 0; i < nthreads; i++) CloseHandle(threads[i]);
    }

    double t_sieve_end = hpcsf_now_sec();
    if (stats_out) {
        stats_out->multiplier_k = ctx.k;
        stats_out->fb_size = fb_len;
        stats_out->sieve_half = ctx.sieve_half;
        stats_out->full_rels = col.num_full;
        stats_out->partial_rels = col.num_part;
        stats_out->poly_a_count = (uint32_t)col.poly_a_count;
        stats_out->sieve_sec = t_sieve_end - t_start;
    }

    if (params && params->verbose) {
        printf("[SIQS] Sieve done in %.3fs: %u full (%ld pure + %ld paired), %u partial, %ld poly-a, %ld cand-hits\n",
               t_sieve_end - t_start, col.num_full, (long)col.pure_full_count, (long)col.paired_full_count,
               col.num_part, (long)col.poly_a_count, (long)col.cand_hits);
        printf("[SIQS] Thread-sum profile: setup=%.2fs switch=%.2fs sieve+scan=%.2fs check(hits)=%.2fs\n",
               (double)col.t_setup_us / 1e6, (double)col.t_switch_us / 1e6,
               (double)col.t_sieve_us / 1e6, (double)col.t_check_us / 1e6);
    }

    bool found = false;
    if (col.num_full > fb_len + 1) {
        double t_la = hpcsf_now_sec();
        uint32_t total_rows = col.num_full;
        uint32_t total_cols = fb_len + 1; /* col 0 = sign bit */

        /* Iterative singleton / empty column filtering */
        uint8_t *row_alive = (uint8_t *)malloc(total_rows);
        uint32_t *col_wt = (uint32_t *)calloc(total_cols, sizeof(uint32_t));
        uint32_t *active_idx = (uint32_t *)malloc((size_t)total_rows * sizeof(uint32_t));
        uint32_t *col_remap = (uint32_t *)malloc((size_t)total_cols * sizeof(uint32_t));
        uint32_t nactive = total_rows;
        uint32_t ncols_eff = total_cols;

        if (row_alive && col_wt && active_idx && col_remap) {
            memset(row_alive, 1, total_rows);
            for (int pass = 0; pass < 8; pass++) {
                memset(col_wt, 0, (size_t)total_cols * sizeof(uint32_t));
                for (uint32_t r = 0; r < total_rows; r++) {
                    if (!row_alive[r]) continue;
                    const FullRel *fr = &col.full_rels[r];
                    if (fr->neg) col_wt[0]++;
                    for (uint32_t j = 0; j < fr->n_pairs; j++) {
                        if (fr->pairs[j].exp & 1u) col_wt[fr->pairs[j].fb_idx + 1u]++;
                    }
                }
                uint32_t dropped = 0;
                for (uint32_t r = 0; r < total_rows; r++) {
                    if (!row_alive[r]) continue;
                    const FullRel *fr = &col.full_rels[r];
                    bool sing = (fr->neg && col_wt[0] == 1);
                    for (uint32_t j = 0; !sing && j < fr->n_pairs; j++) {
                        if ((fr->pairs[j].exp & 1u) && col_wt[fr->pairs[j].fb_idx + 1u] == 1) {
                            sing = true;
                        }
                    }
                    if (sing) {
                        row_alive[r] = 0;
                        dropped++;
                    }
                }
                if (dropped == 0) break;
            }

            /* Recompute active row & non-empty column maps */
            memset(col_wt, 0, (size_t)total_cols * sizeof(uint32_t));
            nactive = 0;
            for (uint32_t r = 0; r < total_rows; r++) {
                if (!row_alive[r]) continue;
                active_idx[nactive++] = r;
                const FullRel *fr = &col.full_rels[r];
                if (fr->neg) col_wt[0]++;
                for (uint32_t j = 0; j < fr->n_pairs; j++) {
                    if (fr->pairs[j].exp & 1u) col_wt[fr->pairs[j].fb_idx + 1u]++;
                }
            }
            ncols_eff = 0;
            for (uint32_t c = 0; c < total_cols; c++) {
                if (col_wt[c] > 0) col_remap[c] = ncols_eff++;
                else col_remap[c] = UINT32_MAX;
            }
            if (params && params->verbose) {
                printf("[LA] Singleton filter: %ux%u -> %ux%u\n", total_rows, total_cols, nactive, ncols_eff);
            }

            /* Path A: Sparse 64-wide Montgomery Block Lanczos for large matrices */
            if (nactive > SIQS_DENSE_LIMIT && nactive > ncols_eff) {
                size_t nnz = 0;
                for (uint32_t i = 0; i < nactive; i++) {
                    const FullRel *fr = &col.full_rels[active_idx[i]];
                    if (fr->neg && col_remap[0] != UINT32_MAX) nnz++;
                    for (uint32_t j = 0; j < fr->n_pairs; j++) {
                        if ((fr->pairs[j].exp & 1u) && col_remap[fr->pairs[j].fb_idx + 1u] != UINT32_MAX) nnz++;
                    }
                }
                SparseMat sm;
                sm.nrows = nactive;
                sm.ncols = ncols_eff;
                sm.col_off = (uint32_t *)malloc((size_t)(nactive + 1) * sizeof(uint32_t));
                sm.col_idx = (uint32_t *)malloc((nnz ? nnz : 1) * sizeof(uint32_t));
                if (sm.col_off && sm.col_idx) {
                    size_t pos = 0;
                    for (uint32_t i = 0; i < nactive; i++) {
                        sm.col_off[i] = (uint32_t)pos;
                        const FullRel *fr = &col.full_rels[active_idx[i]];
                        if (fr->neg && col_remap[0] != UINT32_MAX) sm.col_idx[pos++] = col_remap[0];
                        for (uint32_t j = 0; j < fr->n_pairs; j++) {
                            if (fr->pairs[j].exp & 1u) {
                                uint32_t mc = col_remap[fr->pairs[j].fb_idx + 1u];
                                if (mc != UINT32_MAX) sm.col_idx[pos++] = mc;
                            }
                        }
                    }
                    sm.col_off[nactive] = (uint32_t)pos;

                    uint64_t valid = 0;
                    uint64_t *sol = _hpcsf_block_lanczos(&sm, &valid, params && params->verbose);
                    if (sol && valid) {
                        while (valid) {
                            unsigned long bit;
                            _BitScanForward64(&bit, valid);
                            valid &= valid - 1ULL;
                            if (_hpcsf_try_dependency_map(factor, &ctx, col.full_rels,
                                                          active_idx, nactive,
                                                          NULL, sol, 1ULL << bit)) {
                                found = true;
                                break;
                            }
                        }
                    }
                    free(sol);
                }
                _hpcsf_spmat_free(&sm);
            }

            /* Path B: Dense AVX2 bit-packed Gaussian elimination (small matrices or BL fallback) */
            if (!found && nactive > ncols_eff) {
                size_t mat_words = (ncols_eff + 63u) / 64u;
                size_t hist_words = (nactive + 63u) / 64u;
                uint64_t *mat = (uint64_t *)calloc((size_t)nactive * mat_words, sizeof(uint64_t));
                uint64_t *hist = (uint64_t *)calloc((size_t)nactive * hist_words, sizeof(uint64_t));
                uint8_t *is_pivot = (uint8_t *)calloc(nactive, 1);

                if (mat && hist && is_pivot) {
                    for (uint32_t i = 0; i < nactive; i++) {
                        uint64_t *row = mat + (size_t)i * mat_words;
                        uint64_t *hrow = hist + (size_t)i * hist_words;
                        hrow[i >> 6] |= (1ULL << (i & 63));
                        const FullRel *fr = &col.full_rels[active_idx[i]];
                        if (fr->neg && col_remap[0] != UINT32_MAX) {
                            uint32_t c = col_remap[0];
                            row[c >> 6] ^= (1ULL << (c & 63));
                        }
                        for (uint32_t j = 0; j < fr->n_pairs; j++) {
                            if (fr->pairs[j].exp & 1u) {
                                uint32_t c = col_remap[fr->pairs[j].fb_idx + 1u];
                                if (c != UINT32_MAX) row[c >> 6] ^= (1ULL << (c & 63));
                            }
                        }
                    }

                    for (uint32_t c = 0; c < ncols_eff; c++) {
                        size_t w = c >> 6;
                        uint64_t bit = 1ULL << (c & 63);
                        uint32_t piv = UINT32_MAX;
                        for (uint32_t r = 0; r < nactive; r++) {
                            if (!is_pivot[r] && (mat[(size_t)r * mat_words + w] & bit)) {
                                piv = r;
                                break;
                            }
                        }
                        if (piv == UINT32_MAX) continue;
                        is_pivot[piv] = 1;
                        uint64_t *prow = mat + (size_t)piv * mat_words;
                        uint64_t *phrow = hist + (size_t)piv * hist_words;
                        for (uint32_t r = 0; r < nactive; r++) {
                            if (r == piv) continue;
                            uint64_t *row = mat + (size_t)r * mat_words;
                            if (row[w] & bit) {
                                _hpcsf_xor_rows(row, prow, mat_words);
                                _hpcsf_xor_rows(hist + (size_t)r * hist_words, phrow, hist_words);
                            }
                        }
                    }

                    for (uint32_t r = 0; r < nactive; r++) {
                        if (is_pivot[r]) continue;
                        if (_hpcsf_try_dependency_map(factor, &ctx, col.full_rels,
                                                      active_idx, nactive,
                                                      hist + (size_t)r * hist_words, NULL, 0)) {
                            found = true;
                            break;
                        }
                    }
                }
                free(is_pivot);
                free(hist);
                free(mat);
            }
        }

        free(col_remap);
        free(active_idx);
        free(col_wt);
        free(row_alive);

        double t_la_end = hpcsf_now_sec();
        if (stats_out) stats_out->linalg_sec = t_la_end - t_la;
        if (params && params->verbose) {
            printf("[SIQS] GF(2) linear algebra + sqrt done in %.3fs (found=%s)\n",
                   t_la_end - t_la, found ? "yes" : "no");
        }
    }

    for (uint32_t i = 0; i < col.num_full; i++) {
        free(col.full_rels[i].pairs);
        free(col.full_rels[i].lps);
    }
    free(col.full_rels);
    for (uint32_t i = 0; i < col.num_part; i++) free(col.partials[i].pairs);
    free(col.partials);
    free(col.lp_buckets);
    DeleteCriticalSection(&col.lock);
    free(ctx.fb);
    return found;
}
