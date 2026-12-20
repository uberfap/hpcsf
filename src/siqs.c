#include "siqs.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <immintrin.h>
#include <windows.h>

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

/* --------------------------------------------------------------------------
 * Factor base & relation structures
 * -------------------------------------------------------------------------- */
typedef struct {
    uint32_t p;
    uint32_t root;     /* sqrt(kN) mod p */
    uint8_t  logp;     /* round(log2(p) * scale) */
} FbEntry;

typedef struct {
    uint32_t fb_idx;
    uint16_t exp;
} ExpPair;

/* A stored full relation:
 *   x_val^2 === (-1)^neg * prod(fb[i]^exp_i) * prod(lps)  (mod N)
 * For a combined partial relation, we store its combined x_val mod N, combined exponents,
 * and the list of paired large primes (usually 1, meaning L^2). */
typedef struct {
    hpcsf_value x_mod_n;
    bool neg;
    uint32_t n_pairs;
    ExpPair *pairs;
    uint32_t n_lps;    /* each large prime in lps[] contributes +2 to exponent (i.e. *L to Y) */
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
    uint32_t fb_size;       /* index 0 is prime 2 if included; actual odd primes start at 1 */
    uint32_t sieve_start;   /* index of first prime large enough to sieve */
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
    double deadline_sec;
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
 * Auto-tuned SIQS parameters based on decimal digits of kN
 * -------------------------------------------------------------------------- */
static void _hpcsf_tune_siqs_params(int bits, uint32_t *fb_bound, uint32_t *sieve_half,
                             uint32_t *s_out, uint32_t *lp_mult, double *fudge) {
    /* Approximate decimal digits = bits * 0.30103 */
    double d = bits * 0.30103;
    if (d < 20) {
        *fb_bound = 300;   *sieve_half = 8192;   *s_out = 3; *lp_mult = 20; *fudge = 1.4;
    } else if (d < 26) {
        *fb_bound = 700;   *sieve_half = 16384;  *s_out = 3; *lp_mult = 30; *fudge = 1.6;
    } else if (d < 32) {
        *fb_bound = 1500;  *sieve_half = 24576;  *s_out = 4; *lp_mult = 40; *fudge = 1.8;
    } else if (d < 38) {
        *fb_bound = 3000;  *sieve_half = 32768;  *s_out = 5; *lp_mult = 50; *fudge = 2.0;
    } else if (d < 44) {
        *fb_bound = 6000;  *sieve_half = 49152;  *s_out = 6; *lp_mult = 60; *fudge = 2.2;
    } else if (d < 50) {
        *fb_bound = 12000; *sieve_half = 65536;  *s_out = 7; *lp_mult = 80; *fudge = 2.3;
    } else if (d < 56) {
        *fb_bound = 24000; *sieve_half = 98304;  *s_out = 7; *lp_mult = 90; *fudge = 2.5;
    } else if (d < 62) {
        *fb_bound = 45000; *sieve_half = 131072; *s_out = 8; *lp_mult = 100; *fudge = 2.6;
    } else if (d < 70) {
        *fb_bound = 80000; *sieve_half = 196608; *s_out = 9; *lp_mult = 120; *fudge = 2.7;
    } else {
        *fb_bound = 140000; *sieve_half = 262144; *s_out = 10; *lp_mult = 150; *fudge = 2.8;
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
            _hpcsf_add_full_rel_locked(col, x_mod_n, neg, pairs, npairs, 1);
        } else {
            /* Single large prime lookup / pairing */
            uint32_t bkt = (uint32_t)(_hpcsf_hash_u64(lp) & col->lp_bucket_mask);
            uint64_t idx = col->lp_buckets[bkt];
            bool paired = false;
            while (idx != UINT64_MAX) {
                PartialRel *pr = &col->partials[idx];
                if (pr->lp == lp) {
                    hpcsf_value combined_x;
                    hpcsf_mulmod(&combined_x, &pr->x_mod_n, x_mod_n, &col->ctx->n);
                    /* Skip trivial duplicate relations (same X mod N) */
                    if (hpcsf_cmp(&pr->x_mod_n, x_mod_n) != 0) {
                        uint32_t max_p = pr->n_pairs + npairs;
                        ExpPair *merged = (ExpPair *)malloc((size_t)(max_p + 1) * sizeof(ExpPair));
                        if (merged) {
                            uint32_t mn = _hpcsf_merge_exps(merged, pr->pairs, pr->n_pairs, pairs, npairs);
                            _hpcsf_add_full_rel_locked(col, &combined_x, (bool)(pr->neg ^ neg), merged, mn, lp);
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
 * Trial divide candidate Q(x) = a*x^2 + 2*b*x + c
 * -------------------------------------------------------------------------- */
static void _hpcsf_check_candidate(SiqsCollector *col,
                            const hpcsf_value *a, const SBig *b, const SBig *c,
                            const uint32_t *a_fb_idx, uint32_t s,
                            int64_t x) {
    const SiqsCtx *ctx = col->ctx;
    /* Compute Q(x) = a*x^2 + 2*b*x + c exactly (signed) */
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

    /* Factor out prime 2 if at fb[0] */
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

    /* Trial divide by factor base primes */
    for (uint32_t i = fb_start; i < ctx->fb_size; i++) {
        uint32_t p = ctx->fb[i].p;
        if (hpcsf_mod_u64(&rem, p) == 0) {
            uint16_t e = 0;
            do {
                hpcsf_div_u64(&rem, &rem, p);
                e++;
            } while (hpcsf_mod_u64(&rem, p) == 0);
            if (np < 510) {
                pairs[np].fb_idx = i;
                pairs[np].exp = e;
                np++;
            } else {
                return;
            }
            if (hpcsf_is_one(&rem)) break;
        }
    }

    uint64_t lp = 1;
    if (!hpcsf_is_one(&rem)) {
        if (!hpcsf_fits_u64(&rem)) return;
        uint64_t rv = hpcsf_to_u64(&rem);
        if (rv > ctx->lp_bound) return;
        lp = rv;
    }

    /* Sort pairs by fb_idx (simple insertion sort — np is tiny, ~10-40) */
    for (uint32_t i = 1; i < np; i++) {
        ExpPair key = pairs[i];
        int j = (int)i - 1;
        while (j >= 0 && pairs[j].fb_idx > key.fb_idx) {
            pairs[j + 1] = pairs[j];
            j--;
        }
        pairs[j + 1] = key;
    }
    /* Coalesce duplicate fb_idx (in case a prime q_j also divided Q(x)!) */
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
}

/* --------------------------------------------------------------------------
 * Worker thread: generate 'a' polynomials, Gray-code switch 'b', AVX2 sieve
 * -------------------------------------------------------------------------- */
static DWORD WINAPI _hpcsf_siqs_worker(LPVOID arg) {
    SiqsCollector *col = (SiqsCollector *)arg;
    const SiqsCtx *ctx = col->ctx;
    const uint32_t fb_size = ctx->fb_size;
    const uint32_t M = ctx->sieve_half;
    const uint32_t sieve_len = 2 * M;
    const uint32_t s = ctx->s;

    LONG my_id = InterlockedIncrement(&col->next_seed);
    hpcsf_rng rng;
    hpcsf_rng_seed(&rng, 0xA0761D6478BD642FULL ^ ((uint64_t)my_id * 0xE7037ED1A0B428DBULL) ^ ctx->n.d[0]);

    uint8_t *sieve = (uint8_t *)_aligned_malloc(sieve_len, 32);
    uint8_t *is_a_prime = (uint8_t *)calloc(fb_size, 1);
    uint32_t *soln1 = (uint32_t *)malloc(fb_size * sizeof(uint32_t));
    uint32_t *soln2 = (uint32_t *)malloc(fb_size * sizeof(uint32_t));
    uint32_t *ainv  = (uint32_t *)malloc(fb_size * sizeof(uint32_t));
    uint32_t **Bainv2 = (uint32_t **)calloc(s, sizeof(uint32_t *));
    uint32_t *a_fb_idx = (uint32_t *)malloc(s * sizeof(uint32_t));
    hpcsf_value *B_vec = (hpcsf_value *)malloc(s * sizeof(hpcsf_value));

    if (!sieve || !is_a_prime || !soln1 || !soln2 || !ainv || !Bainv2 || !a_fb_idx || !B_vec) {
        goto cleanup;
    }
    for (uint32_t j = 0; j < s; j++) {
        Bainv2[j] = (uint32_t *)malloc(fb_size * sizeof(uint32_t));
        if (!Bainv2[j]) goto cleanup;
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
            hpcsf_mul_u64(&B_vec[j], &aq, gamma);
            _hpcsf_sbig_add_value(&b, &b, &B_vec[j], false);
        }
        if (!ok_a) continue;

        /* Precompute ainv[i], soln1[i], soln2[i], and Bainv2[j][i] */
        for (uint32_t i = ctx->sieve_start; i < fb_size; i++) {
            if (is_a_prime[i]) {
                ainv[i] = 0;
                soln1[i] = 0;
                soln2[i] = 0;
                continue;
            }
            uint32_t p = ctx->fb[i].p;
            uint32_t t = ctx->fb[i].root;
            uint64_t am = hpcsf_mod_u64(&a, p);
            uint64_t ai = hpcsf_u64_modinv(am, p);
            ainv[i] = (uint32_t)ai;

            uint64_t bm = hpcsf_mod_u64(&b.abs, p);
            if (b.neg && bm != 0) bm = p - bm;

            uint64_t d1 = (t >= bm) ? (t - bm) : (t + p - bm);
            uint64_t nt = (t == 0) ? 0 : (p - t);
            uint64_t d2 = (nt >= bm) ? (nt - bm) : (nt + p - bm);

            uint64_t r1 = hpcsf_u64_mulmod(d1, ai, p);
            uint64_t r2 = hpcsf_u64_mulmod(d2, ai, p);
            uint64_t Mm = M % p;
            soln1[i] = (uint32_t)((r1 + Mm) % p);
            soln2[i] = (uint32_t)((r2 + Mm) % p);

            for (uint32_t j = 0; j < s - 1; j++) {
                uint64_t bjm = hpcsf_mod_u64(&B_vec[j], p);
                uint64_t b2m = (bjm * 2ULL) % p;
                Bainv2[j][i] = (uint32_t)hpcsf_u64_mulmod(b2m, ai, p);
            }
        }

        InterlockedIncrement(&col->poly_a_count);

        /* Iterate through all 2^(s-1) polynomials using Gray code */
        for (uint32_t poly_i = 0; poly_i < num_b_polys; poly_i++) {
            if (InterlockedCompareExchange(&col->stop, 0, 0)) break;

            if (poly_i > 0) {
                unsigned long v;
                _BitScanForward(&v, poly_i);
                if (v >= s - 1) break;
                bool add_pos = (((poly_i >> (v + 1)) & 1u) != 0);

                hpcsf_value twoB;
                hpcsf_shl(&twoB, &B_vec[v], 1);
                _hpcsf_sbig_add_value(&b, &b, &twoB, !add_pos);

                const uint32_t *delta = Bainv2[v];
                if (add_pos) {
                    /* b increased by +2*B_v => roots decrease by delta */
                    for (uint32_t i = ctx->sieve_start; i < fb_size; i++) {
                        if (is_a_prime[i]) continue;
                        uint32_t p = ctx->fb[i].p;
                        uint32_t dv = delta[i];
                        uint32_t s1 = soln1[i];
                        uint32_t s2 = soln2[i];
                        soln1[i] = (s1 >= dv) ? (s1 - dv) : (s1 + p - dv);
                        soln2[i] = (s2 >= dv) ? (s2 - dv) : (s2 + p - dv);
                    }
                } else {
                    /* b decreased by -2*B_v => roots increase by delta */
                    for (uint32_t i = ctx->sieve_start; i < fb_size; i++) {
                        if (is_a_prime[i]) continue;
                        uint32_t p = ctx->fb[i].p;
                        uint32_t dv = delta[i];
                        uint32_t s1 = soln1[i] + dv;
                        uint32_t s2 = soln2[i] + dv;
                        soln1[i] = (s1 >= p) ? (s1 - p) : s1;
                        soln2[i] = (s2 >= p) ? (s2 - p) : s2;
                    }
                }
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

            /* Clear sieve buffer */
            memset(sieve, 0, sieve_len);

            /* Log sieve */
            for (uint32_t i = ctx->sieve_start; i < fb_size; i++) {
                if (is_a_prime[i]) continue;
                uint32_t p = ctx->fb[i].p;
                uint8_t lp = ctx->fb[i].logp;
                uint32_t r1 = soln1[i];
                uint32_t r2 = soln2[i];
                if (r1 == r2) {
                    for (uint32_t pos = r1; pos < sieve_len; pos += p) {
                        sieve[pos] = (uint8_t)(sieve[pos] + lp);
                    }
                } else {
                    for (uint32_t pos = r1; pos < sieve_len; pos += p) {
                        sieve[pos] = (uint8_t)(sieve[pos] + lp);
                    }
                    for (uint32_t pos = r2; pos < sieve_len; pos += p) {
                        sieve[pos] = (uint8_t)(sieve[pos] + lp);
                    }
                }
            }

            /* AVX2 unsigned >= threshold scan (32 slots per iteration) */
            for (uint32_t pos = 0; pos < sieve_len; pos += 32) {
                __m256i v = _mm256_load_si256((const __m256i *)(sieve + pos));
                __m256i d = _mm256_subs_epu8(vthresh, v);
                __m256i eq = _mm256_cmpeq_epi8(d, vzero);
                uint32_t mask = (uint32_t)_mm256_movemask_epi8(eq);
                while (mask) {
                    unsigned long bit;
                    _BitScanForward(&bit, mask);
                    mask &= mask - 1u;
                    int64_t x = (int64_t)(pos + bit) - (int64_t)M;
                    _hpcsf_check_candidate(col, &a, &b, &c, a_fb_idx, s, x);
                }
            }
        }
    }

cleanup:
    if (Bainv2) {
        for (uint32_t j = 0; j < s; j++) free(Bainv2[j]);
        free(Bainv2);
    }
    free(B_vec);
    free(a_fb_idx);
    free(ainv);
    free(soln2);
    free(soln1);
    free(is_a_prime);
    _aligned_free(sieve);
    return 0;
}

/* --------------------------------------------------------------------------
 * AVX2 bit-packed GF(2) XOR helper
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
 * Extract factor from a single GF(2) nullspace dependency vector
 * -------------------------------------------------------------------------- */
static bool _hpcsf_try_dependency(hpcsf_value *factor, const SiqsCtx *ctx,
                           const FullRel *rels, uint32_t num_rels,
                           const uint64_t *dep_bits) {
    const hpcsf_value *n = &ctx->n;
    const uint32_t fb_size = ctx->fb_size;

    uint32_t *exp_sum = (uint32_t *)calloc(fb_size, sizeof(uint32_t));
    if (!exp_sum) return false;

    hpcsf_value X, Y;
    hpcsf_set_u64(&X, 1);
    hpcsf_set_u64(&Y, 1);
    int neg_count = 0;
    uint32_t used = 0;

    for (uint32_t r = 0; r < num_rels; r++) {
        if (!((dep_bits[r >> 6] >> (r & 63)) & 1ULL)) continue;
        used++;
        const FullRel *fr = &rels[r];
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

    /* Check perfect square first */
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
    uint32_t fb_bound, lp_mult;
    double fudge;
    _hpcsf_tune_siqs_params(bits, &fb_bound, &ctx.sieve_half, &ctx.s, &lp_mult, &fudge);
    if (fb_bound > pt->limit) fb_bound = pt->limit;

    /* Build factor base: primes p <= fb_bound where (kN | p) >= 0 */
    ctx.log_scale = 2.0;
    ctx.fb = (FbEntry *)malloc((pt->count + 1) * sizeof(FbEntry));
    if (!ctx.fb) return false;

    uint32_t fb_len = 0;
    /* Prime 2 */
    ctx.fb[fb_len].p = 2;
    ctx.fb[fb_len].root = 1;
    ctx.fb[fb_len].logp = (uint8_t)floor(log2(2.0) * ctx.log_scale + 0.5);
    fb_len++;

    for (size_t i = 1; i < pt->count; i++) {
        uint32_t p = pt->primes[i];
        if (p > fb_bound) break;
        uint64_t rmod = hpcsf_mod_u64(&ctx.kn, p);
        if (rmod == 0) {
            /* Direct factor check (if p divides N, return immediately!) */
            if (hpcsf_mod_u64(n, p) == 0 && hpcsf_cmp_u64(n, p) > 0) {
                free(ctx.fb);
                hpcsf_set_u64(factor, p);
                return true;
            }
            ctx.fb[fb_len].p = p;
            ctx.fb[fb_len].root = 0;
            ctx.fb[fb_len].logp = (uint8_t)floor(log2((double)p) * ctx.log_scale + 0.5);
            fb_len++;
            continue;
        }
        if (hpcsf_u64_legendre(rmod, p) == 1) {
            uint64_t r = hpcsf_u64_tonelli_shanks(rmod, p);
            ctx.fb[fb_len].p = p;
            ctx.fb[fb_len].root = (uint32_t)r;
            ctx.fb[fb_len].logp = (uint8_t)floor(log2((double)p) * ctx.log_scale + 0.5);
            fb_len++;
        }
    }
    ctx.fb_size = fb_len;
    ctx.max_fb_p = ctx.fb[fb_len - 1].p;
    ctx.sieve_start = (fb_len > 20) ? 1 : 1; /* skip prime 2; sieve all odd FB primes */

    /* Compute target 'a' prime size: q_target = (sqrt(2*kN) / M)^(1/s) */
    double log2_kn = (double)bits;
    double log2_a = 0.5 * (log2_kn + 1.0) - log2((double)ctx.sieve_half);
    if (log2_a < (double)ctx.s * 3.0) {
        if (ctx.s > 3) ctx.s = 3;
    }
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
    /* Guarantee enough primes to choose s distinct ones */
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

    /* Compute sieve log threshold: log2(M * sqrt(kN / 2)) * scale - log2(lp_bound) * scale - fudge */
    double target_log2 = log2((double)ctx.sieve_half) + 0.5 * (log2_kn - 1.0);
    double lp_log2 = log2((double)ctx.lp_bound);
    double thr_f = (target_log2 - lp_log2 - fudge) * ctx.log_scale;
    if (thr_f < 12.0) thr_f = 12.0;
    if (thr_f > 235.0) thr_f = 235.0;
    ctx.thresh = (uint8_t)thr_f;

    ctx.target_rels = fb_len + 24;

    if (params && params->verbose) {
        printf("[SIQS] k=%u, bits(kN)=%d, FB=%u (B=%u), M=%u, s=%u, LP=%llu, thresh=%u, target=%u\n",
               ctx.k, bits, fb_len, ctx.max_fb_p, ctx.sieve_half, ctx.s,
               (unsigned long long)ctx.lp_bound, (unsigned)ctx.thresh, ctx.target_rels);
    }

    /* Initialize collector */
    SiqsCollector col;
    memset(&col, 0, sizeof(col));
    col.ctx = &ctx;
    InitializeCriticalSection(&col.lock);
    uint32_t nbuckets = 1u << 18; /* 262,144 buckets */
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
        printf("[SIQS] Sieve done in %.3fs: %u full, %u partial, %ld poly-a\n",
               t_sieve_end - t_start, col.num_full, col.num_part, (long)col.poly_a_count);
    }

    bool found = false;
    if (col.num_full > fb_len + 1) {
        double t_la = hpcsf_now_sec();
        uint32_t nrows = col.num_full;
        uint32_t ncols = fb_len + 1; /* col 0 = sign bit */
        size_t mat_words = (ncols + 63u) / 64u;
        size_t hist_words = (nrows + 63u) / 64u;

        uint64_t *mat = (uint64_t *)calloc((size_t)nrows * mat_words, sizeof(uint64_t));
        uint64_t *hist = (uint64_t *)calloc((size_t)nrows * hist_words, sizeof(uint64_t));
        uint8_t *is_pivot = (uint8_t *)calloc(nrows, 1);

        if (mat && hist && is_pivot) {
            for (uint32_t r = 0; r < nrows; r++) {
                uint64_t *row = mat + (size_t)r * mat_words;
                uint64_t *hrow = hist + (size_t)r * hist_words;
                hrow[r >> 6] |= (1ULL << (r & 63));
                if (col.full_rels[r].neg) row[0] |= 1ULL;
                for (uint32_t j = 0; j < col.full_rels[r].n_pairs; j++) {
                    if (col.full_rels[r].pairs[j].exp & 1u) {
                        uint32_t c = col.full_rels[r].pairs[j].fb_idx + 1u;
                        row[c >> 6] ^= (1ULL << (c & 63));
                    }
                }
            }

            /* Gaussian elimination over GF(2) */
            for (uint32_t c = 0; c < ncols; c++) {
                size_t w = c >> 6;
                uint64_t bit = 1ULL << (c & 63);
                uint32_t piv = UINT32_MAX;
                for (uint32_t r = 0; r < nrows; r++) {
                    if (!is_pivot[r] && (mat[(size_t)r * mat_words + w] & bit)) {
                        piv = r;
                        break;
                    }
                }
                if (piv == UINT32_MAX) continue;
                is_pivot[piv] = 1;
                uint64_t *prow = mat + (size_t)piv * mat_words;
                uint64_t *phrow = hist + (size_t)piv * hist_words;
                for (uint32_t r = 0; r < nrows; r++) {
                    if (r == piv) continue;
                    uint64_t *row = mat + (size_t)r * mat_words;
                    if (row[w] & bit) {
                        _hpcsf_xor_rows(row, prow, mat_words);
                        _hpcsf_xor_rows(hist + (size_t)r * hist_words, phrow, hist_words);
                    }
                }
            }

            /* Test every non-pivot (zero) row dependency */
            for (uint32_t r = 0; r < nrows; r++) {
                if (is_pivot[r]) continue;
                if (_hpcsf_try_dependency(factor, &ctx, col.full_rels, nrows, hist + (size_t)r * hist_words)) {
                    found = true;
                    break;
                }
            }
        }

        free(is_pivot);
        free(hist);
        free(mat);

        double t_la_end = hpcsf_now_sec();
        if (stats_out) stats_out->linalg_sec = t_la_end - t_la;
        if (params && params->verbose) {
            printf("[SIQS] GF(2) linear algebra + sqrt done in %.3fs (found=%s)\n",
                   t_la_end - t_la, found ? "yes" : "no");
        }
    }

    /* Cleanup */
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
