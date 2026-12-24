#include "gnfs_sieve.h"
#include "gnfs_sqrt.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <immintrin.h>

static void _hpcsf_signed_add(hpcsf_value *m_out, bool *s_out,
                              const hpcsf_value *ma, bool sa,
                              const hpcsf_value *mb, bool sb) {
    if (sa == sb) {
        hpcsf_add(m_out, ma, mb);
        *s_out = hpcsf_is_zero(m_out) ? false : sa;
    } else {
        int c = hpcsf_cmp(ma, mb);
        if (c == 0) {
            hpcsf_zero(m_out);
            *s_out = false;
        } else if (c > 0) {
            hpcsf_sub(m_out, ma, mb);
            *s_out = sa;
        } else {
            hpcsf_sub(m_out, mb, ma);
            *s_out = sb;
        }
    }
}

void hpcsf_gnfs_rational_norm(hpcsf_value *out, bool *is_neg,
                              const hpcsf_gnfs_poly *poly,
                              int64_t a, uint32_t b) {
    hpcsf_value bm, va;
    hpcsf_mul_u64(&bm, &poly->m, (uint64_t)b);
    if (a >= 0) {
        hpcsf_set_u64(&va, (uint64_t)a);
        _hpcsf_signed_add(out, is_neg, &va, false, &bm, true);
    } else {
        hpcsf_set_u64(&va, (uint64_t)(-(a + 1)) + 1ULL);
        _hpcsf_signed_add(out, is_neg, &va, true, &bm, true);
    }
}

void hpcsf_gnfs_algebraic_norm(hpcsf_value *out,
                               const hpcsf_gnfs_poly *poly,
                               int64_t a, uint32_t b) {
    int d = poly->degree;
    uint64_t abs_a = (a >= 0) ? (uint64_t)a : ((uint64_t)(-(a + 1)) + 1ULL);
    bool a_neg = (a < 0);

    hpcsf_value b_pow[HPCSF_GNFS_MAX_DEG + 1];
    hpcsf_set_u64(&b_pow[0], 1);
    for (int i = 1; i <= d; i++) {
        hpcsf_mul_u64(&b_pow[i], &b_pow[i - 1], (uint64_t)b);
    }

    /* Evaluate sum_{i=0}^{d} coeff[i] * a^i * b^(d-i) */
    hpcsf_value sum, a_pow, term, tmp;
    hpcsf_zero(&sum);
    bool sum_neg = false;
    hpcsf_set_u64(&a_pow, 1);

    for (int i = 0; i <= d; i++) {
        if (!hpcsf_is_zero(&poly->coeff[i])) {
            bool t_neg = false;
            if (a_neg && (i & 1)) t_neg = !t_neg;

            hpcsf_mul(&tmp, &poly->coeff[i], &a_pow);
            hpcsf_mul(&term, &tmp, &b_pow[d - i]);
            _hpcsf_signed_add(&sum, &sum_neg, &sum, sum_neg, &term, t_neg);
        }
        if (i < d) {
            hpcsf_mul_u64(&a_pow, &a_pow, abs_a);
        }
    }
    hpcsf_copy(out, &sum);
}

static bool _trial_div_rfb(hpcsf_value *v, const hpcsf_gnfs_fb *fb,
                           uint32_t *idx_buf, uint32_t *out_n) {
    uint32_t n = 0;
    for (uint32_t i = 0; i < fb->rfb_len; i++) {
        uint32_t p = fb->rfb[i].p;
        if (hpcsf_mod_u64(v, p) == 0) {
            uint32_t e = 0;
            do {
                (void)hpcsf_div_u64(v, v, p);
                e++;
            } while (hpcsf_mod_u64(v, p) == 0);
            if (e & 1u) idx_buf[n++] = i;
            if (hpcsf_is_one(v)) break;
        }
    }
    *out_n = n;
    return hpcsf_is_one(v);
}

static bool _trial_div_afb(hpcsf_value *v, const hpcsf_gnfs_fb *fb,
                           const hpcsf_gnfs_poly *poly, int64_t a, uint32_t b,
                           uint32_t *idx_buf, uint32_t *out_n) {
    uint32_t n = 0;
    for (uint32_t i = 0; i < fb->afb_len; i++) {
        uint32_t p = fb->afb[i].p;
        int64_t am = a % (int64_t)p;
        if (am < 0) am += p;
        uint64_t br = hpcsf_u64_mulmod(b, fb->afb[i].r, p);
        if ((uint64_t)am != br) continue;
        /* Require a simple root for this norm-to-ideal valuation shortcut. */
        if (hpcsf_gnfs_poly_deriv_mod_u64(poly, fb->afb[i].r, p) == 0) continue;
        if (hpcsf_mod_u64(v, p) == 0) {
            uint32_t e = 0;
            do {
                (void)hpcsf_div_u64(v, v, p);
                e++;
            } while (hpcsf_mod_u64(v, p) == 0);
            if (e & 1u) idx_buf[n++] = i;
            if (hpcsf_is_one(v)) break;
        }
    }
    *out_n = n;
    return hpcsf_is_one(v);
}

/* Cache each line's root position and a reciprocal for an exact 32-bit
 * divisibility test. The multiply intentionally wraps modulo 2^64. */
typedef struct {
    uint32_t p, off;
    uint64_t recip; /* zero disables a repeated algebraic root */
} gnfs_trial_entry;

static bool _root_hit(uint32_t pos, const gnfs_trial_entry *e) {
    uint64_t delta = (uint64_t)pos + e->p - e->off;
    if (!e->recip) return false;
    if (delta > UINT32_MAX) return delta % e->p == 0;
    return delta * e->recip < e->recip;
}

static bool _trial_div_hits(hpcsf_value *v, const gnfs_trial_entry *entries,
                            uint32_t len, uint32_t pos,
                            uint32_t *idx_buf, uint32_t *out_n) {
    uint32_t n = 0;
    for (uint32_t i = 0; i < len && !hpcsf_is_one(v); i++) {
        const gnfs_trial_entry *entry = &entries[i];
        if (!_root_hit(pos, entry)) continue;
        uint32_t p = entry->p;
        if (hpcsf_mod_u64(v, p) != 0) continue;
        uint32_t e = 0;
        do {
            (void)hpcsf_div_u64(v, v, p);
            e++;
        } while (hpcsf_mod_u64(v, p) == 0);
        if (e & 1u) idx_buf[n++] = i;
    }
    *out_n = n;
    return hpcsf_is_one(v);
}

/* Both paths emit identical ascending positions. The scalar path is kept
 * for the small relation-set parity test, including the final partial block. */
static uint32_t _candidate_mask(const uint8_t *r, const uint8_t *a,
                                uint32_t count, uint8_t rt, uint8_t at, bool fast) {
    if (fast && count == 32) {
        __m256i vr = _mm256_loadu_si256((const __m256i *)r);
        __m256i va = _mm256_loadu_si256((const __m256i *)a);
        __m256i dr = _mm256_subs_epu8(_mm256_set1_epi8((char)rt), vr);
        __m256i da = _mm256_subs_epu8(_mm256_set1_epi8((char)at), va);
        return (uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(
            _mm256_or_si256(dr, da), _mm256_setzero_si256()));
    }
    uint32_t mask = 0;
    for (uint32_t j = 0; j < count; j++)
        if (r[j] >= rt && a[j] >= at) mask |= 1u << j;
    return mask;
}

static bool _compute_qc_mask(const hpcsf_gnfs_fb *fb, int64_t a, uint32_t b, uint64_t *out) {
    uint64_t mask = 0;
    for (uint32_t k = 0; k < fb->qcb_len; k++) {
        uint64_t q = fb->qcb[k].q;
        uint64_t s = fb->qcb[k].s;
        int64_t am = a % (int64_t)q;
        if (am < 0) am += (int64_t)q;
        uint64_t bs = hpcsf_u64_mulmod((uint64_t)b, s, q);
        uint64_t val = ((uint64_t)am >= bs) ? ((uint64_t)am - bs) : ((uint64_t)am + q - bs);
        if (val == 0) return false;
        if (hpcsf_u64_legendre(val, q) == -1) {
            mask |= (1ULL << k);
        }
    }
    *out = mask;
    return true;
}

static bool _rel_set_push(hpcsf_gnfs_rel_set *rs,
                          int64_t a, uint32_t b, bool r_neg, uint64_t qc_mask,
                          const uint32_t *r_idx, uint32_t r_n,
                          const uint32_t *a_idx, uint32_t a_n) {
    if (rs->len == rs->cap) {
        if (rs->cap > UINT32_MAX / 2u) return false;
        uint32_t ncap = (rs->cap == 0) ? 256u : rs->cap * 2u;
        hpcsf_gnfs_rel *np = (hpcsf_gnfs_rel *)realloc(
            rs->rels, (size_t)ncap * sizeof(*rs->rels));
        if (!np) return false;
        rs->rels = np;
        rs->cap = ncap;
    }
    hpcsf_gnfs_rel *rel = &rs->rels[rs->len];
    rel->a = a;
    rel->b = b;
    rel->r_neg = r_neg;
    rel->qc_mask = qc_mask;
    rel->rfb_n = r_n;
    rel->afb_n = a_n;
    rel->rational_lp = 0;
    rel->algebraic_lp = 0;
    rel->algebraic_lp_r = 0;
    rel->rfb_idx = (r_n > 0) ? (uint32_t *)malloc((size_t)r_n * sizeof(uint32_t)) : NULL;
    rel->afb_idx = (a_n > 0) ? (uint32_t *)malloc((size_t)a_n * sizeof(uint32_t)) : NULL;
    if ((r_n && !rel->rfb_idx) || (a_n && !rel->afb_idx)) {
        free(rel->rfb_idx); free(rel->afb_idx);
        return false;
    }
    if (r_n) memcpy(rel->rfb_idx, r_idx, (size_t)r_n * sizeof(uint32_t));
    if (a_n) memcpy(rel->afb_idx, a_idx, (size_t)a_n * sizeof(uint32_t));
    rs->len++;
    return true;
}

/* Open-addressed hash set of distinct algebraic LP ideals (p, r).
 * Key encodes (p << 32) | r; prime p >= 2 guarantees key != 0. */
typedef struct {
    uint64_t *keys;
    uint32_t cap;
    uint32_t len;
} gnfs_alp_set;

static uint64_t _alp_hash(uint64_t k) {
    k ^= k >> 33;
    k *= 0xff51afd7ed558ccdULL;
    k ^= k >> 33;
    k *= 0xc4ceb9fe1a85ec53ULL;
    k ^= k >> 33;
    return k;
}

static bool _alp_set_insert(gnfs_alp_set *s, uint32_t p, uint32_t r, bool *is_new) {
    *is_new = false;
    if (!s->cap || (uint64_t)(s->len + 1u) * 2u > (uint64_t)s->cap) {
        if (s->cap > (1u << 28)) return false;
        uint32_t ncap = s->cap ? s->cap * 2u : 1024u;
        uint64_t *nk = (uint64_t *)calloc(ncap, sizeof(uint64_t));
        if (!nk) return false;
        uint32_t nmask = ncap - 1u;
        for (uint32_t i = 0; i < s->cap; i++) {
            if (!s->keys[i]) continue;
            uint32_t slot = (uint32_t)_alp_hash(s->keys[i]) & nmask;
            while (nk[slot]) slot = (slot + 1u) & nmask;
            nk[slot] = s->keys[i];
        }
        free(s->keys);
        s->keys = nk;
        s->cap = ncap;
    }
    uint64_t key = ((uint64_t)p << 32) | (uint64_t)r;
    uint32_t mask = s->cap - 1u;
    uint32_t slot = (uint32_t)_alp_hash(key) & mask;
    while (s->keys[slot]) {
        if (s->keys[slot] == key) return true;
        slot = (slot + 1u) & mask;
    }
    s->keys[slot] = key;
    s->len++;
    *is_new = true;
    return true;
}

static uint32_t _net_rows(const hpcsf_gnfs_rel_set *rs) {
    uint64_t cols = (uint64_t)rs->lp_distinct + (uint64_t)rs->alp_distinct;
    return (uint64_t)rs->len > cols ? (uint32_t)((uint64_t)rs->len - cols) : 0u;
}

static bool _line_sieve(hpcsf_gnfs_rel_set *out,
                        const hpcsf_gnfs_poly *poly,
                        const hpcsf_gnfs_fb *fb,
                        const hpcsf_gnfs_sieve_params *params, bool fast) {
    if (!out || !poly || !fb || !params || params->sieve_a <= 0) return false;
    memset(out, 0, sizeof(*out));

    uint32_t lp_bound = params->rational_lp_bound;
    uint32_t alp_bound = params->algebraic_lp_bound;
    if (lp_bound > 24000000u || alp_bound > 24000000u) return false;
    uint8_t *lp_seen = lp_bound ? (uint8_t *)calloc((size_t)lp_bound + 1, 1) : NULL;
    if (lp_bound && !lp_seen) return false;
    gnfs_alp_set alp_seen = {0};
    uint32_t rmax = fb->rfb_len ? fb->rfb[fb->rfb_len - 1].p : 0;
    uint32_t amax = fb->afb_len ? fb->afb[fb->afb_len - 1].p : 0;
    int32_t A = params->sieve_a;
    uint32_t width = (uint32_t)A * 2u + 1u;
    uint8_t *rsieve = (uint8_t *)malloc(width);
    uint8_t *asieve = (uint8_t *)malloc(width);
    uint32_t *r_idx = (uint32_t *)malloc((size_t)(fb->rfb_len + 1) * sizeof(uint32_t));
    uint32_t *a_idx = (uint32_t *)malloc((size_t)(fb->afb_len + 1) * sizeof(uint32_t));
    gnfs_trial_entry *r_trial = (gnfs_trial_entry *)calloc(fb->rfb_len ? fb->rfb_len : 1, sizeof(*r_trial));
    gnfs_trial_entry *a_trial = (gnfs_trial_entry *)calloc(fb->afb_len ? fb->afb_len : 1, sizeof(*a_trial));
    if (!rsieve || !asieve || !r_idx || !a_idx || !r_trial || !a_trial) {
        free(rsieve); free(asieve); free(r_idx); free(a_idx); free(r_trial); free(a_trial);
        free(lp_seen); free(alp_seen.keys);
        return false;
    }

    for (uint32_t i = 0; i < fb->rfb_len; i++) {
        r_trial[i].p = fb->rfb[i].p;
        r_trial[i].recip = UINT64_MAX / r_trial[i].p + 1;
    }
    for (uint32_t i = 0; i < fb->afb_len; i++) {
        a_trial[i].p = fb->afb[i].p;
        if (hpcsf_gnfs_poly_deriv_mod_u64(poly, fb->afb[i].r, a_trial[i].p))
            a_trial[i].recip = UINT64_MAX / a_trial[i].p + 1;
    }

    uint32_t skip_p = (params->skip_p > 0) ? params->skip_p : 32u;
    uint32_t r_log_base = (uint32_t)(hpcsf_bitlen(&poly->m) * 4);

    for (uint32_t b = 1; b <= params->b_max && _net_rows(out) < params->target_rels; b++) {
        memset(rsieve, 0, width);
        memset(asieve, 0, width);

        /* Rational sieve: a == b*r (mod p) */
        for (uint32_t i = 0; i < fb->rfb_len; i++) {
            uint32_t p = fb->rfb[i].p;
            uint32_t r = fb->rfb[i].r;
            uint8_t lp = fb->rfb[i].logp;
            int64_t target = (int64_t)hpcsf_u64_mulmod((uint64_t)b, (uint64_t)r, (uint64_t)p);
            int64_t off = (target + (int64_t)A) % (int64_t)p;
            if (off < 0) off += (int64_t)p;
            r_trial[i].off = (uint32_t)off;
            if (p < skip_p) continue;
            for (uint64_t pos = (uint32_t)off; pos < width; pos += p) {
                uint32_t s = rsieve[pos] + lp;
                rsieve[pos] = (s > 255u) ? 255u : (uint8_t)s;
            }
        }

        /* Algebraic sieve: a == b*r (mod p) */
        for (uint32_t i = 0; i < fb->afb_len; i++) {
            uint32_t p = fb->afb[i].p;
            uint32_t r = fb->afb[i].r;
            uint8_t lp = fb->afb[i].logp;
            uint64_t br = hpcsf_u64_mulmod((uint64_t)b, (uint64_t)r, (uint64_t)p);
            int64_t target = (int64_t)br;
            int64_t off = (target + (int64_t)A) % (int64_t)p;
            if (off < 0) off += (int64_t)p;
            a_trial[i].off = (uint32_t)off;
            if (p < skip_p) continue;
            for (uint64_t pos = (uint32_t)off; pos < width; pos += p) {
                uint32_t s = asieve[pos] + lp;
                asieve[pos] = (s > 255u) ? 255u : (uint8_t)s;
            }
        }

        uint32_t b_log = (uint32_t)(log2((double)b) * 4.0 + 0.5);
        int32_t rt = (int32_t)(r_log_base + b_log) - (int32_t)params->r_slack;
        int32_t at = (int32_t)(r_log_base + b_log) - (int32_t)params->a_slack;
        uint8_t rthresh = (rt < 1) ? 1u : ((rt > 255) ? 255u : (uint8_t)rt);
        uint8_t athresh = (at < 1) ? 1u : ((at > 255) ? 255u : (uint8_t)at);

        for (uint32_t base = 0; base < width && _net_rows(out) < params->target_rels;) {
            uint32_t count = width - base < 32 ? width - base : 32;
            uint32_t mask = _candidate_mask(rsieve + base, asieve + base, count, rthresh, athresh, fast);
            while (mask && _net_rows(out) < params->target_rels) {
                unsigned long bit;
                _BitScanForward(&bit, mask);
                mask &= mask - 1;
                uint32_t pos = base + bit;
                int64_t a = (int64_t)pos - (int64_t)A;
                if (a == 0) continue;
                uint64_t abs_a = (a >= 0) ? (uint64_t)a : ((uint64_t)(-(a + 1)) + 1ULL);
                if (hpcsf_u64_gcd(abs_a, (uint64_t)b) != 1) continue;

                out->cand_hits++;

                hpcsf_value rn, an;
                bool r_neg = false;
                hpcsf_gnfs_rational_norm(&rn, &r_neg, poly, a, b);
                if (hpcsf_is_zero(&rn)) continue;
                uint32_t r_n = 0;
                bool full_r = fast ? _trial_div_hits(&rn, r_trial, fb->rfb_len, pos, r_idx, &r_n)
                                   : _trial_div_rfb(&rn, fb, r_idx, &r_n);
                uint32_t lp = 0;
                if (!full_r) {
                    if (!lp_bound || hpcsf_cmp_u64(&rn, lp_bound) > 0 ||
                        hpcsf_cmp_u64(&rn, rmax) <= 0) continue;
                    lp = (uint32_t)hpcsf_to_u64(&rn);
                }

                hpcsf_gnfs_algebraic_norm(&an, poly, a, b);
                if (hpcsf_is_zero(&an)) continue;
                uint32_t a_n = 0;
                bool full_a = fast ? _trial_div_hits(&an, a_trial, fb->afb_len, pos, a_idx, &a_n)
                                   : _trial_div_afb(&an, fb, poly, a, b, a_idx, &a_n);
                uint32_t alp = 0, alp_r = 0;
                if (!full_a) {
                    if (!alp_bound || hpcsf_cmp_u64(&an, alp_bound) > 0 ||
                        hpcsf_cmp_u64(&an, amax) <= 0) continue;
                    alp = (uint32_t)hpcsf_to_u64(&an);
                    if (b % alp == 0) continue;
                }

                if (lp && !hpcsf_u64_is_prime(lp)) continue;
                if (alp) {
                    if (!hpcsf_u64_is_prime(alp)) continue;
                    int64_t am = a % (int64_t)alp;
                    if (am < 0) am += (int64_t)alp;
                    uint64_t binv = hpcsf_u64_modinv((uint64_t)(b % alp), alp);
                    if (!binv) continue;
                    alp_r = (uint32_t)hpcsf_u64_mulmod((uint64_t)am, binv, alp);
                    if (hpcsf_gnfs_poly_eval_mod_u64(poly, alp_r, alp) != 0 ||
                        hpcsf_gnfs_poly_deriv_mod_u64(poly, alp_r, alp) == 0) continue;
                }
                uint64_t qc;
                if (!_compute_qc_mask(fb, a, b, &qc)) continue;
                bool alp_is_new = false;
                if (alp && !_alp_set_insert(&alp_seen, alp, alp_r, &alp_is_new)) {
                    free(rsieve); free(asieve); free(r_idx); free(a_idx); free(r_trial); free(a_trial);
                    free(lp_seen); free(alp_seen.keys);
                    hpcsf_gnfs_rel_set_free(out);
                    return false;
                }
                if (!_rel_set_push(out, a, b, r_neg, qc, r_idx, r_n, a_idx, a_n)) {
                    free(rsieve); free(asieve); free(r_idx); free(a_idx); free(r_trial); free(a_trial);
                    free(lp_seen); free(alp_seen.keys);
                    hpcsf_gnfs_rel_set_free(out);
                    return false;
                }
                if (lp) {
                    out->rels[out->len - 1].rational_lp = lp;
                    out->lp_partial++;
                    if (!lp_seen[lp]) { lp_seen[lp] = 1; out->lp_distinct++; }
                }
                if (alp) {
                    out->rels[out->len - 1].algebraic_lp = alp;
                    out->rels[out->len - 1].algebraic_lp_r = alp_r;
                    out->alp_partial++;
                    if (alp_is_new) out->alp_distinct++;
                    if (lp) out->both_lp_partial++;
                }
            }
            base += count;
        }
        out->lines_sieved++;
    }

    if (params->verbose) {
        uint32_t partials = out->lp_partial + out->alp_partial - out->both_lp_partial;
        printf("[GNFS] Line sieve: %u lines, %llu cand-hits, %u full rels\n",
               out->lines_sieved, (unsigned long long)out->cand_hits, out->len - partials);
        if (lp_bound || alp_bound) {
            printf("[GNFS LP] r_partials=%u r_primes=%u a_partials=%u a_ideals=%u both=%u net_rows=%u r_bound=%u a_bound=%u\n",
                   out->lp_partial, out->lp_distinct, out->alp_partial, out->alp_distinct,
                   out->both_lp_partial, _net_rows(out), lp_bound, alp_bound);
        }
        fflush(stdout);
    }

    free(rsieve); free(asieve); free(r_idx); free(a_idx); free(r_trial); free(a_trial);
    free(lp_seen); free(alp_seen.keys);
    return true;
}

bool hpcsf_gnfs_line_sieve(hpcsf_gnfs_rel_set *out,
                           const hpcsf_gnfs_poly *poly, const hpcsf_gnfs_fb *fb,
                           const hpcsf_gnfs_sieve_params *params) {
    return _line_sieve(out, poly, fb, params, true);
}

typedef struct { uint32_t prime, row; } gnfs_lp_ref;
static int _lp_ref_cmp(const void *va, const void *vb) {
    const gnfs_lp_ref *a = va, *b = vb;
    return a->prime < b->prime ? -1 : a->prime > b->prime ? 1 :
           a->row < b->row ? -1 : a->row > b->row;
}

bool hpcsf_gnfs_promote_rational_lps(hpcsf_gnfs_rel_set *rs, hpcsf_gnfs_fb *fb,
                                     const hpcsf_gnfs_poly *poly) {
    if (!rs || !fb || !poly) return false;
    if (!rs->lp_partial) return true;
    if (rs->lp_distinct > UINT32_MAX - fb->rfb_len) return false;
    gnfs_lp_ref *refs = (gnfs_lp_ref *)malloc((size_t)rs->lp_partial * sizeof(*refs));
    if (!refs) return false;
    uint32_t count = 0;
    for (uint32_t r = 0; r < rs->len; r++) if (rs->rels[r].rational_lp) {
        if (count == rs->lp_partial) { free(refs); return false; }
        refs[count++] = (gnfs_lp_ref){rs->rels[r].rational_lp, r};
    }
    if (count != rs->lp_partial) { free(refs); return false; }
    qsort(refs, count, sizeof(*refs), _lp_ref_cmp);
    uint32_t groups = 0;
    for (uint32_t i = 0; i < count; i++)
        if (!i || refs[i].prime != refs[i - 1].prime) groups++;
    if (groups != rs->lp_distinct) { free(refs); return false; }
    uint32_t old_max = fb->rfb_len ? fb->rfb[fb->rfb_len - 1].p : 0;
    for (uint32_t i = 0; i < count; i++)
        if ((!i || refs[i].prime != refs[i - 1].prime) &&
            (refs[i].prime <= old_max || !hpcsf_u64_is_prime(refs[i].prime))) {
            free(refs); return false;
        }
    hpcsf_gnfs_rfb_entry *newbase = (hpcsf_gnfs_rfb_entry *)realloc(fb->rfb,
        (size_t)(fb->rfb_len + groups) * sizeof(*newbase));
    if (!newbase) { free(refs); return false; }
    fb->rfb = newbase;
    uint32_t idx = fb->rfb_len;
    for (uint32_t i = 0; i < count; i++) {
        uint32_t p = refs[i].prime;
        if (!i || p != refs[i - 1].prime) {
            idx = fb->rfb_len++;
            fb->rfb[idx] = (hpcsf_gnfs_rfb_entry){0};
            fb->rfb[idx].p = p;
            fb->rfb[idx].r = (uint32_t)hpcsf_mod_u64(&poly->m, p);
        }
        hpcsf_gnfs_rel *rel = &rs->rels[refs[i].row];
        uint32_t *np = (uint32_t *)realloc(rel->rfb_idx, (size_t)(rel->rfb_n + 1) * sizeof(*np));
        if (!np) { free(refs); return false; }
        rel->rfb_idx = np;
        rel->rfb_idx[rel->rfb_n++] = idx;
        rel->rational_lp = 0;
    }
    free(refs);
    return true;
}

typedef struct { uint32_t prime, root, row; } gnfs_alp_ref;
static int _alp_ref_cmp(const void *va, const void *vb) {
    const gnfs_alp_ref *a = (const gnfs_alp_ref *)va;
    const gnfs_alp_ref *b = (const gnfs_alp_ref *)vb;
    if (a->prime != b->prime) return a->prime < b->prime ? -1 : 1;
    if (a->root != b->root) return a->root < b->root ? -1 : 1;
    return a->row < b->row ? -1 : a->row > b->row ? 1 : 0;
}

bool hpcsf_gnfs_promote_algebraic_lps(hpcsf_gnfs_rel_set *rs, hpcsf_gnfs_fb *fb,
                                      const hpcsf_gnfs_poly *poly) {
    if (!rs || !fb || !poly) return false;
    if (!rs->alp_partial) return true;
    if (rs->alp_distinct > UINT32_MAX - fb->afb_len) return false;
    gnfs_alp_ref *refs = (gnfs_alp_ref *)malloc((size_t)rs->alp_partial * sizeof(*refs));
    if (!refs) return false;
    uint32_t count = 0;
    for (uint32_t r = 0; r < rs->len; r++) if (rs->rels[r].algebraic_lp) {
        if (count == rs->alp_partial) { free(refs); return false; }
        refs[count].prime = rs->rels[r].algebraic_lp;
        refs[count].root = rs->rels[r].algebraic_lp_r;
        refs[count].row = r;
        count++;
    }
    if (count != rs->alp_partial) { free(refs); return false; }
    qsort(refs, count, sizeof(*refs), _alp_ref_cmp);
    uint32_t groups = 0;
    for (uint32_t i = 0; i < count; i++) {
        if (!i || refs[i].prime != refs[i - 1].prime || refs[i].root != refs[i - 1].root)
            groups++;
    }
    if (groups != rs->alp_distinct) { free(refs); return false; }
    uint32_t old_max = fb->afb_len ? fb->afb[fb->afb_len - 1].p : 0;
    for (uint32_t i = 0; i < count; i++) {
        uint32_t p = refs[i].prime, root = refs[i].root;
        if (!i || p != refs[i - 1].prime || root != refs[i - 1].root) {
            if (p <= old_max || root >= p || !hpcsf_u64_is_prime(p) ||
                hpcsf_gnfs_poly_eval_mod_u64(poly, root, p) != 0 ||
                hpcsf_gnfs_poly_deriv_mod_u64(poly, root, p) == 0) {
                free(refs); return false;
            }
        }
        const hpcsf_gnfs_rel *rel = &rs->rels[refs[i].row];
        if (rel->b % p == 0) { free(refs); return false; }
        int64_t am = rel->a % (int64_t)p;
        if (am < 0) am += (int64_t)p;
        if ((uint64_t)am != hpcsf_u64_mulmod(rel->b, root, p)) {
            free(refs); return false;
        }
    }
    hpcsf_gnfs_afb_entry *newbase = (hpcsf_gnfs_afb_entry *)realloc(fb->afb,
        (size_t)(fb->afb_len + groups) * sizeof(*newbase));
    if (!newbase) { free(refs); return false; }
    fb->afb = newbase;
    uint32_t idx = fb->afb_len;
    for (uint32_t i = 0; i < count; i++) {
        uint32_t p = refs[i].prime, root = refs[i].root;
        if (!i || p != refs[i - 1].prime || root != refs[i - 1].root) {
            idx = fb->afb_len++;
            memset(&fb->afb[idx], 0, sizeof(fb->afb[idx]));
            fb->afb[idx].p = p;
            fb->afb[idx].r = root;
        }
        hpcsf_gnfs_rel *rel = &rs->rels[refs[i].row];
        uint32_t *np = (uint32_t *)realloc(rel->afb_idx, (size_t)(rel->afb_n + 1) * sizeof(*np));
        if (!np) { free(refs); return false; }
        rel->afb_idx = np;
        rel->afb_idx[rel->afb_n++] = idx;
        rel->algebraic_lp = 0;
        rel->algebraic_lp_r = 0;
    }
    free(refs);
    return true;
}

void hpcsf_gnfs_rel_set_free(hpcsf_gnfs_rel_set *rs) {
    if (!rs) return;
    for (uint32_t i = 0; i < rs->len; i++) {
        free(rs->rels[i].rfb_idx);
        free(rs->rels[i].afb_idx);
    }
    free(rs->rels);
    memset(rs, 0, sizeof(*rs));
}

static bool _same_relations(const hpcsf_gnfs_rel_set *a, const hpcsf_gnfs_rel_set *b) {
    if (a->len != b->len || a->cand_hits != b->cand_hits || a->lines_sieved != b->lines_sieved ||
        a->lp_partial != b->lp_partial || a->lp_distinct != b->lp_distinct ||
        a->alp_partial != b->alp_partial || a->alp_distinct != b->alp_distinct ||
        a->both_lp_partial != b->both_lp_partial) return false;
    for (uint32_t i = 0; i < a->len; i++) {
        const hpcsf_gnfs_rel *r = &a->rels[i], *s = &b->rels[i];
        if (r->a != s->a || r->b != s->b || r->r_neg != s->r_neg || r->qc_mask != s->qc_mask
            || r->rfb_n != s->rfb_n || r->afb_n != s->afb_n || r->rational_lp != s->rational_lp
            || r->algebraic_lp != s->algebraic_lp || r->algebraic_lp_r != s->algebraic_lp_r) return false;
        if (r->rfb_n && memcmp(r->rfb_idx, s->rfb_idx, r->rfb_n * sizeof(uint32_t))) return false;
        if (r->afb_n && memcmp(r->afb_idx, s->afb_idx, r->afb_n * sizeof(uint32_t))) return false;
    }
    return true;
}

bool hpcsf_gnfs_sieve_selftest(void) {
    const uint32_t primes[] = {2, 3, 7, 251, 65537, 2147483647u, 4294967291u};
    hpcsf_rng rng;
    hpcsf_rng_seed(&rng, 12345);
    for (size_t i = 0; i < sizeof(primes) / sizeof(primes[0]); i++) {
        uint32_t p = primes[i];
        gnfs_trial_entry e = {p, 0, UINT64_MAX / p + 1};
        for (unsigned j = 0; j < 10000; j++) {
            e.off = (uint32_t)(hpcsf_rng_next(&rng) % p);
            uint32_t x = (uint32_t)hpcsf_rng_next(&rng);
            if (_root_hit(x, &e) != (x % p == e.off)) return false;
            if (!_root_hit(e.off, &e)) return false;
        }
    }
    uint8_t r[32], a[32];
    for (unsigned j = 0; j < 1000; j++) {
        for (unsigned i = 0; i < 32; i++) { r[i] = (uint8_t)hpcsf_rng_next(&rng); a[i] = (uint8_t)hpcsf_rng_next(&rng); }
        uint8_t rt = (uint8_t)hpcsf_rng_next(&rng), at = (uint8_t)hpcsf_rng_next(&rng);
        if (_candidate_mask(r, a, 32, rt, at, true) != _candidate_mask(r, a, 32, rt, at, false)) return false;
    }
    hpcsf_gnfs_poly poly = {0};
    poly.degree = 3;
    hpcsf_set_u64(&poly.m, 10);
    hpcsf_set_u64(&poly.coeff[0], 1);
    hpcsf_set_u64(&poly.coeff[1], 1);
    hpcsf_set_u64(&poly.coeff[3], 1);
    hpcsf_prime_table pt;
    if (!hpcsf_primes_init(&pt, 1000)) return false;
    hpcsf_gnfs_fb fb;
    if (!hpcsf_gnfs_fb_build(&fb, &poly, &pt, 100, 100, 8)) { hpcsf_primes_free(&pt); return false; }
    bool ok = true;
    for (unsigned trial = 0; trial < 5 && ok; trial++) {
        hpcsf_gnfs_sieve_params params = {0};
        params.sieve_a = 79; /* partial SIMD block */
        params.b_max = 15;
        params.target_rels = 10000;
        params.skip_p = (trial == 0 || trial == 3) ? 2 : 32;
        params.r_slack = 40;
        params.a_slack = 40;
        if (trial == 2 || trial == 4) params.rational_lp_bound = 1600;
        if (trial == 3 || trial == 4) params.algebraic_lp_bound = 1600;
        hpcsf_gnfs_rel_set fast = {0}, scalar = {0};
        ok = _line_sieve(&fast, &poly, &fb, &params, true)
          && _line_sieve(&scalar, &poly, &fb, &params, false)
          && fast.len > 0 && _same_relations(&fast, &scalar);
        if (ok && trial == 3) ok = fast.alp_partial > 0 && fast.alp_distinct > 0;
        hpcsf_gnfs_rel_set_free(&fast);
        hpcsf_gnfs_rel_set_free(&scalar);
    }
    /* Synthetic rational products: 101 * 404 = 202^2.
     * An independent singleton 103 must not pass exponent parity. */
    if (ok) {
        hpcsf_gnfs_rel_set rs = {0};
        uint32_t old_count = fb.rfb_len;
        ok = _rel_set_push(&rs, 111, 1, false, 0, NULL, 0, NULL, 0)
          && _rel_set_push(&rs, 414, 1, false, 0, NULL, 0, NULL, 0)
          && _rel_set_push(&rs, 113, 1, false, 0, NULL, 0, NULL, 0);
        if (ok) {
            rs.rels[0].rational_lp = rs.rels[1].rational_lp = 101;
            rs.rels[2].rational_lp = 103;
            rs.lp_partial = 3; rs.lp_distinct = 2;
            ok = hpcsf_gnfs_promote_rational_lps(&rs, &fb, &poly)
              && fb.rfb_len == old_count + 2
              && fb.rfb[old_count].p == 101 && fb.rfb[old_count + 1].p == 103
              && rs.rels[0].rfb_idx[0] == old_count && rs.rels[1].rfb_idx[0] == old_count
              && rs.rels[2].rfb_idx[0] == old_count + 1;
            if (ok) {
                hpcsf_value n, x; hpcsf_set_u64(&n, 1011);
                const uint32_t pair[2] = {0, 1}, singleton[1] = {2};
                ok = hpcsf_gnfs_rational_sqrt(&x, &n, &poly, &fb, &rs, pair, 2)
                  && hpcsf_cmp_u64(&x, 202) == 0
                  && !hpcsf_gnfs_rational_sqrt(&x, &n, &poly, &fb, &rs, singleton, 1);
            }
        }
        hpcsf_gnfs_rel_set_free(&rs);
    }
    /* Synthetic algebraic LP ideals for f(x) = x^3 + x + 1, p = 131:
     * (5, 1) has norm 131 at simple root r = 5;
     * (-29, 2) has norm 11*17*131 at distinct simple root r = 51.
     * Same-ideal pair verifies CRT sqrt (+/- 517 mod 1011); different-root
     * pair must fail norm-exponent parity, and mismatched root must reject. */
    if (ok) {
        hpcsf_gnfs_rel_set rs = {0};
        uint32_t old_afb = fb.afb_len;
        ok = _rel_set_push(&rs, 5, 1, false, 0, NULL, 0, NULL, 0)
          && _rel_set_push(&rs, 5, 1, false, 0, NULL, 0, NULL, 0)
          && _rel_set_push(&rs, -29, 2, false, 0, NULL, 0, NULL, 0);
        if (ok) {
            rs.rels[0].algebraic_lp = 131; rs.rels[0].algebraic_lp_r = 5;
            rs.rels[1].algebraic_lp = 131; rs.rels[1].algebraic_lp_r = 5;
            rs.rels[2].algebraic_lp = 131; rs.rels[2].algebraic_lp_r = 51;
            rs.alp_partial = 3; rs.alp_distinct = 2;
            ok = hpcsf_gnfs_promote_algebraic_lps(&rs, &fb, &poly)
              && fb.afb_len == old_afb + 2
              && fb.afb[old_afb].p == 131 && fb.afb[old_afb].r == 5
              && fb.afb[old_afb + 1].p == 131 && fb.afb[old_afb + 1].r == 51
              && rs.rels[0].afb_idx[0] == old_afb && rs.rels[1].afb_idx[0] == old_afb
              && rs.rels[2].afb_idx[0] == old_afb + 1;
            if (ok) {
                hpcsf_value n, y; hpcsf_set_u64(&n, 1011);
                const uint32_t same_root[2] = {0, 1}, diff_root[2] = {0, 2};
                ok = hpcsf_gnfs_algebraic_sqrt_ex(&y, &n, &poly, &fb, &pt, &rs,
                                                  same_root, 2, HPCSF_GNFS_SQRT_CRT, 1)
                  && (hpcsf_cmp_u64(&y, 517) == 0 || hpcsf_cmp_u64(&y, 494) == 0)
                  && !hpcsf_gnfs_algebraic_sqrt_ex(&y, &n, &poly, &fb, &pt, &rs,
                                                   diff_root, 2, HPCSF_GNFS_SQRT_CRT, 1);
            }
        }
        hpcsf_gnfs_rel_set_free(&rs);
    }
    if (ok) {
        hpcsf_gnfs_rel_set bad = {0};
        ok = _rel_set_push(&bad, 5, 1, false, 0, NULL, 0, NULL, 0);
        if (ok) {
            bad.rels[0].algebraic_lp = 139;
            bad.rels[0].algebraic_lp_r = 0; /* not a root of x^3+x+1 */
            bad.alp_partial = 1; bad.alp_distinct = 1;
            ok = !hpcsf_gnfs_promote_algebraic_lps(&bad, &fb, &poly);
        }
        hpcsf_gnfs_rel_set_free(&bad);
    }
    hpcsf_gnfs_fb_free(&fb);
    hpcsf_primes_free(&pt);
    return ok;
}
