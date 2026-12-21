#include "gnfs_sieve.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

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
        uint32_t ncap = (rs->cap == 0) ? 256u : rs->cap * 2u;
        hpcsf_gnfs_rel *np = (hpcsf_gnfs_rel *)realloc(
            rs->rels, (size_t)ncap * sizeof(*rs->rels));
        if (!np) return false;
        rs->rels = np;
        rs->cap = ncap;
    }
    hpcsf_gnfs_rel *rel = &rs->rels[rs->len++];
    rel->a = a;
    rel->b = b;
    rel->r_neg = r_neg;
    rel->qc_mask = qc_mask;
    rel->rfb_n = r_n;
    rel->afb_n = a_n;
    rel->rfb_idx = (r_n > 0) ? (uint32_t *)malloc((size_t)r_n * sizeof(uint32_t)) : NULL;
    rel->afb_idx = (a_n > 0) ? (uint32_t *)malloc((size_t)a_n * sizeof(uint32_t)) : NULL;
    if (r_n > 0 && rel->rfb_idx) memcpy(rel->rfb_idx, r_idx, (size_t)r_n * sizeof(uint32_t));
    if (a_n > 0 && rel->afb_idx) memcpy(rel->afb_idx, a_idx, (size_t)a_n * sizeof(uint32_t));
    return true;
}

bool hpcsf_gnfs_line_sieve(hpcsf_gnfs_rel_set *out,
                           const hpcsf_gnfs_poly *poly,
                           const hpcsf_gnfs_fb *fb,
                           const hpcsf_gnfs_sieve_params *params) {
    if (!out || !poly || !fb || !params || params->sieve_a <= 0) return false;
    memset(out, 0, sizeof(*out));

    int32_t A = params->sieve_a;
    uint32_t width = (uint32_t)(2 * A + 1);
    uint8_t *rsieve = (uint8_t *)malloc(width);
    uint8_t *asieve = (uint8_t *)malloc(width);
    uint32_t *r_idx = (uint32_t *)malloc((size_t)(fb->rfb_len + 1) * sizeof(uint32_t));
    uint32_t *a_idx = (uint32_t *)malloc((size_t)(fb->afb_len + 1) * sizeof(uint32_t));
    if (!rsieve || !asieve || !r_idx || !a_idx) {
        free(rsieve); free(asieve); free(r_idx); free(a_idx);
        return false;
    }

    uint32_t skip_p = (params->skip_p > 0) ? params->skip_p : 32u;
    uint32_t r_log_base = (uint32_t)(hpcsf_bitlen(&poly->m) * 4);

    for (uint32_t b = 1; b <= params->b_max && out->len < params->target_rels; b++) {
        memset(rsieve, 0, width);
        memset(asieve, 0, width);

        /* Rational sieve: a == b*r (mod p) */
        for (uint32_t i = 0; i < fb->rfb_len; i++) {
            uint32_t p = fb->rfb[i].p;
            if (p < skip_p) continue;
            uint32_t r = fb->rfb[i].r;
            uint8_t lp = fb->rfb[i].logp;
            int64_t target = (int64_t)hpcsf_u64_mulmod((uint64_t)b, (uint64_t)r, (uint64_t)p);
            int64_t off = (target + (int64_t)A) % (int64_t)p;
            if (off < 0) off += (int64_t)p;
            for (uint32_t pos = (uint32_t)off; pos < width; pos += p) {
                uint32_t s = rsieve[pos] + lp;
                rsieve[pos] = (s > 255u) ? 255u : (uint8_t)s;
            }
        }

        /* Algebraic sieve: a == b*r (mod p) */
        for (uint32_t i = 0; i < fb->afb_len; i++) {
            uint32_t p = fb->afb[i].p;
            if (p < skip_p) continue;
            uint32_t r = fb->afb[i].r;
            uint8_t lp = fb->afb[i].logp;
            uint64_t br = hpcsf_u64_mulmod((uint64_t)b, (uint64_t)r, (uint64_t)p);
            int64_t target = (int64_t)br;
            int64_t off = (target + (int64_t)A) % (int64_t)p;
            if (off < 0) off += (int64_t)p;
            for (uint32_t pos = (uint32_t)off; pos < width; pos += p) {
                uint32_t s = asieve[pos] + lp;
                asieve[pos] = (s > 255u) ? 255u : (uint8_t)s;
            }
        }

        uint32_t b_log = (uint32_t)(log2((double)b) * 4.0 + 0.5);
        int32_t rt = (int32_t)(r_log_base + b_log) - (int32_t)params->r_slack;
        int32_t at = (int32_t)(r_log_base + b_log) - (int32_t)params->a_slack;
        uint8_t rthresh = (rt < 1) ? 1u : ((rt > 255) ? 255u : (uint8_t)rt);
        uint8_t athresh = (at < 1) ? 1u : ((at > 255) ? 255u : (uint8_t)at);

        for (uint32_t pos = 0; pos < width && out->len < params->target_rels; pos++) {
            if (rsieve[pos] < rthresh || asieve[pos] < athresh) continue;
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
            if (!_trial_div_rfb(&rn, fb, r_idx, &r_n)) continue;

            hpcsf_gnfs_algebraic_norm(&an, poly, a, b);
            if (hpcsf_is_zero(&an)) continue;
            uint32_t a_n = 0;
            if (!_trial_div_afb(&an, fb, poly, a, b, a_idx, &a_n)) continue;

            uint64_t qc;
            if (!_compute_qc_mask(fb, a, b, &qc)) continue;
            if (!_rel_set_push(out, a, b, r_neg, qc, r_idx, r_n, a_idx, a_n)) {
                free(rsieve); free(asieve); free(r_idx); free(a_idx);
                return false;
            }
        }
        out->lines_sieved++;
    }

    if (params->verbose) {
        printf("[GNFS] Line sieve: %u lines, %llu cand-hits, %u full rels\n",
               out->lines_sieved, (unsigned long long)out->cand_hits, out->len);
        fflush(stdout);
    }

    free(rsieve); free(asieve); free(r_idx); free(a_idx);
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
