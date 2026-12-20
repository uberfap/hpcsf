#include "ecm.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <windows.h>

/* Projective Montgomery point (X : Z) in raw Montgomery limbs */
typedef struct {
    uint64_t x[HPCSF_MAX_LIMBS];
    uint64_t z[HPCSF_MAX_LIMBS];
} EcPt;

static inline void _hpcsf_ec_copy(EcPt *dst, const EcPt *src, int limbs) {
    memcpy(dst->x, src->x, (size_t)limbs * sizeof(uint64_t));
    memcpy(dst->z, src->z, (size_t)limbs * sizeof(uint64_t));
}

/* Point doubling on Montgomery curve with parameter a24 = (A+2)/4 */
static void _hpcsf_ec_dbl(const hpcsf_mont_ctx *ctx, EcPt *out, const EcPt *p, const uint64_t *a24) {
    int limbs = ctx->n;
    uint64_t t1[HPCSF_MAX_LIMBS], t2[HPCSF_MAX_LIMBS];
    uint64_t u[HPCSF_MAX_LIMBS], v[HPCSF_MAX_LIMBS], d[HPCSF_MAX_LIMBS];

    hpcsf_mont_add_raw(ctx, t1, p->x, p->z);
    hpcsf_mont_sub_raw(ctx, t2, p->x, p->z);
    hpcsf_mont_sqr_raw(ctx, u, t1);
    hpcsf_mont_sqr_raw(ctx, v, t2);
    hpcsf_mont_sub_raw(ctx, d, u, v);
    hpcsf_mont_mul_raw(ctx, out->x, u, v);
    hpcsf_mont_mul_raw(ctx, t1, a24, d);
    hpcsf_mont_add_raw(ctx, t2, v, t1);
    hpcsf_mont_mul_raw(ctx, out->z, d, t2);
    (void)limbs;
}

/* Differential addition: out = p + q, given diff = p - q */
static void _hpcsf_ec_add(const hpcsf_mont_ctx *ctx, EcPt *out, const EcPt *p, const EcPt *q, const EcPt *diff) {
    uint64_t t1[HPCSF_MAX_LIMBS], t2[HPCSF_MAX_LIMBS];
    uint64_t u[HPCSF_MAX_LIMBS], v[HPCSF_MAX_LIMBS];
    uint64_t ap[HPCSF_MAX_LIMBS], am[HPCSF_MAX_LIMBS];
    uint64_t ap2[HPCSF_MAX_LIMBS], am2[HPCSF_MAX_LIMBS];

    hpcsf_mont_sub_raw(ctx, t1, p->x, p->z);
    hpcsf_mont_add_raw(ctx, t2, q->x, q->z);
    hpcsf_mont_mul_raw(ctx, u, t1, t2);

    hpcsf_mont_add_raw(ctx, t1, p->x, p->z);
    hpcsf_mont_sub_raw(ctx, t2, q->x, q->z);
    hpcsf_mont_mul_raw(ctx, v, t1, t2);

    hpcsf_mont_add_raw(ctx, ap, u, v);
    hpcsf_mont_sub_raw(ctx, am, u, v);
    hpcsf_mont_sqr_raw(ctx, ap2, ap);
    hpcsf_mont_sqr_raw(ctx, am2, am);

    /* Read diff->x, diff->z before writing out (supports aliasing out == p or q) */
    uint64_t dx[HPCSF_MAX_LIMBS], dz[HPCSF_MAX_LIMBS];
    memcpy(dx, diff->x, (size_t)ctx->n * sizeof(uint64_t));
    memcpy(dz, diff->z, (size_t)ctx->n * sizeof(uint64_t));

    hpcsf_mont_mul_raw(ctx, out->x, dz, ap2);
    hpcsf_mont_mul_raw(ctx, out->z, dx, am2);
}

/* Montgomery ladder scalar multiplication: out = k * p (k >= 1) */
static void _hpcsf_ec_mul_u64(const hpcsf_mont_ctx *ctx, EcPt *out, const EcPt *p, uint64_t k, const uint64_t *a24) {
    int limbs = ctx->n;
    if (k == 1) {
        _hpcsf_ec_copy(out, p, limbs);
        return;
    }
    if (k == 2) {
        _hpcsf_ec_dbl(ctx, out, p, a24);
        return;
    }
    EcPt r0, r1, t;
    _hpcsf_ec_copy(&r0, p, limbs);
    _hpcsf_ec_dbl(ctx, &r1, p, a24);

    unsigned long top;
    _BitScanReverse64(&top, k);
    for (int i = (int)top - 1; i >= 0; i--) {
        if ((k >> i) & 1ULL) {
            _hpcsf_ec_add(ctx, &t, &r0, &r1, p);
            _hpcsf_ec_copy(&r0, &t, limbs);
            _hpcsf_ec_dbl(ctx, &t, &r1, a24);
            _hpcsf_ec_copy(&r1, &t, limbs);
        } else {
            _hpcsf_ec_add(ctx, &t, &r0, &r1, p);
            _hpcsf_ec_copy(&r1, &t, limbs);
            _hpcsf_ec_dbl(ctx, &t, &r0, a24);
            _hpcsf_ec_copy(&r0, &t, limbs);
        }
    }
    _hpcsf_ec_copy(out, &r0, limbs);
}

static void _hpcsf_raw_to_value(hpcsf_value *out, const uint64_t *raw, int limbs) {
    hpcsf_zero(out);
    for (int i = 0; i < limbs; i++) out->d[i] = raw[i];
    out->n = limbs;
    hpcsf_norm(out);
}

/* Run one Montgomery ECM curve (Suyama parameter sigma >= 6).
 * Returns true if non-trivial factor found. */
static bool _hpcsf_ecm_one_curve(const hpcsf_mont_ctx *ctx, const hpcsf_prime_table *pt,
                          uint32_t B1, uint32_t B2, uint64_t sigma,
                          hpcsf_value *factor_out) {
    const hpcsf_value *n = &ctx->mod;
    const int limbs = ctx->n;

    hpcsf_value sig_bg, sig_m, five_m, four_m, three_m, sixteen_m;
    hpcsf_set_u64(&sig_bg, sigma);
    hpcsf_mont_to(ctx, &sig_m, &sig_bg);

    hpcsf_value tmp_bg;
    hpcsf_set_u64(&tmp_bg, 5); hpcsf_mont_to(ctx, &five_m, &tmp_bg);
    hpcsf_set_u64(&tmp_bg, 4); hpcsf_mont_to(ctx, &four_m, &tmp_bg);
    hpcsf_set_u64(&tmp_bg, 3); hpcsf_mont_to(ctx, &three_m, &tmp_bg);
    hpcsf_set_u64(&tmp_bg, 16); hpcsf_mont_to(ctx, &sixteen_m, &tmp_bg);

    /* u = sigma^2 - 5, v = 4 * sigma */
    uint64_t u[HPCSF_MAX_LIMBS] = {0}, v[HPCSF_MAX_LIMBS] = {0};
    uint64_t t1[HPCSF_MAX_LIMBS] = {0}, t2[HPCSF_MAX_LIMBS] = {0};
    hpcsf_mont_sqr_raw(ctx, t1, sig_m.d);
    hpcsf_mont_sub_raw(ctx, u, t1, five_m.d);
    hpcsf_mont_mul_raw(ctx, v, four_m.d, sig_m.d);

    /* u3 = u^3, v3 = v^3 */
    uint64_t u3[HPCSF_MAX_LIMBS] = {0}, v3[HPCSF_MAX_LIMBS] = {0};
    hpcsf_mont_sqr_raw(ctx, t1, u);
    hpcsf_mont_mul_raw(ctx, u3, t1, u);
    hpcsf_mont_sqr_raw(ctx, t1, v);
    hpcsf_mont_mul_raw(ctx, v3, t1, v);

    /* denom = 16 * u^3 * v */
    uint64_t denom_m[HPCSF_MAX_LIMBS] = {0};
    hpcsf_mont_mul_raw(ctx, t1, u3, v);
    hpcsf_mont_mul_raw(ctx, denom_m, t1, sixteen_m.d);

    hpcsf_value denom_bg, denom_std, inv_std, g;
    _hpcsf_raw_to_value(&denom_bg, denom_m, limbs);
    hpcsf_mont_from(ctx, &denom_std, &denom_bg);
    hpcsf_gcd(&g, &denom_std, n);
    if (hpcsf_cmp_u64(&g, 1) > 0) {
        if (hpcsf_cmp(&g, n) < 0) {
            hpcsf_copy(factor_out, &g);
            return true;
        }
        return false;
    }

    if (!hpcsf_modinv(&inv_std, &denom_std, n)) return false;
    hpcsf_value inv_m;
    hpcsf_mont_to(ctx, &inv_m, &inv_std);

    /* a24 = (v - u)^3 * (3u + v) / (16 * u^3 * v) */
    uint64_t vmu[HPCSF_MAX_LIMBS] = {0}, vmu3[HPCSF_MAX_LIMBS] = {0};
    uint64_t upv[HPCSF_MAX_LIMBS] = {0}, a24[HPCSF_MAX_LIMBS] = {0};
    hpcsf_mont_sub_raw(ctx, vmu, v, u);
    hpcsf_mont_sqr_raw(ctx, t1, vmu);
    hpcsf_mont_mul_raw(ctx, vmu3, t1, vmu);
    hpcsf_mont_mul_raw(ctx, t1, three_m.d, u);
    hpcsf_mont_add_raw(ctx, upv, t1, v);
    hpcsf_mont_mul_raw(ctx, t2, vmu3, upv);
    hpcsf_mont_mul_raw(ctx, a24, t2, inv_m.d);

    /* Initial point Q = (u^3 : v^3) */
    EcPt q;
    memset(&q, 0, sizeof(q));
    memcpy(q.x, u3, (size_t)limbs * sizeof(uint64_t));
    memcpy(q.z, v3, (size_t)limbs * sizeof(uint64_t));

    /* -------- Stage 1 -------- */
    for (size_t i = 0; i < pt->count; i++) {
        uint32_t p = pt->primes[i];
        if (p > B1) break;
        uint64_t pk = p;
        while (pk <= B1 / p) pk *= p;
        EcPt next_q;
        _hpcsf_ec_mul_u64(ctx, &next_q, &q, pk, a24);
        _hpcsf_ec_copy(&q, &next_q, limbs);
    }

    hpcsf_value qz_bg;
    _hpcsf_raw_to_value(&qz_bg, q.z, limbs);
    hpcsf_gcd(&g, &qz_bg, n);
    if (hpcsf_cmp_u64(&g, 1) > 0) {
        if (hpcsf_cmp(&g, n) < 0) {
            hpcsf_copy(factor_out, &g);
            return true;
        }
        return false;
    }

    if (B2 <= B1) return false;

    /* -------- Stage 2 (Baby-Step Giant-Step standard continuation) -------- */
    uint32_t D = (B2 >= 500000) ? 210 : 60;
    uint32_t half_D = D / 2;

    /* Baby steps S[d/2] = (2*idx + 1) * Q for odd d in [1, half_D] */
    uint32_t num_baby = (half_D + 1) / 2;
    EcPt *S = (EcPt *)malloc((size_t)(num_baby + 1) * sizeof(EcPt));
    if (!S) return false;

    EcPt q2;
    _hpcsf_ec_dbl(ctx, &q2, &q, a24);
    _hpcsf_ec_copy(&S[0], &q, limbs); /* 1*Q */
    if (num_baby > 1) {
        _hpcsf_ec_add(ctx, &S[1], &q2, &q, &q); /* 3*Q */
    }
    for (uint32_t j = 2; j < num_baby; j++) {
        _hpcsf_ec_add(ctx, &S[j], &S[j - 1], &q2, &S[j - 2]); /* (2j+1)*Q */
    }

    /* Giant step base M = D * Q */
    EcPt M;
    _hpcsf_ec_mul_u64(ctx, &M, &q, D, a24);

    /* Find first prime > B1 */
    size_t pidx = 0;
    while (pidx < pt->count && pt->primes[pidx] <= B1) pidx++;
    if (pidx >= pt->count || pt->primes[pidx] > B2) {
        free(S);
        return false;
    }

    uint32_t k = (pt->primes[pidx] + half_D) / D;
    if (k < 1) k = 1;
    uint32_t k_max = (B2 + half_D) / D + 1;

    EcPt R_prev, R_curr, R_next;
    _hpcsf_ec_mul_u64(ctx, &R_curr, &M, k, a24);
    if (k > 1) {
        _hpcsf_ec_mul_u64(ctx, &R_prev, &M, k - 1, a24);
    } else {
        /* For k == 1, R_prev = 0 won't be used unless we step carefully */
        _hpcsf_ec_copy(&R_prev, &M, limbs);
    }

    uint64_t acc[HPCSF_MAX_LIMBS] = {0};
    memcpy(acc, ctx->one.d, (size_t)limbs * sizeof(uint64_t));
    int acc_count = 0;
    bool found = false;

    while (k <= k_max && pidx < pt->count) {
        uint64_t center = (uint64_t)k * D;
        uint64_t lo = (center > half_D) ? (center - half_D) : 0;
        uint64_t hi = center + half_D;

        while (pidx < pt->count && pt->primes[pidx] <= hi && pt->primes[pidx] <= B2) {
            uint32_t p = pt->primes[pidx++];
            if (p < lo) continue;
            uint32_t diff_u = (p >= center) ? (uint32_t)(p - center) : (uint32_t)(center - p);
            if (diff_u == 0) {
                /* Just accumulate R_curr.Z */
                hpcsf_mont_mul_raw(ctx, t1, acc, R_curr.z);
                memcpy(acc, t1, (size_t)limbs * sizeof(uint64_t));
            } else if (diff_u & 1U) {
                uint32_t bidx = diff_u >> 1;
                if (bidx < num_baby) {
                    hpcsf_mont_mul_raw(ctx, t1, R_curr.x, S[bidx].z);
                    hpcsf_mont_mul_raw(ctx, t2, S[bidx].x, R_curr.z);
                    hpcsf_mont_sub_raw(ctx, u, t1, t2);
                    hpcsf_mont_mul_raw(ctx, t1, acc, u);
                    memcpy(acc, t1, (size_t)limbs * sizeof(uint64_t));
                }
            }
            acc_count++;
            if (acc_count >= 512) {
                hpcsf_value acc_bg;
                _hpcsf_raw_to_value(&acc_bg, acc, limbs);
                hpcsf_gcd(&g, &acc_bg, n);
                if (hpcsf_cmp_u64(&g, 1) > 0) {
                    if (hpcsf_cmp(&g, n) < 0) {
                        hpcsf_copy(factor_out, &g);
                        found = true;
                    }
                    goto done;
                }
                acc_count = 0;
            }
        }
        if (pidx >= pt->count || pt->primes[pidx] > B2) break;

        /* Advance giant step */
        if (k == 1) {
            _hpcsf_ec_dbl(ctx, &R_next, &M, a24);
        } else {
            _hpcsf_ec_add(ctx, &R_next, &R_curr, &M, &R_prev);
        }
        _hpcsf_ec_copy(&R_prev, &R_curr, limbs);
        _hpcsf_ec_copy(&R_curr, &R_next, limbs);
        k++;
    }

    if (acc_count > 0) {
        hpcsf_value acc_bg;
        _hpcsf_raw_to_value(&acc_bg, acc, limbs);
        hpcsf_gcd(&g, &acc_bg, n);
        if (hpcsf_cmp_u64(&g, 1) > 0 && hpcsf_cmp(&g, n) < 0) {
            hpcsf_copy(factor_out, &g);
            found = true;
        }
    }

done:
    free(S);
    return found;
}

/* --------------------------------------------------------------------------
 * Multi-threaded driver (Win32 threads)
 * -------------------------------------------------------------------------- */
typedef struct {
    const hpcsf_mont_ctx *ctx;
    const hpcsf_prime_table *pt;
    hpcsf_ecm_params params;
    volatile LONG next_curve;
    volatile LONG found;
    volatile LONG curves_done;
    CRITICAL_SECTION lock;
    hpcsf_value result;
} EcmShared;

static DWORD WINAPI _hpcsf_ecm_worker(LPVOID arg) {
    EcmShared *sh = (EcmShared *)arg;
    for (;;) {
        if (InterlockedCompareExchange(&sh->found, 0, 0)) break;
        LONG idx = InterlockedIncrement(&sh->next_curve) - 1;
        if ((uint32_t)idx >= sh->params.max_curves) break;

        hpcsf_rng rng;
        hpcsf_rng_seed(&rng, sh->params.seed ^ ((uint64_t)(idx + 1) * 0x9E3779B97F4A7C15ULL));
        uint64_t sigma = 6 + (hpcsf_rng_next(&rng) % 0xFFFFFFF0ULL);

        hpcsf_value f;
        bool ok = _hpcsf_ecm_one_curve(sh->ctx, sh->pt, sh->params.B1, sh->params.B2, sigma, &f);
        InterlockedIncrement(&sh->curves_done);
        if (ok) {
            EnterCriticalSection(&sh->lock);
            if (!sh->found) {
                hpcsf_copy(&sh->result, &f);
                InterlockedExchange(&sh->found, 1);
            }
            LeaveCriticalSection(&sh->lock);
            break;
        }
    }
    return 0;
}

bool hpcsf_factor_ecm_cpu(hpcsf_value *factor, const hpcsf_value *n, const hpcsf_prime_table *pt,
                    const hpcsf_ecm_params *params, uint32_t *curves_done_out) {
    if (hpcsf_is_even(n) && hpcsf_cmp_u64(n, 2) > 0) {
        hpcsf_set_u64(factor, 2);
        return true;
    }
    hpcsf_mont_ctx ctx;
    if (!hpcsf_mont_init(&ctx, n)) return false;

    EcmShared sh;
    memset(&sh, 0, sizeof(sh));
    sh.ctx = &ctx;
    sh.pt = pt;
    sh.params = *params;
    if (sh.params.num_threads < 1) sh.params.num_threads = 1;
    if (sh.params.num_threads > 64) sh.params.num_threads = 64;
    if (sh.params.max_curves == 0) sh.params.max_curves = 64;
    if (sh.params.seed == 0) sh.params.seed = 0x123456789ABCDEF0ULL ^ n->d[0];
    InitializeCriticalSection(&sh.lock);

    if (sh.params.num_threads == 1) {
        _hpcsf_ecm_worker(&sh);
    } else {
        HANDLE threads[64];
        for (int i = 0; i < sh.params.num_threads; i++) {
            threads[i] = CreateThread(NULL, 0, _hpcsf_ecm_worker, &sh, 0, NULL);
        }
        WaitForMultipleObjects((DWORD)sh.params.num_threads, threads, TRUE, INFINITE);
        for (int i = 0; i < sh.params.num_threads; i++) {
            CloseHandle(threads[i]);
        }
    }

    DeleteCriticalSection(&sh.lock);
    if (curves_done_out) *curves_done_out = (uint32_t)sh.curves_done;
    if (sh.found) {
        hpcsf_copy(factor, &sh.result);
        return true;
    }
    return false;
}
