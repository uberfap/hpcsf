#include "ecm.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <windows.h>

/* Projective Montgomery point (X : Z) in raw Montgomery limbs */
typedef struct {
    uint64_t x[BIGINT_MAX_LIMBS];
    uint64_t z[BIGINT_MAX_LIMBS];
} EcPt;

static inline void ec_copy(EcPt *dst, const EcPt *src, int limbs) {
    memcpy(dst->x, src->x, (size_t)limbs * sizeof(uint64_t));
    memcpy(dst->z, src->z, (size_t)limbs * sizeof(uint64_t));
}

/* Point doubling on Montgomery curve with parameter a24 = (A+2)/4 */
static void ec_dbl(const MontCtx *ctx, EcPt *out, const EcPt *p, const uint64_t *a24) {
    int limbs = ctx->n;
    uint64_t t1[BIGINT_MAX_LIMBS], t2[BIGINT_MAX_LIMBS];
    uint64_t u[BIGINT_MAX_LIMBS], v[BIGINT_MAX_LIMBS], d[BIGINT_MAX_LIMBS];

    mont_add_raw(ctx, t1, p->x, p->z);
    mont_sub_raw(ctx, t2, p->x, p->z);
    mont_sqr_raw(ctx, u, t1);
    mont_sqr_raw(ctx, v, t2);
    mont_sub_raw(ctx, d, u, v);
    mont_mul_raw(ctx, out->x, u, v);
    mont_mul_raw(ctx, t1, a24, d);
    mont_add_raw(ctx, t2, v, t1);
    mont_mul_raw(ctx, out->z, d, t2);
    (void)limbs;
}

/* Differential addition: out = p + q, given diff = p - q */
static void ec_add(const MontCtx *ctx, EcPt *out, const EcPt *p, const EcPt *q, const EcPt *diff) {
    uint64_t t1[BIGINT_MAX_LIMBS], t2[BIGINT_MAX_LIMBS];
    uint64_t u[BIGINT_MAX_LIMBS], v[BIGINT_MAX_LIMBS];
    uint64_t ap[BIGINT_MAX_LIMBS], am[BIGINT_MAX_LIMBS];
    uint64_t ap2[BIGINT_MAX_LIMBS], am2[BIGINT_MAX_LIMBS];

    mont_sub_raw(ctx, t1, p->x, p->z);
    mont_add_raw(ctx, t2, q->x, q->z);
    mont_mul_raw(ctx, u, t1, t2);

    mont_add_raw(ctx, t1, p->x, p->z);
    mont_sub_raw(ctx, t2, q->x, q->z);
    mont_mul_raw(ctx, v, t1, t2);

    mont_add_raw(ctx, ap, u, v);
    mont_sub_raw(ctx, am, u, v);
    mont_sqr_raw(ctx, ap2, ap);
    mont_sqr_raw(ctx, am2, am);

    /* Read diff->x, diff->z before writing out (supports aliasing out == p or q) */
    uint64_t dx[BIGINT_MAX_LIMBS], dz[BIGINT_MAX_LIMBS];
    memcpy(dx, diff->x, (size_t)ctx->n * sizeof(uint64_t));
    memcpy(dz, diff->z, (size_t)ctx->n * sizeof(uint64_t));

    mont_mul_raw(ctx, out->x, dz, ap2);
    mont_mul_raw(ctx, out->z, dx, am2);
}

/* Montgomery ladder scalar multiplication: out = k * p (k >= 1) */
static void ec_mul_u64(const MontCtx *ctx, EcPt *out, const EcPt *p, uint64_t k, const uint64_t *a24) {
    int limbs = ctx->n;
    if (k == 1) {
        ec_copy(out, p, limbs);
        return;
    }
    if (k == 2) {
        ec_dbl(ctx, out, p, a24);
        return;
    }
    EcPt r0, r1, t;
    ec_copy(&r0, p, limbs);
    ec_dbl(ctx, &r1, p, a24);

    unsigned long top;
    _BitScanReverse64(&top, k);
    for (int i = (int)top - 1; i >= 0; i--) {
        if ((k >> i) & 1ULL) {
            ec_add(ctx, &t, &r0, &r1, p);
            ec_copy(&r0, &t, limbs);
            ec_dbl(ctx, &t, &r1, a24);
            ec_copy(&r1, &t, limbs);
        } else {
            ec_add(ctx, &t, &r0, &r1, p);
            ec_copy(&r1, &t, limbs);
            ec_dbl(ctx, &t, &r0, a24);
            ec_copy(&r0, &t, limbs);
        }
    }
    ec_copy(out, &r0, limbs);
}

static void raw_to_bg(BigInt *out, const uint64_t *raw, int limbs) {
    bg_zero(out);
    for (int i = 0; i < limbs; i++) out->d[i] = raw[i];
    out->n = limbs;
    bg_norm(out);
}

/* Run one Montgomery ECM curve (Suyama parameter sigma >= 6).
 * Returns true if non-trivial factor found. */
static bool ecm_one_curve(const MontCtx *ctx, const PrimeTable *pt,
                          uint32_t B1, uint32_t B2, uint64_t sigma,
                          BigInt *factor_out) {
    const BigInt *n = &ctx->mod;
    const int limbs = ctx->n;

    BigInt sig_bg, sig_m, five_m, four_m, three_m, sixteen_m;
    bg_set_u64(&sig_bg, sigma);
    mont_to(ctx, &sig_m, &sig_bg);

    BigInt tmp_bg;
    bg_set_u64(&tmp_bg, 5); mont_to(ctx, &five_m, &tmp_bg);
    bg_set_u64(&tmp_bg, 4); mont_to(ctx, &four_m, &tmp_bg);
    bg_set_u64(&tmp_bg, 3); mont_to(ctx, &three_m, &tmp_bg);
    bg_set_u64(&tmp_bg, 16); mont_to(ctx, &sixteen_m, &tmp_bg);

    /* u = sigma^2 - 5, v = 4 * sigma */
    uint64_t u[BIGINT_MAX_LIMBS] = {0}, v[BIGINT_MAX_LIMBS] = {0};
    uint64_t t1[BIGINT_MAX_LIMBS] = {0}, t2[BIGINT_MAX_LIMBS] = {0};
    mont_sqr_raw(ctx, t1, sig_m.d);
    mont_sub_raw(ctx, u, t1, five_m.d);
    mont_mul_raw(ctx, v, four_m.d, sig_m.d);

    /* u3 = u^3, v3 = v^3 */
    uint64_t u3[BIGINT_MAX_LIMBS] = {0}, v3[BIGINT_MAX_LIMBS] = {0};
    mont_sqr_raw(ctx, t1, u);
    mont_mul_raw(ctx, u3, t1, u);
    mont_sqr_raw(ctx, t1, v);
    mont_mul_raw(ctx, v3, t1, v);

    /* denom = 16 * u^3 * v */
    uint64_t denom_m[BIGINT_MAX_LIMBS] = {0};
    mont_mul_raw(ctx, t1, u3, v);
    mont_mul_raw(ctx, denom_m, t1, sixteen_m.d);

    BigInt denom_bg, denom_std, inv_std, g;
    raw_to_bg(&denom_bg, denom_m, limbs);
    mont_from(ctx, &denom_std, &denom_bg);
    bg_gcd(&g, &denom_std, n);
    if (bg_cmp_u64(&g, 1) > 0) {
        if (bg_cmp(&g, n) < 0) {
            bg_copy(factor_out, &g);
            return true;
        }
        return false;
    }

    if (!bg_modinv(&inv_std, &denom_std, n)) return false;
    BigInt inv_m;
    mont_to(ctx, &inv_m, &inv_std);

    /* a24 = (v - u)^3 * (3u + v) / (16 * u^3 * v) */
    uint64_t vmu[BIGINT_MAX_LIMBS] = {0}, vmu3[BIGINT_MAX_LIMBS] = {0};
    uint64_t upv[BIGINT_MAX_LIMBS] = {0}, a24[BIGINT_MAX_LIMBS] = {0};
    mont_sub_raw(ctx, vmu, v, u);
    mont_sqr_raw(ctx, t1, vmu);
    mont_mul_raw(ctx, vmu3, t1, vmu);
    mont_mul_raw(ctx, t1, three_m.d, u);
    mont_add_raw(ctx, upv, t1, v);
    mont_mul_raw(ctx, t2, vmu3, upv);
    mont_mul_raw(ctx, a24, t2, inv_m.d);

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
        ec_mul_u64(ctx, &next_q, &q, pk, a24);
        ec_copy(&q, &next_q, limbs);
    }

    BigInt qz_bg;
    raw_to_bg(&qz_bg, q.z, limbs);
    bg_gcd(&g, &qz_bg, n);
    if (bg_cmp_u64(&g, 1) > 0) {
        if (bg_cmp(&g, n) < 0) {
            bg_copy(factor_out, &g);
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
    ec_dbl(ctx, &q2, &q, a24);
    ec_copy(&S[0], &q, limbs); /* 1*Q */
    if (num_baby > 1) {
        ec_add(ctx, &S[1], &q2, &q, &q); /* 3*Q */
    }
    for (uint32_t j = 2; j < num_baby; j++) {
        ec_add(ctx, &S[j], &S[j - 1], &q2, &S[j - 2]); /* (2j+1)*Q */
    }

    /* Giant step base M = D * Q */
    EcPt M;
    ec_mul_u64(ctx, &M, &q, D, a24);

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
    ec_mul_u64(ctx, &R_curr, &M, k, a24);
    if (k > 1) {
        ec_mul_u64(ctx, &R_prev, &M, k - 1, a24);
    } else {
        /* For k == 1, R_prev = 0 won't be used unless we step carefully */
        ec_copy(&R_prev, &M, limbs);
    }

    uint64_t acc[BIGINT_MAX_LIMBS] = {0};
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
                mont_mul_raw(ctx, t1, acc, R_curr.z);
                memcpy(acc, t1, (size_t)limbs * sizeof(uint64_t));
            } else if (diff_u & 1U) {
                uint32_t bidx = diff_u >> 1;
                if (bidx < num_baby) {
                    mont_mul_raw(ctx, t1, R_curr.x, S[bidx].z);
                    mont_mul_raw(ctx, t2, S[bidx].x, R_curr.z);
                    mont_sub_raw(ctx, u, t1, t2);
                    mont_mul_raw(ctx, t1, acc, u);
                    memcpy(acc, t1, (size_t)limbs * sizeof(uint64_t));
                }
            }
            acc_count++;
            if (acc_count >= 512) {
                BigInt acc_bg;
                raw_to_bg(&acc_bg, acc, limbs);
                bg_gcd(&g, &acc_bg, n);
                if (bg_cmp_u64(&g, 1) > 0) {
                    if (bg_cmp(&g, n) < 0) {
                        bg_copy(factor_out, &g);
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
            ec_dbl(ctx, &R_next, &M, a24);
        } else {
            ec_add(ctx, &R_next, &R_curr, &M, &R_prev);
        }
        ec_copy(&R_prev, &R_curr, limbs);
        ec_copy(&R_curr, &R_next, limbs);
        k++;
    }

    if (acc_count > 0) {
        BigInt acc_bg;
        raw_to_bg(&acc_bg, acc, limbs);
        bg_gcd(&g, &acc_bg, n);
        if (bg_cmp_u64(&g, 1) > 0 && bg_cmp(&g, n) < 0) {
            bg_copy(factor_out, &g);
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
    const MontCtx *ctx;
    const PrimeTable *pt;
    EcmParams params;
    volatile LONG next_curve;
    volatile LONG found;
    volatile LONG curves_done;
    CRITICAL_SECTION lock;
    BigInt result;
} EcmShared;

static DWORD WINAPI ecm_worker(LPVOID arg) {
    EcmShared *sh = (EcmShared *)arg;
    for (;;) {
        if (InterlockedCompareExchange(&sh->found, 0, 0)) break;
        LONG idx = InterlockedIncrement(&sh->next_curve) - 1;
        if ((uint32_t)idx >= sh->params.max_curves) break;

        RngState rng;
        rng_seed(&rng, sh->params.seed ^ ((uint64_t)(idx + 1) * 0x9E3779B97F4A7C15ULL));
        uint64_t sigma = 6 + (rng_next(&rng) % 0xFFFFFFF0ULL);

        BigInt f;
        bool ok = ecm_one_curve(sh->ctx, sh->pt, sh->params.B1, sh->params.B2, sigma, &f);
        InterlockedIncrement(&sh->curves_done);
        if (ok) {
            EnterCriticalSection(&sh->lock);
            if (!sh->found) {
                bg_copy(&sh->result, &f);
                InterlockedExchange(&sh->found, 1);
            }
            LeaveCriticalSection(&sh->lock);
            break;
        }
    }
    return 0;
}

bool factor_ecm_cpu(BigInt *factor, const BigInt *n, const PrimeTable *pt,
                    const EcmParams *params, uint32_t *curves_done_out) {
    if (bg_is_even(n) && bg_cmp_u64(n, 2) > 0) {
        bg_set_u64(factor, 2);
        return true;
    }
    MontCtx ctx;
    if (!mont_init(&ctx, n)) return false;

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
        ecm_worker(&sh);
    } else {
        HANDLE threads[64];
        for (int i = 0; i < sh.params.num_threads; i++) {
            threads[i] = CreateThread(NULL, 0, ecm_worker, &sh, 0, NULL);
        }
        WaitForMultipleObjects((DWORD)sh.params.num_threads, threads, TRUE, INFINITE);
        for (int i = 0; i < sh.params.num_threads; i++) {
            CloseHandle(threads[i]);
        }
    }

    DeleteCriticalSection(&sh.lock);
    if (curves_done_out) *curves_done_out = (uint32_t)sh.curves_done;
    if (sh.found) {
        bg_copy(factor, &sh.result);
        return true;
    }
    return false;
}
