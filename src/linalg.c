#include "linalg.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <immintrin.h>
#include <intrin.h>

/* --------------------------------------------------------------------------
 * AVX2 bit-packed GF(2) XOR helper (dense fallback for small matrices)
 * -------------------------------------------------------------------------- */
void hpcsf_gf2_xor_rows(uint64_t *dst, const uint64_t *src, size_t nwords) {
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
void hpcsf_spmat_free(hpcsf_sparse_mat *sm) {
    free(sm->col_off);
    free(sm->col_idx);
    memset(sm, 0, sizeof(*sm));
}

/* y[0..ncols-1] = B * x[0..nrows-1] */
static void _hpcsf_sp_mul_b(const hpcsf_sparse_mat *sm, uint64_t *y, const uint64_t *x) {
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
static void _hpcsf_sp_mul_bt(const hpcsf_sparse_mat *sm, uint64_t *z, const uint64_t *y) {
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
uint64_t *hpcsf_block_lanczos(const hpcsf_sparse_mat *sm, uint64_t *valid_mask_out, bool verbose) {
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
bool hpcsf_linalg_selftest(void) {
    const uint32_t n = 3000;
    const uint32_t m = 2950;
    const uint32_t w = 16; /* 16 random entries per row */
    hpcsf_sparse_mat sm;
    sm.nrows = n;
    sm.ncols = m;
    sm.col_off = (uint32_t *)malloc((size_t)(n + 1) * sizeof(uint32_t));
    sm.col_idx = (uint32_t *)malloc((size_t)n * w * sizeof(uint32_t));
    if (!sm.col_off || !sm.col_idx) {
        hpcsf_spmat_free(&sm);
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
    uint64_t *sol = hpcsf_block_lanczos(&sm, &valid, false);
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
    hpcsf_spmat_free(&sm);
    return ok;
}
