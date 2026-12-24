#include "gnfs.h"
#include "linalg.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Compare normalized relation coverage on identical short runs, not
 * just the raw number of smooth relations (factor base sizes can differ).
 * The pilot relations are deliberately discarded; the main sieve restarts. */
static bool _select_pilot(hpcsf_gnfs_poly *out, const hpcsf_value *n,
                          const hpcsf_prime_table *pt, const hpcsf_gnfs_params *cfg) {
    enum { CAP = 4, PILOT_LINES = 128 };
    hpcsf_gnfs_poly *candidates = calloc(CAP, sizeof(*candidates));
    if (!candidates) return false;
    double score[CAP];
    uint32_t count = hpcsf_gnfs_poly_shortlist(candidates, score, CAP, n,
        cfg->degree, cfg->sieve_a, cfg->b_max, cfg->ba);
    uint32_t best = UINT32_MAX, best_rows = 0, best_cols = 1;
    hpcsf_gnfs_sieve_params sp = {
        cfg->sieve_a, cfg->b_max < PILOT_LINES ? cfg->b_max : PILOT_LINES,
        UINT32_MAX, cfg->skip_p, cfg->r_slack, cfg->a_slack, false,
        cfg->rational_lp && cfg->br <= 1500000u ? cfg->br*16u : 0,
        cfg->algebraic_lp && cfg->ba <= 1500000u ? cfg->ba*16u : 0
    };
    double started = hpcsf_now_sec();
    for (uint32_t i = 0; i < count; i++) {
        if (!hpcsf_gnfs_sqrt_preflight(&candidates[i], pt, cfg->sqrt_mode, false)) continue;
        hpcsf_gnfs_fb fb;
        if (!hpcsf_gnfs_fb_build(&fb, &candidates[i], pt, cfg->br, cfg->ba, cfg->n_qc)) continue;
        uint32_t cols = 1u + fb.rfb_len + fb.afb_len + fb.qcb_len;
        hpcsf_gnfs_rel_set rs;
        bool ok = hpcsf_gnfs_line_sieve(&rs, &candidates[i], &fb, &sp);
        hpcsf_gnfs_fb_free(&fb);
        if (!ok) continue;
        uint64_t lp_cols = (uint64_t)rs.lp_distinct + (uint64_t)rs.alp_distinct;
        uint32_t rows = (uint64_t)rs.len > lp_cols ? (uint32_t)((uint64_t)rs.len - lp_cols) : 0u;
        hpcsf_gnfs_rel_set_free(&rs);
        if (cfg->verbose) {
            char m[HPCSF_MAX_BITS / 3 + 3];
            printf("[GNFS pilot] candidate=%u m=%s score=%.3f coverage=%u/%u lines=%u\n",
                   i, hpcsf_to_dec(&candidates[i].m, m, sizeof(m)), score[i], rows, cols, sp.b_max);
        }
        if (best == UINT32_MAX || (uint64_t)rows*best_cols > (uint64_t)best_rows*cols) {
            best = i; best_rows = rows; best_cols = cols;
        }
    }
    if (best != UINT32_MAX) {
        *out = candidates[best];
        if (cfg->verbose) printf("[GNFS pilot] selected=%u/%u time=%.3fs\n",
             best, count, hpcsf_now_sec()-started);
    }
    free(candidates);
    return best != UINT32_MAX;
}

bool hpcsf_gnfs_factor(hpcsf_value *factor_out,
                       const hpcsf_value *n,
                       const hpcsf_prime_table *pt,
                       const hpcsf_gnfs_params *params) {
    if (!factor_out || !n || !pt) return false;

    hpcsf_gnfs_params cfg;
    if (params) {
        cfg = *params;
    } else {
        memset(&cfg, 0, sizeof(cfg));
        cfg.n_qc = 32;
        cfg.skip_p = 32;
        cfg.r_slack = 24;
        cfg.a_slack = 24;
    }
    if (cfg.n_qc == 0) cfg.n_qc = 32;
    if (cfg.br == 0) cfg.br = 10000;
    if (cfg.ba == 0) cfg.ba = 10000;
    if (cfg.sieve_a <= 0) cfg.sieve_a = 16384;
    if (cfg.b_max == 0) cfg.b_max = 400;

    double t0 = hpcsf_now_sec();

    /* 1. Polynomial selection */
    hpcsf_gnfs_poly poly;
    double score_before = 0.0, score_after = 0.0;
    bool selected = cfg.pilot_poly
        ? _select_pilot(&poly, n, pt, &cfg)
        : cfg.scored_poly
        ? hpcsf_gnfs_poly_select_scored(&poly, n, cfg.degree, cfg.sieve_a, cfg.b_max, cfg.ba, &score_before, &score_after)
        : hpcsf_gnfs_poly_select_base_m(&poly, n, cfg.degree);
    if (!selected) {
        if (cfg.verbose) printf("[GNFS] no monic base-m candidate with an inert-prime witness\n");
        return false;
    }
    if (cfg.verbose) {
        if (cfg.scored_poly && !cfg.pilot_poly && poly.degree == 3 && hpcsf_bitlen(&poly.m) <= 64)
            printf("[GNFS] cubic score (lower better): %.3f -> %.3f\n", score_before, score_after);
        char buf[HPCSF_MAX_BITS / 3 + 3];
        printf("[GNFS] poly degree=%d selected (verified f(m)==N), m=%s\n",
               poly.degree, hpcsf_to_dec(&poly.m, buf, sizeof(buf)));
        for (int i = 0; i <= poly.degree; i++)
            printf("[GNFS] c[%d]=%s\n", i, hpcsf_to_dec(&poly.coeff[i], buf, sizeof(buf)));
        fflush(stdout);
    }

    if (!hpcsf_gnfs_sqrt_preflight(&poly, pt, cfg.sqrt_mode, cfg.verbose)) return false;

    /* 2. Factor bases + quadratic characters */
    hpcsf_gnfs_fb fb;
    if (!hpcsf_gnfs_fb_build(&fb, &poly, pt, cfg.br, cfg.ba, cfg.n_qc)) {
        return false;
    }
    uint32_t ncols = 1u + fb.rfb_len + fb.afb_len + fb.qcb_len;
    uint32_t target_rels = ncols + 128u;
    if (cfg.verbose) {
        printf("[GNFS] FB: rfb=%u afb=%u qc=%u (ncols=%u, target=%u)\n",
               fb.rfb_len, fb.afb_len, fb.qcb_len, ncols, target_rels);
        fflush(stdout);
    }

    /* 3. Line sieving */
    hpcsf_gnfs_sieve_params sp;
    memset(&sp, 0, sizeof(sp));
    sp.sieve_a = cfg.sieve_a;
    sp.b_max = cfg.b_max;
    sp.target_rels = target_rels;
    sp.skip_p = cfg.skip_p;
    sp.r_slack = cfg.r_slack;
    sp.a_slack = cfg.a_slack;
    sp.verbose = cfg.verbose;
    sp.rational_lp_bound = cfg.rational_lp && cfg.br <= 1500000u ? cfg.br*16u : 0;
    sp.algebraic_lp_bound = cfg.algebraic_lp && cfg.ba <= 1500000u ? cfg.ba*16u : 0;

    double sieve_started = hpcsf_now_sec();
    hpcsf_gnfs_rel_set rs;
    if (!hpcsf_gnfs_line_sieve(&rs, &poly, &fb, &sp)) {
        hpcsf_gnfs_fb_free(&fb);
        return false;
    }
    if (cfg.verbose) printf("[GNFS] Relation collection time=%.6fs\n", hpcsf_now_sec() - sieve_started);
    if (!hpcsf_gnfs_promote_rational_lps(&rs, &fb, &poly) ||
        !hpcsf_gnfs_promote_algebraic_lps(&rs, &fb, &poly)) {
        hpcsf_gnfs_rel_set_free(&rs);
        hpcsf_gnfs_fb_free(&fb);
        return false;
    }
    ncols = 1u + fb.rfb_len + fb.afb_len + fb.qcb_len;
    /* A nominal row deficit does not rule out a nontrivial nullspace.
     * Even a matrix with more surviving columns than rows can be rank deficient. */
    if (rs.len == 0) {
        if (cfg.verbose) {
            printf("[GNFS] no relations: %u (columns=%u)\n", rs.len, ncols);
        }
        hpcsf_gnfs_rel_set_free(&rs);
        hpcsf_gnfs_fb_free(&fb);
        return false;
    }

    /* 4. Iterative singleton / empty-column filtering */
    uint32_t afb_base = 1u + fb.rfb_len;
    uint32_t qc_base = afb_base + fb.afb_len;

    uint8_t  *row_alive = (uint8_t *)malloc(rs.len);
    uint8_t  *col_alive = (uint8_t *)malloc(ncols);
    uint32_t *col_wt    = (uint32_t *)malloc((size_t)ncols * sizeof(uint32_t));
    uint32_t *col_map   = (uint32_t *)malloc((size_t)ncols * sizeof(uint32_t));
    if (!row_alive || !col_alive || !col_wt || !col_map) {
        free(row_alive); free(col_alive); free(col_wt); free(col_map);
        hpcsf_gnfs_rel_set_free(&rs);
        hpcsf_gnfs_fb_free(&fb);
        return false;
    }
    memset(row_alive, 1, rs.len);
    memset(col_alive, 1, ncols);

    uint32_t nactive = rs.len;
    bool changed = true;
    while (changed) {
        changed = false;
        memset(col_wt, 0, (size_t)ncols * sizeof(uint32_t));

        for (uint32_t r = 0; r < rs.len; r++) {
            if (!row_alive[r]) continue;
            const hpcsf_gnfs_rel *rel = &rs.rels[r];
            if (rel->r_neg && col_alive[0]) col_wt[0]++;
            for (uint32_t i = 0; i < rel->rfb_n; i++) {
                uint32_t c = 1u + rel->rfb_idx[i];
                if (col_alive[c]) col_wt[c]++;
            }
            for (uint32_t i = 0; i < rel->afb_n; i++) {
                uint32_t c = afb_base + rel->afb_idx[i];
                if (col_alive[c]) col_wt[c]++;
            }
            for (uint32_t k = 0; k < fb.qcb_len; k++) {
                if ((rel->qc_mask & (1ULL << k)) && col_alive[qc_base + k]) {
                    col_wt[qc_base + k]++;
                }
            }
        }

        /* Drop empty columns */
        for (uint32_t c = 0; c < ncols; c++) {
            if (col_alive[c] && col_wt[c] == 0) {
                col_alive[c] = 0;
                changed = true;
            }
        }

        /* Drop rows containing any singleton column (weight == 1) */
        for (uint32_t r = 0; r < rs.len; r++) {
            if (!row_alive[r]) continue;
            const hpcsf_gnfs_rel *rel = &rs.rels[r];
            bool drop = (rel->r_neg && col_alive[0] && col_wt[0] == 1);
            for (uint32_t i = 0; !drop && i < rel->rfb_n; i++) {
                uint32_t c = 1u + rel->rfb_idx[i];
                if (col_alive[c] && col_wt[c] == 1) drop = true;
            }
            for (uint32_t i = 0; !drop && i < rel->afb_n; i++) {
                uint32_t c = afb_base + rel->afb_idx[i];
                if (col_alive[c] && col_wt[c] == 1) drop = true;
            }
            for (uint32_t k = 0; !drop && k < fb.qcb_len; k++) {
                if ((rel->qc_mask & (1ULL << k)) &&
                    col_alive[qc_base + k] &&
                    col_wt[qc_base + k] == 1) {
                    drop = true;
                }
            }
            if (drop) {
                row_alive[r] = 0;
                nactive--;
                changed = true;
            }
        }
    }

    uint32_t ncols_eff = 0;
    for (uint32_t c = 0; c < ncols; c++) {
        col_map[c] = col_alive[c] ? ncols_eff++ : UINT32_MAX;
    }
    if (cfg.verbose) {
        printf("[LA] Singleton filter: %ux%u -> %ux%u\n", rs.len, ncols, nactive, ncols_eff);
        fflush(stdout);
    }

    free(col_alive);
    free(col_wt);

    if (nactive == 0 || ncols_eff == 0) {
        if (cfg.verbose) printf("[GNFS] no nonempty filtered matrix\n");
        free(row_alive);
        free(col_map);
        hpcsf_gnfs_rel_set_free(&rs);
        hpcsf_gnfs_fb_free(&fb);
        return false;
    }

    /* 5. Build compact sparse CSR matrix for shared 64-wide Block Lanczos */
    uint32_t *row_map = (uint32_t *)malloc((size_t)nactive * sizeof(uint32_t));
    hpcsf_sparse_mat sm;
    sm.nrows = nactive;
    sm.ncols = ncols_eff;
    sm.col_off = (uint32_t *)malloc((size_t)(nactive + 1u) * sizeof(uint32_t));

    size_t nnz_est = 0;
    for (uint32_t r = 0; r < rs.len; r++) {
        if (!row_alive[r]) continue;
        nnz_est += (rs.rels[r].r_neg ? 1u : 0u);
        nnz_est += rs.rels[r].rfb_n;
        nnz_est += rs.rels[r].afb_n;
        nnz_est += fb.qcb_len;
    }
    sm.col_idx = (uint32_t *)malloc(nnz_est * sizeof(uint32_t));
    if (!row_map || !sm.col_off || !sm.col_idx) {
        free(row_map);
        free(row_alive);
        free(col_map);
        hpcsf_spmat_free(&sm);
        hpcsf_gnfs_rel_set_free(&rs);
        hpcsf_gnfs_fb_free(&fb);
        return false;
    }

    size_t pos = 0;
    uint32_t ar = 0;
    for (uint32_t r = 0; r < rs.len; r++) {
        if (!row_alive[r]) continue;
        row_map[ar] = r;
        sm.col_off[ar] = (uint32_t)pos;
        const hpcsf_gnfs_rel *rel = &rs.rels[r];

        if (rel->r_neg && col_map[0] != UINT32_MAX) {
            sm.col_idx[pos++] = col_map[0];
        }
        for (uint32_t i = 0; i < rel->rfb_n; i++) {
            uint32_t mc = col_map[1u + rel->rfb_idx[i]];
            if (mc != UINT32_MAX) sm.col_idx[pos++] = mc;
        }
        for (uint32_t i = 0; i < rel->afb_n; i++) {
            uint32_t mc = col_map[afb_base + rel->afb_idx[i]];
            if (mc != UINT32_MAX) sm.col_idx[pos++] = mc;
        }
        for (uint32_t k = 0; k < fb.qcb_len; k++) {
            if (rel->qc_mask & (1ULL << k)) {
                uint32_t mc = col_map[qc_base + k];
                if (mc != UINT32_MAX) sm.col_idx[pos++] = mc;
            }
        }
        ar++;
    }
    sm.col_off[nactive] = (uint32_t)pos;

    free(row_alive);
    free(col_map);

    uint64_t valid = 0;
    uint64_t *sol = hpcsf_block_lanczos(&sm, &valid, cfg.verbose);
    hpcsf_spmat_free(&sm);

    bool found = false;
    if (sol && valid) {
        uint32_t *dep = (uint32_t *)malloc((size_t)nactive * sizeof(uint32_t));
        if (dep) {
            for (int bit = 0; bit < 64 && !found; bit++) {
                uint64_t mask = 1ULL << bit;
                if (!(valid & mask)) continue;
                uint32_t ndep = 0;
                for (uint32_t r = 0; r < nactive; r++) {
                    if (sol[r] & mask) dep[ndep++] = row_map[r];
                }
                if (ndep == 0) continue;
                found = hpcsf_gnfs_extract_factor_ex(factor_out, n, &poly, &fb, pt, &rs, dep, ndep, cfg.sqrt_mode, cfg.sqrt_threads);
            }
            free(dep);
        }
    }
    free(sol);
    free(row_map);

    if (cfg.verbose) {
        printf("[GNFS] finished in %.3fs (found=%s)\n", hpcsf_now_sec() - t0, found ? "yes" : "no");
        fflush(stdout);
    }

    hpcsf_gnfs_rel_set_free(&rs);
    hpcsf_gnfs_fb_free(&fb);
    return found;
}

bool hpcsf_gnfs_selftest(void) {
    if (!hpcsf_gnfs_poly_selftest()) return false;
    /* Fast structural verification of poly selection + FB + QC */
    hpcsf_value n;
    if (!hpcsf_from_str(&n, "1000000000000000000000000000000000000000039")) {
        return false;
    }
    hpcsf_gnfs_poly poly;
    if (!hpcsf_gnfs_poly_select_base_m(&poly, &n, 3)) return false;
    if (!hpcsf_gnfs_poly_verify(&poly, &n)) return false;

    hpcsf_prime_table pt;
    if (!hpcsf_primes_init(&pt, 5000)) return false;

    hpcsf_gnfs_fb fb;
    bool ok = hpcsf_gnfs_fb_build(&fb, &poly, &pt, 1000, 1000, 16);
    if (ok) ok = (fb.rfb_len > 0 && fb.afb_len > 0 && fb.qcb_len == 16);

    hpcsf_gnfs_fb_free(&fb);
    hpcsf_primes_free(&pt);
    return ok;
}
