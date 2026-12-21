#include "gnfs.h"
#include "linalg.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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
    if (!hpcsf_gnfs_poly_select_base_m(&poly, n, cfg.degree)) {
        return false;
    }
    if (cfg.verbose) {
        printf("[GNFS] poly degree=%d selected (verified f(m)==N)\n", poly.degree);
        fflush(stdout);
    }

    /* 2. Factor bases + quadratic characters */
    hpcsf_gnfs_fb fb;
    if (!hpcsf_gnfs_fb_build(&fb, &poly, pt, cfg.br, cfg.ba, cfg.n_qc)) {
        return false;
    }
    uint32_t ncols = 1u + fb.rfb_len + fb.afb_len + fb.qcb_len;
    uint32_t target_rels = ncols + 64u;
    if (cfg.verbose) {
        printf("[GNFS] FB: rfb=%u afb=%u qc=%u (ncols=%u, target=%u)\n",
               fb.rfb_len, fb.afb_len, fb.qcb_len, ncols, target_rels);
        fflush(stdout);
    }

    /* 3. Line sieving */
    hpcsf_gnfs_sieve_params sp;
    sp.sieve_a = cfg.sieve_a;
    sp.b_max = cfg.b_max;
    sp.target_rels = target_rels;
    sp.skip_p = cfg.skip_p;
    sp.r_slack = cfg.r_slack;
    sp.a_slack = cfg.a_slack;
    sp.verbose = cfg.verbose;

    hpcsf_gnfs_rel_set rs;
    if (!hpcsf_gnfs_line_sieve(&rs, &poly, &fb, &sp)) {
        hpcsf_gnfs_fb_free(&fb);
        return false;
    }
    if (rs.len <= ncols) {
        if (cfg.verbose) {
            printf("[GNFS] insufficient relations: %u <= %u\n", rs.len, ncols);
        }
        hpcsf_gnfs_rel_set_free(&rs);
        hpcsf_gnfs_fb_free(&fb);
        return false;
    }

    /* 4. Build sparse CSR matrix for shared 64-wide Block Lanczos */
    hpcsf_sparse_mat sm;
    sm.nrows = rs.len;
    sm.ncols = ncols;
    sm.col_off = (uint32_t *)malloc((size_t)(rs.len + 1u) * sizeof(uint32_t));
    size_t nnz_est = 0;
    for (uint32_t r = 0; r < rs.len; r++) {
        nnz_est += (rs.rels[r].r_neg ? 1u : 0u);
        nnz_est += rs.rels[r].rfb_n;
        nnz_est += rs.rels[r].afb_n;
        nnz_est += fb.qcb_len;
    }
    sm.col_idx = (uint32_t *)malloc(nnz_est * sizeof(uint32_t));
    if (!sm.col_off || !sm.col_idx) {
        hpcsf_spmat_free(&sm);
        hpcsf_gnfs_rel_set_free(&rs);
        hpcsf_gnfs_fb_free(&fb);
        return false;
    }

    size_t pos = 0;
    uint32_t afb_base = 1u + fb.rfb_len;
    uint32_t qc_base = afb_base + fb.afb_len;
    for (uint32_t r = 0; r < rs.len; r++) {
        sm.col_off[r] = (uint32_t)pos;
        const hpcsf_gnfs_rel *rel = &rs.rels[r];
        if (rel->r_neg) sm.col_idx[pos++] = 0u;
        for (uint32_t i = 0; i < rel->rfb_n; i++) {
            sm.col_idx[pos++] = 1u + rel->rfb_idx[i];
        }
        for (uint32_t i = 0; i < rel->afb_n; i++) {
            sm.col_idx[pos++] = afb_base + rel->afb_idx[i];
        }
        for (uint32_t k = 0; k < fb.qcb_len; k++) {
            if (rel->qc_mask & (1ULL << k)) {
                sm.col_idx[pos++] = qc_base + k;
            }
        }
    }
    sm.col_off[rs.len] = (uint32_t)pos;

    uint64_t valid = 0;
    uint64_t *sol = hpcsf_block_lanczos(&sm, &valid, cfg.verbose);
    hpcsf_spmat_free(&sm);

    bool found = false;
    if (sol && valid) {
        uint32_t *dep = (uint32_t *)malloc((size_t)rs.len * sizeof(uint32_t));
        if (dep) {
            for (int bit = 0; bit < 64 && !found; bit++) {
                uint64_t mask = 1ULL << bit;
                if (!(valid & mask)) continue;
                uint32_t ndep = 0;
                for (uint32_t r = 0; r < rs.len; r++) {
                    if (sol[r] & mask) dep[ndep++] = r;
                }
                if (ndep == 0) continue;
                found = hpcsf_gnfs_extract_factor(factor_out, n, &poly, &fb, pt, &rs, dep, ndep);
            }
            free(dep);
        }
    }
    free(sol);

    if (cfg.verbose) {
        printf("[GNFS] finished in %.3fs (found=%s)\n", hpcsf_now_sec() - t0, found ? "yes" : "no");
        fflush(stdout);
    }

    hpcsf_gnfs_rel_set_free(&rs);
    hpcsf_gnfs_fb_free(&fb);
    return found;
}

bool hpcsf_gnfs_selftest(void) {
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
