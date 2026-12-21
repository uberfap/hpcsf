#include "gnfs_fb.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

static uint8_t _hpcsf_quant_logp(uint32_t p) {
    double v = log2((double)p) * 4.0 + 0.5;
    if (v < 1.0) return 1u;
    if (v > 255.0) return 255u;
    return (uint8_t)v;
}

/* --------------------------------------------------------------------------
 * Small polynomial arithmetic over F_p for Cantor-Zassenhaus root finding
 * -------------------------------------------------------------------------- */
typedef struct {
    int deg;
    uint64_t c[HPCSF_GNFS_MAX_DEG + 1];
} fp_poly;

static void _fp_trim(fp_poly *a) {
    while (a->deg >= 0 && a->c[a->deg] == 0) a->deg--;
}

static uint64_t _fp_add(uint64_t a, uint64_t b, uint64_t p) {
    uint64_t s = a + b;
    return (s >= p) ? s - p : s;
}

static uint64_t _fp_sub(uint64_t a, uint64_t b, uint64_t p) {
    return (a >= b) ? a - b : a + p - b;
}

static void _fp_mod(fp_poly *a, const fp_poly *m, uint64_t p) {
    _fp_trim(a);
    if (a->deg < m->deg) return;
    uint64_t inv_lc = hpcsf_u64_modinv(m->c[m->deg], p);
    while (a->deg >= m->deg) {
        int shift = a->deg - m->deg;
        uint64_t factor = hpcsf_u64_mulmod(a->c[a->deg], inv_lc, p);
        for (int i = 0; i <= m->deg; i++) {
            uint64_t t = hpcsf_u64_mulmod(factor, m->c[i], p);
            a->c[i + shift] = _fp_sub(a->c[i + shift], t, p);
        }
        a->c[a->deg] = 0;
        _fp_trim(a);
    }
}

static void _fp_mulmod(fp_poly *out, const fp_poly *a, const fp_poly *b,
                       const fp_poly *m, uint64_t p) {
    uint64_t tmp[2 * HPCSF_GNFS_MAX_DEG + 2];
    memset(tmp, 0, sizeof(tmp));
    for (int i = 0; i <= a->deg; i++) {
        if (a->c[i] == 0) continue;
        for (int j = 0; j <= b->deg; j++) {
            uint64_t prod = hpcsf_u64_mulmod(a->c[i], b->c[j], p);
            tmp[i + j] = _fp_add(tmp[i + j], prod, p);
        }
    }
    int deg = (a->deg >= 0 && b->deg >= 0) ? (a->deg + b->deg) : -1;
    while (deg >= m->deg) {
        if (tmp[deg] != 0) {
            uint64_t inv_lc = hpcsf_u64_modinv(m->c[m->deg], p);
            uint64_t factor = hpcsf_u64_mulmod(tmp[deg], inv_lc, p);
            int shift = deg - m->deg;
            for (int i = 0; i <= m->deg; i++) {
                uint64_t t = hpcsf_u64_mulmod(factor, m->c[i], p);
                tmp[i + shift] = _fp_sub(tmp[i + shift], t, p);
            }
            tmp[deg] = 0;
        }
        deg--;
    }
    memset(out, 0, sizeof(*out));
    out->deg = deg;
    for (int i = 0; i <= deg; i++) out->c[i] = tmp[i];
    _fp_trim(out);
}

static void _fp_powmod(fp_poly *out, const fp_poly *base, uint64_t exp,
                       const fp_poly *m, uint64_t p) {
    fp_poly res, cur;
    memset(&res, 0, sizeof(res));
    res.deg = 0;
    res.c[0] = 1;
    cur = *base;
    _fp_mod(&cur, m, p);
    while (exp > 0) {
        if (exp & 1ULL) _fp_mulmod(&res, &res, &cur, m, p);
        exp >>= 1;
        if (exp > 0) _fp_mulmod(&cur, &cur, &cur, m, p);
    }
    *out = res;
}

static void _fp_gcd(fp_poly *out, fp_poly a, fp_poly b, uint64_t p) {
    _fp_trim(&a);
    _fp_trim(&b);
    while (b.deg >= 0) {
        _fp_mod(&a, &b, p);
        fp_poly t = a; a = b; b = t;
    }
    if (a.deg >= 0 && a.c[a.deg] != 1) {
        uint64_t inv = hpcsf_u64_modinv(a.c[a.deg], p);
        for (int i = 0; i <= a.deg; i++) {
            a.c[i] = hpcsf_u64_mulmod(a.c[i], inv, p);
        }
    }
    *out = a;
}

static void _fp_find_roots_rec(const fp_poly *f, uint64_t p,
                               hpcsf_rng *rng, uint32_t *roots, int *nroots) {
    if (f->deg <= 0) return;
    if (f->deg == 1) {
        /* f(x) = c0 + c1*x => x = -c0 * c1^-1 mod p */
        uint64_t inv = hpcsf_u64_modinv(f->c[1], p);
        uint64_t r = hpcsf_u64_mulmod(p - f->c[0], inv, p);
        roots[(*nroots)++] = (uint32_t)r;
        return;
    }
    if (p == 2) {
        for (uint32_t x = 0; x < 2; x++) {
            uint64_t val = 0;
            for (int i = f->deg; i >= 0; i--) val = (val * x + f->c[i]) % 2;
            if (val == 0) roots[(*nroots)++] = x;
        }
        return;
    }

    for (int attempt = 0; attempt < 64; attempt++) {
        uint64_t a = hpcsf_rng_range(rng, 0, p);
        fp_poly base;
        memset(&base, 0, sizeof(base));
        base.deg = 1;
        base.c[0] = a;
        base.c[1] = 1;

        fp_poly g;
        _fp_powmod(&g, &base, (p - 1) / 2, f, p);
        g.c[0] = _fp_sub(g.c[0], 1, p);
        _fp_trim(&g);

        fp_poly d;
        _fp_gcd(&d, *f, g, p);
        if (d.deg > 0 && d.deg < f->deg) {
            fp_poly q;
            memset(&q, 0, sizeof(q));
            /* Polynomial division q = f / d */
            fp_poly rem = *f;
            uint64_t inv_lc = hpcsf_u64_modinv(d.c[d.deg], p);
            q.deg = rem.deg - d.deg;
            while (rem.deg >= d.deg) {
                int sh = rem.deg - d.deg;
                uint64_t coef = hpcsf_u64_mulmod(rem.c[rem.deg], inv_lc, p);
                q.c[sh] = coef;
                for (int i = 0; i <= d.deg; i++) {
                    uint64_t t = hpcsf_u64_mulmod(coef, d.c[i], p);
                    rem.c[i + sh] = _fp_sub(rem.c[i + sh], t, p);
                }
                rem.c[rem.deg] = 0;
                _fp_trim(&rem);
            }
            _fp_find_roots_rec(&d, p, rng, roots, nroots);
            _fp_find_roots_rec(&q, p, rng, roots, nroots);
            return;
        }
    }
}

static int _poly_roots_mod_p(const hpcsf_gnfs_poly *poly, uint32_t p,
                             hpcsf_rng *rng, uint32_t *roots) {
    /* Fast brute-force for tiny primes */
    if (p <= 64) {
        int n = 0;
        for (uint32_t x = 0; x < p; x++) {
            if (hpcsf_gnfs_poly_eval_mod_u64(poly, x, p) == 0) {
                roots[n++] = x;
            }
        }
        return n;
    }

    fp_poly f;
    memset(&f, 0, sizeof(f));
    f.deg = poly->degree;
    for (int i = 0; i <= poly->degree; i++) {
        f.c[i] = hpcsf_mod_u64(&poly->coeff[i], p);
    }
    _fp_trim(&f);
    if (f.deg <= 0) return 0;

    /* Make monic */
    uint64_t inv = hpcsf_u64_modinv(f.c[f.deg], p);
    for (int i = 0; i <= f.deg; i++) {
        f.c[i] = hpcsf_u64_mulmod(f.c[i], inv, p);
    }

    /* g(x) = gcd(f(x), x^p - x) */
    fp_poly xpoly, xp;
    memset(&xpoly, 0, sizeof(xpoly));
    xpoly.deg = 1;
    xpoly.c[1] = 1;
    _fp_powmod(&xp, &xpoly, p, &f, p);
    if (xp.deg < 1) xp.deg = 1;
    xp.c[1] = _fp_sub(xp.c[1], 1, p);
    _fp_trim(&xp);

    fp_poly g;
    _fp_gcd(&g, f, xp, p);
    int nroots = 0;
    _fp_find_roots_rec(&g, p, rng, roots, &nroots);
    return nroots;
}

bool hpcsf_gnfs_fb_build(hpcsf_gnfs_fb *fb,
                         const hpcsf_gnfs_poly *poly,
                         const hpcsf_prime_table *pt,
                         uint32_t br, uint32_t ba, uint32_t n_qc) {
    if (!fb || !poly || !pt || n_qc > 64) return false;
    memset(fb, 0, sizeof(*fb));

    uint32_t rfb_cap = 256, afb_cap = 512;
    fb->rfb = (hpcsf_gnfs_rfb_entry *)malloc((size_t)rfb_cap * sizeof(*fb->rfb));
    fb->afb = (hpcsf_gnfs_afb_entry *)malloc((size_t)afb_cap * sizeof(*fb->afb));
    fb->qcb = (n_qc > 0) ? (hpcsf_gnfs_qc_entry *)malloc((size_t)n_qc * sizeof(*fb->qcb)) : NULL;
    if (!fb->rfb || !fb->afb || (n_qc > 0 && !fb->qcb)) {
        hpcsf_gnfs_fb_free(fb);
        return false;
    }

    hpcsf_rng rng;
    hpcsf_rng_seed(&rng, 0x9E3779B97F4A7C15ULL);
    uint32_t roots[HPCSF_GNFS_MAX_DEG];

    for (size_t i = 0; i < pt->count; i++) {
        uint32_t p = pt->primes[i];

        if (p <= br) {
            if (fb->rfb_len == rfb_cap) {
                rfb_cap *= 2;
                hpcsf_gnfs_rfb_entry *np = (hpcsf_gnfs_rfb_entry *)realloc(
                    fb->rfb, (size_t)rfb_cap * sizeof(*fb->rfb));
                if (!np) { hpcsf_gnfs_fb_free(fb); return false; }
                fb->rfb = np;
            }
            fb->rfb[fb->rfb_len].p = p;
            fb->rfb[fb->rfb_len].r = (uint32_t)hpcsf_mod_u64(&poly->m, p);
            fb->rfb[fb->rfb_len].logp = _hpcsf_quant_logp(p);
            fb->rfb_len++;
        }

        if (p <= ba) {
            int nr = _poly_roots_mod_p(poly, p, &rng, roots);
            uint8_t lp = _hpcsf_quant_logp(p);
            for (int k = 0; k < nr; k++) {
                if (fb->afb_len == afb_cap) {
                    afb_cap *= 2;
                    hpcsf_gnfs_afb_entry *np = (hpcsf_gnfs_afb_entry *)realloc(
                        fb->afb, (size_t)afb_cap * sizeof(*fb->afb));
                    if (!np) { hpcsf_gnfs_fb_free(fb); return false; }
                    fb->afb = np;
                }
                fb->afb[fb->afb_len].p = p;
                fb->afb[fb->afb_len].r = roots[k];
                fb->afb[fb->afb_len].logp = lp;
                fb->afb_len++;
            }
        } else if (fb->qcb_len < n_qc) {
            int nr = _poly_roots_mod_p(poly, p, &rng, roots);
            for (int k = 0; k < nr && fb->qcb_len < n_qc; k++) {
                uint64_t df = hpcsf_gnfs_poly_deriv_mod_u64(poly, roots[k], p);
                if (df != 0) {
                    fb->qcb[fb->qcb_len].q = p;
                    fb->qcb[fb->qcb_len].s = roots[k];
                    fb->qcb_len++;
                }
            }
        }

        if (p > br && p > ba && fb->qcb_len >= n_qc) break;
    }

    return true;
}

void hpcsf_gnfs_fb_free(hpcsf_gnfs_fb *fb) {
    if (!fb) return;
    free(fb->rfb);
    free(fb->afb);
    free(fb->qcb);
    memset(fb, 0, sizeof(*fb));
}
