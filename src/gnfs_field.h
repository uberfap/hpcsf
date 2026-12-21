#ifndef HPCSF_GNFS_FIELD_H
#define HPCSF_GNFS_FIELD_H

/* Internal finite-field arithmetic shared by selection and square roots. */
#include "gnfs_poly.h"
#include "modmath.h"
#include <string.h>

typedef struct {
    int deg;
    uint64_t c[HPCSF_GNFS_MAX_DEG + 1];
} gf_poly;

static inline void _gf_trim(gf_poly *a) {
    while (a->deg >= 0 && a->c[a->deg] == 0) a->deg--;
}

static inline uint64_t _gf_add(uint64_t a, uint64_t b, uint64_t p) {
    uint64_t s = a + b;
    return (s >= p) ? s - p : s;
}

static inline uint64_t _gf_sub(uint64_t a, uint64_t b, uint64_t p) {
    return (a >= b) ? a - b : a + p - b;
}

static inline void _gf_mod(gf_poly *a, const gf_poly *m, uint64_t p) {
    _gf_trim(a);
    if (a->deg < m->deg) return;
    uint64_t inv_lc = hpcsf_u64_modinv(m->c[m->deg], p);
    while (a->deg >= m->deg) {
        int sh = a->deg - m->deg;
        uint64_t coef = hpcsf_u64_mulmod(a->c[a->deg], inv_lc, p);
        for (int i = 0; i <= m->deg; i++) {
            uint64_t t = hpcsf_u64_mulmod(coef, m->c[i], p);
            a->c[i + sh] = _gf_sub(a->c[i + sh], t, p);
        }
        a->c[a->deg] = 0;
        _gf_trim(a);
    }
}

static inline void _gf_mulmod(gf_poly *out, const gf_poly *a, const gf_poly *b,
                       const gf_poly *m, uint64_t p) {
    uint64_t tmp[2 * HPCSF_GNFS_MAX_DEG + 2];
    memset(tmp, 0, sizeof(tmp));
    for (int i = 0; i <= a->deg; i++) {
        if (a->c[i] == 0) continue;
        for (int j = 0; j <= b->deg; j++) {
            uint64_t prod = hpcsf_u64_mulmod(a->c[i], b->c[j], p);
            tmp[i + j] = _gf_add(tmp[i + j], prod, p);
        }
    }
    int deg = (a->deg >= 0 && b->deg >= 0) ? (a->deg + b->deg) : -1;
    uint64_t inv_lc = hpcsf_u64_modinv(m->c[m->deg], p);
    while (deg >= m->deg) {
        if (tmp[deg] != 0) {
            uint64_t coef = hpcsf_u64_mulmod(tmp[deg], inv_lc, p);
            int sh = deg - m->deg;
            for (int i = 0; i <= m->deg; i++) {
                uint64_t t = hpcsf_u64_mulmod(coef, m->c[i], p);
                tmp[i + sh] = _gf_sub(tmp[i + sh], t, p);
            }
            tmp[deg] = 0;
        }
        deg--;
    }
    memset(out, 0, sizeof(*out));
    out->deg = deg;
    for (int i = 0; i <= deg; i++) out->c[i] = tmp[i];
    _gf_trim(out);
}

static inline void _gf_powmod(gf_poly *out, const gf_poly *base, const hpcsf_value *exp,
                       const gf_poly *m, uint64_t p) {
    gf_poly res, cur;
    memset(&res, 0, sizeof(res));
    res.deg = 0;
    res.c[0] = 1;
    cur = *base;
    _gf_mod(&cur, m, p);
    int nbits = hpcsf_bitlen(exp);
    for (int i = 0; i < nbits; i++) {
        if (hpcsf_get_bit(exp, i)) {
            _gf_mulmod(&res, &res, &cur, m, p);
        }
        if (i + 1 < nbits) {
            _gf_mulmod(&cur, &cur, &cur, m, p);
        }
    }
    *out = res;
}

static inline void _gf_gcd(gf_poly *out, gf_poly a, gf_poly b, uint64_t p) {
    _gf_trim(&a);
    _gf_trim(&b);
    while (b.deg >= 0) {
        _gf_mod(&a, &b, p);
        gf_poly t = a; a = b; b = t;
    }
    if (a.deg >= 0 && a.c[a.deg] != 1) {
        uint64_t inv = hpcsf_u64_modinv(a.c[a.deg], p);
        for (int i = 0; i <= a.deg; i++) {
            a.c[i] = hpcsf_u64_mulmod(a.c[i], inv, p);
        }
    }
    *out = a;
}

/* A reducible degree-d polynomial has a factor of degree <= d/2.
 * An irreducible factor of degree k divides x^(p^k)-x. Test each k. */
static inline bool _gf_is_irreducible(const gf_poly *f, uint64_t p) {
    int d = f->deg;
    if (d <= 0 || d > HPCSF_GNFS_MAX_DEG || !f->c[d] || p < 2) return false;
    if (d == 1) return true;

    gf_poly xpoly;
    memset(&xpoly, 0, sizeof(xpoly));
    xpoly.deg = 1;
    xpoly.c[1] = 1;

    gf_poly h = xpoly;
    hpcsf_value pv;
    hpcsf_set_u64(&pv, p);
    for (int k = 1; k <= d / 2; k++) {
        _gf_powmod(&h, &h, &pv, f, p);
        gf_poly diff = h;
        if (diff.deg < 1) diff.deg = 1;
        diff.c[1] = _gf_sub(diff.c[1], 1, p);
        _gf_trim(&diff);
        gf_poly g;
        _gf_gcd(&g, *f, diff, p);
        if (g.deg > 0) return false;
    }
    return true;
}

static inline void _gf_poly_at_prime(gf_poly *f, const hpcsf_gnfs_poly *poly, uint32_t p) {
    memset(f, 0, sizeof(*f));
    f->deg = poly->degree;
    for (int i = 0; i <= f->deg; i++) f->c[i] = hpcsf_mod_u64(&poly->coeff[i], p);
}

#endif
