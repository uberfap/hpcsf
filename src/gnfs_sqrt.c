#include "gnfs_sqrt.h"
#include "modmath.h"
#include <stdlib.h>
#include <string.h>

/* --------------------------------------------------------------------------
 * Rational side: X = prod (a_i - b_i * m) ^ (1/2) mod N
 * We compute X directly from the rational FB prime exponents:
 *   e_p = (sum of v_p(|a_i - b_i * m|)) / 2
 *   X = prod p^(e_p) mod N
 * -------------------------------------------------------------------------- */
bool hpcsf_gnfs_rational_sqrt(hpcsf_value *out_x,
                              const hpcsf_value *n,
                              const hpcsf_gnfs_poly *poly,
                              const hpcsf_gnfs_fb *fb,
                              const hpcsf_gnfs_rel_set *rs,
                              const uint32_t *rel_indices,
                              uint32_t n_rels) {
    if (!out_x || !n || !poly || !fb || !rs || !rel_indices || n_rels == 0) {
        return false;
    }

    uint32_t *exps = (uint32_t *)calloc(fb->rfb_len, sizeof(uint32_t));
    if (!exps) return false;

    for (uint32_t k = 0; k < n_rels; k++) {
        const hpcsf_gnfs_rel *rel = &rs->rels[rel_indices[k]];
        hpcsf_value rn;
        bool r_neg = false;
        hpcsf_gnfs_rational_norm(&rn, &r_neg, poly, rel->a, rel->b);
        for (uint32_t i = 0; i < fb->rfb_len; i++) {
            uint32_t p = fb->rfb[i].p;
            while (hpcsf_mod_u64(&rn, p) == 0) {
                (void)hpcsf_div_u64(&rn, &rn, p);
                exps[i]++;
            }
            if (hpcsf_is_one(&rn)) break;
        }
        if (!hpcsf_is_one(&rn)) {
            free(exps);
            return false;
        }
    }

    hpcsf_value acc, base, pw;
    hpcsf_set_u64(&acc, 1);
    for (uint32_t i = 0; i < fb->rfb_len; i++) {
        if (exps[i] & 1u) {
            free(exps);
            return false; /* not a square on the rational side */
        }
        uint32_t half_e = exps[i] >> 1;
        if (half_e == 0) continue;
        hpcsf_set_u64(&base, fb->rfb[i].p);
        hpcsf_powmod_u64(&pw, &base, (uint64_t)half_e, n);
        hpcsf_mulmod(&acc, &acc, &pw, n);
    }

    free(exps);
    hpcsf_copy(out_x, &acc);
    return true;
}

/* --------------------------------------------------------------------------
 * Finite field polynomial arithmetic in F_p[x] / (f(x)) for Couveignes sqrt
 * -------------------------------------------------------------------------- */
typedef struct {
    int deg;
    uint64_t c[HPCSF_GNFS_MAX_DEG + 1];
} gf_poly;

static void _gf_trim(gf_poly *a) {
    while (a->deg >= 0 && a->c[a->deg] == 0) a->deg--;
}

static uint64_t _gf_add(uint64_t a, uint64_t b, uint64_t p) {
    uint64_t s = a + b;
    return (s >= p) ? s - p : s;
}

static uint64_t _gf_sub(uint64_t a, uint64_t b, uint64_t p) {
    return (a >= b) ? a - b : a + p - b;
}

static void _gf_mod(gf_poly *a, const gf_poly *m, uint64_t p) {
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

static void _gf_mulmod(gf_poly *out, const gf_poly *a, const gf_poly *b,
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

static void _gf_powmod(gf_poly *out, const gf_poly *base, const hpcsf_value *exp,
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

static void _gf_gcd(gf_poly *out, gf_poly a, gf_poly b, uint64_t p) {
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

/* Rabin irreducibility test for f(x) in F_p[x] */
static bool _gf_is_irreducible(const gf_poly *f, uint64_t p) {
    int d = f->deg;
    if (d <= 0) return false;
    if (d == 1) return true;

    gf_poly xpoly;
    memset(&xpoly, 0, sizeof(xpoly));
    xpoly.deg = 1;
    xpoly.c[1] = 1;

    /* h = x^(p^k) mod f */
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

/* Compute square root of alpha in F_{p^d} = F_p[x] / (f(x)) using Tonelli-Shanks.
 * Returns true if alpha is a square and writes root to *out. */
static bool _gf_sqrt(gf_poly *out, const gf_poly *alpha, const gf_poly *f, uint64_t p) {
    if (alpha->deg < 0) {
        memset(out, 0, sizeof(*out));
        out->deg = -1;
        return true;
    }
    /* q = p^d */
    hpcsf_value q;
    hpcsf_set_u64(&q, 1);
    for (int i = 0; i < f->deg; i++) {
        hpcsf_mul_u64(&q, &q, p);
    }
    hpcsf_value qm1;
    hpcsf_sub_u64(&qm1, &q, 1);

    /* Legendry check: alpha^((q-1)/2) == 1 */
    hpcsf_value half;
    hpcsf_shr(&half, &qm1, 1);
    gf_poly leg;
    _gf_powmod(&leg, alpha, &half, f, p);
    if (leg.deg != 0 || leg.c[0] != 1) return false;

    /* Factor q - 1 = s * 2^e */
    int e = hpcsf_ctz(&qm1);
    hpcsf_value s;
    hpcsf_shr(&s, &qm1, e);

    if (e == 1) {
        hpcsf_value exp;
        hpcsf_add_u64(&exp, &q, 1);
        hpcsf_shr(&exp, &exp, 2);
        _gf_powmod(out, alpha, &exp, f, p);
        return true;
    }

    /* Find quadratic non-residue z in F_{p^d} */
    hpcsf_rng rng;
    hpcsf_rng_seed(&rng, 0xA5A55A5AF00DBABELL ^ p);
    gf_poly z, c;
    for (;;) {
        memset(&z, 0, sizeof(z));
        z.deg = f->deg - 1;
        for (int i = 0; i <= z.deg; i++) z.c[i] = hpcsf_rng_range(&rng, 0, p);
        _gf_trim(&z);
        if (z.deg < 0) continue;
        _gf_powmod(&c, &z, &half, f, p);
        if (c.deg == 0 && c.c[0] == p - 1) break;
    }

    _gf_powmod(&c, &z, &s, f, p);
    hpcsf_value s1;
    hpcsf_add_u64(&s1, &s, 1);
    hpcsf_shr(&s1, &s1, 1);

    gf_poly t, r;
    _gf_powmod(&t, alpha, &s, f, p);
    _gf_powmod(&r, alpha, &s1, f, p);

    int m = e;
    while (!(t.deg == 0 && t.c[0] == 1)) {
        gf_poly tt = t;
        int i = 0;
        for (i = 1; i < m; i++) {
            _gf_mulmod(&tt, &tt, &tt, f, p);
            if (tt.deg == 0 && tt.c[0] == 1) break;
        }
        if (i == m) return false;
        gf_poly b = c;
        for (int k = 0; k < m - i - 1; k++) {
            _gf_mulmod(&b, &b, &b, f, p);
        }
        _gf_mulmod(&r, &r, &b, f, p);
        _gf_mulmod(&b, &b, &b, f, p);
        _gf_mulmod(&t, &t, &b, f, p);
        c = b;
        m = i;
    }

    *out = r;
    return true;
}

bool hpcsf_gnfs_algebraic_sqrt(hpcsf_value *out_y,
                               const hpcsf_value *n,
                               const hpcsf_gnfs_poly *poly,
                               const hpcsf_prime_table *pt,
                               const hpcsf_gnfs_rel_set *rs,
                               const uint32_t *rel_indices,
                               uint32_t n_rels) {
    if (!out_y || !n || !poly || !pt || !rs || !rel_indices || n_rels == 0) {
        return false;
    }

    /* Simple single-inert-prime evaluation fallback for MVP:
     * Find an inert prime p > B_a where f(x) is irreducible mod p, compute
     * prod(a_i - b_i * x) mod (p, f(x)), take its square root in F_{p^d},
     * and evaluate at m mod N. For full multi-prime CRT reconstruction,
     * expand this loop over enough inert primes to exceed 2*||sqrt||. */
    int d = poly->degree;
    hpcsf_value m_mod_n;
    hpcsf_mod(&m_mod_n, &poly->m, n);

    for (size_t pi = pt->count; pi > 0; pi--) {
        uint32_t p = pt->primes[pi - 1];
        if (p < 1000) break;

        uint64_t lc = hpcsf_mod_u64(&poly->coeff[d], p);
        if (lc == 0) continue;

        gf_poly f;
        memset(&f, 0, sizeof(f));
        f.deg = d;
        for (int i = 0; i <= d; i++) {
            f.c[i] = hpcsf_mod_u64(&poly->coeff[i], p);
        }
        if (!_gf_is_irreducible(&f, p)) continue;

        gf_poly prod, term;
        memset(&prod, 0, sizeof(prod));
        prod.deg = 0;
        prod.c[0] = 1;

        for (uint32_t k = 0; k < n_rels; k++) {
            const hpcsf_gnfs_rel *rel = &rs->rels[rel_indices[k]];
            memset(&term, 0, sizeof(term));
            int64_t am = rel->a % (int64_t)p;
            if (am < 0) am += (int64_t)p;
            uint64_t bm = (uint64_t)(rel->b % p);
            term.c[0] = (uint64_t)am;
            term.c[1] = (bm == 0) ? 0 : (p - bm);
            term.deg = (term.c[1] != 0) ? 1 : 0;
            _gf_trim(&term);
            _gf_mulmod(&prod, &prod, &term, &f, p);
        }

        gf_poly root;
        if (!_gf_sqrt(&root, &prod, &f, p)) continue;

        /* Evaluate root(m) mod N (MVP placeholder for full CRT reconstruction) */
        hpcsf_value y, tmp;
        hpcsf_zero(&y);
        for (int i = root.deg; i >= 0; i--) {
            hpcsf_mulmod(&tmp, &y, &m_mod_n, n);
            hpcsf_value c;
            hpcsf_set_u64(&c, root.c[i]);
            hpcsf_addmod(&y, &tmp, &c, n);
        }
        hpcsf_copy(out_y, &y);
        return true;
    }

    return false;
}

bool hpcsf_gnfs_extract_factor(hpcsf_value *factor_out,
                               const hpcsf_value *n,
                               const hpcsf_gnfs_poly *poly,
                               const hpcsf_gnfs_fb *fb,
                               const hpcsf_prime_table *pt,
                               const hpcsf_gnfs_rel_set *rs,
                               const uint32_t *rel_indices,
                               uint32_t n_rels) {
    hpcsf_value x, y, diff, g;
    if (!hpcsf_gnfs_rational_sqrt(&x, n, poly, fb, rs, rel_indices, n_rels)) {
        return false;
    }
    if (!hpcsf_gnfs_algebraic_sqrt(&y, n, poly, pt, rs, rel_indices, n_rels)) {
        return false;
    }

    hpcsf_submod(&diff, &x, &y, n);
    hpcsf_gcd(&g, &diff, n);
    if (!hpcsf_is_one(&g) && hpcsf_cmp(&g, n) < 0) {
        hpcsf_copy(factor_out, &g);
        return true;
    }

    hpcsf_addmod(&diff, &x, &y, n);
    hpcsf_gcd(&g, &diff, n);
    if (!hpcsf_is_one(&g) && hpcsf_cmp(&g, n) < 0) {
        hpcsf_copy(factor_out, &g);
        return true;
    }

    return false;
}
