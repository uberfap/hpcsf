#include "gnfs_sqrt.h"
#include "modmath.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <windows.h>

/* --------------------------------------------------------------------------
 * Rational side: X = prod (a_i - b_i * m) ^ (1/2) mod N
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
    bool neg = false;

    for (uint32_t k = 0; k < n_rels; k++) {
        if (rel_indices[k] >= rs->len) { free(exps); return false; }
        const hpcsf_gnfs_rel *rel = &rs->rels[rel_indices[k]];
        hpcsf_value rn;
        bool r_neg = false;
        hpcsf_gnfs_rational_norm(&rn, &r_neg, poly, rel->a, rel->b);
        neg ^= r_neg;
        if (hpcsf_is_zero(&rn)) { free(exps); return false; }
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

    if (neg) { free(exps); return false; }
    hpcsf_value acc, base, pw;
    hpcsf_set_u64(&acc, 1);
    for (uint32_t i = 0; i < fb->rfb_len; i++) {
        if (exps[i] & 1u) {
            free(exps);
            return false;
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

/* Field norm N_{F_{p^d}/F_p}(a) = a^((p^d - 1)/(p - 1)) in F_p */
static uint64_t _gf_norm(const gf_poly *a, const gf_poly *f, uint64_t p) {
    int d = f->deg;
    hpcsf_value exp, p_pow;
    hpcsf_set_u64(&exp, 0);
    hpcsf_set_u64(&p_pow, 1);
    for (int i = 0; i < d; i++) {
        hpcsf_add(&exp, &exp, &p_pow);
        if (i + 1 < d) hpcsf_mul_u64(&p_pow, &p_pow, p);
    }
    gf_poly res;
    _gf_powmod(&res, a, &exp, f, p);
    return (res.deg == 0) ? res.c[0] : 0;
}

/* Tonelli-Shanks square root of alpha in F_{p^d} = F_p[x] / (f(x)) */
static bool _gf_sqrt(gf_poly *out, const gf_poly *alpha, const gf_poly *f, uint64_t p) {
    if (alpha->deg < 0) {
        memset(out, 0, sizeof(*out));
        out->deg = -1;
        return true;
    }
    hpcsf_value q;
    hpcsf_set_u64(&q, 1);
    for (int i = 0; i < f->deg; i++) {
        hpcsf_mul_u64(&q, &q, p);
    }
    hpcsf_value qm1;
    hpcsf_sub_u64(&qm1, &q, 1);

    hpcsf_value half;
    hpcsf_shr(&half, &qm1, 1);
    gf_poly leg;
    _gf_powmod(&leg, alpha, &half, f, p);
    if (leg.deg != 0 || leg.c[0] != 1) return false;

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

/* Compute f'(m) mod N for the algebraic order correction. */
static void _eval_poly_deriv_mod_n(hpcsf_value *out, const hpcsf_gnfs_poly *poly,
                                   const hpcsf_value *m_mod_n, const hpcsf_value *n) {
    hpcsf_value acc, tmp, term, coef_i;
    hpcsf_zero(&acc);
    for (int i = poly->degree; i >= 1; i--) {
        hpcsf_mulmod(&tmp, &acc, m_mod_n, n);
        hpcsf_mod(&coef_i, &poly->coeff[i], n);
        hpcsf_value iv;
        hpcsf_set_u64(&iv, (uint64_t)i);
        hpcsf_mulmod(&term, &coef_i, &iv, n);
        hpcsf_addmod(&acc, &tmp, &term, n);
    }
    hpcsf_copy(out, &acc);
}

/* Couveignes CRT: for odd d, Norm(-r) = -Norm(r).  The integer
 * norm of prod(a-b*x) is a square for a valid dependency.  Its positive
 * square root is represented by halved factor-base exponents, so it need
 * not fit in hpcsf_value.  Multiplying by Norm(f') fixes one global sign. */
static bool _crt_norm_exponents(uint64_t *exps, const hpcsf_gnfs_poly *poly,
                                const hpcsf_gnfs_fb *fb,
                                const hpcsf_gnfs_rel_set *rs,
                                const uint32_t *indices, uint32_t count) {
    for (uint32_t k = 0; k < count; k++) {
        const hpcsf_gnfs_rel *rel = &rs->rels[indices[k]];
        hpcsf_value norm;
        hpcsf_gnfs_algebraic_norm(&norm, poly, rel->a, rel->b);
        if (hpcsf_is_zero(&norm)) return false;
        for (uint32_t i = 0; i < fb->afb_len && !hpcsf_is_one(&norm); i++) {
            uint32_t p = fb->afb[i].p;
            int64_t am = rel->a % (int64_t)p;
            if (am < 0) am += p;
            if ((uint64_t)am != hpcsf_u64_mulmod(rel->b, fb->afb[i].r, p)) continue;
            if (hpcsf_gnfs_poly_deriv_mod_u64(poly, fb->afb[i].r, p) == 0) continue;
            while (hpcsf_mod_u64(&norm, p) == 0) {
                (void)hpcsf_div_u64(&norm, &norm, p);
                exps[i]++;
            }
        }
        if (!hpcsf_is_one(&norm)) return false;
    }
    for (uint32_t i = 0; i < fb->afb_len; i++) {
        if (exps[i] & 1u) return false;
        exps[i] >>= 1;
    }
    return true;
}

static bool _gf_equal(const gf_poly *a, const gf_poly *b) {
    if (a->deg != b->deg) return false;
    for (int i = 0; i <= a->deg; i++) if (a->c[i] != b->c[i]) return false;
    return true;
}

static void _gf_dependency(gf_poly *alpha, gf_poly *fp, const gf_poly *f,
                            const hpcsf_gnfs_poly *poly,
                            const hpcsf_gnfs_rel_set *rs,
                            const uint32_t *indices, uint32_t count, uint32_t p) {
    gf_poly term, fp2;
    memset(alpha, 0, sizeof(*alpha));
    alpha->c[0] = 1;
    for (uint32_t k = 0; k < count; k++) {
        const hpcsf_gnfs_rel *rel = &rs->rels[indices[k]];
        memset(&term, 0, sizeof(term));
        int64_t am = rel->a % (int64_t)p;
        if (am < 0) am += p;
        term.c[0] = (uint64_t)am;
        uint64_t bm = rel->b % p;
        term.c[1] = bm ? p - bm : 0;
        term.deg = 1;
        _gf_trim(&term);
        _gf_mulmod(alpha, alpha, &term, f, p);
    }
    memset(fp, 0, sizeof(*fp));
    fp->deg = f->deg - 1;
    for (int i = 1; i <= f->deg; i++)
        fp->c[i-1] = hpcsf_u64_mulmod((uint64_t)i, hpcsf_mod_u64(&poly->coeff[i], p), p);
    _gf_trim(fp);
    _gf_mulmod(&fp2, fp, fp, f, p);
    _gf_mulmod(alpha, alpha, &fp2, f, p);
}

static void _gf_poly_at_prime(gf_poly *f, const hpcsf_gnfs_poly *poly, uint32_t p) {
    memset(f, 0, sizeof(*f));
    f->deg = poly->degree;
    for (int i = 0; i <= f->deg; i++) f->c[i] = hpcsf_mod_u64(&poly->coeff[i], p);
}

#define CRT_BATCH 128
#define CRT_MAX_THREADS 32

typedef struct {
    uint32_t prime;
    int status; /* 0 = not usable, 1 = aligned root, -1 = inconsistent dependency */
    gf_poly root;
} crt_prime_result;

typedef struct {
    const hpcsf_gnfs_poly *poly;
    const hpcsf_gnfs_fb *fb;
    const hpcsf_gnfs_rel_set *rs;
    const uint32_t *indices;
    uint32_t count;
    const uint64_t *half_exps;
    crt_prime_result *results;
    LONG size;
    volatile LONG next;
} crt_batch;

static void _crt_prime(crt_batch *batch, crt_prime_result *result) {
    uint32_t p = result->prime;
    gf_poly f, alpha, fp, sq;
    _gf_poly_at_prime(&f, batch->poly, p);
    if (!_gf_is_irreducible(&f, p)) return;
    _gf_dependency(&alpha, &fp, &f, batch->poly, batch->rs,
                   batch->indices, batch->count, p);
    if (alpha.deg < 0) return; /* prime dividing the product: sign is ambiguous */
    if (!_gf_sqrt(&result->root, &alpha, &f, p)) { result->status = -1; return; }
    _gf_mulmod(&sq, &result->root, &result->root, &f, p);
    if (!_gf_equal(&sq, &alpha)) { result->status = -1; return; }

    uint64_t target = _gf_norm(&fp, &f, p);
    for (uint32_t i = 0; i < batch->fb->afb_len; i++) {
        if (batch->half_exps[i])
            target = hpcsf_u64_mulmod(target,
                hpcsf_u64_powmod(batch->fb->afb[i].p, batch->half_exps[i], p), p);
    }
    if (target == 0) return;
    uint64_t actual = _gf_norm(&result->root, &f, p);
    if (actual == p - target) {
        for (int i = 0; i <= result->root.deg; i++)
            if (result->root.c[i]) result->root.c[i] = p - result->root.c[i];
    } else if (actual != target) {
        result->status = -1;
        return;
    }
    result->status = 1;
}

static DWORD WINAPI _crt_worker(LPVOID arg) {
    crt_batch *batch = (crt_batch *)arg;
    for (;;) {
        LONG i = InterlockedIncrement(&batch->next) - 1;
        if (i >= batch->size) break;
        _crt_prime(batch, &batch->results[i]);
    }
    return 0;
}

static void _crt_run_batch(crt_batch *batch, unsigned threads) {
    HANDLE workers[CRT_MAX_THREADS - 1];
    DWORD started = 0;
    for (unsigned i = 1; i < threads && i < (unsigned)batch->size; i++) {
        HANDLE worker = CreateThread(NULL, 0, _crt_worker, batch, 0, NULL);
        if (worker) workers[started++] = worker;
    }
    _crt_worker(batch);
    if (started) {
        WaitForMultipleObjects(started, workers, TRUE, INFINITE);
        for (DWORD i = 0; i < started; i++) CloseHandle(workers[i]);
    }
}

/* Coefficients are represented by unsigned residues in [0,M). */
static void _crt_center(hpcsf_value *mag, bool *neg, const hpcsf_value *res,
                         const hpcsf_value *M, int d) {
    hpcsf_value half;
    hpcsf_shr(&half, M, 1);
    for (int i = 0; i < d; i++) {
        neg[i] = hpcsf_cmp(&res[i], &half) > 0;
        if (neg[i]) hpcsf_sub(&mag[i], M, &res[i]);
        else hpcsf_copy(&mag[i], &res[i]);
    }
}

static uint64_t _crt_signed_mod(const hpcsf_value *mag, bool neg, uint32_t p) {
    uint64_t r = hpcsf_mod_u64(mag, p);
    return neg && r ? p - r : r;
}

static unsigned _crt_u64_bits(uint64_t x) {
    unsigned n = 0;
    while (x) { n++; x >>= 1; }
    return n;
}

/* Deterministic coefficient bound. Each linear multiplication in the
 * power basis increases max |coefficient| by at most
 * |a| + |b|*(1+max |f_i|). For a general multiplication there are d
 * terms per convolution coefficient and at most d-1 monic reductions. */
static uint64_t _crt_difference_bound(const hpcsf_gnfs_poly *poly,
                                      const hpcsf_gnfs_rel_set *rs,
                                      const uint32_t *indices, uint32_t count,
                                      const hpcsf_value *mag) {
    unsigned fbits = 1, rbits = 0;
    int d = poly->degree;
    for (int i = 0; i < d; i++) {
        unsigned b = (unsigned)hpcsf_bitlen(&poly->coeff[i]);
        if (b > fbits) fbits = b;
        b = (unsigned)hpcsf_bitlen(&mag[i]);
        if (b > rbits) rbits = b;
    }
    unsigned dbits = _crt_u64_bits((uint64_t)d);
    uint64_t mul_extra = dbits + (uint64_t)(d-1)*(fbits+1);
    uint64_t alpha_bits = 2ULL*(fbits+dbits) + mul_extra;
    for (uint32_t k = 0; k < count; k++) {
        const hpcsf_gnfs_rel *rel = &rs->rels[indices[k]];
        uint64_t abs_a = rel->a < 0 ? (uint64_t)(-(rel->a+1))+1 : (uint64_t)rel->a;
        unsigned ab = _crt_u64_bits(abs_a), bb = _crt_u64_bits(rel->b)+fbits;
        alpha_bits += (ab > bb ? ab : bb) + 2ULL;
    }
    uint64_t sq_bits = 2ULL*rbits + mul_extra;
    return (alpha_bits > sq_bits ? alpha_bits : sq_bits) + 1;
}

/* The reconstructed candidate squares correctly at every CRT prime. Check
 * more distinct primes, including reducible ones, until their combined
 * product exceeds a rigorous bound on each coefficient of root^2-alpha.
 * This certifies equality over Z[x]/(f), without ever forming alpha. */
static bool _crt_certify(const hpcsf_gnfs_poly *poly,
                          const hpcsf_prime_table *pt,
                          const hpcsf_gnfs_rel_set *rs,
                          const uint32_t *indices, uint32_t count,
                          const hpcsf_value *mag, const bool *neg,
                          size_t cursor, uint64_t known_bits, uint64_t *cert_bits,
                          unsigned *fresh) {
    uint64_t bound = _crt_difference_bound(poly, rs, indices, count, mag);
    *fresh = 0;
    while (known_bits < bound || *fresh < 2) {
        if (!cursor) return false;
        uint32_t p = pt->primes[--cursor];
        if (p <= 2) return false;
        gf_poly f, alpha, fp, root, sq;
        _gf_poly_at_prime(&f, poly, p);
        _gf_dependency(&alpha, &fp, &f, poly, rs, indices, count, p);
        memset(&root, 0, sizeof(root));
        root.deg = poly->degree - 1;
        for (int i = 0; i <= root.deg; i++) root.c[i] = _crt_signed_mod(&mag[i], neg[i], p);
        _gf_trim(&root);
        _gf_mulmod(&sq, &root, &root, &f, p);
        if (!_gf_equal(&sq, &alpha)) return false;
        known_bits += _crt_u64_bits(p) - 1;
        (*fresh)++;
    }
    *cert_bits = known_bits;
    return true;
}

static bool _gnfs_sqrt_crt(hpcsf_value *out, const hpcsf_value *n,
                            const hpcsf_gnfs_poly *poly, const hpcsf_gnfs_fb *fb,
                            const hpcsf_prime_table *pt, const hpcsf_gnfs_rel_set *rs,
                            const uint32_t *indices, uint32_t count, unsigned threads) {
    if (!out || !n || !poly || !fb || !pt || !rs || !indices || !count) return false;
    int d = poly->degree;
    if (d < 3 || d > HPCSF_GNFS_MAX_DEG || !(d & 1) || !hpcsf_is_one(&poly->coeff[d])) return false;
    for (uint32_t k = 0; k < count; k++) if (indices[k] >= rs->len) return false;
    if (threads < 1) threads = 1;
    if (threads > CRT_MAX_THREADS) threads = CRT_MAX_THREADS;
    double start = hpcsf_now_sec();
    uint64_t *half_exps = (uint64_t *)calloc(fb->afb_len ? fb->afb_len : 1, sizeof(uint64_t));
    if (!half_exps) return false;
    if (!_crt_norm_exponents(half_exps, poly, fb, rs, indices, count)) {
        free(half_exps);
        return false;
    }

    size_t cursor = pt->count;
    unsigned used = 0, stable = 0;
    uint64_t known_bits = 0;
    hpcsf_value M, res[HPCSF_GNFS_MAX_DEG], mag[HPCSF_GNFS_MAX_DEG];
    bool neg[HPCSF_GNFS_MAX_DEG];
    hpcsf_set_u64(&M, 1);
    for (int i = 0; i < d; i++) hpcsf_zero(&res[i]);
    bool ok = false;
    while (cursor && !ok) {
        crt_prime_result results[CRT_BATCH] = {0};
        LONG size = 0;
        while (cursor && size < CRT_BATCH) {
            uint32_t p = pt->primes[--cursor];
            if (p <= 2) break;
            results[size++].prime = p;
        }
        if (!size) break;
        crt_batch batch = {poly, fb, rs, indices, count, half_exps, results, size, 0};
        _crt_run_batch(&batch, threads);
        for (LONG k = 0; k < size; k++) {
            const crt_prime_result *r = &results[k];
            if (r->status < 0) goto done;
            if (!r->status) continue;
            uint32_t p = r->prime;
            _crt_center(mag, neg, res, &M, d);
            bool matches = used != 0;
            for (int i = 0; i < d; i++) {
                if (_crt_signed_mod(&mag[i], neg[i], p) != r->root.c[i]) matches = false;
            }
            stable = matches ? stable + 1 : 0;

            /* Mixed-radix update: c += M*((r-c)/M mod p). Check product
             * capacity before updating the coefficients, which remain < M*p. */
            hpcsf_value pv, next_M, term;
            hpcsf_set_u64(&pv, p);
            if (!hpcsf_mul(&next_M, &M, &pv)) goto done;
            uint64_t inv = hpcsf_u64_modinv(hpcsf_mod_u64(&M, p), p);
            if (!inv) goto done;
            for (int i = 0; i < d; i++) {
                uint64_t t = _gf_sub(r->root.c[i], hpcsf_mod_u64(&res[i], p), p);
                t = hpcsf_u64_mulmod(t, inv, p);
                hpcsf_mul_u64(&term, &M, t);
                hpcsf_add(&res[i], &res[i], &term);
            }
            hpcsf_copy(&M, &next_M);
            known_bits += _crt_u64_bits(p) - 1;
            used++;

            if (stable >= 3) {
                _crt_center(mag, neg, res, &M, d);
                uint64_t certified_bits = 0;
                unsigned fresh = 0;
                if (!_crt_certify(poly, pt, rs, indices, count, mag, neg,
                                   cursor, known_bits, &certified_bits, &fresh)) {
                    stable = 0;
                    continue;
                }
                hpcsf_value y, m, c;
                hpcsf_zero(&y);
                hpcsf_mod(&m, &poly->m, n);
                for (int i = d-1; i >= 0; i--) {
                    hpcsf_mulmod(&y, &y, &m, n);
                    hpcsf_mod(&c, &mag[i], n);
                    if (neg[i]) hpcsf_submod(&y, &y, &c, n);
                    else hpcsf_addmod(&y, &y, &c, n);
                }
                hpcsf_copy(out, &y);
                printf("[sqrt-crt] primes=%u M_bits=%d c_bits=[", used, hpcsf_bitlen(&M));
                for (int i = 0; i < d; i++) printf("%s%d", i ? "," : "", hpcsf_bitlen(&mag[i]));
                printf("] fresh=%u certified_bits=%llu exact=Y threads=%u time=%.3fs\n",
                       fresh, (unsigned long long)certified_bits, threads, hpcsf_now_sec()-start);
                ok = true;
                break;
            }
        }
    }
done:
    free(half_exps);
    return ok;
}
/* --------------------------------------------------------------------------
 * Big-integer polynomial arithmetic in (Z/M*Z)[x] / (f(x)) for Hensel lift
 * Assumes f(x) is monic (c_d == 1).
 * -------------------------------------------------------------------------- */
typedef struct {
    int deg;
    hpcsf_value c[HPCSF_GNFS_MAX_DEG + 1];
} big_poly;

static void _bp_zero(big_poly *a, int deg) {
    a->deg = deg;
    for (int i = 0; i <= HPCSF_GNFS_MAX_DEG; i++) hpcsf_zero(&a->c[i]);
}

static void _bp_mulmod(big_poly *out, const big_poly *a, const big_poly *b,
                       const big_poly *f, const hpcsf_value *M) {
    int d = f->deg;
    hpcsf_value tmp[2 * HPCSF_GNFS_MAX_DEG + 2];
    for (int i = 0; i <= 2 * d; i++) hpcsf_zero(&tmp[i]);

    hpcsf_value prod;
    for (int i = 0; i < d; i++) {
        if (hpcsf_is_zero(&a->c[i])) continue;
        for (int j = 0; j < d; j++) {
            if (hpcsf_is_zero(&b->c[j])) continue;
            hpcsf_mulmod(&prod, &a->c[i], &b->c[j], M);
            hpcsf_addmod(&tmp[i + j], &tmp[i + j], &prod, M);
        }
    }

    /* Reduce mod monic f(x) */
    for (int deg = 2 * d - 2; deg >= d; deg--) {
        if (hpcsf_is_zero(&tmp[deg])) continue;
        int sh = deg - d;
        hpcsf_value coef;
        hpcsf_copy(&coef, &tmp[deg]);
        hpcsf_zero(&tmp[deg]);
        for (int i = 0; i < d; i++) {
            if (hpcsf_is_zero(&f->c[i])) continue;
            hpcsf_mulmod(&prod, &coef, &f->c[i], M);
            hpcsf_submod(&tmp[i + sh], &tmp[i + sh], &prod, M);
        }
    }

    out->deg = d - 1;
    for (int i = 0; i < d; i++) hpcsf_copy(&out->c[i], &tmp[i]);
}

/* Compute inv = 2^(-1) mod M (M is odd) */
static void _inv2_mod(hpcsf_value *out, const hpcsf_value *M) {
    hpcsf_value tmp;
    hpcsf_add_u64(&tmp, M, 1);
    hpcsf_shr(out, &tmp, 1);
}

/* --------------------------------------------------------------------------
 * Multi-prime Couveignes CRT algebraic square root (Garner's algorithm)
 * and centered coefficient reconstruction.
 * -------------------------------------------------------------------------- */
static bool _gnfs_sqrt_hensel(hpcsf_value *out_y,
                               const hpcsf_value *n,
                               const hpcsf_gnfs_poly *poly,
                               const hpcsf_gnfs_fb *fb,
                               const hpcsf_prime_table *pt,
                               const hpcsf_gnfs_rel_set *rs,
                               const uint32_t *rel_indices,
                               uint32_t n_rels, bool dump_dep) {
    (void)fb;
    double start = hpcsf_now_sec();
    if (!out_y || !n || !poly || !pt || !rs || !rel_indices || n_rels == 0) {
        return false;
    }

    for (uint32_t k = 0; k < n_rels; k++) if (rel_indices[k] >= rs->len) return false;
    int d = poly->degree;
    if (d < 2 || d > HPCSF_GNFS_MAX_DEG || !hpcsf_is_one(&poly->coeff[d])) {
        return false;
    }

    static bool printed_poly = false;
    if (!printed_poly) {
        printed_poly = true;
        char buf[128];
        printf("[sqrt-poly] d=%d m=%s\n", d, hpcsf_to_dec(&poly->m, buf, sizeof(buf)));
        for (int i = 0; i <= d; i++) {
            printf("[sqrt-poly] c[%d]=%s\n", i, hpcsf_to_dec(&poly->coeff[i], buf, sizeof(buf)));
        }
    }

    /* 1. Verify alpha is a square mod the first 32 inert primes (<= 40000),
     * and save a 33rd inert prime (p_test) for post-lift verification. */
    uint32_t p = 0, p_test = 0;
    gf_poly f_gf, fp_gf, prod_gf, r0_gf, fp2_gf;
    gf_poly f_test, prod_test;
    memset(&f_gf, 0, sizeof(f_gf));
    memset(&fp_gf, 0, sizeof(fp_gf));
    memset(&prod_gf, 0, sizeof(prod_gf));
    memset(&r0_gf, 0, sizeof(r0_gf));
    memset(&fp2_gf, 0, sizeof(fp2_gf));
    memset(&f_test, 0, sizeof(f_test));
    memset(&prod_test, 0, sizeof(prod_test));

    int checked = 0, qr_ok = 0;
    const int target_qr = 32;

    for (size_t pi = pt->count; pi > 0 && checked <= target_qr; pi--) {
        uint32_t cand = pt->primes[pi - 1];
        if (cand > 40000) continue;
        if (cand < 10000) break;

        gf_poly f_c, fp_c, prod_c, r0_c, fp2_c, term;
        memset(&f_c, 0, sizeof(f_c));
        f_c.deg = d;
        for (int i = 0; i <= d; i++) {
            f_c.c[i] = hpcsf_mod_u64(&poly->coeff[i], cand);
        }
        if (!_gf_is_irreducible(&f_c, cand)) continue;

        /* Compute alpha = f'(x)^2 * prod(a_i - b_i * x) mod (cand, f(x)) */
        memset(&prod_c, 0, sizeof(prod_c));
        prod_c.deg = 0;
        prod_c.c[0] = 1;
        for (uint32_t k = 0; k < n_rels; k++) {
            const hpcsf_gnfs_rel *rel = &rs->rels[rel_indices[k]];
            memset(&term, 0, sizeof(term));
            int64_t am = rel->a % (int64_t)cand;
            if (am < 0) am += (int64_t)cand;
            uint64_t bm = (uint64_t)(rel->b % cand);
            term.c[0] = (uint64_t)am;
            term.c[1] = bm ? cand - bm : 0;
            term.deg = (term.c[1] != 0) ? 1 : 0;
            _gf_trim(&term);
            _gf_mulmod(&prod_c, &prod_c, &term, &f_c, cand);
        }

        memset(&fp_c, 0, sizeof(fp_c));
        fp_c.deg = d - 1;
        for (int i = 1; i <= d; i++) {
            uint64_t c = hpcsf_mod_u64(&poly->coeff[i], cand);
            fp_c.c[i - 1] = hpcsf_u64_mulmod(c, (uint64_t)i % cand, cand);
        }
        _gf_trim(&fp_c);
        _gf_mulmod(&fp2_c, &fp_c, &fp_c, &f_c, cand);
        _gf_mulmod(&prod_c, &prod_c, &fp2_c, &f_c, cand);

        if (checked == target_qr) {
            p_test = cand;
            f_test = f_c;
            prod_test = prod_c;
            checked++;
            break;
        }

        checked++;
        if (_gf_sqrt(&r0_c, &prod_c, &f_c, cand) && r0_c.deg >= 0) {
            qr_ok++;
            if (p == 0) {
                p = cand;
                f_gf = f_c;
                fp_gf = fp_c;
                prod_gf = prod_c;
                r0_gf = r0_c;
                fp2_gf = fp2_c;
            }
        }
    }

    int tested_qr = (checked > target_qr) ? target_qr : checked;
    if (qr_ok < tested_qr || p == 0 || p_test == 0) {
        printf("[sqrt-hensel] rejected non-square dep=%u (%d/%d inert primes QR)\n",
               n_rels, qr_ok, tested_qr);
        return false;
    }

    static bool dumped = false;
    if (dump_dep && !dumped) {
        dumped = true;
        FILE *fp = fopen("dep.txt", "w");
        if (fp) {
            for (uint32_t k = 0; k < n_rels; k++) {
                const hpcsf_gnfs_rel *rel = &rs->rels[rel_indices[k]];
                fprintf(fp, "%lld %llu\n", (long long)rel->a, (unsigned long long)rel->b);
            }
            fclose(fp);
            printf("[sqrt-dump] wrote %u relations to dep.txt\n", n_rels);
        }
    }

    /* Quick upper-bound estimate of sqrt(prod(|a_k| + b_k * m)) in bits */
    double m_d = (double)hpcsf_to_u64(&poly->m);
    double sum_log2 = 0.0;
    for (uint32_t k = 0; k < n_rels; k++) {
        const hpcsf_gnfs_rel *rel = &rs->rels[rel_indices[k]];
        double mag_a = (rel->a < 0) ? (double)(-rel->a) : (double)rel->a;
        double term_mag = mag_a + (double)rel->b * m_d;
        if (term_mag > 1.0) sum_log2 += log2(term_mag);
    }
    int est_bits = (int)(0.5 * sum_log2) + hpcsf_bitlen(&poly->m) * (d - 1);

    /* 2. Target modulus bitlength (aim as high as safely fits in HPCSF_MAX_BITS) */
    int target_bits = HPCSF_MAX_BITS - 128;

    /* Initial inverse y0 = r0^(-1) = r0^(p^d - 2) mod (p, f(x)) */
    hpcsf_value q;
    hpcsf_set_u64(&q, 1);
    for (int i = 0; i < d; i++) hpcsf_mul_u64(&q, &q, p);
    hpcsf_value qm2;
    hpcsf_sub_u64(&qm2, &q, 2);
    gf_poly y0_gf;
    _gf_powmod(&y0_gf, &r0_gf, &qm2, &f_gf, p);

    /* 3. Hensel lift M = p -> p^2 -> p^4 -> ... without overflowing HPCSF_MAX_BITS */
    hpcsf_value M;
    hpcsf_set_u64(&M, p);

    big_poly y;
    _bp_zero(&y, d - 1);
    for (int i = 0; i < d; i++) {
        hpcsf_set_u64(&y.c[i], (i <= y0_gf.deg) ? y0_gf.c[i] : 0);
    }

    big_poly f_M, alpha_M, y2, ay2, diff, next_y, prod_b;
    hpcsf_value three, inv2;
    hpcsf_set_u64(&three, 3);
    bool lifted = false;

    while (hpcsf_bitlen(&M) < target_bits) {
        if (hpcsf_bitlen(&M) * 2 >= HPCSF_MAX_BITS - 64) {
            break; /* prevent M*M overflow */
        }

        hpcsf_value next_M;
        if (!hpcsf_mul(&next_M, &M, &M)) return false;
        hpcsf_copy(&M, &next_M);
        lifted = true;

        /* f(x) mod M */
        _bp_zero(&f_M, d);
        for (int i = 0; i <= d; i++) hpcsf_mod(&f_M.c[i], &poly->coeff[i], &M);

        /* Recompute alpha = f'(x)^2 * prod(a_i - b_i * x) mod (M, f(x)) */
        _bp_zero(&alpha_M, d - 1);
        hpcsf_set_u64(&alpha_M.c[0], 1);
        big_poly term_b;
        for (uint32_t k = 0; k < n_rels; k++) {
            const hpcsf_gnfs_rel *rel = &rs->rels[rel_indices[k]];
            _bp_zero(&term_b, d - 1);
            if (rel->a >= 0) {
                hpcsf_set_u64(&term_b.c[0], (uint64_t)rel->a);
                hpcsf_mod(&term_b.c[0], &term_b.c[0], &M);
            } else {
                hpcsf_value mag;
                hpcsf_set_u64(&mag, ((uint64_t)(-(rel->a + 1)) + 1ULL));
                hpcsf_mod(&mag, &mag, &M);
                if (!hpcsf_is_zero(&mag)) hpcsf_sub(&term_b.c[0], &M, &mag);
            }
            hpcsf_value bm;
            hpcsf_set_u64(&bm, (uint64_t)rel->b);
            hpcsf_mod(&bm, &bm, &M);
            if (!hpcsf_is_zero(&bm)) hpcsf_sub(&term_b.c[1], &M, &bm);
            _bp_mulmod(&alpha_M, &alpha_M, &term_b, &f_M, &M);
        }

        big_poly fp_M, fp2_M;
        _bp_zero(&fp_M, d - 1);
        for (int i = 1; i <= d; i++) {
            hpcsf_value ci, iv;
            hpcsf_mod(&ci, &poly->coeff[i], &M);
            hpcsf_set_u64(&iv, (uint64_t)i);
            hpcsf_mulmod(&fp_M.c[i - 1], &ci, &iv, &M);
        }
        _bp_mulmod(&fp2_M, &fp_M, &fp_M, &f_M, &M);
        _bp_mulmod(&alpha_M, &alpha_M, &fp2_M, &f_M, &M);

        /* Newton step: y_{k+1} = (1/2) * y_k * (3 - alpha * y_k^2) mod (M, f(x)) */
        _bp_mulmod(&y2, &y, &y, &f_M, &M);
        _bp_mulmod(&ay2, &alpha_M, &y2, &f_M, &M);

        _bp_zero(&diff, d - 1);
        hpcsf_submod(&diff.c[0], &three, &ay2.c[0], &M);
        for (int i = 1; i < d; i++) {
            if (!hpcsf_is_zero(&ay2.c[i])) {
                hpcsf_sub(&diff.c[i], &M, &ay2.c[i]);
            }
        }

        _bp_mulmod(&next_y, &y, &diff, &f_M, &M);
        _inv2_mod(&inv2, &M);
        for (int i = 0; i < d; i++) {
            hpcsf_mulmod(&y.c[i], &next_y.c[i], &inv2, &M);
        }
    }

    if (!lifted) return false;

    /* 4. root = alpha * y mod (M, f(x)) */
    _bp_mulmod(&prod_b, &alpha_M, &y, &f_M, &M);

    /* Diagnostic A: verify root^2 == alpha mod (M, f(x)) */
    big_poly check;
    _bp_mulmod(&check, &prod_b, &prod_b, &f_M, &M);
    bool lift_ok = true;
    for (int i = 0; i < d; i++) {
        if (hpcsf_cmp(&check.c[i], &alpha_M.c[i]) != 0) {
            lift_ok = false;
            break;
        }
    }

    /* Diagnostic B: verify alpha_M mod p == prod_gf, and prod_b mod p == ±r0_gf */
    bool alpha_p_ok = true, root_pos_ok = true, root_neg_ok = true;
    for (int i = 0; i < d; i++) {
        uint64_t ap = hpcsf_mod_u64(&alpha_M.c[i], p);
        uint64_t gp = (i <= prod_gf.deg) ? prod_gf.c[i] : 0;
        if (ap != gp) alpha_p_ok = false;

        uint64_t rp = hpcsf_mod_u64(&prod_b.c[i], p);
        uint64_t g0 = (i <= r0_gf.deg) ? r0_gf.c[i] : 0;
        uint64_t ng0 = (g0 == 0) ? 0 : (p - g0);
        if (rp != g0) root_pos_ok = false;
        if (rp != ng0) root_neg_ok = false;
    }
    bool root_p_ok = (root_pos_ok || root_neg_ok);

    /* 5. Centered lift mod M: compute c_bits[], evaluate at m mod N,
     * and verify root^2 == alpha mod (p_test, f(x)). */
    hpcsf_value half_M, m_mod_n, res, tmp;
    hpcsf_shr(&half_M, &M, 1);
    hpcsf_mod(&m_mod_n, &poly->m, n);
    hpcsf_zero(&res);

    gf_poly root_t;
    memset(&root_t, 0, sizeof(root_t));
    root_t.deg = d - 1;

    int c_bits[HPCSF_GNFS_MAX_DEG + 1] = {0};
    for (int i = d - 1; i >= 0; i--) {
        hpcsf_mulmod(&tmp, &res, &m_mod_n, n);
        hpcsf_value c_mod_n;
        if (hpcsf_cmp(&prod_b.c[i], &half_M) > 0) {
            hpcsf_value neg_mag;
            hpcsf_sub(&neg_mag, &M, &prod_b.c[i]);
            c_bits[i] = hpcsf_bitlen(&neg_mag);

            if (p_test != 0) {
                uint64_t r = hpcsf_mod_u64(&neg_mag, p_test);
                root_t.c[i] = (r == 0) ? 0 : (p_test - r);
            }

            hpcsf_mod(&neg_mag, &neg_mag, n);
            if (hpcsf_is_zero(&neg_mag)) {
                hpcsf_zero(&c_mod_n);
            } else {
                hpcsf_sub(&c_mod_n, n, &neg_mag);
            }
        } else {
            c_bits[i] = hpcsf_bitlen(&prod_b.c[i]);

            if (p_test != 0) {
                root_t.c[i] = hpcsf_mod_u64(&prod_b.c[i], p_test);
            }

            hpcsf_mod(&c_mod_n, &prod_b.c[i], n);
        }
        hpcsf_addmod(&res, &tmp, &c_mod_n, n);
    }

    bool fresh_ok = false;
    if (p_test != 0) {
        gf_poly sq_t;
        _gf_trim(&root_t);
        _gf_mulmod(&sq_t, &root_t, &root_t, &f_test, p_test);
        fresh_ok = (sq_t.deg == prod_test.deg);
        for (int i = 0; fresh_ok && i <= sq_t.deg; i++) {
            if (sq_t.c[i] != prod_test.c[i]) fresh_ok = false;
        }
    }

    printf("[sqrt-hensel] p=%u qr=%d/%d est=%d M_bits=%d c_bits=[",
           p, qr_ok, tested_qr, est_bits, hpcsf_bitlen(&M));
    for (int i = 0; i < d; i++) {
        printf("%s%d", i ? "," : "", c_bits[i]);
    }
    printf("] lift=%s a_p=%s r_p=%s fresh=%s time=%.3fs\n",
           lift_ok ? "Y" : "N",
           alpha_p_ok ? "Y" : "N",
           root_p_ok ? "Y" : "N",
           fresh_ok ? "Y" : "N", hpcsf_now_sec()-start);

    if (!lift_ok || !alpha_p_ok || !root_p_ok || !fresh_ok) return false;
    hpcsf_copy(out_y, &res);
    return true;
}

bool hpcsf_gnfs_algebraic_sqrt_ex(hpcsf_value *out_y, const hpcsf_value *n,
                                  const hpcsf_gnfs_poly *poly, const hpcsf_gnfs_fb *fb,
                                  const hpcsf_prime_table *pt, const hpcsf_gnfs_rel_set *rs,
                                  const uint32_t *indices, uint32_t count,
                                  hpcsf_gnfs_sqrt_mode mode, unsigned threads) {
    if (!out_y || !n || !poly || !fb || !pt || !rs || !indices || !count) return false;
    if (mode == HPCSF_GNFS_SQRT_AUTO)
        mode = (poly->degree & 1) ? HPCSF_GNFS_SQRT_CRT : HPCSF_GNFS_SQRT_HENSEL;
    if (mode == HPCSF_GNFS_SQRT_HENSEL)
        return _gnfs_sqrt_hensel(out_y, n, poly, fb, pt, rs, indices, count, true);
    if (mode != HPCSF_GNFS_SQRT_CRT && mode != HPCSF_GNFS_SQRT_VERIFY) return false;
    hpcsf_value crt;
    if (!_gnfs_sqrt_crt(&crt, n, poly, fb, pt, rs, indices, count, threads)) return false;
    if (mode == HPCSF_GNFS_SQRT_VERIFY) {
        hpcsf_value hensel, sum;
        if (!_gnfs_sqrt_hensel(&hensel, n, poly, fb, pt, rs, indices, count, true)) return false;
        hpcsf_addmod(&sum, &crt, &hensel, n);
        bool agree = hpcsf_cmp(&crt, &hensel) == 0 || hpcsf_is_zero(&sum);
        printf("[sqrt-verify] CRT/Hensel agreement up to sign=%s\n", agree ? "Y" : "N");
        if (!agree) return false;
    }
    hpcsf_copy(out_y, &crt);
    return true;
}

bool hpcsf_gnfs_algebraic_sqrt(hpcsf_value *out_y, const hpcsf_value *n,
                               const hpcsf_gnfs_poly *poly, const hpcsf_gnfs_fb *fb,
                               const hpcsf_prime_table *pt, const hpcsf_gnfs_rel_set *rs,
                               const uint32_t *indices, uint32_t count) {
    return hpcsf_gnfs_algebraic_sqrt_ex(out_y, n, poly, fb, pt, rs, indices, count,
                                         HPCSF_GNFS_SQRT_AUTO, 1);
}
static void _append_dep_for_python(const hpcsf_gnfs_rel_set *rs,
                                   const uint32_t *rel_indices,
                                   uint32_t n_rels) {
    static bool initialized = false;
    FILE *fp = fopen("deps.txt", initialized ? "a" : "w");
    if (!fp) return;
    initialized = true;

    fprintf(fp, "DEP %u\n", n_rels);
    for (uint32_t k = 0; k < n_rels; k++) {
        const hpcsf_gnfs_rel *rel = &rs->rels[rel_indices[k]];
        fprintf(fp, "%lld %llu\n", (long long)rel->a, (unsigned long long)rel->b);
    }
    fclose(fp);
}

bool hpcsf_gnfs_extract_factor_ex(hpcsf_value *factor_out,
                               const hpcsf_value *n,
                               const hpcsf_gnfs_poly *poly,
                               const hpcsf_gnfs_fb *fb,
                               const hpcsf_prime_table *pt,
                               const hpcsf_gnfs_rel_set *rs,
                               const uint32_t *rel_indices,
                               uint32_t n_rels, hpcsf_gnfs_sqrt_mode mode, unsigned threads) {
    if (!factor_out || !n || !poly || !fb || !pt || !rs || !rel_indices || n_rels == 0) {
        return false;
    }

    for (uint32_t k = 0; k < n_rels; k++) if (rel_indices[k] >= rs->len) return false;
    _append_dep_for_python(rs, rel_indices, n_rels);

    hpcsf_value x, y, diff, g, m_mod_n, fp_m;
    if (!hpcsf_gnfs_rational_sqrt(&x, n, poly, fb, rs, rel_indices, n_rels)) {
        printf("[sqrt] rational_sqrt failed (n_rels=%u)\n", n_rels);
        return false;
    }
    if (!hpcsf_gnfs_algebraic_sqrt_ex(&y, n, poly, fb, pt, rs, rel_indices, n_rels, mode, threads)) {
        printf("[sqrt] algebraic_sqrt failed (n_rels=%u)\n", n_rels);
        return false;
    }

    hpcsf_mod(&m_mod_n, &poly->m, n);
    _eval_poly_deriv_mod_n(&fp_m, poly, &m_mod_n, n);

    /* Compute prod(a_i - b_i * m) mod N and prod(a_i + b_i * m) mod N */
    hpcsf_value rprod_sub, rprod_add;
    hpcsf_set_u64(&rprod_sub, 1);
    hpcsf_set_u64(&rprod_add, 1);
    for (uint32_t k = 0; k < n_rels; k++) {
        const hpcsf_gnfs_rel *rel = &rs->rels[rel_indices[k]];
        hpcsf_value av, bv, bm, term_sub, term_add;

        if (rel->a >= 0) {
            hpcsf_set_u64(&av, (uint64_t)rel->a);
            hpcsf_mod(&av, &av, n);
        } else {
            hpcsf_value mag;
            hpcsf_set_u64(&mag, ((uint64_t)(-(rel->a + 1)) + 1ULL));
            hpcsf_mod(&mag, &mag, n);
            if (hpcsf_is_zero(&mag)) {
                hpcsf_zero(&av);
            } else {
                hpcsf_sub(&av, n, &mag);
            }
        }

        hpcsf_set_u64(&bv, (uint64_t)rel->b);
        hpcsf_mulmod(&bm, &bv, &m_mod_n, n);

        hpcsf_submod(&term_sub, &av, &bm, n);
        hpcsf_addmod(&term_add, &av, &bm, n);

        hpcsf_mulmod(&rprod_sub, &rprod_sub, &term_sub, n);
        hpcsf_mulmod(&rprod_add, &rprod_add, &term_add, n);
    }

    hpcsf_value x2, y2, fp2, rhs_sub, rhs_add;
    hpcsf_mulmod(&x2, &x, &x, n);
    bool rat_ok = (hpcsf_cmp(&x2, &rprod_sub) == 0);

    hpcsf_mulmod(&fp2, &fp_m, &fp_m, n);
    hpcsf_mulmod(&rhs_sub, &rprod_sub, &fp2, n);
    hpcsf_mulmod(&rhs_add, &rprod_add, &fp2, n);

    hpcsf_mulmod(&y2, &y, &y, n);
    bool y_matches_sub = (hpcsf_cmp(&y2, &rhs_sub) == 0);
    bool y_matches_add = (hpcsf_cmp(&y2, &rhs_add) == 0);

    /* Clear f'(m) denominator on the rational side to match f'(x)^2 * prod(...) */
    hpcsf_mulmod(&x, &x, &fp_m, n);
    hpcsf_mulmod(&x2, &x, &x, n);

    printf("[sqrt] dep=%u: rat_ok=%s y_sub=%s y_add=%s X^2==Y^2? %s\n",
           n_rels,
           rat_ok ? "YES" : "NO",
           y_matches_sub ? "YES" : "NO",
           y_matches_add ? "YES" : "NO",
           (hpcsf_cmp(&x2, &y2) == 0) ? "YES" : "NO");

    if (!rat_ok || !y_matches_sub || hpcsf_cmp(&x2, &y2) != 0) return false;
    char xb[HPCSF_MAX_BITS / 3 + 3], yb[HPCSF_MAX_BITS / 3 + 3];
    printf("[sqrt-witness] X=%s Y=%s\n", hpcsf_to_dec(&x, xb, sizeof(xb)), hpcsf_to_dec(&y, yb, sizeof(yb)));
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
bool hpcsf_gnfs_extract_factor(hpcsf_value *factor_out, const hpcsf_value *n,
                               const hpcsf_gnfs_poly *poly, const hpcsf_gnfs_fb *fb,
                               const hpcsf_prime_table *pt, const hpcsf_gnfs_rel_set *rs,
                               const uint32_t *indices, uint32_t count) {
    return hpcsf_gnfs_extract_factor_ex(factor_out, n, poly, fb, pt, rs, indices, count,
                                        HPCSF_GNFS_SQRT_AUTO, 1);
}
/* A known integral square, independent of sieving/linear algebra, plus a
 * nonsquare and a corrupted candidate. This also exercises two worker counts. */
bool hpcsf_gnfs_sqrt_selftest(void) {
    hpcsf_gnfs_poly poly = {0};
    poly.degree = 3;
    hpcsf_set_u64(&poly.m, 10);
    hpcsf_set_u64(&poly.coeff[0], 1);
    hpcsf_set_u64(&poly.coeff[1], 1);
    hpcsf_set_u64(&poly.coeff[3], 1);
    hpcsf_value n;
    hpcsf_set_u64(&n, 1011);
    hpcsf_prime_table pt;
    if (!hpcsf_primes_init(&pt, 40000)) return false;
    hpcsf_gnfs_fb fb;
    if (!hpcsf_gnfs_fb_build(&fb, &poly, &pt, 50, 50, 8)) {
        hpcsf_primes_free(&pt);
        return false;
    }
    hpcsf_gnfs_rel rel = {0};
    rel.a = 1;
    rel.b = 1;
    hpcsf_gnfs_rel_set rs = {0};
    rs.rels = &rel;
    rs.len = 1;
    uint32_t indices[2] = {0, 0};
    hpcsf_value serial, parallel, reference, sum;
    bool ok = _gnfs_sqrt_crt(&serial, &n, &poly, &fb, &pt, &rs, indices, 2, 1)
           && _gnfs_sqrt_crt(&parallel, &n, &poly, &fb, &pt, &rs, indices, 2, 4)
           && hpcsf_cmp(&serial, &parallel) == 0
           && _gnfs_sqrt_hensel(&reference, &n, &poly, &fb, &pt, &rs, indices, 2, false);
    if (ok) {
        hpcsf_addmod(&sum, &serial, &reference, &n);
        ok = (hpcsf_cmp(&serial, &reference) == 0 || hpcsf_is_zero(&sum))
          && (hpcsf_cmp_u64(&serial, 324) == 0 || hpcsf_cmp_u64(&serial, 687) == 0)
          && !_gnfs_sqrt_crt(&reference, &n, &poly, &fb, &pt, &rs, indices, 1, 1);
    }
    if (ok) {
        hpcsf_value mag[3];
        bool neg[3] = {false, false, false};
        for (int i = 0; i < 3; i++) hpcsf_zero(&mag[i]);
        uint64_t cert_bits;
        unsigned fresh;
        ok = !_crt_certify(&poly, &pt, &rs, indices, 2, mag, neg,
                           pt.count, 0, &cert_bits, &fresh);
    }
    if (ok) {
        rel.a = -1; /* Norm = -1: even valuations cannot justify a global root. */
        ok = !_gnfs_sqrt_crt(&reference, &n, &poly, &fb, &pt, &rs, indices, 1, 1);
    }
    hpcsf_gnfs_fb_free(&fb);
    hpcsf_primes_free(&pt);
    return ok;
}