#include "gnfs_poly.h"
#include "modmath.h"
#include "gnfs_field.h"
#include <string.h>
#include <math.h>

/* Compute floor(n^(1/d)) via integer Newton's method.
 * Uses only hpcsf_value ops from bigint.h. */
static bool _hpcsf_iroot_floor(hpcsf_value *out, const hpcsf_value *n, int d) {
    if (d <= 0) return false;
    if (hpcsf_is_zero(n)) {
        hpcsf_zero(out);
        return true;
    }
    if (d == 1 || hpcsf_is_one(n)) {
        hpcsf_copy(out, n);
        return true;
    }

    int bits = hpcsf_bitlen(n);
    int guess_bits = (bits + d - 1) / d;

    hpcsf_value x, next, x_pow, tmp, q, num;
    hpcsf_zero(&x);
    hpcsf_set_bit(&x, guess_bits); /* strictly >= floor(n^(1/d)) */

    uint64_t dm1 = (uint64_t)(d - 1);
    uint64_t du  = (uint64_t)d;

    for (int iter = 0; iter < 512; iter++) {
        /* x_pow = x^(d-1) */
        hpcsf_set_u64(&x_pow, 1);
        for (int k = 0; k < d - 1; k++) {
            if (!hpcsf_mul(&tmp, &x_pow, &x)) {
                /* overflow on initial guess: halve x and retry */
                hpcsf_shr(&x, &x, 1);
                if (hpcsf_is_zero(&x)) hpcsf_set_u64(&x, 1);
                hpcsf_zero(&x_pow);
                break;
            }
            hpcsf_copy(&x_pow, &tmp);
        }
        if (hpcsf_is_zero(&x_pow)) continue;

        /* q = floor(n / x^(d-1)) */
        if (!hpcsf_divmod(&q, NULL, n, &x_pow)) return false;

        /* next = floor(((d - 1) * x + q) / d) */
        hpcsf_mul_u64(&num, &x, dm1);
        hpcsf_add(&num, &num, &q);
        (void)hpcsf_div_u64(&next, &num, du);

        if (hpcsf_cmp(&next, &x) >= 0) {
            break;
        }
        hpcsf_copy(&x, &next);
    }

    /* Final downward safety adjust in case of overshoot */
    for (;;) {
        hpcsf_set_u64(&x_pow, 1);
        bool ok = true;
        for (int k = 0; k < d; k++) {
            if (!hpcsf_mul(&tmp, &x_pow, &x)) { ok = false; break; }
            hpcsf_copy(&x_pow, &tmp);
        }
        if (ok && hpcsf_cmp(&x_pow, n) <= 0) break;
        if (hpcsf_is_zero(&x)) break;
        hpcsf_sub_u64(&x, &x, 1);
    }

    hpcsf_copy(out, &x);
    return true;
}

/* Precondition: p is prime. Reject degree drop instead of silently
 * running finite-field arithmetic with a zero leading coefficient. */
bool hpcsf_gnfs_poly_is_inert(const hpcsf_gnfs_poly *poly, uint32_t p) {
    if (!poly || poly->degree < 2 || poly->degree > HPCSF_GNFS_MAX_DEG || p < 2) return false;
    gf_poly f;
    _gf_poly_at_prime(&f, poly, p);
    return _gf_is_irreducible(&f, p);
}

/* Search bounded, distinct small prime witnesses. A monic polynomial
 * irreducible modulo any prime is irreducible over Q; absence of a witness
 * is not a proof of reducibility. */
static bool _has_inert_witness(const hpcsf_gnfs_poly *poly) {
    static const uint32_t primes[] = {
        3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
        61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127,
        131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191,
        193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251
    };
    for (size_t i = 0; i < sizeof(primes)/sizeof(primes[0]); i++)
        if (hpcsf_gnfs_poly_is_inert(poly, primes[i])) return true;
    return false;
}

static bool _base_m_candidate(hpcsf_gnfs_poly *out, const hpcsf_value *n,
                              const hpcsf_value *m, int degree) {
    if (hpcsf_cmp_u64(m, 2) < 0) return false;
    hpcsf_gnfs_poly cand = {0};
    cand.degree = degree;
    hpcsf_copy(&cand.m, m);
    hpcsf_value rem, q;
    hpcsf_copy(&rem, n);
    for (int i = 0; i <= degree; i++) {
        if (!hpcsf_divmod(&q, &cand.coeff[i], &rem, m)) return false;
        hpcsf_copy(&rem, &q);
    }
    if (!hpcsf_is_zero(&rem) || !hpcsf_is_one(&cand.coeff[degree]) ||
        hpcsf_is_zero(&cand.coeff[0]) || !hpcsf_gnfs_poly_verify(&cand, n) ||
        !_has_inert_witness(&cand)) return false;
    *out = cand;
    return true;
}

bool hpcsf_gnfs_poly_select_base_m(hpcsf_gnfs_poly *out,
                                   const hpcsf_value *n,
                                   int degree) {
    if (!out || !n || hpcsf_is_zero(n)) return false;
    memset(out, 0, sizeof(*out));
    if (degree <= 0) {
        int bits = hpcsf_bitlen(n);
        if (bits <= 180)      degree = 3;
        else if (bits <= 340) degree = 4;
        else                  degree = 5;
    }
    if (degree < 2 || degree > HPCSF_GNFS_MAX_DEG) return false;

    hpcsf_value m, cand_m, offset, delta;
    if (!_hpcsf_iroot_floor(&m, n, degree)) return false;
    if (_base_m_candidate(out, n, &m, degree)) return true;

    /* Nearby bases preserve small coefficients for ordinary inputs. */
    for (uint64_t i = 1; i <= 8; i++) {
        if (hpcsf_cmp_u64(&m, i + 2) < 0) break;
        hpcsf_sub_u64(&cand_m, &m, i);
        if (_base_m_candidate(out, n, &cand_m, degree)) return true;
    }

    /* On N=t^d-1, nearby bases t-h yield (x+h)^d-1 until
     * h^d crosses m and creates a carry. Jump to that scale rather than
     * spending thousands of attempts on provably reducible translates.
     * This is a bounded heuristic, not general polynomial quality selection. */
    if (!_hpcsf_iroot_floor(&offset, &m, degree) || hpcsf_is_zero(&offset)) return false;
    for (int scale = 0; scale < 6; scale++) {
        for (uint64_t i = 0; i < 16; i++) {
            hpcsf_add_u64(&delta, &offset, i);
            if (hpcsf_cmp(&m, &delta) <= 0) break;
            hpcsf_sub(&cand_m, &m, &delta);
            if (_base_m_candidate(out, n, &cand_m, degree)) return true;
        }
        hpcsf_add(&offset, &offset, &offset);
    }
    return false; /* No supported candidate, not a proof N is prime. */
}

/* Mean log norm on a fixed grid, discounted by simple-root small-prime
 * contributions. This is a relative size/root heuristic, not Murphy E.
 * For primitive pairs a simple root contributes p/(p^2-1) expected
 * p-adic valuation. The common homogeneous b^3 term can be omitted. */
static double _cubic_score(const hpcsf_gnfs_poly *f, int32_t A, uint32_t B,
                           uint32_t ba) {
    uint64_t c[4];
    for (int i = 0; i < 4; i++) c[i] = hpcsf_to_u64(&f->coeff[i]);
    double total = 0.0;
    for (int i = 0; i < 16; i++) for (int j = 0; j < 8; j++) {
        double a = (double)A * (2*i - 15) / 16.0;
        double b = (double)B * (j + 0.5) / 8.0;
        double x = a / b;
        double z = fabs(((x + (double)c[2])*x + (double)c[1])*x + (double)c[0]);
        total += log2(z > 1.0 ? z : 1.0);
    }
    static const uint32_t primes[] = {2,3,5,7,11,13,17,19,23,29,31,37,41,43};
    double correction = 0.0;
    for (size_t i = 0; i < sizeof(primes)/sizeof(primes[0]); i++) {
        uint32_t p = primes[i];
        if (p > ba) break;
        unsigned roots = 0;
        uint64_t a = c[0] % p, b = c[1] % p, t = c[2] % p;
        for (uint32_t x = 0; x < p; x++) {
            if ((((x+t)*x+b)*x+a) % p == 0 &&
                ((3ULL*x+2*t)*x+b) % p != 0) roots++;
        }
        correction += ((double)roots - 1.0)*log2((double)p)*p/((double)p*p-1.0);
    }
    return total / 128.0 - correction;
}

/* Slot zero is always the baseline; remaining slots are distinct candidates
 * sorted by score. Keeping the baseline makes a pilot comparison possible. */
uint32_t hpcsf_gnfs_poly_shortlist(hpcsf_gnfs_poly *out, double *scores, uint32_t cap,
                                 const hpcsf_value *n, int degree, int32_t A,
                                 uint32_t B, uint32_t ba) {
    if (!out || !scores || !cap || A <= 0 || !B || !ba) return 0;
    scores[0] = 0.0;
    if (!hpcsf_gnfs_poly_select_base_m(&out[0], n, degree)) return 0;
    if (out[0].degree != 3 || hpcsf_bitlen(&out[0].m) > 64) return 1;
    scores[0] = _cubic_score(&out[0], A, B, ba);
    if (cap == 1) return 1;
    hpcsf_value m, cand_m, root;
    if (!_hpcsf_iroot_floor(&m, n, 3) || hpcsf_bitlen(&m) > 64 ||
        !_hpcsf_iroot_floor(&root, &m, 2)) return 1;
    uint64_t base = hpcsf_to_u64(&m), step = hpcsf_to_u64(&root);
    uint32_t count = 1;
    for (uint32_t i = 0; i < 4096; i++) {
        uint64_t offset = i < 2048 ? i : step * (i-2048) / 512;
        if (offset >= base || base-offset < 2) continue;
        hpcsf_set_u64(&cand_m, base-offset);
        bool duplicate = false;
        for (uint32_t j = 0; j < count; j++)
            if (hpcsf_cmp(&out[j].m, &cand_m) == 0) { duplicate = true; break; }
        if (duplicate) continue;
        hpcsf_gnfs_poly candidate;
        if (!_base_m_candidate(&candidate, n, &cand_m, 3)) continue;
        double score = _cubic_score(&candidate, A, B, ba);
        if (score >= scores[0]) continue;
        uint32_t pos = 1;
        while (pos < count && scores[pos] <= score) pos++;
        if (pos == cap) continue;
        if (count < cap) count++;
        for (uint32_t j = count-1; j > pos; j--) {
            out[j] = out[j-1]; scores[j] = scores[j-1];
        }
        out[pos] = candidate; scores[pos] = score;
    }
    return count;
}

bool hpcsf_gnfs_poly_select_scored(hpcsf_gnfs_poly *out, const hpcsf_value *n,
                                  int degree, int32_t A, uint32_t B, uint32_t ba,
                                  double *before, double *after) {
    if (!out || !before || !after) return false;
    hpcsf_gnfs_poly candidates[2];
    double scores[2];
    uint32_t count = hpcsf_gnfs_poly_shortlist(candidates, scores, 2, n, degree, A, B, ba);
    if (!count) return false;
    *before = scores[0]; *after = scores[count-1];
    *out = candidates[count-1];
    return true;
}

bool hpcsf_gnfs_poly_verify(const hpcsf_gnfs_poly *poly,
                            const hpcsf_value *n) {
    if (!poly || !n || poly->degree < 1 || poly->degree > HPCSF_GNFS_MAX_DEG) {
        return false;
    }
    hpcsf_value acc, prod;
    hpcsf_copy(&acc, &poly->coeff[poly->degree]);
    for (int i = poly->degree - 1; i >= 0; i--) {
        if (!hpcsf_mul(&prod, &acc, &poly->m)) return false;
        hpcsf_add(&acc, &prod, &poly->coeff[i]);
    }
    return hpcsf_cmp(&acc, n) == 0;
}

uint64_t hpcsf_gnfs_poly_eval_mod_u64(const hpcsf_gnfs_poly *poly,
                                      uint64_t x, uint64_t p) {
    uint64_t xm = x % p;
    uint64_t acc = hpcsf_mod_u64(&poly->coeff[poly->degree], p);
    for (int i = poly->degree - 1; i >= 0; i--) {
        uint64_t c = hpcsf_mod_u64(&poly->coeff[i], p);
        acc = hpcsf_u64_mulmod(acc, xm, p) + c;
        if (acc >= p) acc -= p;
    }
    return acc;
}

uint64_t hpcsf_gnfs_poly_deriv_mod_u64(const hpcsf_gnfs_poly *poly,
                                       uint64_t x, uint64_t p) {
    uint64_t xm = x % p;
    uint64_t acc = 0;
    for (int i = poly->degree; i >= 1; i--) {
        uint64_t c = hpcsf_mod_u64(&poly->coeff[i], p);
        uint64_t term = hpcsf_u64_mulmod(c, (uint64_t)i % p, p);
        acc = hpcsf_u64_mulmod(acc, xm, p) + term;
        if (acc >= p) acc -= p;
    }
    return acc;
}

/* Independent oracle: a cubic over a field is irreducible iff it has
 * no root. Exhaust all small monic cubics, including inseparable cases. */
bool hpcsf_gnfs_poly_selftest(void) {
    static const uint32_t primes[] = {2, 3, 5, 7, 11, 13, 17, 19};
    hpcsf_gnfs_poly poly = {0};
    poly.degree = 3;
    hpcsf_set_u64(&poly.coeff[3], 1);
    for (size_t j = 0; j < sizeof(primes)/sizeof(primes[0]); j++) {
        uint32_t p = primes[j];
        for (uint32_t a = 0; a < p; a++) for (uint32_t b = 0; b < p; b++)
        for (uint32_t c = 0; c < p; c++) {
            hpcsf_set_u64(&poly.coeff[0], a);
            hpcsf_set_u64(&poly.coeff[1], b);
            hpcsf_set_u64(&poly.coeff[2], c);
            bool root = false;
            for (uint32_t x = 0; x < p; x++)
                if ((((x+c)*x+b)*x+a) % p == 0) { root = true; break; }
            if (hpcsf_gnfs_poly_is_inert(&poly, p) == root) return false;
        }
    }
    /* Degree drop and irreducible higher-degree examples over F_2. */
    hpcsf_set_u64(&poly.coeff[3], 2);
    if (hpcsf_gnfs_poly_is_inert(&poly, 2)) return false;
    memset(&poly, 0, sizeof(poly));
    poly.degree = 4;
    hpcsf_set_u64(&poly.coeff[0], 1);
    hpcsf_set_u64(&poly.coeff[1], 1);
    hpcsf_set_u64(&poly.coeff[4], 1);
    if (!hpcsf_gnfs_poly_is_inert(&poly, 2)) return false;
    hpcsf_set_u64(&poly.coeff[1], 0);
    hpcsf_set_u64(&poly.coeff[2], 1); /* (x^2+x+1)^2 */
    if (hpcsf_gnfs_poly_is_inert(&poly, 2)) return false;

    for (int bits = 96; bits <= 120; bits += 24) {
        hpcsf_value n;
        hpcsf_zero(&n); hpcsf_set_bit(&n, bits); hpcsf_sub_u64(&n, &n, 1);
        memset(&poly, 0, sizeof(poly));
        poly.degree = 3;
        hpcsf_set_u64(&poly.coeff[3], 1);
        hpcsf_set_u64(&poly.coeff[2], 6);
        hpcsf_set_u64(&poly.coeff[1], 12);
        hpcsf_set_u64(&poly.coeff[0], 7); /* (x+2)^3-1 */
        if (_has_inert_witness(&poly)) return false;
        if (!hpcsf_gnfs_poly_select_base_m(&poly, &n, 3) ||
            !hpcsf_gnfs_poly_verify(&poly, &n) || !_has_inert_witness(&poly)) return false;
    }
    /* Scored selection must preserve the arithmetic contract and improve
     * the fixed-grid objective on this previously poor generic fixture. */
    hpcsf_value n;
    double before, after;
    if (!hpcsf_from_str(&n, "1038759580579673106522832327472281151") ||
        !hpcsf_gnfs_poly_select_scored(&poly, &n, 3, 262144, 1649, 8000, &before, &after) ||
        !hpcsf_gnfs_poly_verify(&poly, &n) || !_has_inert_witness(&poly) ||
        !(before - after > 5.0)) return false;
    hpcsf_gnfs_poly list[4];
    double scores[4];
    uint32_t count = hpcsf_gnfs_poly_shortlist(list, scores, 4, &n, 3, 262144, 1649, 8000);
    if (count != 4 || hpcsf_cmp(&list[1].m, &poly.m) != 0 ||
        scores[0] != before || scores[1] != after) return false;
    for (uint32_t i = 0; i < count; i++) {
        if (!hpcsf_gnfs_poly_verify(&list[i], &n) || !_has_inert_witness(&list[i])) return false;
        if (i && scores[i] >= scores[0]) return false;
        if (i > 1 && scores[i] < scores[i-1]) return false;
        for (uint32_t j = 0; j < i; j++)
            if (hpcsf_cmp(&list[i].m, &list[j].m) == 0) return false;
    }
    return true;
}
