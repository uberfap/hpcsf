#include "gnfs_poly.h"
#include "modmath.h"
#include <string.h>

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

    hpcsf_value m;
    if (!_hpcsf_iroot_floor(&m, n, degree)) return false;
    if (hpcsf_cmp_u64(&m, 2) < 0) return false;

    out->degree = degree;
    hpcsf_copy(&out->m, &m);

    /* Base-m expansion: N = sum_{i=0}^{d} coeff[i] * m^i */
    hpcsf_value rem, q, r;
    hpcsf_copy(&rem, n);
    int i = 0;
    while (!hpcsf_is_zero(&rem) && i <= HPCSF_GNFS_MAX_DEG) {
        if (!hpcsf_divmod(&q, &r, &rem, &m)) return false;
        hpcsf_copy(&out->coeff[i], &r);
        hpcsf_copy(&rem, &q);
        i++;
    }
    if (!hpcsf_is_zero(&rem)) return false; /* degree too small */
    if (i - 1 != degree) {
        out->degree = i - 1;
    }

    return hpcsf_gnfs_poly_verify(out, n);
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
