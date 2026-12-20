#include "bigint.h"
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <ctype.h>

/* --------------------------------------------------------------------------
 * Basic helpers
 * -------------------------------------------------------------------------- */
void bg_zero(BigInt *a) {
    memset(a->d, 0, sizeof(a->d));
    a->n = 0;
}

void bg_set_u64(BigInt *a, uint64_t v) {
    memset(a->d, 0, sizeof(a->d));
    if (v) {
        a->d[0] = v;
        a->n = 1;
    } else {
        a->n = 0;
    }
}

void bg_copy(BigInt *dst, const BigInt *src) {
    if (dst == src) return;
    int n = src->n;
    for (int i = 0; i < n; i++) dst->d[i] = src->d[i];
    for (int i = n; i < BIGINT_MAX_LIMBS; i++) dst->d[i] = 0;
    dst->n = n;
}

void bg_norm(BigInt *a) {
    int n = a->n;
    if (n > BIGINT_MAX_LIMBS) n = BIGINT_MAX_LIMBS;
    while (n > 0 && a->d[n - 1] == 0) n--;
    a->n = n;
}

int bg_bitlen(const BigInt *a) {
    if (a->n == 0) return 0;
    unsigned long idx;
    _BitScanReverse64(&idx, a->d[a->n - 1]);
    return (a->n - 1) * 64 + (int)idx + 1;
}

int bg_ctz(const BigInt *a) {
    for (int i = 0; i < a->n; i++) {
        if (a->d[i] != 0) {
            unsigned long idx;
            _BitScanForward64(&idx, a->d[i]);
            return i * 64 + (int)idx;
        }
    }
    return 0;
}

int bg_get_bit(const BigInt *a, int bit) {
    if (bit < 0) return 0;
    int w = bit >> 6;
    if (w >= a->n) return 0;
    return (int)((a->d[w] >> (bit & 63)) & 1ULL);
}

void bg_set_bit(BigInt *a, int bit) {
    if (bit < 0 || bit >= BIGINT_MAX_BITS) return;
    int w = bit >> 6;
    if (w >= a->n) {
        for (int i = a->n; i <= w; i++) a->d[i] = 0;
        a->n = w + 1;
    }
    a->d[w] |= (1ULL << (bit & 63));
}

/* --------------------------------------------------------------------------
 * Comparison
 * -------------------------------------------------------------------------- */
int bg_cmp(const BigInt *a, const BigInt *b) {
    if (a->n != b->n) return a->n < b->n ? -1 : 1;
    for (int i = a->n - 1; i >= 0; i--) {
        if (a->d[i] != b->d[i]) return a->d[i] < b->d[i] ? -1 : 1;
    }
    return 0;
}

int bg_cmp_u64(const BigInt *a, uint64_t b) {
    if (b == 0) return a->n == 0 ? 0 : 1;
    if (a->n == 0) return -1;
    if (a->n > 1) return 1;
    if (a->d[0] == b) return 0;
    return a->d[0] < b ? -1 : 1;
}

/* --------------------------------------------------------------------------
 * Shifts
 * -------------------------------------------------------------------------- */
void bg_shl(BigInt *out, const BigInt *a, int bits) {
    if (bits <= 0 || a->n == 0) {
        bg_copy(out, a);
        return;
    }
    int ws = bits >> 6;
    int bs = bits & 63;
    int src_n = a->n;
    if (ws >= BIGINT_MAX_LIMBS) {
        bg_zero(out);
        return;
    }
    BigInt tmp;
    bg_zero(&tmp);
    if (bs == 0) {
        int max_i = src_n;
        if (max_i + ws > BIGINT_MAX_LIMBS) max_i = BIGINT_MAX_LIMBS - ws;
        for (int i = 0; i < max_i; i++) tmp.d[i + ws] = a->d[i];
        tmp.n = max_i + ws;
    } else {
        uint64_t carry = 0;
        for (int i = 0; i < src_n && (i + ws) < BIGINT_MAX_LIMBS; i++) {
            uint64_t v = a->d[i];
            tmp.d[i + ws] = (v << bs) | carry;
            carry = v >> (64 - bs);
        }
        if (carry && src_n + ws < BIGINT_MAX_LIMBS) {
            tmp.d[src_n + ws] = carry;
            tmp.n = src_n + ws + 1;
        } else {
            tmp.n = src_n + ws;
            if (tmp.n > BIGINT_MAX_LIMBS) tmp.n = BIGINT_MAX_LIMBS;
        }
    }
    bg_norm(&tmp);
    bg_copy(out, &tmp);
}

void bg_shr(BigInt *out, const BigInt *a, int bits) {
    if (bits <= 0 || a->n == 0) {
        bg_copy(out, a);
        return;
    }
    int ws = bits >> 6;
    int bs = bits & 63;
    if (ws >= a->n) {
        bg_zero(out);
        return;
    }
    int new_n = a->n - ws;
    BigInt tmp;
    bg_zero(&tmp);
    if (bs == 0) {
        for (int i = 0; i < new_n; i++) tmp.d[i] = a->d[i + ws];
    } else {
        for (int i = 0; i < new_n; i++) {
            uint64_t lo = a->d[i + ws] >> bs;
            uint64_t hi = (i + ws + 1 < a->n) ? (a->d[i + ws + 1] << (64 - bs)) : 0;
            tmp.d[i] = lo | hi;
        }
    }
    tmp.n = new_n;
    bg_norm(&tmp);
    bg_copy(out, &tmp);
}

/* --------------------------------------------------------------------------
 * Add / Sub
 * -------------------------------------------------------------------------- */
void bg_add(BigInt *out, const BigInt *a, const BigInt *b) {
    int max_n = a->n > b->n ? a->n : b->n;
    unsigned char c = 0;
    for (int i = 0; i < max_n; i++) {
        uint64_t av = (i < a->n) ? a->d[i] : 0;
        uint64_t bv = (i < b->n) ? b->d[i] : 0;
        c = _addcarry_u64(c, av, bv, &out->d[i]);
    }
    if (c && max_n < BIGINT_MAX_LIMBS) {
        out->d[max_n] = 1;
        out->n = max_n + 1;
    } else {
        out->n = max_n;
    }
    for (int i = out->n; i < BIGINT_MAX_LIMBS; i++) out->d[i] = 0;
    bg_norm(out);
}

void bg_add_u64(BigInt *out, const BigInt *a, uint64_t b) {
    BigInt tmp;
    bg_set_u64(&tmp, b);
    bg_add(out, a, &tmp);
}

void bg_sub(BigInt *out, const BigInt *a, const BigInt *b) {
    int n = a->n;
    unsigned char c = 0;
    for (int i = 0; i < n; i++) {
        uint64_t bv = (i < b->n) ? b->d[i] : 0;
        c = _subborrow_u64(c, a->d[i], bv, &out->d[i]);
    }
    for (int i = n; i < BIGINT_MAX_LIMBS; i++) out->d[i] = 0;
    out->n = n;
    bg_norm(out);
}

void bg_sub_u64(BigInt *out, const BigInt *a, uint64_t b) {
    BigInt tmp;
    bg_set_u64(&tmp, b);
    bg_sub(out, a, &tmp);
}

/* --------------------------------------------------------------------------
 * Multiplication & Squaring
 * -------------------------------------------------------------------------- */
void bg_mul_u64(BigInt *out, const BigInt *a, uint64_t b) {
    if (a->n == 0 || b == 0) {
        bg_zero(out);
        return;
    }
    uint64_t carry = 0;
    int n = a->n;
    for (int i = 0; i < n; i++) {
        uint64_t hi, lo, s;
        lo = _umul128(a->d[i], b, &hi);
        unsigned char c = _addcarry_u64(0, lo, carry, &s);
        out->d[i] = s;
        carry = hi + c;
    }
    if (carry && n < BIGINT_MAX_LIMBS) {
        out->d[n] = carry;
        out->n = n + 1;
    } else {
        out->n = n;
    }
    for (int i = out->n; i < BIGINT_MAX_LIMBS; i++) out->d[i] = 0;
    bg_norm(out);
}

static int raw_mul(uint64_t *res, const uint64_t *a, int na, const uint64_t *b, int nb) {
    int rn = na + nb;
    memset(res, 0, (size_t)rn * sizeof(uint64_t));
    for (int i = 0; i < na; i++) {
        uint64_t ai = a[i];
        if (ai == 0) continue;
        uint64_t carry = 0;
        for (int j = 0; j < nb; j++) {
            uint64_t hi, lo, s1, s2;
            lo = _umul128(ai, b[j], &hi);
            unsigned char c1 = _addcarry_u64(0, res[i + j], lo, &s1);
            unsigned char c2 = _addcarry_u64(0, s1, carry, &s2);
            res[i + j] = s2;
            carry = hi + c1 + c2;
        }
        res[i + nb] += carry;
    }
    while (rn > 0 && res[rn - 1] == 0) rn--;
    return rn;
}

bool bg_mul(BigInt *out, const BigInt *a, const BigInt *b) {
    if (a->n == 0 || b->n == 0) {
        bg_zero(out);
        return true;
    }
    uint64_t res[BIGINT_MAX_LIMBS * 2];
    int rn = raw_mul(res, a->d, a->n, b->d, b->n);
    bool exact = (rn <= BIGINT_MAX_LIMBS);
    int copy_n = exact ? rn : BIGINT_MAX_LIMBS;
    for (int i = 0; i < copy_n; i++) out->d[i] = res[i];
    for (int i = copy_n; i < BIGINT_MAX_LIMBS; i++) out->d[i] = 0;
    out->n = copy_n;
    bg_norm(out);
    return exact;
}

bool bg_sqr(BigInt *out, const BigInt *a) {
    return bg_mul(out, a, a);
}

/* --------------------------------------------------------------------------
 * Division & Modulo (Knuth Algorithm D)
 * -------------------------------------------------------------------------- */
uint64_t bg_div_u64(BigInt *q, const BigInt *a, uint64_t d) {
    uint64_t rem = 0;
    int n = a->n;
    if (q) {
        for (int i = n - 1; i >= 0; i--) {
            q->d[i] = _udiv128(rem, a->d[i], d, &rem);
        }
        for (int i = n; i < BIGINT_MAX_LIMBS; i++) q->d[i] = 0;
        q->n = n;
        bg_norm(q);
    } else {
        for (int i = n - 1; i >= 0; i--) {
            (void)_udiv128(rem, a->d[i], d, &rem);
        }
    }
    return rem;
}

uint64_t bg_mod_u64(const BigInt *a, uint64_t d) {
    return bg_div_u64(NULL, a, d);
}

static int raw_divmod(uint64_t *q_out, uint64_t *r_out,
                      const uint64_t *u_in, int m,
                      const uint64_t *v_in, int n) {
    /* Normalize: shift left so top bit of v[n-1] is 1 */
    unsigned long lz_idx;
    _BitScanReverse64(&lz_idx, v_in[n - 1]);
    int shift = 63 - (int)lz_idx;

    uint64_t v[BIGINT_MAX_LIMBS + 1];
    uint64_t u[BIGINT_MAX_LIMBS * 2 + 2];
    memset(v, 0, sizeof(v));
    memset(u, 0, sizeof(u));

    if (shift == 0) {
        for (int i = 0; i < n; i++) v[i] = v_in[i];
        for (int i = 0; i < m; i++) u[i] = u_in[i];
        u[m] = 0;
    } else {
        for (int i = n - 1; i > 0; i--) {
            v[i] = (v_in[i] << shift) | (v_in[i - 1] >> (64 - shift));
        }
        v[0] = v_in[0] << shift;

        u[m] = u_in[m - 1] >> (64 - shift);
        for (int i = m - 1; i > 0; i--) {
            u[i] = (u_in[i] << shift) | (u_in[i - 1] >> (64 - shift));
        }
        u[0] = u_in[0] << shift;
    }

    int qlen = m - n + 1;
    uint64_t vn1 = v[n - 1];
    uint64_t vn2 = v[n - 2];

    for (int j = qlen - 1; j >= 0; j--) {
        uint64_t qhat, rhat;
        if (u[j + n] >= vn1) {
            qhat = UINT64_MAX;
            /* Check if u[j+n] == vn1: then rhat = u[j+n-1] + vn1 (may overflow). */
            unsigned char ov = 0;
            if (u[j + n] == vn1) {
                ov = _addcarry_u64(0, u[j + n - 1], vn1, &rhat);
            } else {
                ov = 1;
                rhat = 0;
            }
            while (!ov) {
                uint64_t hi, lo;
                lo = _umul128(qhat, vn2, &hi);
                if (hi > rhat || (hi == rhat && lo > u[j + n - 2])) {
                    qhat--;
                    ov = _addcarry_u64(0, rhat, vn1, &rhat);
                } else {
                    break;
                }
            }
        } else {
            qhat = _udiv128(u[j + n], u[j + n - 1], vn1, &rhat);
            for (;;) {
                uint64_t hi, lo;
                lo = _umul128(qhat, vn2, &hi);
                if (hi > rhat || (hi == rhat && lo > u[j + n - 2])) {
                    qhat--;
                    unsigned char ov = _addcarry_u64(0, rhat, vn1, &rhat);
                    if (ov) break;
                } else {
                    break;
                }
            }
        }

        /* Multiply and subtract: u[j..j+n] -= qhat * v[0..n-1] */
        uint64_t carry = 0;
        unsigned char borrow = 0;
        for (int i = 0; i < n; i++) {
            uint64_t hi, lo, prod_lo;
            lo = _umul128(qhat, v[i], &hi);
            unsigned char c1 = _addcarry_u64(0, lo, carry, &prod_lo);
            carry = hi + c1;
            borrow = _subborrow_u64(borrow, u[j + i], prod_lo, &u[j + i]);
        }
        borrow = _subborrow_u64(borrow, u[j + n], carry, &u[j + n]);

        if (borrow) {
            /* qhat was 1 too large: add back v */
            qhat--;
            unsigned char c = 0;
            for (int i = 0; i < n; i++) {
                c = _addcarry_u64(c, u[j + i], v[i], &u[j + i]);
            }
            u[j + n] += c;
        }
        if (q_out) q_out[j] = qhat;
    }

    if (r_out) {
        if (shift == 0) {
            for (int i = 0; i < n; i++) r_out[i] = u[i];
        } else {
            for (int i = 0; i < n - 1; i++) {
                r_out[i] = (u[i] >> shift) | (u[i + 1] << (64 - shift));
            }
            r_out[n - 1] = u[n - 1] >> shift;
        }
    }
    return qlen;
}

bool bg_divmod(BigInt *q, BigInt *r, const BigInt *a, const BigInt *b) {
    if (b->n == 0) return false;
    int cmp = bg_cmp(a, b);
    if (cmp < 0) {
        if (r) bg_copy(r, a);
        if (q) bg_zero(q);
        return true;
    }
    if (cmp == 0) {
        if (q) bg_set_u64(q, 1);
        if (r) bg_zero(r);
        return true;
    }
    if (b->n == 1) {
        uint64_t rem = bg_div_u64(q, a, b->d[0]);
        if (r) bg_set_u64(r, rem);
        return true;
    }
    uint64_t qbuf[BIGINT_MAX_LIMBS];
    uint64_t rbuf[BIGINT_MAX_LIMBS];
    memset(qbuf, 0, sizeof(qbuf));
    memset(rbuf, 0, sizeof(rbuf));
    int qlen = raw_divmod(q ? qbuf : NULL, r ? rbuf : NULL, a->d, a->n, b->d, b->n);
    if (q) {
        bg_zero(q);
        for (int i = 0; i < qlen; i++) q->d[i] = qbuf[i];
        q->n = qlen;
        bg_norm(q);
    }
    if (r) {
        bg_zero(r);
        for (int i = 0; i < b->n; i++) r->d[i] = rbuf[i];
        r->n = b->n;
        bg_norm(r);
    }
    return true;
}

void bg_mod(BigInt *r, const BigInt *a, const BigInt *m) {
    bg_divmod(NULL, r, a, m);
}

static void raw_mod_wide(BigInt *out, const uint64_t *prod, int plen, const BigInt *m) {
    if (plen == 0) {
        bg_zero(out);
        return;
    }
    if (plen < m->n) {
        bg_zero(out);
        for (int i = 0; i < plen; i++) out->d[i] = prod[i];
        out->n = plen;
        bg_norm(out);
        return;
    }
    if (m->n == 1) {
        uint64_t rem = 0;
        for (int i = plen - 1; i >= 0; i--) {
            (void)_udiv128(rem, prod[i], m->d[0], &rem);
        }
        bg_set_u64(out, rem);
        return;
    }
    uint64_t rbuf[BIGINT_MAX_LIMBS];
    memset(rbuf, 0, sizeof(rbuf));
    raw_divmod(NULL, rbuf, prod, plen, m->d, m->n);
    bg_zero(out);
    for (int i = 0; i < m->n; i++) out->d[i] = rbuf[i];
    out->n = m->n;
    bg_norm(out);
}

void bg_mulmod(BigInt *out, const BigInt *a, const BigInt *b, const BigInt *m) {
    uint64_t prod[BIGINT_MAX_LIMBS * 2];
    int plen = raw_mul(prod, a->d, a->n, b->d, b->n);
    raw_mod_wide(out, prod, plen, m);
}

void bg_addmod(BigInt *out, const BigInt *a, const BigInt *b, const BigInt *m) {
    BigInt s;
    bg_add(&s, a, b);
    if (bg_cmp(&s, m) >= 0) bg_sub(&s, &s, m);
    if (bg_cmp(&s, m) >= 0) bg_mod(&s, &s, m);
    bg_copy(out, &s);
}

void bg_submod(BigInt *out, const BigInt *a, const BigInt *b, const BigInt *m) {
    BigInt d;
    if (bg_cmp(a, b) >= 0) {
        bg_sub(&d, a, b);
    } else {
        bg_add(&d, a, m);
        bg_sub(&d, &d, b);
    }
    bg_copy(out, &d);
}

/* --------------------------------------------------------------------------
 * String I/O
 * -------------------------------------------------------------------------- */
bool bg_from_str(BigInt *a, const char *s) {
    bg_zero(a);
    while (*s && isspace((unsigned char)*s)) s++;
    if (*s == '+') s++;
    if (*s == '\0') return false;

    if (s[0] == '0' && (s[1] == 'x' || s[1] == 'X')) {
        s += 2;
        if (*s == '\0') return false;
        while (*s && !isspace((unsigned char)*s)) {
            int nib;
            if (*s >= '0' && *s <= '9') nib = *s - '0';
            else if (*s >= 'a' && *s <= 'f') nib = 10 + (*s - 'a');
            else if (*s >= 'A' && *s <= 'F') nib = 10 + (*s - 'A');
            else return false;
            bg_shl(a, a, 4);
            if (a->n == 0) {
                if (nib) { a->d[0] = (uint64_t)nib; a->n = 1; }
            } else {
                a->d[0] |= (uint64_t)nib;
            }
            s++;
        }
        return true;
    }

    /* Fast decimal parse in chunks of 19 digits (10^19 < 2^64) */
    uint64_t chunk = 0;
    uint64_t mult = 1;
    int digits = 0;
    bool seen = false;
    while (*s && !isspace((unsigned char)*s)) {
        if (*s < '0' || *s > '9') return false;
        seen = true;
        chunk = chunk * 10 + (uint64_t)(*s - '0');
        mult *= 10;
        digits++;
        if (digits == 19) {
            bg_mul_u64(a, a, mult);
            bg_add_u64(a, a, chunk);
            chunk = 0;
            mult = 1;
            digits = 0;
        }
        s++;
    }
    if (!seen) return false;
    if (digits > 0) {
        bg_mul_u64(a, a, mult);
        bg_add_u64(a, a, chunk);
    }
    return true;
}

char *bg_to_dec(const BigInt *a, char *buf, size_t buf_size) {
    if (buf_size < 2) return NULL;
    if (bg_is_zero(a)) {
        buf[0] = '0';
        buf[1] = '\0';
        return buf;
    }
    BigInt tmp;
    bg_copy(&tmp, a);
    uint64_t chunks[150];
    int nc = 0;
    const uint64_t BASE = 10000000000000000000ULL; /* 10^19 */
    while (!bg_is_zero(&tmp)) {
        chunks[nc++] = bg_div_u64(&tmp, &tmp, BASE);
    }
    size_t pos = 0;
    pos += (size_t)snprintf(buf + pos, buf_size - pos, "%llu", (unsigned long long)chunks[nc - 1]);
    for (int i = nc - 2; i >= 0 && pos + 19 < buf_size; i--) {
        pos += (size_t)snprintf(buf + pos, buf_size - pos, "%019llu", (unsigned long long)chunks[i]);
    }
    return buf;
}

char *bg_to_hex(const BigInt *a, char *buf, size_t buf_size) {
    if (buf_size < 4) return NULL;
    if (bg_is_zero(a)) {
        snprintf(buf, buf_size, "0x0");
        return buf;
    }
    size_t pos = 0;
    pos += (size_t)snprintf(buf + pos, buf_size - pos, "0x%llx", (unsigned long long)a->d[a->n - 1]);
    for (int i = a->n - 2; i >= 0 && pos + 16 < buf_size; i--) {
        pos += (size_t)snprintf(buf + pos, buf_size - pos, "%016llx", (unsigned long long)a->d[i]);
    }
    return buf;
}

/* --------------------------------------------------------------------------
 * Number theory
 * -------------------------------------------------------------------------- */
uint64_t gcd_u64(uint64_t a, uint64_t b) {
    if (a == 0) return b;
    if (b == 0) return a;
    unsigned long tz_a, tz_b;
    _BitScanForward64(&tz_a, a);
    _BitScanForward64(&tz_b, b);
    unsigned long shift = tz_a < tz_b ? tz_a : tz_b;
    a >>= tz_a;
    for (;;) {
        unsigned long tz;
        _BitScanForward64(&tz, b);
        b >>= tz;
        if (a > b) { uint64_t t = a; a = b; b = t; }
        b -= a;
        if (b == 0) return a << shift;
    }
}

void bg_gcd(BigInt *out, const BigInt *a, const BigInt *b) {
    if (bg_is_zero(a)) { bg_copy(out, b); return; }
    if (bg_is_zero(b)) { bg_copy(out, a); return; }
    if (a->n == 1 && b->n == 1) {
        bg_set_u64(out, gcd_u64(a->d[0], b->d[0]));
        return;
    }
    BigInt u, v;
    bg_copy(&u, a);
    bg_copy(&v, b);
    int shift_u = bg_ctz(&u);
    int shift_v = bg_ctz(&v);
    int shift = shift_u < shift_v ? shift_u : shift_v;
    bg_shr(&u, &u, shift_u);
    for (;;) {
        bg_shr(&v, &v, bg_ctz(&v));
        int c = bg_cmp(&u, &v);
        if (c == 0) break;
        if (c > 0) { BigInt t = u; u = v; v = t; }
        bg_sub(&v, &v, &u);
    }
    bg_shl(out, &u, shift);
}

uint64_t modinv_u64(uint64_t a, uint64_t m) {
    if (m <= 1) return 0;
    a %= m;
    if (a == 0) return 0;
    uint64_t t = 0, newt = 1;
    uint64_t r = m, newr = a;
    while (newr != 0) {
        uint64_t q = r / newr;
        uint64_t tmp_r = r - q * newr;
        r = newr;
        newr = tmp_r;

        /* Track t mod m unsigned */
        uint64_t hi, lo, rem;
        lo = _umul128(q, newt, &hi);
        (void)_udiv128(hi % m, lo, m, &rem);
        uint64_t tmp_t = (t >= rem) ? (t - rem) : (t + m - rem);
        t = newt;
        newt = tmp_t;
    }
    if (r != 1) return 0;
    return t;
}

bool bg_modinv(BigInt *out, const BigInt *a, const BigInt *m) {
    if (bg_is_zero(m)) return false;
    BigInt r, newr, t, newt, q, rem, prod;
    bg_copy(&r, m);
    bg_mod(&newr, a, m);
    if (bg_is_zero(&newr)) return false;
    bg_zero(&t);
    bg_set_u64(&newt, 1);
    while (!bg_is_zero(&newr)) {
        bg_divmod(&q, &rem, &r, &newr);
        r = newr;
        newr = rem;

        bg_mulmod(&prod, &q, &newt, m);
        BigInt tmp_t;
        bg_submod(&tmp_t, &t, &prod, m);
        t = newt;
        newt = tmp_t;
    }
    if (!bg_is_one(&r)) return false;
    bg_copy(out, &t);
    return true;
}

void bg_powmod(BigInt *out, const BigInt *base, const BigInt *exp, const BigInt *m) {
    if (bg_is_one(m)) { bg_zero(out); return; }
    if (bg_is_odd(m)) {
        MontCtx ctx;
        mont_init(&ctx, m);
        BigInt bm, res_m;
        mont_to(&ctx, &bm, base);
        mont_pow(&ctx, &res_m, &bm, exp);
        mont_from(&ctx, out, &res_m);
        return;
    }
    BigInt res, b;
    bg_set_u64(&res, 1);
    bg_mod(&b, base, m);
    int bits = bg_bitlen(exp);
    for (int i = bits - 1; i >= 0; i--) {
        bg_mulmod(&res, &res, &res, m);
        if (bg_get_bit(exp, i)) {
            bg_mulmod(&res, &res, &b, m);
        }
    }
    bg_copy(out, &res);
}

void bg_powmod_u64(BigInt *out, const BigInt *base, uint64_t exp, const BigInt *m) {
    BigInt e;
    bg_set_u64(&e, exp);
    bg_powmod(out, base, &e, m);
}

/* --------------------------------------------------------------------------
 * Integer roots & perfect power check
 * -------------------------------------------------------------------------- */
void bg_isqrt(BigInt *out, const BigInt *n) {
    if (bg_is_zero(n)) { bg_zero(out); return; }
    if (bg_cmp_u64(n, 3) <= 0) { bg_set_u64(out, 1); return; }
    int bl = bg_bitlen(n);
    BigInt x, y, q;
    bg_zero(&x);
    bg_set_bit(&x, (bl + 1) / 2);
    for (;;) {
        bg_divmod(&q, NULL, n, &x);
        bg_add(&y, &x, &q);
        bg_shr(&y, &y, 1);
        if (bg_cmp(&y, &x) >= 0) break;
        bg_copy(&x, &y);
    }
    bg_copy(out, &x);
}

bool bg_is_square(BigInt *root_out, const BigInt *n) {
    BigInt r, r2;
    bg_isqrt(&r, n);
    if (!bg_sqr(&r2, &r)) return false;
    if (bg_cmp(&r2, n) == 0) {
        if (root_out) bg_copy(root_out, &r);
        return true;
    }
    return false;
}

static bool bg_pow_u32_cmp(const BigInt *base, uint32_t k, const BigInt *target, int *cmp_out) {
    BigInt res, b;
    bg_set_u64(&res, 1);
    bg_copy(&b, base);
    uint32_t e = k;
    while (e > 0) {
        if (e & 1U) {
            if (!bg_mul(&res, &res, &b) || bg_cmp(&res, target) > 0) {
                *cmp_out = 1;
                return true;
            }
        }
        e >>= 1;
        if (e > 0) {
            if (!bg_sqr(&b, &b) || bg_cmp(&b, target) > 0) {
                *cmp_out = 1;
                return true;
            }
        }
    }
    *cmp_out = bg_cmp(&res, target);
    return true;
}

bool bg_iroot_u32(BigInt *root_out, const BigInt *n, uint32_t k) {
    if (k == 1) {
        if (root_out) bg_copy(root_out, n);
        return true;
    }
    if (k == 2) return bg_is_square(root_out, n);
    if (bg_cmp_u64(n, 1) <= 0) {
        if (root_out) bg_copy(root_out, n);
        return true;
    }
    int bl = bg_bitlen(n);
    int rbits = (bl + (int)k - 1) / (int)k;
    BigInt lo, hi, mid;
    bg_set_u64(&lo, 1);
    bg_zero(&hi);
    bg_set_bit(&hi, rbits);
    while (bg_cmp(&lo, &hi) <= 0) {
        bg_add(&mid, &lo, &hi);
        bg_shr(&mid, &mid, 1);
        int cmp;
        bg_pow_u32_cmp(&mid, k, n, &cmp);
        if (cmp == 0) {
            if (root_out) bg_copy(root_out, &mid);
            return true;
        } else if (cmp < 0) {
            bg_add_u64(&lo, &mid, 1);
        } else {
            bg_sub_u64(&hi, &mid, 1);
        }
    }
    return false;
}

bool bg_is_perfect_power(BigInt *base_out, uint32_t *k_out, const BigInt *n) {
    if (bg_cmp_u64(n, 3) <= 0) return false;
    int bl = bg_bitlen(n);
    /* Only need to test prime exponents k <= bitlen(n) */
    for (int k = 2; k <= bl; k++) {
        bool is_prime = true;
        for (int d = 2; d * d <= k; d++) {
            if (k % d == 0) { is_prime = false; break; }
        }
        if (!is_prime) continue;
        BigInt root;
        if (bg_iroot_u32(&root, n, (uint32_t)k)) {
            if (base_out) bg_copy(base_out, &root);
            if (k_out) *k_out = (uint32_t)k;
            return true;
        }
    }
    return false;
}

/* --------------------------------------------------------------------------
 * 64-bit Montgomery
 * -------------------------------------------------------------------------- */
static uint64_t inv_mod_2_64(uint64_t a) {
    /* Newton's method: a must be odd. 6 iterations suffice for 64 bits. */
    uint64_t x = a;
    x *= 2 - a * x;
    x *= 2 - a * x;
    x *= 2 - a * x;
    x *= 2 - a * x;
    x *= 2 - a * x;
    x *= 2 - a * x;
    return x;
}

void mont64_init(Mont64 *ctx, uint64_t mod) {
    ctx->mod = mod;
    ctx->n0inv = (uint64_t)(0ULL - inv_mod_2_64(mod));
    /* one = 2^64 mod mod */
    uint64_t rem;
    (void)_udiv128(1ULL, 0ULL, mod, &rem);
    ctx->one = rem;
    /* r2 = (2^64)^2 mod mod */
    uint64_t hi, lo;
    lo = _umul128(rem, rem, &hi);
    (void)_udiv128(hi, lo, mod, &rem);
    ctx->r2 = rem;
}

uint64_t mont64_pow(const Mont64 *ctx, uint64_t base_m, uint64_t exp) {
    uint64_t res = ctx->one;
    uint64_t b = base_m;
    while (exp) {
        if (exp & 1ULL) res = mont64_mul(ctx, res, b);
        exp >>= 1;
        if (exp) b = mont64_mul(ctx, b, b);
    }
    return res;
}

/* --------------------------------------------------------------------------
 * Multi-limb Montgomery (CIOS)
 * -------------------------------------------------------------------------- */
bool mont_init(MontCtx *ctx, const BigInt *mod) {
    if (mod->n == 0 || bg_is_even(mod)) return false;
    bg_copy(&ctx->mod, mod);
    ctx->n = mod->n;
    ctx->n0inv = (uint64_t)(0ULL - inv_mod_2_64(mod->d[0]));

    /* one = 2^(64*n) mod N */
    BigInt r;
    bg_zero(&r);
    if (ctx->n < BIGINT_MAX_LIMBS) {
        r.d[ctx->n] = 1;
        r.n = ctx->n + 1;
        bg_mod(&ctx->one, &r, mod);
    } else {
        /* 2^4096 mod N = (2^4096 - N) mod N via one subtraction + double */
        BigInt two_pow;
        bg_set_u64(&two_pow, 1);
        for (int i = 0; i < ctx->n * 64; i++) {
            bg_addmod(&two_pow, &two_pow, &two_pow, mod);
        }
        bg_copy(&ctx->one, &two_pow);
    }

    /* r2 = one^2 mod N */
    bg_mulmod(&ctx->r2, &ctx->one, &ctx->one, mod);
    return true;
}

void mont_add_raw(const MontCtx *ctx, uint64_t *out, const uint64_t *a, const uint64_t *b) {
    int n = ctx->n;
    const uint64_t *mod = ctx->mod.d;
    unsigned char c = 0;
    for (int i = 0; i < n; i++) {
        c = _addcarry_u64(c, a[i], b[i], &out[i]);
    }
    int ge = c;
    if (!ge) {
        for (int i = n - 1; i >= 0; i--) {
            if (out[i] != mod[i]) { ge = out[i] > mod[i]; break; }
            if (i == 0) ge = 1;
        }
    }
    if (ge) {
        unsigned char br = 0;
        for (int i = 0; i < n; i++) {
            br = _subborrow_u64(br, out[i], mod[i], &out[i]);
        }
    }
}

void mont_sub_raw(const MontCtx *ctx, uint64_t *out, const uint64_t *a, const uint64_t *b) {
    int n = ctx->n;
    const uint64_t *mod = ctx->mod.d;
    unsigned char br = 0;
    for (int i = 0; i < n; i++) {
        br = _subborrow_u64(br, a[i], b[i], &out[i]);
    }
    if (br) {
        unsigned char c = 0;
        for (int i = 0; i < n; i++) {
            c = _addcarry_u64(c, out[i], mod[i], &out[i]);
        }
    }
}

void mont_mul_raw(const MontCtx *ctx, uint64_t *out, const uint64_t *a, const uint64_t *b) {
    const int n = ctx->n;
    const uint64_t *mod = ctx->mod.d;
    const uint64_t n0inv = ctx->n0inv;

    /* Fast path for 1-limb (64-bit) */
    if (n == 1) {
        uint64_t hi, lo, mhi, mlo, t;
        lo = _umul128(a[0], b[0], &hi);
        uint64_t m = lo * n0inv;
        mlo = _umul128(m, mod[0], &mhi);
        unsigned char c = _addcarry_u64(0, lo, mlo, &lo);
        unsigned char c2 = _addcarry_u64(c, hi, mhi, &t);
        if (c2 || t >= mod[0]) t -= mod[0];
        out[0] = t;
        return;
    }

    uint64_t t[BIGINT_MAX_LIMBS + 2];
    for (int i = 0; i < n + 2; i++) t[i] = 0;

    for (int i = 0; i < n; i++) {
        uint64_t ai = a[i];
        uint64_t carry = 0;
        for (int j = 0; j < n; j++) {
            uint64_t hi, lo, s1, s2;
            lo = _umul128(ai, b[j], &hi);
            unsigned char c1 = _addcarry_u64(0, t[j], lo, &s1);
            unsigned char c2 = _addcarry_u64(0, s1, carry, &s2);
            t[j] = s2;
            carry = hi + c1 + c2;
        }
        unsigned char topc = _addcarry_u64(0, t[n], carry, &t[n]);
        t[n + 1] += topc;

        uint64_t m = t[0] * n0inv;
        uint64_t hi0, lo0, s0;
        lo0 = _umul128(m, mod[0], &hi0);
        unsigned char c0 = _addcarry_u64(0, t[0], lo0, &s0);
        carry = hi0 + c0;

        for (int j = 1; j < n; j++) {
            uint64_t hi, lo, s1, s2;
            lo = _umul128(m, mod[j], &hi);
            unsigned char c1 = _addcarry_u64(0, t[j], lo, &s1);
            unsigned char c2 = _addcarry_u64(0, s1, carry, &s2);
            t[j - 1] = s2;
            carry = hi + c1 + c2;
        }
        unsigned char fc = _addcarry_u64(0, t[n], carry, &t[n - 1]);
        t[n] = t[n + 1] + fc;
        t[n + 1] = 0;
    }

    int ge = (t[n] != 0);
    if (!ge) {
        for (int i = n - 1; i >= 0; i--) {
            if (t[i] != mod[i]) { ge = t[i] > mod[i]; break; }
            if (i == 0) ge = 1;
        }
    }
    if (ge) {
        unsigned char br = 0;
        for (int i = 0; i < n; i++) {
            br = _subborrow_u64(br, t[i], mod[i], &out[i]);
        }
    } else {
        for (int i = 0; i < n; i++) out[i] = t[i];
    }
}

void mont_sqr_raw(const MontCtx *ctx, uint64_t *out, const uint64_t *a) {
    mont_mul_raw(ctx, out, a, a);
}

void mont_to(const MontCtx *ctx, BigInt *out, const BigInt *a) {
    BigInt tmp;
    if (bg_cmp(a, &ctx->mod) >= 0) bg_mod(&tmp, a, &ctx->mod);
    else bg_copy(&tmp, a);
    uint64_t res[BIGINT_MAX_LIMBS] = {0};
    mont_mul_raw(ctx, res, tmp.d, ctx->r2.d);
    bg_zero(out);
    for (int i = 0; i < ctx->n; i++) out->d[i] = res[i];
    out->n = ctx->n;
    bg_norm(out);
}

void mont_from(const MontCtx *ctx, BigInt *out, const BigInt *a) {
    uint64_t one[BIGINT_MAX_LIMBS] = {0};
    one[0] = 1;
    uint64_t res[BIGINT_MAX_LIMBS] = {0};
    mont_mul_raw(ctx, res, a->d, one);
    bg_zero(out);
    for (int i = 0; i < ctx->n; i++) out->d[i] = res[i];
    out->n = ctx->n;
    bg_norm(out);
}

void mont_mul(const MontCtx *ctx, BigInt *out, const BigInt *a, const BigInt *b) {
    uint64_t res[BIGINT_MAX_LIMBS] = {0};
    mont_mul_raw(ctx, res, a->d, b->d);
    bg_zero(out);
    for (int i = 0; i < ctx->n; i++) out->d[i] = res[i];
    out->n = ctx->n;
    bg_norm(out);
}

void mont_sqr(const MontCtx *ctx, BigInt *out, const BigInt *a) {
    mont_mul(ctx, out, a, a);
}

void mont_add(const MontCtx *ctx, BigInt *out, const BigInt *a, const BigInt *b) {
    uint64_t res[BIGINT_MAX_LIMBS] = {0};
    mont_add_raw(ctx, res, a->d, b->d);
    bg_zero(out);
    for (int i = 0; i < ctx->n; i++) out->d[i] = res[i];
    out->n = ctx->n;
    bg_norm(out);
}

void mont_sub(const MontCtx *ctx, BigInt *out, const BigInt *a, const BigInt *b) {
    uint64_t res[BIGINT_MAX_LIMBS] = {0};
    mont_sub_raw(ctx, res, a->d, b->d);
    bg_zero(out);
    for (int i = 0; i < ctx->n; i++) out->d[i] = res[i];
    out->n = ctx->n;
    bg_norm(out);
}

void mont_pow(const MontCtx *ctx, BigInt *out, const BigInt *base_m, const BigInt *exp) {
    BigInt res;
    bg_copy(&res, &ctx->one);
    int bits = bg_bitlen(exp);
    for (int i = bits - 1; i >= 0; i--) {
        mont_sqr_raw(ctx, res.d, res.d);
        if (bg_get_bit(exp, i)) {
            mont_mul_raw(ctx, res.d, res.d, base_m->d);
        }
    }
    res.n = ctx->n;
    bg_norm(&res);
    bg_copy(out, &res);
}

void mont_pow_u64(const MontCtx *ctx, BigInt *out, const BigInt *base_m, uint64_t exp) {
    BigInt e;
    bg_set_u64(&e, exp);
    mont_pow(ctx, out, base_m, &e);
}
