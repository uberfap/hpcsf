#ifndef HPCSF_BIGINT_H
#define HPCSF_BIGINT_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>
#include <intrin.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Default 8192 bits; optional 16384-bit experimental build.
 * All translation units must use the same limb count. */
#ifndef HPCSF_MAX_LIMBS
#define HPCSF_MAX_LIMBS 128
#endif
#define HPCSF_MAX_BITS  (HPCSF_MAX_LIMBS * 64)

typedef struct {
    uint64_t d[HPCSF_MAX_LIMBS];
    int n; /* number of active limbs; 0 represents value 0 */
} hpcsf_value;

/* Montgomery context for an odd modulus N (1 <= N.n <= HPCSF_MAX_LIMBS) */
typedef struct {
    hpcsf_value mod;        /* modulus N */
    hpcsf_value r2;         /* R^2 mod N, where R = 2^(64*n) */
    hpcsf_value one;        /* R mod N (Montgomery representation of 1) */
    uint64_t n0inv;    /* -N[0]^(-1) mod 2^64 */
    int n;             /* active limb count of N */
} hpcsf_mont_ctx;

/* Fast 64-bit Montgomery context for odd moduli < 2^64 */
typedef struct {
    uint64_t mod;
    uint64_t n0inv;    /* -mod^(-1) mod 2^64 */
    uint64_t r2;       /* (2^64)^2 mod mod */
    uint64_t one;      /* 2^64 mod mod */
} hpcsf_mont64;

/* --------------------------------------------------------------------------
 * Basic helpers & construction
 * -------------------------------------------------------------------------- */
void hpcsf_zero(hpcsf_value *a);
void hpcsf_set_u64(hpcsf_value *a, uint64_t v);
void hpcsf_copy(hpcsf_value *dst, const hpcsf_value *src);
void hpcsf_norm(hpcsf_value *a);

static inline bool hpcsf_is_zero(const hpcsf_value *a) { return a->n == 0; }
static inline bool hpcsf_is_one(const hpcsf_value *a)  { return a->n == 1 && a->d[0] == 1; }
static inline bool hpcsf_is_even(const hpcsf_value *a) { return a->n == 0 || (a->d[0] & 1ULL) == 0; }
static inline bool hpcsf_is_odd(const hpcsf_value *a)  { return a->n > 0 && (a->d[0] & 1ULL) != 0; }
static inline bool hpcsf_fits_u64(const hpcsf_value *a){ return a->n <= 1; }
static inline uint64_t hpcsf_to_u64(const hpcsf_value *a) { return a->n ? a->d[0] : 0; }

int hpcsf_bitlen(const hpcsf_value *a);
int hpcsf_ctz(const hpcsf_value *a);
int hpcsf_get_bit(const hpcsf_value *a, int bit);
void hpcsf_set_bit(hpcsf_value *a, int bit);

/* String I/O (decimal or 0x-prefixed hex) */
bool hpcsf_from_str(hpcsf_value *a, const char *s);
/* Writes decimal string to buf (returns buf). buf_size should be >= 1250 for 4096-bit. */
char *hpcsf_to_dec(const hpcsf_value *a, char *buf, size_t buf_size);
char *hpcsf_to_hex(const hpcsf_value *a, char *buf, size_t buf_size);

/* Comparison */
int hpcsf_cmp(const hpcsf_value *a, const hpcsf_value *b);
int hpcsf_cmp_u64(const hpcsf_value *a, uint64_t b);

/* Shifts */
void hpcsf_shl(hpcsf_value *out, const hpcsf_value *a, int bits);
void hpcsf_shr(hpcsf_value *out, const hpcsf_value *a, int bits);

/* Addition / Subtraction (unsigned; hpcsf_sub assumes a >= b) */
void hpcsf_add(hpcsf_value *out, const hpcsf_value *a, const hpcsf_value *b);
void hpcsf_add_u64(hpcsf_value *out, const hpcsf_value *a, uint64_t b);
void hpcsf_sub(hpcsf_value *out, const hpcsf_value *a, const hpcsf_value *b);
void hpcsf_sub_u64(hpcsf_value *out, const hpcsf_value *a, uint64_t b);

/* Multiplication & Squaring */
void hpcsf_mul_u64(hpcsf_value *out, const hpcsf_value *a, uint64_t b);
/* Returns true if exact result fits in HPCSF_MAX_LIMBS; false if truncated. */
bool hpcsf_mul(hpcsf_value *out, const hpcsf_value *a, const hpcsf_value *b);
bool hpcsf_sqr(hpcsf_value *out, const hpcsf_value *a);

/* Division & Modulo */
uint64_t hpcsf_div_u64(hpcsf_value *q, const hpcsf_value *a, uint64_t d);
uint64_t hpcsf_mod_u64(const hpcsf_value *a, uint64_t d);
/* Computes q = a / b, r = a % b (either q or r may be NULL). Returns false if b == 0. */
bool hpcsf_divmod(hpcsf_value *q, hpcsf_value *r, const hpcsf_value *a, const hpcsf_value *b);
void hpcsf_mod(hpcsf_value *r, const hpcsf_value *a, const hpcsf_value *m);
void hpcsf_mulmod(hpcsf_value *out, const hpcsf_value *a, const hpcsf_value *b, const hpcsf_value *m);
void hpcsf_addmod(hpcsf_value *out, const hpcsf_value *a, const hpcsf_value *b, const hpcsf_value *m);
void hpcsf_submod(hpcsf_value *out, const hpcsf_value *a, const hpcsf_value *b, const hpcsf_value *m);

/* Number theory helpers */
void hpcsf_gcd(hpcsf_value *out, const hpcsf_value *a, const hpcsf_value *b);
uint64_t hpcsf_u64_gcd(uint64_t a, uint64_t b);
bool hpcsf_modinv(hpcsf_value *out, const hpcsf_value *a, const hpcsf_value *m);
uint64_t hpcsf_u64_modinv(uint64_t a, uint64_t m);
void hpcsf_powmod(hpcsf_value *out, const hpcsf_value *base, const hpcsf_value *exp, const hpcsf_value *m);
void hpcsf_powmod_u64(hpcsf_value *out, const hpcsf_value *base, uint64_t exp, const hpcsf_value *m);

/* Integer k-th root & square root */
void hpcsf_isqrt(hpcsf_value *out, const hpcsf_value *n);
bool hpcsf_is_square(hpcsf_value *root_out, const hpcsf_value *n);
bool hpcsf_iroot_u32(hpcsf_value *root_out, const hpcsf_value *n, uint32_t k); /* exact k-th root */
/* If n = base^k for some k >= 2, returns true and sets base_out, *k_out. */
bool hpcsf_is_perfect_power(hpcsf_value *base_out, uint32_t *k_out, const hpcsf_value *n);

/* --------------------------------------------------------------------------
 * 64-bit Montgomery arithmetic
 * -------------------------------------------------------------------------- */
void hpcsf_mont64_init(hpcsf_mont64 *ctx, uint64_t mod);

static inline uint64_t hpcsf_mont64_mul(const hpcsf_mont64 *ctx, uint64_t a, uint64_t b) {
    uint64_t hi, lo, mhi, mlo;
    lo = _umul128(a, b, &hi);
    uint64_t m = lo * ctx->n0inv;
    mlo = _umul128(m, ctx->mod, &mhi);
    unsigned char c = _addcarry_u64(0, lo, mlo, &lo);
    uint64_t t;
    unsigned char c2 = _addcarry_u64(c, hi, mhi, &t);
    if (c2 || t >= ctx->mod) {
        t -= ctx->mod;
    }
    return t;
}

static inline uint64_t hpcsf_mont64_add(const hpcsf_mont64 *ctx, uint64_t a, uint64_t b) {
    uint64_t s;
    unsigned char c = _addcarry_u64(0, a, b, &s);
    if (c || s >= ctx->mod) s -= ctx->mod;
    return s;
}

static inline uint64_t hpcsf_mont64_sub(const hpcsf_mont64 *ctx, uint64_t a, uint64_t b) {
    uint64_t d;
    unsigned char c = _subborrow_u64(0, a, b, &d);
    if (c) d += ctx->mod;
    return d;
}

static inline uint64_t hpcsf_mont64_to(const hpcsf_mont64 *ctx, uint64_t a) {
    if (a >= ctx->mod) a %= ctx->mod;
    return hpcsf_mont64_mul(ctx, a, ctx->r2);
}

static inline uint64_t hpcsf_mont64_from(const hpcsf_mont64 *ctx, uint64_t a) {
    return hpcsf_mont64_mul(ctx, a, 1);
}

uint64_t hpcsf_mont64_pow(const hpcsf_mont64 *ctx, uint64_t base_m, uint64_t exp);

/* --------------------------------------------------------------------------
 * Multi-limb Montgomery arithmetic (CIOS)
 * -------------------------------------------------------------------------- */
bool hpcsf_mont_init(hpcsf_mont_ctx *ctx, const hpcsf_value *mod);
void hpcsf_mont_to(const hpcsf_mont_ctx *ctx, hpcsf_value *out, const hpcsf_value *a);
void hpcsf_mont_from(const hpcsf_mont_ctx *ctx, hpcsf_value *out, const hpcsf_value *a);
/* out, a, b are in Montgomery form with n limbs allocated (unused high limbs zeroed) */
void hpcsf_mont_mul(const hpcsf_mont_ctx *ctx, hpcsf_value *out, const hpcsf_value *a, const hpcsf_value *b);
void hpcsf_mont_sqr(const hpcsf_mont_ctx *ctx, hpcsf_value *out, const hpcsf_value *a);
void hpcsf_mont_add(const hpcsf_mont_ctx *ctx, hpcsf_value *out, const hpcsf_value *a, const hpcsf_value *b);
void hpcsf_mont_sub(const hpcsf_mont_ctx *ctx, hpcsf_value *out, const hpcsf_value *a, const hpcsf_value *b);
void hpcsf_mont_pow(const hpcsf_mont_ctx *ctx, hpcsf_value *out, const hpcsf_value *base_m, const hpcsf_value *exp);
void hpcsf_mont_pow_u64(const hpcsf_mont_ctx *ctx, hpcsf_value *out, const hpcsf_value *base_m, uint64_t exp);

/* Raw limb-array fast ops (for inner loops like ECM) */
void hpcsf_mont_mul_raw(const hpcsf_mont_ctx *ctx, uint64_t *out, const uint64_t *a, const uint64_t *b);
void hpcsf_mont_sqr_raw(const hpcsf_mont_ctx *ctx, uint64_t *out, const uint64_t *a);
void hpcsf_mont_add_raw(const hpcsf_mont_ctx *ctx, uint64_t *out, const uint64_t *a, const uint64_t *b);
void hpcsf_mont_sub_raw(const hpcsf_mont_ctx *ctx, uint64_t *out, const uint64_t *a, const uint64_t *b);

#ifdef __cplusplus
}
#endif

#endif /* HPCSF_BIGINT_H */
