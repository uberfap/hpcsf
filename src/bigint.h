#ifndef PF_BIGINT_H
#define PF_BIGINT_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>
#include <intrin.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Maximum supported integer width: 64 limbs * 64 bits = 4096 bits (~1233 decimal digits) */
#define BIGINT_MAX_LIMBS 64
#define BIGINT_MAX_BITS  (BIGINT_MAX_LIMBS * 64)

typedef struct {
    uint64_t d[BIGINT_MAX_LIMBS];
    int n; /* number of active limbs; 0 represents value 0 */
} BigInt;

/* Montgomery context for an odd modulus N (1 <= N.n <= BIGINT_MAX_LIMBS) */
typedef struct {
    BigInt mod;        /* modulus N */
    BigInt r2;         /* R^2 mod N, where R = 2^(64*n) */
    BigInt one;        /* R mod N (Montgomery representation of 1) */
    uint64_t n0inv;    /* -N[0]^(-1) mod 2^64 */
    int n;             /* active limb count of N */
} MontCtx;

/* Fast 64-bit Montgomery context for odd moduli < 2^64 */
typedef struct {
    uint64_t mod;
    uint64_t n0inv;    /* -mod^(-1) mod 2^64 */
    uint64_t r2;       /* (2^64)^2 mod mod */
    uint64_t one;      /* 2^64 mod mod */
} Mont64;

/* --------------------------------------------------------------------------
 * Basic helpers & construction
 * -------------------------------------------------------------------------- */
void bg_zero(BigInt *a);
void bg_set_u64(BigInt *a, uint64_t v);
void bg_copy(BigInt *dst, const BigInt *src);
void bg_norm(BigInt *a);

static inline bool bg_is_zero(const BigInt *a) { return a->n == 0; }
static inline bool bg_is_one(const BigInt *a)  { return a->n == 1 && a->d[0] == 1; }
static inline bool bg_is_even(const BigInt *a) { return a->n == 0 || (a->d[0] & 1ULL) == 0; }
static inline bool bg_is_odd(const BigInt *a)  { return a->n > 0 && (a->d[0] & 1ULL) != 0; }
static inline bool bg_fits_u64(const BigInt *a){ return a->n <= 1; }
static inline uint64_t bg_to_u64(const BigInt *a) { return a->n ? a->d[0] : 0; }

int bg_bitlen(const BigInt *a);
int bg_ctz(const BigInt *a);
int bg_get_bit(const BigInt *a, int bit);
void bg_set_bit(BigInt *a, int bit);

/* String I/O (decimal or 0x-prefixed hex) */
bool bg_from_str(BigInt *a, const char *s);
/* Writes decimal string to buf (returns buf). buf_size should be >= 1250 for 4096-bit. */
char *bg_to_dec(const BigInt *a, char *buf, size_t buf_size);
char *bg_to_hex(const BigInt *a, char *buf, size_t buf_size);

/* Comparison */
int bg_cmp(const BigInt *a, const BigInt *b);
int bg_cmp_u64(const BigInt *a, uint64_t b);

/* Shifts */
void bg_shl(BigInt *out, const BigInt *a, int bits);
void bg_shr(BigInt *out, const BigInt *a, int bits);

/* Addition / Subtraction (unsigned; bg_sub assumes a >= b) */
void bg_add(BigInt *out, const BigInt *a, const BigInt *b);
void bg_add_u64(BigInt *out, const BigInt *a, uint64_t b);
void bg_sub(BigInt *out, const BigInt *a, const BigInt *b);
void bg_sub_u64(BigInt *out, const BigInt *a, uint64_t b);

/* Multiplication & Squaring */
void bg_mul_u64(BigInt *out, const BigInt *a, uint64_t b);
/* Returns true if exact result fits in BIGINT_MAX_LIMBS; false if truncated. */
bool bg_mul(BigInt *out, const BigInt *a, const BigInt *b);
bool bg_sqr(BigInt *out, const BigInt *a);

/* Division & Modulo */
uint64_t bg_div_u64(BigInt *q, const BigInt *a, uint64_t d);
uint64_t bg_mod_u64(const BigInt *a, uint64_t d);
/* Computes q = a / b, r = a % b (either q or r may be NULL). Returns false if b == 0. */
bool bg_divmod(BigInt *q, BigInt *r, const BigInt *a, const BigInt *b);
void bg_mod(BigInt *r, const BigInt *a, const BigInt *m);
void bg_mulmod(BigInt *out, const BigInt *a, const BigInt *b, const BigInt *m);
void bg_addmod(BigInt *out, const BigInt *a, const BigInt *b, const BigInt *m);
void bg_submod(BigInt *out, const BigInt *a, const BigInt *b, const BigInt *m);

/* Number theory helpers */
void bg_gcd(BigInt *out, const BigInt *a, const BigInt *b);
uint64_t gcd_u64(uint64_t a, uint64_t b);
bool bg_modinv(BigInt *out, const BigInt *a, const BigInt *m);
uint64_t modinv_u64(uint64_t a, uint64_t m);
void bg_powmod(BigInt *out, const BigInt *base, const BigInt *exp, const BigInt *m);
void bg_powmod_u64(BigInt *out, const BigInt *base, uint64_t exp, const BigInt *m);

/* Integer k-th root & square root */
void bg_isqrt(BigInt *out, const BigInt *n);
bool bg_is_square(BigInt *root_out, const BigInt *n);
bool bg_iroot_u32(BigInt *root_out, const BigInt *n, uint32_t k); /* exact k-th root */
/* If n = base^k for some k >= 2, returns true and sets base_out, *k_out. */
bool bg_is_perfect_power(BigInt *base_out, uint32_t *k_out, const BigInt *n);

/* --------------------------------------------------------------------------
 * 64-bit Montgomery arithmetic
 * -------------------------------------------------------------------------- */
void mont64_init(Mont64 *ctx, uint64_t mod);

static inline uint64_t mont64_mul(const Mont64 *ctx, uint64_t a, uint64_t b) {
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

static inline uint64_t mont64_add(const Mont64 *ctx, uint64_t a, uint64_t b) {
    uint64_t s;
    unsigned char c = _addcarry_u64(0, a, b, &s);
    if (c || s >= ctx->mod) s -= ctx->mod;
    return s;
}

static inline uint64_t mont64_sub(const Mont64 *ctx, uint64_t a, uint64_t b) {
    uint64_t d;
    unsigned char c = _subborrow_u64(0, a, b, &d);
    if (c) d += ctx->mod;
    return d;
}

static inline uint64_t mont64_to(const Mont64 *ctx, uint64_t a) {
    if (a >= ctx->mod) a %= ctx->mod;
    return mont64_mul(ctx, a, ctx->r2);
}

static inline uint64_t mont64_from(const Mont64 *ctx, uint64_t a) {
    return mont64_mul(ctx, a, 1);
}

uint64_t mont64_pow(const Mont64 *ctx, uint64_t base_m, uint64_t exp);

/* --------------------------------------------------------------------------
 * Multi-limb Montgomery arithmetic (CIOS)
 * -------------------------------------------------------------------------- */
bool mont_init(MontCtx *ctx, const BigInt *mod);
void mont_to(const MontCtx *ctx, BigInt *out, const BigInt *a);
void mont_from(const MontCtx *ctx, BigInt *out, const BigInt *a);
/* out, a, b are in Montgomery form with n limbs allocated (unused high limbs zeroed) */
void mont_mul(const MontCtx *ctx, BigInt *out, const BigInt *a, const BigInt *b);
void mont_sqr(const MontCtx *ctx, BigInt *out, const BigInt *a);
void mont_add(const MontCtx *ctx, BigInt *out, const BigInt *a, const BigInt *b);
void mont_sub(const MontCtx *ctx, BigInt *out, const BigInt *a, const BigInt *b);
void mont_pow(const MontCtx *ctx, BigInt *out, const BigInt *base_m, const BigInt *exp);
void mont_pow_u64(const MontCtx *ctx, BigInt *out, const BigInt *base_m, uint64_t exp);

/* Raw limb-array fast ops (for inner loops like ECM) */
void mont_mul_raw(const MontCtx *ctx, uint64_t *out, const uint64_t *a, const uint64_t *b);
void mont_sqr_raw(const MontCtx *ctx, uint64_t *out, const uint64_t *a);
void mont_add_raw(const MontCtx *ctx, uint64_t *out, const uint64_t *a, const uint64_t *b);
void mont_sub_raw(const MontCtx *ctx, uint64_t *out, const uint64_t *a, const uint64_t *b);

#ifdef __cplusplus
}
#endif

#endif /* PF_BIGINT_H */
