#ifndef HPCSF_GNFS_H
#define HPCSF_GNFS_H

#include "bigint.h"
#include "modmath.h"
#include "gnfs_poly.h"
#include "gnfs_fb.h"
#include "gnfs_sieve.h"
#include "gnfs_sqrt.h"
#include <stdbool.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    int      degree;      /* 0 = auto */
    uint32_t br;          /* rational FB bound (0 = auto) */
    uint32_t ba;          /* algebraic FB bound (0 = auto) */
    uint32_t n_qc;        /* quadratic characters (default 32) */
    int32_t  sieve_a;     /* line sieve half-width (0 = auto) */
    uint32_t b_max;       /* max b line (0 = auto) */
    uint32_t skip_p;      /* skip primes < skip_p during log sieve */
    uint8_t  r_slack;     /* rational threshold slack */
    uint8_t  a_slack;     /* algebraic threshold slack */
    bool     verbose;
    hpcsf_gnfs_sqrt_mode sqrt_mode; /* zero = automatic */
    unsigned sqrt_threads; /* 0 = one CRT worker */
    bool     scored_poly;  /* opt-in bounded cubic candidate scoring */
    bool     pilot_poly;   /* opt-in shortlist pilot sieves */
    bool     rational_lp; /* opt-in, bound 16*Br */
    bool     algebraic_lp; /* opt-in, bound 16*Ba */
} hpcsf_gnfs_params;

/* Run full GNFS pipeline: poly -> fb -> line sieve -> Block Lanczos -> sqrt.
 * On success, writes a non-trivial factor into factor_out and returns true. */
bool hpcsf_gnfs_factor(hpcsf_value *factor_out,
                       const hpcsf_value *n,
                       const hpcsf_prime_table *pt,
                       const hpcsf_gnfs_params *params);

/* Internal self-test hook for GNFS pipeline stages. */
bool hpcsf_gnfs_selftest(void);

#ifdef __cplusplus
}
#endif

#endif /* HPCSF_GNFS_H */
