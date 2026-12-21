#ifndef HPCSF_GNFS_FB_H
#define HPCSF_GNFS_FB_H

#include "gnfs_poly.h"
#include "modmath.h"
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    uint32_t p;
    uint32_t r;      /* m mod p */
    uint8_t  logp;   /* quantized log2(p) */
} hpcsf_gnfs_rfb_entry;

typedef struct {
    uint32_t p;
    uint32_t r;      /* root of f(x) == 0 (mod p) */
    uint8_t  logp;   /* quantized log2(p) */
} hpcsf_gnfs_afb_entry;

typedef struct {
    uint32_t q;
    uint32_t s;      /* simple root: f(s) == 0 (mod q), f'(s) != 0 (mod q) */
} hpcsf_gnfs_qc_entry;

typedef struct {
    hpcsf_gnfs_rfb_entry *rfb;
    uint32_t rfb_len;
    hpcsf_gnfs_afb_entry *afb;
    uint32_t afb_len;
    hpcsf_gnfs_qc_entry  *qcb;
    uint32_t qcb_len; /* <= 64 */
} hpcsf_gnfs_fb;

/* Build rational FB (p <= br), algebraic FB (p <= ba), and n_qc quadratic characters (q > ba). */
bool hpcsf_gnfs_fb_build(hpcsf_gnfs_fb *fb,
                         const hpcsf_gnfs_poly *poly,
                         const hpcsf_prime_table *pt,
                         uint32_t br, uint32_t ba, uint32_t n_qc);

void hpcsf_gnfs_fb_free(hpcsf_gnfs_fb *fb);

#ifdef __cplusplus
}
#endif

#endif /* HPCSF_GNFS_FB_H */
