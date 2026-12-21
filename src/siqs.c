#include "siqs.h"
#include "trial_rho.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <immintrin.h>
#include <windows.h>

/* --------------------------------------------------------------------------
 * Configuration constants (cache-hierarchy agnostic 64 KB sieve block)
 * -------------------------------------------------------------------------- */
#define SIQS_BLK_SHIFT   15u
#define SIQS_BLK_SZ      (1u << SIQS_BLK_SHIFT) /* 32768 bytes: fits L1 data cache */
#define SIQS_BLK_MASK    (SIQS_BLK_SZ - 1u)
#define SIQS_DENSE_LIMIT   2500u                /* use dense GE <= 2500 rows, Block Lanczos above */
#define SIQS_MAX_LP_CYCLE  64u                  /* cap emitted fundamental cycle length */
#define SIQS_PAIR_CHUNK    32768u               /* ExpPair arena chunk size (256 KB) */
#define SIQS_LIMB_CHUNK    32768u               /* uint64_t limb arena chunk size (256 KB) */

/* --------------------------------------------------------------------------
 * Signed hpcsf_value helper for SIQS polynomial coefficient b
 * -------------------------------------------------------------------------- */
typedef struct {
    hpcsf_value abs;
    bool neg;
} SBig;

static void _hpcsf_sbig_zero(SBig *x) { hpcsf_zero(&x->abs); x->neg = false; }

static void _hpcsf_sbig_add_value(SBig *out, const SBig *a, const hpcsf_value *b, bool b_neg) {
    if (hpcsf_is_zero(b)) { *out = *a; return; }
    if (hpcsf_is_zero(&a->abs)) { hpcsf_copy(&out->abs, b); out->neg = b_neg; return; }
    if (a->neg == b_neg) {
        hpcsf_add(&out->abs, &a->abs, b);
        out->neg = a->neg;
    } else {
        int c = hpcsf_cmp(&a->abs, b);
        if (c == 0) {
            _hpcsf_sbig_zero(out);
        } else if (c > 0) {
            hpcsf_sub(&out->abs, &a->abs, b);
            out->neg = a->neg;
        } else {
            hpcsf_sub(&out->abs, b, &a->abs);
            out->neg = b_neg;
        }
    }
}

/* Computes (a * x + b) mod N where x is signed int64_t */
static void _hpcsf_eval_ax_plus_b_mod(hpcsf_value *out, const hpcsf_value *a, const SBig *b,
                                      int64_t x, const hpcsf_value *n) {
    hpcsf_value ax;
    bool ax_neg = (x < 0);
    uint64_t xu = ax_neg ? (uint64_t)(-(x + 1)) + 1ULL : (uint64_t)x;
    hpcsf_mul_u64(&ax, a, xu);
    hpcsf_value ax_m, b_m;
    hpcsf_mod(&ax_m, &ax, n);
    hpcsf_mod(&b_m, &b->abs, n);

    if (ax_neg && !hpcsf_is_zero(&ax_m)) hpcsf_sub(&ax_m, n, &ax_m);
    if (b->neg && !hpcsf_is_zero(&b_m)) hpcsf_sub(&b_m, n, &b_m);
    hpcsf_addmod(out, &ax_m, &b_m, n);
}

/* Fast Lemire divisibility test:
 * Given c = UINT64_MAX / p + 1 (for odd prime 3 <= p < 2^31) and
 * pos < 2^31, returns true iff pos % p == r (where 0 <= r < p). */
static inline bool _hpcsf_fast_hit_u32(uint32_t pos, uint32_t r, uint32_t p, uint64_t c) {
    uint32_t d = pos + p - r;
    return ((uint64_t)d * c) < c;
}

/* --------------------------------------------------------------------------
 * Factor base & relation structures
 * -------------------------------------------------------------------------- */
typedef struct {
    uint32_t p;
    uint32_t root;     /* sqrt(kN) mod p */
    uint8_t  logp;     /* round(log2(p) * scale) */
    uint64_t recip;    /* UINT64_MAX / p + 1 for fast divisibility check */
} FbEntry;

typedef struct {
    uint32_t fb_idx;
    uint16_t exp;
} ExpPair;

typedef struct {
    hpcsf_value x_mod_n;
    bool neg;
    uint32_t n_pairs;
    ExpPair *pairs;
    uint32_t n_lps;
    uint64_t *lps;
} FullRel;

/* Immutable chunked arenas for 2LP partial-edge storage (pointers stay valid across growth) */
typedef struct {
    ExpPair **pair_chunks;
    uint32_t  n_pair_chunks;
    uint32_t  cap_pair_chunks;
    uint32_t  pair_pos;

    uint64_t **limb_chunks;
    uint32_t  n_limb_chunks;
    uint32_t  cap_limb_chunks;
    uint32_t  limb_pos;
} PartialArena;

typedef struct {
    ExpPair  *pairs;
    uint64_t *x_limbs;
    uint32_t  n_pairs;
    uint8_t   x_n;
    uint8_t   neg;
} PartialEdge;

/* Spanning-forest cycle graph for unified 1LP + 2LP recombination.
 * Virtual vertex 0 represents cofactor 1; it is always kept as the root of its component. */
typedef struct {
    PartialArena arena;

    PartialEdge *edges;
    uint32_t n_edges;
    uint32_t cap_edges;

    uint64_t *vert_prime;   /* vert_prime[0] = 1; vert_prime[v] = large prime > 1 */
    uint32_t *parent;       /* spanning-tree parent (UINT32_MAX = root) */
    uint32_t *parent_edge;  /* edge index connecting v to parent[v] */
    uint32_t *uf_parent;    /* union-find parent with path compression */
    uint32_t *comp_size;    /* valid at UF roots */
    uint32_t n_verts;
    uint32_t cap_verts;

    /* Open-addressing hash map: lp (> 1) -> vertex id (>= 1); 0 marks empty slot */
    uint32_t *ht;
    uint32_t  ht_cap;       /* power of 2 */

    /* Reusable scratch buffers for path tracing and cycle edge extraction */
    uint32_t *path_u_v;
    uint32_t *path_u_e;
    uint32_t *path_v_v;
    uint32_t *path_v_e;
    uint32_t  path_cap;

    /* Cycle statistics */
    uint32_t dropped_long_cycles;
    uint32_t dup_2cycles;
} SiqsLpGraph;

/* Factor base + parameters shared read-only across workers */
typedef struct {
    hpcsf_value n;
    hpcsf_value kn;
    uint32_t k;
    FbEntry *fb;
    uint32_t fb_size;       /* index 0 is prime 2; odd primes start at 1 */
    uint32_t sieve_start;   /* index of first odd prime >= small_p_skip */
    uint32_t split_idx;     /* first index with p >= SIQS_BLK_SZ (bucket-sieved) */
    uint32_t sieve_half;    /* M (multiple of 32) */
    uint32_t s;             /* number of primes in polynomial 'a' */
    uint32_t a_min_idx;     /* FB index range for choosing q_j */
    uint32_t a_max_idx;
    uint64_t lp_bound;      /* max single large prime */
    uint64_t max_cofactor;  /* max composite 2LP cofactor (<= lp_bound^2) */
    uint8_t  thresh;
    double   log_scale;
    uint32_t target_rels;
    uint32_t max_fb_p;
} SiqsCtx;

/* Shared mutable state across worker threads */
typedef struct {
    const SiqsCtx *ctx;
    CRITICAL_SECTION lock;
    FullRel *full_rels;
    uint32_t num_full;
    uint32_t cap_full;

    SiqsLpGraph lp_graph;
    uint32_t *acc_exp;      /* O(nnz) exponent merge scratch (guarded by lock) */
    uint32_t *acc_stamp;
    uint32_t *acc_used;
    uint32_t  acc_gen;
    ExpPair  *acc_out;
    uint32_t  acc_out_cap;

    volatile LONG stop;
    volatile LONG poly_a_count;
    volatile LONG next_seed;
    volatile LONG pure_full_count;
    volatile LONG sq_full_count;
    volatile LONG lp_cycle_count;
    volatile LONG cand_hits;
    volatile LONG part_1lp_count;
    volatile LONG part_2lp_count;
    double deadline_sec;
    volatile LONG64 t_setup_us;
    volatile LONG64 t_switch_us;
    volatile LONG64 t_sieve_us;
    volatile LONG64 t_check_us;
} SiqsCollector;

/* --------------------------------------------------------------------------
 * Knuth-Schroeppel multiplier selection
 * -------------------------------------------------------------------------- */
static uint32_t _hpcsf_choose_multiplier(const hpcsf_value *n, const hpcsf_prime_table *pt) {
    static const uint32_t cands[] = {
        1, 2, 3, 5, 6, 7, 10, 11, 13, 14, 15, 17, 19, 21, 22, 23,
        26, 29, 30, 31, 33, 34, 35, 37, 38, 39, 41, 43, 46, 47, 51,
        53, 55, 57, 58, 59, 61, 62, 65, 66, 67, 69, 70, 71, 73, 77, 79
    };
    uint32_t best_k = 1;
    double best_score = -1e9;
    uint64_t n8 = n->d[0] & 7ULL;

    for (size_t ci = 0; ci < sizeof(cands)/sizeof(cands[0]); ci++) {
        uint32_t k = cands[ci];
        double score = -0.5 * log((double)k);
        uint64_t kn8 = ((uint64_t)k * n8) & 7ULL;
        if (kn8 == 1) score += 2.0 * log(2.0);
        else if (kn8 == 5) score += log(2.0);
        else if ((kn8 & 1ULL) == 0) score += 0.5 * log(2.0);

        for (size_t i = 1; i < pt->count && pt->primes[i] <= 250; i++) {
            uint32_t p = pt->primes[i];
            uint64_t np = hpcsf_mod_u64(n, p);
            uint64_t knp = (np * (uint64_t)k) % p;
            if (knp == 0) {
                score += log((double)p) / (double)p;
            } else if (hpcsf_u64_legendre(knp, p) == 1) {
                score += (2.0 * log((double)p)) / (double)(p - 1);
            }
        }
        if (score > best_score) {
            best_score = score;
            best_k = k;
        }
    }
    return best_k;
}

/* --------------------------------------------------------------------------
 * Auto-tuned SIQS parameters up to ~330 bits (100 decimal digits)
 * -------------------------------------------------------------------------- */
static void _hpcsf_tune_siqs_params(int bits, uint32_t *fb_bound, uint32_t *sieve_half,
                                    uint32_t *s_out, uint32_t *lp_mult, double *fudge,
                                    uint32_t *small_skip) {
    double d = bits * 0.30103;
    if (d < 20) {
        *fb_bound = 300;     *sieve_half = 8192;    *s_out = 3;  *lp_mult = 20;  *fudge = 2.0; *small_skip = 0;
    } else if (d < 26) {
        *fb_bound = 700;     *sieve_half = 16384;   *s_out = 3;  *lp_mult = 30;  *fudge = 2.4; *small_skip = 0;
    } else if (d < 32) {
        *fb_bound = 1500;    *sieve_half = 24576;   *s_out = 4;  *lp_mult = 40;  *fudge = 2.8; *small_skip = 0;
    } else if (d < 38) {
        *fb_bound = 3000;    *sieve_half = 32768;   *s_out = 5;  *lp_mult = 50;  *fudge = 3.2; *small_skip = 12;
    } else if (d < 44) {
        *fb_bound = 6000;    *sieve_half = 49152;   *s_out = 6;  *lp_mult = 60;  *fudge = 3.6; *small_skip = 16;
    } else if (d < 50) {
        *fb_bound = 12000;   *sieve_half = 65536;   *s_out = 7;  *lp_mult = 80;  *fudge = 4.0; *small_skip = 20;
    } else if (d < 56) {
        *fb_bound = 26000;   *sieve_half = 98304;   *s_out = 7;  *lp_mult = 90;  *fudge = 4.3; *small_skip = 24;
    } else if (d < 62) {
        *fb_bound = 50000;   *sieve_half = 131072;  *s_out = 8;  *lp_mult = 110; *fudge = 4.6; *small_skip = 24;
    } else if (d < 68) {
        *fb_bound = 110000;  *sieve_half = 196608;  *s_out = 9;  *lp_mult = 120; *fudge = 4.2; *small_skip = 40;
    } else if (d < 74) {
        *fb_bound = 220000;  *sieve_half = 262144;  *s_out = 9;  *lp_mult = 140; *fudge = 4.5; *small_skip = 48;
    } else if (d < 80) {
        *fb_bound = 300000;  *sieve_half = 393216;  *s_out = 10; *lp_mult = 170; *fudge = 5.4; *small_skip = 36;
    } else if (d < 88) {
        *fb_bound = 550000;  *sieve_half = 524288;  *s_out = 11; *lp_mult = 190; *fudge = 5.6; *small_skip = 40;
    } else {
        *fb_bound = 900000;  *sieve_half = 786432;  *s_out = 11; *lp_mult = 200; *fudge = 5.8; *small_skip = 48;
    }
    /* Ensure sieve_half is a multiple of 32 for AVX2 scanning */
    *sieve_half = (*sieve_half + 31u) & ~31u;
}

/* --------------------------------------------------------------------------
 * Double Large Prime (2LP) cofactor splitter, chunked arena, and cycle graph
 * -------------------------------------------------------------------------- */
typedef enum {
    LP_DROP   = 0,
    LP_SMOOTH = 1,
    LP_ONE    = 2,
    LP_SQUARE = 3,
    LP_TWO    = 4
} LpClass;

static uint64_t _hpcsf_isqrt_u64(uint64_t x) {
    uint64_t r = (uint64_t)sqrt((double)x);
    while (r > 0 && r > x / r) r--;
    while (r < 0xFFFFFFFFULL && (r + 1ULL) <= x / (r + 1ULL)) r++;
    return r;
}

static LpClass _hpcsf_split_cofactor(uint64_t rem, uint32_t max_fb_p,
                                     uint64_t lp_bound, uint64_t max_cofactor,
                                     uint64_t *lp1, uint64_t *lp2) {
    if (rem == 1ULL) {
        *lp1 = 1ULL;
        *lp2 = 1ULL;
        return LP_SMOOTH;
    }
    if (rem > max_cofactor) return LP_DROP;

    uint64_t b2 = (uint64_t)max_fb_p * (uint64_t)max_fb_p;
    if (rem <= lp_bound) {
        if (rem < b2 || hpcsf_u64_is_prime(rem)) {
            *lp1 = rem;
            *lp2 = 1ULL;
            return LP_ONE;
        }
    } else {
        if (rem < b2 || hpcsf_u64_is_prime(rem)) {
            return LP_DROP;
        }
    }

    uint64_t s = _hpcsf_isqrt_u64(rem);
    if (s * s == rem) {
        if (s <= lp_bound && (s < b2 || hpcsf_u64_is_prime(s))) {
            *lp1 = s;
            *lp2 = s;
            return LP_SQUARE;
        }
        return LP_DROP;
    }

    uint64_t f = hpcsf_rho_brent_u64(rem, 16384ULL);
    if (f <= 1ULL || f >= rem || (rem % f) != 0ULL) return LP_DROP;
    uint64_t p = f;
    uint64_t q = rem / f;
    if (p > q) { uint64_t t = p; p = q; q = t; }
    if (q > lp_bound) return LP_DROP;
    if (p == q) {
        if (p < b2 || hpcsf_u64_is_prime(p)) {
            *lp1 = p;
            *lp2 = p;
            return LP_SQUARE;
        }
        return LP_DROP;
    }
    if ((p < b2 || hpcsf_u64_is_prime(p)) && (q < b2 || hpcsf_u64_is_prime(q))) {
        *lp1 = p;
        *lp2 = q;
        return LP_TWO;
    }
    return LP_DROP;
}

static uint64_t _hpcsf_hash_u64(uint64_t x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

static void _hpcsf_arena_free(PartialArena *a) {
    for (uint32_t i = 0; i < a->n_pair_chunks; i++) free(a->pair_chunks[i]);
    free(a->pair_chunks);
    for (uint32_t i = 0; i < a->n_limb_chunks; i++) free(a->limb_chunks[i]);
    free(a->limb_chunks);
    memset(a, 0, sizeof(*a));
}

static ExpPair *_hpcsf_arena_alloc_pairs(PartialArena *a, uint32_t count) {
    if (count == 0 || count > SIQS_PAIR_CHUNK) return NULL;
    if (a->n_pair_chunks == 0 || a->pair_pos + count > SIQS_PAIR_CHUNK) {
        if (a->n_pair_chunks >= a->cap_pair_chunks) {
            uint32_t nc = a->cap_pair_chunks ? a->cap_pair_chunks * 2u : 16u;
            ExpPair **np = (ExpPair **)realloc(a->pair_chunks, (size_t)nc * sizeof(ExpPair *));
            if (!np) return NULL;
            a->pair_chunks = np;
            a->cap_pair_chunks = nc;
        }
        ExpPair *chunk = (ExpPair *)malloc((size_t)SIQS_PAIR_CHUNK * sizeof(ExpPair));
        if (!chunk) return NULL;
        a->pair_chunks[a->n_pair_chunks++] = chunk;
        a->pair_pos = 0;
    }
    ExpPair *out = a->pair_chunks[a->n_pair_chunks - 1u] + a->pair_pos;
    a->pair_pos += count;
    return out;
}

static uint64_t *_hpcsf_arena_alloc_limbs(PartialArena *a, uint32_t count) {
    if (count == 0 || count > SIQS_LIMB_CHUNK) return NULL;
    if (a->n_limb_chunks == 0 || a->limb_pos + count > SIQS_LIMB_CHUNK) {
        if (a->n_limb_chunks >= a->cap_limb_chunks) {
            uint32_t nc = a->cap_limb_chunks ? a->cap_limb_chunks * 2u : 16u;
            uint64_t **np = (uint64_t **)realloc(a->limb_chunks, (size_t)nc * sizeof(uint64_t *));
            if (!np) return NULL;
            a->limb_chunks = np;
            a->cap_limb_chunks = nc;
        }
        uint64_t *chunk = (uint64_t *)malloc((size_t)SIQS_LIMB_CHUNK * sizeof(uint64_t));
        if (!chunk) return NULL;
        a->limb_chunks[a->n_limb_chunks++] = chunk;
        a->limb_pos = 0;
    }
    uint64_t *out = a->limb_chunks[a->n_limb_chunks - 1u] + a->limb_pos;
    a->limb_pos += count;
    return out;
}

static void _hpcsf_lpg_free(SiqsLpGraph *g) {
    _hpcsf_arena_free(&g->arena);
    free(g->edges);
    free(g->vert_prime);
    free(g->parent);
    free(g->parent_edge);
    free(g->uf_parent);
    free(g->comp_size);
    free(g->ht);
    free(g->path_u_v);
    free(g->path_u_e);
    free(g->path_v_v);
    free(g->path_v_e);
    memset(g, 0, sizeof(*g));
}

static bool _hpcsf_lpg_init(SiqsLpGraph *g, uint32_t init_ht_cap, uint32_t init_verts, uint32_t init_edges) {
    memset(g, 0, sizeof(*g));
    if (init_ht_cap < 16u) init_ht_cap = 16u;
    uint32_t p2 = 16u;
    while (p2 < init_ht_cap && p2 < (1u << 26)) p2 <<= 1;
    init_ht_cap = p2;
    if (init_verts < 16u) init_verts = 16u;
    if (init_edges < 16u) init_edges = 16u;

    g->edges       = (PartialEdge *)malloc((size_t)init_edges * sizeof(PartialEdge));
    g->vert_prime  = (uint64_t *)malloc((size_t)init_verts * sizeof(uint64_t));
    g->parent      = (uint32_t *)malloc((size_t)init_verts * sizeof(uint32_t));
    g->parent_edge = (uint32_t *)malloc((size_t)init_verts * sizeof(uint32_t));
    g->uf_parent   = (uint32_t *)malloc((size_t)init_verts * sizeof(uint32_t));
    g->comp_size   = (uint32_t *)malloc((size_t)init_verts * sizeof(uint32_t));
    g->ht          = (uint32_t *)calloc((size_t)init_ht_cap, sizeof(uint32_t));
    g->path_cap    = 128u;
    g->path_u_v    = (uint32_t *)malloc((size_t)g->path_cap * sizeof(uint32_t));
    g->path_u_e    = (uint32_t *)malloc((size_t)g->path_cap * sizeof(uint32_t));
    g->path_v_v    = (uint32_t *)malloc((size_t)g->path_cap * sizeof(uint32_t));
    g->path_v_e    = (uint32_t *)malloc((size_t)g->path_cap * sizeof(uint32_t));

    if (!g->edges || !g->vert_prime || !g->parent || !g->parent_edge ||
        !g->uf_parent || !g->comp_size || !g->ht ||
        !g->path_u_v || !g->path_u_e || !g->path_v_v || !g->path_v_e) {
        _hpcsf_lpg_free(g);
        return false;
    }

    g->cap_edges = init_edges;
    g->cap_verts = init_verts;
    g->ht_cap    = init_ht_cap;

    g->vert_prime[0]  = 1ULL;
    g->parent[0]      = UINT32_MAX;
    g->parent_edge[0] = UINT32_MAX;
    g->uf_parent[0]   = 0u;
    g->comp_size[0]   = 1u;
    g->n_verts        = 1u;
    return true;
}

static bool _hpcsf_lpg_rehash(SiqsLpGraph *g, uint32_t new_cap) {
    uint32_t *nht = (uint32_t *)calloc((size_t)new_cap, sizeof(uint32_t));
    if (!nht) return false;
    uint32_t mask = new_cap - 1u;
    for (uint32_t v = 1u; v < g->n_verts; v++) {
        uint32_t slot = (uint32_t)(_hpcsf_hash_u64(g->vert_prime[v]) & mask);
        while (nht[slot] != 0u) slot = (slot + 1u) & mask;
        nht[slot] = v;
    }
    free(g->ht);
    g->ht = nht;
    g->ht_cap = new_cap;
    return true;
}

static uint32_t _hpcsf_lpg_get_vertex(SiqsLpGraph *g, uint64_t lp) {
    if (lp <= 1ULL) return 0u;

    uint32_t mask = g->ht_cap - 1u;
    uint32_t slot = (uint32_t)(_hpcsf_hash_u64(lp) & mask);
    while (g->ht[slot] != 0u) {
        uint32_t vid = g->ht[slot];
        if (g->vert_prime[vid] == lp) return vid;
        slot = (slot + 1u) & mask;
    }

    if ((uint64_t)(g->n_verts + 1u) * 2ULL >= (uint64_t)g->ht_cap) {
        if (g->ht_cap >= (1u << 26)) return UINT32_MAX;
        if (!_hpcsf_lpg_rehash(g, g->ht_cap * 2u)) return UINT32_MAX;
        mask = g->ht_cap - 1u;
        slot = (uint32_t)(_hpcsf_hash_u64(lp) & mask);
        while (g->ht[slot] != 0u) slot = (slot + 1u) & mask;
    }

    if (g->n_verts >= g->cap_verts) {
        uint32_t nc = g->cap_verts * 2u;
        uint64_t *vp = (uint64_t *)realloc(g->vert_prime,  (size_t)nc * sizeof(uint64_t));
        if (!vp) return UINT32_MAX;
        g->vert_prime = vp;
        uint32_t *pa = (uint32_t *)realloc(g->parent,      (size_t)nc * sizeof(uint32_t));
        if (!pa) return UINT32_MAX;
        g->parent = pa;
        uint32_t *pe = (uint32_t *)realloc(g->parent_edge, (size_t)nc * sizeof(uint32_t));
        if (!pe) return UINT32_MAX;
        g->parent_edge = pe;
        uint32_t *up = (uint32_t *)realloc(g->uf_parent,   (size_t)nc * sizeof(uint32_t));
        if (!up) return UINT32_MAX;
        g->uf_parent = up;
        uint32_t *cs = (uint32_t *)realloc(g->comp_size,   (size_t)nc * sizeof(uint32_t));
        if (!cs) return UINT32_MAX;
        g->comp_size = cs;
        g->cap_verts = nc;
    }

    uint32_t v = g->n_verts++;
    g->vert_prime[v]  = lp;
    g->parent[v]      = UINT32_MAX;
    g->parent_edge[v] = UINT32_MAX;
    g->uf_parent[v]   = v;
    g->comp_size[v]   = 1u;
    g->ht[slot]       = v;
    return v;
}

static uint32_t _hpcsf_lpg_find(SiqsLpGraph *g, uint32_t v) {
    uint32_t r = v;
    while (g->uf_parent[r] != r) r = g->uf_parent[r];
    while (g->uf_parent[v] != r) {
        uint32_t nxt = g->uf_parent[v];
        g->uf_parent[v] = r;
        v = nxt;
    }
    return r;
}

static void _hpcsf_lpg_reroot(SiqsLpGraph *g, uint32_t x) {
    uint32_t cur = x;
    uint32_t prev = UINT32_MAX;
    uint32_t prev_edge = UINT32_MAX;
    while (cur != UINT32_MAX) {
        uint32_t nxt = g->parent[cur];
        uint32_t nxt_edge = g->parent_edge[cur];
        g->parent[cur] = prev;
        g->parent_edge[cur] = prev_edge;
        prev = cur;
        prev_edge = nxt_edge;
        cur = nxt;
    }
}

static bool _hpcsf_lpg_ensure_path_cap(SiqsLpGraph *g, uint32_t needed) {
    if (needed <= g->path_cap) return true;
    uint32_t nc = g->path_cap;
    while (nc < needed) nc *= 2u;
    uint32_t *uv = (uint32_t *)realloc(g->path_u_v, (size_t)nc * sizeof(uint32_t));
    if (!uv) return false;
    g->path_u_v = uv;
    uint32_t *ue = (uint32_t *)realloc(g->path_u_e, (size_t)nc * sizeof(uint32_t));
    if (!ue) return false;
    g->path_u_e = ue;
    uint32_t *vv = (uint32_t *)realloc(g->path_v_v, (size_t)nc * sizeof(uint32_t));
    if (!vv) return false;
    g->path_v_v = vv;
    uint32_t *ve = (uint32_t *)realloc(g->path_v_e, (size_t)nc * sizeof(uint32_t));
    if (!ve) return false;
    g->path_v_e = ve;
    g->path_cap = nc;
    return true;
}

static bool _hpcsf_val_eq_limbs(const hpcsf_value *a, const uint64_t *limbs, uint8_t nlimbs) {
    if (a->n != (int)nlimbs) return false;
    for (int i = 0; i < (int)nlimbs; i++) {
        if (a->d[i] != limbs[i]) return false;
    }
    return true;
}

static bool _hpcsf_lpg_insert_or_cycle(SiqsLpGraph *g,
                                       const hpcsf_value *x_mod_n, bool neg,
                                       const ExpPair *pairs, uint32_t npairs,
                                       uint64_t lp1, uint64_t lp2,
                                       uint32_t *out_edges, uint32_t *out_ne,
                                       uint64_t *out_lps, uint32_t *out_nl,
                                       uint32_t max_cycle_edges,
                                       bool *inserted_tree) {
    *inserted_tree = false;
    *out_ne = 0;
    *out_nl = 0;

    uint32_t u = _hpcsf_lpg_get_vertex(g, lp1);
    uint32_t v = _hpcsf_lpg_get_vertex(g, lp2);
    if (u == UINT32_MAX || v == UINT32_MAX || u == v) return false;

    uint32_t ru = _hpcsf_lpg_find(g, u);
    uint32_t rv = _hpcsf_lpg_find(g, v);

    if (ru != rv) {
        if (g->n_edges >= g->cap_edges) {
            uint32_t nc = g->cap_edges * 2u;
            PartialEdge *ne = (PartialEdge *)realloc(g->edges, (size_t)nc * sizeof(PartialEdge));
            if (!ne) return false;
            g->edges = ne;
            g->cap_edges = nc;
        }
        ExpPair *ap = _hpcsf_arena_alloc_pairs(&g->arena, npairs);
        if (npairs > 0 && !ap) return false;
        if (npairs > 0) memcpy(ap, pairs, (size_t)npairs * sizeof(ExpPair));

        uint8_t xn = (uint8_t)x_mod_n->n;
        uint64_t *ax = _hpcsf_arena_alloc_limbs(&g->arena, xn);
        if (xn > 0 && !ax) return false;
        for (uint8_t li = 0; li < xn; li++) ax[li] = x_mod_n->d[li];

        uint32_t eid = g->n_edges++;
        PartialEdge *e = &g->edges[eid];
        e->pairs   = ap;
        e->x_limbs = ax;
        e->n_pairs = npairs;
        e->x_n     = xn;
        e->neg     = neg ? 1u : 0u;

        if (rv == 0u || (ru != 0u && g->comp_size[ru] < g->comp_size[rv])) {
            uint32_t tu = u; u = v; v = tu;
            uint32_t tr = ru; ru = rv; rv = tr;
        }
        _hpcsf_lpg_reroot(g, v);
        g->parent[v]      = u;
        g->parent_edge[v] = eid;
        g->uf_parent[rv]  = ru;
        g->comp_size[ru] += g->comp_size[rv];
        *inserted_tree = true;
        return false;
    }

    uint32_t len_u = 0;
    uint32_t cur = u;
    for (;;) {
        if (len_u >= g->n_verts) { g->dropped_long_cycles++; return false; }
        if (!_hpcsf_lpg_ensure_path_cap(g, len_u + 1u)) return false;
        g->path_u_v[len_u] = cur;
        uint32_t pe = g->parent_edge[cur];
        g->path_u_e[len_u] = pe;
        len_u++;
        if (pe == UINT32_MAX) break;
        cur = g->parent[cur];
    }

    uint32_t len_v = 0;
    cur = v;
    for (;;) {
        if (len_v >= g->n_verts) { g->dropped_long_cycles++; return false; }
        if (!_hpcsf_lpg_ensure_path_cap(g, len_v + 1u)) return false;
        g->path_v_v[len_v] = cur;
        uint32_t pe = g->parent_edge[cur];
        g->path_v_e[len_v] = pe;
        len_v++;
        if (pe == UINT32_MAX) break;
        cur = g->parent[cur];
    }

    uint32_t eu_n = len_u - 1u;
    uint32_t ev_n = len_v - 1u;
    while (eu_n > 0 && ev_n > 0 && g->path_u_e[eu_n - 1u] == g->path_v_e[ev_n - 1u]) {
        eu_n--;
        ev_n--;
    }

    uint32_t tree_edges = eu_n + ev_n;
    if (tree_edges == 0 || tree_edges + 1u > max_cycle_edges) {
        g->dropped_long_cycles++;
        return false;
    }

    if (tree_edges == 1u) {
        uint32_t peid = (eu_n == 1u) ? g->path_u_e[0] : g->path_v_e[0];
        if (_hpcsf_val_eq_limbs(x_mod_n, g->edges[peid].x_limbs, g->edges[peid].x_n)) {
            g->dup_2cycles++;
            return false;
        }
    }

    uint32_t ne = 0;
    for (uint32_t i = 0; i < eu_n; i++) out_edges[ne++] = g->path_u_e[i];
    for (uint32_t i = ev_n; i > 0; i--) out_edges[ne++] = g->path_v_e[i - 1u];
    *out_ne = ne;

    uint32_t nl = 0;
    for (uint32_t i = 0; i < eu_n; i++) {
        uint32_t w = g->path_u_v[i];
        if (w != 0u) out_lps[nl++] = g->vert_prime[w];
    }
    uint32_t lca = g->path_u_v[eu_n];
    if (lca != 0u) out_lps[nl++] = g->vert_prime[lca];
    for (uint32_t i = ev_n; i > 0; i--) {
        uint32_t w = g->path_v_v[i - 1u];
        if (w != 0u) out_lps[nl++] = g->vert_prime[w];
    }
    *out_nl = nl;
    return true;
}

static void _hpcsf_add_full_rel_locked(SiqsCollector *col, const hpcsf_value *x_mod_n, bool neg,
                                       const ExpPair *pairs, uint32_t npairs,
                                       const uint64_t *lps, uint32_t nlps) {
    if (col->num_full >= col->ctx->target_rels) {
        InterlockedExchange(&col->stop, 1);
        return;
    }
    if (col->num_full >= col->cap_full) {
        uint32_t new_cap = col->cap_full ? col->cap_full * 2u : 1024u;
        FullRel *nr = (FullRel *)realloc(col->full_rels, (size_t)new_cap * sizeof(FullRel));
        if (!nr) return;
        col->full_rels = nr;
        col->cap_full = new_cap;
    }
    ExpPair *pcopy = NULL;
    if (npairs > 0) {
        pcopy = (ExpPair *)malloc((size_t)npairs * sizeof(ExpPair));
        if (!pcopy) return;
        memcpy(pcopy, pairs, (size_t)npairs * sizeof(ExpPair));
    }
    uint64_t *lcopy = NULL;
    if (nlps > 0) {
        lcopy = (uint64_t *)malloc((size_t)nlps * sizeof(uint64_t));
        if (!lcopy) { free(pcopy); return; }
        memcpy(lcopy, lps, (size_t)nlps * sizeof(uint64_t));
    }
    FullRel *r = &col->full_rels[col->num_full++];
    hpcsf_copy(&r->x_mod_n, x_mod_n);
    r->neg     = neg;
    r->n_pairs = npairs;
    r->pairs   = pcopy;
    r->n_lps   = nlps;
    r->lps     = lcopy;
    if (col->num_full >= col->ctx->target_rels) {
        InterlockedExchange(&col->stop, 1);
    }
}

static uint32_t _hpcsf_acc_cycle_exps(SiqsCollector *col,
                                      const ExpPair *new_pairs, uint32_t new_npairs,
                                      const uint32_t *edge_ids, uint32_t n_edges,
                                      bool *overflow_out) {
    *overflow_out = false;
    col->acc_gen++;
    if (col->acc_gen == 0u) {
        memset(col->acc_stamp, 0, (size_t)col->ctx->fb_size * sizeof(uint32_t));
        col->acc_gen = 1u;
    }
    const uint32_t gen = col->acc_gen;
    uint32_t nused = 0;

    for (uint32_t j = 0; j < new_npairs; j++) {
        uint32_t idx = new_pairs[j].fb_idx;
        if (col->acc_stamp[idx] != gen) {
            col->acc_stamp[idx] = gen;
            col->acc_exp[idx] = new_pairs[j].exp;
            col->acc_used[nused++] = idx;
        } else {
            col->acc_exp[idx] += new_pairs[j].exp;
        }
    }
    for (uint32_t ei = 0; ei < n_edges; ei++) {
        const PartialEdge *e = &col->lp_graph.edges[edge_ids[ei]];
        for (uint32_t j = 0; j < e->n_pairs; j++) {
            uint32_t idx = e->pairs[j].fb_idx;
            if (col->acc_stamp[idx] != gen) {
                col->acc_stamp[idx] = gen;
                col->acc_exp[idx] = e->pairs[j].exp;
                col->acc_used[nused++] = idx;
            } else {
                col->acc_exp[idx] += e->pairs[j].exp;
            }
        }
    }
    if (nused > col->acc_out_cap) {
        uint32_t nc = col->acc_out_cap ? col->acc_out_cap : 256u;
        while (nc < nused) nc *= 2u;
        ExpPair *no = (ExpPair *)realloc(col->acc_out, (size_t)nc * sizeof(ExpPair));
        if (!no) { *overflow_out = true; return 0; }
        col->acc_out = no;
        col->acc_out_cap = nc;
    }
    for (uint32_t i = 0; i < nused; i++) {
        uint32_t idx = col->acc_used[i];
        if (col->acc_exp[idx] > 65535u) { *overflow_out = true; return 0; }
        col->acc_out[i].fb_idx = idx;
        col->acc_out[i].exp    = (uint16_t)col->acc_exp[idx];
    }
    return nused;
}

static void _hpcsf_submit_relation(SiqsCollector *col, const hpcsf_value *x_mod_n, bool neg,
                                   const ExpPair *pairs, uint32_t npairs,
                                   LpClass lpc, uint64_t lp1, uint64_t lp2) {
    if (InterlockedCompareExchange(&col->stop, 0, 0)) return;
    EnterCriticalSection(&col->lock);
    if (!col->stop) {
        if (lpc == LP_SMOOTH) {
            uint32_t before = col->num_full;
            _hpcsf_add_full_rel_locked(col, x_mod_n, neg, pairs, npairs, NULL, 0u);
            if (col->num_full > before) InterlockedIncrement(&col->pure_full_count);
        } else if (lpc == LP_SQUARE) {
            uint32_t before = col->num_full;
            _hpcsf_add_full_rel_locked(col, x_mod_n, neg, pairs, npairs, &lp1, 1u);
            if (col->num_full > before) InterlockedIncrement(&col->sq_full_count);
        } else {
            uint32_t cycle_edges[SIQS_MAX_LP_CYCLE];
            uint64_t cycle_lps[SIQS_MAX_LP_CYCLE];
            uint32_t n_ce = 0, n_cl = 0;
            bool inserted_tree = false;
            bool got_cycle = _hpcsf_lpg_insert_or_cycle(&col->lp_graph,
                                                        x_mod_n, neg, pairs, npairs,
                                                        lp1, lp2,
                                                        cycle_edges, &n_ce,
                                                        cycle_lps, &n_cl,
                                                        SIQS_MAX_LP_CYCLE,
                                                        &inserted_tree);
            if (got_cycle) {
                bool overflow = false;
                uint32_t merged_n = _hpcsf_acc_cycle_exps(col, pairs, npairs,
                                                          cycle_edges, n_ce, &overflow);
                if (!overflow) {
                    hpcsf_value combined_x;
                    hpcsf_copy(&combined_x, x_mod_n);
                    bool comb_neg = neg;
                    const hpcsf_value *mod_n = &col->ctx->n;
                    for (uint32_t ei = 0; ei < n_ce; ei++) {
                        const PartialEdge *e = &col->lp_graph.edges[cycle_edges[ei]];
                        hpcsf_value ex;
                        hpcsf_zero(&ex);
                        ex.n = (int)e->x_n;
                        for (uint8_t li = 0; li < e->x_n; li++) ex.d[li] = e->x_limbs[li];
                        hpcsf_mulmod(&combined_x, &combined_x, &ex, mod_n);
                        comb_neg = (bool)(comb_neg ^ (e->neg != 0u));
                    }
                    uint32_t before = col->num_full;
                    _hpcsf_add_full_rel_locked(col, &combined_x, comb_neg,
                                               col->acc_out, merged_n,
                                               cycle_lps, n_cl);
                    if (col->num_full > before) InterlockedIncrement(&col->lp_cycle_count);
                }
            } else if (inserted_tree) {
                if (lpc == LP_ONE) InterlockedIncrement(&col->part_1lp_count);
                else InterlockedIncrement(&col->part_2lp_count);
            }
        }
    }
    LeaveCriticalSection(&col->lock);
}

/* --------------------------------------------------------------------------
 * Fast root-hit trial division of Q(x) = a*x^2 + 2*b*x + c
 * Uses precomputed Lemire reciprocals against soln1[i]/soln2[i] so non-dividing
 * primes NEVER execute a division or multi-limb operation!
 * -------------------------------------------------------------------------- */
static void _hpcsf_check_candidate(SiqsCollector *col,
                                   const hpcsf_value *a, const SBig *b, const SBig *c,
                                   const uint32_t *a_fb_idx, uint32_t s,
                                   const uint8_t *is_a_prime,
                                   const uint32_t *soln1, const uint32_t *soln2,
                                   uint32_t pos) {
    const SiqsCtx *ctx = col->ctx;
    double _tc0 = hpcsf_now_sec();
    InterlockedIncrement(&col->cand_hits);
    int64_t x = (int64_t)pos - (int64_t)ctx->sieve_half;
    uint64_t xu = (x < 0) ? (uint64_t)(-(x + 1)) + 1ULL : (uint64_t)x;
    bool x_neg = (x < 0);

    hpcsf_value ax, ax2, b2, b2x;
    hpcsf_mul_u64(&ax, a, xu);
    hpcsf_mul_u64(&ax2, &ax, xu);

    SBig q;
    hpcsf_copy(&q.abs, &ax2);
    q.neg = false;

    hpcsf_shl(&b2, &b->abs, 1);
    hpcsf_mul_u64(&b2x, &b2, xu);
    bool t2_neg = (b->neg != x_neg) && !hpcsf_is_zero(&b2x);
    _hpcsf_sbig_add_value(&q, &q, &b2x, t2_neg);
    _hpcsf_sbig_add_value(&q, &q, &c->abs, c->neg);

    if (hpcsf_is_zero(&q.abs)) return;
    bool q_neg = q.neg;
    hpcsf_value rem;
    hpcsf_copy(&rem, &q.abs);

    ExpPair pairs[512];
    uint32_t np = 0;

    /* Factors from 'a' (each q_j contributes +1 to exponent vector) */
    for (uint32_t j = 0; j < s; j++) {
        pairs[np].fb_idx = a_fb_idx[j];
        pairs[np].exp = 1;
        np++;
    }

    /* Factor out prime 2 */
    uint32_t fb_start = 0;
    if (ctx->fb_size > 0 && ctx->fb[0].p == 2) {
        int tz = hpcsf_ctz(&rem);
        if (tz > 0) {
            hpcsf_shr(&rem, &rem, tz);
            if (np < 510) {
                pairs[np].fb_idx = 0;
                pairs[np].exp = (uint16_t)tz;
                np++;
            }
        }
        fb_start = 1;
    }

    bool rem_is_u64 = hpcsf_fits_u64(&rem);
    uint64_t rem64 = rem_is_u64 ? hpcsf_to_u64(&rem) : 0;

    /* Check all odd factor-base primes using fast root-hit test */
    const FbEntry *fb = ctx->fb;
    const uint32_t fb_size = ctx->fb_size;
    for (uint32_t i = fb_start; i < fb_size; i++) {
        uint32_t p = fb[i].p;
        if (!is_a_prime[i]) {
            uint64_t rec = fb[i].recip;
            if (!_hpcsf_fast_hit_u32(pos, soln1[i], p, rec) &&
                !_hpcsf_fast_hit_u32(pos, soln2[i], p, rec)) {
                continue;
            }
        } else {
            /* Rare q_j^2 | Q(x) check for the s primes dividing 'a' */
            if (rem_is_u64) {
                if (rem64 % p != 0) continue;
            } else {
                if (hpcsf_mod_u64(&rem, p) != 0) continue;
            }
        }

        /* Confirmed hit — divide out full power of p */
        uint16_t e = 0;
        if (rem_is_u64) {
            while (rem64 % p == 0) {
                rem64 /= p;
                e++;
            }
        } else {
            while (hpcsf_mod_u64(&rem, p) == 0) {
                hpcsf_div_u64(&rem, &rem, p);
                e++;
            }
            if (hpcsf_fits_u64(&rem)) {
                rem_is_u64 = true;
                rem64 = hpcsf_to_u64(&rem);
            }
        }

        if (e > 0) {
            if (np < 510) {
                pairs[np].fb_idx = i;
                pairs[np].exp = e;
                np++;
            } else {
                return;
            }
            if (rem_is_u64 && rem64 == 1) break;
        }
    }

    uint64_t lp1 = 1ULL, lp2 = 1ULL;
    LpClass lpc = LP_SMOOTH;
    if (!rem_is_u64) {
        return; /* > 64-bit cofactor exceeds max_cofactor */
    }
    if (rem64 != 1ULL) {
        lpc = _hpcsf_split_cofactor(rem64, ctx->max_fb_p, ctx->lp_bound, ctx->max_cofactor, &lp1, &lp2);
        if (lpc == LP_DROP) return;
    }

    /* Sort pairs by fb_idx (insertion sort — np is tiny, ~10-50) */
    for (uint32_t i = 1; i < np; i++) {
        ExpPair key = pairs[i];
        int j = (int)i - 1;
        while (j >= 0 && pairs[j].fb_idx > key.fb_idx) {
            pairs[j + 1] = pairs[j];
            j--;
        }
        pairs[j + 1] = key;
    }
    /* Coalesce duplicate fb_idx (in case a prime q_j also divided Q(x)) */
    uint32_t out_n = 0;
    for (uint32_t i = 0; i < np; i++) {
        if (out_n > 0 && pairs[out_n - 1].fb_idx == pairs[i].fb_idx) {
            pairs[out_n - 1].exp = (uint16_t)(pairs[out_n - 1].exp + pairs[i].exp);
        } else {
            pairs[out_n++] = pairs[i];
        }
    }

    hpcsf_value x_mod_n;
    _hpcsf_eval_ax_plus_b_mod(&x_mod_n, a, b, x, &ctx->n);
    _hpcsf_submit_relation(col, &x_mod_n, q_neg, pairs, out_n, lpc, lp1, lp2);
    InterlockedAdd64(&col->t_check_us, (LONG64)((hpcsf_now_sec() - _tc0) * 1e6));
}

/* --------------------------------------------------------------------------
 * Worker thread: Gray-code polynomial switching + L1/L2 segmented bucket sieve
 * -------------------------------------------------------------------------- */
static DWORD WINAPI _hpcsf_siqs_worker(LPVOID arg) {
    SiqsCollector *col = (SiqsCollector *)arg;
    const SiqsCtx *ctx = col->ctx;
    const uint32_t fb_size = ctx->fb_size;
    const uint32_t M = ctx->sieve_half;
    const uint32_t sieve_len = 2 * M;
    const uint32_t s = ctx->s;
    const uint32_t split_idx = ctx->split_idx;
    const uint32_t sieve_start = ctx->sieve_start;

    const uint32_t blk_sz = (sieve_len < SIQS_BLK_SZ) ? sieve_len : SIQS_BLK_SZ;
    const uint32_t nblocks = (sieve_len + blk_sz - 1u) / blk_sz;
    const bool use_buckets = (split_idx < fb_size && blk_sz == SIQS_BLK_SZ);

    LONG my_id = InterlockedIncrement(&col->next_seed);
    hpcsf_rng rng;
    hpcsf_rng_seed(&rng, 0xA0761D6478BD642FULL ^ ((uint64_t)my_id * 0xE7037ED1A0B428DBULL) ^ ctx->n.d[0]);

    uint8_t *blk = (uint8_t *)_aligned_malloc(blk_sz, 32);
    uint8_t *is_a_prime = (uint8_t *)calloc(fb_size, 1);
    uint32_t *soln1 = (uint32_t *)malloc(fb_size * sizeof(uint32_t));
    uint32_t *soln2 = (uint32_t *)malloc(fb_size * sizeof(uint32_t));
    uint32_t *cur1  = (uint32_t *)malloc(split_idx * sizeof(uint32_t));
    uint32_t *cur2  = (uint32_t *)malloc(split_idx * sizeof(uint32_t));
    uint32_t **Bainv2 = (uint32_t **)calloc(s, sizeof(uint32_t *));
    uint32_t *a_fb_idx = (uint32_t *)malloc(s * sizeof(uint32_t));
    uint64_t *gammas   = (uint64_t *)malloc(s * sizeof(uint64_t));
    hpcsf_value *B_vec = (hpcsf_value *)malloc(s * sizeof(hpcsf_value));

    /* Per-block packed buckets for large primes p >= SIQS_BLK_SZ:
     * entry = (logp << 16) | (pos & 0xFFFF) */
    uint32_t **buckets = NULL;
    uint32_t *bkt_len = NULL;
    uint32_t bkt_cap = 0;

    if (!blk || !is_a_prime || !soln1 || !soln2 || !cur1 || !cur2 ||
        !Bainv2 || !a_fb_idx || !gammas || !B_vec) {
        goto cleanup;
    }
    for (uint32_t j = 0; j < s; j++) {
        Bainv2[j] = (uint32_t *)malloc(fb_size * sizeof(uint32_t));
        if (!Bainv2[j]) goto cleanup;
    }
    if (use_buckets) {
        double exp_hits = 0.0;
        for (uint32_t i = split_idx; i < fb_size; i++) {
            exp_hits += (2.0 * (double)blk_sz) / (double)ctx->fb[i].p;
        }
        bkt_cap = (uint32_t)(exp_hits + 6.0 * sqrt(exp_hits) + 256.0);
        uint32_t max_possible = (fb_size - split_idx) * 2u;
        if (bkt_cap > max_possible) bkt_cap = max_possible;
        buckets = (uint32_t **)calloc(nblocks, sizeof(uint32_t *));
        bkt_len = (uint32_t *)calloc(nblocks, sizeof(uint32_t));
        if (!buckets || !bkt_len) goto cleanup;
        for (uint32_t bk = 0; bk < nblocks; bk++) {
            buckets[bk] = (uint32_t *)malloc((size_t)bkt_cap * sizeof(uint32_t));
            if (!buckets[bk]) goto cleanup;
        }
    }

    uint32_t num_b_polys = 1u << (s - 1);
    uint32_t span = (ctx->a_max_idx > ctx->a_min_idx) ? (ctx->a_max_idx - ctx->a_min_idx) : 1;
    __m256i vthresh = _mm256_set1_epi8((char)ctx->thresh);
    __m256i vzero = _mm256_setzero_si256();

    while (!InterlockedCompareExchange(&col->stop, 0, 0)) {
        if (col->deadline_sec > 0.0 && hpcsf_now_sec() >= col->deadline_sec) {
            InterlockedExchange(&col->stop, 1);
            break;
        }

        /* Choose s distinct primes from [a_min_idx, a_max_idx) */
        memset(is_a_prime, 0, fb_size);
        hpcsf_value a;
        hpcsf_set_u64(&a, 1);
        uint32_t picked = 0;
        int tries = 0;
        while (picked < s && tries < 2000) {
            tries++;
            uint32_t idx = ctx->a_min_idx + (uint32_t)(hpcsf_rng_next(&rng) % span);
            if (idx >= fb_size) idx = fb_size - 1;
            if (ctx->fb[idx].p == 2 || is_a_prime[idx]) continue;
            is_a_prime[idx] = 1;
            a_fb_idx[picked++] = idx;
            hpcsf_mul_u64(&a, &a, ctx->fb[idx].p);
        }
        if (picked < s) break;

        /* Compute B_j = gamma_j * (a / q_j) for j = 0..s-1 */
        SBig b;
        _hpcsf_sbig_zero(&b);
        bool ok_a = true;
        for (uint32_t j = 0; j < s; j++) {
            uint32_t qidx = a_fb_idx[j];
            uint32_t q = ctx->fb[qidx].p;
            uint32_t t = ctx->fb[qidx].root;
            hpcsf_value aq;
            hpcsf_div_u64(&aq, &a, q);
            uint64_t aq_mod = hpcsf_mod_u64(&aq, q);
            uint64_t inv = hpcsf_u64_modinv(aq_mod, q);
            if (inv == 0) { ok_a = false; break; }
            uint64_t gamma = hpcsf_u64_mulmod(t, inv, q);
            if (gamma > q / 2) gamma = q - gamma;
            gammas[j] = gamma;
            hpcsf_mul_u64(&B_vec[j], &aq, gamma);
            _hpcsf_sbig_add_value(&b, &b, &B_vec[j], false);
        }
        if (!ok_a) continue;

        /* Precompute soln1[i], soln2[i], and Bainv2[j][i] for ALL odd FB primes (i >= 1).
         * Key speedup:
         *   a mod p = prod(q_j mod p)                 (zero multi-limb division!)
         *   Bainv2[j][i] = 2 * gamma_j * q_j^{-1} mod p  (since a cancels!) */
        double _ts0 = hpcsf_now_sec();
        for (uint32_t i = 1; i < fb_size; i++) {
            if (is_a_prime[i]) {
                soln1[i] = 0;
                soln2[i] = 0;
                continue;
            }
            uint32_t p = ctx->fb[i].p;
            uint32_t t = ctx->fb[i].root;
            uint64_t am = 1;
            for (uint32_t j = 0; j < s; j++) {
                am = hpcsf_u64_mulmod(am, ctx->fb[a_fb_idx[j]].p % p, p);
            }
            uint64_t ai = hpcsf_u64_modinv(am, p);

            /* Compute b mod p using 64-bit math: sum_j gamma_j * (a / q_j) mod p */
            uint64_t bm = 0;
            for (uint32_t j = 0; j < s; j++) {
                uint64_t qm = ctx->fb[a_fb_idx[j]].p % p;
                uint64_t qinv = hpcsf_u64_modinv(qm, p);
                if (j < s - 1) {
                    uint64_t g2 = (gammas[j] * 2ULL) % p;
                    Bainv2[j][i] = (uint32_t)hpcsf_u64_mulmod(g2, qinv, p);
                }
                uint64_t aq_p = hpcsf_u64_mulmod(am, qinv, p);
                uint64_t bj_p = hpcsf_u64_mulmod(gammas[j] % p, aq_p, p);
                bm += bj_p;
                if (bm >= p) bm -= p;
            }

            uint64_t d1 = (t >= bm) ? (t - bm) : (t + p - bm);
            uint64_t nt = (t == 0) ? 0 : (p - t);
            uint64_t d2 = (nt >= bm) ? (nt - bm) : (nt + p - bm);

            uint64_t r1 = hpcsf_u64_mulmod(d1, ai, p);
            uint64_t r2 = hpcsf_u64_mulmod(d2, ai, p);
            uint64_t Mm = M % p;
            soln1[i] = (uint32_t)((r1 + Mm) % p);
            soln2[i] = (uint32_t)((r2 + Mm) % p);
        }
        InterlockedAdd64(&col->t_setup_us, (LONG64)((hpcsf_now_sec() - _ts0) * 1e6));

        InterlockedIncrement(&col->poly_a_count);

        /* Iterate through all 2^(s-1) polynomials using Gray code */
        for (uint32_t poly_i = 0; poly_i < num_b_polys; poly_i++) {
            if (InterlockedCompareExchange(&col->stop, 0, 0)) break;

            if (poly_i > 0) {
                double _tw0 = hpcsf_now_sec();
                unsigned long v;
                _BitScanForward(&v, poly_i);
                if (v >= s - 1) break;
                bool add_pos = (((poly_i >> (v + 1)) & 1u) != 0);

                hpcsf_value twoB;
                hpcsf_shl(&twoB, &B_vec[v], 1);
                _hpcsf_sbig_add_value(&b, &b, &twoB, !add_pos);

                const uint32_t *delta = Bainv2[v];
                if (add_pos) {
                    for (uint32_t i = 1; i < fb_size; i++) {
                        if (is_a_prime[i]) continue;
                        uint32_t p = ctx->fb[i].p;
                        uint32_t dv = delta[i];
                        uint32_t s1 = soln1[i];
                        uint32_t s2 = soln2[i];
                        soln1[i] = (s1 >= dv) ? (s1 - dv) : (s1 + p - dv);
                        soln2[i] = (s2 >= dv) ? (s2 - dv) : (s2 + p - dv);
                    }
                } else {
                    for (uint32_t i = 1; i < fb_size; i++) {
                        if (is_a_prime[i]) continue;
                        uint32_t p = ctx->fb[i].p;
                        uint32_t dv = delta[i];
                        uint32_t s1 = soln1[i] + dv;
                        uint32_t s2 = soln2[i] + dv;
                        soln1[i] = (s1 >= p) ? (s1 - p) : s1;
                        soln2[i] = (s2 >= p) ? (s2 - p) : s2;
                    }
                }
                InterlockedAdd64(&col->t_switch_us, (LONG64)((hpcsf_now_sec() - _tw0) * 1e6));
            }

            /* Compute c = (b^2 - kN) / a */
            hpcsf_value b2;
            if (!hpcsf_sqr(&b2, &b.abs)) continue;
            SBig c;
            if (hpcsf_cmp(&b2, &ctx->kn) >= 0) {
                hpcsf_value diff;
                hpcsf_sub(&diff, &b2, &ctx->kn);
                hpcsf_divmod(&c.abs, NULL, &diff, &a);
                c.neg = false;
            } else {
                hpcsf_value diff;
                hpcsf_sub(&diff, &ctx->kn, &b2);
                hpcsf_divmod(&c.abs, NULL, &diff, &a);
                c.neg = true;
            }

            /* Populate per-block buckets for large primes p >= SIQS_BLK_SZ */
            double _tsv0 = hpcsf_now_sec();
            if (use_buckets) {
                memset(bkt_len, 0, (size_t)nblocks * sizeof(uint32_t));
                for (uint32_t i = split_idx; i < fb_size; i++) {
                    if (is_a_prime[i]) continue;
                    uint32_t p = ctx->fb[i].p;
                    uint32_t lp_shift = (uint32_t)ctx->fb[i].logp << 16;
                    uint32_t r1 = soln1[i];
                    uint32_t r2 = soln2[i];
                    for (uint32_t pos = r1; pos < sieve_len; pos += p) {
                        uint32_t bk = pos >> SIQS_BLK_SHIFT;
                        uint32_t len = bkt_len[bk];
                        if (len < bkt_cap) {
                            buckets[bk][len] = lp_shift | (pos & SIQS_BLK_MASK);
                            bkt_len[bk] = len + 1u;
                        }
                    }
                    if (r2 != r1) {
                        for (uint32_t pos = r2; pos < sieve_len; pos += p) {
                            uint32_t bk = pos >> SIQS_BLK_SHIFT;
                            uint32_t len = bkt_len[bk];
                            if (len < bkt_cap) {
                                buckets[bk][len] = lp_shift | (pos & SIQS_BLK_MASK);
                                bkt_len[bk] = len + 1u;
                            }
                        }
                    }
                }
            }

            /* Initialize block-relative offsets for small/medium primes */
            for (uint32_t i = sieve_start; i < split_idx; i++) {
                cur1[i] = soln1[i];
                cur2[i] = soln2[i];
            }

            /* Process sieve in hot L1/L2 cache blocks */
            for (uint32_t bk = 0; bk < nblocks; bk++) {
                uint32_t blk_base = bk * blk_sz;
                uint32_t this_len = sieve_len - blk_base;
                if (this_len > blk_sz) this_len = blk_sz;

                memset(blk, 0, blk_sz);

                /* Direct sieve small/medium primes (4x unrolled for small p) */
                for (uint32_t i = sieve_start; i < split_idx; i++) {
                    if (is_a_prime[i]) continue;
                    uint32_t p = ctx->fb[i].p;
                    uint8_t lp = ctx->fb[i].logp;
                    uint32_t pos1 = cur1[i];
                    uint32_t pos2 = cur2[i];
                    uint32_t p4 = p << 2;
                    uint32_t lim = (this_len > p4) ? (this_len - p4) : 0;
                    if (pos1 == pos2) {
                        while (pos1 < lim) {
                            blk[pos1] = (uint8_t)(blk[pos1] + lp);
                            blk[pos1 + p] = (uint8_t)(blk[pos1 + p] + lp);
                            blk[pos1 + (p << 1)] = (uint8_t)(blk[pos1 + (p << 1)] + lp);
                            blk[pos1 + p + (p << 1)] = (uint8_t)(blk[pos1 + p + (p << 1)] + lp);
                            pos1 += p4;
                        }
                        while (pos1 < this_len) {
                            blk[pos1] = (uint8_t)(blk[pos1] + lp);
                            pos1 += p;
                        }
                        cur1[i] = pos1 - this_len;
                        cur2[i] = cur1[i];
                    } else {
                        while (pos1 < lim && pos2 < lim) {
                            blk[pos1] = (uint8_t)(blk[pos1] + lp);
                            blk[pos2] = (uint8_t)(blk[pos2] + lp);
                            blk[pos1 + p] = (uint8_t)(blk[pos1 + p] + lp);
                            blk[pos2 + p] = (uint8_t)(blk[pos2 + p] + lp);
                            blk[pos1 + (p << 1)] = (uint8_t)(blk[pos1 + (p << 1)] + lp);
                            blk[pos2 + (p << 1)] = (uint8_t)(blk[pos2 + (p << 1)] + lp);
                            blk[pos1 + p + (p << 1)] = (uint8_t)(blk[pos1 + p + (p << 1)] + lp);
                            blk[pos2 + p + (p << 1)] = (uint8_t)(blk[pos2 + p + (p << 1)] + lp);
                            pos1 += p4;
                            pos2 += p4;
                        }
                        while (pos1 < this_len) {
                            blk[pos1] = (uint8_t)(blk[pos1] + lp);
                            pos1 += p;
                        }
                        while (pos2 < this_len) {
                            blk[pos2] = (uint8_t)(blk[pos2] + lp);
                            pos2 += p;
                        }
                        cur1[i] = pos1 - this_len;
                        cur2[i] = pos2 - this_len;
                    }
                }

                /* Drain large-prime bucket for this block */
                if (use_buckets) {
                    const uint32_t *bp = buckets[bk];
                    uint32_t blen = bkt_len[bk];
                    for (uint32_t t = 0; t < blen; t++) {
                        uint32_t e = bp[t];
                        uint32_t off = e & SIQS_BLK_MASK;
                        blk[off] = (uint8_t)(blk[off] + (uint8_t)(e >> 16));
                    }
                }

                /* AVX2 unsigned >= threshold scan (32 slots per iter) */
                uint32_t scan_len = this_len & ~31u;
                for (uint32_t off = 0; off < scan_len; off += 32) {
                    __m256i v = _mm256_load_si256((const __m256i *)(blk + off));
                    __m256i d = _mm256_subs_epu8(vthresh, v);
                    __m256i eq = _mm256_cmpeq_epi8(d, vzero);
                    uint32_t mask = (uint32_t)_mm256_movemask_epi8(eq);
                    while (mask) {
                        unsigned long bit;
                        _BitScanForward(&bit, mask);
                        mask &= mask - 1u;
                        _hpcsf_check_candidate(col, &a, &b, &c, a_fb_idx, s,
                                               is_a_prime, soln1, soln2,
                                               blk_base + off + bit);
                    }
                }
            }
            InterlockedAdd64(&col->t_sieve_us, (LONG64)((hpcsf_now_sec() - _tsv0) * 1e6));
        }
    }

cleanup:
    if (buckets) {
        for (uint32_t bk = 0; bk < nblocks; bk++) free(buckets[bk]);
        free(buckets);
    }
    free(bkt_len);
    if (Bainv2) {
        for (uint32_t j = 0; j < s; j++) free(Bainv2[j]);
        free(Bainv2);
    }
    free(B_vec);
    free(gammas);
    free(a_fb_idx);
    free(cur2);
    free(cur1);
    free(soln2);
    free(soln1);
    free(is_a_prime);
    _aligned_free(blk);
    return 0;
}

/* --------------------------------------------------------------------------
 * AVX2 bit-packed GF(2) XOR helper (dense fallback for small matrices)
 * -------------------------------------------------------------------------- */
static void _hpcsf_xor_rows(uint64_t *dst, const uint64_t *src, size_t nwords) {
    size_t i = 0;
    for (; i + 4 <= nwords; i += 4) {
        __m256i a = _mm256_loadu_si256((const __m256i *)(dst + i));
        __m256i b = _mm256_loadu_si256((const __m256i *)(src + i));
        _mm256_storeu_si256((__m256i *)(dst + i), _mm256_xor_si256(a, b));
    }
    for (; i < nwords; i++) {
        dst[i] ^= src[i];
    }
}

/* --------------------------------------------------------------------------
 * Sparse CSR GF(2) matrix + 64-wide Montgomery Block Lanczos solver
 * Matrix B has `nrows` columns (relations) and `ncols` rows (primes + sign).
 * We find non-zero vectors x in GF(2)^nrows with B * x == 0.
 * -------------------------------------------------------------------------- */
typedef struct {
    uint32_t nrows;      /* number of relations */
    uint32_t ncols;      /* number of primes + sign bit */
    uint32_t *col_off;   /* CSR offsets by relation r: size nrows + 1 */
    uint32_t *col_idx;   /* factor-base column indices for relation r */
} SparseMat;

static void _hpcsf_spmat_free(SparseMat *sm) {
    free(sm->col_off);
    free(sm->col_idx);
    memset(sm, 0, sizeof(*sm));
}

/* y[0..ncols-1] = B * x[0..nrows-1] */
static void _hpcsf_sp_mul_b(const SparseMat *sm, uint64_t *y, const uint64_t *x) {
    memset(y, 0, (size_t)sm->ncols * sizeof(uint64_t));
    for (uint32_t r = 0; r < sm->nrows; r++) {
        uint64_t xr = x[r];
        if (xr == 0) continue;
        uint32_t start = sm->col_off[r];
        uint32_t end   = sm->col_off[r + 1];
        for (uint32_t k = start; k < end; k++) {
            y[sm->col_idx[k]] ^= xr;
        }
    }
}

/* z[0..nrows-1] = B^T * y[0..ncols-1] */
static void _hpcsf_sp_mul_bt(const SparseMat *sm, uint64_t *z, const uint64_t *y) {
    for (uint32_t r = 0; r < sm->nrows; r++) {
        uint64_t acc = 0;
        uint32_t start = sm->col_off[r];
        uint32_t end   = sm->col_off[r + 1];
        for (uint32_t k = start; k < end; k++) {
            acc ^= y[sm->col_idx[k]];
        }
        z[r] = acc;
    }
}

/* Multiply two 64x64 GF(2) matrices (row-major: m[row] holds 64 column bits) */
static void _hpcsf_mul_64x64(uint64_t out[64], const uint64_t a[64], const uint64_t b[64]) {
    for (int i = 0; i < 64; i++) {
        uint64_t row = a[i];
        uint64_t res = 0;
        while (row) {
            unsigned long bit;
            _BitScanForward64(&bit, row);
            row &= row - 1ULL;
            res ^= b[bit];
        }
        out[i] = res;
    }
}

/* Compute c = x^T * y where x, y are n x 64 matrices over GF(2) (row-major).
 * Result c[i] bit j = dot(column i of x, column j of y). */
static void _hpcsf_mul_trans_nx64(uint64_t c[64], const uint64_t *x, const uint64_t *y, uint32_t n) {
    memset(c, 0, 64 * sizeof(uint64_t));
    for (uint32_t r = 0; r < n; r++) {
        uint64_t xr = x[r];
        uint64_t yr = y[r];
        if (xr == 0 || yr == 0) continue;
        while (xr) {
            unsigned long bit;
            _BitScanForward64(&bit, xr);
            xr &= xr - 1ULL;
            c[bit] ^= yr;
        }
    }
}

/* Apply right-multiplication out[r] = sum_{j: x[r] has bit j} m[j] */
static void _hpcsf_accum_nx64_64x64(uint64_t *out, const uint64_t *x, const uint64_t m[64], uint32_t n) {
    for (uint32_t r = 0; r < n; r++) {
        uint64_t xr = x[r];
        if (xr == 0) continue;
        uint64_t acc = out[r];
        while (xr) {
            unsigned long bit;
            _BitScanForward64(&bit, xr);
            xr &= xr - 1ULL;
            acc ^= m[bit];
        }
        out[r] = acc;
    }
}

static void _hpcsf_mask_cols(uint64_t out[64], const uint64_t a[64], uint64_t mask) {
    for (int i = 0; i < 64; i++) out[i] = a[i] & mask;
}

/* Find maximal nonsingular principal submatrix S of symmetric 64x64 GF(2) matrix t
 * using 1x1 and 2x2 Bunch-Kaufman pivots (prioritizing ~s_prev), then invert S*t*S. */
static uint64_t _hpcsf_find_nonsingular_sub(const uint64_t t[64], uint64_t s_prev, uint64_t winv[64]) {
    uint64_t m[64];
    memcpy(m, t, sizeof(m));

    /* Priority order: indices NOT in s_prev first, then those IN s_prev */
    int ord[64];
    int pos = 0;
    for (int i = 0; i < 64; i++) if (!((s_prev >> i) & 1ULL)) ord[pos++] = i;
    for (int i = 0; i < 64; i++) if ( ((s_prev >> i) & 1ULL)) ord[pos++] = i;

    uint64_t rem = ~0ULL;
    uint64_t s = 0;

    while (rem) {
        /* 1. Try a 1x1 pivot (diagonal bit set) in priority order */
        int piv = -1;
        for (int idx = 0; idx < 64; idx++) {
            int i = ord[idx];
            if (((rem >> i) & 1ULL) && ((m[i] >> i) & 1ULL)) {
                piv = i;
                break;
            }
        }
        if (piv >= 0) {
            s |= (1ULL << piv);
            rem &= ~(1ULL << piv);
            uint64_t prow = m[piv] & rem;
            for (int r = 0; r < 64; r++) {
                if (((rem >> r) & 1ULL) && ((m[r] >> piv) & 1ULL)) {
                    m[r] ^= prow;
                }
            }
            continue;
        }

        /* 2. All remaining diagonals are 0: look for symmetric 2x2 pivot {a, b} */
        int pa = -1, pb = -1;
        for (int ia = 0; ia < 64 && pa < 0; ia++) {
            int a = ord[ia];
            if (!((rem >> a) & 1ULL)) continue;
            uint64_t row_a = m[a] & rem;
            if (row_a == 0) continue;
            for (int ib = ia + 1; ib < 64; ib++) {
                int b = ord[ib];
                if ((row_a >> b) & 1ULL) { pa = a; pb = b; break; }
            }
        }
        if (pa < 0) break; /* remaining Schur complement is identically zero */

        s |= (1ULL << pa) | (1ULL << pb);
        rem &= ~((1ULL << pa) | (1ULL << pb));
        uint64_t ra = m[pa] & rem;
        uint64_t rb = m[pb] & rem;
        for (int r = 0; r < 64; r++) {
            if (!((rem >> r) & 1ULL)) continue;
            bool ha = ((m[r] >> pa) & 1ULL) != 0;
            bool hb = ((m[r] >> pb) & 1ULL) != 0;
            /* Inverse of [[0,1],[1,0]] is itself: swap roles of ra and rb */
            if (ha) m[r] ^= rb;
            if (hb) m[r] ^= ra;
        }
    }

    /* Invert the exact principal submatrix S * t * S via Gauss-Jordan */
    memset(winv, 0, 64 * sizeof(uint64_t));
    if (s == 0) return 0;

    uint64_t a[64];
    for (int i = 0; i < 64; i++) {
        if ((s >> i) & 1ULL) {
            a[i] = t[i] & s;
            winv[i] = 1ULL << i;
        } else {
            a[i] = 0;
            winv[i] = 0;
        }
    }

    for (int c = 0; c < 64; c++) {
        if (!((s >> c) & 1ULL)) continue;
        int p = -1;
        for (int r = c; r < 64; r++) {
            if (((s >> r) & 1ULL) && ((a[r] >> c) & 1ULL)) { p = r; break; }
        }
        if (p < 0) continue;
        if (p != c) {
            uint64_t tmp = a[c]; a[c] = a[p]; a[p] = tmp;
            tmp = winv[c]; winv[c] = winv[p]; winv[p] = tmp;
        }
        uint64_t ac = a[c];
        uint64_t wc = winv[c];
        for (int r = 0; r < 64; r++) {
            if (r != c && ((s >> r) & 1ULL) && ((a[r] >> c) & 1ULL)) {
                a[r] ^= ac;
                winv[r] ^= wc;
            }
        }
    }
    return s;
}

/* Solve B * x == 0 using 64-wide Montgomery Block Lanczos.
 * Returns array of 64-bit packed solution vectors (up to 64 independent candidates
 * packed as bits 0..63 of sol[r], length sm->nrows). Caller must free(). */
static uint64_t *_hpcsf_block_lanczos(const SparseMat *sm, uint64_t *valid_mask_out, bool verbose) {
    uint32_t n = sm->nrows;
    uint32_t m = sm->ncols;
    *valid_mask_out = 0;

    uint64_t *v     = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *v1    = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *v2    = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *vnext = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *av    = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *av1   = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *av2   = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *v0    = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *y     = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *x     = (uint64_t *)calloc(n, sizeof(uint64_t));
    uint64_t *btmp  = (uint64_t *)calloc(m, sizeof(uint64_t));
    if (!v || !v1 || !v2 || !vnext || !av || !av1 || !av2 || !v0 || !y || !x || !btmp) {
        free(v); free(v1); free(v2); free(vnext); free(av); free(av1); free(av2);
        free(v0); free(y); free(x); free(btmp);
        return NULL;
    }

    hpcsf_rng rng;
    hpcsf_rng_seed(&rng, 0x243F6A8885A308D3ULL ^ ((uint64_t)n << 16) ^ m);
    for (uint32_t r = 0; r < n; r++) y[r] = hpcsf_rng_next(&rng);

    /* v0 = v = A * y = B^T * (B * y) */
    _hpcsf_sp_mul_b(sm, btmp, y);
    _hpcsf_sp_mul_bt(sm, v0, btmp);
    memcpy(v, v0, (size_t)n * sizeof(uint64_t));

    uint64_t winv[64], winv1[64], winv2[64];
    memset(winv, 0, sizeof(winv));
    memset(winv1, 0, sizeof(winv1));
    memset(winv2, 0, sizeof(winv2));
    uint64_t s_prev = 0;

    uint32_t max_iter = n / 40u + 200u;
    uint32_t iter = 0;

    for (; iter < max_iter; iter++) {
        /* av = A * v */
        _hpcsf_sp_mul_b(sm, btmp, v);
        _hpcsf_sp_mul_bt(sm, av, btmp);

        uint64_t vtav[64], vta2v[64];
        _hpcsf_mul_trans_nx64(vtav, v, av, n);
        _hpcsf_mul_trans_nx64(vta2v, av, av, n);

        uint64_t s = _hpcsf_find_nonsingular_sub(vtav, s_prev, winv);
        if (s == 0) break;

        /* Accumulate solution: x ^= v * (winv * (v^T * v0)) */
        uint64_t vtv0[64], csol[64];
        _hpcsf_mul_trans_nx64(vtv0, v, v0, n);
        _hpcsf_mul_64x64(csol, winv, vtv0);
        _hpcsf_accum_nx64_64x64(x, v, csol, n);

        /* Compute D = I ^ (winv * (vta2v * S + vtav)) */
        uint64_t vta2v_s[64], sum_d[64], D[64];
        _hpcsf_mask_cols(vta2v_s, vta2v, s);
        for (int i = 0; i < 64; i++) sum_d[i] = vta2v_s[i] ^ vtav[i];
        _hpcsf_mul_64x64(D, winv, sum_d);
        for (int i = 0; i < 64; i++) D[i] ^= (1ULL << i);

        /* E = winv1 * (av1^T * (av * S))  and  F = winv2 * (av2^T * (av * S)) */
        uint64_t E[64], F[64];
        memset(E, 0, sizeof(E));
        memset(F, 0, sizeof(F));
        if (iter >= 1) {
            uint64_t t1[64], t1s[64];
            _hpcsf_mul_trans_nx64(t1, av1, av, n);
            _hpcsf_mask_cols(t1s, t1, s);
            _hpcsf_mul_64x64(E, winv1, t1s);
        }
        if (iter >= 2 && s_prev != ~0ULL) {
            uint64_t t2[64], t2s[64];
            _hpcsf_mul_trans_nx64(t2, av2, av, n);
            _hpcsf_mask_cols(t2s, t2, s);
            _hpcsf_mul_64x64(F, winv2, t2s);
        }

        /* vnext = av * S + v * D + v1 * E + v2 * F */
        for (uint32_t r = 0; r < n; r++) vnext[r] = av[r] & s;
        _hpcsf_accum_nx64_64x64(vnext, v, D, n);
        if (iter >= 1) _hpcsf_accum_nx64_64x64(vnext, v1, E, n);
        if (iter >= 2 && s_prev != ~0ULL) _hpcsf_accum_nx64_64x64(vnext, v2, F, n);

        /* Rotate history buffers */
        uint64_t *tmp_v = v2; v2 = v1; v1 = v; v = vnext; vnext = tmp_v;
        uint64_t *tmp_a = av2; av2 = av1; av1 = av; av = tmp_a;
        memcpy(winv2, winv1, sizeof(winv));
        memcpy(winv1, winv, sizeof(winv));
        s_prev = s;
    }

    /* Candidate nullspace vectors live in (x ^ y) */
    for (uint32_t r = 0; r < n; r++) x[r] ^= y[r];

    /* Verify which of the 64 columns satisfy B * col == 0 and are non-zero */
    _hpcsf_sp_mul_b(sm, btmp, x);
    uint64_t bad = 0;
    for (uint32_t c = 0; c < m; c++) bad |= btmp[c];
    uint64_t nonzero = 0;
    for (uint32_t r = 0; r < n; r++) nonzero |= x[r];
    uint64_t valid = nonzero & (~bad);
    *valid_mask_out = valid;

    if (verbose) {
        int nvalid = (int)__popcnt64(valid);
        printf("[LA] Block Lanczos: %u iters (dim %ux%u), %d/%d valid nullspace vectors\n",
               iter, n, m, nvalid, 64);
    }

    free(v); free(v1); free(v2); free(vnext); free(av); free(av1); free(av2);
    free(v0); free(y); free(btmp);
    return x;
}

/* Exposed internal self-test hook for Block Lanczos validation */
bool hpcsf_siqs_selftest_linalg(void) {
    const uint32_t n = 3000;
    const uint32_t m = 2950;
    const uint32_t w = 16; /* 16 random entries per row */
    SparseMat sm;
    sm.nrows = n;
    sm.ncols = m;
    sm.col_off = (uint32_t *)malloc((size_t)(n + 1) * sizeof(uint32_t));
    sm.col_idx = (uint32_t *)malloc((size_t)n * w * sizeof(uint32_t));
    if (!sm.col_off || !sm.col_idx) {
        _hpcsf_spmat_free(&sm);
        return false;
    }
    hpcsf_rng rng;
    hpcsf_rng_seed(&rng, 0x1337C0DECAFEBABEULL);
    for (uint32_t r = 0; r < n; r++) {
        sm.col_off[r] = r * w;
        for (uint32_t k = 0; k < w; k++) {
            sm.col_idx[r * w + k] = (uint32_t)(hpcsf_rng_next(&rng) % m);
        }
    }
    sm.col_off[n] = n * w;

    uint64_t valid = 0;
    uint64_t *sol = _hpcsf_block_lanczos(&sm, &valid, false);
    bool ok = (sol != NULL && valid != 0);
    if (ok) {
        /* Double-check one valid column directly */
        unsigned long bit;
        _BitScanForward64(&bit, valid);
        uint64_t col_mask = 1ULL << bit;
        uint8_t *chk = (uint8_t *)calloc(m, 1);
        uint32_t used = 0;
        for (uint32_t r = 0; r < n; r++) {
            if (sol[r] & col_mask) {
                used++;
                for (uint32_t k = sm.col_off[r]; k < sm.col_off[r + 1]; k++) {
                    chk[sm.col_idx[k]] ^= 1;
                }
            }
        }
        if (used == 0) ok = false;
        for (uint32_t c = 0; c < m; c++) {
            if (chk[c]) { ok = false; break; }
        }
        free(chk);
    }
    free(sol);
    _hpcsf_spmat_free(&sm);
    return ok;
}

/* Exposed internal self-test hook for Double Large Prime (2LP) validation */
bool hpcsf_siqs_selftest_2lp(void) {
    {
        const uint32_t max_fb_p = 100000u;
        const uint64_t lpb = 20000000ULL;
        const uint64_t max_cof = lpb * lpb;
        uint64_t lp1 = 0, lp2 = 0;

        if (_hpcsf_split_cofactor(1ULL, max_fb_p, lpb, max_cof, &lp1, &lp2) != LP_SMOOTH || lp1 != 1ULL || lp2 != 1ULL)
            return false;
        const uint64_t p1 = 1000003ULL;
        if (_hpcsf_split_cofactor(p1, max_fb_p, lpb, max_cof, &lp1, &lp2) != LP_ONE || lp1 != p1 || lp2 != 1ULL)
            return false;
        const uint64_t p2 = 1000033ULL;
        if (_hpcsf_split_cofactor(p2 * p2, max_fb_p, lpb, max_cof, &lp1, &lp2) != LP_SQUARE || lp1 != p2 || lp2 != p2)
            return false;
        const uint64_t q2 = 19000013ULL;
        if (_hpcsf_split_cofactor(p1 * q2, max_fb_p, lpb, max_cof, &lp1, &lp2) != LP_TWO || lp1 != p1 || lp2 != q2)
            return false;
        const uint64_t big_p = 20000003ULL;
        if (_hpcsf_split_cofactor(big_p, max_fb_p, lpb, max_cof, &lp1, &lp2) != LP_DROP)
            return false;
        if (_hpcsf_split_cofactor(p1 * big_p, max_fb_p, lpb, max_cof, &lp1, &lp2) != LP_DROP)
            return false;
        const uint64_t p3 = 100019ULL;
        if (_hpcsf_split_cofactor(p3 * p3 * 100043ULL, max_fb_p, lpb, max_cof, &lp1, &lp2) != LP_DROP)
            return false;
        const uint64_t comp_s = 101ULL * 103ULL;
        if (_hpcsf_split_cofactor(comp_s * comp_s, 100u, 20000ULL, 20000ULL * 20000ULL, &lp1, &lp2) != LP_DROP)
            return false;
        if (_hpcsf_split_cofactor(10007ULL, 100u, 20000ULL, 20000ULL * 20000ULL, &lp1, &lp2) != LP_ONE || lp1 != 10007ULL)
            return false;
        if (_hpcsf_split_cofactor(101ULL * 103ULL, 100u, 20000ULL, 20000ULL * 20000ULL, &lp1, &lp2) != LP_TWO ||
            lp1 != 101ULL || lp2 != 103ULL)
            return false;
        if (_hpcsf_split_cofactor(max_cof + 1ULL, max_fb_p, lpb, max_cof, &lp1, &lp2) != LP_DROP)
            return false;
    }

    {
        SiqsCtx ctx;
        memset(&ctx, 0, sizeof(ctx));
        hpcsf_set_u64(&ctx.n, 1000000000039ULL);
        ctx.fb_size = 16u;
        ctx.target_rels = 64u;

        SiqsCollector col;
        memset(&col, 0, sizeof(col));
        col.ctx = &ctx;
        InitializeCriticalSection(&col.lock);
        bool ok = _hpcsf_lpg_init(&col.lp_graph, 16u, 16u, 16u);
        col.acc_exp   = (uint32_t *)calloc(ctx.fb_size, sizeof(uint32_t));
        col.acc_stamp = (uint32_t *)calloc(ctx.fb_size, sizeof(uint32_t));
        col.acc_used  = (uint32_t *)malloc((size_t)ctx.fb_size * sizeof(uint32_t));
        col.acc_out_cap = 32u;
        col.acc_out   = (ExpPair *)malloc((size_t)col.acc_out_cap * sizeof(ExpPair));
        if (!ok || !col.acc_exp || !col.acc_stamp || !col.acc_used || !col.acc_out) {
            ok = false;
            goto st2lp_cleanup;
        }

        hpcsf_value x;
        ExpPair e1[2] = { { 1, 2 }, { 3, 1 } };
        ExpPair e2[2] = { { 1, 1 }, { 4, 3 } };
        ExpPair e3[1] = { { 3, 5 } };

        hpcsf_set_u64(&x, 1001ULL);
        _hpcsf_submit_relation(&col, &x, true, e1, 2u, LP_ONE, 101ULL, 1ULL);
        _hpcsf_submit_relation(&col, &x, true, e1, 2u, LP_ONE, 101ULL, 1ULL);
        if (col.num_full != 0u || col.lp_graph.dup_2cycles != 1u) { ok = false; goto st2lp_cleanup; }

        hpcsf_set_u64(&x, 1002ULL);
        _hpcsf_submit_relation(&col, &x, false, e2, 2u, LP_ONE, 101ULL, 1ULL);
        if (col.num_full != 1u) { ok = false; goto st2lp_cleanup; }
        {
            const FullRel *fr = &col.full_rels[0];
            uint64_t ex_x = (1001ULL * 1002ULL) % 1000000000039ULL;
            if (hpcsf_to_u64(&fr->x_mod_n) != ex_x || !fr->neg || fr->n_lps != 1u || fr->lps[0] != 101ULL)
                { ok = false; goto st2lp_cleanup; }
            uint32_t sums[16] = {0};
            for (uint32_t i = 0; i < fr->n_pairs; i++) sums[fr->pairs[i].fb_idx] += fr->pairs[i].exp;
            if (sums[1] != 3u || sums[3] != 1u || sums[4] != 3u) { ok = false; goto st2lp_cleanup; }
        }

        hpcsf_set_u64(&x, 11ULL);
        _hpcsf_submit_relation(&col, &x, true,  e1, 2u, LP_ONE, 211ULL, 1ULL);
        hpcsf_set_u64(&x, 13ULL);
        _hpcsf_submit_relation(&col, &x, true,  e2, 2u, LP_ONE, 223ULL, 1ULL);
        hpcsf_set_u64(&x, 17ULL);
        _hpcsf_submit_relation(&col, &x, false, e3, 1u, LP_TWO, 211ULL, 223ULL);
        if (col.num_full != 2u) { ok = false; goto st2lp_cleanup; }
        {
            const FullRel *fr = &col.full_rels[1];
            uint64_t ex_x = 11ULL * 13ULL * 17ULL;
            if (hpcsf_to_u64(&fr->x_mod_n) != ex_x || fr->neg || fr->n_lps != 2u)
                { ok = false; goto st2lp_cleanup; }
            if (fr->lps[0] * fr->lps[1] != 211ULL * 223ULL) { ok = false; goto st2lp_cleanup; }
            uint32_t sums[16] = {0};
            for (uint32_t i = 0; i < fr->n_pairs; i++) sums[fr->pairs[i].fb_idx] += fr->pairs[i].exp;
            if (sums[1] != 3u || sums[3] != 6u || sums[4] != 3u) { ok = false; goto st2lp_cleanup; }
        }

        hpcsf_set_u64(&x, 2ULL);
        _hpcsf_submit_relation(&col, &x, false, e1, 2u, LP_TWO, 307ULL, 311ULL);
        hpcsf_set_u64(&x, 3ULL);
        _hpcsf_submit_relation(&col, &x, true,  e2, 2u, LP_TWO, 313ULL, 317ULL);
        hpcsf_set_u64(&x, 5ULL);
        _hpcsf_submit_relation(&col, &x, false, e3, 1u, LP_TWO, 311ULL, 313ULL);
        hpcsf_set_u64(&x, 7ULL);
        _hpcsf_submit_relation(&col, &x, true,  e3, 1u, LP_TWO, 307ULL, 317ULL);
        if (col.num_full != 3u) { ok = false; goto st2lp_cleanup; }
        {
            const FullRel *fr = &col.full_rels[2];
            if (hpcsf_to_u64(&fr->x_mod_n) != 210ULL || fr->neg || fr->n_lps != 4u)
                { ok = false; goto st2lp_cleanup; }
            uint64_t lprod = fr->lps[0] * fr->lps[1] * fr->lps[2] * fr->lps[3];
            if (lprod != 307ULL * 311ULL * 313ULL * 317ULL) { ok = false; goto st2lp_cleanup; }
            uint32_t sums[16] = {0};
            for (uint32_t i = 0; i < fr->n_pairs; i++) sums[fr->pairs[i].fb_idx] += fr->pairs[i].exp;
            if (sums[1] != 3u || sums[3] != 11u || sums[4] != 3u) { ok = false; goto st2lp_cleanup; }
        }

        for (uint64_t k = 0; k < 80ULL; k++) {
            hpcsf_set_u64(&x, 2000ULL + k);
            _hpcsf_submit_relation(&col, &x, false, e3, 1u, LP_TWO, 10000ULL + 2ULL * k, 10002ULL + 2ULL * k);
        }
        hpcsf_set_u64(&x, 9001ULL);
        _hpcsf_submit_relation(&col, &x, false, e3, 1u, LP_ONE, 10080ULL, 1ULL);
        if (col.lp_graph.parent[0] != UINT32_MAX || _hpcsf_lpg_find(&col.lp_graph, 0u) != 0u)
            { ok = false; goto st2lp_cleanup; }
        hpcsf_set_u64(&x, 9002ULL);
        _hpcsf_submit_relation(&col, &x, true, e3, 1u, LP_ONE, 10000ULL, 1ULL);
        if (col.num_full != 4u || col.lp_graph.parent[0] != UINT32_MAX)
            { ok = false; goto st2lp_cleanup; }
        if (col.full_rels[3].n_lps != 41u || !col.full_rels[3].neg)
            { ok = false; goto st2lp_cleanup; }
        uint32_t v307 = _hpcsf_lpg_get_vertex(&col.lp_graph, 307ULL);
        if (v307 == 0u || v307 == UINT32_MAX || col.lp_graph.vert_prime[v307] != 307ULL)
            { ok = false; goto st2lp_cleanup; }

    st2lp_cleanup:
        for (uint32_t i = 0; i < col.num_full; i++) {
            free(col.full_rels[i].pairs);
            free(col.full_rels[i].lps);
        }
        free(col.full_rels);
        _hpcsf_lpg_free(&col.lp_graph);
        free(col.acc_exp);
        free(col.acc_stamp);
        free(col.acc_used);
        free(col.acc_out);
        DeleteCriticalSection(&col.lock);
        if (!ok) return false;
    }
    return true;
}

/* --------------------------------------------------------------------------
 * Extract factor from a single dependency relation-index bitset
 * -------------------------------------------------------------------------- */
static bool _hpcsf_try_dependency_map(hpcsf_value *factor, const SiqsCtx *ctx,
                                      const FullRel *rels,
                                      const uint32_t *active_idx, uint32_t nactive,
                                      const uint64_t *dep_bits,
                                      const uint64_t *sol_block, uint64_t col_mask) {
    const hpcsf_value *n = &ctx->n;
    const uint32_t fb_size = ctx->fb_size;

    uint32_t *exp_sum = (uint32_t *)calloc(fb_size, sizeof(uint32_t));
    if (!exp_sum) return false;

    hpcsf_value X, Y;
    hpcsf_set_u64(&X, 1);
    hpcsf_set_u64(&Y, 1);
    int neg_count = 0;
    uint32_t used = 0;

    for (uint32_t i = 0; i < nactive; i++) {
        bool selected = dep_bits
            ? (((dep_bits[i >> 6] >> (i & 63)) & 1ULL) != 0)
            : ((sol_block[i] & col_mask) != 0);
        if (!selected) continue;
        used++;
        const FullRel *fr = &rels[active_idx[i]];
        hpcsf_mulmod(&X, &X, &fr->x_mod_n, n);
        if (fr->neg) neg_count++;
        for (uint32_t j = 0; j < fr->n_pairs; j++) {
            exp_sum[fr->pairs[j].fb_idx] += fr->pairs[j].exp;
        }
        for (uint32_t j = 0; j < fr->n_lps; j++) {
            hpcsf_value lp_bg;
            hpcsf_set_u64(&lp_bg, fr->lps[j]);
            hpcsf_mulmod(&Y, &Y, &lp_bg, n);
        }
    }

    if (used == 0 || (neg_count & 1)) {
        free(exp_sum);
        return false;
    }

    for (uint32_t i = 0; i < fb_size; i++) {
        uint32_t e = exp_sum[i];
        if (e == 0) continue;
        if (e & 1u) { free(exp_sum); return false; }
        hpcsf_value p_bg, pe;
        hpcsf_set_u64(&p_bg, ctx->fb[i].p);
        hpcsf_powmod_u64(&pe, &p_bg, (uint64_t)(e >> 1), n);
        hpcsf_mulmod(&Y, &Y, &pe, n);
    }
    free(exp_sum);

    hpcsf_value diff, sum, g;
    if (hpcsf_cmp(&X, &Y) >= 0) hpcsf_sub(&diff, &X, &Y);
    else hpcsf_sub(&diff, &Y, &X);
    hpcsf_gcd(&g, &diff, n);
    if (hpcsf_cmp_u64(&g, 1) > 0 && hpcsf_cmp(&g, n) < 0) {
        hpcsf_copy(factor, &g);
        return true;
    }

    hpcsf_add(&sum, &X, &Y);
    hpcsf_gcd(&g, &sum, n);
    if (hpcsf_cmp_u64(&g, 1) > 0 && hpcsf_cmp(&g, n) < 0) {
        hpcsf_copy(factor, &g);
        return true;
    }
    return false;
}

/* --------------------------------------------------------------------------
 * Public SIQS entry point
 * -------------------------------------------------------------------------- */
bool hpcsf_factor_siqs(hpcsf_value *factor, const hpcsf_value *n, const hpcsf_prime_table *pt,
                       const hpcsf_siqs_params *params, hpcsf_siqs_stats *stats_out) {
    if (stats_out) memset(stats_out, 0, sizeof(*stats_out));
    if (hpcsf_is_even(n)) { hpcsf_set_u64(factor, 2); return true; }

    hpcsf_value root;
    if (hpcsf_is_square(&root, n) && hpcsf_cmp_u64(&root, 1) > 0) {
        hpcsf_copy(factor, &root);
        return true;
    }

    double t_start = hpcsf_now_sec();
    SiqsCtx ctx;
    memset(&ctx, 0, sizeof(ctx));
    hpcsf_copy(&ctx.n, n);
    ctx.k = _hpcsf_choose_multiplier(n, pt);
    hpcsf_mul_u64(&ctx.kn, n, ctx.k);

    int bits = hpcsf_bitlen(&ctx.kn);
    uint32_t fb_bound, lp_mult, small_skip;
    double fudge;
    _hpcsf_tune_siqs_params(bits, &fb_bound, &ctx.sieve_half, &ctx.s, &lp_mult, &fudge, &small_skip);
    if (fb_bound > pt->limit) fb_bound = pt->limit;

    /* Overflow-safe adaptive log scaling: guarantees max smooth sum < 200 < 255 */
    double log2_kn = (double)bits;
    double est_q_log2 = log2((double)ctx.sieve_half) + 0.5 * (log2_kn - 1.0);
    double scale = 185.0 / est_q_log2;
    if (scale > 2.5) scale = 2.5;
    if (scale < 0.75) scale = 0.75;
    ctx.log_scale = scale;

    ctx.fb = (FbEntry *)malloc((pt->count + 1) * sizeof(FbEntry));
    if (!ctx.fb) return false;

    uint32_t fb_len = 0;
    ctx.fb[fb_len].p = 2;
    ctx.fb[fb_len].root = 1;
    ctx.fb[fb_len].logp = (uint8_t)floor(log2(2.0) * ctx.log_scale + 0.5);
    ctx.fb[fb_len].recip = 0;
    fb_len++;

    double skip_bias = 0.0;
    if (small_skip > 0) skip_bias += 1.0; /* expected contribution of prime 2 */

    for (size_t i = 1; i < pt->count; i++) {
        uint32_t p = pt->primes[i];
        if (p > fb_bound) break;
        uint64_t rmod = hpcsf_mod_u64(&ctx.kn, p);
        if (rmod == 0) {
            if (hpcsf_mod_u64(n, p) == 0 && hpcsf_cmp_u64(n, p) > 0) {
                free(ctx.fb);
                hpcsf_set_u64(factor, p);
                return true;
            }
            ctx.fb[fb_len].p = p;
            ctx.fb[fb_len].root = 0;
            ctx.fb[fb_len].logp = (uint8_t)floor(log2((double)p) * ctx.log_scale + 0.5);
            ctx.fb[fb_len].recip = UINT64_MAX / (uint64_t)p + 1ULL;
            if (p < small_skip) skip_bias += log2((double)p) / (double)p;
            fb_len++;
            continue;
        }
        if (hpcsf_u64_legendre(rmod, p) == 1) {
            uint64_t r = hpcsf_u64_tonelli_shanks(rmod, p);
            ctx.fb[fb_len].p = p;
            ctx.fb[fb_len].root = (uint32_t)r;
            ctx.fb[fb_len].logp = (uint8_t)floor(log2((double)p) * ctx.log_scale + 0.5);
            ctx.fb[fb_len].recip = UINT64_MAX / (uint64_t)p + 1ULL;
            if (p < small_skip) skip_bias += (2.0 * log2((double)p)) / (double)p;
            fb_len++;
        }
    }
    ctx.fb_size = fb_len;
    ctx.max_fb_p = ctx.fb[fb_len - 1].p;

    ctx.sieve_start = 1;
    while (ctx.sieve_start < fb_len && ctx.fb[ctx.sieve_start].p < small_skip) {
        ctx.sieve_start++;
    }
    if (ctx.sieve_start >= fb_len) ctx.sieve_start = 1;

    ctx.split_idx = ctx.sieve_start;
    while (ctx.split_idx < fb_len && ctx.fb[ctx.split_idx].p < SIQS_BLK_SZ) {
        ctx.split_idx++;
    }

    /* Target 'a' prime size: q_target = (sqrt(2*kN) / M)^(1/s) */
    double log2_a = 0.5 * (log2_kn + 1.0) - log2((double)ctx.sieve_half);
    if (log2_a < (double)ctx.s * 3.0 && ctx.s > 3) ctx.s = 3;
    double q_target = pow(2.0, log2_a / (double)ctx.s);
    double q_lo = q_target * 0.5;
    double q_hi = q_target * 2.0;
    if (q_lo < 11.0) q_lo = 11.0;

    ctx.a_min_idx = 1;
    ctx.a_max_idx = fb_len;
    for (uint32_t i = 1; i < fb_len; i++) {
        if (ctx.fb[i].p >= (uint32_t)q_lo) { ctx.a_min_idx = i; break; }
    }
    for (uint32_t i = ctx.a_min_idx; i < fb_len; i++) {
        if (ctx.fb[i].p > (uint32_t)q_hi) { ctx.a_max_idx = i; break; }
    }
    if (ctx.a_max_idx - ctx.a_min_idx < ctx.s * 4 + 8) {
        if (fb_len > ctx.s * 4 + 12) {
            ctx.a_min_idx = (ctx.a_min_idx > ctx.s * 2) ? (ctx.a_min_idx - ctx.s * 2) : 1;
            ctx.a_max_idx = (ctx.a_min_idx + ctx.s * 4 + 12 < fb_len) ? (ctx.a_min_idx + ctx.s * 4 + 12) : fb_len;
        } else {
            ctx.a_min_idx = 1;
            ctx.a_max_idx = fb_len;
        }
    }

    uint64_t lpb = (uint64_t)ctx.max_fb_p * (uint64_t)lp_mult;
    if (lpb > (uint64_t)ctx.max_fb_p * (uint64_t)ctx.max_fb_p / 2ULL) {
        lpb = (uint64_t)ctx.max_fb_p * 50ULL;
    }
    if (lpb > 0x7FFFFFFFULL) lpb = 0x7FFFFFFFULL;
    ctx.lp_bound = lpb;
    ctx.max_cofactor = lpb * lpb;

    /* 2LP threshold: allow controlled slack above single-LP log2 bound */
    double lp_log2 = log2((double)ctx.lp_bound);
    double lp2_slack = (bits >= 180) ? 14.0 : ((bits >= 140) ? 8.0 : 5.0);
    double eff_lp_log2 = lp_log2 + lp2_slack;
    double thr_f = (est_q_log2 - eff_lp_log2 - skip_bias - fudge) * ctx.log_scale;
    if (thr_f < 10.0) thr_f = 10.0;
    if (thr_f > 220.0) thr_f = 220.0;
    ctx.thresh = (uint8_t)thr_f;

    ctx.target_rels = fb_len + 64;

    if (params && params->verbose) {
        printf("[SIQS] k=%u, bits(kN)=%d, FB=%u (B=%u, skip<%u, bkt>=%u), M=%u, s=%u, scale=%.2f, thresh=%u, LP=%llu (2LP<=%llu), target=%u\n",
               ctx.k, bits, fb_len, ctx.max_fb_p, small_skip, SIQS_BLK_SZ,
               ctx.sieve_half, ctx.s, ctx.log_scale, (unsigned)ctx.thresh,
               (unsigned long long)ctx.lp_bound, (unsigned long long)ctx.max_cofactor, ctx.target_rels);
    }

    /* Scale initial 2LP cycle-graph hash table with factor base */
    uint32_t nbuckets = 1u << 16;
    while (nbuckets < fb_len * 16u && nbuckets < (1u << 21)) nbuckets <<= 1;

    SiqsCollector col;
    memset(&col, 0, sizeof(col));
    col.ctx = &ctx;
    InitializeCriticalSection(&col.lock);
    bool lpg_ok = _hpcsf_lpg_init(&col.lp_graph, nbuckets, fb_len * 4u + 1024u, fb_len * 4u + 1024u);
    col.acc_exp   = (uint32_t *)calloc(fb_len, sizeof(uint32_t));
    col.acc_stamp = (uint32_t *)calloc(fb_len, sizeof(uint32_t));
    col.acc_used  = (uint32_t *)malloc((size_t)fb_len * sizeof(uint32_t));
    col.acc_out_cap = 256u;
    col.acc_out   = (ExpPair *)malloc((size_t)col.acc_out_cap * sizeof(ExpPair));
    if (!lpg_ok || !col.acc_exp || !col.acc_stamp || !col.acc_used || !col.acc_out) {
        _hpcsf_lpg_free(&col.lp_graph);
        free(col.acc_exp);
        free(col.acc_stamp);
        free(col.acc_used);
        free(col.acc_out);
        DeleteCriticalSection(&col.lock);
        free(ctx.fb);
        return false;
    }
    col.deadline_sec = (params && params->timeout_sec > 0.0) ? (hpcsf_now_sec() + params->timeout_sec) : 0.0;

    int nthreads = (params && params->num_threads > 0) ? params->num_threads : 1;
    if (nthreads > 32) nthreads = 32;

    if (nthreads == 1) {
        _hpcsf_siqs_worker(&col);
    } else {
        HANDLE threads[32];
        for (int i = 0; i < nthreads; i++) {
            threads[i] = CreateThread(NULL, 0, _hpcsf_siqs_worker, &col, 0, NULL);
        }
        WaitForMultipleObjects((DWORD)nthreads, threads, TRUE, INFINITE);
        for (int i = 0; i < nthreads; i++) CloseHandle(threads[i]);
    }

    double t_sieve_end = hpcsf_now_sec();
    if (stats_out) {
        stats_out->multiplier_k = ctx.k;
        stats_out->fb_size = fb_len;
        stats_out->sieve_half = ctx.sieve_half;
        stats_out->full_rels = col.num_full;
        stats_out->partial_rels = col.lp_graph.n_edges;
        stats_out->poly_a_count = (uint32_t)col.poly_a_count;
        stats_out->sieve_sec = t_sieve_end - t_start;
        stats_out->lp_cycles = (uint32_t)col.lp_cycle_count;
    }

    if (params && params->verbose) {
        printf("[SIQS] Sieve done in %.3fs: %u full (%ld pure + %ld sq + %ld cycles), %u partial (%ld 1LP + %ld 2LP, %u verts, %u drop), %ld poly-a, %ld cand-hits\n",
               t_sieve_end - t_start, col.num_full,
               (long)col.pure_full_count, (long)col.sq_full_count, (long)col.lp_cycle_count,
               col.lp_graph.n_edges, (long)col.part_1lp_count, (long)col.part_2lp_count,
               col.lp_graph.n_verts, col.lp_graph.dropped_long_cycles,
               (long)col.poly_a_count, (long)col.cand_hits);
        fflush(stdout);
        printf("[SIQS] Thread-sum profile: setup=%.2fs switch=%.2fs sieve+scan=%.2fs check(hits)=%.2fs\n",
               (double)col.t_setup_us / 1e6, (double)col.t_switch_us / 1e6,
               (double)col.t_sieve_us / 1e6, (double)col.t_check_us / 1e6);
        fflush(stdout);
    }

    bool found = false;
    if (col.num_full > fb_len + 1) {
        double t_la = hpcsf_now_sec();
        uint32_t total_rows = col.num_full;
        uint32_t total_cols = fb_len + 1; /* col 0 = sign bit */

        /* Iterative singleton / empty column filtering */
        uint8_t *row_alive = (uint8_t *)malloc(total_rows);
        uint32_t *col_wt = (uint32_t *)calloc(total_cols, sizeof(uint32_t));
        uint32_t *active_idx = (uint32_t *)malloc((size_t)total_rows * sizeof(uint32_t));
        uint32_t *col_remap = (uint32_t *)malloc((size_t)total_cols * sizeof(uint32_t));
        uint32_t nactive = total_rows;
        uint32_t ncols_eff = total_cols;

        if (row_alive && col_wt && active_idx && col_remap) {
            memset(row_alive, 1, total_rows);
            for (int pass = 0; pass < 8; pass++) {
                memset(col_wt, 0, (size_t)total_cols * sizeof(uint32_t));
                for (uint32_t r = 0; r < total_rows; r++) {
                    if (!row_alive[r]) continue;
                    const FullRel *fr = &col.full_rels[r];
                    if (fr->neg) col_wt[0]++;
                    for (uint32_t j = 0; j < fr->n_pairs; j++) {
                        if (fr->pairs[j].exp & 1u) col_wt[fr->pairs[j].fb_idx + 1u]++;
                    }
                }
                uint32_t dropped = 0;
                for (uint32_t r = 0; r < total_rows; r++) {
                    if (!row_alive[r]) continue;
                    const FullRel *fr = &col.full_rels[r];
                    bool sing = (fr->neg && col_wt[0] == 1);
                    for (uint32_t j = 0; !sing && j < fr->n_pairs; j++) {
                        if ((fr->pairs[j].exp & 1u) && col_wt[fr->pairs[j].fb_idx + 1u] == 1) {
                            sing = true;
                        }
                    }
                    if (sing) {
                        row_alive[r] = 0;
                        dropped++;
                    }
                }
                if (dropped == 0) break;
            }

            /* Recompute active row & non-empty column maps */
            memset(col_wt, 0, (size_t)total_cols * sizeof(uint32_t));
            nactive = 0;
            for (uint32_t r = 0; r < total_rows; r++) {
                if (!row_alive[r]) continue;
                active_idx[nactive++] = r;
                const FullRel *fr = &col.full_rels[r];
                if (fr->neg) col_wt[0]++;
                for (uint32_t j = 0; j < fr->n_pairs; j++) {
                    if (fr->pairs[j].exp & 1u) col_wt[fr->pairs[j].fb_idx + 1u]++;
                }
            }
            ncols_eff = 0;
            for (uint32_t c = 0; c < total_cols; c++) {
                if (col_wt[c] > 0) col_remap[c] = ncols_eff++;
                else col_remap[c] = UINT32_MAX;
            }
            if (params && params->verbose) {
                printf("[LA] Singleton filter: %ux%u -> %ux%u\n", total_rows, total_cols, nactive, ncols_eff);
            }

            /* Path A: Sparse 64-wide Montgomery Block Lanczos for large matrices */
            if (nactive > SIQS_DENSE_LIMIT && nactive > ncols_eff) {
                size_t nnz = 0;
                for (uint32_t i = 0; i < nactive; i++) {
                    const FullRel *fr = &col.full_rels[active_idx[i]];
                    if (fr->neg && col_remap[0] != UINT32_MAX) nnz++;
                    for (uint32_t j = 0; j < fr->n_pairs; j++) {
                        if ((fr->pairs[j].exp & 1u) && col_remap[fr->pairs[j].fb_idx + 1u] != UINT32_MAX) nnz++;
                    }
                }
                SparseMat sm;
                sm.nrows = nactive;
                sm.ncols = ncols_eff;
                sm.col_off = (uint32_t *)malloc((size_t)(nactive + 1) * sizeof(uint32_t));
                sm.col_idx = (uint32_t *)malloc((nnz ? nnz : 1) * sizeof(uint32_t));
                if (sm.col_off && sm.col_idx) {
                    size_t pos = 0;
                    for (uint32_t i = 0; i < nactive; i++) {
                        sm.col_off[i] = (uint32_t)pos;
                        const FullRel *fr = &col.full_rels[active_idx[i]];
                        if (fr->neg && col_remap[0] != UINT32_MAX) sm.col_idx[pos++] = col_remap[0];
                        for (uint32_t j = 0; j < fr->n_pairs; j++) {
                            if (fr->pairs[j].exp & 1u) {
                                uint32_t mc = col_remap[fr->pairs[j].fb_idx + 1u];
                                if (mc != UINT32_MAX) sm.col_idx[pos++] = mc;
                            }
                        }
                    }
                    sm.col_off[nactive] = (uint32_t)pos;

                    uint64_t valid = 0;
                    uint64_t *sol = _hpcsf_block_lanczos(&sm, &valid, params && params->verbose);
                    if (sol && valid) {
                        while (valid) {
                            unsigned long bit;
                            _BitScanForward64(&bit, valid);
                            valid &= valid - 1ULL;
                            if (_hpcsf_try_dependency_map(factor, &ctx, col.full_rels,
                                                          active_idx, nactive,
                                                          NULL, sol, 1ULL << bit)) {
                                found = true;
                                break;
                            }
                        }
                    }
                    free(sol);
                }
                _hpcsf_spmat_free(&sm);
            }

            /* Path B: Dense AVX2 bit-packed Gaussian elimination (small matrices or BL fallback) */
            if (!found && nactive > ncols_eff) {
                size_t mat_words = (ncols_eff + 63u) / 64u;
                size_t hist_words = (nactive + 63u) / 64u;
                uint64_t *mat = (uint64_t *)calloc((size_t)nactive * mat_words, sizeof(uint64_t));
                uint64_t *hist = (uint64_t *)calloc((size_t)nactive * hist_words, sizeof(uint64_t));
                uint8_t *is_pivot = (uint8_t *)calloc(nactive, 1);

                if (mat && hist && is_pivot) {
                    for (uint32_t i = 0; i < nactive; i++) {
                        uint64_t *row = mat + (size_t)i * mat_words;
                        uint64_t *hrow = hist + (size_t)i * hist_words;
                        hrow[i >> 6] |= (1ULL << (i & 63));
                        const FullRel *fr = &col.full_rels[active_idx[i]];
                        if (fr->neg && col_remap[0] != UINT32_MAX) {
                            uint32_t c = col_remap[0];
                            row[c >> 6] ^= (1ULL << (c & 63));
                        }
                        for (uint32_t j = 0; j < fr->n_pairs; j++) {
                            if (fr->pairs[j].exp & 1u) {
                                uint32_t c = col_remap[fr->pairs[j].fb_idx + 1u];
                                if (c != UINT32_MAX) row[c >> 6] ^= (1ULL << (c & 63));
                            }
                        }
                    }

                    for (uint32_t c = 0; c < ncols_eff; c++) {
                        size_t w = c >> 6;
                        uint64_t bit = 1ULL << (c & 63);
                        uint32_t piv = UINT32_MAX;
                        for (uint32_t r = 0; r < nactive; r++) {
                            if (!is_pivot[r] && (mat[(size_t)r * mat_words + w] & bit)) {
                                piv = r;
                                break;
                            }
                        }
                        if (piv == UINT32_MAX) continue;
                        is_pivot[piv] = 1;
                        uint64_t *prow = mat + (size_t)piv * mat_words;
                        uint64_t *phrow = hist + (size_t)piv * hist_words;
                        for (uint32_t r = 0; r < nactive; r++) {
                            if (r == piv) continue;
                            uint64_t *row = mat + (size_t)r * mat_words;
                            if (row[w] & bit) {
                                _hpcsf_xor_rows(row, prow, mat_words);
                                _hpcsf_xor_rows(hist + (size_t)r * hist_words, phrow, hist_words);
                            }
                        }
                    }

                    for (uint32_t r = 0; r < nactive; r++) {
                        if (is_pivot[r]) continue;
                        if (_hpcsf_try_dependency_map(factor, &ctx, col.full_rels,
                                                      active_idx, nactive,
                                                      hist + (size_t)r * hist_words, NULL, 0)) {
                            found = true;
                            break;
                        }
                    }
                }
                free(is_pivot);
                free(hist);
                free(mat);
            }
        }

        free(col_remap);
        free(active_idx);
        free(col_wt);
        free(row_alive);

        double t_la_end = hpcsf_now_sec();
        if (stats_out) stats_out->linalg_sec = t_la_end - t_la;
        if (params && params->verbose) {
            printf("[SIQS] GF(2) linear algebra + sqrt done in %.3fs (found=%s)\n",
                   t_la_end - t_la, found ? "yes" : "no");
        }
    }

    for (uint32_t i = 0; i < col.num_full; i++) {
        free(col.full_rels[i].pairs);
        free(col.full_rels[i].lps);
    }
    free(col.full_rels);
    _hpcsf_lpg_free(&col.lp_graph);
    free(col.acc_exp);
    free(col.acc_stamp);
    free(col.acc_used);
    free(col.acc_out);
    DeleteCriticalSection(&col.lock);
    free(ctx.fb);
    return found;
}
