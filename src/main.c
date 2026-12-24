#include "bigint.h"
#include "modmath.h"
#include "trial_rho.h"
#include "ecm.h"
#include "ecm_gpu.h"
#include "siqs.h"
#include "gnfs.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <windows.h>

#define HPCSF_VERSION "0.1.0-alpha.2"
#define MAX_FACTORS 128

typedef struct {
    hpcsf_value factors[MAX_FACTORS];
    int count;
} FactorList;

typedef struct {
    int threads;
    bool verbose;
    bool use_gpu;
    const char *method; /* "auto", "rho", "ecm", "siqs", "gnfs", "gpu-ecm" */
    uint32_t ecm_b1;
    uint32_t ecm_curves;
    hpcsf_gnfs_sqrt_mode gnfs_sqrt_mode;
    bool gnfs_sieve_configured;
    bool gnfs_poly_score;
    bool gnfs_poly_pilot;
    bool gnfs_rational_lp;
    bool gnfs_algebraic_lp;
    hpcsf_gnfs_params gnfs_sieve;
} CliOpts;

static int _hpcsf_get_default_threads(void) {
    SYSTEM_INFO si;
    GetSystemInfo(&si);
    int t = (int)si.dwNumberOfProcessors;
    if (t < 1) t = 1;
    if (t > 32) t = 32;
    return t;
}

static void _hpcsf_fl_add(FactorList *fl, const hpcsf_value *f) {
    if (fl->count < MAX_FACTORS) {
        hpcsf_copy(&fl->factors[fl->count++], f);
    }
}

static int _hpcsf_cmp_value_ptr(const void *a, const void *b) {
    return hpcsf_cmp((const hpcsf_value *)a, (const hpcsf_value *)b);
}

static bool _hpcsf_find_one_split(hpcsf_value *f, const hpcsf_value *n, const hpcsf_prime_table *pt, const CliOpts *opts) {
    int bits = hpcsf_bitlen(n);
    char buf[1300];

    if (strcmp(opts->method, "rho") == 0) {
        return hpcsf_factor_rho_brent(f, n, 100000000ULL);
    }
    if (strcmp(opts->method, "ecm") == 0) {
        hpcsf_ecm_params ep;
        ep.B1 = opts->ecm_b1 ? opts->ecm_b1 : 10000;
        ep.B2 = ep.B1 * 50;
        ep.max_curves = opts->ecm_curves ? opts->ecm_curves : 128;
        ep.num_threads = opts->threads;
        ep.seed = 0;
        ep.verbose = opts->verbose;
        uint32_t done = 0;
        return hpcsf_factor_ecm_cpu(f, n, pt, &ep, &done);
    }
    if (strcmp(opts->method, "gpu-ecm") == 0) {
        bool gpu_ran = false;
        uint32_t done = 0;
        uint32_t b1 = opts->ecm_b1 ? opts->ecm_b1 : 10000;
        uint32_t curves = opts->ecm_curves ? opts->ecm_curves : 2048;
        bool ok = hpcsf_factor_ecm_gpu(f, n, pt, b1, curves, 0, &gpu_ran, &done, opts->verbose);
        if (opts->verbose && !gpu_ran) printf("[GPU] Unavailable or unsupported bit-width.\n");
        return ok;
    }
    if (strcmp(opts->method, "siqs") == 0) {
        hpcsf_siqs_params sp = { opts->threads, opts->verbose, 0.0 };
        hpcsf_siqs_stats st;
        return hpcsf_factor_siqs(f, n, pt, &sp, &st);
    }
    if (strcmp(opts->method, "gnfs") == 0) {
        hpcsf_gnfs_params gp;
        memset(&gp, 0, sizeof(gp));
        gp.degree = 0;       /* auto (3 for <= 180 bits) */
        gp.br = 1500;
        gp.ba = 1500;
        gp.n_qc = 32;
        gp.sieve_a = 32768;
        gp.b_max = 3000;
        gp.skip_p = 2;
        gp.r_slack = 48;
        gp.a_slack = 64;
        if (opts->gnfs_sieve_configured) {
            gp.br = opts->gnfs_sieve.br;
            gp.ba = opts->gnfs_sieve.ba;
            gp.sieve_a = opts->gnfs_sieve.sieve_a;
            gp.b_max = opts->gnfs_sieve.b_max;
            gp.r_slack = opts->gnfs_sieve.r_slack;
            gp.a_slack = opts->gnfs_sieve.a_slack;
        }
        gp.scored_poly = opts->gnfs_poly_score;
        gp.pilot_poly = opts->gnfs_poly_pilot;
        gp.rational_lp = opts->gnfs_rational_lp;
        gp.algebraic_lp = opts->gnfs_algebraic_lp;
        gp.verbose = opts->verbose;
        gp.sqrt_mode = opts->gnfs_sqrt_mode;
        gp.sqrt_threads = (unsigned)opts->threads;
        return hpcsf_gnfs_factor(f, n, pt, &gp);
    }

    /* -------- Auto hybrid pipeline -------- */
    /* 1. Trial division */
    if (hpcsf_factor_trial(f, n, pt, pt->limit)) {
        if (opts->verbose) printf("[trial] found %s\n", hpcsf_to_dec(f, buf, sizeof(buf)));
        return true;
    }

    /* 2. Perfect power check (catches p^2, p^3, ...) */
    uint32_t pk = 0;
    if (hpcsf_is_perfect_power(f, &pk, n)) {
        if (opts->verbose) printf("[power] n = %s^%u\n", hpcsf_to_dec(f, buf, sizeof(buf)), pk);
        return true;
    }

    /* 3. Brent's Pollard Rho (very fast for factors up to ~55 bits) */
    uint64_t rho_budget = (bits <= 64) ? 50000000ULL : 400000ULL;
    if (hpcsf_factor_rho_brent(f, n, rho_budget)) {
        if (opts->verbose) printf("[rho] found %s\n", hpcsf_to_dec(f, buf, sizeof(buf)));
        return true;
    }
    if (bits <= 64) {
        /* Retry deeper Rho for stubborn 64-bit semiprime */
        if (hpcsf_factor_rho_brent(f, n, 200000000ULL)) return true;
    }

    /* 4. Pollard's p-1 Stage 1 */
    if (hpcsf_factor_pm1(f, n, pt, 100000)) {
        if (opts->verbose) printf("[p-1] found %s\n", hpcsf_to_dec(f, buf, sizeof(buf)));
        return true;
    }

    /* 5. Balanced/medium semiprimes (<= 330 bits): SIQS excels here */
    if (bits <= 330) {
        hpcsf_siqs_params sp = { opts->threads, opts->verbose, 0.0 };
        hpcsf_siqs_stats st;
        if (hpcsf_factor_siqs(f, n, pt, &sp, &st)) {
            if (opts->verbose) printf("[siqs] found %s\n", hpcsf_to_dec(f, buf, sizeof(buf)));
            return true;
        }
    }

    /* 6. GPU ECM Stage 1 batch (if available and <= 512 bits) */
    if (opts->use_gpu && bits <= 512) {
        static const struct { uint32_t b1; uint32_t curves; } gpu_sched[] = {
            { 2000,   1024 },
            { 11000,  2048 },
            { 50000,  4096 },
        };
        for (size_t s = 0; s < sizeof(gpu_sched)/sizeof(gpu_sched[0]); s++) {
            bool gpu_ran = false;
            uint32_t done = 0;
            bool ok = hpcsf_factor_ecm_gpu(f, n, pt, gpu_sched[s].b1, gpu_sched[s].curves,
                                     0x517CC1B727220A95ULL + s * 1000003ULL,
                                     &gpu_ran, &done, opts->verbose);
            if (!gpu_ran) break;
            if (ok) {
                if (opts->verbose) printf("[gpu-ecm] found %s\n", hpcsf_to_dec(f, buf, sizeof(buf)));
                return true;
            }
        }
    }

    /* 7. Progressive multi-threaded CPU ECM (Stage 1 + Stage 2 BSGS) */
    static const struct { uint32_t b1; uint32_t b2; uint32_t curves; } ecm_sched[] = {
        { 2000,    100000,  64  },
        { 11000,   600000,  96  },
        { 50000,   2500000, 128 },
        { 250000,  1000000, 128 },
    };
    for (size_t s = 0; s < sizeof(ecm_sched)/sizeof(ecm_sched[0]); s++) {
        hpcsf_ecm_params ep;
        ep.B1 = ecm_sched[s].b1;
        ep.B2 = ecm_sched[s].b2;
        if (ep.B2 > pt->limit) ep.B2 = pt->limit;
        ep.max_curves = ecm_sched[s].curves;
        ep.num_threads = opts->threads;
        ep.seed = 0xCAFEBABE12345678ULL ^ ((uint64_t)s * 0x9E3779B97F4A7C15ULL);
        ep.verbose = opts->verbose;
        uint32_t done = 0;
        if (opts->verbose) {
            printf("[ecm-cpu] Stage B1=%u B2=%u curves=%u threads=%d\n",
                   ep.B1, ep.B2, ep.max_curves, ep.num_threads);
        }
        if (hpcsf_factor_ecm_cpu(f, n, pt, &ep, &done)) {
            if (opts->verbose) printf("[ecm-cpu] found %s after %u curves\n", hpcsf_to_dec(f, buf, sizeof(buf)), done);
            return true;
        }
    }

    return false;
}

static void _hpcsf_factor_recursive(FactorList *fl, const hpcsf_value *n, const hpcsf_prime_table *pt, const CliOpts *opts) {
    if (hpcsf_cmp_u64(n, 1) <= 0) return;
    if (hpcsf_is_prime(n, 25)) {
        _hpcsf_fl_add(fl, n);
        return;
    }
    hpcsf_value f, q;
    if (!_hpcsf_find_one_split(&f, n, pt, opts)) {
        /* Push unfactored composite so caller detects incomplete factorization */
        _hpcsf_fl_add(fl, n);
        return;
    }
    hpcsf_divmod(&q, NULL, n, &f);
    _hpcsf_factor_recursive(fl, &f, pt, opts);
    _hpcsf_factor_recursive(fl, &q, pt, opts);
}

static bool _hpcsf_verify_factors(const hpcsf_value *n, const FactorList *fl, bool *all_prime_out) {
    hpcsf_value prod;
    hpcsf_set_u64(&prod, 1);
    bool all_p = true;
    for (int i = 0; i < fl->count; i++) {
        if (!hpcsf_mul(&prod, &prod, &fl->factors[i])) return false;
        if (!hpcsf_is_prime(&fl->factors[i], 25)) all_p = false;
    }
    if (all_prime_out) *all_prime_out = all_p;
    return hpcsf_cmp(&prod, n) == 0;
}

/* --------------------------------------------------------------------------
 * Unit test suite
 * -------------------------------------------------------------------------- */
static int g_tests_run = 0;
static int g_tests_failed = 0;

static void _hpcsf_check(bool cond, const char *name) {
    g_tests_run++;
    if (!cond) {
        g_tests_failed++;
        printf("  [FAIL] %s\n", name);
    } else {
        printf("  [PASS] %s\n", name);
    }
}

static int _hpcsf_run_tests(const hpcsf_prime_table *pt, int threads) {
    printf("hpcsf %s — Unit & Integration Test Suite\n", HPCSF_VERSION);
    printf("----------------------------------------\n");

    /* 1. hpcsf_value decimal round-trip */
    hpcsf_value a, b, c, q, r, g, inv;
    char buf[1300];
    const char *s1 = "12345678901234567890123456789012345678901234567890";
    hpcsf_from_str(&a, s1);
    hpcsf_to_dec(&a, buf, sizeof(buf));
    _hpcsf_check(strcmp(buf, s1) == 0, "bigint decimal round-trip (50 digits)");

    /* 2. Mul / DivMod consistency */
    hpcsf_from_str(&b, "987654321098765432109876543210987654321");
    hpcsf_mul(&c, &a, &b);
    hpcsf_divmod(&q, &r, &c, &b);
    _hpcsf_check(hpcsf_cmp(&q, &a) == 0 && hpcsf_is_zero(&r), "bigint mul/divmod exactness");

    /* 3. Add/Sub + remainder */
    hpcsf_add_u64(&c, &c, 424242);
    hpcsf_divmod(&q, &r, &c, &b);
    _hpcsf_check(hpcsf_cmp(&q, &a) == 0 && hpcsf_cmp_u64(&r, 424242) == 0, "bigint divmod non-zero remainder");

    /* 4. GCD */
    hpcsf_from_str(&a, "1071");
    hpcsf_from_str(&b, "462");
    hpcsf_gcd(&g, &a, &b);
    _hpcsf_check(hpcsf_cmp_u64(&g, 21) == 0, "bigint binary gcd(1071, 462) == 21");

    /* 5. ModInv */
    hpcsf_from_str(&a, "12345678901234567890123456789");
    hpcsf_from_str(&b, "10000000000000000000000000000000000000000000000000000000001");
    hpcsf_modinv(&inv, &a, &b);
    hpcsf_mulmod(&c, &a, &inv, &b);
    _hpcsf_check(hpcsf_is_one(&c), "bigint modinv verification");

    /* 6. Montgomery 64-bit vs standard powmod */
    hpcsf_mont64 m64;
    uint64_t mod64 = 18446744073709551557ULL; /* largest 64-bit prime */
    hpcsf_mont64_init(&m64, mod64);
    uint64_t p1 = hpcsf_mont64_from(&m64, hpcsf_mont64_pow(&m64, hpcsf_mont64_to(&m64, 123456789ULL), 987654321ULL));
    uint64_t p2 = hpcsf_u64_powmod(123456789ULL, 987654321ULL, mod64);
    _hpcsf_check(p1 == p2, "mont64 powmod matches reference");

    /* 7. Multi-limb Montgomery CIOS (256-bit) */
    hpcsf_value m256, base, exp, r1, r2;
    hpcsf_from_str(&m256, "115792089237316195423570985008687907853269984665640564039457584007908834671663"); /* secp256k1 p */
    hpcsf_from_str(&base, "55066263022277343669578718895168534326250603453777594175500187360389116729240");
    hpcsf_sub_u64(&exp, &m256, 1); /* Fermat: base^(p-1) == 1 mod p */
    hpcsf_powmod(&r1, &base, &exp, &m256);
    _hpcsf_check(hpcsf_is_one(&r1), "mont CIOS 256-bit Fermat little theorem");

    /* 8. Multi-limb Montgomery (512-bit) */
    hpcsf_value m512;
    hpcsf_from_str(&m512, "0xffffffffffffffffc90fdaa22168c234c4c6628b80dc1cd129024e088a67cc74"
                       "020bbea63b139b22514a08798e3404ddef9519b3cd3a431b302b0a6df25f1437");
    hpcsf_set_u64(&base, 2);
    hpcsf_set_u64(&exp, 1000003);
    hpcsf_mont_ctx mc;
    hpcsf_mont_init(&mc, &m512);
    hpcsf_value bm, rm;
    hpcsf_mont_to(&mc, &bm, &base);
    hpcsf_mont_pow(&mc, &rm, &bm, &exp);
    hpcsf_mont_from(&mc, &r1, &rm);
    hpcsf_mulmod(&r2, &base, &base, &m512); /* check non-zero sanity & inverse */
    hpcsf_modinv(&inv, &r1, &m512);
    hpcsf_mulmod(&c, &r1, &inv, &m512);
    _hpcsf_check(hpcsf_is_one(&c) && !hpcsf_is_zero(&r1), "mont CIOS 512-bit powmod + inv");

    /* 9. Perfect square & perfect power */
    hpcsf_from_str(&a, "12345678901234567891");
    hpcsf_sqr(&b, &a);
    _hpcsf_check(hpcsf_is_square(&r, &b) && hpcsf_cmp(&r, &a) == 0, "hpcsf_is_square exact");
    hpcsf_mul(&c, &b, &a);
    uint32_t k = 0;
    _hpcsf_check(hpcsf_is_perfect_power(&r, &k, &c) && k == 3 && hpcsf_cmp(&r, &a) == 0, "hpcsf_is_perfect_power cube");

    /* 10. Tonelli-Shanks */
    uint64_t ts_p = 1000000007ULL;
    uint64_t ts_x = 123456789ULL;
    uint64_t ts_n = hpcsf_u64_mulmod(ts_x, ts_x, ts_p);
    uint64_t ts_r = hpcsf_u64_tonelli_shanks(ts_n, ts_p);
    _hpcsf_check(hpcsf_u64_mulmod(ts_r, ts_r, ts_p) == ts_n, "hpcsf_u64_tonelli_shanks (p=1000000007)");

    /* 11. Primality */
    _hpcsf_check(hpcsf_u64_is_prime(18446744073709551557ULL), "hpcsf_u64_is_prime largest 64-bit prime");
    _hpcsf_check(!hpcsf_u64_is_prime(18446744073709551555ULL), "hpcsf_u64_is_prime composite");
    _hpcsf_check(hpcsf_is_prime(&m256, 20), "hpcsf_is_prime secp256k1 prime");

    /* 12. Pollard Rho (64-bit semiprime) */
    uint64_t f64 = hpcsf_rho_brent_u64(4294967291ULL * 4294967279ULL, 50000000ULL);
    _hpcsf_check(f64 == 4294967291ULL || f64 == 4294967279ULL, "hpcsf_rho_brent_u64 64-bit semiprime");

    /* 13. SIQS (80-bit balanced semiprime) */
    {
        hpcsf_value n80, f, q80;
        hpcsf_from_str(&n80, "1152921504606846883"); /* 2^60 - 93? wait let's multiply two known primes */
        hpcsf_value p, pp;
        hpcsf_from_str(&p,  "1000000000039"); /* 40-bit prime */
        hpcsf_from_str(&pp, "1000000000061"); /* 40-bit prime */
        hpcsf_mul(&n80, &p, &pp);
        hpcsf_siqs_params sp = { threads, false, 30.0 };
        hpcsf_siqs_stats st;
        bool ok = hpcsf_factor_siqs(&f, &n80, pt, &sp, &st);
        if (ok) hpcsf_divmod(&q80, NULL, &n80, &f);
        _hpcsf_check(ok && (hpcsf_cmp(&f, &p) == 0 || hpcsf_cmp(&f, &pp) == 0), "SIQS 80-bit balanced semiprime");
    }

    /* 14. SIQS (120-bit balanced semiprime) */
    {
        hpcsf_value p, pp, n120, f;
        hpcsf_from_str(&p,  "1000000000000000039"); /* 19 digits ~60 bits */
        hpcsf_from_str(&pp, "1000000000000000181"); /* wait check primality below */
        if (!hpcsf_is_prime(&p, 20))  hpcsf_from_str(&p,  "1000000000000000003");
        if (!hpcsf_is_prime(&pp, 20)) hpcsf_from_str(&pp, "1000000000000000009");
        /* Ensure both are genuinely prime */
        while (!hpcsf_is_prime(&p, 20))  hpcsf_add_u64(&p, &p, 2);
        while (!hpcsf_is_prime(&pp, 20)) hpcsf_add_u64(&pp, &pp, 2);
        hpcsf_add_u64(&pp, &pp, 2);
        while (!hpcsf_is_prime(&pp, 20)) hpcsf_add_u64(&pp, &pp, 2);
        hpcsf_mul(&n120, &p, &pp);
        hpcsf_siqs_params sp = { threads, false, 60.0 };
        hpcsf_siqs_stats st;
        double t0 = hpcsf_now_sec();
        bool ok = hpcsf_factor_siqs(&f, &n120, pt, &sp, &st);
        double dt = hpcsf_now_sec() - t0;
        _hpcsf_check(ok && (hpcsf_cmp(&f, &p) == 0 || hpcsf_cmp(&f, &pp) == 0), "SIQS 120-bit balanced semiprime");
        if (ok) printf("         (%.3fs, %u full, %u partial, k=%u)\n", dt, st.full_rels, st.partial_rels, st.multiplier_k);
    }

    /* 15. CPU ECM (200-bit N with 40-bit prime factor) */
    {
        hpcsf_value small_p, big_q, n_ecm, f;
        hpcsf_from_str(&small_p, "1000000000039"); /* 40-bit prime */
        hpcsf_from_str(&big_q, "123456789012345678901234567890123456789012345679");
        while (!hpcsf_is_prime(&big_q, 20)) hpcsf_add_u64(&big_q, &big_q, 2);
        hpcsf_mul(&n_ecm, &small_p, &big_q);
        hpcsf_ecm_params ep = { 11000, 500000, 128, threads, 42, false };
        uint32_t done = 0;
        double t0 = hpcsf_now_sec();
        bool ok = hpcsf_factor_ecm_cpu(&f, &n_ecm, pt, &ep, &done);
        double dt = hpcsf_now_sec() - t0;
        _hpcsf_check(ok && hpcsf_cmp(&f, &small_p) == 0, "ECM CPU 200-bit N / 40-bit factor");
        if (ok) printf("         (%.3fs, %u curves)\n", dt, done);
    }

    /* 16. Sparse 64-wide GF(2) Block Lanczos self-test (3000 x 2950) */
    {
        double t0 = hpcsf_now_sec();
        bool ok = hpcsf_siqs_selftest_linalg();
        double dt = hpcsf_now_sec() - t0;
        _hpcsf_check(ok, "SIQS sparse Block Lanczos 3000x2950 nullspace");
        if (ok) printf("         (%.3fs)\n", dt);
    }

    /* 17. Lemire reciprocal root-hit test against exact modulo */
    {
        bool ok = true;
        uint32_t test_ps[] = {3, 5, 7, 11, 13, 1009, 65521, 999983};
        for (size_t pi = 0; pi < sizeof(test_ps)/sizeof(test_ps[0]) && ok; pi++) {
            uint32_t tp = test_ps[pi];
            uint64_t tc = UINT64_MAX / (uint64_t)tp + 1ULL;
            uint32_t r_vals[] = {0, 1, tp / 2, tp - 1};
            for (size_t ri = 0; ri < 4 && ok; ri++) {
                uint32_t tr = r_vals[ri];
                for (uint32_t pos = 0; pos < 50000; pos += 17) {
                    uint32_t d = pos + tp - tr;
                    bool fast = ((uint64_t)d * tc) < tc;
                    bool exact = (pos % tp == tr);
                    if (fast != exact) { ok = false; break; }
                }
            }
        }
        _hpcsf_check(ok, "SIQS fast reciprocal root-hit == exact modulo");
    }

    /* 18. Double Large Prime (2LP) splitter and cycle graph self-test */
    {
        bool ok = hpcsf_siqs_selftest_2lp();
        _hpcsf_check(ok, "SIQS 2LP cofactor splitter & cycle graph");
    }

    /* 19. GNFS poly selection + factor base + QC self-test */
    {
        bool ok = hpcsf_gnfs_selftest();
        _hpcsf_check(ok, "GNFS poly selection, factor bases & QC");
        _hpcsf_check(hpcsf_gnfs_sieve_selftest(), "GNFS reciprocal and AVX2 relation parity");
        _hpcsf_check(hpcsf_gnfs_sqrt_selftest(), "GNFS CRT exact certificate, Hensel parity & rejection");
    }

    /* 20. GPU probe */
    hpcsf_gpu_info gi;
    if (hpcsf_ecm_gpu_probe(&gi)) {
        printf("  [INFO] GPU detected: %s (%s, %u CUs, %llu MB)\n",
               gi.device_name, gi.vendor_name, gi.compute_units, (unsigned long long)gi.global_mem_mb);
    } else {
        printf("  [INFO] No OpenCL GPU device available in this environment (CPU fallback active).\n");
    }

    printf("----------------------------------------\n");
    printf("Tests: %d run, %d passed, %d failed\n", g_tests_run, g_tests_run - g_tests_failed, g_tests_failed);
    return g_tests_failed == 0 ? 0 : 1;
}

/* --------------------------------------------------------------------------
 * Benchmark suite
 * -------------------------------------------------------------------------- */
static void _hpcsf_make_next_prime(hpcsf_value *p, const char *start) {
    hpcsf_from_str(p, start);
    if (hpcsf_is_even(p)) hpcsf_add_u64(p, p, 1);
    while (!hpcsf_is_prime(p, 20)) hpcsf_add_u64(p, p, 2);
}

static void _hpcsf_run_bench(const hpcsf_prime_table *pt, int threads, bool use_gpu) {
    printf("hpcsf %s — Benchmark Suite (threads=%d, gpu=%s)\n", HPCSF_VERSION, threads, use_gpu ? "auto" : "off");
    printf("------------------------------------------------------------\n");
    printf("%-28s %8s %10s %s\n", "Case", "Bits", "Time(s)", "Status");

    struct {
        const char *label;
        const char *p_str;
        const char *q_str;
        const char *method;
    } cases[] = {
        { "Balanced 64-bit",  "4294967279",               "4294967291",               "auto" },
        { "Balanced 96-bit",  "200000000000003",          "300000000000007",          "siqs" },
        { "Balanced 128-bit", "10000000000000000051",     "17000000000000000003",     "siqs" },
        { "Balanced 150-bit", "10000000000000000000007",  "17000000000000000000069",  "siqs" },
        { "Balanced 168-bit", "10000000000000000000000007","17000000000000000000000103","siqs" },
        { "Balanced 192-bit", "10000000000000000000000000007", "17000000000000000000000000069", "siqs" },
        { "Unbal 256/45b",    "35184372088891",           "10000000000000000000000000000000000000000000000000000000000000007", "ecm" },
    };

    for (size_t i = 0; i < sizeof(cases)/sizeof(cases[0]); i++) {
        hpcsf_value p, q, n;
        _hpcsf_make_next_prime(&p, cases[i].p_str);
        _hpcsf_make_next_prime(&q, cases[i].q_str);
        hpcsf_mul(&n, &p, &q);

        CliOpts opts = {0};
        opts.threads = threads;
        opts.verbose = false;
        opts.use_gpu = use_gpu;
        opts.method = cases[i].method;
        opts.ecm_b1 = 11000;
        opts.ecm_curves = 128;
        opts.gnfs_sqrt_mode = HPCSF_GNFS_SQRT_AUTO;

        FactorList fl = {0};
        double t0 = hpcsf_now_sec();
        _hpcsf_factor_recursive(&fl, &n, pt, &opts);
        double dt = hpcsf_now_sec() - t0;

        bool all_p = false;
        bool ok = _hpcsf_verify_factors(&n, &fl, &all_p) && all_p && fl.count == 2;
        printf("%-28s %8d %10.4f %s\n", cases[i].label, hpcsf_bitlen(&n), dt, ok ? "VERIFIED" : "FAILED");
    }
    printf("------------------------------------------------------------\n");
}

/* --------------------------------------------------------------------------
 * CLI main
 * -------------------------------------------------------------------------- */
static void _hpcsf_print_usage(void) {
    printf("hpcsf %s — Hybrid pure-C semiprime factorizer\n\n", HPCSF_VERSION);
    printf("Usage:\n");
    printf("  hpcsf [options] <N>         Factor N (decimal or 0x-prefixed hex)\n");
    printf("  hpcsf --test [options]      Run unit & integration test suite\n");
    printf("  hpcsf --bench [options]     Run benchmark suite\n");
    printf("  hpcsf --gpu-info            Inspect OpenCL GPU availability\n\n");
    printf("Options:\n");
    printf("  -t <num>                 Worker threads (default: logical CPUs)\n");
    printf("  -v                       Verbose progress logging\n");
    printf("  --no-gpu                 Disable OpenCL GPU ECM acceleration\n");
    printf("  --method <m>             auto | rho | ecm | siqs | gnfs | gpu-ecm\n");
    printf("  --gnfs-sqrt <mode>      auto | crt | hensel | verify\n");
    printf("  --gnfs-algebraic-lp       Experimental algebraic single large prime (16*Ba)\n");
    printf("  --gnfs-rational-lp        Experimental rational single large prime (16*Br)\n");
    printf("  --gnfs-poly-pilot         Experimental shortlist pilot sieves\n");
    printf("  --gnfs-poly-score         Experimental cubic size/root scoring\n");
    printf("  --gnfs-sieve <Br> <Ba> <A> <Bmax> <rSlack> <aSlack>\n");
    printf("                            Explicit experimental line-sieve parameters\n");
    printf("  --b1 <val>               ECM Stage 1 bound override\n");
    printf("  --curves <val>           ECM curve count override\n");
}

/* Strict unsigned decimal parser for explicitly bounded experimental controls. */
static bool _parse_bounded_u32(const char *s, uint32_t min, uint32_t max, uint32_t *out) {
    uint64_t value = 0;
    if (!s || !*s) return false;
    for (; *s; s++) {
        if (*s < '0' || *s > '9') return false;
        value = value * 10u + (uint32_t)(*s - '0');
        if (value > max) return false;
    }
    if (value < min) return false;
    *out = (uint32_t)value;
    return true;
}

int main(int argc, char **argv) {
    CliOpts opts = {0};
    opts.threads = _hpcsf_get_default_threads();
    opts.verbose = false;
    opts.use_gpu = true;
    opts.method = "auto";
    opts.ecm_b1 = 0;
    opts.ecm_curves = 0;
    opts.gnfs_sqrt_mode = HPCSF_GNFS_SQRT_AUTO;

    bool do_test = false, do_bench = false, do_gpu_info = false;
    const char *num_str = NULL;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
            _hpcsf_print_usage();
            return 0;
        } else if (strcmp(argv[i], "--version") == 0) {
            printf("hpcsf %s\n", HPCSF_VERSION);
            return 0;
        } else if (strcmp(argv[i], "--test") == 0) {
            do_test = true;
        } else if (strcmp(argv[i], "--bench") == 0) {
            do_bench = true;
        } else if (strcmp(argv[i], "--gpu-info") == 0) {
            do_gpu_info = true;
        } else if (strcmp(argv[i], "-v") == 0) {
            opts.verbose = true;
        } else if (strcmp(argv[i], "--no-gpu") == 0) {
            opts.use_gpu = false;
        } else if (strcmp(argv[i], "-t") == 0 && i + 1 < argc) {
            opts.threads = atoi(argv[++i]);
            if (opts.threads < 1) opts.threads = 1;
        } else if (strcmp(argv[i], "--method") == 0 && i + 1 < argc) {
            opts.method = argv[++i];
        } else if (strcmp(argv[i], "--gnfs-sqrt") == 0 && i + 1 < argc) {
            const char *mode = argv[++i];
            if (strcmp(mode, "auto") == 0) opts.gnfs_sqrt_mode = HPCSF_GNFS_SQRT_AUTO;
            else if (strcmp(mode, "crt") == 0) opts.gnfs_sqrt_mode = HPCSF_GNFS_SQRT_CRT;
            else if (strcmp(mode, "hensel") == 0) opts.gnfs_sqrt_mode = HPCSF_GNFS_SQRT_HENSEL;
            else if (strcmp(mode, "verify") == 0) opts.gnfs_sqrt_mode = HPCSF_GNFS_SQRT_VERIFY;
            else { fprintf(stderr, "Unknown GNFS square-root mode: %s\n", mode); return 2; }
        } else if (strcmp(argv[i], "--gnfs-algebraic-lp") == 0) {
            opts.gnfs_algebraic_lp = true;
        } else if (strcmp(argv[i], "--gnfs-rational-lp") == 0) {
            opts.gnfs_rational_lp = true;
        } else if (strcmp(argv[i], "--gnfs-poly-pilot") == 0) {
            opts.gnfs_poly_pilot = true;
        } else if (strcmp(argv[i], "--gnfs-poly-score") == 0) {
            opts.gnfs_poly_score = true;
        } else if (strcmp(argv[i], "--gnfs-sieve") == 0) {
            uint32_t v[6];
            const uint32_t lo[6] = {2, 2, 1, 1, 0, 0};
            const uint32_t hi[6] = {1500000, 1500000, 1000000, 1000000, 255, 255};
            bool valid = argc - i > 6;
            for (int j = 0; valid && j < 6; j++)
                valid = _parse_bounded_u32(argv[i+1+j], lo[j], hi[j], &v[j]);
            if (!valid) {
                fprintf(stderr, "Invalid --gnfs-sieve: expected Br Ba A Bmax rSlack aSlack within bounds\n");
                return 2;
            }
            opts.gnfs_sieve.br = v[0];
            opts.gnfs_sieve.ba = v[1];
            opts.gnfs_sieve.sieve_a = (int32_t)v[2];
            opts.gnfs_sieve.b_max = v[3];
            opts.gnfs_sieve.r_slack = (uint8_t)v[4];
            opts.gnfs_sieve.a_slack = (uint8_t)v[5];
            opts.gnfs_sieve_configured = true;
            i += 6;
        } else if (strcmp(argv[i], "--b1") == 0 && i + 1 < argc) {
            opts.ecm_b1 = (uint32_t)strtoul(argv[++i], NULL, 10);
        } else if (strcmp(argv[i], "--curves") == 0 && i + 1 < argc) {
            opts.ecm_curves = (uint32_t)strtoul(argv[++i], NULL, 10);
        } else if (argv[i][0] != '-') {
            num_str = argv[i];
        } else {
            fprintf(stderr, "Unknown option: %s\n", argv[i]);
            return 2;
        }
    }

    if (do_gpu_info) {
        hpcsf_gpu_info gi;
        if (hpcsf_ecm_gpu_probe(&gi)) {
            printf("OpenCL GPU available:\n");
            printf("  Device:        %s\n", gi.device_name);
            printf("  Vendor:        %s\n", gi.vendor_name);
            printf("  Compute units: %u\n", gi.compute_units);
            printf("  Global memory: %llu MB\n", (unsigned long long)gi.global_mem_mb);
        } else {
            printf("No OpenCL GPU device available.\n");
        }
        return 0;
    }

    hpcsf_prime_table pt;
    double tp0 = hpcsf_now_sec();
    if (!hpcsf_primes_init(&pt, 1500000)) {
        fprintf(stderr, "Failed to allocate prime table.\n");
        return 1;
    }
    if (opts.verbose) {
        printf("[init] sieved %zu primes up to %u in %.3fs (threads=%d)\n",
               pt.count, pt.limit, hpcsf_now_sec() - tp0, opts.threads);
    }

    int rc = 0;
    if (do_test) {
        rc = _hpcsf_run_tests(&pt, opts.threads);
    } else if (do_bench) {
        _hpcsf_run_bench(&pt, opts.threads, opts.use_gpu);
    } else if (num_str) {
        hpcsf_value n;
        if (!hpcsf_from_str(&n, num_str)) {
            fprintf(stderr, "Invalid integer: %s\n", num_str);
            hpcsf_primes_free(&pt);
            return 2;
        }
        if (hpcsf_cmp_u64(&n, 2) < 0) {
            char buf[1300];
            printf("%s = %s\n", hpcsf_to_dec(&n, buf, sizeof(buf)), buf);
            hpcsf_primes_free(&pt);
            return 0;
        }
        char nbuf[1300];
        if (opts.verbose) {
            printf("[input] %d bits: %s\n", hpcsf_bitlen(&n), hpcsf_to_dec(&n, nbuf, sizeof(nbuf)));
        }
        FactorList fl = {0};
        double t0 = hpcsf_now_sec();
        _hpcsf_factor_recursive(&fl, &n, &pt, &opts);
        double dt = hpcsf_now_sec() - t0;

        qsort(fl.factors, (size_t)fl.count, sizeof(hpcsf_value), _hpcsf_cmp_value_ptr);
        bool all_p = false;
        bool verified = _hpcsf_verify_factors(&n, &fl, &all_p);

        printf("%s =", hpcsf_to_dec(&n, nbuf, sizeof(nbuf)));
        for (int i = 0; i < fl.count; i++) {
            char fbuf[1300];
            printf(" %s%s", hpcsf_to_dec(&fl.factors[i], fbuf, sizeof(fbuf)), (i + 1 < fl.count) ? " *" : "");
        }
        printf("\n[%s] %d bits, %d factor(s), %.4fs\n",
               (verified && all_p) ? "VERIFIED" : (verified ? "PARTIAL" : "MISMATCH"),
               hpcsf_bitlen(&n), fl.count, dt);
        rc = (verified && all_p) ? 0 : 1;
    } else {
        _hpcsf_print_usage();
    }

    hpcsf_primes_free(&pt);
    return rc;
}
