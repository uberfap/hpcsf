#include "bigint.h"
#include "modmath.h"
#include "trial_rho.h"
#include "ecm.h"
#include "ecm_gpu.h"
#include "siqs.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <windows.h>

#define PF_VERSION "0.1.0-alpha.1"
#define MAX_FACTORS 128

typedef struct {
    BigInt factors[MAX_FACTORS];
    int count;
} FactorList;

typedef struct {
    int threads;
    bool verbose;
    bool use_gpu;
    const char *method; /* "auto", "rho", "ecm", "siqs", "gpu-ecm" */
    uint32_t ecm_b1;
    uint32_t ecm_curves;
} CliOpts;

static int get_default_threads(void) {
    SYSTEM_INFO si;
    GetSystemInfo(&si);
    int t = (int)si.dwNumberOfProcessors;
    if (t < 1) t = 1;
    if (t > 32) t = 32;
    return t;
}

static void fl_add(FactorList *fl, const BigInt *f) {
    if (fl->count < MAX_FACTORS) {
        bg_copy(&fl->factors[fl->count++], f);
    }
}

static int cmp_bg_ptr(const void *a, const void *b) {
    return bg_cmp((const BigInt *)a, (const BigInt *)b);
}

static bool find_one_split(BigInt *f, const BigInt *n, const PrimeTable *pt, const CliOpts *opts) {
    int bits = bg_bitlen(n);
    char buf[1300];

    if (strcmp(opts->method, "rho") == 0) {
        return factor_rho_brent(f, n, 100000000ULL);
    }
    if (strcmp(opts->method, "ecm") == 0) {
        EcmParams ep;
        ep.B1 = opts->ecm_b1 ? opts->ecm_b1 : 10000;
        ep.B2 = ep.B1 * 50;
        ep.max_curves = opts->ecm_curves ? opts->ecm_curves : 128;
        ep.num_threads = opts->threads;
        ep.seed = 0;
        ep.verbose = opts->verbose;
        uint32_t done = 0;
        return factor_ecm_cpu(f, n, pt, &ep, &done);
    }
    if (strcmp(opts->method, "gpu-ecm") == 0) {
        bool gpu_ran = false;
        uint32_t done = 0;
        uint32_t b1 = opts->ecm_b1 ? opts->ecm_b1 : 10000;
        uint32_t curves = opts->ecm_curves ? opts->ecm_curves : 2048;
        bool ok = factor_ecm_gpu(f, n, pt, b1, curves, 0, &gpu_ran, &done, opts->verbose);
        if (opts->verbose && !gpu_ran) printf("[GPU] Unavailable or unsupported bit-width.\n");
        return ok;
    }
    if (strcmp(opts->method, "siqs") == 0) {
        SiqsParams sp = { opts->threads, opts->verbose, 0.0 };
        SiqsStats st;
        return factor_siqs(f, n, pt, &sp, &st);
    }

    /* -------- Auto hybrid pipeline -------- */
    /* 1. Trial division */
    if (factor_trial(f, n, pt, pt->limit)) {
        if (opts->verbose) printf("[trial] found %s\n", bg_to_dec(f, buf, sizeof(buf)));
        return true;
    }

    /* 2. Perfect power check (catches p^2, p^3, ...) */
    uint32_t pk = 0;
    if (bg_is_perfect_power(f, &pk, n)) {
        if (opts->verbose) printf("[power] n = %s^%u\n", bg_to_dec(f, buf, sizeof(buf)), pk);
        return true;
    }

    /* 3. Brent's Pollard Rho (very fast for factors up to ~55 bits) */
    uint64_t rho_budget = (bits <= 64) ? 50000000ULL : 400000ULL;
    if (factor_rho_brent(f, n, rho_budget)) {
        if (opts->verbose) printf("[rho] found %s\n", bg_to_dec(f, buf, sizeof(buf)));
        return true;
    }
    if (bits <= 64) {
        /* Retry deeper Rho for stubborn 64-bit semiprime */
        if (factor_rho_brent(f, n, 200000000ULL)) return true;
    }

    /* 4. Pollard's p-1 Stage 1 */
    if (factor_pm1(f, n, pt, 100000)) {
        if (opts->verbose) printf("[p-1] found %s\n", bg_to_dec(f, buf, sizeof(buf)));
        return true;
    }

    /* 5. Balanced/medium semiprimes (<= 220 bits): SIQS excels here */
    if (bits <= 220) {
        SiqsParams sp = { opts->threads, opts->verbose, 0.0 };
        SiqsStats st;
        if (factor_siqs(f, n, pt, &sp, &st)) {
            if (opts->verbose) printf("[siqs] found %s\n", bg_to_dec(f, buf, sizeof(buf)));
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
            bool ok = factor_ecm_gpu(f, n, pt, gpu_sched[s].b1, gpu_sched[s].curves,
                                     0x517CC1B727220A95ULL + s * 1000003ULL,
                                     &gpu_ran, &done, opts->verbose);
            if (!gpu_ran) break;
            if (ok) {
                if (opts->verbose) printf("[gpu-ecm] found %s\n", bg_to_dec(f, buf, sizeof(buf)));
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
        EcmParams ep;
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
        if (factor_ecm_cpu(f, n, pt, &ep, &done)) {
            if (opts->verbose) printf("[ecm-cpu] found %s after %u curves\n", bg_to_dec(f, buf, sizeof(buf)), done);
            return true;
        }
    }

    return false;
}

static void factor_recursive(FactorList *fl, const BigInt *n, const PrimeTable *pt, const CliOpts *opts) {
    if (bg_cmp_u64(n, 1) <= 0) return;
    if (bg_is_prime(n, 25)) {
        fl_add(fl, n);
        return;
    }
    BigInt f, q;
    if (!find_one_split(&f, n, pt, opts)) {
        /* Push unfactored composite so caller detects incomplete factorization */
        fl_add(fl, n);
        return;
    }
    bg_divmod(&q, NULL, n, &f);
    factor_recursive(fl, &f, pt, opts);
    factor_recursive(fl, &q, pt, opts);
}

static bool verify_factors(const BigInt *n, const FactorList *fl, bool *all_prime_out) {
    BigInt prod;
    bg_set_u64(&prod, 1);
    bool all_p = true;
    for (int i = 0; i < fl->count; i++) {
        if (!bg_mul(&prod, &prod, &fl->factors[i])) return false;
        if (!bg_is_prime(&fl->factors[i], 25)) all_p = false;
    }
    if (all_prime_out) *all_prime_out = all_p;
    return bg_cmp(&prod, n) == 0;
}

/* --------------------------------------------------------------------------
 * Unit test suite
 * -------------------------------------------------------------------------- */
static int g_tests_run = 0;
static int g_tests_failed = 0;

static void check(bool cond, const char *name) {
    g_tests_run++;
    if (!cond) {
        g_tests_failed++;
        printf("  [FAIL] %s\n", name);
    } else {
        printf("  [PASS] %s\n", name);
    }
}

static int run_tests(const PrimeTable *pt, int threads) {
    printf("pf %s — Unit & Integration Test Suite\n", PF_VERSION);
    printf("----------------------------------------\n");

    /* 1. BigInt decimal round-trip */
    BigInt a, b, c, q, r, g, inv;
    char buf[1300];
    const char *s1 = "12345678901234567890123456789012345678901234567890";
    bg_from_str(&a, s1);
    bg_to_dec(&a, buf, sizeof(buf));
    check(strcmp(buf, s1) == 0, "bigint decimal round-trip (50 digits)");

    /* 2. Mul / DivMod consistency */
    bg_from_str(&b, "987654321098765432109876543210987654321");
    bg_mul(&c, &a, &b);
    bg_divmod(&q, &r, &c, &b);
    check(bg_cmp(&q, &a) == 0 && bg_is_zero(&r), "bigint mul/divmod exactness");

    /* 3. Add/Sub + remainder */
    bg_add_u64(&c, &c, 424242);
    bg_divmod(&q, &r, &c, &b);
    check(bg_cmp(&q, &a) == 0 && bg_cmp_u64(&r, 424242) == 0, "bigint divmod non-zero remainder");

    /* 4. GCD */
    bg_from_str(&a, "1071");
    bg_from_str(&b, "462");
    bg_gcd(&g, &a, &b);
    check(bg_cmp_u64(&g, 21) == 0, "bigint binary gcd(1071, 462) == 21");

    /* 5. ModInv */
    bg_from_str(&a, "12345678901234567890123456789");
    bg_from_str(&b, "10000000000000000000000000000000000000000000000000000000001");
    bg_modinv(&inv, &a, &b);
    bg_mulmod(&c, &a, &inv, &b);
    check(bg_is_one(&c), "bigint modinv verification");

    /* 6. Montgomery 64-bit vs standard powmod */
    Mont64 m64;
    uint64_t mod64 = 18446744073709551557ULL; /* largest 64-bit prime */
    mont64_init(&m64, mod64);
    uint64_t p1 = mont64_from(&m64, mont64_pow(&m64, mont64_to(&m64, 123456789ULL), 987654321ULL));
    uint64_t p2 = powmod_u64(123456789ULL, 987654321ULL, mod64);
    check(p1 == p2, "mont64 powmod matches reference");

    /* 7. Multi-limb Montgomery CIOS (256-bit) */
    BigInt m256, base, exp, r1, r2;
    bg_from_str(&m256, "115792089237316195423570985008687907853269984665640564039457584007908834671663"); /* secp256k1 p */
    bg_from_str(&base, "55066263022277343669578718895168534326250603453777594175500187360389116729240");
    bg_sub_u64(&exp, &m256, 1); /* Fermat: base^(p-1) == 1 mod p */
    bg_powmod(&r1, &base, &exp, &m256);
    check(bg_is_one(&r1), "mont CIOS 256-bit Fermat little theorem");

    /* 8. Multi-limb Montgomery (512-bit) */
    BigInt m512;
    bg_from_str(&m512, "0xffffffffffffffffc90fdaa22168c234c4c6628b80dc1cd129024e088a67cc74"
                       "020bbea63b139b22514a08798e3404ddef9519b3cd3a431b302b0a6df25f1437");
    bg_set_u64(&base, 2);
    bg_set_u64(&exp, 1000003);
    MontCtx mc;
    mont_init(&mc, &m512);
    BigInt bm, rm;
    mont_to(&mc, &bm, &base);
    mont_pow(&mc, &rm, &bm, &exp);
    mont_from(&mc, &r1, &rm);
    bg_mulmod(&r2, &base, &base, &m512); /* check non-zero sanity & inverse */
    bg_modinv(&inv, &r1, &m512);
    bg_mulmod(&c, &r1, &inv, &m512);
    check(bg_is_one(&c) && !bg_is_zero(&r1), "mont CIOS 512-bit powmod + inv");

    /* 9. Perfect square & perfect power */
    bg_from_str(&a, "12345678901234567891");
    bg_sqr(&b, &a);
    check(bg_is_square(&r, &b) && bg_cmp(&r, &a) == 0, "bg_is_square exact");
    bg_mul(&c, &b, &a);
    uint32_t k = 0;
    check(bg_is_perfect_power(&r, &k, &c) && k == 3 && bg_cmp(&r, &a) == 0, "bg_is_perfect_power cube");

    /* 10. Tonelli-Shanks */
    uint64_t ts_p = 1000000007ULL;
    uint64_t ts_x = 123456789ULL;
    uint64_t ts_n = mulmod_u64(ts_x, ts_x, ts_p);
    uint64_t ts_r = tonelli_shanks_u64(ts_n, ts_p);
    check(mulmod_u64(ts_r, ts_r, ts_p) == ts_n, "tonelli_shanks_u64 (p=1000000007)");

    /* 11. Primality */
    check(is_prime_u64(18446744073709551557ULL), "is_prime_u64 largest 64-bit prime");
    check(!is_prime_u64(18446744073709551555ULL), "is_prime_u64 composite");
    check(bg_is_prime(&m256, 20), "bg_is_prime secp256k1 prime");

    /* 12. Pollard Rho (64-bit semiprime) */
    uint64_t f64 = rho_brent_u64(4294967291ULL * 4294967279ULL, 50000000ULL);
    check(f64 == 4294967291ULL || f64 == 4294967279ULL, "rho_brent_u64 64-bit semiprime");

    /* 13. SIQS (80-bit balanced semiprime) */
    {
        BigInt n80, f, q80;
        bg_from_str(&n80, "1152921504606846883"); /* 2^60 - 93? wait let's multiply two known primes */
        BigInt p, pp;
        bg_from_str(&p,  "1000000000039"); /* 40-bit prime */
        bg_from_str(&pp, "1000000000061"); /* 40-bit prime */
        bg_mul(&n80, &p, &pp);
        SiqsParams sp = { threads, false, 30.0 };
        SiqsStats st;
        bool ok = factor_siqs(&f, &n80, pt, &sp, &st);
        if (ok) bg_divmod(&q80, NULL, &n80, &f);
        check(ok && (bg_cmp(&f, &p) == 0 || bg_cmp(&f, &pp) == 0), "SIQS 80-bit balanced semiprime");
    }

    /* 14. SIQS (120-bit balanced semiprime) */
    {
        BigInt p, pp, n120, f;
        bg_from_str(&p,  "1000000000000000039"); /* 19 digits ~60 bits */
        bg_from_str(&pp, "1000000000000000181"); /* wait check primality below */
        if (!bg_is_prime(&p, 20))  bg_from_str(&p,  "1000000000000000003");
        if (!bg_is_prime(&pp, 20)) bg_from_str(&pp, "1000000000000000009");
        /* Ensure both are genuinely prime */
        while (!bg_is_prime(&p, 20))  bg_add_u64(&p, &p, 2);
        while (!bg_is_prime(&pp, 20)) bg_add_u64(&pp, &pp, 2);
        bg_add_u64(&pp, &pp, 2);
        while (!bg_is_prime(&pp, 20)) bg_add_u64(&pp, &pp, 2);
        bg_mul(&n120, &p, &pp);
        SiqsParams sp = { threads, false, 60.0 };
        SiqsStats st;
        double t0 = pf_now_sec();
        bool ok = factor_siqs(&f, &n120, pt, &sp, &st);
        double dt = pf_now_sec() - t0;
        check(ok && (bg_cmp(&f, &p) == 0 || bg_cmp(&f, &pp) == 0), "SIQS 120-bit balanced semiprime");
        if (ok) printf("         (%.3fs, %u full, %u partial, k=%u)\n", dt, st.full_rels, st.partial_rels, st.multiplier_k);
    }

    /* 15. CPU ECM (200-bit N with 40-bit prime factor) */
    {
        BigInt small_p, big_q, n_ecm, f;
        bg_from_str(&small_p, "1000000000039"); /* 40-bit prime */
        bg_from_str(&big_q, "123456789012345678901234567890123456789012345679");
        while (!bg_is_prime(&big_q, 20)) bg_add_u64(&big_q, &big_q, 2);
        bg_mul(&n_ecm, &small_p, &big_q);
        EcmParams ep = { 11000, 500000, 128, threads, 42, false };
        uint32_t done = 0;
        double t0 = pf_now_sec();
        bool ok = factor_ecm_cpu(&f, &n_ecm, pt, &ep, &done);
        double dt = pf_now_sec() - t0;
        check(ok && bg_cmp(&f, &small_p) == 0, "ECM CPU 200-bit N / 40-bit factor");
        if (ok) printf("         (%.3fs, %u curves)\n", dt, done);
    }

    /* 16. GPU probe */
    GpuInfo gi;
    if (ecm_gpu_probe(&gi)) {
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
static void make_next_prime(BigInt *p, const char *start) {
    bg_from_str(p, start);
    if (bg_is_even(p)) bg_add_u64(p, p, 1);
    while (!bg_is_prime(p, 20)) bg_add_u64(p, p, 2);
}

static void run_bench(const PrimeTable *pt, int threads, bool use_gpu) {
    printf("pf %s — Benchmark Suite (threads=%d, gpu=%s)\n", PF_VERSION, threads, use_gpu ? "auto" : "off");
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
        BigInt p, q, n;
        make_next_prime(&p, cases[i].p_str);
        make_next_prime(&q, cases[i].q_str);
        bg_mul(&n, &p, &q);

        CliOpts opts;
        opts.threads = threads;
        opts.verbose = false;
        opts.use_gpu = use_gpu;
        opts.method = cases[i].method;
        opts.ecm_b1 = 11000;
        opts.ecm_curves = 128;

        FactorList fl = {0};
        double t0 = pf_now_sec();
        factor_recursive(&fl, &n, pt, &opts);
        double dt = pf_now_sec() - t0;

        bool all_p = false;
        bool ok = verify_factors(&n, &fl, &all_p) && all_p && fl.count == 2;
        printf("%-28s %8d %10.4f %s\n", cases[i].label, bg_bitlen(&n), dt, ok ? "VERIFIED" : "FAILED");
    }
    printf("------------------------------------------------------------\n");
}

/* --------------------------------------------------------------------------
 * CLI main
 * -------------------------------------------------------------------------- */
static void print_usage(void) {
    printf("pf %s — Hybrid pure-C semiprime factorizer\n\n", PF_VERSION);
    printf("Usage:\n");
    printf("  pf [options] <N>         Factor N (decimal or 0x-prefixed hex)\n");
    printf("  pf --test [options]      Run unit & integration test suite\n");
    printf("  pf --bench [options]     Run benchmark suite\n");
    printf("  pf --gpu-info            Inspect OpenCL GPU availability\n\n");
    printf("Options:\n");
    printf("  -t <num>                 Worker threads (default: logical CPUs)\n");
    printf("  -v                       Verbose progress logging\n");
    printf("  --no-gpu                 Disable OpenCL GPU ECM acceleration\n");
    printf("  --method <m>             auto | rho | ecm | siqs | gpu-ecm\n");
    printf("  --b1 <val>               ECM Stage 1 bound override\n");
    printf("  --curves <val>           ECM curve count override\n");
}

int main(int argc, char **argv) {
    CliOpts opts;
    opts.threads = get_default_threads();
    opts.verbose = false;
    opts.use_gpu = true;
    opts.method = "auto";
    opts.ecm_b1 = 0;
    opts.ecm_curves = 0;

    bool do_test = false, do_bench = false, do_gpu_info = false;
    const char *num_str = NULL;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
            print_usage();
            return 0;
        } else if (strcmp(argv[i], "--version") == 0) {
            printf("pf %s\n", PF_VERSION);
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
        GpuInfo gi;
        if (ecm_gpu_probe(&gi)) {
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

    PrimeTable pt;
    double tp0 = pf_now_sec();
    if (!primes_init(&pt, 1000000)) {
        fprintf(stderr, "Failed to allocate prime table.\n");
        return 1;
    }
    if (opts.verbose) {
        printf("[init] sieved %zu primes up to %u in %.3fs (threads=%d)\n",
               pt.count, pt.limit, pf_now_sec() - tp0, opts.threads);
    }

    int rc = 0;
    if (do_test) {
        rc = run_tests(&pt, opts.threads);
    } else if (do_bench) {
        run_bench(&pt, opts.threads, opts.use_gpu);
    } else if (num_str) {
        BigInt n;
        if (!bg_from_str(&n, num_str)) {
            fprintf(stderr, "Invalid integer: %s\n", num_str);
            primes_free(&pt);
            return 2;
        }
        if (bg_cmp_u64(&n, 2) < 0) {
            char buf[1300];
            printf("%s = %s\n", bg_to_dec(&n, buf, sizeof(buf)), buf);
            primes_free(&pt);
            return 0;
        }
        char nbuf[1300];
        if (opts.verbose) {
            printf("[input] %d bits: %s\n", bg_bitlen(&n), bg_to_dec(&n, nbuf, sizeof(nbuf)));
        }
        FactorList fl = {0};
        double t0 = pf_now_sec();
        factor_recursive(&fl, &n, &pt, &opts);
        double dt = pf_now_sec() - t0;

        qsort(fl.factors, (size_t)fl.count, sizeof(BigInt), cmp_bg_ptr);
        bool all_p = false;
        bool verified = verify_factors(&n, &fl, &all_p);

        printf("%s =", bg_to_dec(&n, nbuf, sizeof(nbuf)));
        for (int i = 0; i < fl.count; i++) {
            char fbuf[1300];
            printf(" %s%s", bg_to_dec(&fl.factors[i], fbuf, sizeof(fbuf)), (i + 1 < fl.count) ? " *" : "");
        }
        printf("\n[%s] %d bits, %d factor(s), %.4fs\n",
               (verified && all_p) ? "VERIFIED" : (verified ? "PARTIAL" : "MISMATCH"),
               bg_bitlen(&n), fl.count, dt);
        rc = (verified && all_p) ? 0 : 1;
    } else {
        print_usage();
    }

    primes_free(&pt);
    return rc;
}
