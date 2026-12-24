# hpcsf — High-Performance C Semiprime Factorizer

A fast, zero-dependency pure-C integer/semiprime factorization engine built for x64 Windows with MSVC intrinsics, AVX2 SIMD, Win32 multi-threading, and runtime-loaded OpenCL GPU acceleration (targeting NVIDIA RTX 3070).

> **Status:** `v0.1.0-alpha.2` (development on `main`; experimental GNFS integrated).
> **Naming convention:** core integer type `hpcsf_value`, public API prefixed `hpcsf_`, internal helpers prefixed `_hpcsf_`.
> **License:** [MIT](LICENSE).

## Architecture

Hybrid general-purpose pipeline:

1. **Primality & Exact Checks** — deterministic 7-base Miller-Rabin (`< 2^64`), probabilistic Miller-Rabin (`>= 2^64`), integer square root & perfect-power detection.
2. **Fast Front-End** — sieved trial division (`<= 10^6`), Brent's Pollard Rho (64-bit & multi-limb Montgomery loops with batched GCD), Pollard's `p-1` Stage 1.
3. **Balanced/Medium Semiprimes (`<= 330` bits)** — multi-threaded **Self-Initializing Quadratic Sieve (SIQS)**:
   - Knuth-Schroeppel multiplier selection & 64-bit `Bainv2` Gray-code switching
   - Adaptive overflow-safe `log_scale` + small-prime skip (no `uint8_t` wraparound past 330+ bits)
   - 32 KB L1 cache-blocked segmented + packed 4-byte bucket sieving + 4× unrolled direct sieve + AVX2 `_mm256_subs_epu8` scan
   - Precomputed Lemire reciprocal root-hit trial division (zero BigInt divisions on non-dividing primes)
   - Single Large Prime Variation (SLPV) with scaled hash-bucket pairing
   - Iterative singleton column filtering + sparse **64-wide Montgomery Block Lanczos** GF(2) solver (with Bunch-Kaufman 1×1/2×2 pivoting and AVX2 dense GE fallback)
4. **Large / Unbalanced Semiprimes** — **Montgomery ECM**:
   - **GPU Stage 1** (`OpenCL.dll` loaded dynamically at runtime; zero CUDA/OpenCL SDK needed; inversion-free projective $A_{24} = (A_{\text{num}} : A_{\text{den}})$ 32-bit-limb CIOS kernel for 256/512-bit moduli; automatic CPU fallback)
   - **CPU Stage 1 + Stage 2 BSGS** (multi-threaded Win32 workers, Suyama parameterization, early cancellation)
5. **Independent Verification** — multiplies all extracted prime factors and verifies `prod == N` and primality of every factor.

The experimental GNFS pipeline is available via `--method gnfs`. See the [GNFS roadmap](docs/GNFS_PLAN.md) for remaining implementation work.

## Building (Windows / MSVC 2022)

No external libraries or SDKs are required.

```bat
build.bat
```

Output: `build\hpcsf.exe` (compiled with `/O2 /Oi /Ot /GL /arch:AVX2 /W4 /LTCG`).

## Usage

```bat
build\hpcsf.exe --test
build\hpcsf.exe --bench
build\hpcsf.exe --gpu-info
build\hpcsf.exe -v <N>
build\hpcsf.exe -t 16 --method siqs <N>
build\hpcsf.exe --method gpu-ecm --b1 11000 --curves 4096 <N>
```

Input `<N>` supports decimal or `0x`-prefixed hexadecimal integers up to the configured bigint width.

### Experimental GNFS square-root backends

```bat
build\hpcsf.exe --method gnfs --gnfs-sqrt crt -t 8 1000000000100000000002379
build\hpcsf.exe --method gnfs --gnfs-sqrt hensel 1000000000100000000002379
build\hpcsf.exe --method gnfs --gnfs-sqrt verify 1000000000100000000002379
```

Auto mode uses norm-aligned multi-prime CRT for odd-degree monic polynomials and the Hensel backend for even degrees. `verify` compares CRT and Hensel roots up to a global sign. CRT evaluates the finite-field square roots independently across Win32 workers, reconstructs the centered coefficients, and certifies the exact polynomial identity using additional distinct primes and an integer coefficient bound. Both paths still require the final square congruence before GCD extraction. CRT reconstruction is limited by the fixed bigint width and available prime table. The current line-sieve implementation is experimental. See [the square-root design](docs/GNFS_SQRT.md) and [the integrated benchmark and relation-collection audit](docs/GNFS_BENCHMARKS.md).

## Measured Balanced Semiprime Benchmarks (`v0.1.0-alpha.2`)

Measured on deterministic true semiprimes (both factors verified prime, MSVC 2022 x64 `/O2 /GL /arch:AVX2 /W4 /LTCG`, 20 logical threads):

| Bits | Baseline (`v0.1.0-alpha.1`) | `v0.1.0-alpha.2` | Speedup | Linear Algebra (`alpha.2`) |
|---:|---:|---:|---:|---:|
| 160 | `0.1421s` | `0.0458s` | 3.10× | `0.006s` (dense GE) |
| 180 | `0.5567s` | `0.2059s` | 2.70× | `0.034s` (dense GE) |
| 200 | `1.8290s` | `0.5900s` | 3.10× | `0.110s` (Block Lanczos) |
| 220 | `7.6826s` | `2.2254s` | 3.45× | `0.108s` (Block Lanczos) |
| 240 | `60.2083s` | `11.0992s` | 5.42× | `0.343s` (Block Lanczos) |
| 260 | *(near `uint8` limit)* | `45.9488s` | new | `0.619s` (Block Lanczos, 64/64) |

For controlled GNFS experiments, `--gnfs-sieve Br Ba A Bmax rSlack aSlack`
overrides the two smoothness bounds, sieve half-width, b-line budget and
quarter-log2 threshold slacks. Default settings are unchanged. See
[the benchmark audit](docs/GNFS_BENCHMARKS.md) for reproducible examples.

An optional experimental wider build leaves the normal binary unchanged:

```bat
build.bat wide
build\wide\hpcsf.exe --method gnfs --gnfs-sqrt verify --gnfs-sieve 8000 8000 262144 5000 80 64 -t 4 1000000000000000012000000000000000027
```

The wider binary uses 256 limbs (16384 bits), versus 128 (8192 bits)
by default. It increases storage for every bigint; it is not a substitute
for reduced algebraic products or scalable reconstruction.

Experimental `--gnfs-poly-score` compares bounded cubic base-m candidates
using sampled log norms and simple-root contributions over small primes.
The regular selector remains the default.

Experimental `--gnfs-poly-pilot` compares the original polynomial and up
to three better-scoring candidates using 128-line pilot sieves (or the
requested smaller line budget), choosing the highest full-relations /
nominal-columns ratio. Pilot relations are discarded before the main sieve.

Experimental `--gnfs-rational-lp` accepts a prime rational cofactor up
to 16*Br when the algebraic norm is fully smooth. Distinct cofactors
become additional rational parity columns before singleton filtering;
exact square-root checks include those primes. Default behavior is unchanged.

Experimental `--gnfs-algebraic-lp` accepts a prime algebraic cofactor up
to 16*Ba with a simple root `r = a/b mod p` (`f(r) == 0`, `f'(r) != 0`).
Distinct `(p, r)` ideals become additional algebraic parity columns before
singleton filtering and can be combined with `--gnfs-rational-lp`. Default
behavior is unchanged.
