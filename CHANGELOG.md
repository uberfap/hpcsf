# Changelog

All notable changes to `hpcsf` are documented in this file.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and [Semantic Versioning](https://semver.org/).

## [0.1.0-alpha.2] - Unreleased

### Added
- MIT `LICENSE` file.
- Sparse 64-wide Montgomery Block Lanczos GF(2) solver with Bunch-Kaufman 1x1/2x2 pivoting and iterative singleton column filtering (`src/siqs.c`).
- Unit tests for Block Lanczos (`3000x2950`) and Lemire reciprocal root-hit divisibility check.

### Changed
- Replaced unsegmented sieve array with 32 KB L1 cache-blocked segmented + packed 4-byte bucket sieving (exact Poisson-bounded bucket capacity) and 4× unrolled direct sieving (`src/siqs.c`).
- Added adaptive overflow-safe `log_scale` and small-prime sieve skipping to eliminate `uint8_t` wraparound past 220–350+ bits.
- Replaced per-candidate multi-limb `hpcsf_mod_u64` trial division with precomputed Lemire reciprocal root-hit testing against `soln1`/`soln2`.
- Replaced multi-limb `B_vec[j] mod p` in SIQS polynomial setup with exact 64-bit `2 * gamma_j * q_j^-1 mod p`.
- Extended SIQS parameter tuning table up to 330 bits (100 digits), raised prime sieve table to 1,500,000, and raised `auto` mode SIQS cutoff from 220 to 330 bits.

## [0.1.0-alpha.1] - 2026-12-20

### Added
- Zero-dependency pure-C arbitrary-precision integer arithmetic (`hpcsf_value`, up to 4096 bits) in `src/bigint.[ch]` using MSVC x64 intrinsics (`_umul128`, `_addcarry_u64`, `_subborrow_u64`, `_udiv128`).
- 64-bit and multi-limb CIOS Montgomery modular arithmetic.
- Prime sieve, Tonelli-Shanks modular square root, Legendre/Jacobi symbols, deterministic 64-bit Miller-Rabin, and probabilistic BigInt Miller-Rabin (`src/modmath.[ch]`).
- Trial division, Brent's Pollard Rho (64-bit & BigInt Montgomery loops with batched GCD), and Pollard's `p-1` Stage 1 (`src/trial_rho.[ch]`).
- Multi-threaded CPU Montgomery ECM with Suyama parameterization, Stage 1 prime-power ladder, and Stage 2 baby-step giant-step continuation (`src/ecm.[ch]`).
- Runtime-loaded OpenCL GPU ECM Stage 1 kernel (`src/ecm_gpu.[ch]`) targeting 256/512-bit moduli using 32-bit limbs with zero SDK dependency and automatic CPU fallback.
- Multi-threaded AVX2 Self-Initializing Quadratic Sieve (`src/siqs.[ch]`) with Knuth-Schroeppel multiplier, Gray-code polynomial switching, AVX2 threshold scanning, single large prime variation, and AVX2 bit-packed GF(2) elimination.
- CLI driver with auto hybrid pipeline, `--test`, `--bench`, `--gpu-info`, and independent factor verification (`src/main.c`).
- GNFS roadmap documentation (`docs/GNFS_PLAN.md`).
- Windows MSVC GitHub Actions CI workflow (`.github/workflows/ci.yml`).

### Changed
- Renamed project and binary from `pf` to `hpcsf`; standardized core type `hpcsf_value`, public API prefix `hpcsf_`, and internal helper prefix `_hpcsf_`.
