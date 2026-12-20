# Changelog

All notable changes to `hpcsf` are documented in this file.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and [Semantic Versioning](https://semver.org/).

## [0.1.0-alpha.1] - Unreleased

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
