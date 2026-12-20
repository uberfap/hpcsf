# hpcsf — High-Performance C Semiprime Factorizer

A fast, zero-dependency pure-C integer/semiprime factorization engine built for x64 Windows with MSVC intrinsics, AVX2 SIMD, Win32 multi-threading, and runtime-loaded OpenCL GPU acceleration (targeting NVIDIA RTX 3070).

> **Status:** `v0.1.0-alpha.1` (in active development on `feature/v0.1.0-alpha.1`).
> **Naming convention:** core integer type `hpcsf_value`, public API prefixed `hpcsf_`, internal helpers prefixed `_hpcsf_`.
> **License:** TBD (awaiting repository owner selection).

## Architecture

Hybrid general-purpose pipeline:

1. **Primality & Exact Checks** — deterministic 7-base Miller-Rabin (`< 2^64`), probabilistic Miller-Rabin (`>= 2^64`), integer square root & perfect-power detection.
2. **Fast Front-End** — sieved trial division (`<= 10^6`), Brent's Pollard Rho (64-bit & multi-limb Montgomery loops with batched GCD), Pollard's `p-1` Stage 1.
3. **Balanced/Medium Semiprimes (`<= 220` bits)** — multi-threaded **Self-Initializing Quadratic Sieve (SIQS)**:
   - Knuth-Schroeppel multiplier selection
   - Gray-code polynomial switching (2 add/sub root updates per prime)
   - `uint8_t` log sieve + AVX2 `_mm256_subs_epu8` unsigned threshold scan (32 slots/iter)
   - Single Large Prime Variation (SLPV) with hash-bucket pairing
   - AVX2 bit-packed GF(2) Gaussian elimination + exact square root extraction
4. **Large / Unbalanced Semiprimes** — **Montgomery ECM**:
   - **GPU Stage 1** (`OpenCL.dll` loaded dynamically at runtime; zero CUDA/OpenCL SDK needed; inversion-free projective $A_{24} = (A_{\text{num}} : A_{\text{den}})$ 32-bit-limb CIOS kernel for 256/512-bit moduli; automatic CPU fallback)
   - **CPU Stage 1 + Stage 2 BSGS** (multi-threaded Win32 workers, Suyama parameterization, early cancellation)
5. **Independent Verification** — multiplies all extracted prime factors and verifies `prod == N` and primality of every factor.

For balanced semiprimes above ~300 bits, see the deferred [GNFS roadmap](docs/GNFS_PLAN.md).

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

Input `<N>` supports decimal or `0x`-prefixed hexadecimal integers up to 4096 bits.
