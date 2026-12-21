# GNFS Architecture Roadmap (Future Milestone)

> Status: **Experimental prototype integrated** (PR #13). Base-m selection, line sieving, shared linear algebra and certified odd-degree CRT are implemented. The remaining items describe future development, including advanced polynomial selection and lattice sieving. See [the benchmark audit](GNFS_BENCHMARKS.md).

For balanced semiprimes above ~300–330 bits (~90–100 decimal digits), the Self-Initializing Quadratic Sieve (SIQS) is overtaken asymptotically by the **General Number Field Sieve (GNFS)**:

- **SIQS:** $L_n[1/2, 1]$
- **GNFS:** $L_n[1/3, (64/9)^{1/3}] \approx L_n[1/3, 1.923]$

## Proposed Modules on Top of `hpcsf`'s Existing Primitives

1. **`src/gnfs_poly.c` — Polynomial Selection**
   - Base-$m$ initial polynomial pair $(f, g)$ with $\deg(f) = 5$ (300–512+ bits) and linear $g(x) = x - m$.
   - Skewness optimization and Kleinjung's root-sieve / Murphy-$E$ scoring to maximize smoothness yield across both the rational and algebraic sides.
   - Reuses `hpcsf_value`, `hpcsf_mont_ctx`, and `hpcsf_prime_table` directly.

2. **`src/gnfs_sieve.c` — Special-q Lattice Sieving**
   - Two-sided (rational + algebraic) factor bases with projective roots.
   - Gauss-reduced 2D lattice basis for each special-$q$ ideal.
   - L1/L2 cache-friendly bucket sieving (extending our AVX2 `_mm256_subs_epu8` threshold scanner).
   - Dual large-prime cofactorization (fast 64-bit `hpcsf_rho_brent_u64` + `hpcsf_u64_is_prime` + small ECM fallback).
   - Candidate offload path for GPU cofactorization (reusing our runtime `OpenCL.dll` loader on RTX 3070).

3. **`src/gnfs_linalg.c` — Sparse GF(2) Block Lanczos / Wiedemann**
   - Filter duplicates, singletons, and cliques (structured Gaussian elimination / merge).
   - Replace dense Gaussian elimination (`siqs.c`) with bit-packed **Block Lanczos** operating on 64-wide vectors using AVX2 XOR/shift intrinsics.
   - Optionally map matrix-vector products to GPU/OpenCL when matrix dimension exceeds ~500,000.

4. **`src/gnfs_sqrt.c` — Algebraic Square Root**
   - Rational square root via exponent halving mod $N$.
   - Algebraic square root via Montgomery's CRT-based method (or Couveignes's method), computing $\sqrt{\prod (a_i - b_i \alpha)} \bmod p_k$ across many inert primes $p_k$ and reconstructing mod $N$.
   - Extract factors via $\gcd(X \pm Y, N)$.

## Non-Goals / Honest Scope Notes
- Balanced RSA-class semiprimes $\ge 1024$ bits remain far beyond consumer hardware regardless of implementation (for reference, 829-bit RSA-250 required ~2,700 CPU core-years with CADO-NFS).
- The GNFS milestone will target practical research/educational benchmarks in the **300–430 bit (90–130 digit)** range on a workstation CPU + RTX 3070.
