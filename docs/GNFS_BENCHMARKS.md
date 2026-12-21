# Integrated GNFS benchmark and relation-collection audit

Baseline: `7dbe918b8e055d371f797e7ac605d97113062c31` (main, PR #13). Both benchmark binaries were built with MSVC x64 `/O2 /GL /arch:AVX2 /W4 /LTCG` on the same Windows host with 20 logical processors. Baseline and candidate had identical timing instrumentation at entry/exit of relation collection.

## Existing benchmark suite

All cases verified on both binaries. Labels are from the current benchmark suite; actual bit widths are reported separately.

| Case | Actual bits | Main (s) | Candidate (s) |
| --- | ---: | ---: | ---: |
| Balanced 64-bit | 64 | 0.0012 | 0.0011 |
| Balanced 96-bit | 96 | 0.0026 | 0.0025 |
| Balanced 128-bit | 127 | 0.0079 | 0.0079 |
| Balanced 150-bit | 147 | 0.0165 | 0.0317 |
| Balanced 168-bit | 167 | 0.0613 | 0.0834 |
| Balanced 192-bit | 187 | 0.2002 | 0.2613 |
| Unbalanced 256/45b | 258 | 0.0547 | 0.0727 |

These are single observations of the existing suite. The changed code is GNFS-specific; repeated controlled trials would be needed to assess unrelated timing variations.

## Controlled GNFS comparison

Five counterbalanced trials per binary on the 80-bit regression, with identical inputs and parameters. The 64- and 96-bit diagnostic cases used two trials per binary. Default CRT, 20 workers. All timings below are medians, in seconds.

| Input bits | Baseline collection | Candidate collection | Speedup | Baseline full | Candidate full | Result |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| 80 | 1.096612 | 0.731969 | 1.50x | 1.1426 | 0.7796 | Verified, 5/5 each |
| 64 | 2.568344 | 1.208039 | 2.13x | 2.56905 | 1.20855 | Partial, 2/2 each |
| 96 | 0.915177 | 0.753103 | 1.22x | 0.91575 | 0.75365 | Partial, 2/2 each |

The 80-bit fixture is `1000000000100000000002379`. All ten successful runs produced 135859 candidate hits and 659 full relations over 3000 lines. Their dependency dumps were byte-identical (SHA-256 `13e23d40f3add13c30da8c7b627008b2b54b511aef9f3b682962843ae8e1782e`). The CRT and final square congruence checks passed. The scalar parity regression compares each relation's coordinates, rational sign, quadratic characters and both sparse exponent index arrays.

The two diagnostic inputs, `18446743979220271189` and `60000000000002300000000000021`, remained partial because the fixed line budget produced only 358/496 and 4/524 required relations, respectively. Their candidate counts and full-relation counts were identical between builds. They are failure controls, not speed measurements of successful factorization.

## Implementation

- Reuse the root positions already computed by the line sieve during exact trial division. The cached reciprocal rejects nonmatching positions using 32-bit divisibility with a modulo fallback for out-of-range differences. Trial division still verifies actual divisibility and records the same odd exponents.
- Cache simple-root eligibility once per algebraic factor-base entry; skipped small sieve primes still participate in exact trial division.
- Scan both unsigned byte threshold arrays in 32-position AVX2 blocks. A scalar tail handles the partial final block. Emit candidate positions in ascending order.
- Check relation allocation failures before incrementing the logical relation count and release partial results on failure.
- Expose relation-collection elapsed time in verbose output. Retain the scalar path for deterministic relation parity tests.

The next research task is relation-collection robustness across different polynomials and input sizes. This audit preserves the current GNFS parameter budget and documents its coverage limitations.
