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

## 2026-12-21: special-form polynomial selection regression (#17)

For N = t^3 - 1 and m = t - h, if the binomial coefficients fit
the base-m digits, the selected polynomial is (x+h)^3 - 1.
For h=1 the constant coefficient is zero; h=2 produces constant 7 but
the polynomial is still (x+1)(x^2+5x+7). Both versions are reducible
modulo every prime. Consequently the old Hensel 0/0 QR result and
CRT zero usable primes were **not** evidence that the dependencies
were nonsquares, nor evidence of broken field arithmetic.

Selection now requires monicity, exact degree, f(m)=N and a finite-field
irreducibility witness from a bounded small-prime search. It tries
nearby bases and then offsets on the scale of the integer d-th root
of m to move beyond the no-carry binomial regime. This is a feasibility
heuristic, not a guarantee of optimal smoothness or of finding every
irreducible polynomial. Before sieving, the selected backend checks
that the prime table contains the required number of inert primes
(33 in the Hensel window for verify/Hensel, at least one for CRT).
The checks do not guarantee that a given dependency is a nonzero square.

The finite-field predicate is shared between polynomial selection and
both sqrt backends; the original gcd criterion was correct. Regression
tests independently enumerate roots of every monic cubic over the
primes 2, 3, 5, 7, 11, 13, 17, 19 (15,803 polynomials), cover degree
drop and quartic examples, and test known exact squares f'(x)^2
on the two replacement polynomials. Both backends agree with f'(m)
up to sign, and CRT certifies the exact polynomial identity.

| N | New m | Coefficients [c0,c1,c2,c3] | Independent inert witness | Full relations / columns (3000 lines) |
|---|---:|---|---:|---:|
| 2^96-1 | 4294965670 | [3976705,7931629,4878,1] | 11 | 90 / 500 |
| 2^120-1 | 1099511617454 | [232288793,319631053,30966,1] | 43 | 22 / 507 |

The witnesses were also independently checked by direct enumeration
of roots over F_11 and F_43, respectively. Both full runs report
33/33 available inert primes then stop for insufficient relations
(about 1.1s and 1.2s, respectively, in a single local MSVC run).
These are composite special-form stress fixtures, not balanced
semiprimes. They are **not** successful end-to-end GNFS factorizations.
Relation coverage remains tracked by #16.

All 24 built-in tests passed. The existing 80-bit regression
1000000000100000000002379 retains the original polynomial and 659
relations, and verify mode proves CRT/Hensel agreement, exact CRT
certification and X^2=Y^2 modulo N before recovering
1000000000039 * 1000000000061.

Reproduce with:
```bat
build\hpcsf.exe --test
build\hpcsf.exe --method gnfs --gnfs-sqrt verify -t 4 -v 1000000000100000000002379
build\hpcsf.exe --method gnfs --gnfs-sqrt verify -t 4 -v 79228162514264337593543950335
build\hpcsf.exe --method gnfs --gnfs-sqrt verify -t 4 -v 1329227995784915872903807060280344575
```
