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

## 2026-12-22: relation coverage and nominal row deficit (#16)

The number of factor-base columns is not a rank test. A nontrivial
nullspace can exist even when the number of relations is smaller than
the number of columns. With the existing 80-bit regression and a
600-line budget, the old early exit rejected 514 full relations / 541
nominal columns; after removing it, singleton filtering retains a
493x513 matrix, Lanczos yields 9 valid vectors, and CRT/Hensel verify
mode recovers the original two prime factors. Local test suite: 24/24.
The default sieve parameters are unchanged.

The experimental CLI override follows the order Br, Ba, A (half-width),
Bmax (last b line), rational slack, algebraic slack. Bounds are
2..1500000 for both factor bases, 1..1000000 for A/Bmax, and 0..255
for the two slacks (quarter-log2 units). Invalid values return exit 2.

```bat
build\hpcsf.exe --method gnfs --gnfs-sqrt verify --gnfs-sieve 1500 1500 32768 600 48 64 -t 4 -v 1000000000100000000002379
```

A bounded parameter sweep using the existing C GNFS entry point on the
same MSVC/x64 host, four CRT workers, with algebraic slack 64:

| Input | Br=Ba | A | Bmax | rSlack | Full / nominal columns | Filtered matrix | Result |
|---|---:|---:|---:|---:|---:|---|---|
| 64-bit diagnostic | 1500 | 32768 | 3000 | 48 | 358/496 | 301x411 | no valid dependency |
| 96-bit diagnostic | 1500 | 32768 | 3000 | 48 | 4/524 | 0x0 | partial |
| 96-bit diagnostic | 5000 | 32768 | 3000 | 64 | 147/1419 | 0x0 | partial |
| 96-bit diagnostic | 12000 | 32768 | 3000 | 80 | 990/2951 | 0x0 | partial |
| 120-bit fixture | 5000 | 32768 | 3000 | 64 | 196/1385 | 0x0 | partial |
| 120-bit fixture | 12000 | 32768 | 3000 | 80 | 1641/2944 | 0x0 | partial |
| 120-bit fixture | 12000 | 131072 | 5000 | 80 | 3072/2944 | 2834x2635 | 11 valid vectors, CRT capacity |
| 120-bit fixture | 8000 | 262144 | 5000 | 80 | 2217/2089 | 2105x1947 | 35 valid vectors, CRT capacity |

Fixtures: 64-bit 18446743979220271189; 96-bit 60000000000002300000000000021;
120-bit 1000000000000000012000000000000000027 =
1000000000000000003 * 1000000000000000009 (both prime, independently
checked with the deterministic 64-bit Miller-Rabin bases).
The 120-bit wide sweep reaches the matrix target within 1031 lines
(3.64s collection in a single run), but all 11 dependencies reach the
8192-bit CRT capacity; a smaller factor base reaches 35 vectors, also
capacity limited. No successful 120-bit GNFS factorization claimed.
The 96-bit wider-region attempt was stopped after 20s; the 120-bit
6000-bound wider-region attempt was stopped after 15s.

This locates the next bottleneck: coefficient reconstruction capacity
and dependency size, not merely relation coverage. Further development
should preserve exact polynomial certificates and the final square
congruence, and compare any larger-capacity implementation against
shorter dependencies/reduced algebraic products.

### 120-bit reconstruction capacity experiment

The identical 8000-bound sweep with a 256-limb build retains 2217 full
relations, a 2105x1947 matrix and 35 valid dependencies. The first
dependency (1062 relations) reconstructs coefficients of bit lengths
10141, 10159, 10151 with 499 inert primes and 1288 additional certificate
primes (35740 certified bits). CRT alone verifies both prime factors in
9.62s; CRT/Hensel verify agrees up to sign and verifies X^2=Y^2 modulo N
in 10.91s (single local runs), with Hensel lift modulus 15655 bits.
Both return 1000000000000000003 * 1000000000000000009. All 24 wide-build
tests passed. This is a verified 120-bit fixture, not a general 120-bit
coverage guarantee. The default 128-limb build is unchanged.

## Experimental cubic scoring (2026-12-22)

The opt-in --gnfs-poly-score option searches up to 4096 nearby cubics
(2048 consecutive offsets and 2048 offsets at the square-root-of-m scale).
It minimizes mean sampled log2|f(a/b)| over a fixed 16x8 grid for the
requested sieve geometry, minus simple-root contributions for primes
through min(Ba,43). The common homogeneous b^3 term can be omitted for
comparison. All candidates retain exact f(m)=N, monicity and an inert
witness. This is a relative size/root heuristic, not Murphy E; the
baseline is retained as a candidate and the default is unchanged.

A second balanced 120-bit fixture N=1038759580579673106522832327472281151
(837291048632175119 * 1240619474287493329, both verified prime by
deterministic 64-bit Miller-Rabin) at B=8000, A=262144, Bmax=1649,
slacks 80/64, four workers, wide build, verify mode:

| Fixture | Baseline full relations | Scored full relations | Score before/after | Result with scoring |
|---|---:|---:|---|---|
| Generic 120-bit | 118 | 388 | 48.144 / 39.729 | partial, 0x0 filtered |
| Structured 120-bit | 2217 | 2153 | 31.455 / 31.159 | verified, 2 valid vectors |
| 80-bit regression (600 lines; B=1500,A=32768,slacks 48/64) | 514 | 513 | 25.895 / 25.797 | verified, 30 valid vectors |

The generic fixture's new coefficients are [389248200299,11294476722,6309404,1],
with m=1012754338326. Its relation count improves 3.29x but still does not
reach linear algebra; collection takes 8.46s vs 8.09s for the baseline
(single runs, including approximate timing variation). The structured
fixture loses about 3% of full relations despite a better score and has
fewer dependencies (2 vs 35). Do not enable this selector by default.
Further score calibration, candidate pilot sieves and large-prime variants
are needed for input-independent coverage.

### Shortlist pilot experiment

--gnfs-poly-pilot compares the original polynomial and up to three distinct
better-scoring candidates using identical 128-line pilot sieves. It chooses
the highest full-relation / nominal-column ratio (ties favor earlier
candidates, including baseline). The main sieve restarts rather than
reusing pilot relations, so the pilot adds overhead. The default and
score-only paths remain available. On the same three fixtures:

| Fixture | Baseline full | Score-only full | Pilot full | Pilot result |
|---|---:|---:|---:|---|
| Generic 120-bit | 118 | 388 | 480 | partial (0x0 filtered) |
| Structured 120-bit | 2217 | 2153 | 2217 | verified, 35 vectors |
| 80-bit regression | 514 | 513 | 516 | verified, 6 vectors |

For the generic fixture the pilot coverages in order were 72/2048,
200/1978, 251/2057, 131/1942; it selects candidate 2 (zero-based),
f(x)=x^3+3933057*x^2+146082589*x+801161001964, m=1012755130439.
The full run yields 480 relations / 2057 columns. Total 11.23s incl.
3.33s pilots; baseline 8.09s and score-only 8.52s (single runs). This
raises useful raw collection yield, not end-to-end factorization coverage.
For the structured case, baseline wins the pilot tie and the known 120-bit
verify result is preserved (14.22s incl. 3.67s pilots). The 80-bit pilot
selected a different valid polynomial and verified both backends in
1.38s incl. 0.54s pilots. No claim that this policy predicts every region
or improves end-to-end time; it remains opt-in.

### Rational single-large-prime experiment

--gnfs-rational-lp accepts prime residuals above the largest rational base
prime and at most 16*Br, with fully smooth algebraic norm. Pending primes
are sorted and appended as ordinary rational parity columns; unmatched
rows are eliminated by the existing singleton filter. The collection
target counts full rows plus partial rows minus distinct new columns,
so a new unmatched prime cannot advance the target. The pilot also counts
net rows; thresholds are unchanged. Existing rational exponent recomputation
and final square checks apply to the expanded base.

| Fixture | Pilot-only full/net | With LP full | Partial rows | Distinct LP | Net rows | Result |
|---|---:|---:|---:|---:|---:|---|
| Generic 120-bit | 480 | 480 | 1446 | 1301 | 625 | partial, 0x0 filtered |
| Structured 120-bit | 2217 | 1350 | 3966 | 3099 | 2217 | verified, 36 vectors |
| 80-bit | 516 | 516 | 246 | 151 | 611 | verified, 32 vectors |

Structured 120-bit collection meets the target in 324 lines (vs 1649);
a different pilot candidate wins and the enlarged matrix has 2790x2628
after filtering. CRT/Hensel verification passes; total 16.99s vs 14.22s
with pilots alone (single runs). The generic case retains 625 net rows
vs 480 and still filters to zero, total 14.97s. The 80-bit case produces
a 667x592 matrix and verifies. Thus the feature boosts coverage but not
necessarily end-to-end speed, and stays opt-in. Larger algebraic residuals
are still rejected, a separate future variant requiring root-specific
large-prime ideal identities.
