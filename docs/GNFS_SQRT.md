# GNFS algebraic square-root backends

The GNFS pipeline uses the same relation element on both sides: `a - b*x`
and `a - b*m`. For a dependency, the target polynomial is

\[
A(x)=f'(x)^2\prod_{(a,b)}(a-bx)\pmod{f(x)}.
\]

The CRT backend supports monic odd-degree polynomials. Let `S` be the positive
integer square root of the norm of the relation product, represented implicitly
by the halved algebraic factor-base exponents. The desired root has norm
`Norm(f') * S`. At each inert prime the two field roots have opposite norms in
odd degree. Comparing these norms to the same target selects a consistent sign
without reconstructing `S` over the integers. An inconsistent field root or
odd ideal valuation rejects the dependency.

Each batch computes independent finite-field roots with Win32 workers, then
applies the mixed-radix CRT updates in deterministic prime order. Once three
additional aligned residues agree with the centered candidate, reconstruction
attempts a deterministic exact certificate. At every reconstruction prime,
`R^2 = A mod (p,f)`. At further distinct primes (including primes where `f`
is reducible), the verifier checks the same equality. The accumulated lower
bound on the modulus product is a sum of `floor(log2(p))` values.

## Exact certificate

Let `B(g)` bound the absolute values of the power-basis coefficients of `g`,
and let `F = max_i |f_i|` for the nonleading coefficients of monic `f`.
Multiplication by a linear relation factor obeys

\[
B(g(a-bx)\bmod f)\le B(g)(|a|+|b|(1+F)).
\]

For arbitrary reduced polynomials, each convolution coefficient has at most
`d` terms. There are at most `d-1` high-degree elimination steps, each increasing
the maximum coefficient magnitude by at most `1+F`. This bounds the reduced
square of the centered candidate and the product defining `A`. The integer
bit bounds implemented in `_crt_difference_bound` conservatively bound every
coefficient of `R^2-A`. When the product of distinct verified primes exceeds
that bound, congruence implies exact equality over `Z[x]/(f)`.

The certificate avoids forming the full relation product. CRT reconstruction
still requires its modulus and centered coefficients to fit in the configured
bigint capacity. Even-degree fields require a different sign-alignment method;
`auto` selects the independent Hensel backend for them. `verify` runs CRT and
Hensel and requires their evaluated roots to agree up to sign. Extraction
always explicitly checks the congruence of squares modulo `N` before GCDs.

## Verified 80-bit regression

Input: `1000000000100000000002379`; factors: `1000000000039` and
`1000000000061`. Polynomial: `x^3 + 1000000*x + 2379`.

Three timed runs for each backend on the local Windows/MSVC x64 test host;
all nine completed with verified factors. Each run tried the same three
valid dependencies. Times are medians, with algebraic square-root stages
summed per run (including CRT certificates).

| Backend | Square-root time | Full run |
| --- | ---: | ---: |
| Hensel | 162 ms | 1.0271 s |
| CRT, 1 worker | 44 ms | 0.8969 s |
| CRT, 20 workers | 30 ms | 0.9058 s |

The successful dependency has 334 relations. CRT reconstructed with 139 inert
primes (2852-bit modulus) and checked 346 further distinct primes. The
certificate used a modulus-product lower bound of 9700 bits. The recovered
coefficient magnitudes had bit lengths 2763, 2772, and 2760. Hensel recovered
an equal root up to sign. The square-root timings are small on this input;
full-run variation is primarily sieving. This establishes correctness and a
local performance comparison for this fixture. Larger inputs, nonmonic
polynomials and advanced relation collection remain future work.

Run `build\hpcsf.exe --test` for the known-square, nonsquare, tampered-root and
serial/parallel tests. The CI workflow also runs the full 80-bit fixture with
`--gnfs-sqrt verify`.