# Abstract 8-Selmer groups and a quadratic twist search

Research prototype, 24 December 2026. This directory is separate from the released Sage implementation. Its evidence depends on PARI's rational descent routines. It has no dependency on conjectural analytic ranks or on the new finiteness preprint.

## Amortized pairing reconstruction

The [next experiment](PAIRING.md) reconstructs marked Cassels–Tate matrices in two separate families of 2^30 twists. It includes [benchmarks and audit](PAIRING-AUDIT.md) and a [rank-search shortlist](leaders.json).

## Results

For the input [0,0,0,-12769,0], the solver determines rank 0, Selmer-8 of type (2,2,4,4), and 2-primary Sha of type (4,4). See [the computation](e113.json). The method works whenever the bounds below meet. Otherwise it reports an interval. It does not produce marked 8-coverings or compute an arbitrary higher pairing.

For the conductor 431 model [1,-1,1,-9,-8], take every product of an even subset of the 28 primes in [family.json](family.json), including 1. The primes are the first 28 primes congruent to 7 modulo 8 that are nonsquares modulo 431. Graph construction uses 378 pair twists plus the base. The resulting distribution is

| 2-Selmer dimension | Twists |
|---:|---:|
|0|55,786,480|
|2|75,386,950|
|4|3,036,376|
|6|7,921|
|8|1|

The unique maximum is at mask 191669517, with bit zero corresponding to 7. Its twist parameter is 150935331576915334515836407456947121. A separate PARI ellrank computation returned [0,0,8,[]]. Thus its rank is zero and its 2-primary Sha is (Z/2)^8. All other twists have rank at most six by the table. The dimension-zero twists have trivial Selmer groups at every positive power of two. No claim of a record, a sharp maximum for rational rank, or an asymptotic density follows.

## Reproduce

Use Python 3.12, cypari 2.5.7 (PARI 2.15.4) and a C++20 compiler. Run from this directory in a virtual environment.

```sh
python -m pip install cypari==2.5.7
g++ -O3 -std=c++20 -Wall -Wextra sweep.cpp -o sweep
g++ -O3 -std=c++20 -Wall -Wextra audit.cpp -o audit
python descent8.py 0 0 0 -12769 0
python check.py
python bench.py single 6 8 20 28
python scan.py graph20.json built.json
python check.py --full
python followup.py small
python followup.py first20
python followup.py peak
```

The full check reconstructs the graph, recomputes each edge without shared initialization and compares the two histogram algorithms. Run peak separately with sufficient memory. A 256 MB PARI stack overflowed and a 1.6 GB allocation succeeded. Stack errors are failures, never evidence of an obstruction. The inputs to query and scan must be trusted or rebuilt before use. The replay function reruns the solver with external coefficients, including its PARI calls. It can reject a valid transcript if point searches differ.

## Isogeny bound and group reconstruction

Write X for 2-primary Sha, r for rational rank, and
d_j = r + dim over F2 of (2^(j-1) X)[2]. The 2-primary group is a finite sum of Prüfer groups and a finite group, since X[2] is finite (equivalently use its finitely generated compact dual). Each d_j counts the free rank, divisible corank and finite cyclic summands of length at least j. The finite part has paired elementary divisors by the Cassels–Tate pairing modulo the divisible subgroup. In particular d2-d3 is even. This parity does not assume an even divisible corank.

The Kummer sequence gives d1 by subtracting rational 2-torsion dimension from the length of the ell2cover basis. PARI ellrank gives s = dim X[2]/2X[4], hence d2 = d1-s. We cross-check its upper bound and use only the count of independent returned points as a lower bound. We ignore any parity-only lower estimate.

For a rational degree-2 isogeny to F with dual psi, 4X is contained in psi(2 Sha(F)[2^infinity]) by the composition identity. For any 2-primary group H of finite 2-rank, taking an image or subgroup cannot increase dim H[2]. For images, lift any finite independent list of elements of order two. The lifts generate a finite abelian 2-group whose generator count is at least the list length and at most dim H[2]. Ranks agree under isogeny. Consequently

    r <= d3(E) <= min(d2(E), d2(F)).

The same proof gives d_(j+1)(E) <= d_j(F) for a degree-p isogeny with p-primary definitions. This is a reduction for arbitrary prime powers when the lower-level data are available.

We factor the completed-square cubic over Q. For each rational root t translate x by t to obtain y^2=x^3+a x^2+b x. The quotient by (0,0) has coefficients -2a and a^2-4b. Each tested quotient narrows the upper bound. When d3 is forced, the noncanonical splitting of the Selmer Kummer sequence gives the torsion quotient E(Q)_tors/8 plus s factors of order 2, d2-d3 of order 4 and d3 of order 8. If d3 equals the point lower bound, rank equals d3 and no 2-primary factor of Sha reaches order eight or is divisible. Otherwise the code does not declare the full primary group.

For E113 the quotient at zero has equation y^2=x^3+51076x. Its d2 is zero, so its 2-primary Sha is killed by two. The original group is killed by four and has d1=d2=2 and r=0. No criterion for congruent numbers enters the solver.

## Why the twist graph works

We adapt Roy van Rijn, [Hecke Algebras and Arithmetic at 2](https://doi.org/10.5281/zenodo.25601687), V §12.1. We recover each entry from an actual pair twist. We do not need to prescribe Frobenius elements or construct an infinite tower.

Start with zero 2-Selmer. Each selected odd prime has good reduction and nonsquare discriminant, hence acts as a transposition on the three nonzero 2-torsion points. Its unramified Kummer condition L and the unique transverse ramified condition M are isotropic lines in a hyperbolic plane. This uses the common quadratic structure for twists, as in [Klagsbrun–Mazur–Rubin](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf), §§3–5. All pair products are squares at 2, infinity and the original odd bad places by construction. Away from these places and the chosen primes the unramified condition is unchanged.

Change just one line, as an abstract Selmer structure. The dimension increases by at most one by localization and changes parity by KMR Theorem 3.9. The unique nonzero class has ramified coordinate one at that vertex and zero elsewhere. Such classes form a basis for the fully relaxed group since its ramified-coordinate map has kernel the original Selmer group. Write the local coordinates as (Ax,x) in L and M. The diagonal vanishes by construction and reciprocity gives symmetry. For a switch set I the solution space has x supported on I and A[I]x_I=0. True even twists realize exactly these switches. A two-vertex principal block has nullity 0 for an edge and 2 otherwise, so pair dimensions recover the entire matrix. The restriction to even masks is essential.

The C++ search carries along the unpaired coordinates as a zero block. Adding a vertex with an edge to this block lets us eliminate a nonsingular alternating pair by a Schur complement. Otherwise the zero block grows by one. At each leaf its size is the nullity. Even nullity is equivalent to even mask size. This implementation visits all subsets and is limited to 30 vertices. The independent check uses the vertex-nullity interlace polynomial recurrence of Arratia, Bollobás and Sorkin. Pivot on an edge and toggle both endpoints in a subset, preserving nullity by swapping the corresponding input and output coordinates of the linear map. Subsets containing a fixed endpoint therefore reduce to subsets omitting it in the pivoted graph. Isolated vertices contribute a factor 1+x.

See [audit and benchmarks](AUDIT.md) for scope and reproducibility.
