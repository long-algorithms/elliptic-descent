# Quartic point search for Fisher 12 and 16

**No non-torsion point through parameter height one million on these models.** PARI and a separate integer sieve found the same points. The bound concerns a particular quartic coordinate. It gives no rank upper bound and no exclusion of large points.

## Scope

For each twist F take its minimal model and its degree-two quotient. Use PARI ell2cover to obtain basis representatives on each. The [18 quartics](quartic_boxes.json) are indexed by Fisher row, model (0 for F and 1 for its quotient) and zero-based position. The five coefficients are in descending order. These are ordinary 2-coverings. They do not enumerate all Selmer combinations or give a reduced model for the 32-covering towers.

| Row | Model | Quartics | Affine hits up to y sign | Points at infinity |
|---:|---|---:|---|---|
| 12 | Original | 3 | None | Two on index 0 |
| 12 | Quotient | 5 | Index 0 at x = 0 | None |
| 16 | Original | 3 | None | Two on index 0 |
| 16 | Quotient | 7 | Index 0 at x = 0 | None |

All eight signed points have image of order two. [The replay](point_boxes.py) checks the maps in the function fields, in addition to checking each point and its order. For infinity it substitutes x = 1/u and y = v/u² before setting u to zero.

## Integer sieve

[box.cpp](box.cpp) accepts rows H c₄ c₃ c₂ c₁ c₀ with integer coefficients, 1 ≤ H ≤ 10⁸. For the homogeneous quartic F it emits (a,b,w) with gcd(a,b) = 1, |a| ≤ H, 1 ≤ b ≤ H and w ≥ 0 satisfying w² = F(a,b). A dot ends each result. The affine coordinates are a/b and ±w/b².

* Eliminate b if an odd prime divisor makes c₄ a quadratic nonresidue. The reduction would be c₄a⁴ with a nonzero modulo that prime.
* Precompute allowed pairs modulo 64, 27, 25, 49 and each prime from 11 through 311. Require a square including zero and exclude pairs divisible by the underlying prime.
* Process the sixteen sparsest filters as bit masks. For modulus q the numerator pattern repeats after q words since this advances the numerator by 64q. Intersect blocks of 64 words and skip empty blocks. Apply the remaining tables to each surviving bit, then check primitivity and the exact square with GMP.

The [tests](test_box.py) compare 64 boxes with direct enumeration, including singular forms. Six further tests plant boundary solutions or place one just outside the box using (ma − nb)⁴ + b⁴. Fermat's theorem on two nonzero fourth powers summing to a square makes this an exact test. All passed. This sieve is an independent implementation of standard congruence filtering. No speed or novelty claim is made.

## Reproduction

Run from this directory with GMP development headers, C++17, Python 3 and cypari2. Tested with PARI 2.17.2, seed 1. The seed and version matter for reproducing the basis choices. The integer sieve can instead take the archived coefficients directly.

~~~sh
g++ -O3 -std=c++17 -march=native box.cpp -lgmpxx -lgmp -o box
python3 test_box.py
python3 point_boxes.py --engine maps
python3 point_boxes.py --height 1000000 > replay.txt
diff -u quartic_boxes.txt replay.txt
~~~

The two search engines can also be run separately with `--engine pari` or `--engine box` and restricted to either row with `--row 12` or `--row 16`. The [result](quartic_boxes.txt) gives the indices and the affine solutions with nonnegative w. The full run used separate processes for the two engines and compared normalized results. The combined driver was also checked on smaller boxes.
