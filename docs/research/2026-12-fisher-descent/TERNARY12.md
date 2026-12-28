# Rational restrictions for Fisher entry 12

28 December 2026. These computations concern a route to coordinates on the [companion quadric](COMPANION_LOCAL12.md). Neither restriction supplies such coordinates.

## Two sharp bounds

In the construction of [the five directions](PLANE2.md), both rational subspace dimensions are optimal for the specified forms.

| Form | Dimension | Witt index over the rationals | Test prime | Valuation of signed determinant |
|---|---:|---:|---:|---:|
| First rational coefficient of $e$ | 32 | 14 | 5 | 58 |
| Second coefficient on the **archived** 14-space | 14 | 5 | 13 | 14 |

The forms are primitive integral matrices obtained by positive rational rescaling. In both cases the signed determinant $(-1)^m\det$ in dimension $2m$ is locally square and the Hasse invariant is $-1$. The split form at an odd prime has Hasse invariant $+1$. Index $m-1$ is impossible as well, since the remaining binary form would have square signed determinant and hence split. This gives the two upper bounds. For the lower bounds the audit verifies the archived 14 columns and recovers the five directions in this span by inversion of the rational basis. The second bound does not apply to a different choice of first subspace.

## Two triples

For $D$ from the five directions, expand the five coordinates as $u_i+r v_i$, alternating $u_i,v_i$ in a ten-entry column $z$. Write the value as
$$
 \alpha z^t A z+r\beta z^t F z
$$
with positive rational contents and primitive integral symmetric matrices. Each archived $10\times 3$ matrix $X$ satisfies $X^t F X=0$. The three associated vectors are independent over $K$. Thus the restriction of $D$ to their $K$-span has Gram matrix $\alpha H$ with $H=X^t A X$ integral and signature $(2,1)$. The checker verifies this again by pairing the five coordinates directly.

| Matrix | Anisotropic rational primes among the 20 tested | Bits of remaining absolute determinant |
|---|---|---:|
| [59](ternary12_59.json) | 43, 2383 | 12,390 |
| [103](ternary12_103.json) | 86287 | 12,285 |

The tested primes are the explicit list in [the checker](ternary12.py). All powers of those primes are removed in the last column. No complete factorization is asserted. For a diagonalization $\langle a,b,c\rangle$, local solubility is equivalent to $(-ab,-ac)_v=1$. We compute symbols by valuations and unit residues, checking them against PARI after reversing the basis.

* At 2383 the simple root $r=1964$ gives $q$ a nonzero square residue. Thus $L$ has a degree-one place there. The first ternary stays anisotropic over $K$ and $L$. This rules out that section over those fields only.
* At 86287 the radicand of $K$ is a nonsquare unit. The obstruction vanishes after the unramified quadratic extension. Indeed two diagonal entries have valuations of the same parity. After removing square factors their negative ratio is a unit with residue in the prime field and hence a square in the quadratic residue field. Since the real symbol is positive, Hilbert reciprocity forces an odd number of further bad rational primes for the second ternary. They divide the remaining determinant, since a unimodular ternary at an odd prime is isotropic. Solubility over $K$ remains open.

## Replay

After the prerequisites of [PLANE2](PLANE2.md), run

~~~sh
python3 ternary12.py
python3 audit_ternary12.py
python3 rebuild_ternary12.py
~~~

The [audit](audit_ternary12.py) checks primality, both Witt bounds with two diagonalizations, the ternary symbols and six mutations. The [discovery replay](rebuild_ternary12.py) uses the two-variable border from PLANE2 with coordinate nine (one-based), progression index 438 and determinant multipliers $-59,-103$. It extends a four-space in dimension 12 by solving on the four-dimensional orthogonal quotient and intersects the resulting five-space with both border coordinates zero. Kernels and saturation use integer Hermite form and LLL. PARI 2.17.2 with seed one reproduced both files, including replaying the preceding trials at $-69,-93$ for the second. A search returning fewer than four initial directions is skipped, with no exclusion inferred. Discovery choices can vary across versions. The exact certificates do not depend on those choices or the primality of auxiliary moduli.
