# Entry 12. The companion quadric has a point over M

28 December 2026. For the particular member of the [third pencil](THIRD_PENCIL.md) chosen for Fisher entry 12, the quadratic form has **Witt index exactly one over the degree-eight field**. This result uses no BSD or GRH assumption. It establishes existence. Computing coordinates for the tangent construction is still open. A point on this quadric would not itself be a point of infinite order on the twist.

## Certificate

Use the verified nonsingular matrix $B$ and fields $K,L,M$ of [the congruence calculation](PLANE2.md). Both the coordinate change and the earlier common rescaling preserve the zero locus up to isomorphism. All coordinates below use the symmetric matrix convention.

At the eight real places, in lexicographic sign order $(-,+)$ for $r,\epsilon,e$, the positive indices are
$$
 2,\ 1,\ 2,\ 3,\ 2,\ 2,\ 2,\ 2 .
$$
In particular all are indefinite and the global Witt index is at most one.

### Reduction to 23 rational primes

Let $m$ be the lcm of the rational denominators in $B,q,\delta$, in the tower bases of the previous calculation. Outside $m$ the generators and entries are integral locally. Let $g$ be the gcd of the numerators of the absolute field norms of the ten distinct indexed three-row, three-column minors of $B$ (one from each transpose pair, including principal minors). It has 1,971 bits. The code checks primality and exhausts $2mg$ by division. Its prime support is

~~~text
2 3 5 7 13 19 29 43 71 73 89 137 173 251 401 4019
23059 24799 203659 6656483 7884004440166457
1249338306145726421857 206253114990847763081202284111243297675789
~~~

For any other rational prime, some such minor has unit norm. That minor is a unit at **every** place over the prime by integrality. The reduction therefore has rank at least three. Over an odd finite field its nonsingular part contains a nontrivial zero, which is smooth on the original reduction. Hensel lifting proves isotropy. This permits an unfactored determinant even in dimension four.

### The 93 remaining places

[The verifier](companion_local12.py) builds a power basis with generator
$\sqrt{\mathrm{den}(q_a)}\,\epsilon+856047e$, where $q=q_a+r q_b$. It checks invertibility, irreducibility and certification of the PARI integer basis (empty nfcertify result). It decomposes each listed prime and checks the local degree sums. Write $a_0,\ldots,a_3$ for the successive diagonal pivots of $B$.

* At 78 places of odd residue characteristic three pivots have the same valuation parity. Scale by a common scalar and by squares in the variables to get a unimodular ternary subform. Apply the finite-field argument above.
* At 13 other odd places two pivots have $-a_i a_j$ a local square. The code removes an even power of a uniformizer and tests the residue by exponentiation. This gives a binary zero.
* At both dyadic places the ramification index is four and the residue degree is one. Let $\pi$ be the uniformizer from the prime decomposition, $x=-(a_0+t a_2)a_1$, and $v(\pi)=1$. The following witnesses in the recorded run satisfy $v(x/\pi^{v(x)}-y^2)\ge9>2v(2y)$. The checker searches the 16 possible masks with constant term one to allow for uniformizer choices.

| $v(a_0)$ | $t$ | $v(x)$ | $y$ |
|---:|---:|---:|---|
| 38 | 1 | 76 | $1+\pi^3$ |
| 18 | 0 | 40 | $1+\pi$ |

Thus $x$ is a square, so setting coordinates zero and two to $1,t$ and coordinate three to zero leaves a soluble equation for coordinate one (indices start at zero).

The [Hasse–Minkowski theorem, Theorem 6.1](https://www.math.uni-sb.de/~ag-schulze/rsp_lecturenotes_quadraticforms.pdf) now gives a nonzero zero over $M$. Together with the real bound this proves the claim.

## Cross-check

After [the existing checks](PLANE2.md), run with assertions enabled and cypari2 available (PARI 2.17.2 in this run).

~~~sh
python3 companion_local12.py
python3 audit_companion12.py
~~~

[The audit](audit_companion12.py) reverses the basis and checks real signs by exact comparisons in the quadratic tower, using the norm when summands have opposite signs. It recomputes cofactors by inversion over the power basis. At the 60 exceptional places with nonsquare determinant, a nonsingular quaternary form is automatically isotropic by local classification. At the 33 with square determinant, it checks the full Hasse invariant against $(-1,-1)_v$, the invariant of two hyperbolic planes. The first script also tests the equivalent ternary symbol on this subset. The explicit local witnesses suffice on their own. The cross-check shares field setup and PARI arithmetic.

[Separate rational restrictions](TERNARY12.md) address the search for coordinates. The existence result above does not imply solubility of a prescribed section, existence of a common point of two quadrics, a ninth sign, or a rank result.

## Coordinate search

[A soluble ternary section over M](SECTION12.md) is now available with an independent last-place check. Global coordinates on that conic remain open.
