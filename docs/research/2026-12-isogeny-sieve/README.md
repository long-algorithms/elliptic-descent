# Fast upper bounds with a rational point of order two

This research prototype handles integral models y² = x(x² + Ax + B) over ℚ. The other roots may be irrational. It gives an upper bound before more expensive 2-descent and Cassels–Tate computations. It does not compute the full 2-Selmer group. For split cubics an independent full-descent implementation can give sharper bounds.

Use Python 3.10+ and cypari2 (tested on Python 3.12 with cypari2 2.2.4 and PARI 2.17.2). Run from this directory.

```python
from cypari2 import Pari
from isogeny_sieve import bound, dimensions
gp = Pari()
print(dimensions(0, -25, gp))  # (2, 1)
print(bound(0, -25, gp))       # 1
```

Reuse one Pari instance per worker. Inputs must be Python integers. Use a separate process per worker and allow for integer factorization time. Both B and C = A² − 4B must be nonzero. The twist by d has input (dA, d²B). The routine makes no analytic assumptions. Run `python3 test_sieve.py` for regression checks.

## Why it works

The 2-isogenous model E′ has coefficients (−2A,C). Use the classical x-coordinate maps on E and E′, sending infinity to 1 and (0,0) to B and C respectively. Their kernels are the images of the incoming isogenies. The sum of the two global image dimensions minus two equals the rank, including when the cubic splits. This is ordinary two-isogeny descent. See Silverman and Tate, *Rational Points on Elliptic Curves*, Chapter III, and [Fisher, higher descents with a rational 2-torsion point](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.pdf).

Outside primes dividing B the x-coordinate has even valuation. Indeed for negative valuation the cubic term dominates, and for positive valuation Bx dominates. Use −1 and the prime divisors of B as generators and apply the same argument to C. PARI proves the support primes and the code checks completeness. Over the reals negative x is impossible if B is positive and either A is negative or C is negative.

At a finite prime compute the order of each image from local indices. For the incoming map from the other curve, let m be the differential multiplier in the given models, 2 for the map into E and 1 for the map into E′, up to sign. Write u and u′ for the scaling factors to minimal equations of the receiving and sending curves respectively. Then

$$
\#\operatorname{coker}(\phi_p)
=2\,\frac{c_{\rm rec}}{c_{\rm send}} p^{v_p(m u/u')}.
$$

Indeed the multiplier on minimal differentials is m u/u′. The kernel has order two and the quotient of the two Haar volumes for minimal differentials is the ratio of Tamagawa numbers. The identity components have equal volume by equality of the local Euler factors for isogenous curves. Integrating over the map gives the formula. The power of p matters even at odd primes for nonminimal inputs.

At an odd prime only an image of order two requires finding a line. Use the torsion class B if nontrivial. Otherwise a nontrivial C on the dual side imposes its Hilbert orthogonal line by local duality for the isogeny. For odd p, the exponent of the symbol on bit pairs (valuation, nonsquare unit) is the cross product sum plus the product of the valuation bits when p ≡ 3 mod 4. This gives the bit operation in the code.

If both classes are squares let g = min(v(B),v(C))/2. Then p^g divides A. For g even scale the model by p^(g/2). Either B or C becomes a unit. The corresponding local image is then the unit line, which is its own Hilbert orthogonal. For g odd substitute x = p^g z in the quadratic factor. Its discriminant becomes a square and at least one root is a unit, because the scaled constant and discriminant cannot both vanish modulo p. That two-torsion point supplies the odd valuation generator. Computing one residue suffices even for a double root because the discriminant is a square in the local field.

At 2 the code generates actual classes from x = 2ⁿu by testing parity of the valuation and the odd part modulo eight in the curve equation. It stops at the required order. If the finite search misses a generator the entire local condition is omitted, weakening the bound safely. The sign and local constraints are intersected using binary elimination on integer masks.

## Checks and scope

The small-model test compares with exact PARI ranks wherever the bounds coincide, checks invariance under a square scaling and the dual model, and exercises the odd-prime formula using explicit torsion roots. A test passes when the computed bound is **at least** the known rank. Agreement of upper bounds is unnecessary. These are implementation tests, not independent proofs of the PARI routines used for minimal models and reduction. No novelty claim is made for the descent method.
