# Fisher 12. An explicit soluble plane section over M

The [companion quadric](COMPANION_LOCAL12.md) admits a specific nonsingular **ternary** restriction over $M$ with a nontrivial $M$-zero. This replaces the four-variable problem by finding coordinates on a known soluble conic. The section is over $M$ itself. It need not lie on either [earlier rational restriction](TERNARY12.md).

## Statement and replay

In [the reduced coordinates](PLANE2.md) restrict $B$ to the three rows
$$
 (1,0,0,0),\qquad (0,1,0,0),\qquad (0,0,P,T).
$$
Here $P=1075886018481$ and the eight rational coordinates of $T$ are given at the top of [section12.py](section12.py), in the order $1,r,\epsilon,r\epsilon,e,re,e\epsilon,re\epsilon$. Write $H$ for the resulting symmetric matrix. The verifier checks that $T$ is integral in the certified integer basis. This matters for the support argument, since denominators in the tower basis alone can be misleading.

With the same prerequisites as the companion proof, run in order with assertions enabled

~~~sh
python3 section12.py
python3 section_residue12.py
~~~

The first run includes an unconditional PARI isprime test. The [residue audit](section_residue12.py) uses the primality check from that run.

## Proof

At the eight real places the positive indices in the previous order are $2,1,1,2,1,2,2,2$. The same 23 rational primes as in the companion proof give 93 finite places to check first.

* At 71 odd places all three diagonal valuations have the same parity. Rescale and use a smooth residue zero.
* At 20 odd places the negative product of two pivots has even valuation and square unit residue, so a binary subform splits. An additional test with the local Hilbert symbol agrees at all 91 odd places.
* At the two dyadic places the witness test of the companion proof works again, now using the actual third pivot of $H$. In order of decreasing valuation of the first pivot, the pairs $(t,\mathrm{mask})$ are $(1,4)$ and $(0,1)$. The tested valuations of the negative products are 76 and 40. The square approximations are verified modulo the ninth power of the prime.

The absolute norm of $\det H$ is an integer of 3,847 bits. Removing every power of the 23 listed primes leaves a single **prime of 1,825 bits**, to exponent one. Outside those 23 primes the entries are integral. The norm formula therefore leaves precisely one more exceptional place, of residue degree one and determinant valuation one. Everywhere else the reduction is a nonsingular ternary at odd characteristic and has a smooth zero.

By Hilbert reciprocity the symbol for this ternary at the last place must also be positive. As a separate check the second script recovers residues of $r,\epsilon,e$ at that prime successively. For an element $x=\det H$ it takes the linear roots given by $N_{M/K}x$, $N_{M/L}x$ and $x$ in the respective generators, verifies all three defining equations, and computes the Gram matrix again in the prime field. The negative of the first binary minor is a nonzero square. Hence the binary restriction has a smooth zero there. Either argument closes the local check.

Hasse–Minkowski proves the assertion with no BSD or GRH assumption. A nonzero solution $(x,y,z)$ gives $(x,y,Pz,Tz)$ on $B$. This is an existence proof. No global coordinates, tangent, ninth pairing, or new rank bound are claimed.

## How the section was found

Fix the first binary block, whose determinant is $b$, and write $a=B_{00}$. On a third row $(0,0,U,V)$ the determinant is a binary form $G(U,V)$. The local test is $(-b,-abG(U,V))_v$. On the chart $U=1$ the initial choice $V=0$ failed at places over 7, 13, 19 and 251 and at a real embedding. For each failed finite place we searched residue classes and uniformizer corrections near a root of the normalized determinant, testing the symbol. We retained enough precision that subsequent changes were by a square factor locally. At the dyadic places we retained the class of the initial determinant.

The Chinese remainder calculation in the PARI 2.17.2 integral basis from companion_local12 gave a representative with column
$(33116340,120,0,176,-236,8,56,-24)^t$ and an ideal containing $m=461753656$. Equivalently take $C=T+5(P-1)$ in the fixed tower basis. We tried
$$
 (U,V)=(1+ms,C-5ms).
$$
The limiting real slope $-5$ passed the real tests. Interpolating the degree-at-most-16 norm polynomial at 17 integer samples allowed a fast preliminary search for prime remainders. Several preliminary hits failed over 401. The successful parameter was $s=2330$. Only the displayed final section is used in the proof, independently of interpolation and search choices.
