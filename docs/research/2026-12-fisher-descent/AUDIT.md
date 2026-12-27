# Higher descent on the Fisher example

The [octic search](OCTIC.md) and [seventh lift](SEVENTH.md) continue this audit. The [seventh pairing](THETA7.md) subsequently resolves the rank interval below and computes the full 2-primary Tate–Shafarevich group.

## Input and rank question

The [Zagreb list](https://web.math.pmf.unizg.hr/~duje/tors/z10.html) credits the original rational curve to Tom Fisher in 2016. The identifier 4.7 means the seventh entry on that page at the time of the calculation. Use the exact coefficients in fisher.json if the page order changes.

The model $y^2+xy=x^3+a_4 x+a_6$ becomes $Y^2=X(X^2+AX+B)$ by setting $X=4x-r$, $Y=4(2y+x)$, where $r$ is the rational root of $t^3+t^2+16a_4t+64a_6$. Here $A=3r+1$ and $B=3r^2+2r+16a_4$. The twist multiplies $A,B$ by $d,d^2$, respectively. In both cases $A^2-4B$ has squareclass

$$
d=23\cdot31\cdot163\cdot2801\cdot5059=1646853330721.
$$

The base has cyclic torsion of order ten and gains full 2-torsion over the indicated quadratic field. The two split primes 17 and 19 have good reduction and both reductions have order 20. Prime-to-residue-characteristic torsion injects at each, so the quadratic torsion has order exactly 20. The four base points are independent by reduction modulo 3 in groups of points at 29, 41, 59 and 73. Each group used has 3-part of order 3. The four resulting rows have rank four over the field with three elements. A relation could first be divided by the common 3-part of its coefficients since the rational torsion has no 3-part.

The squareclass implementation and PARI ell2cover agree on 2-Selmer dimensions 5 for the base and 3 for the twist. Each curve has one nonidentity rational point of order two. Thus the base rank is four and the twist rank is at most two. The quadratic rank is their sum by the rational eigenspace decomposition for the nonidentity automorphism. Rank six requires two twist directions. One non-torsion point would suffice with the additional parity input, since the twist sign is positive.

## What the four-coordinate data mean

Write $Q,U,V$ for each triple in fisher.json. On $w^2=Q$ the map to the minimal twist $F$ is given by

$$
x=U/Q,\qquad 2y+x=V/w^3.
$$

The checker proves the Weierstrass identity, checks coprimality, and matches the binary quartic invariants to the twist up to a rational change of scale. Since the abscissa has degree eight on the covering curve, the morphism has degree four. Its induced endomorphism of the Jacobian is multiplication by 2 up to sign. Indeed rational endomorphisms of an elliptic curve over the rationals act faithfully on a one-dimensional rational differential space. The only possibilities are integral multiplications. The two factorizations of $4U-rQ$ yield $1365$ and $35$ times squares. The point $(0,0)$ in the translated twist model gives the squareclass $B=7847742210$ modulo squares. The three classes are independent. This is the projection of the 2-Kummer map to the quotient by the dual 2-isogeny.

Let $p_1,p_2$ be the two rows labeled p and $q_1,q_2,q_3$ the three rows labeled conic. Each row encodes a binary quadratic. At scale $k$ the third curve is

$$
p_i(X_0,X_1)=k q_i(X_2,X_3),\quad i=1,2.
$$

It maps to the original quartic by retaining the first two coordinates and setting $w=kq_3(X_2,X_3)$. The invertible conic parametrization and the two nonvanishing resultants give a degree-two map. The two possible signs of the second coordinate block give the two geometric preimages generically.

The fourth curve is a smooth intersection of two quadrics in projective three-space. Quadratic coefficient vectors use the ten monomials $x_i x_j$ in lexicographic order with $0\le i\le j\le3$. Off-diagonal entries are full coefficients. The first four output quadrics in map give the coordinates on the third curve. Substitution in each equation gives zero in the degree-four quotient by the two input equations. The fifth output quadric witnesses the square of the tangent norm up to the fourth scale $h$. The verifier constructs the space of degree-four relations directly using the twenty products of the equations by monomials. Its dimension must be nineteen.

For all 32 intersections the determinant quartic of the pencil of twice-symmetric matrices has nonzero discriminant and invariants matching $F$ up to rational fourth and sixth powers. The two equations define a smooth genus-one curve with Jacobian $F$. The third curve has different $j$-invariant. A nonconstant map given by four quadratic forms on a degree-four curve has degree at most two to another degree-four model. Degree one would force an isomorphism. It follows that these maps have degree two and have no base divisor. The composite to the original quartic induces multiplication by 2 up to sign. These are 4-coverings of $F$.

The two conjugate pairs of singular cones on the third curve supply the two companion constructions in fifth.py. The exact relations and local offsets return 32 fifth-scale candidates for each model. Only one of those fifth-scale choices is needed in the proof below. The independent 8-cover checks use the final forms directly.

## The verified lift to 8

Use the second initial quartic, $k=-13178340870$ and $h=138$. Write $C$ for this fourth curve, and $H$ for its hyperplane class. The file cover8.json contains the same two quadrics, the rational form $f$, the positive scale $m=1558728490$, and three forms over $L=\mathbf Q(\sqrt{224221206})$. We denote the two linear forms by $l,z$ and the quadratic form called cross by $R$. The entry d in this file denotes an element $\delta$ of $L$, distinct from the rational field parameter of the example. Each element of $L$ is encoded by the numerator and denominator of its rational and irrational coordinates. The independent polynomial calculation verifies on $C$

$$
f(l^2-\delta z^2)=mR^2.
$$

The determinant pencil is irreducible of degree four over the rationals. Over $L$ it factors into two conjugate quadratics. The checker recovers the factor with discriminant $\delta$ and works in the quartic field generated by $\sqrt{\delta}$. Restricting the corresponding singular quadric to one of the planes $l\pm\sqrt{\delta}z=0$ gives rank one. This is the tangent-plane criterion for the rank-three cone. Conjugation gives the other tangent at its paired cone. The discriminant of the full pencil is nonzero. Its four singular members are distinct.

Write $2A_i$ for the tangent-plane divisor on $C$ from the $i$-th cone. The $A_i$ are the four distinct half-hyperplane classes. Their pairwise differences give the three nonzero points of the geometric 2-torsion. This is the pencil description in §7 of Fisher. Number the paired cones 1 and 2. The displayed identity gives

$$
\operatorname{div}_0(f)=2(\operatorname{div}_0(R)-A_1-A_2).
$$

Consequently the class of its half-divisor minus $H$ is $A_1-A_2$, the rational nonzero 2-torsion class. The smooth normalization of $w^2=f/m$ is a connected étale double cover $\pi:D\to C$. Here $w$ has weight one.

Put $J=R/w$. On $D$ one has $J^2=(l+\sqrt{\delta}z)(l-\sqrt{\delta}z)$. Over the algebraic closure the pulled-back linear factors have square roots as sections of the same line bundle of class $\pi^*A_1=\pi^*A_2$. The product of the sections can be chosen to equal $J$. Therefore $l+J$ is half the square of their sum. Conjugating $L$ exchanges the two pairs of cones. It follows that

$$
P=N_{L/\mathbf Q}(lw+R)
$$

has even divisor on $D$. Its half-divisor relative to $2\pi^*H$ represents $\pi^*(A_1+A_3-H)=\pi^*(A_3-A_1)$. This class is nonzero, since the kernel of pullback has order two and is generated by $A_1-A_2$. Hence a second square root of the indicated type gives the dual isogeny step on Jacobians. The two steps together induce multiplication by 2 up to sign.

Reduce $P=P_4+wP_3$ using $w^2=f/m$. Let $c$ be the positive rational content of the two coefficient vectors together, in the free quotients of the integral degree-four and degree-three polynomial lattices by the saturated equation relations. The routine cons in pushout.py computes this via unimodular row operations and checks the transformation identities. The certified final curve is the smooth normalization of

$$
w^2=f/m,\qquad v^2=(P_4+wP_3)/(10230c).
$$

The map to $F$ has degree $64=8^2$. This is an **8-covering**. A 64-covering would have degree $4096$. The raw square-root equations may be singular, and the argument concerns their function fields and smooth projective models.

## Local certificates and unlisted places

The finite set used for the selected curve is

$$
S=\{2,3,5,7,11,13,23,31,163,2801,5059,3397291\}.
$$

For the 32 fourth curves, local.json supplies a primitive residue vector for each finite place. If a two-column Jacobian minor has valuation $e$ and both residual valuations are at least $r>2e$, fixing the other variables and applying Hensel gives an exact solution congruent modulo $p^{r-e}$. The real certificate fixes the first two coordinates, eliminates the fourth variable and brackets a simple sign change with a nonvanishing denominator. These tests are independent of the local sampling used during construction.

The selected final curve has separate data in places8.json. A witness contains the four coordinates and a rational approximation to $w$. The checker first lifts the two quadrics. It propagates the resulting precision through the division by $m$, checks the strict Hensel inequality for the first square root, then bounds the error in the last radicand coefficient by coefficient. It checks valuation parity and the unit squareclass, using the residue modulo 8 at 2. Some choices of local point on the fourth curve fail the last test. The saved witnesses specify compatible choices. The real test uses exact Sturm counts on a rational interval. Writing $e=P_4/(10230c)$ and $b=P_3/(10230c)$, positivity of $f/m$ and either $e>0$ or $e^2-(f/m)b^2<0$ ensures that a sign of $w$ makes the final radicand positive.

At primes outside $S$ the fourth curve is smooth by the determinant discriminant test. The two scales are units. The minors of the coefficient rows of the two quadrics and $f$ have gcd one, so $f$ is primitive on the curve. Its divisor has even horizontal multiplicities and zero vertical multiplicity. The corresponding double cover extends étale over the smooth model by dividing out the even divisor locally. Its nonzero geometric 2-torsion class stays nonzero by good reduction at odd primes. In particular its special fibre is geometrically integral. The primitive normalization by $c$ does the same job for the last step. In more detail, the complete intersection ideal has constant Hilbert function at these primes, so saturation introduces no new relations modulo such a prime. The generic point of the first double cover of the special fibre has basis $1,w$ over the underlying function field. At least one of the normalized even and odd parts is nonzero there. This proves zero vertical multiplicity. The second nonzero class likewise specializes injectively. The smooth genus-one reduction has a point by the Hasse bound, which lifts. This also explains why a denominator introduced by a choice of tangent coordinates need not enlarge $S$.

## Consequences for the Selmer group

Use $S_i(F)$ for the successive images on the side mapping into $F(\mathbf Q_v)$ modulo the dual isogeny, and $S_i(G)$ for the other side, where $G$ is 2-isogenous to $F$. Thus $S_2(F)$ is the image of the full 2-Selmer group of $F$ in the rational squareclasses, with analogous definitions at 4 and 8.

The three independent classes $B,1365,35$ give $\dim S_2(F)=3$. The projection is injective by the computed dimension of the 2-Selmer group. In the standard isogeny exact sequence the entire opposite first Selmer group must then be the boundary of $G[\hat\phi](\mathbf Q)$. Its dimension is one, since $F$ has just one nonidentity rational 2-torsion point. This line comes from rational torsion and survives at all levels. The even-index pairings in [Fisher, Theorem 2.1](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.pdf) thus vanish. Each odd-index step can drop the dimension only by an even number.

The explicit locally soluble 8-cover above $35$, together with rational torsion, gives $\dim S_6(F)\ge2$. Starting at three, the parity of the drops forces $\dim S_6(F)=3$. Consequently the maps from the 4- and 8-Selmer groups to the 2-Selmer group are onto. The reductions follow the specified maps, since the degree-four maps between successive full coverings induce multiplication by 2 with a consistent choice of sign. Equivalently, a lift projecting to a given initial quartic can be identified after choosing geometric origins compatibly.

By the Kummer exact sequences the kernel of reduction from level $2n$ to 2 is the $n$-Selmer group modulo the image of $F[2](\mathbf Q)$ under its $n$-Kummer map. For $n=2,4$ this image has order two because the rational torsion has order two. Thus the two Selmer orders at 4 and 8 are 32 and 128. The image of multiplication by 4 at level 8 has order four. Indeed the reduction to 2 is onto and the inclusion back has kernel the boundary of the rational 4-torsion, of order two. The structure is $C_2\times C_8^2$. This argument does not assume finiteness of Sha. If the rank is zero, restriction of multiplication by four to the rank-zero Kummer subgroup is zero and its nonzero element is not itself divisible by two in the Selmer group, since it reduces to the nonzero torsion class at level 2. The quotient by it has type $C_8^2$. At rank two, the Kummer image already exhausts the 2-Selmer group.

## Search and adversarial checks

At an odd prime a rank-one member of a reduced pencil forces a linear congruence. A split rank-two member forces one of two congruences, and an anisotropic rank-two member forces the common radical. Taking all combinations and pulling the equations back to each sublattice retains every primitive point. The two rational equations may be resaturated after the change of variables. Branches contained in $p\mathbf Z^4$ cannot contain an original primitive point. Stopping early keeps the whole current lattice. The main search intersects the lattices for the five primes of $d$ and optionally refines large boxes at small primes. It checks the product of the coprime indices and inclusion into both input lattices. For a basis matrix $V$ and height $H$, each coordinate of $V^{-1}x$ is bounded by $H$ times the absolute row sum. The search enumerates the three smallest ranges and solves the last quadratic exactly, including linear and zero specializations.

The independent elimination check uses an adjugate bound and a resultant modulo 1000003, followed by direct integer testing of every possible fourth coordinate for modular survivors. It shares the lattice construction. The two runs agree on all 32 models, 6,656 initial lattices, 54,468 final boxes and 41,319,868 triples. Counts include overlaps. Planted rational points survived the local lattice tests at seven primes and a small-box brute-force comparison passed. Five deliberately damaged inputs were rejected, including a changed tangent, cross term and last scale. The checkers use independent symbolic and integer arithmetic for the main covering identities. The two initial dimension computations both use PARI arithmetic. No outside referee or independent machine is implied.

During development one native experimental conic search aborted on cleanup in the cypari wrapper. The checked-in seed contains the resulting rational witnesses. Their exact identities were separately verified, the reconstruction replays without that search, and the independent check of the final 8-covering uses neither its code nor its numerical output as a premise. The current implementation does not automate the choice of a suitable tangent and norm solution on a new nonsplit example.

## Priority check on 27 December 2026

- [Andrej Dujella’s quadratic table](https://web.math.pmf.unizg.hr/~duje/tors/torsquad.html) gives the Helm–Voznyy rank-five result. The rational input and its four points were known to Fisher.
- [Tom Fisher, Higher descents on an elliptic curve with a rational 2-torsion point](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.html), especially §§2, 5 and 7–9, supplies the isogeny filtration, cone tangents, companion models and restriction of scalars. His §8 treatment has a full rational 2-torsion hypothesis. The present example has only one nonzero rational 2-torsion point. The conjugate-pair verification above is specific to the exhibited equations.
- [Fisher and Sills, Local solubility and height bounds for coverings of elliptic curves](https://arxiv.org/abs/1103.4944) treats local tests, different models and point searches. [Cremona, Fisher and Stoll](https://arxiv.org/abs/0908.1741) treat minimisation and reduction. The reduction here uses a limited set of transformations, with no minimality claim.
- [Magma’s acknowledgements](https://magma.maths.usyd.edu.au/magma/acknowledge) credit pre-existing 8-descent work by Sebastian Stamminger and Tom Fisher. We make no priority claim for 8-descent, high descent by isogenies or the search strategy.
- Searches for the twist parameter, original coefficient, record field and higher-descent methods did not identify a published calculation settling the rank of this particular twist. Private computations may exist. The contribution offered here is a reproducible, example-specific certificate and search result.
- The [December BSD announcements](https://github.com/openai/math/blob/main/history.md#december-25-2026) were not used in the certificates. Invoking rank parity in discussing the target is separate. No analytic leading coefficient, saturated regulator or point-height cutoff was deduced from the announcements.
