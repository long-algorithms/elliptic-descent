## Two odd-sign twists ruled out by fourth-step descent

Run `python audit_odd.py` in this directory. The computation reads `odd.json`
and `curves10.json` and imports exact invariant routines from `audit.py`.
Use the initial 2-Selmer bounds from `search10.py` separately.

| Row | Twist d | Isogeny class β | Negative Hilbert symbols | Twist rank at most |
| --- | ---: | ---: | --- | ---: |
| 6 | 431209253497 | 649849 | 649849 | 1 |
| 19 | −735102610552871 | −3399 | ∞, 3, 11 | 1 |

Write the twist as
$E:y^2=x(x^2+Ax+B)$, put $C=A^2-4B$, and write
$E':y^2=x(x^2-2Ax+C)$ for the quotient by $(0,0)$.
The checker compares the coefficients with the base model and verifies that
$d$ is the squarefree representative of $C$. Take $S$ to contain
infinity and the primes dividing $2BC$. A JSON key of 0 denotes infinity.

Each pair $F,G$ cuts out a smooth genus-one curve $X$ in projective
3-space. Quadratic coefficients are in lexicographic order on $i\le j$.
The binary quartic obtained from the determinant of the pencil of Hessians
has nonzero discriminant supported on $S$. Its invariants identify the
Jacobian with $E$ over the rationals. A hyperplane cuts out a rational
divisor of degree four, so $[X]$ is killed by four.

For the quadratic form $H$ in `pushout`, substitution into all three
quadrics in the first affine chart gives zero modulo $r(z)^2$ for
a squarefree quartic $r$, with last coordinate $z$. This accounts for
the entire intersection of length eight by Bézout, since the three quadrics
are linearly independent. Thus $H$ cuts out $2D$. The four points
of $D$ span projective space, checked by the rank of the four coordinates
modulo $r$. They cannot form a hyperplane section. Since the hyperplane
linear system is complete by Riemann–Roch, the class of $D$ minus
a hyperplane section is nonzero. It is therefore the unique nonzero
rational point of $E[2]$, and $H$ divided by a squared linear form is
a pushout function for that point.

The class $\beta$ belongs to the Selmer group for $E\to E'$.
At each place in $S$ the checker tests the classes of the identity
and $(0,0)$ on $E'$, then uses the stored $x=z/2$ if necessary.
For $X$ at a finite place, let $n$ be the minimum valuation of the
two residuals and $e$ the minimum valuation of the Jacobian minors
of order two at the stored vector $w$. The inequalities
$n>2e$ and $n-e>v_p(H(w))+2[p=2]$ ensure a Hensel lift
preserving the squareclass of $H(w)$. At infinity, elimination gives
a sign-changing polynomial on a rational interval on which $H$
never vanishes. Outside $S$, good reduction gives local solubility and
the isogeny Kummer image is the unramified subgroup containing $\beta$.
The gcd of the three-row minors of the coefficient matrix of $F,G,H$
is one. Thus $H$ does not vanish identically on any good special fibre
outside $S$, so its divisor on the smooth integral model has no vertical
part. The horizontal part is even, giving trivial symbols there.

By the pushout formula in
[Tom Fisher, Higher descents on an elliptic curve with a rational 2-torsion point, §3](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.pdf),
the product of $(H(P_v),\beta)_v$ computes the Cassels–Tate pairing
of $[X]$ and the image of $\beta$ in $\mathrm{Sha}(E)$ in multiplicative
notation. In each case this product is $-1$. The two classes, killed
by four and two respectively, generate a finite noncyclic 2-group by
alternation of the pairing. Consequently $\dim_{\mathbf F_2}\mathrm{Sha}(E)[2]\ge2$.
The 2-Selmer bound of four and one rational 2-torsion dimension then
give twist rank at most one by the Kummer exact sequence. Adding the
base rank four bounds the rank over the quadratic field by five.
This upper bound requires neither a parity assumption nor finiteness of
the whole Tate–Shafarevich group.
