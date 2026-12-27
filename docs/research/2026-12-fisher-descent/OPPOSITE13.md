# The third pairing on the 2-isogenous curve for entry 13

**Result.** The twist in row 13 has rational rank at most two. This gives a quadratic rank upper bound of six for the original curve. The new obstruction on the opposite side has sign $(-1)^{\Theta_3^G(-31935,34665)}=-1$.

The pairing calculation needs only [opposite13.py](opposite13.py), [opposite13.json](opposite13.json), [curves10.json](curves10.json) and SymPy. Run `python3 opposite13.py` with assertions enabled. For the initial 2-Selmer bound use [search10.py](search10.py).

## Orientation and rank deduction

Translate the rational point of order two as in [the initial audit](AUDIT.md) to get the base equation $Y^2=X(X^2+AX+B)$. Write $D=-1605262625535$ and $C=A^2-4B$. The twist $F$ has coefficients $DA,D^2B$, and the quotient $G$ by its rational 2-torsion has coefficients $a=-2DA$, $b=D^2C$. Each has just one nonzero rational point of order two since $C$ and $B$ have respective squareclasses $D$ and $10276534470301$. Write $\phi:F\to G$, and label the two sides of [Fisher's filtration](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.pdf) by their target curves, so $S_1(G)$ contains $G(\mathbf Q)/\phi F(\mathbf Q)$.

Let $t=\dim S_1(G)$. The two certified images in $S_3(G)$ below have nonzero alternating pairing, so Theorem 2.1 of Fisher gives $\dim S_4(G)\le t-2$. This bounds the rational quotient on $G$. On $F$, the rational quotient by the dual isogeny has dimension at most $\dim S_2(F)\le 5-(t-1)=6-t$. The initial 2-Selmer bound on $F$ is five, and the standard exact sequence gives kernel of dimension $t-1$ for projection to $S_2(F)$ since the rational 2-torsion of $F$ maps to zero under $\phi$ and the dual kernel has two rational points. The two rational quotient dimensions sum to the rank plus two by composing the isogenies. Thus the rank is at most two.

## Explicit chain of covers

Matrices with three columns act on the Veronese column with entries $X^2,XY,Y^2$. The two rows of the certificate use

| $\alpha$ | $k$ | $m$ |
|---:|---:|---:|
| $-31935$ | $934822610$ | $570$ |
| $34665$ | $-555$ | $-3885$ |

Start with $C_1$ given by $w^2=\alpha u^4+a u^2 v^2+(b/\alpha)v^4$. Its map to $G$ is $(\alpha u^2/v^2,\alpha u w/v^3)$ and represents the squareclass $\alpha$. Write $(S,U,N)$ for the forms in `R`. The checker verifies $N^2=\alpha S^2+aSU+(b/\alpha)U^2$.

The second curve has $u^2=kS(t),\ v^2=kU(t)$ with $t=(t_0,t_1)$ and maps to the first by $w=kN(t)$. The matrices `P0` and `P1` parametrize the conics $u^2=kS(t)$ and $v^2=kU(t)$ respectively, with the first two rows giving $t$. Denote these two-row maps by $P_0,P_1$, and the third rows by $H_0,H_1$. The third curve is

$$
 P_0(X)=mP_1(Y),\qquad X=(X_0,X_1),\quad Y=(Y_0,Y_1).
$$

It maps to the second via $t=P_0(X)$, $u=H_0(X)$ and $v=mH_1(Y)$. All three conic matrices are invertible. The two branch divisors of $S,U$ on the parameter line are reduced and disjoint since $\alpha b (a^2-4b)\ne0$. This gives the smooth genus-one second curve. Each map has degree two by recovering the parametrizing point and then choosing a relative sign. The third curve is smooth by its determinant discriminant. Uniqueness of the rational order-two subgroup on each Jacobian forces the maps on Jacobians to alternate between the two dual isogenies.

## Tangent, local checks and sign

For the first row use the singular member of the pencil for which the $X$-block, the first row of $P_0$ plus $e$ times the second row, has rank one. Here $e$ lies in $\mathbf Q(\sqrt{50266561})$. Completing the square gives a ternary matrix on $(X_0+c X_1,Y_0,Y_1)$. The stored `z` is an isotropic vector for it. The code obtains the tangent at this point and checks that the stored quadratic `norm` is proportional to the product of this plane and its conjugate. The product is rank two. The two distinct singular cones give distinct half-hyperplane classes, whose difference is the unique nonzero rational 2-torsion class. Thus the norm divided by the square of a linear form gives the pushout for the next lift by Fisher's pencil description in §7.

The checker verifies that the determinant discriminants and the gcd of maximal minors of the equations with the pushout have no prime factors outside the listed set. Away from this set the reductions are smooth and the primitive quadratic has vertical order zero. Its horizontal divisor is even, so there is no contribution at these good odd primes. At each listed prime the certificate gives a primitive vector for the third curve. If the two residuals have valuations at least $n$ and a Jacobian minor has valuation $j$, the checker requires $n>2j$, giving an exact lift modulo $p^{n-j}$. It requires $n-j$ to exceed the pushout valuation by more than $2v_p(2)$ for the first row. At infinity the supplied $X$ gives $kU(P_0(X))>0$, and a choice of square root yields positive first Veronese coordinate after inversion of `P1` and division by $m$. The real Hilbert symbol is trivial because $34665>0$.

The factors against $34665$ are negative exactly at $3,2311,21751$. This proves the sign in the opening display. In the exploratory computation PARI's separate `ellrank` on $G$ gave $[0,2,4,[]]$, consistent with this bound.
