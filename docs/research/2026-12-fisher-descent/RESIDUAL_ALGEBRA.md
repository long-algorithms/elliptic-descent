# Further integral enlargements exist on both entries

Start from the explicitly constructed lattices for [entry 12](REDUCE12.md) and [entry 16](MAXLOCAL11.md). Here $c$ denotes the smaller of the two bases with polar multiplicities 6 and 24, and $b$ the larger, separately in each row. On 12 the extra base $a$ of multiplicity 16 is left unchanged.

**Claim.** In each case there exists an integral superlattice for all 16 forms with additional index exactly $g=c^2 b^8$. The following numbers are bit lengths, with each product measured after multiplication.

| Fisher entry | $c$ | $b$ | Additional index $g$ | Attainable total variable index | Polar quotient order before | After |
|---|---:|---:|---:|---:|---:|---:|
| 12 | 1,506 | 7,924 | 66,403 | 175,030 | 201,914 | 69,110 |
| 16 | 2,163 | 2,600 | 25,123 | 72,872 | 75,586 | 25,340 |

This is an existence result. No basis of either further enlargement or global zero is supplied. We do not assume primality, squarefreeness, BSD or RH.

## Check on the explicit lattices

Let $L$ be one of the constructed lattices and $G_i$ the integral polar matrices in its basis. Write $L^\#$ for the vectors pairing integrally with $L$ under every $G_i$. The finite group $D=L^\#/L$ is dual to the quotient of the coordinate lattice by the span of all polar rows. At a base $m$ in the table below, the previous index computations give a component isomorphic to $R^k$ for $R=\mathbf Z/m$. This also follows locally from the checks below. All these bases are odd.

| Entry | Base bits | $k$ | Algebra degree $d$ | Module rank $r$ |
|---|---:|---:|---:|---:|
| 12 | 158 | 16 | 8 | 2 |
| 12 | 1,506 | 6 | 1 | 6 |
| 12 | 7,924 | 24 | 4 | 6 |
| 16 | 2,163 | 6 | 1 | 6 |
| 16 | 2,600 | 24 | 4 | 6 |

[The verification program](residual_algebra.py) begins again with the final integral forms. In a linear combination of the $G_i$ it verifies an invertible leading block of size $64-k$ over $R$. Solving those rows with the identity on the last $k$ coordinates produces a matrix $U$. The program checks $G_i U=0\bmod m$ for every $i$. Consequently the columns span the entire common kernel, and $Ux/m$ represents the corresponding element of $D$. The pairings on this component, written with denominator $m$, have numerators
$$
P_i=U^T G_i U/m\bmod m.
$$
One such matrix $A$ is invertible. In particular no larger elementary divisors occur here. For $p^e\parallel m$ the block and kernel show that the $k$ nonunit divisors are all multiples of $p^e$. A primitive kernel vector modulo $p^{e+1}$ would have the form $Ux+p^e y$. Pair with $U$ under the form giving $A$, divide by $p^e$ and reduce modulo $p$. This forces $Ax=0\bmod p$, a contradiction.

The code constructs $T=A^{-1}P_j$ or takes $T=I$ for $d=1$. It verifies the following identities by multiplication over $R$.

* $T$ is self-adjoint for $A$, satisfies a monic polynomial $f$ of degree $d$, and $f'(T)$ is invertible.
* For $r$ explicit vectors the sets of iterates from exponent zero through $d-1$ together form a basis over $R$.
* Every $A^{-1}P_i$ is a polynomial in $T$ of degree less than $d$, and the first $d$ coefficient rows form an invertible matrix.

Thus $S=R[t]/(f)$ is finite étale over $R$, acts by $t=T$ and makes this component free of rank $r$. In fact the argument for existence only requires that the component is free with the displayed polynomial action.

## A common isotropic submodule

Let $\lambda$ extract the coefficient of $t^{d-1}$ in the standard representatives of $S$. The product pairing $\lambda(uv)$ is perfect by its anti-triangular matrix with ones on the anti-diagonal. Hence there is a unique symmetric $S$-bilinear form $h$ satisfying
$$
\lambda(s h(x,y))=(s x)^T A y\qquad(s\in S).
$$
Self-adjointness gives linearity in both variables. Invertibility of $A$ gives perfection of $h$ by injectivity and finiteness. The simultaneous vanishing of the $P_i$ on a pair is equivalent to $h(x,y)=0$.

For $r=6$ decompose $S$ into finite local rings. In each residue field, a nonsingular form of dimension at least three represents zero nontrivially. Indeed in three diagonal coordinates the sets of values $a x^2$ and $-c-b y^2$ each contain more than half the field. The resulting primitive isotropic vector lifts through the powers of the maximal ideal. At each stage correct along a vector pairing to a unit, since twice the pairing is the derivative and 2 is invertible. Choose a partner pairing to one and subtract half its norm times the isotropic vector to make the partner isotropic. Splitting off this hyperbolic plane leaves rank four, so the argument repeats. The two isotropic first vectors give a totally isotropic free direct summand of rank two in each local ring and therefore over $S$. The argument makes no such assertion for rank two.

Write $H$ for this summand. As an $R$-module it has rank $2d$. Adjoining its representatives $Ux/m$ enlarges $L$ by index $m^{2d}$. The pairings are integral by construction, and quadratic values are integral as well because the denominators are odd. The bases $c$ and $b$ are coprime, so the two enlargements can be combined. Cross pairings are integral since their denominators divide both bases.

For the new lattice the polar dual quotient at this component is $H^\perp/H$ inside $D$, using all the pairings. The common perpendicular is the $h$-perpendicular by the verified span. At each of $c$ and $b$, the two orthogonal hyperbolic planes show that this quotient has rank two over $S$, hence order $m^{2d}$. The old order was $m^{6d}$. The overall polar quotient order is therefore divided by $g^2$. This proves the table.

## Replay

Run after generating the two final lattices and their local data, in their respective working directories. The second run changes the kernel probe, cyclic generators, reference form and choice of operator for the higher degrees. Every inverse is checked by multiplication.

~~~sh
python residual_algebra.py 12
python residual_algebra.py 12 --cross
python residual_algebra.py 16
python residual_algebra.py 16 --cross
~~~

The outstanding constructive step is to exhibit the isotropic summands in coordinates over the large coefficient rings and transport them to the integral lattices. This calculation concerns auxiliary forms for the eleventh pairing. It determines neither pairing sign nor twist rank.
