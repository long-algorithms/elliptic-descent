# Entry 12. A local exclusion for the entire trial 424 line

The [octic search](OCTIC64.md) failed on the first seven-equation map in trial 424. Two more parameters, 10731 and 14600, also showed failures at 7 and 73. We can now discard **every rational specialization of this line** for the next maximal-space step. This includes rational parameters of arbitrary denominator and the limiting plane. The result leaves individual zeros, other families and the elliptic curve rank open.

## Certificate

Run `python cover12.py` with assertions enabled in the entry 12 directory after the [section archive](SECTION64.md) and [quartic data](QUARTIC64.md) are in place. Use [the map](pencil12map.json) and [the forms](pencil12forms.json). For discovery replay, run [makecover12.py](makecover12.py) after degree4_sieve.py as in the octic search. The direct proof uses no discovery outputs besides these two small arrays. No conjecture or factorization assumption enters the proof.

Let $d=828680528299$ and $k=\mathbb Q(\sqrt d)$. Write $u_1,\ldots,u_8$ for the rows of the map in the original ternary coordinates. Use
$$
u_1+t u_7,\quad u_2+t u_8,\quad u_3,\ldots,u_6.
$$
These are the first copy of $T+tE$ in the doubled space, up to common scaling. The second copy is obtained by quadratic multiplication in the discovery construction. The eight original rows are independent over $k$, verified by rational rank 16 after adjoining their multiples by $2\sqrt d$.

Let $C$ be the eight covectors of the octic search. Their span is stable under the quadratic action. Form the matrix whose eight rows are the flattened Gram matrices obtained by applying $C$ to the original pairing on the six moving vectors. The checker writes this matrix as
$$
W\binom{\operatorname{vec}G(t)}{\operatorname{vec}H(t)}
$$
with a constant rank-two rational matrix $W$. Applying the value action of $2\sqrt d$ first replaces $W$ by
$W\left(\begin{smallmatrix}0&2\\2d&0\end{smallmatrix}\right)$.
Both identities are checked directly at $0,1,-1$, enough by degree two. Thus $H+\sqrt d\,G$ represents the induced $k$-form, since the coordinate pair $(g,h)$ represents $h+\sqrt d\,g$. Vanishing of all eight polar restrictions on a three-dimensional $k$-space would require this six-dimensional form to be hyperbolic.

## Exhaustive local check

At each prime choose the indicated root of $d$ and lift modulo $p^{40}$. Each affine residue disc is $t=a+ps$. For the last disc use $1/t=ps$ and divide the first two moving vectors by $t$ before specializing. This covers the whole projective line.

| Prime | Root modulo $p$ | Discs | Valuations of the determinant in these charts | Hasse invariant |
|---:|---:|---:|---|---:|
| 7 | 6 | 8 | seven at 4, one at 6 | −1 throughout |
| 73 | 49 | 74 | all at 6 | −1 throughout |

In each chart only two vectors vary, linearly. Every minor has degree at most four by determinant multilinearity in the rows and columns, also after a constant change of basis by Cauchy–Binet. For each disc choose a constant basis invertible modulo $p$. For every leading minor with value of valuation $n<40$ at zero, check agreement modulo $p^{n+1}$ at $s=0,1,2,3,4$. The Vandermonde determinant is a unit at both primes, so the valuation and leading residue are fixed on the entire disc. This argument holds for the actual lifted root by the precision check.

The diagonal square classes are products of consecutive leading minors starting with 1. In each disc the negative determinant is a square, but the pairwise Hilbert product is $-1$. Three hyperbolic planes have invariant $(-1,-1)_p^3=1$ here. The checker repeats the calculation with another basis selection and verifies the elementary residue-symbol computation using PARI Hilbert symbols. Either prime independently excludes the requested three-space. The second place above the same prime need not have a constant invariant.

The conclusion applies to any choice of rational intermediate six-space in this doubled span whose quadratic closure has dimension twelve. Such a closure equals the full span. It does not preclude a smaller isotropic subspace or a different route to the original conic.
