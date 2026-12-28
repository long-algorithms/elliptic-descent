# Fisher 12. Reducing the second normalization equation

The [rank-two transfer](TRANSFER12.md) leaves the equation $R[z]=1$ over $M$. Here a symmetric matrix acts on rows, so $R[z]=zRz^t$. We replace it by a nonsingular binary equation $F[x]=1$. All numerators of the tower coordinates of $F$ have at most **401 bits**, and their common denominator is 303753. The numerator of the absolute field norm of the first diagonal entry falls from 47,585 bits for $R$ to 3,039 for $F$.

## Exact change

[The certificate](norm_small12.json) supplies a scalar $h$, two covectors forming a two-by-two matrix $C$, and the two-by-two Gram matrix $F$. Arrays use the usual eight coordinates. Let $U$ be the change of [the companion reduction](PLANE2.md). Take $T$ to consist of the first two rows of $h\bar U$, where the bar negates $\epsilon$. Define
$$
 A=TRT^t,\qquad Z=CA^{-1}T.
$$
[The checker](norm_small12.py) verifies $\det C\ne0$, $\det A\ne0$, and
$$
 F=CA^{-1}C^t=ZRZ^t.
$$
It checks the last equality directly and also verifies that $-\det F$ differs from the determinant of the reduced companion by a square. Since $R$ has rank two, the two rows of $Z$ span a complement of its radical. Consequently the two equations represent exactly the same elements. A row $x$ with $F[x]=1$ gives the desired row $z=xZ$. The two factors in the original equation are then evaluated with $\ell,Z_{\rm factor}$ from [the preceding step](TRANSFER12.md).

After checking the transfer, run

~~~sh
python3 norm_small12.py
~~~

For a point search one can use

~~~python
from norm_small12 import reduced, check
F = reduced()
# After finding a solution, recover the map to the original four coordinates.
F, Z = check()
~~~

## Reduction method

First conjugate all four rows of the companion change and take the corresponding Gram matrix $R'$. Its entries have a common denominator whose large part, after removing 3, 5, 7, 19 and 73, is $N^2$ for an 8,238-bit integer $N$. In an integer basis of $M$, form the lattice $I$ of multipliers taking every entry of $R'$ into integral tower coordinates. This is a dual Hermite calculation. Take a short vector $h$ of
$$
 (I+N\mathcal O_M)\cap N^{-1}\mathcal O_M .
$$
On this input scaling by $h^2$ reduces the denominators of the matrix to small integers. This is a search choice. There is no assertion that this works for every lattice.

For each of the four basis vectors and its multiples by the integer basis, retain the first two entries of its polar for $h^2R'$. This gives 32 rows on 16 rational coordinates. Compute their row lattice by Hermite form and apply weighted LLL, with weights from the sizes of the tower basis elements across the eight embeddings. Two short rows give $C$. The final identities do not depend on reproducing these basis choices.

## A local criterion

The geometric construction also explains why the normalization should be soluble. Assume the everywhere-local points on $X$ and the distinguished-product square identity on $X$ used in [HALVES9](HALVES9.md). At a place of $M$, choose a local point of $X$ away from the finitely many exceptional zeros and poles. This is possible by smoothness. Denote the matrices of products and of their conjugate sections evaluated there by $S_0,S_1$. Choose the distinguished section first and write $m_i=(S_i)_{00}$. Rank one gives $S_i=m_i y_i y_i^t$ with $(y_i)_0=1$ by division by $m_i$. The square identity gives $m_0m_1=w^2$ in the local field. The transfer says
$$
 m_0 R[y_0^t]=m_1(\gamma^t y_1)^2 .
$$
Hence $R[y_0^t]=(w\gamma^t y_1/m_0)^2$ is a nonzero square, which yields a local representation of one. This argument needs the product square identity on the covering. Projective section coordinates alone would not suffice.

Under these hypotheses Hasse–Minkowski applied to $F\oplus\langle-1\rangle$ gives a global solution, since an isotropic binary $F$ already represents one. This paragraph is an implication from the preceding geometric hypotheses. The small-matrix certificate checks the equivalence independently and does not construct the solution or recheck all local covering points. See [the explicit solution and second half-divisor](HALF2_12.md) for the subsequent construction.
