# Fisher 12, model two. Transfer of the tangent square

28 December 2026. Starting with the [verified tangent](TANGENT12.md), we found a symmetric matrix $R$ of rank exactly two over $M$ representing the tangent square in the unconjugated product coordinates. Its two factors have the prescribed discriminant field. Their common line is disjoint from the quartic over the algebraic closure.

## Exact identities

Write $\gamma=Av$ in column notation, using the **shortened** matrix on the original companion coordinates as in tangent12.py. Let $S$ denote the eight-by-ten product map in pair9_12_2_0.json and pair9_12_2_1.json. The files list columns. Order the pairs $00,01,02,03,11,12,13,22,23,33$, and let $\mathrm{flat}$ double mixed terms. With $\overline S$ obtained by conjugating $\epsilon$ to $-\epsilon$, the verified equation is
$$
 S\,\mathrm{flat}(R)=\overline S\,\mathrm{flat}(\gamma\gamma^t).
$$
Let $D$ denote **the third element of factor in fixed2_12.json**, the discriminant $B^2-4C$ in [the pencil factorization](THIRD_PENCIL.md). This symbol has a different meaning from the determinant in the conic reduction. Put $a=R_{00}$ and let $\ell$ be row zero. The checker verifies
$$
 a\ne0,\qquad u^2=(\ell_1^2-aR_{11})/D\ne0,\qquad
 Z_j=(\ell_1\ell_j-aR_{1j})/(D u),\qquad
 aR=\ell^t\ell-D Z^t Z.
$$
Indeed $Z_0=0$ and $Z_1=u$. Thus $\ell,Z$ are independent. This proves rank two and identifies the common line of the two factors with the kernel of $R$.

## Finding the matrix

At 1289 the whole tower splits into eight degree-one embeddings. Lift the three roots at each embedding by Newton iteration modulo $1289^{8192}$. The product equations express the ten entries of $R$ as affine functions of two free entries. The ten distinct indexed third minors of the symmetric matrix are polynomials of degree at most three in these variables. Use linear algebra on the ten monomials, fixing the constant at one. Nine unit pivots among the nonconstant monomials determine all nine values. A rank-at-most-two lift, if it exists, is unique, since one such full-rank minor modulo 1289 gives full rank in characteristic zero. The checker verifies existence separately.

Invert the eight-by-eight evaluation matrix of the tower basis modulo the same prime power. Rational reconstruction gives 80 coefficients. The longest numerator and denominator have 22,446 and 16,493 bits respectively. All rational reconstruction choices are subjected to the exact product and decomposition tests above. No height conjecture is needed.

## Disjointness and independent tests

At each tested embedding the product map has rank eight. Its kernel in symmetric matrix coordinates is the unconjugated pencil. Restrict a kernel basis to a basis of the two-dimensional kernel of $R$ and form the Sylvester determinant of the two binary quadratics. A nonzero residue excludes even a geometric intersection in that reduction. Both kernels have unchanged dimension, with unit pivot minors, so the computation also rules out a common point in characteristic zero. This uses the two relations defining the quartic in the prior construction.

Three tests outside the reconstruction prime gave the following values in the recorded bases. The checker independently computes the pencil kernel in each residue field. Nonvanishing is invariant under basis choices.

| Prime | $(r,\epsilon,e)$ | Resultant | Character of $\ell_1^2-aR_{11}$ |
|---:|---|---:|---:|
| 151 | (142,7,99) | 56 | $-1$ |
| 179 | (14,129,2) | 53 | $-1$ |
| 211 | (28,6,28) | 12 | $-1$ |

The three defining equations have simple nonzero roots at these embeddings. Thus the nonsquare tests also prove nonsquareness over $M$. The same checks run at all eight embeddings over 1289, including both signs of the character.

## Replay and remaining equation

After [the point checks](TANGENT12.md), run with assertions enabled

~~~sh
python3 transfer12.py
sha256sum -c rank_two12.sha256
python3 check_transfer12.py
~~~

[The generator](transfer12.py) writes the approximately 912 KiB file rank_two12.json. The [exact checker](check_transfer12.py) reads the file directly without using the lifting code and returns the ten upper entries, $D,\ell,Z$. It verifies all eight products, ten matrix identities and the reductions above.

It remains to find $u_0,v_0\in M$ with $u_0^2-Dv_0^2=a$, or equivalently a representation of one by $R$. Indeed $aR[x]=\ell(x)^2-DZ(x)^2$, and the two linear forms are independent. One can use the first two coordinates alone since their minor is nonzero. This is the next normalization step in [the half-divisor construction](HALVES9.md). No completed function, ninth sign, twist point or rank improvement is claimed.

[An equivalent binary form with 401-bit numerators](NORM_SMALL12.md) is available for this search.
