# Fisher 16 · Second companion point, tangent and rank-two transfer

The [plane section with parameter 629](SECTION16.md) now has explicit coordinates. We also have a tangent and a rank-two transfer over the octic field. This supplies the inputs for the second normalization equation. It does not give a point on the twist or determine the marked ninth sign.

## Direct check

Keep the notation of the section proof. Each row in [the point file](conic_point16.json) represents a field element in the order $1,r,\epsilon,r\epsilon,e,re,e\epsilon,re\epsilon$. The three coordinates have integral coefficients with maximum absolute bit length 3833. Put
$$
 w=(x_0,x_1,x_2,629x_2),\qquad v=wX/m,\qquad \gamma=A v^t.
$$
The [checker](comp_tangent16.py) verifies $wBw^t=v\gamma=0$ and $\gamma\ne0$. Recomputing the relations of the conjugated product map gives the pencil member before the scalar shortening. Its polar agrees in all four coordinates after the recorded rescaling. The [independent substitution](audit_point16.py) expands monomial products with rational fractions on the compressed model and checks the nonzero polar. The exact checker rejects each of the 24 single-coordinate increments.

## Transfer

With $S$ the model-two product map and bar negating $\epsilon$, the reconstructed symmetric matrix $R$ satisfies
$$
 S\,\mathrm{flat}(R)=\bar S\,\mathrm{flat}(\gamma\gamma^t).
$$
Here flat doubles off-diagonal entries. For $D$ the discriminant in the [fixed member certificate](THIRD_PENCIL.md), $a=R_{00}\ne0$ and $\ell$ row zero, we recover a row $Z$ such that
$$
 aR_{ij}=\ell_i\ell_j-D Z_i Z_j,\qquad Z_0=0,\qquad Z_1\ne0.
$$
This proves rank two. The common line of the two factors is the projectivized kernel of $R$. The two pencil relations restricted to this line have nonzero binary resultant modulo 4483. In the eight embeddings in checker order the residues are 2875, 1940, 1028, 678, 1289, 781, 3033 and 2748. The rank and the two-dimensional kernels are preserved at these reductions. Thus the line misses the geometric quartic. The first embedding has nonsquare discriminant, so the factors are conjugate over a proper quadratic extension. See also [the argument for entry 12](TRANSFER12.md).

[Reconstruction](transfer_comp16.py) solves the eight transfer equations and uses vanishing cofactors as linear equations in the nine nonconstant monomials of degree at most three in the two free variables. It checks monomial consistency in the eight lifted embeddings modulo $4483^{4096}$. The [exact test](check_comp_transfer16.py) uses no lifting or rational reconstruction. The half-megabyte generated matrix is recorded by hash.

## Replay

After the [section checks](SECTION16.md) run from the Fisher directory with assertions enabled

~~~sh
python3 comp_tangent16.py
python3 audit_point16.py
python3 transfer_comp16.py
sha256sum -c transfer_comp16.sha256
python3 check_comp_transfer16.py
~~~

To check the intermediate [rational restriction](rational_sec16.json) and regenerate the point, run

~~~sh
python3 recover_comp16.py
cmp conic_point16.json conic_point16_replay.json
~~~

## How the point was found

Let $H$ be the section matrix on $9B$. The stored three-by-three matrix $Y$ over $M$ gives
$$
 Y H Y^t/\det H=\lambda J
$$
for rational $\lambda\ne0$ and a primitive rational integral matrix $J$ of maximum entry length 6146 bits. The replay checks $\det Y\ne0$ and each rationality assertion. Solve $z^t\operatorname{adj}(J)z=-d s^2$ over the rationals. For $s\ne0$ the binary restriction perpendicular to $z$ in ordinary coordinates has determinant $-d$ times a square, by the cross product formula. It therefore has a zero over $K$. For $s=0$ take $\operatorname{adj}(J)z$. Multiplying the resulting row by $Y$ and shortening by a common field scalar gives the archived point. The two [factor hints](rational_aux16.json) speed up the rational solver. No factorization or primality assumption enters the direct point check.

The search for $Y$ began with the 24 rational coordinates of the conic lattice. We killed the coefficients involving $e$, then those involving $\epsilon$, then the coefficient of $r$. We used maximal isotropic spaces, extending a residual anisotropic four-space over $K$ by adjoining $r$. To vary a space we reflected across a field line in the form already made zero, projecting onto its full rational span. We interpolated the square root of the next signed determinant after multiplying by the determinant of the projection denominator, and screened its values for known factors times a probable prime. A real signature test was essential. One candidate with no obstruction at the small finite primes had signature $(8,4)$ instead of $(6,6)$. A later reflection parameter $-10253353226$ was chosen in the class 257638 modulo 442271 to remove a recurrent local obstruction. The replay starts from $Y$ and does not depend on reproducing the intermediate lattice bases.

The next equation is $v'R(v')^t=1$. Its solubility over $M$ follows from [the local-point argument](ISOTROPY16.md), now that the transfer has been verified. We still need an explicit representation of one.
