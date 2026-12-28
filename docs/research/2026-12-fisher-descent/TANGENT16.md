# Fisher 16 · Explicit point, tangent and rank-two transfer

On the [soluble section](PLANE16.md) of the first fixed quadric we now have an [explicit point](point16.json). The largest coordinate coefficient has 2,130 bits. This is an auxiliary point over $M$, not a rational twist point. The [transferred matrix](rank_two16.json) passes the factorization and disjointness tests. The [normalizing norm equation](NORM16.md) is now solved. No rank, priority or ninth-sign claim follows.

## Direct verification

Use $r^2=14595$, $e^2=\delta$ and the matrix $T$ of [the fixed quadric](HALVES9.md) for entry 16 and model zero. Store elements of $M$ in order $1,r,e,re$. With $m,n$ as in PLANE16 the four-vector $v$ satisfies
$$
 nv_0=mv_1,\quad v^t T v=0,\quad \gamma=Tv\ne 0.
$$
The ten entries of $R$ are upper triangular in lexicographic order, with no factor two. With $S$ the [product columns](pair9_16_0.json), the eight identities are
$$
 \sum_{i\le j}(2-[i=j])R_{ij} S_{ij}
 =\sum_{i\le j}(2-[i=j])\gamma_i\gamma_j\bar S_{ij}.
$$
Here the bar negates $r$ on the original columns. For $a=R_{00}\ne0$ and $E$ the discriminant of the quadratic factor from [the fixed pencil](pencil9_16.json), the checker reconstructs a vector $Z$ and verifies
$$
 R_{0i} R_{0j} - a R_{ij}= E Z_i Z_j,\qquad Z_0=0,\quad Z_1\ne0.
$$
This proves rank exactly two and describes the binary norm form. At the embedding modulo 127 with $r=25,e=3$, $E$ is nonsquare. The degree-three multiples of the first two rows and the original quadrics span all 20 cubics. Thus there is no common projective zero of these four forms, even geometrically in characteristic zero.

From the Fisher directory with assertions enabled run

~~~sh
python3 check_transfer16.py
~~~

The [checker](check_transfer16.py) works directly from the point and matrix. A separate rational-fraction calculation confirmed the point and eight transfer equations. Each of the 16 single-coordinate increments was rejected by the quadric. The [transfer generator](transfer16.py) uses all four embeddings at 1217 to exponent 2048 and solves the linearization of the third minors. Run it in a scratch copy to regenerate the matrix. No modular approximation enters the direct proof.

## Discovery

Use the notation of [the plane section](PLANE16.md), $P=H/\det H$. Extract the $e,re$ coefficients $U,V$ on 12 rational coordinates. A totally isotropic six-space for $V$ gives a second rational form by restriction of $U$. The original six-space made the latter solve difficult.

To change a maximal isotropic space, fix all but two rows and pass to their perpendicular modulo the fixed rows. The last two rows $Z$ and a complementary pair $X$ give the Gram blocks $0,B^t,B,C$ in this order. Write $B=XVZ^t$ and $C=XVX^t$. Then $X'=X-CB^{-t}Z/2$ is a second isotropic pair. For a nonsingular skew two-by-two matrix $J$, every pair $s Z+t J B^{-1} X'$ is totally isotropic. Clear denominators and saturate this two-dimensional pencil. The square root of the absolute determinant of the restricted form can be screened using a binary quadratic up to sign. Indeed over the quadratic field the form is obtained by congruence from a fixed matrix, with only two rows varying linearly.

[The generator](recover_trio16.py) uses the parameter −1108 in its reduced basis. This gave a three-space simultaneously isotropic for $U,V$. Its [three rows](trio16.json) use blocks of three in the order $1,e,r,re$. Their matrix $X$ over $M$ is invertible and $XPX^t$ lies in $L$. For this choice the rational six-variable form given by extracting the $r$ coefficient of $XPX^t/\delta$ has Hasse invariant −1 at 11, 17 and 89. The split six-dimensional form has invariant +1 at these odd primes. This obstructs a maximal rational isotropic space in that particular reduction. Run the independent check with

~~~sh
python3 checktrio16.py
~~~

We repeated the two-row change on the second form, now keeping one row, and used local tests to select a new triple at parameter 78268. Its next restriction split. Solving a rational quadratic equation for the adjugate of the resulting ternary yielded coordinates over $L$. Substitution and lattice reduction gave the archived point. Probable-prime tests and PARI hints were used during discovery only. The direct proof requires neither the search nor any primality conjecture.
