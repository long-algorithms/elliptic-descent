# Fisher 16 · Two ternary restrictions and the place above 17

We give two explicit restrictions of the smooth fixed quadric for model zero. One is obstructed over a completion of its coefficient field. The other passes at that place. Neither computation decides solubility of the original quadric or evaluates the ninth pairing.

## Restrictions

Use [the fixed pencil](HALVES9.md) and the [model-zero input](pair9_16_0.json). Write $L=\mathbf Q(r)$ with $r^2=14595$ and $M=L(e)$ with $e^2=\delta$ from [the fourth-stage data](dlfour16_1.json). Let $\lambda=y+ge$ be the fixed parameter in [the pencil data](pencil9_16.json). Use the symmetric matrices of the two relations with mixed coefficients halved. Set
$$
 T=\lambda\bar A+\bar B,\qquad \eta=r(r+8)(r+12)/g.
$$
The bar on the input matrices negates $r$. Each [witness](restrictions16.json) consists of three rows in $M^4$, in blocks of four rational coordinates in the order $1,e,r,re$. For each row matrix $P$ the Gram matrix $H=P(\eta T)P^t$ is nonsingular with entries in $L$. In particular the rows are independent over $M$. A nonzero isotropic vector $x$ on $H$ over $M$ would give the required point $xP$ on the pencil member. The implication is one-way.

## Local calculation

Take $r\equiv14\bmod17$. Here $\delta$ has valuation 4 and unit 15, a square since $7^2\equiv15$. Both choices of $e$ therefore give completions isomorphic to $\mathbf Q_{17}$. Diagonalize $H$ without pivoting. The entries below are (valuation, reduced unit).

| Restriction | First pivot | Second | Third | Negative ratio of first two units |
|---|---|---|---|---|
| First | (5,12) | (7,8) | (8,10) | 7 |
| Second | (5,12) | (7,10) | (8,12) | 9 |

After removing squares from the coefficients, only the first two terms have odd order. In any isotropic vector the minimum order among nonzero terms must be attained twice. Those two terms must be the first pair. Their negative unit ratio must be a square. Conversely a square suffices by lifting with third coordinate zero. Thus the first restriction is impossible and the second passes at this place.

## Discovery and replay

Extract the $e$ coefficient of the quadratic form on eight $L$ coordinates, then split its two rational coefficients into symmetric matrices $U,V$ on 16 coordinates. Each can be independently cleared of denominators and content. For the chosen multiplier we obtained an eight-dimensional rational space totally isotropic for $V$. Restrict $U$ to this space and find a three-dimensional totally isotropic subspace. A rational reflection inside the eight-space, followed by saturation, gives the second triple. The reflection axis was found by locally diagonalizing the eight-dimensional restriction at 17, adjusting the orders of basis vectors by powers of 17, and testing short combinations.

From the Fisher directory run

~~~sh
python3 restrictions16.py
python3 recover_restrictions16.py
~~~

The first program uses standard Python fractions, verifies all entries over the quartic field, completes squares and lifts the root of 14595 with the denominator valuations retained. In separate tests all 96 single-coordinate increments were detected. The second program is optional discovery code using PARI and FLINT. It reproduced the two archived matrices here. Isotropic bases and reduction choices may vary between versions. The hints supplied to PARI play no role in the verifier.

The next question is whether the second ternary is soluble globally over $M$. Alternate restrictions remain available if it is obstructed. No BSD or parity assumption enters the local result.
