# Fisher 16 · The conjugate product of the second function

Let $h=h_{2,M}$ be [the second half-function](HALF2_16.md), let star negate $e$ in $M=L(e)$, and use $f$ with its norm scalar from [the eighth models](TRACE16.md). We verified on $X=C_6$ that
$$
 fhh^*=\beta S^2,\qquad \beta\in L^\times,\qquad S\in L(X)^\times .
$$
Here $L=\mathbf Q(r,\epsilon)$, $r^2=288950584484881$, $\epsilon^2=q$ and $e^2=\delta$. The [certificate](star2_16.json) gives the eight coefficients of $S$ and the scalar $\beta$ as nested pairs in $1,\epsilon$ with entries in $1,r$. The section uses integers of at most 5445 bits. The numerator and denominator of the absolute norm of $\beta$ have 16452 and 771 bits respectively.

## Proof

Follow [the entry 12 construction](recovery12/STAR2_12.md). For model zero let $\xi$ be the column of quartic sections, let $\kappa^2=14595$ and let a prime negate $\kappa$. With $\lambda$ from [the distinguished line](line_16_0.json) put $B_0=\lambda\xi+\lambda'\xi'$. Use the four sums $(\xi_i+\xi'_i)/B_0$ followed by the four differences $\kappa(\xi_i-\xi'_i)/B_0$. The checker builds these from products, fixing the mixed product to $2Cv/w$ as in [the first descent](STAR16.md). The linear combination with the two coordinate rows of $\lambda$ is one.

For model two use the basis in [trace16.py](trace16.py). The coefficients of $h$ in this basis are the four entries of $(b+t\gamma^t)/2$ followed by those of $(b-t\gamma^t)/(2\epsilon)$. This gives an independent evaluation from the quotient used in discovery. Write the result as $x+ey$ and use $hh^*=x^2-\delta y^2$.

The [checker](check_star2_16.py) compares both sides on the fibres $X_1/X_0=0,1$. Each consists of 16 geometric points. The [fibre construction](fibre9.py) verifies a squarefree quartic and two successive square roots of units. Divisions are in exact quotient rings and require invertibility. The two fibres are disjoint. Nonvanishing of the section in the fibre algebra proves it is not identically zero.

In the notation of [the half-divisor construction](HALVES9.md), $h,h^*$ have pole bound $A_2$, $S$ has pole bound $A_0$, and $\operatorname{div}(f)=2(A_2-A_0)$. Consequently the difference has pole divisor bounded by $2A_0$ of degree 16. The 32 zeros prove the identity.

## Discovery and replay

At 641 we used 13 affine points with distinct second coordinate, lifting both square roots and the base equations. For each of the four embeddings of $L$, divide the target values by the first, fix the first square root to one, and interpolate on eight points with all remaining choices of sign. Test the other five values. Lift the signs to modulus $641^{16384}$, normalize the section by its first coefficient, invert the embedding matrix and reconstruct rational coefficients. A common multiplier obtained by lattice reduction clears the denominators. The scalar includes the normalization of $f$.

After [the octic function checks](HALF2_16.md), run with assertions enabled. The first command suffices for the proof. The other two reproduce the discovery with the original reduction choices.

~~~sh
python3 check_star2_16.py
python3 recover_star2_16.py
cmp star2_replay16.json star2_16.json
~~~

## Remaining scalar

On the eighth covering take $b_Z$ from the model identity $b_Z^2=2f/\alpha$. To descend to $L$ we still need a scalar $\mu$ with $2\beta N_{M/L}(\mu)=\alpha$. Then $\mu h=x_0+ey_0$ has norm $(S/b_Z)^2$ and $x_0+S/b_Z$ represents its geometric squareclass up to a constant. This identity does not yet determine a scalar, the subsequent quadratic descent or the ninth sign. No analytic hypothesis enters the product check.

[Both scalar norms and the quartic-field representative](DESCEND2_16.md) are now verified.
