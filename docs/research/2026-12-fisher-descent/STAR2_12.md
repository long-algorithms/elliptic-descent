# Entry 12. The conjugate product of the second function

We determined the function-field squareclass for the first of the two remaining quadratic descents in [HALF2_12](HALF2_12.md). Let $K=\mathbf Q(\sqrt d)$, $L=K(\epsilon)$, $M=L(e)$ with $\epsilon^2=q,e^2=\delta$. The star negates $e$ and fixes $L$. For $h=h_{2,M}$ and $f=(U+rJ)/V$ as normalized in [TRACE12](TRACE12.md), the exact identity on $X=C_6$ is

$$
 f hh^*=\beta S^2,\qquad \beta\in L^\times,\quad S\in L(X)^\times .
$$

The [certificate](star2_12.json) gives the eight coefficients of $S$ and $\beta$ in nested pairs, $1,\epsilon$ on the outside and $1,r$ inside. The largest integer of the section has 9,213 bits. This identifies the nonconstant factor. The scalar norm equation is separate.

## Basis and verification

Use the first model with $\kappa^2=-42697082055$, quartic columns $\xi,\xi'$ and distinguished linear form $\lambda$ in line_12_0.json. The prime denotes conjugation of $\kappa$. Put $B_0=\lambda\xi+\lambda'\xi'$ with the sign fixed by $(\lambda\xi)(\lambda'\xi')=2Cv/w$ from [STAR12](STAR12.md). The ordered basis for $S$ is

$$
 (\xi_i+\xi'_i)/B_0,\qquad
 \kappa(\xi_i-\xi'_i)/B_0
$$

with $0\le i\le3$ in each block. The checker forms the products $(\lambda\xi)\xi_i$ from the matrix on $(X_{\rm base},Y)$ and takes traces using the known product of the distinguished forms. For model two use the analogous eight functions of [TRACE12](TRACE12.md). In that basis $h$ has coefficients $(b_i+t\gamma_i)/2$ and $(b_i-t\gamma_i)/(2\epsilon)$ by expanding the numerator of [HALF2_12](HALF2_12.md). This gives an evaluation independent of the quotient formula used to find the coefficients. Splitting the result as $x+ey$ gives $hh^*=x^2-\delta y^2$.

Both sides have poles bounded by $2A_0$. Indeed $h,h^*$ have poles bounded by $A_2$, $\operatorname{div}(f)=2(A_2-A_0)$ and $S$ has poles bounded by $A_0$. Their difference thus has pole degree at most 16. The checker verifies equality over two disjoint reduced fibres of 16 points each, at $X_1/X_0=0,1$. As in TRACE12 the eliminant is squarefree of degree four, followed by two square roots of units. The arithmetic uses exact rational quotient rings throughout. All divisions used in the evaluation require units. Nonzero $S$ in the fibre algebra suffices for nonvanishing as a function. This proves the identity on the whole curve.

## Search and replay

Four split-prime tests suggested the factor $f$. At 1289 take thirteen points with distinct base parameters and lift the coordinates by Newton iteration. In each of the four embeddings of $L$, divide the target values by the first and take square roots. Fix the first sign, try the other seven signs on eight points and test the interpolated section at the five remaining points. Lift with the selected signs modulo $1289^{16384}$ and normalize the first coefficient to one. Invert the embedding matrix, reconstruct rationals, then clear the common fractional ideal with a short multiplier. The search initially uses the unscaled theta7 section. The last step includes its norm scalar in $\beta$.

After the [second function checks](HALF2_12.md), the direct proof needs only

~~~sh
python3 check_star2_12.py
~~~

To repeat the discovery using the original LLL choices run

~~~sh
python3 recover_star2_12.py
cmp star2_replay.json star2_12.json
~~~

## Scalar still needed

On each eighth covering use $b_Z=z+rJ/(\alpha Vz)$ from TRACE12, so $b_Z^2=2f/\alpha$. If $N_{M/L}\eta=2\beta/\alpha$ then $H=h/\eta$ satisfies $HH^*=(S/b_Z)^2$. Hence either nonzero choice of

$$
 H+H^*\ \pm 2S/b_Z=(H\pm S/b_Z)^2/H
$$

descends the geometric squareclass to $L$ on that covering. This implication alone does not verify such an $\eta$. The subsequent descent to $K$, vertical support and ninth sign are open. No BSD assumption or new rank claim enters the identity.

[Both scalar norms and the resulting quartic-field function](DESCEND2_12.md) are now verified.
