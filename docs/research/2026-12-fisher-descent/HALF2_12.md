# Fisher 12. Second half-divisor over the octic field

28 December 2026. We solved the [normalization equation](NORM_SMALL12.md) and obtained a function $h_{2,M}$ on $X=C_6$ with divisor $2B_2-A_2$. Here $B_2$ has degree four. The required descent to $K$ after pullback to $Z=C_8$ remains open. This is an auxiliary solution, with no new point on the twist or rank claim.

## Normalization certificate

Use $M=K(\epsilon,e)$, $K=\mathbf Q(r)$, $r^2=828680528299$, $\epsilon^2=q$, $e^2=\delta$ as in [the pencil](THIRD_PENCIL.md). The rows of [norm_point12.json](norm_point12.json) give $x,y,t$ in the basis $1,r,\epsilon,r\epsilon,e,re,e\epsilon,re\epsilon$. The largest absolute integer has 8,215 bits. In the notation of [the binary reduction](NORM_SMALL12.md) put
$$
 v=(x,y)Z,\qquad b=vR,\qquad C=b^tb-t^2R.
$$
We verify $F[x,y]=vRv^t=t^2\ne0$. Thus $v/t$ represents one. In the notation of [the rank-two transfer](TRANSFER12.md) the solution of the original norm equation is
$$
 u_0=\ell v^t/t,\quad v_0=Z_{\rm factor}v^t/t,\qquad u_0^2-Dv_0^2=R_{00}.
$$
We keep the homogeneous coordinates in the implementation. The first row $s$ of $C$ satisfies $c=C_{00}\ne0$ and $cC=s^ts$. The two rows $b,s$ are independent and span the row space of $R$, since $R$ has rank two.

## Divisor and evaluation

Use the common degree-eight system on $X$ from [HALVES9](HALVES9.md). Write $\omega,\omega'$ for the pulled-back section columns whose products are $S,\bar S$ respectively, where the bar negates $\epsilon$. In the ordered coordinates $(y^{(2)},X_{\rm base})$ let $m=\omega_0^2$, $m'=(\omega'_0)^2$. With $F_2$ the section before multiplying by the norm scalar and $\mu$ the multiplier in theta7, take
$$
 n=2F_2/(\mu w)-(m+m')/2.
$$
The preceding [norm identity](CHECK_LAST.md) gives $n^2=mm'$. This specifies the sign $\omega_0\omega'_0=n$. Consequently $(\omega_0+\omega'_0)^2=4F_2/(\mu w)$ and the denominator section has divisor $A_2$. These statements use the common bundle identification of the earlier covering construction.

Write $\gamma$ for the column of [tangent coefficients](TANGENT12.md) and set $P_\pm=b\omega\pm t\gamma^t\omega'$. By the transfer identity $\omega^tR\omega=(\gamma^t\omega')^2$, hence
$$
 P_+P_-=(s\omega)^2/c.
$$
The section $s\omega$ is nonzero by independence of the four basis sections. A common geometric zero of $P_+,P_-$ would annihilate both $b$ and $s$ in the quartic coordinates, contradicting the [factor-line resultant](TRANSFER12.md). Thus each zero divisor is even. In particular $\operatorname{div}(P_+)=2B_2$. The following expression makes the quotient a function over $M$ without choosing a common square root of the section coordinates.
$$
 A=\omega_0 b\omega,\quad B=\omega'_0 t\gamma^t\omega',\quad
 h_{2,M}=\frac{P_+}{\omega_0+\omega'_0}
         =\frac{nA+mB}{n(m+n)}.
$$
The last formula is on the chart $n(m+n)\ne0$. It uses just the first four columns of each product matrix. The geometric proof gives the divisor also off this chart. Over $M$, $B_2$ is defined by halving the invariant divisor $\operatorname{div}(h_{2,M})+A_2$.

## Discovery and replay

Put $G=F\oplus\langle-1\rangle$ and $H=\operatorname{adj}(G)$. We worked on $H$ and used $GH=\det(G)I$ to return to $G$. Starting on the rational space of dimension 24, we reduced lattices for coefficient forms and successively took isotropic subspaces, varying the choices by reflections to control the last determinants. The [saved restriction](norm_slice12.json) records the resulting three rows $Y$, so replay skips this search. The exact test is
$$
 \delta q\,YHY^t=\alpha A_0,\qquad \det Y\ne0,\qquad
 \alpha\in\mathbf Q_{>0},\quad A_0\in\operatorname{Sym}_3(\mathbf Z).
$$
The primitive matrix $A_0$ has entries of at most 7,904 bits. The checker recovers the archived point projectively over $K$ on this ternary by Cramer's rule applied to $(x,y,t)G$. Separately it solves $u^t\operatorname{adj}(A_0)u=-d z^2$ over the rationals, restricts $A_0$ to the plane perpendicular to $u$ and checks that the negative binary determinant is $d$ times a square. This gives a $K$-zero $a$ and the row $aYH$ solves the original ternary. The [auxiliary factors](norm_aux12.json) accelerate PARI in the reconstruction only. No primality assumption enters the result.

After [generating and verifying the transfer](TRANSFER12.md) run with assertions enabled

~~~sh
python3 half2_12.py
python3 audit_half2_12.py
python3 recover_norm12.py
~~~

[The exact checker](half2_12.py) verifies the normalization, residual and coefficient construction. [The audit](audit_half2_12.py) multiplies polynomials using ordinary rational arithmetic and reduces exponents by the three defining equations. It also checks rejection of all 24 single-coordinate increments. It solves the two-row pullback independently modulo 151, 179 and 211 and checks eight affine evaluations per prime on $X$, including the relative sign, product and quotient. These are regression checks. The divisor argument uses the exact identities. [Reconstruction](recover_norm12.py) verifies the rational restriction and produces another solution, which can vary with PARI. Neither BSD nor GRH is used.

The next calculation is the squareclass of $h_{2,M}h_{2,M}^*$ for $e^*=-e$ and its trivialization up to constants after pullback. Both field descents, vertical support and the ninth pairing still require checks.

[The conjugate-product identity](STAR2_12.md) has since been verified.
