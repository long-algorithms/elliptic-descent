# Fisher 16 · The second function over the octic field

The [binary normalization](COMP_NORM16.md) has two certified solutions. We use the shorter one to construct the second function on $X=C_6$ over $M=\mathbf Q(r,\epsilon,e)$, with $r^2=288950584484881$, $\epsilon^2=q$, $e^2=\delta$. This is the analogue of [entry 12](recovery12/HALF2_12.md). The sign of the ninth pairing on entry 16 is still open.

## Exact arithmetic

Each of [the primary point](norm_point16.json) and [the alternate](norm_alt16.json) gives $x,y,t$ in the order $1,r,\epsilon,r\epsilon,e,re,e\epsilon,re\epsilon$. Their largest absolute coefficients have 1778 and 3285 bits respectively. Both satisfy
$$
 (x,y)F(x,y)^t=t^2\ne0.
$$
They have distinct ratios $x/t$. Using the first solution, put $v=(x,y)Z$, $b=vR$ and $C=b^tb-t^2R$. The [exact checker](half2_16.py) verifies $vRv^t=t^2$, $c=C_{00}\ne0$ and $cC=s^ts$ with $s$ the first row of $C$. The two rows $b,s$ span the row space of $R$ by the rank-two test in [the transfer proof](COMP_TANGENT16.md).

## Divisor

Use the product matrices of [model two](HALVES9.md), with section columns $\omega,\omega'$ and the prime negating $\epsilon$. Write $m=\omega_0^2$, $m'=(\omega'_0)^2$. The sign of the mixed product $n=\omega_0\omega'_0$ is fixed by the [seventh-covering norm identity](CHECK_LAST.md) as in entry 12. Here $\mu$ denotes the entry named multiplier in theta7, distinct from the scaling inside the first product column, and $F_2$ is taken before the final norm scalar. We have
$$
 n=2F_2/(\mu w)-(m+m')/2,\qquad n^2=mm'.
$$
Thus the denominator $\omega_0+\omega'_0$ has divisor $A_2$ in the common section system. For the tangent column $\gamma$ define $P_\pm=b\omega\pm t\gamma^t\omega'$. Then
$$
 P_+P_-=\omega^t C\omega=(s\omega)^2/c.
$$
Indeed the transferred identity gives $\omega^tR\omega=(\gamma^t\omega')^2$. Both factors are nonzero sections since $s\omega$ is nonzero. At a common zero both $b$ and $s$ would annihilate the quartic coordinates, excluded by the verified factor-line resultant. Thus $P_+$ has even zero divisor $2B_2$. With $A=\omega_0 b\omega$ and $B=\omega'_0 t\gamma^t\omega'$ the resulting function is
$$
 h_{2,M}=P_+/(\omega_0+\omega'_0)
       =(nA+mB)/(n(m+n)),\qquad
 \operatorname{div}(h_{2,M})=2B_2-A_2.
$$
The quotient formula is for the chart $n(m+n)\ne0$. Its three linear forms $m,A,B$ use the first four columns of the two product matrices. This description uses the earlier bundle and sign conventions. The rank and point checks alone would not determine those conventions.

## Discovery and replay

We restricted $H=F\oplus\langle-1\rangle$ using the [24-dimensional rational lattice](norm_lat16.py). Successive choices of isotropic spaces need local tests before the last rational step. For example, a trial with parameter $-4347289626624$ passed the combined rational test but the ternary over $\mathbf Q(r,\epsilon)$ had signs $-1,-1,+1,+1$ in the four completions above 139. The pairs were grouped by the two roots of $r^2=d$. At each root $q$ is a square. Hence the two different conic classes over the two copies of $\mathbf Q_{139}$ could not come from one rational ternary up to similarity. We instead used the projective parameter $56924295837696/139^2$, giving four positive signs. For the remaining anisotropic four-space we reduced a positive majorant obtained by taking absolute values of the diagonal entries in rational symmetric elimination. This reduced the size of the subsequent quadratic solve. At the last reflection, parameters $-8264$ and $26759085500$ led to the two solutions.

The [saved rows](norm_sec16.json) and [scale](norm_scale16.json) allow replay from a shorter certificate. Check $\det Y\ne0$ and $YHY^t=c_0 G$ with $c_0\ne0$ and $G$ a primitive integer matrix of maximum coefficient length 5826 bits. Solve $u^t\operatorname{adj}(G)u=-d z^2$. For $z\ne0$ a saturated basis of the kernel of $u^t$ restricts $G$ to a binary form of determinant $-d$ times a square, giving a zero over $\mathbf Q(r)$. For $z=0$ use $\operatorname{adj}(G)u$. Multiply the zero by $Y$ and shorten projectively. The [factor hints](norm_aux16.json) are used only in this discovery calculation. The point checks need no primality assumptions, BSD or GRH.

After [generating and checking the transfer](COMP_TANGENT16.md), run with assertions enabled

~~~sh
python3 audit_half2_16.py
python3 half2_16.py
python3 recover_half2_16.py
~~~

The [independent audit](audit_half2_16.py) uses only Python rational arithmetic, reduces monomials by the three defining equations and rejects all 24 single-coordinate increments of the primary point. [Recovery](recover_half2_16.py) reproduced the primary coordinates exactly here. A different PARI choice can give a different solution.

[The conjugate product](STAR2_16.md) now identifies the squareclass of $h_{2,M}h_{2,M}^*$ for the involution negating $e$. Next descend through the quartic and quadratic fields on the eighth covering. Neither solution is a point on the elliptic twist.
