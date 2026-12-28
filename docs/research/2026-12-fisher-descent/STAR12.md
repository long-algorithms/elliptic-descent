# Entry 12. Descent of the first half-divisor from M to L

28 December 2026. The [quartic-field function](HALVES9.md) now gives an explicit function on the **seventh** covering over the quadratic field $L$. It pulls back to the eighth covering. This removes one of the two quadratic extensions in that construction. The remaining descent, the second companion, support and the ninth sign are open.

## Formula

Use [the notation for model zero](HALVES9.md). Put $k=-42697082055$, $L=\mathbf Q(\sqrt k)$ and $M=L(e)$ with $e^2=\delta$ from `dlfour12_1.json`. The star fixes $L$ and negates $e$. Let $j=-2807$, $U=L(\sqrt j)$, and use a bar on $U$ for conjugation over $L$. Denote the sections on $X=C_6$ by

$$
 P=L_0(\xi)+\gamma(\xi'),\qquad
 B_0=\lambda_0(\xi)+\lambda'_0(\xi'),\qquad
 B_1=\lambda_1(\zeta)+\lambda'_1(\zeta').
$$

Here the letters $B_i$ name sections, distinct from the half-classes in the earlier note. The coordinates $\zeta,\zeta'$ come from [model one](QUARTIC9.md). The signs are fixed by $\lambda_0\lambda'_0=n_0=2Cv/w$ and $\lambda_1\lambda'_1=n_1=2s Z_*/(vw)$ as in [the seventh-cover check](CHECK_SEVEN.md), with $C$ from beta, $s$ from mu and $v^2=P_6/c_6$ where $P_6=N(R+wL_{\rm lin})$. Thus $B_i^2=4D_i/w$ before content reduction. With positive contents $c_i$, the selected seventh cover $Y$ has

$$
 (B_1/B_0)^2=\sigma u^2,\qquad
 \sigma=-638958524646\,c_1/c_0.
$$

[The witness](star_12.json) gives $c\in L^\times$, a four-coefficient form $W$ on $\zeta$ over $U$ and $\eta\in M^\times$ (a scalar here, unrelated to the Selmer label). Each inner pair is in the ordered basis $1,\sqrt k$. The outer pairs use $1,\sqrt j$ for the coefficients of $W$ and $1,e$ for the multiplier $\eta$. The checked equalities are

$$
 (W-\bar W)^2=cPP^*, \qquad \eta\eta^*=jc/\sigma .
$$

In this notation $\bar W$ acts on $\zeta'$. Put $h=P/B_0$. The quotient $R_1=(W-\bar W)/(\sqrt j B_1)$ belongs to $L(X)$. More explicitly with $m_1=\lambda_1^2$ and $V=W\lambda_1$ one can use

$$
 R_1=\frac{V-m_1\bar V/n_1}{\sqrt j(m_1+n_1)} .
$$

All products here come from the two Veronese matrices. This formula cancels the common sign of the sections. The two expressions exchanged by the bar give the same result because $m_1\bar m_1=n_1^2$.

On $Y$ the identity $(\eta h)(\eta h)^*=(juR_1)^2$ follows. Consequently either nonzero choice

$$
 h_L=\eta h+(\eta h)^*\ \pm 2juR_1
$$

is in $L(Y)$ and equals $(\eta h\pm juR_1)^2/(\eta h)$. At least one choice is nonzero since $P P^*\ne0$. This proves descent of the geometric squareclass, allowing a constant multiplier. The new function has divisor twice a divisor minus the pullback of $A_0$, with the same geometric half-class after pullback to $Z=C_8$. Indeed its ratio to $h$ is a square times a constant. No rational point or marked 32-covering follows.

## Exact verification

After the earlier checks run

~~~sh
python3 star_check.py
python3 test_star.py
~~~

[The checker](star_check.py) obtains $A=L_0\lambda_0$, $B=\gamma\lambda'_0$, $m=\lambda_0^2$ from the verified tangent construction. It checks the part invariant under the involution of $X/D$ by clearing $m\bar m$ in

$$
 W^2+\bar W^2=c(AA^*/m+BB^*/\bar m).
$$

Here $\bar m$ denotes the companion square $(\lambda'_0)^2$, conjugating $\sqrt k$. The other part is

$$
 2V\bar V C P_6=-c(AB^*+A^*B)s c_6 Z_* .
$$

It uses $n_0/n_1=C P_6/(s c_6 Z_*)$. The odd identity is nonzero and fixes the minus sign. Each linear section in $(x,y)$ is multiplied by $w$, with $wy_i$ recovered from the transfer matrix. The two coefficients in $1,w$ are reduced modulo the two quadrics of $C_4$ in degrees 6 and 5, then 8 and 7. The two rational components over $L$ are checked exactly. The scalar norm is verified separately. These tests use no class group or analytic assumption.

[The second test](test_star.py) independently evaluates the formulas at three good split specializations with primes 179, 263 and 283. It checks the two formulas for $R_1$, the norm identity and six negative controls. These are regression checks for the exact identities using the same archived inputs.

## Finding the witness

Write $H=L_0L_0^*+\gamma\gamma^*$ and $J=Z_1 Z_1^*$ on the first pencil. The discriminant of the two summands for the square is $N_{M/L}(D_1^{\rm tang})J^2$, where $D_1^{\rm tang}$ is the normalized tangent discriminant. Its norm is $j$ times a square in $L$. Lift $(H+\sqrt{N D_1^{\rm tang}}\,J)/2$ through the companion Veronese map in block order $(y,x)$. Vanishing of the two-by-two minors of a symmetric representative yields a rank-one matrix $a zz^t$ over $U$. When $a\bar a=b^2$, rescale $z$ by $a+b$ and use $c=a+\bar a+2b$. The sign of $b$ matters.

A lattice of simultaneous denominator clearings of the two tangent forms gave a small equivalent norm equation $X^2-DY^2=a$ over $L$. A direct relative norm search timed out. Instead we restricted the ternary form $\langle Da,-a,-D\rangle$ to six rational variables, and found a totally isotropic rational three-plane for its $\sqrt k$ coefficient. The rational part restricted to that plane was a nonsingular ternary $H_0$. A rational zero of $H_0\oplus\langle k\det H_0\rangle$ sufficed by the orthogonal complement argument of [the earlier note](HALVES9.md). Extending scalars and rescaling gives the multiplier. The final certificate bypasses the search and verifies its output. No priority claim is made for these methods.
