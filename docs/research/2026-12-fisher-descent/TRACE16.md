# Fisher 16. A rational representative on both eighth coverings

28 December 2026. This supplies $h_0$ in [the half-divisor construction](HALVES9.md) for entry 16. The second function $h_2$ and a proof of support for the final quotient are outstanding. No pairing sign, rank improvement or rational point is asserted.

## Setup and the coefficient identity

Keep $X,Y,Z$ for stages six through eight. Use the [first descent](STAR16.md) and put $k=14595$, $L=\mathbf Q(\sqrt k)$, $j=1226417483$, $K=\mathbf Q(r)$, $r^2=d=288950584484881$. Write $\tau$ for conjugation in $L$ and a bar for conjugation in $K$. Work with half the previous trace. With $e^2=\delta$ as in STAR16 set

$$
 x+ey=\eta h,\quad B=jR_1,\quad H=x+uB,\qquad u^2=D_1/(k_7D_0).
$$

Here $D_i$ are primitive sections and $k_7=25126137781294$. STAR16 gives $x^2-u^2 B^2=\delta y^2$. With $s=725699165865449171/66616631089911633773484$ we have $N\delta=ds^2$. Define

$$
 g=Nx+u^2 NB,\quad \ell=x\tau B+B\tau x,\quad E=sNy,\quad
 G=H\tau H=g+u\ell,\quad g^2-dE^2=u^2\ell^2.
$$

Use $f=(U+rJ)/V$ in [CHECK_LAST](CHECK_LAST.md). The key identity in $K(X)$ is
$$
 \boxed{g+rE=\beta f S^2}.
$$
The sign is positive for these conventions. [The certificate](trace_16.json) stores $\beta$ and eight coefficients of $S$ as rational pairs in $1,r$.

Use the third matrix of [products](HALVES9.md), with $\epsilon^2=q$ from theta7, and prime denoting conjugation of $\epsilon$ over $K$. Write $\omega_0\omega_i=a_i+\epsilon b_i$ for the first four columns evaluated on $(y^{(2)},X)$ and $M=a_0,N=b_0$. Take $n=2F_2/(\mathrm{multiplier}\cdot w)-M$ with $F_2$ from the four stored sections before multiplication by the norm witness. Then $n^2=M^2-qN^2$, and this fixes $\omega_0\omega'_0=n$. The eight functions in order are

$$
 T(a_i,b_i),\quad T(qb_i,a_i)\quad(0\le i\le3\text{ in each block}),\qquad
 T(a,b)=\frac{a+(Ma-qNb)/n}{M+n}.
$$

These are the traces of $\omega_i$ and $\epsilon\omega_i$ divided by $\omega_0+\omega'_0$. The square of that denominator is $4F_2/(\mathrm{multiplier}\cdot w)$. The linear combination $S$ uses the eight coefficients in the certificate.

## Rational normalization and signs

Write $\alpha=c_* k_8$ with $c_*=149783235656$ and $k_8=-885182163$ or $-56762698443$. On the given model $R^2=U^2-dJ^2$ and $z^2=(U+R)/(\alpha V)$. In both cases use **positive** $m=\sqrt{N_{K/\mathbf Q}\beta}$ and set

$$
 u=\frac{R\,m S\bar S}{V\ell},\qquad
 b=z+\frac{rJ}{\alpha Vz},\qquad
 Q_0=\frac{G+rE}{Sb}.
$$

The norm of the boxed identity proves that this $u$ has the required square. This is an explicit choice of the identification of $Y$ with the intermediate cover under $Z$. The sign belongs to that choice and cannot be selected independently at each place. Since $b^2=2f/\alpha$ and $b\bar b=2R/(\alpha V)$, direct multiplication gives

$$
 Q_0^2=\alpha\beta G,\qquad
 Q_0\bar Q_0=\frac{\alpha V u\ell}{R S\bar S}G=\alpha mG .
$$

For each scale, let $\lambda$ be the stored pair in $1,\sqrt{k}$, $a=N\lambda$ the stored positive integer and $c=\sqrt{2\alpha(\beta_0+m)/a}>0$ with $\beta=\beta_0+r\beta_1$. Both square roots and both rational norms are checked exactly. Put

$$
 t=(Q_0+\bar Q_0)/c,\qquad
 h_0=\operatorname{Tr}_{L/\mathbf Q}(\lambda H)+2t
     =\frac{(\lambda H+t)^2}{\lambda H}.
$$

Indeed $t^2=aG$. The trace term is fixed by $z\mapsto-z$, whereas $t$ changes sign and is nonzero. Thus $h_0$ is nonzero. The quotient formula preserves the geometric squareclass of $H$ up to constants. Consequently $\mathrm{div}(h_0)=2E_0-\pi^*A_0$ with the required half-class from HALVES9. For effectiveness, $x,y$ have poles bounded by $A_0$ and $B$ by $A_1$ on $X$. The factor $u$ offsets $A_1-A_0$ on $Y$. The same pole bound pulls back to $Z$ for $t$ by its square and hence for $h_0$.

## Proof by two exact fibres

The previous pole bounds show that $g+rE$ has poles bounded by $2A_0$. Since $\mathrm{div}(f)=2(A_2-A_0)$, both $(g+rE)/f$ and $\beta S^2$ have poles bounded by $2A_2$ of degree 16. It suffices to show equality at more than 16 distinct points where both expressions are defined.

[The verifier](check_trace16.py) uses $X_0=1$, $X_1=0,1$ separately on the original intersection of quadrics. Elimination of $X_3$ gives a squarefree quartic in $X_2$ with invertible back-substitution denominator. The [fibre algebra](fibre9.py) checks both quadrics and adjoins $w,v$ by two successive square roots of units. Each reduced fibre gives 16 geometric points and the fibres are disjoint. All inversions require units. The checker compares both sides by multiplication, checks the numerator is a unit and verifies the norm relation. Equality on these 32 points proves the identity globally. This argument uses the earlier tower and divisor checks. It requires no analytic assumption.

After those checks and the [local input audit](LOCAL8.md), run from this directory with assertions enabled

~~~sh
python3 audit_inputs.py 16
python3 check_trace16.py
python3 local_trace16.py | diff - local_trace16.txt
~~~

The local script uses cypari2 for finite-precision evaluations with the absolute error bounds in the local inputs. It checks congruences for the coordinate conversions. All 92 evaluations are nonzero with at least 429 digits of relative precision. After the preliminary checks each numerical output row gives the prime, branch count, minimum relative precision, then valuation/unit character in scale order followed by read8 order. At 2 the unit is reduced modulo 8. These are [values of the first function](local_trace16.txt) only. They do not determine the sign in [MIXED](MIXED.md).

## Discovery and replay

To regenerate the coefficients, run

~~~sh
python3 solve16.py
python3 shrink16.py
python3 normalize16.py
cmp trace_16.json trace_replay16.json
~~~

[The search](solve16.py) differentiates in a dual-number lift of the first fibre. For $a=g\pm rE$ the equation $2af S'+(af'-a'f)S=0$ is linear over $K$. Modulo 1000000007 the rational matrices have ranks 14 and 16 respectively in 16 variables. Fixing the first coefficient to one gives a square rational system of size 14 for the plus sign. A Dixon solve and a product test recover the constant. [Coefficient reduction](shrink16.py) uses the dual of the lattice of coordinate rows, then a short vector for clearing denominators. [Scalar reduction](normalize16.py) removes trial factors from the trace squareclass and solves a rational ternary quadratic form. The exact checker does not rely on the linear search, factorization or PARI's conic solver. A different valid norm solution may change the last comparison.
