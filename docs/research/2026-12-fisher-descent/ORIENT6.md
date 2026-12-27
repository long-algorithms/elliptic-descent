# Orienting the quadratic section on the sixth covering

On **both rows**, the function $f=(U+rJ)/V$ on $X=C_6$ has half-divisor class $(\bar\theta,0)$ in the ordered convention below. The multiplier for this function in the twisted equations is therefore the **conjugate** of the quadratic Kummer coordinate at $\theta$.

Run `python orient6.py 12 16` from the directory of numbered certificates, after the previous covering checks. The script uses the coordinates in [LOCAL8.md](LOCAL8.md), rechecking the selected finite point at 3. The class calculation uses the even-divisor result in [CHECK_LAST.md](CHECK_LAST.md). In that argument the name $T_2$ distinguished one of the two nonrational torsion points through the chosen companion. The positive-square-root convention below fixes an ordering independently. No previously computed seventh pairing depends on this choice.

## Local identification

Write $F:y^2=x(x^2+Ax+B)$ and $A^2-4B=h^2d$ with $h>0$, $r^2=d$ and $d$ squarefree. Use the labels
$$
T=(0,0),\qquad \theta=(-A+hr)/2,\qquad
T_2=(\theta,0),\qquad T_3=(\bar\theta,0).
$$

The double cover $C_6\to C_5$ has involution $v\mapsto-v$ with $X$-coordinates on the base quartic and $w$ fixed. It is translation by $T$ on the torsor for $F$. Indeed the nonzero deck point of this degree-two isogeny is rational and $T$ is the only nonzero rational point of order two. This use of the involution is on $C_6$, before adjoining the next roots.

At 3 the algebra $K=\mathbf Q(r)$ splits. Order the local components by $r\equiv 1,-1\pmod 3$. If $P$ is a local point, the ratio $f(P+T)/f(P)$ has squareclass $1,B,-\theta,-\bar\theta$ according as the class of $\tfrac12\operatorname{div}(f)$ is $O,T,T_2,T_3$. To see this, identify the torsor with $F$ by using $P$ as origin. The local functions for the four half-classes are $1,x,x-\theta,x-\bar\theta$, up to a constant times a square. The leading coefficient of $x$ at $O$ is 1 using $-x/y$, and at $T$ it is $1/B$ using $y$. Taking leading terms gives the asserted squareclasses, including when the chosen representative has a pole at the origin. The actual evaluations of $f$ are finite and nonzero in both components.

For a nonzero number $a$ in $\mathbf Q_3$, the pair $(n,u)$ in the table means $n=v_3(a)$ and $u=3^{-n}a\pmod3$. Within each cell the entries follow the component order above.

| Row | $f(P)$ | $f(P+T)$ | Ratio modulo squares | $-\theta$ | $-\bar\theta$ |
|---|---|---|---|---|---|
| 12 | $(2,1),(2,1)$ | $(1,2),(4,1)$ | $(-3,1)$ | $(1,-3)$ | $(-3,1)$ |
| 16 | $(1,1),(3,1)$ | $(3,1),(4,1)$ | $(1,3)$ | $(3,1)$ | $(1,3)$ |

In each row $B$ is nonsquare in $\mathbf Q_3$. The two constant classes have equal components and differ from one another. The last two have distinct components and are exchanged by conjugation.

For reproducibility the checker uses a standard finite point rather than the optional extra-precision point. For each evaluation it bounds the absolute errors of $U,J,V$ by their valuation exponents $e_U,e_J,e_V$. Write $b=v_3(V)<e_V$. An exponent valid for both coefficients of $f$ is
$$
\min(e_U-b,\ e_J-b,\ e_V+\min(v_3(U),v_3(J))-2b).
$$
These exponents are 433 and 434 on row 12, and 447 and 448 on row 16, in the order $P,P+T$. The lift of $r$ is computed to 256 digits. Its contribution to the error of $a+br$ has valuation at least $256+v_3(b)$. Each component's certified error valuation is strictly larger than its valuation, fixing both the valuation and its unit residue. The checker also applies the independent quadratic-algebra test `orientation.identify` to the resulting coefficients and tests that conjugating them reverses the label.

## Check on the doubled-class construction

Use $c=c_* k_8$, where $c_*$ is the positive content and $k_8$ is an admissible eighth scale. The known equations on $C_8$ are
$$
 R^2=U^2-dJ^2,\qquad z^2=(U+R)/(cV).
$$
On the open set where the expressions are defined put $b=J/(cVz)$. Then
$$
 (z+rb)^2=2(U+rJ)/(cV),\qquad
 z^2-db^2=2R/(cV).
$$
Conversely these quadratic equations and their conjugates recover $R=cV(z^2-db^2)/2$ and the original model. These are function-field identities. One takes the smooth projective normalizations for the covering curves.

Over an algebraic closure, the two distinct half-classes $T_3,T_2$ span $F[2]$. Taking the two square roots therefore gives the degree-four unramified cover associated to multiplication by 2. Its two sign characters are the Weil pairings against $T_3,T_2$ in that order. For a two-descent class with coordinates $(a,u)$ indexed by $0,\theta$, the twist multiplies the first right-hand side by $\bar u$ and the second by $u$. Their product has multiplier $N(u)\equiv a$ modulo squares, as required at the remaining point $T$. Geometrically the square roots are identified with the old ones after division by chosen square roots of these constants. Their Galois signs are exactly the two descent characters. This checks both the factor 2 and the conjugation convention.

Let $x_8\in\mathrm{Sel}_{16}(F)$ be the original class. If $q\in\mathrm{Sel}_2(F)$ is the twisting class, the new 16-covering represents $x_8+\iota_{2,16}q$ by translation of the descent cocycle. Composition of its covering map to $F$ with $[2]$ gives a 32-covering with class $\iota_{16,32}x_8+\iota_{2,32}q$. Its reduction to the 16-Selmer group is $2x_8$. By the kernel calculation in [NINTH.md](NINTH.md), $q$ ranges over the four classes modulo the rational torsion line, represented by the labels $1,\alpha,\eta,\alpha\eta$. This accounts for the four lifts over the **doubled** class. Their existence does not settle liftability of $x_8$ itself or the ninth pairing.
