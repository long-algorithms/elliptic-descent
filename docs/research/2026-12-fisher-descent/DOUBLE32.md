# Explicit 32-coverings over four 16-Selmer classes on each twist

On entries 12 and 16 let $x_8$ be the [marked 16-covering](FOUR.md) and $T=(0,0)$ on the rational twist $F$. We give all four lifts to $\mathrm{Sel}_{32}(F)$ in each of the following four fibres,
$$
 \pm 2x_8,\qquad \pm 2x_8+\delta_{16}(T).
$$
This constructs **16 distinct locally soluble 32-covering classes per twist**. They are represented by four source models per row with different maps to $F$. They are all of order 16. None reduces to $x_8$. Lifting $x_8$ itself would require an element of order 32. The [ninth pairing](MIXED.md) remains open on both rows.

## Equations over the sixth stage

Use the equations of [CHECK_SEVEN.md](CHECK_SEVEN.md) through $X=C_6$ and $U,J,V,c_*$ from [CHECK_LAST.md](CHECK_LAST.md). Take the first admissible $k_8$ in [FOUR.md](FOUR.md). Write $r^2=d$, $K=\mathbf Q(r)$ and $u=u_0+ru_1$ from the four entries of **u** in [double32_12.json](double32_12.json) or [double32_16.json](double32_16.json). Above $X$ adjoin $a,b$ by
$$
 \begin{aligned}
 c_*k_8 V(a^2+d b^2)&=2(u_0 U-d u_1 J),\\
 c_*k_8 V ab&=u_0 J-u_1 U .
 \end{aligned}
$$
Use the smooth projective model of this function field. This is the expansion of
$$
 (a+rb)^2=\frac{2\bar u(U+rJ)}{c_* k_8 V}
$$
together with its conjugate. For $u=1$ take $a=z$ and $b=J/(c_*k_8 Vz)$ on the earlier eighth curve. The [local orientation proof](ORIENT6.md) establishes the factor of two and the conjugation. It also proves that these four choices twist the same covering by the four 2-Selmer classes modulo the torsion line. In particular each still defines a locally soluble 16-covering by the original map through $X$. This uses the Kummer local conditions, without a new search for local points on the twisted models.

## The covering maps

The following recipe fixes all choices including the final sextic. Use the five records $(e,c,m,h,j)$ in the corresponding **lfour** file, [12](lfour12_1.json) or [16](lfour16_1.json), as in the [fourth-stage checker](check_four.py). All binary forms are in descending order in the first variable. At the projection to $C_4$ evaluate the first four quadrics of **h.map** to obtain $t_0,t_1,t_2,t_3$. Put
$$
 Z=m.k\ c.\mathrm{conic}[2](t_2,t_3),\qquad
 (Q,W)=e.\mathrm{forms}[0],\qquad V_6=\text{the sextic stored as V in the new file}.
$$
Subscripts and array indices start at zero. Evaluate all three binary forms $Q,W,V_6$ at $(t_0,t_1)$. The fourth-stage relations and the conic equation give $Z^2=Q$. We check
$$
 V_6^2=W(W^2+AWQ+BQ^2).
$$
Thus $P=(W/Q,V_6/Z^3)$ is the original map to $F$, up to the sign convention for $x_8$. Indeed the base-point-free quadratic pair gives degree eight to the parameter line, hence degree four to the binary quartic. The binary quartic maps to $F$ with degree four by coprimality and degree of $W,Q$. The two degree-four maps induce $[2]$ up to sign on Jacobians. Indeed the previously checked invariants identify the Jacobians with $F$ and $\operatorname{End}_{\mathbf Q}(F)=\mathbf Z$. The successive projections to $C_4$ from the twisted model have degree 16 in total. Over the algebraic closure all four sources are identified with the original 16-covering compatibly with the projections to $X$.

For each $\sigma=\pm 1$ and $e_0=0,1$ the desired degree-1024 map is
$$
 [2\sigma]P+e_0T.
$$
The group operation here is on $F$. For example the duplication formula uses the slope $(3x^2+2Ax+B)/(2y)$ and translation by $T$ sends $(x,y)$ to $(B/x,-By/x^2)$. All rational formulas extend uniquely across omitted points by smoothness and properness.

## Membership and completeness

Take $\theta=(-A+s r)/2$ with $s>0$ as in [MIXED.md](MIXED.md). The nontrivial generators used for $u$ are
$$
 u_\alpha=4(W_0-\theta Q_0),\qquad u_\eta=t(X_0+Y_0r),
$$
where $W_0,Q_0$ are the leading coefficients and the second expression is the [verified mixed input](MIXED.md). The first is a Kummer coordinate of the earlier binary quartic. Indeed $W/\alpha$ and $(W-\theta Q)/(W_0-\theta Q_0)$ are polynomial squares over $\mathbf Q$ and $K$ respectively. Dividing by $Z^2$ gives the Kummer coordinates on a dense open of that covering. The usual Kummer map reads off these constants modulo squares, or one may use local solubility at every place and the unramified condition away from the bad primes. The projection to $U_1$ is $\alpha$. The three rational classes $B,\alpha,\eta$ are independent and $\mathrm{Sel}_2(F)\to U_2$ is an isomorphism. Hence the four multipliers give every class modulo the torsion line.

Write $\iota$ for inclusions on Selmer groups induced by inclusion of torsion modules. For the corresponding $q\in\mathrm{Sel}_2(F)$, the map just given represents
$$
 \sigma\iota_{16,32}x_8+\iota_{2,32}q+e_0\delta_{32}(T).
$$
Every term satisfies the local conditions. Reduction to level 16 gives $\sigma 2x_8+e_0\delta_{16}(T)$. The kernel of reduction is precisely the image of $\iota_{2,32}$ and has order four, by [the group calculation](NINTH.md). This proves completeness in each fibre. Since the reduction of $x_8$ to level two is independent of torsion, its order is 16 and its eighth multiple is nonzero and independent of $\delta_{16}(T)$, which reduces nontrivially. The four base classes are distinct. The inclusion to level 32 kills only that torsion summand, so the 16 displayed classes all have order 16. Their existence is compatible with either ninth sign.

## Checks

Run the earlier verification through [FOUR.md](FOUR.md) and the checks for the [new local inputs](LOCAL8.md), then run

~~~sh
python3 eta_lift.py
python3 orientation.py
python3 orient6.py 12 16
python3 double32.py
python3 check_double_inputs.py 12 16
~~~

The first implementation compares polynomial coefficients exactly. The independent check recovers the sextic identity by 13 evaluations of a polynomial of degree at most 12 and tests the $\alpha$ coordinate at all 31 listed places across the two curves. This computation does not use BSD or a height bound.

