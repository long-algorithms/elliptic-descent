# Fixed members of the companion pencils for entries 12 and 16

28 December 2026. This extends the fixed-parameter calculation of [HALVES9](HALVES9.md) to the two remaining pencils. All six pencils now have fixed members with checked determinant squareclasses. This is preparation for constructing the second half-divisor on entry 12. The [first half-divisor](TRACE12.md) has a rational representative there. Neither determinant test produces a point on a quadric.

## Reproduction

After [third9.py](third9.py) and the earlier tower checks, run

~~~sh
python3 third_pencil.py
sha256sum -c fixed2.sha256
python3 audit_third.py
~~~

The first command reconstructs two files of about 1.5 MB and 632 KB. The repository stores [hashes](fixed2.sha256) and the deterministic construction. The hashes document the particular choices in this run. The last command repeats the determinant calculation directly without factoring the resolvent. Run with assertions enabled.

## Fields and pencil

Let $K=\mathbf Q(r)$ with $r^2=d$ from [MIXED](MIXED.md). Use $q,\delta$ from the respective theta7 files. Put $L=K(\epsilon)$ with $\epsilon^2=q$ and $M=L(e)$ with $e^2=\delta$. These are fields since $q,\delta,\delta/q$ fail the exact quadratic square-root test in $K$. Write a bar for conjugation of $L/K$, extended by fixing $e$, and a star for conjugation of $M/L$. Output coordinates are nested pairs with $e$ outermost, then $\epsilon$, then $r$.

The first step reduces the eight-by-ten third product matrix over $L$. The two free columns in ascending order give two relations. For each relation clear rational denominators with their least common multiple and multiply by two. Form symmetric matrices $H,J$ by halving the mixed coefficients. This specifies the parameterization used in the files.

## Finding the parameters

Write
$$
 P(t)=\det(tH+J)/\det H=t^4+p t^3+w t^2+r_1t+s .
$$
Set $b=p/2$. The desired factorization is
$$
 P(t)=(t^2+bt+c)^2-\delta(h_b t+h_c)^2 .
$$
Eliminating $h_b,h_c$ gives a cubic equation in $c$,
$$
 (c^2-s)(b^2+2c-w)-(bc-r_1/2)^2=0.
$$

[The generator](third_pencil.py) takes the norm of this cubic down to the rationals. On both rows the result has degree 12. A degree-four factor has a linear gcd with the original cubic over $L$. Its root gives $c$. Recover $h_b$ by a square root of $(b^2+2c-w)/\delta$ and $h_c$ from $\delta h_b h_c=bc-r_1/2$. Put $B=b+eh_b$, $C=c+eh_c$, $E=B^2-4C$ and
$$
 y=-\overline{h_c/h_b},\qquad
 \delta g^2=y^2+\bar b y+\bar c .
$$
The fixed parameters are $y\pm eg$. For the two roots $x_1,x_2$ of either conjugate quadratic one has $(x_1-y)(x_2-y)=\delta g^2$, so the involution $x\mapsto y+\delta g^2/(x-y)$ exchanges the two roots. Choose the sign of $g$ for which
$$
 Q=(y+eg)\bar H+\bar J,\qquad
 \det Q=E z^2\ne0 .
$$

In both runs the verified choice was the negative of the first square root returned for $g$. The file gives **fixed** as $y,g$ including that sign and **factor** as $B,C,E,z$. The generator computes $\det Q$ by evaluation of the conjugated monic polynomial times $\overline{\det H}$.

[The audit](audit_third.py) shares the field arithmetic and kernel construction. It checks the factorization at the five integers from $-2$ to $2$, which suffice for a quartic identity. It checks both parameter equations, forms $Q$ explicitly, clears denominators and computes its determinant by the permutation formula. Both rows passed. The next problem is to exhibit an isotropic vector over $M$ for entry 12, then transfer its tangent and solve the resulting norm equation. No local solubility or global isotropy of this particular quadric is inferred solely from its determinant.
