# From the isogeny pairings to the 8-Selmer groups

Write $F$ for the rational twist, $G$ for its quotient by $T=(0,0)$ and $\phi:F\to G$ for the quotient isogeny. Set $U_i=S_i(F)$ and $V_i=S_i(G)$, with side named for the target of the covering. Thus $U_1$ contains $F(\mathbf Q)/\hat\phi G(\mathbf Q)$, $U_2$ is the image of $\mathrm{Sel}_2(F)$ in $U_1$, and $U_{2n}$ is the corresponding image of $\mathrm{Sel}_{2^n}(F)$. Use [Fisher, Theorem 2.1 and Lemma 2.2](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.pdf). Each odd-index pairing is alternating on its own side. Each even-index pairing pairs opposite sides. The respective radicals are the next spaces. The two torsion lines lie in every level.

## Norm classes and the pairing domain

Run [projections.py](projections.py) with cypari. It uses the local Kummer and global generator routines of [quadratic_descent.py](quadratic_descent.py), with the curves reconstructed from [curves10.json](curves10.json). It does not read previous bounds, quartics or PARI rank results.

For $F:y^2=x(x^2+Ax+B)$ put $C=A^2-4B$. Over the algebra $\mathbf Q\times\mathbf Q(\sqrt C)$ the norm-square condition determines the first square class from the second. At a place $v$, away from the 2-torsion, the second component of the Kummer image is represented by $x-(-A+\sqrt C)/2$. Its norm gives the first component, with the torsion convention $B$ at $x=0$. The checker imposes equality of each global combination with a combination of the exhibited local Kummer bases, introducing separate variables at every place. The local columns are independent, so projection of the nullspace to its global variables is injective. The checker multiplies out the resulting field elements, repeats the local membership tests and spans their norm classes. Allowing independent local lifts of a rational class instead gives the first isogeny Selmer group. Both computations are repeated on $G$.

For each entry in the [fifth-stage table](INDEPENDENT.md) the computed $U_2$ has basis $B,\alpha,\eta$, where $\alpha$ is the marked class of the quartic and $\eta$ is the test class. For all except 13, $V_1$ is already the torsion line, so the mixed pairing at level two vanishes.

For 13 the [opposite-side certificate](OPPOSITE13.md) exhibits two third-stage lifts with nonzero pairing. They span $V_2$ together with the torsion line by the norm check. Thus $V_3=V_2$, so the mixed pairing at level two vanishes here too. The nonzero alternating pairing gives $\dim V_4=1$.

In every row of the table, $U_3=U_2$. The verified fourth-stage covering places $\alpha$ in $U_4$. Since torsion survives too, $\dim U_4\ge2$. An alternating form on a three-dimensional space has radical of dimension one or three, hence $U_4=U_3$. Now $V_4$ is the torsion line, so the mixed pairing at level four vanishes. This proves $U_5=U_2$ and in particular $\eta\in U_5$.

The sign of $\Theta_5(\alpha,\eta)$ therefore determines the pairing on the entire space. Its only possible nonzero entry modulo the torsion line is this off-diagonal value. For 15 and 22 the negative sign leaves just the torsion line in $U_6$. For 3, 12, 13 and 16 the positive sign gives $\dim U_6=3$. As $V_6$ is the torsion line, $\Theta_6=0$ and $U_7=U_6$, $V_7=V_6$. This is a statement about images in a filtration. It does not assert local solubility of each fixed choice of higher covering over the displayed model.

## Exact group consequences

Put $d_n=\dim_{\mathbf F_2}\operatorname{im}(\mathrm{Sel}_{2^n}(F)\to\mathrm{Sel}_2(F))$. The exact sequence in Fisher's Lemma 2.2 gives

$$
d_n=\dim V_{2n-1}+\dim U_{2n}-1.
$$

The subtraction is the dimension of the boundary of $G[\hat\phi]\,(\mathbf Q)$, since $F[2]\,(\mathbf Q)$ maps to zero under $\phi$. For entry 5 use the [separate level-four calculation](INDEPENDENT.md) giving dimensions $(2,2)$ through level four and $(1,1)$ thereafter.

| Entries | $(d_1,d_2,d_3)$ | $\mathrm{Sel}_8(F)$ | Bound on twist rank |
|---|---|---|---:|
| 5, 15, 22 | $(3,3,1)$ | $C_2\oplus C_4^2$ | 0 |
| 3, 12, 16 | $(3,3,3)$ | $C_2\oplus C_8^2$ | 2 |
| 13 | $(5,5,3)$ | $C_2\oplus C_4^2\oplus C_8^2$ | 2 |

Indeed, with $r=\operatorname{rank}F(\mathbf Q)$, the Kummer sequences give

$$
d_n=1+r+\dim_{\mathbf F_2}(2^{n-1}\mathrm{Sha}(F)[2^n]),
$$

since reduction on point quotients is onto. There is no rational point of order four, since doubling to $T$ would require $x^2=B$. The last term counts the cyclic factors of $\mathrm{Sha}(F)[8]$ of order at least $2^n$ for $1\le n\le3$.

For $M=\mathrm{Sel}_8(F)$ this gives $\log_2|M|=d_1+d_2+d_3-2$. The inclusion $F[2]\to F[8]$ induces a map on Selmer groups whose kernel is the 2-Kummer image of $F[4]\,(\mathbf Q)=\langle T\rangle$. Its image reduces to zero at level two. The 8-Kummer class of $T$ has order two and reduces nontrivially, so $\dim M[2]\ge d_1$. The opposite inequality follows from $M[2]\to\mathrm{Sha}(F)[2]$ and the point subgroup. Multiplication by four on $M$ factors as reduction to level two followed by that inclusion. The torsion class is in the reduction image, so $\dim 4M=d_3-1$. These three invariants prove the group table.

In particular $\mathrm{Sha}(F)[2^\infty]\cong C_4^2$ for 5, 15 and 22. The calculation excludes order eight and hence every higher order. At this stage, for the four surviving rows, if $r=0$, then $\mathrm{Sha}(F)[8]\cong C_8^2$ with an additional $C_4^2$ for 13. If $r=2$, then $\mathrm{Sha}(F)[2^\infty]$ is trivial except for $C_4^2$ at 13. This level alone does not exclude $r=1$. Assuming finiteness of the 2-primary group excludes this case by the perfect alternating Cassels–Tate pairing, since $d_1-1-r$ would be odd.

[The seventh pairings](FOUR.md) extend this calculation to the exact 16-Selmer groups. They prove rank zero for entries 3 and 13.
