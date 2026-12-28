# Aligning the two model-two embeddings

We can now put the two product tables in common coordinates and give the square root needed for the transfer on the seventh cover, for both rows and both eighth scales. This identifies the scalar to use **if** the rank-two transfer is found. The degree-16 quadric still needs an explicit point.

## The coordinate swap

Use $M=K(\epsilon,e)$ with $\epsilon^2=q$ and $e^2=\delta$ as in [the second pencil](PAIRED11.md). Write $*$ for changing $e$ alone. The map $\tau$ changes $\epsilon$ alone on entry 12 and both signs on entry 16. In each case $\tau$ commutes with $*$. Write a bar for changing $\epsilon$ on $L=K(\epsilon)$.

On $X=C_6$ the two blocks of model-two coordinates are $\xi,\xi'$. Choose the relative sign given by **system** in [trace12.py](trace12.py) or [trace16.py](trace16.py). On the chart $\xi_0+\xi'_0=1$ the returned eight functions are
$$
 U=(\xi+\xi',\epsilon(\xi-\xi')).
$$
Indeed the trace of a product column divided by its distinguished section gives the first sum, and the trace after multiplication by $\epsilon$ gives the second. Thus the two blocks are $(U_{0:4}\pm U_{4:8}/\epsilon)/2$. Both choices of $\tau$ exchange them with positive sign. For a column of coefficients one must conjugate and exchange the two blocks of four. This applies to the product columns as well as the linear forms.

Take $P=b\xi+g\xi'$ with $b,g$ from [the row 12 normalization](half2_12.py) or [the row 16 normalization](half2_16.py). Then $P^\tau=g^\tau\xi+b^\tau\xi'$. No automorphism of the degree-16 field is being asserted here.

## The square root on the seventh curve

Fix an eighth scale. Let $\mu$ be its earlier **multipliers** value, $\alpha$ the earlier content factor including this scale, $a=\alpha/2$ and $h=\mu P$. Use $S$ from **star2**, $J,\beta$ from **bar2** and $u^2=D_1/(s_7 D_0)$ with $s_7$ the seventh scale. Let $f$ be the function returned by **system**. The two earlier identities in these coordinates are
$$
 hh^*=aS^2/f,\qquad
 \tfrac12 f(G+G^*)+a S\bar S=\beta J^2u^2,\qquad G=h(h^\tau)^*.
$$
For the first, combine the star norm with the norm of $\mu$. For the second, writing $h=x+ey$ gives $(G+G^*)/2=x\bar x-\delta y\bar y$ on 12 and $x\bar x+\delta y\bar y$ on 16. These are the signs of [the 12 check](recovery12/check_bar2_12.py) and [the 16 check](check_bar2_16.py).

Put
$$
 T=a(h\bar S+h^\tau S),\qquad
 \kappa=\alpha\beta\mu\mu^\tau .
$$
Expanding $T^2$ and eliminating $S^2$ and $\bar S^2$ gives
$$
 T^2=a h h^\tau \left[f(G+G^*)+2aS\bar S\right]
     =\kappa P P^\tau J^2u^2.
$$
In particular $w=T/(Ju)$ has $w^2=\kappa P P^\tau$ on $C_7$. For homogeneous coordinates multiply $w$ by $\xi_0+\xi'_0$. This formula does not require a choice of the next radical on $C_8$.

Suppose the new transfer has $R(\ell)= (P/P^\tau)(\gamma\ell^\tau)^2$ on $X$, with the coordinate swap above. Then $\kappa R(\ell)=(\kappa P\gamma\ell^\tau/w)^2$. The next binary norm calculation must use this normalization or an equivalent square class. The remaining point, transfer and kernel checks are independent tasks.

## Exact checks

[aligned11.py](aligned11.py) verifies $\kappa=\rho\rho^\tau$ for $\rho=\alpha\lambda\mu$, using the **lastnorm** witness $\lambda\bar\lambda=\beta/\alpha$. For the two scales in stored order, it computes $t$ with $t^\tau=t$ and $\kappa_1=t^2\kappa_0$. Consequently the binary norm computation can be shared between scales. The formula for $w$ still uses the data for the chosen scale.

[check_scale2_11.py](check_scale2_11.py) proves neither multiplier becomes a square even over $M(\sqrt D)$. The roots of all three lower tower generators are simple at the stated place, and the unit $D$ is a square modulo $p$, so the place splits in the final extension. Both multipliers are nonsquare units.

| Row | Pencil | $p$ | $(r_0,\epsilon,e)$ | $D$ | $(\kappa_0,\kappa_1,t)$ |
|---:|---|---:|---|---:|---|
| 12 | original | 151 | 142, 144, 99 | 97 | 131, 61, 69 |
| 16 | compact | 179 | 128, 77, 144 | 19 | 150, 33, 133 |

A nonsquare scalar alone does not prove the unscaled conic insoluble. It rules out absorbing the scalar by simply rescaling the square variable.

[verify_align11.py](verify_align11.py) checks the formula directly without calling either earlier identity checker. It reconstructs the two blocks from $U$ in the exact fibre algebra and evaluates the original coefficient rows and the conjugated swapped rows separately. It checks $T^2=\kappa P P^\tau J^2u^2$ for all twelve combinations of row, scale and fibre $X_1=jX_0$ with $j=0,1,2$.

For a direct divisor bound use [the earlier sections](HALVES9.md) on $X$. The pole allowances for $P,P^\tau$, for $S,\bar S$, and for $J$ are $A_2,A_0,A_1$ respectively, all of degree eight. Since $\operatorname{div}(u^2)=2A_1-2A_0$, both sides have allowance $2A_2+2A_0$ of degree 32. Each fibre has four distinct points on the base quartic and two successive unramified quadratic lifts, as checked in [fibre9.py](fibre9.py) by the squarefree polynomial and the two units. The three disjoint fibres thus supply 48 geometric points where the displayed functions are defined. This exceeds the degree bound.

## Entry 16 fixed quadric over the rationals

Write $r,s,h$ temporarily for the coefficients in the pencil factorization. Use the algebra with parameter $\theta$ satisfying
$$
 \theta^2=(s-rh)-2h\theta .
$$
Its discriminant is $4v$. The [paired determinant calculation](PAIRED11.md) gives $g^2D=\tau(v)$, so the algebra is a field and maps isomorphically to $M(z)$ by applying $\tau$ on $M$ and sending $\theta$ to $-\tau(h)+gz$. This transports the form $\theta H+J$ to the paired quadric.

Write each of the four variables as $x_i+\theta y_i$ with $x_i,y_i\in M$. Only the first four powers of $\theta$ occur, including the constant. [cubictrace11.py](cubictrace11.py) changes the value basis using the 16 by 32 rational matrix of these powers times the octic basis. It reduced entries of the integral power table from 26,857 to 1,728 bits in this run. [pencil_forms11.py](pencil_forms11.py) then contracts the reduced power table with products in $M$, obtaining sixteen integral quadratic forms in 64 variables with coefficients of at most 3,573 bits. The upper triangular order is lexicographic and each cross monomial occurs once.

[audit_forms11.py](audit_forms11.py) checks the initial blocks and the recurrence by ordinary octic multiplication matrices, checks both value changes for invertibility and recomputes all 33,280 coefficients. A nonzero common rational zero is equivalent to an isotropic vector over the degree-16 field. We have not found such a vector yet.

## Replay

Run in the research directory with the previous inputs present and assertions enabled. The row 12 bar checker is under **recovery12**.

~~~sh
export PYTHONPATH="$PWD/recovery12:$PWD:$PYTHONPATH"
for i in 12 16; do
    python aligned11.py "$i"
    python generate_blocks11.py "$i"
    python verify_align11.py "$i"
done
python paired11.py 16
python check_scale2_11.py 16
python cubictrace11.py 16
python pencil_forms11.py 16
python audit_forms11.py 16
~~~

The extra row 12 nonsquare check uses **fac11_12_2.json**, generated by the factorization step on the original pencil. It does not require a completed determinant match.

~~~sh
python -c 'from fixed11 import resolve; resolve(12, 2, False)'
python check_scale2_11.py 12
~~~

| Generated file | SHA-256 on this run |
|---|---|
| align11_12.json | d6f9efb672ab703d637ea89761efdf9fbe6a629c7386e9dee816280bbeb35e68 |
| align11_16.json | 5683754569b09e46facde7f829ffc2fa2608e0e1d1466356ffa3cea153d87305 |
| cubic11_16.json | 5f6cf3b2b1651a9bdd06156d1a97131803cc2b2a906df96cfce52b2cf5f38ca0 |
| quad16_16.json | 2aa9cc30fea542db65ac897cb70ecbd4271798e15c7d1a0030e981c6685ae155 |
