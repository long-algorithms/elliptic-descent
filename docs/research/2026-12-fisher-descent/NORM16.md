# Fisher 16 · First normalized function over the quartic field

After [transfer of the tangent](TANGENT16.md), the binary norm equation has a solution over $M$. This gives the first function over $M$ in [the half-divisor construction](HALVES9.md), model zero. It leaves the field descents, companion function, vertical orders and ninth pairing to be determined. There is no new Mordell–Weil point.

## Exact identities

Retain $a=R_{00}$, $l_i=R_{0i}$, $E$ and $Z$ from the transfer, so $l_i l_j-EZ_iZ_j=aR_{ij}$. For the direction $p$ of [the certificate](norm16.json) put
$$
 u=p^t l,\quad v=p^t Z,\quad c=p^t Rp=(u^2-Ev^2)/a.
$$
The three entries of **solution** are $A,B,W$ in order, in the basis $1,r,e,re$. They have at most 1365 bits and satisfy $A^2-EB^2=cW^2$ with $cW\ne0$. Write $s=A/W,\ t=B/W$. In the quadratic algebra with $\omega^2=E$, put
$$
 L_i+\omega Z'_i=\frac{(s-\omega t)(u-\omega v)(l_i+\omega Z_i)}{ac}.
$$
Polarizing the norm gives $L_i L_j-E Z'_i Z'_j=R_{ij}$. All ten identities are verified individually. On the same domain as the model-zero formula in HALVES9 the result is
$$
 h_{0,M}=\frac{L(\xi)+\gamma(\xi')}{\lambda(\xi)+\lambda'(\xi')}.
$$
The entry 16 sections use [the original columns](pair9_16_0.json), [line](line_16_0.json) and [beta](beta_16.json). The routine **half_coefficients** returns the rows for $\lambda^2,\lambda L,\lambda'\gamma$ and the constant for the cross term. The use of this function as a geometric half-section relies on the earlier marked-model identifications.

## Checks

From the Fisher directory with assertions enabled run

~~~sh
python3 audit_tangent16.py
python3 check_norm16.py
~~~

[The first program](audit_tangent16.py) uses only rational fractions and Python integers. It checks the plane equation, the point and 16 negative controls, all eight transfer identities, the scalar $p^tRp$ directly and the norm solution. [The second program](check_norm16.py) includes [the transfer verification](check_transfer16.py), reconstructs $Z$, checks normalization and computes the three coefficient rows. Neither requires the prime-search heuristics or assumptions on BSD or rank.

## Discovery and replay

To reduce the size of the norm problem, project the four rows $(l_i,Z_i)$ together with their basis multiples to an eight-dimensional rational lattice. After clearing denominators and content, use a Hermite basis, reduce by LLL and subtract kernel combinations from the preimages. The direction used here is the first reduced preimage plus five times the second. The absolute numerator of the rational norm falls from 17763 bits for $a$ to under 1100 for $c$.

The [conic solver](conic_tower.py) is specialized to this field tower. It handles both the original plane section and the diagonal form $\langle1,-E,-c\rangle$. Divide a ternary by its determinant before restriction of scalars. The [two-row parameter change](TANGENT16.md) is used on two successive totally isotropic spaces. The table records the choices in the stored coordinate systems.

| Problem | Change component | First parameter | Fixed-row shear | Second parameter |
|---|---|---:|---:|---:|
| Point | No | −1108 | 0 | 78268 |
| Norm | Yes | 133 | 2 | 359953 |

The second change for the norm keeps the first row plus twice the second. The search filtered local conditions above 11 and 23 before testing cofactors. After the change both coefficients outside $L$ vanish. Divide the restricted ternary by $\delta$ and find a three-space killing the remaining irrational coefficient. For the resulting rational ternary $J$, solve $\operatorname{adj}(J)\oplus\langle14595\rangle$. A zero with last coordinate nonzero gives a plane with determinant in the squareclass of $-14595$, so the binary restriction splits over $L$. Compose the maps and shorten the projective point by intersecting a four-dimensional rational row space with the integer lattice one coordinate at a time.

[The complete reconstruction](recover_tangent16.py) starts from the committed six-space for the point and generates the six-space for the norm. Run each command in a fresh process. Both returned the exact archived files here.

~~~sh
python3 recover_tangent16.py point16
python3 recover_tangent16.py norm16
~~~

Different PARI or FLINT versions can select different bases and invalidate the recorded parameters. The search uses probable-prime hints and a restored PARI random state at the stage boundaries. The constant parameters do not define a general solubility test. The independent certificate checks above work without replaying this search.
