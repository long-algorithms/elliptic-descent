# Solubility of the second companion quadric for Fisher 16

**The fixed quaternary quadric in [the third pencil](THIRD_PENCIL.md) has a point over the specified octic field.** This also gives a short alternative to the existence part of [the local calculation for 12](COMPANION_LOCAL12.md). We still need coordinates on 16. The statement gives no point on the genus-one intersection or on the twist.

## Proof

Use $K=\mathbf Q(\sqrt d)$, $L=K(\epsilon)$, $M=L(e)$ with the companion parameters $\epsilon^2=q$, $e^2=\delta$ from theta7. Unlike the first pencil these are the fields of model two. Let $S$ denote its eight-by-ten product matrix and let a bar negate $\epsilon$. Let $H,J$ be the two symmetric forms from the kernel of $S$ with the usual doubling of mixed coefficients. For every completion $M_w$ the following construction gives an isotropic direction for **every** member of the conjugate pencil.

1. The [early stages](INDEPENDENT.md) and the [seventh-stage verification](CHECK_SEVEN.md) supply a point of $X=C_6$ over the underlying rational completion. At the listed places there are explicit witnesses. Outside that set the smooth geometrically integral genus-one reduction has a point by the Hasse bound, and Hensel lifting applies. Base change gives an $M_w$-point. Choose one off the finitely many excluded chart divisors, which is possible by smoothness over the infinite local field.
2. Use the map to $D_2$ in [HALVES9](HALVES9.md) to obtain $u=(y^{(2)},x)$ over $M_w$. This step uses the existing $w,v$ coordinates on the sixth curve, without taking a new square root. The map uses coefficients in $K$, fixed by the bar.
3. Arrange the ten entries of $\bar S^t u$ as a symmetric four-by-four matrix $P$. The [20 relations](third9.py) for $S$ hold also for $\bar S$ by conjugating the identities over $K$. All two-by-two minors vanish. Full row rank gives $P\ne0$. In particular there is an index $i$ with $P_{ii}\ne0$, since otherwise every $P_{ij}^2=P_{ii}P_{jj}$ would vanish. For column $v_i=P_{\cdot i}$ one has
$$
 v_i v_i^t=P_{ii}P.
$$
The kernel relations give $\operatorname{tr}(\bar H P)=\operatorname{tr}(\bar J P)=0$. Hence $v_i$ is a nonzero common zero over $M_w$. This avoids a square root of $P_{ii}$ and works also at dyadic places.

Apply Hasse–Minkowski to the single nonsingular quadratic form $Q=(y+eg)\bar H+\bar J$ over the number field $M$. Nonsingularity is checked by [the pencil certificate](THIRD_PENCIL.md). This proves the assertion. The same argument works for every nonsingular member over $M$. It does not simultaneously globalize the local common zeros. Nor does it imply that an arbitrary chosen plane section is soluble.

## Two conditional consequences for the remaining construction

* Once a nonzero tangent $\gamma$ and a symmetric **rank-two** transfer $R$ satisfying $S\,\mathrm{flat}(R)=\bar S\,\mathrm{flat}(\gamma\gamma^t)$ are checked, $R$ represents one over $M$. Indeed on the chart of [the second half-divisor](HALF2_12.md) use $m=\omega_0^2$, $m'=(\omega'_0)^2$, $n^2=mm'$ and $B=\omega'_0\gamma^t\omega'$. The column $V=\omega_0\omega$ is defined by products alone. Then $V^t R V=m(\gamma^t\omega')^2=(nB/m')^2$. Avoid the zeros of $m,m',n,B$ at each completion. The last section is nonzero by independence. Thus the nonsingular binary part represents one everywhere locally. Apply Hasse–Minkowski to this binary form minus a square. If the global zero is at infinity the binary form is split and already represents one.
* If the next conjugate-product calculation gives $fhh^*=\beta S_0^2$ as in [STAR2_12](STAR2_12.md), then $2\beta/\alpha$ is a norm from $M$ to $L$ for either scale. On the locally soluble eighth covering $b_Z^2=2f/\alpha$, so $N(h b_Z/S_0)=2\beta/\alpha$. Evaluate off the exceptional divisors over every completion of $L$, allowing split quadratic algebras. Hasse–Minkowski for the norm conic suffices. Since $M/L$ is a field the global point has nonzero homogenizing coordinate.

These consequences are existence tests only. They assume the indicated identities, which remain to be constructed for the second companion on 16. No analytic conjecture enters. The use of local points on a covering to solve auxiliary quadratic equations is classical. See [Fisher, Higher descents on an elliptic curve with a rational 2-torsion point](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.pdf), p. 16 for a related application to conics. We claim no priority for this principle.

## Separate product check

Run `node audit_products.cjs` in the Fisher directory. This [integer calculation](audit_products.cjs) reads only the two quadrics, the companion parameters and transfer, and the ten product columns for each row. It checks rank eight by elimination after specialization at 107 and 103 respectively. It checks the Veronese relations in characteristic zero by enumerating the three pairings of each sorted quadruple, clearing common denominators and doing polynomial reduction by integer elimination. Products of two companion coordinates are replaced by the transfer. For the mixed terms we first multiply by the nonzero first companion coordinate. The relevant ideals in degrees two and three are spanned by the two defining quadrics and their eight linear multiples respectively.

Both rows passed all 20 relations. In a separate negative test we incremented the numerator of the constant component of each of the 80 entries in turn, before reducing the fraction. All 160 perturbations gave nonzero remainders. This checks the inputs needed for the common-zero argument. The checks of the tower, the transfer and the particular fixed parameter are still prerequisites.
