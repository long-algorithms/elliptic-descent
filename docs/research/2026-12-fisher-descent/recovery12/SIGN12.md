# Fisher 12. Ninth pairing and vertical correction

28 December 2026. **Computational checkpoint pending clean replay.** The two separate calculations give the same candidate sign
$$
 \Theta_9(-2807,-6571815)=(-1)(-1)=+1
$$
for the twist with $d=828680528299$. The first factor is over the stored places. The second comes from the vertical divisor outside those places. The sign on the stored set alone would give the wrong conclusion.

The executor disconnected during the combined replay. The separate runs of the section, scalar, local, ideal and residual checks had returned the values below. The recovered scripts and certificate regeneration must be retested before treating this as a released certificate. The committed input through [quartic descent](DESCEND2_12.md) is unaffected.

By [the group calculation](NINTH.md), a positive sign gives $\mathrm{Sel}_{32}(F)\simeq C_2\oplus C_{32}^2$ and four lifts above the marked 16-Selmer class. This still permits rank zero on the twist. We have no marked 32-covering equations here and no rank improvement. The geometric and arithmetic arguments do not require BSD, GRH or a finiteness hypothesis.

## Stored places

Use the [mixed formula](MIXED.md) with $a=\overline{b_Zh_2/h_0}$ from [the last descent](BAR2_12.md) and quadratic Hilbert argument $\Delta=818677172+7654r$. The stored set $\mathcal S$ in order is
$$
 \infty,2,3,5,7,13,19,29,43,73,89,251,401,23059,203659.
$$
Use one branch per place. The signs agreed across all 88 finite and eight real evaluations in the sense that every branch for a fixed scale and place gave the same sign. The negative places for $-393742947$ were $\infty,5,19,73,401$. For $-36439279257$ they were $\infty,5,43,73,251$. The finite tests use propagated absolute precision and the square-stability inequality in MIXED. At infinity use Arb interval arithmetic on the rational brackets and test the component at the negative real embedding. The 3-adic deck-translation test identified $T_2$ for all eight ordered pairs.

## Computing good vertical orders

All valuations in this section are at primes of $K$ away from $\mathcal S$. Use the smooth geometrically integral reductions and primitive sections of [the seventh](CHECK_SEVEN.md) and [eighth stages](CHECK_LAST.md). Equivalently, work at the generic point of each good fibre, removing local squares in the étale covering maps. The maps have degree prime to the residue characteristic. After extension to a strict henselian good base, the connected covers are isogenies up to translation and their kernels extend étale. The vertical valuation is unique and invariant under deck transformations. Thus for an involution $\sigma$, $2v(H)=v(H\sigma H)$. For a sum of invariant and anti-invariant functions the order is the minimum of the two orders, since the projections use only division by 2. These statements also apply after unramified base change. We use only the base-field combinations below.

For a trace section of model $i$, write
$$
 V_i(W)=\frac{W\xi+W'\xi'}{\lambda\xi+\lambda'\xi'} .
$$
Here the prime negates the auxiliary square root of that model, the denominator is its distinguished form, and $\xi$ denotes the corresponding four sections. The involution over the intermediate degree-two curve changes the relative sign. For models zero and one the product of the distinguished forms changes sign under $v_{\rm coord}\mapsto-v_{\rm coord}$. For model two the product $n$ of HALF2_12 has square on $D_2$ and cannot be invariant. Indeed if it were invariant, $F_2/w$ would belong to $D_2$. Its part even under $v_{\rm coord}\mapsto-v_{\rm coord}$ would then come from the base $C_4$, because that automorphism negates $Y^{(2)}$. But this part contains $f_2/w$ with $f_2$ nonzero modulo the quadrics, checked in the computation. Hence
$$
 2v(V_i(W))=v(\mathrm{im}((W\xi)^2))-v(\mathrm{im}((\lambda\xi)^2)),
$$
where $\mathrm{im}$ takes the coefficient of the auxiliary square root. The identical scalar in numerator and denominator cancels. This calculation needs no splitting or unit condition on the auxiliary parameter.

Both images are linear combinations of the $X_{\rm base}$ and $Y$ blocks. The blocks have opposite involution signs, so twice the order of a linear combination is the minimum of the orders of the squares of the separate blocks. For $X_{\rm base}$ take the squares of the four coefficients. For $Y$ form the quadratic on $X_{\rm base}$ by the stored transfer, including the factor 2 in model two. Take the ideal of the resulting coefficients modulo the saturated quadratic relations. In each degree the integral kernel of the relation matrix is obtained by a unimodular Hermite transform. Applying that kernel to a coefficient vector gives coordinates in the saturated quotient. Constancy of the complete-intersection Hilbert function on good fibres proves the content assertion. This computes $4v(V_i)$ exactly away from $\mathcal S$.

For $h_0$ put $k=-42697082055$ and write $\lambda_0 H_0$ for the scaled input to the final trace in TRACE12. Its imaginary coefficient in $1,\sqrt{k}$ is $V_0+uV_1$. The involution reversing $b_Z$ with $u$ fixed gives the product $4k(V_0+uV_1)^2$. Since $u$ is a unit at the generic point, this gives
$$
 4v(h_0)=2v(k)+\min(4v(V_0),4v(V_1)).
$$
For the first term, use the coefficients $A,B$ after the multiplier in trace12.lines. With $\rho$ negating $\sqrt k$, the product of the desired linear section with the distinguished form is $(\lambda_0 A-\rho(\lambda_0 B))/(2\sqrt k)$, using the constant part in the earlier quadratic extension. Solve the eight linear equations and check consistency. For the second term take $\sqrt{-2807}$ times the $\sqrt k$ coefficient of $\lambda_0 W$ for $W$ in STAR12.

For $h_2$ write the $\epsilon$ coefficient of $\lambda H$ in BAR2_12 as $V_2+V'_0/b_Z$ where the superscript here labels a different first-model section. The involution reversing $u$ with $b_Z$ fixed gives the analogous product with $q$ in place of $k$. It follows that
$$
 4v(b_Z h_2)=2v(q)+\min(4v(V_2)+2v(2f/\alpha),4v(V'_0)).
$$
Compute the order of $f$ from the normalized four theta7 components modulo the saturated relations in degrees one through four. The denominator $D_0$ is primitive. Retain $\alpha$ in this formula, including its factor 107. Subtract the $h_0$ order and conjugate the resulting ideal to obtain $I$ with $v(I)=4v(a)$ outside $\mathcal S$.

## Two normalizations and direct checks

Work in $\mathbf Z[r]$, the maximal order since $d$ is squarefree and $3\bmod4$. From a triangular basis $(A+Br,Cr)$ of $I$, strip the rational primes in $\mathcal S$ from $A,C/A$ and take positive fourth roots $t,n$. A candidate for the fourth root ideal is generated by $t(1+wr),tnr$ with $w\equiv B/A\bmod n$. The proof checks the fourth power by ideal multiplication, independently of how the root was found. For two short elements $m$ of the inverse root ideal, set $D=m I^{1/4}$. Verify integrality and $(m^4 I)/D^4$ equal to the unit ideal away from $\mathcal S$ by checking denominators and determinant.

At each remaining prime the horizontal divisor of $ma$ is even. By the good model its local evaluation has valuation congruent to $v(D)$ modulo two. The Hilbert argument $\Delta$ has even valuation outside $\mathcal S$ and is a unit at the residual primes below. Thus the corrected product there is given by the residue characters to the indicated orders. Global reciprocity for $(m,\Delta)$ restores the product for $a$ by multiplying by the factors of $m$ on $\mathcal S$.

| Scale | Norm of $D$ | Residual prime | Symbol of $ma$ | Product for $m$ on $\mathcal S$ | Product for $a$ off $\mathcal S$ |
|---:|---:|---:|---:|---:|---:|
| −393742947 | 464274 | 25793 | −1 | +1 | −1 |
| −393742947 | 1780201 | 1780201 | +1 | −1 | −1 |
| −36439279257 | 362047 | 51721 | +1 | −1 | −1 |
| −36439279257 | 88345 | 17669 | −1 | +1 | −1 |

Direct checks at each residual prime lifted a smooth base point and four successive simple square roots through exponent 64. The norm of the rescaled value had valuation one in every case and the Hilbert reductions agreed with the ideal calculation. These sample checks supplement the all-prime ideal identity.

## Priority

The [Zagreb table](https://web.math.pmf.unizg.hr/~duje/tors/torsquad.html) still listed Helm and Voznyy at five for this torsion group on 28 December 2026. [Fisher's higher descents](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.pdf) and the [earlier review](PRIORITY9.md) supply the method and context. A search for the exact radicand and the torsion category did not identify a prior published computation of this pairing. The two X feeds were not usable for independent confirmation. No priority or record claim is made.
