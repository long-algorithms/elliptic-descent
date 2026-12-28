# One construction for both eighth scales

The [Selmer calculation](NINTH.md) identifies the two scales in each row after forgetting the intermediate map. Here are explicit maps and the resulting change of local factors. They allow one calculation of the second function per row. This comparison does not compute the unknown ninth sign on 16.

## Map over the rationals

Use the coordinates of [TRACE12](TRACE12.md) and [TRACE16](TRACE16.md). Take $x,y$ in the stored order of eighth scales, $a=c_* x$, $a'=c_*y$, and $n=-x/\gcd(x,y)$. With $r^2=d$ and $\rho=r/n$ we have $a'=\rho^2 a$.

| Row | $d$ | $x$ | $y$ | $n$ |
|---|---:|---:|---:|---:|
| 12 | 828680528299 | −393742947 | −36439279257 | 94627 |
| 16 | 288950584484881 | −885182163 | −56762698443 | 2122739 |

Keep the point of $X=C_6$ fixed. In the function field $R^2=U^2-dJ^2$ and $aVz^2=U+R$. Put
$$
 \Phi(R,z)=(R',z')=\left(-R,\frac{nJ}{aVz}\right).
$$
Then $a'V(z')^2=U-R$. The inverse is $R=-R'$, $z=nJ/(aVz')$ with the **original** $a$. The formulas give a rational isomorphism of the smooth projective curves over $X$ by extension from the dense chart. They exchange the intermediate signs. In particular the two models must not count as separate point searches.

For $b_x=z+rJ/(aVz)$ and $b_y$ defined with primes, $\Phi^*b_y=b_x/\rho$. Any functions $h_{0,x},h_{2,x}$ meeting [the divisor requirements](HALVES9.md) transport by the inverse map because the projections to $X$ agree. For
$$
  F_x=\overline{b_x h_{2,x}/h_{0,x}}
$$
using unchanged transported functions gives $\Phi^*F_y=-F_x/\rho$. Instead transport $h_0$ unchanged and multiply the transported $h_2$ by $\rho$. Then $\Phi^*F_y=F_x$ exactly. This last convention is available since $h_2$ need only be defined over $K=\mathbf Q(r)$. Neither convention identifies independently normalized certificates term by term.

## Signs for unchanged transported functions

At matched points use $\Delta=c+er$ from [the mixed formula](MIXED.md). Writing $-1/\rho=\lambda+\mu\Delta$ gives $\lambda=nc/(de)$ and $-\mu/\lambda=1/c$. The factor by which the product over a rational place changes is
$$
  (\lambda,\eta)_v\,(-n^2/d,1/c)_v .
$$
The negative places are $3,43,251,23059$ on 12 and $2069,442271$ on 16. Both products are positive. Outside the stored set, $\rho$ is a unit and $\Delta$ has even valuations, so the multiplier contributes nothing. The same argument does **not** dispose of any vertical orders of the original function. Those still have to be determined once. In particular these lists are changes of signs, not signs of the pairing.

## Independent checks

Run `node transport.cjs` from this directory. The [checker](transport.cjs) uses only integer arithmetic. It checks the square ratio and the two scalar square roots and norms from each trace file. It rebuilds $U,J$ from theta7, including its norm multiplier, and uses the ordinary finite inputs in adic8 without the deeper overrides. For each stored $(R,z)$ it matches exactly one pair $(R',z')$ by the two congruences
$$
 R'=-R,\qquad (U+R)z'=nJz.
$$
The minimum relative residual valuations are 444 for 44 pairs on 12 and 448 for 46 pairs on 16, with a required threshold of 64. The comparisons use the rational approximations as stored. They are regression tests of coordinates, separate from the exact map proof and the [Hensel audit](LOCAL8.md). Altering the orientation on 16, the norm on 12, one finite root on 16 or one intermediate value on 12 caused rejection in separate tests. The local symbol calculation uses the rational Hilbert formulas at odd primes, at two and at infinity.
