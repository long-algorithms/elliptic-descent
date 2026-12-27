# Checking the seventh covering

Use `python check_seven.py` in the certificate directory after the checks in [INDEPENDENT.md](INDEPENDENT.md). The subscript on each file names the row. The method follows the [Fisher twist calculation](SEVENTH.md). Here $C=C_4$ is the smooth intersection of quadrics with hyperplane class $H$, $D=C_5$ is the normalization with $w^2=f/m$ and $X=C_6$ has $v^2=P/c_6$. The fifth pushout before primitive normalization is $P$, so $c_6$ is its content times the chosen sixth scale. The preceding checks give connected étale covers on these smooth genus-one curves. Write $T$ for the unique nonzero rational two-torsion class on $C$. The composite $X\to C$ induces multiplication by two up to sign.

## A rational companion

The checker verifies the ten products $y_i y_j$ of the companion coordinates on $C$ from `comp7`. They span the eight sections of $2H$, so have no common zero. Vanishing of the two-by-two minors puts their image in the quadratic Veronese. Thus the coordinate forms on the companion pull back to sections of $H'$ with $2H'=2H$. The identity $l_0(y)^2=f/m$ gives $H'-H=T$. On $D$ use the sign $l_0(y)=w$.

The original and companion identities give
$$
 L^2-\delta Z^2=(R/w)^2,\qquad
 L'^2-\delta' Z'^2=p^2,\qquad
 wL'=H_1,\quad wZ'=V_1 .
$$
The first identity was checked previously. The companion forms $L',Z'$ have no common zero since the two companion quadrics and these two linear forms span the entire ideal in degree three after reduction at a split prime. Here full rank modulo the prime certifies full rank in characteristic zero. Thus $L'\pm\sqrt{\delta'} Z'$ have even zero divisors because their product is $p^2$ and their zero sets are disjoint. The original pair has the same property by the earlier checks.

Write $P=N(R+wL)$ and $P'=N(H_1+wp)$, where each norm acts on coefficients in its own quadratic field. For $Z_*=A+wB$ the checker verifies
$$
 PP'=c_6 h Z_*^2,\qquad N(\beta)c_6=C_0^2,\qquad N(\mu)h=s^2.
$$
The first equality is tested modulo the original quadrics by clearing $w^2$ and comparing both coefficients in degrees eight and seven. The two scalar equalities use `beta` and `lift7`. With $\tau$ denoting half trace, define
$$
 D_0=\tau(\beta(R+wL))+C_0v,\qquad
 D_1=\tau(\mu(H_1+wp))+s Z_*/v.
$$
Divide each by its own positive rational content to obtain $D_i^{\rm prim}$. The seventh cover is the normalization of $k_7 u^2=\Psi=D_1^{\rm prim}/D_0^{\rm prim}$.

To see the class, choose half-divisors $A_0,A_1$ of the two even hyperplane sections on $C$, so $2A_0\sim H$ and $2A_1\sim H'$. All choices within either family agree on $X$ since their differences are two-torsion. The geometric identity $(a+b)^2=2((a^2+b^2)/2+ab)$ first combines the two tangent sections and then their two conjugates. In each application the square root of the product is prescribed by the identities above, and either sign gives a sum or difference of sections. Consequently $D_i/w$ has the pulled-back half-class of $A_i$. Their quotient has even divisor with half-class the pullback of $A_1-A_0$, which is $T$ under the identification of Jacobians. The local nonzero evaluations verify nonvanishing. This is the required pushout.

## Completeness and local arithmetic

The content calculation works in the integral quotient by the saturated equations of $C$ in each degree. For either expression the gcd of the component contents makes it primitive. Outside the previously checked set $S$, $w,v$ are units at the generic point of the good fibre and $1,w,1/v,w/v$ are independent over the function field of the base fibre. This follows from the two geometrically connected double covers. At least one normalized component survives reduction by constancy of the complete-intersection Hilbert function. Thus each expression has vertical order zero. Removing squares locally then gives units, and admissible scales have even valuation outside $S$. At such a prime any unit twist has smooth genus-one reduction and thus a local point by Hasse and Hensel.

The checker first verifies a point on $X$ at each listed place using `places8` and `real6`. The Kummer image computed on the twist translates the value of $\Psi$ to the complete set of local scale classes. Enumerating all signed squarefree products of the finite primes in $S$ gives every admissible global scale. The checker also tests Hilbert products against all opposite first-level classes. For each chosen `scale`, `direct7` and `real7` give separate local witnesses with $\Psi/k_7$ square, without the Kummer translation.

Finite checks lift the two quadrics using the earlier Jacobian-minor inequality. For a root approximation $r$, the residual error valuation $e$ includes the propagated coefficient errors and must exceed $2v_p(2r)$. Hensel on the equation scaled by $r^2$ gives a root with error valuation at least $e-v_p(2r)$. After multiplication by $v$ all expressions are polynomial in $x,w,v$. The propagated bounds must fix the square classes of both numerator and denominator, including two extra bits at 2. At infinity the bracket is refined by rational bisection and evaluated by outward-rounded Arb intervals. Both signs in the witness are relative to the homogeneous coordinates in the elimination formula.

## Verified data

| Entry | Sixth scale | Disjointness prime | Seventh scales | Chosen seventh scale |
|---|---:|---:|---:|---:|
| 3 | 739059 | 101 | 8 | 31336262265 |
| 12 | 41610 | 101 | 32 | −638958524646 |
| 13 | −28490 | 127 | 32 | −301599366 |
| 16 | 1122 | 101 | 128 | 25126137781294 |

The seventh-scale count is for the indicated sixth covering. Entry 13 uses the new earlier covering with fifth scale 2363190. On the previous branch with sixth scale −518 the local images had empty intersection. Restricting to that branch would have missed the seventh lift.
