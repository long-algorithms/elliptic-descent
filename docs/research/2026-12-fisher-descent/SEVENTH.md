# An explicit seventh lift on Fisher’s twist

27 December 2026. This calculation follows [the certificate through step six](AUDIT.md). The input is the twist $F$ in the `curve` field of [fisher.json](fisher.json). The `base.a` field contains Fisher’s original curve. We follow one marked branch above the squareclass $35$.

**Result.** The double cover of the previously certified 8-covering defined below is connected and everywhere locally soluble. Its degree over $F$ is $128$. The seventh scale in the stated normalization is $-22494$. This gives an explicit representative at the next isogeny step. It does not decide the seventh pairing, the existence of a 16-covering above this branch, or the rank.

## Notation and the companion

Write $C,D,X$ for the fourth, fifth and sixth curves in the chain of degree-two maps. They have maps $X\to D\to C$ with composite $\rho$ inducing multiplication by two up to sign on the Jacobians. Write $H$ for the hyperplane class on $C$ and $T$ for the unique nonzero rational 2-torsion point on $F$. Retain $l,z,\delta,R,L$ from [the original lift](AUDIT.md). Put

$$
 W=f/m,\quad w^2=W,\quad P=N_{L/\mathbf Q}(R+wl),\quad
 c_6=10230c,\quad v^2=P/c_6.
$$

The weights of $x,w,v$ are $1,1,2$. The positive rational content $c$ is computed by `pushout.cons`. All statements about covers refer to smooth projective models of function fields.

The [companion data](comp7.json) describe another embedding $C'$ of $C$ as an intersection of two quadrics. For $0\le i\le j<4$, the column indexed by $(i,j)$ of `transfer` gives a quadric $B_{ij}(x)$ replacing the product $y_i y_j$ of companion coordinates. All monomials use lexicographic order on nondecreasing index tuples. Read $B$ as symmetric. The following checks take place modulo the two original quadrics.

1. The ten entries span the eight-dimensional space of sections of $2H$. Thus they have no common zero.
2. All two-by-two minors vanish, and the two companion equations vanish after product substitution. The companion determinant pencil has distinct roots. The matrix therefore gives a map to the Veronese image of a smooth quartic. Its pullback of the ambient hyperplane has degree eight, equal to the degree of the image, so the map to $C'$ has degree one and is an isomorphism.
3. For the linear form $l_0$ stored in `l0`, the substitution sends $l_0^2$ to $W$. Hence the new hyperplane class $H'$ equals $H+T$ by the divisor calculation for $f$ in the previous audit.

On $D$ choose $y$ such that $y_i y_j=B_{ij}$ and $l_0(y)=w$. Explicitly $y=B l_0/w$ with coefficient columns. The companion uses $L'=\mathbf Q(\sqrt{35})$. Write $l',z',\delta'$ for `L,Z,d` in the companion file and $p$ for `plane`. Write $H_1,V_1$ for `H,V`. The identities checked by [audit7.py](audit7.py) give

$$
 wl'(y)=H_1(x),\quad wz'(y)=V_1(x),\qquad
 l'(y)^2-\delta'z'(y)^2=p(x)^2.
$$

The checker factors the pencil over $L'$ and verifies that $l'\pm\sqrt{\delta'}z'$ cut doubled generator lines on paired singular cones. It uses the rank-one restriction test from `audit8.tangent`. In particular their half-hyperplane classes $A'_1,A'_2$ satisfy $2A'_i=H'$ and $A'_1-A'_2=T$. The unordered pair is Galois invariant up to complementation, so the difference is rational. Complementary pairs of the four classes have the same difference.

## Constructing the square root

Put $P'=N_{L'/\mathbf Q}(H_1+wp)$. The [certificate](lift7.json) gives rational forms $A_4,B_3$ of degrees four and three, $h\in\mathbf Q^\times$ and $(j,k,s)$ with $\mu=j+k\sqrt{35}$. Set $Z_*=A_4+wB_3$. The two exact identities are

$$
 PP'=c_6 h Z_*^2,\qquad N_{L'/\mathbf Q}(\mu)h=s^2.
$$

For reconstruction, write $PP'=T_0+wT_1$. The two tangent identities imply that $T_0^2-WT_1^2=N^2$ with
$N=W N_L(z)N_{L'}(V_1)\sqrt{N_L(\delta) N_{L'}(\delta')}$. Here the norms on forms act on coefficients. Try both signs of $N$ and solve $T_1 A_4=(T_0\pm N)B_3$ on $C$, restricting $A_4$ to a multiple of $W$. The successful kernel has dimension one. This restriction is a search choice. The direct product tests in degrees eight and seven certify the answer independently of the kernel calculation. The rational conic for $\mu$ has solution $(22560548066,395327577)$ in our scaling.

Use $\beta$ from [tracebasis.py](tracebasis.py) and $C_0=\sqrt{N_L(\beta)c_6}>0$. For a quadratic field let $\tau$ denote half its trace. On $X$ define weight-two expressions

$$
 D_0=\tau_L(\beta(R+wl))+C_0 v,\qquad
 D_1=\tau_{L'}(\mu(H_1+wp))+sZ_*/v .
$$

For $i=0,1$, let $a_i$ be the positive rational content of the entire expression $D_i$. For $D_0$ use coefficients in the basis $1,w,v$ and for $D_1$ use $1,w,1/v,w/v$. Take coefficient vectors in the free quotients by the saturated relations of $C$ at their respective degrees. [scale7.py](scale7.py) obtains the content by integer row operations with unimodular transformation checks. The equation of our new extension of $\mathbf Q(X)$ is

$$
   -22494\,u^2=\Psi,\qquad \Psi=\frac{D_1/a_1}{D_0/a_0}.
$$

The denominator matters. A lone weight-one expression evaluated at arbitrary homogeneous coordinates need not give the correct local squareclass.

## Why this is the seventh isogeny

For the original cones let $2A_1$ denote a tangent divisor with $2A_1\sim H$. We use the same symbols for divisors and their classes when no ambiguity arises. The two conjugate factors of $D_0$ before taking the trace are $\beta w(l+R/w)$ and its conjugate. On $D$, the two paired tangent sections have square roots as sections of the same line bundle of class pulled back from $A_1$. Choose the sign of their product to obtain $R/w$. Then $l+R/w$ is half the square of their sum. The corresponding assertion for $D_1$ is obtained on $D$ using the tangent sections on $C'$ with product of the square roots equal to $p$. Indeed $H_1+wp=w(l'(y)+p)$.

After pullback to $X$, the four half-hyperplanes on each quartic become linearly equivalent within that group of four, since their differences are killed by $\rho^*$. For either expression $D_i/w$, the two terms before tracing are squares over the algebraic closure, in the same line bundle. Their product is the square of the correction term divided by $w$, by the two norm identities. The half trace plus this correction is half the square of a sum or difference. Thus the class of the half-divisor of the quotient is

$$
 \rho^*(A'_1-A_1).
$$

Equivalently the two square roots before the half trace have effective divisors of class $\rho^* A_1$ or $\rho^* A'_1$ respectively. The local sign checks exclude the identically zero expressions. As $2(A'_1-A_1)=H'-H=T$, the displayed class equals the nonzero rational point $T$ under the Jacobian identification. This proves geometric connectedness and identifies the double cover with the next isogeny, whose map on Jacobians is dual to $F\to F/\langle T\rangle$. Its composition with the previous degree-64 map has degree 128. One more dual step would be needed for degree $16^2$.

## Solubility at every place

- At the real place the old sign bracket is bisected with rational arithmetic. For the resulting interval [local7.py](local7.py) uses Arb enclosures to certify $W>0$, a choice of $w$ with $v^2>0$, and a choice of $v$ with $\Psi<0$. The bracket is in the chart $x_1=0$, with the same elimination identity as in `audit8.real`.
- At the twelve finite places in $S$ from [AUDIT.md](AUDIT.md), start from [places8.json](places8.json). Lift the two quadrics and the two successive roots. For a root approximation $b$ with residual valuation at least $n>2v_p(2b)$, the precision after lifting is at least $n-v_p(2b)$. Propagate the minimum input precision plus the minimum coefficient valuation through each integral-coordinate polynomial. Clear $v$ from the ratio by multiplying both parts by $v$. Their error valuations strictly exceed their value valuations by more than $2v_p(2)$. This fixes the local squareclass.
- On choosing a local point of $X$ as origin, the change of the double-cover fibre class under translation is the connecting map for the dual 2-isogeny. For $Y^2=X_0(X_0^2+A X_0+B)$ on $F$, this map is $X_0$ modulo squares, with values $1$ at infinity and $B$ at the point of order two. This follows from the double cover obtained by adjoining $\sqrt{X_0}$, since $\operatorname{div}(X_0)=2(T)-2(O)$. The stored translations have the class of $\Psi/(-22494)$, making the translated fibre soluble. Their abscissas in order at $2,3,5,7,11,13,23,31,163,2801,5059,3397291$ are $56,3,5,21,O,26,O,O,O,O,O,2$. Each finite abscissa is checked by a square test on both the translated and original twist equations. Solubility does not rely on the candidate count from the local-image routine.
- Outside $S$ the previous smooth model of $X$ has geometrically integral reduction. At its generic point $w,v$ are units in a primitive chart. The residue function field has basis $1,w,v,wv$ over the residue function field of $C$. Replacing $v,wv$ by $1/v,w/v$ also gives a basis since $v^2$ belongs to the intermediate field and is nonzero. The complete intersection has constant Hilbert function at these primes. Primitivity therefore gives each $D_i/a_i$ vertical valuation zero. The scale is an $S$-unit. The horizontal divisor is even, so the cover extends étale over this smooth model by local division by squares. The nonzero 2-torsion class stays nonzero in odd characteristic under good reduction. Hasse and Hensel give local points.

## Scope and audit history

The polar vector $(1,0,0,-4)$ in [make7.py](make7.py) is specific to this example. The conic solver uses the saturated quotient of the orthogonal lattice by a primitive isotropic vector at each step. It checks the determinant identity before proceeding. The companion, the mixed product, the scale and the local witnesses all replay from the previous stage and these choices.

An initial local-image run applied $d$ a second time to the already twisted input. The corrected run gives 32 candidate scales in place of 16. The smallest absolute scale remains $-22494$. At $3397291$ the corrected witness uses $X_0=2$. The regression rejects the erroneous $X_0=3$. The base-field point count used for cross-checks now takes its input from `base.a`. The actual point exclusion uses the defining equations.

This is one checked branch. A seventh lift alone gives no improved rank bound. The obstruction for a further lift requires a new pushout or an equivalent pairing calculation. The rank-zero possibility with nontrivial Tate–Shafarevich group remains open.

## Direct lifts and the remaining pairing

[direct7.json](direct7.json) provides a separate direct check at every prime of $S$. Each entry gives an approximation to $x$, an approximation to $w$ as a fraction, and a sign for the modular root defining $v$. [pairs7.py](pairs7.py) checks the Hensel bounds directly and tests whether $\Psi/(-22494)$ is a nonzero local square. This test uses no translation or local-image dimension. It reuses the exact radicand and precision routines from the translation check. The five active primes below have freshly lifted representatives from the quartic charts. The other seven use the earlier quartic inputs with compatible signs.

By [Fisher’s pairing theorem](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.pdf), the only entry needed on the quotient by rational torsion is $\Theta_7(35,1365)$. Indeed the opposite side is already the torsion line, so $S_7(F)=S_6(F)$. Alternation leaves only one off-diagonal entry on the two-dimensional quotient. A nonzero pairing forces twist rank zero. A zero pairing allows the next Selmer lift and by itself supplies no rational point.

For a future pushout function $g$ on the seventh curve corresponding to the rational nonzero 2-torsion of the isogenous Jacobian, normalize it to have even vertical orders outside $S$, or include any extra places explicitly. Assuming this normalization, at all other odd primes both arguments of the Hilbert symbol are units modulo squares. At the real place $1365$ is positive. Among primes in $S$, $1365$ is nonsquare only at $2,3,5,7,13$. For local values $q_p=g(P_p)\ne0,\infty$, write $e_p=v_p(q_p)$ and $u_p=p^{-e_p}q_p$. The product of the relevant Hilbert symbols reduces to

$$
 (-1)^{e_2+e_5}
 \left(\frac{u_3}{3}\right)
 \left(\frac{u_5}{5}\right)
 \left(\frac{u_7}{7}\right)
 \left(\frac{u_{13}}{13}\right).
$$

Here the symbols use the reductions of the units. The explicit local factors in `pairs7.local_sign` agree with PARI on representatives of every local squareclass in $S$. This is a formula for evaluating a future input. The $q_p$ have not been computed. In particular $\Psi$ is the function used to **construct** the seventh curve and cannot substitute for $g$ on that curve.
