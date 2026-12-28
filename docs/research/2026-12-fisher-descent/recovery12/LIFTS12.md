# Entry 12. Local equations for lifting the marked 16-covering

**Status.** [The exact matrix certificate](lift12.json) and [solver](lift12.cjs) are checked separately from the reconstruction of the quadratic function. No value of that function is an input to the certificate. The [interface to the reconstruction](lift_input12.py) still needs an end-to-end run. No rank or priority claim. The algebra below uses no analytic hypothesis.

## What is being solved

Use the curve $F:y^2=x(x^2+Ax+B)$, $C=A^2-4B=s^2d$, $K=\mathbf Q(r)$, $r^2=d=828680528299$, and $\theta=(-A+sr)/2$ of [the mixed calculation](../MIXED.md). Write $N$ for the quadratic norm. In the usual étale coordinates a 2-cohomology class is $(Ng,g)$ modulo squares. This follows by dropping the first coordinate from the kernel of the norm on the three root coordinates. The two remaining sign characters are the Weil pairings with the points over $\theta,\bar\theta$.

Assume the geometric and vertical checks in [BAR2_12](BAR2_12.md) and [SIGN12](SIGN12.md) have been replayed. Let $a$ be the quadratic function there, $m$ a normalizing multiplier, and $P_v$ local points of the marked curve. We want a constant $c$ such that $cma(P_v)$ is locally Kummer at every place. Over the open set where the functions are regular and nonzero the equations are
$$
 (X+rY)^2=cma,
$$
meaning two rational equations obtained by coefficients. Take the smooth projective normalization. The half-divisor classes of $a,\bar a$ are the two independent nonrational points of order two. Over an algebraic closure adjoining their square roots gives the connected étale cover corresponding to the full two-torsion in the Picard group, hence multiplication by two after choosing origins. Composing with the marked 16-cover gives a 32-cover. Translation on the marked curve changes the evaluation class by the corresponding local Kummer class, by the two-descent evaluation formula. Thus membership exactly tests local solubility. The actual constants require local input still to be recovered.

Use $P=\mathcal S$ or append one residual prime in the table below. The first system is a reference. The vertical calculation is needed for a marked input. At odd good places outside $P$, even vertical and horizontal orders give even valuations on evaluation. The local Kummer image there consists of the unramified classes. At the one extra split good prime, the ideal $D$ in SIGN12 gives the two parities. A local generator of $D$ suffices because all unit pairs are locally Kummer.

## Global generators

Let $G_P$ be the subgroup of $K^\times/K^{\times2}$ with even valuations away from $P$. The kernel of its norm consists of rational classes. Indeed, for $Ng=t^2$, use $g=(g+t)^2/(\operatorname{Tr}g+2t)$, choosing a sign with nonzero denominator. All ramification is in $P$, so rational representatives have even valuations outside $P$. The only rational relation is the class of $d$. Take $-1$ and the finite primes in order, omitting 203659, a divisor of $d$.

For the image, rational $P$-classes $n$ must satisfy $(n,d)_v=1$ for $v\in P$. Binary elimination gives dimensions 10 and 11 respectively. Each basis element has a witness $x^2-dy^2=nz^2$, $\gcd(x,y)=1$ in the norm table. Thus $x+yr$ realizes the norm modulo squares. At odd unramified primes outside $P$, primitivity excludes inert divisibility and divisibility in both split components. The valuation of the norm is even. These witnesses attain the upper bound, so there is no class group assumption. Append these columns after the rational columns, in the order of elimination. The extra prime adds one rational column and one norm column.

## Local quotient

At $v$ each listed probe $z=2x$ represents $\gamma=4(x-\theta)=2(z+A)-2sr$. For $z\ne0$ test that $2z((z+A)^2-C)=16y^2$ is a nonzero square. Use $z=0$ for $(0,0)$. The number $t_v$ of probes is one at infinity, one at odd nonsplit places, two at odd split places and two at 2. These are the dimensions of $F(\mathbf Q_v)/2F(\mathbf Q_v)$ by the real components and the index formula for multiplication by two on the compact local group. Here $d\equiv3\bmod8$. The full quadratic squareclass space has dimension $2t_v$.

For a probe $h$ the row on $g$ is the sign bit of
$$
 (Ng,Nh)_v \prod_{w\mid v}(g,h)_w .
$$
For $g=x+yr$, $h=a+br$ and $by\ne0$, put $\mu=y/b,\ \lambda=x-\mu a$. For $\lambda\ne0$ the second factor is $(\lambda,Nh)_v(Ng,-\mu/\lambda)_v$ by Steinberg applied to $g/\lambda=1+\mu h/\lambda$ and the projection formula. For $\lambda=0$ it is $(-\mu,Nh)_v$. Rational arguments use the projection formula directly. The code clears denominators by squares.

Independence of the probes is tested by enumerating their products and checking squares directly. For $g=x+yr$ with $y\ne0$ require square norm and test whether $2(x+\sqrt{Ng})$ or $2d(x+\sqrt{Ng})$ is square. Either sign works by the norm identity. At infinity test positivity in both factors. At finite places take the sign of smaller valuation of the sum. This valuation is at most $v(\sqrt{Ng})+v(2)$. A unit square root modulo an odd prime suffices there. At 2 a root modulo 32 agrees up to sign modulo 16, leaving three unit bits after possible loss of one. For rational $g$, test $g$ or $dg$ directly. The rows kill all local probes and have rank $t_v$ already on the global generators. Dimension then proves their common kernel is exactly the local image.

## Affine solve and checks

Rows run by place, with 0 denoting infinity, then by probe in the JSON list. All masks are hex with the first index in the low bit. For the matrix $M$, the right kernel is spanned in order by the torsion Kummer class, the preimage of $\alpha=-2807$, and the preimage of $\eta=-6571815$. Check their norms, the torsion representative and the explicit $\eta$ representative from MIXED. The identification by norm uses the injectivity in MIXED. For each generator express its localizations in the probe bases by the direct square test. Concatenate those coordinates. The three resulting masks annihilate every column and are independent, so they span the full left kernel.

| Extra prime | Size | Rank | Torsion mask on rows | Alpha | Eta |
|---:|---:|---:|---:|---:|---:|
| none | 24 | 21 | 2d74aa | 5a80c3 | 74ac31 |
| 25793 | 26 | 23 | 12d74aa | 35a80c3 | 174ac31 |
| 1780201 | 26 | 23 | 12d74aa | 25a80c3 | 74ac31 |
| 51721 | 26 | 23 | 2d74aa | 25a80c3 | 74ac31 |
| 17669 | 26 | 23 | 12d74aa | 5a80c3 | 374ac31 |

Encode $ma(P_v)$ by the same rows as a word $t$. All three mask parities must vanish for $Mc=t$. The last parity is the mixed pairing since $(Ng,Nu)_v\prod(g,u)_w=\prod(g,\bar u)_w$. The saved signs alone do not provide $t$. When soluble there are eight constants modulo squares, paired by the torsion generator to give four classes as in [NINTH](../NINTH.md). This does not imply positive rank.

## Reproduction

From the Fisher directory run

~~~sh
node recovery12/lift12.cjs
# After the recovery steps in README, with assertions enabled
export PYTHONPATH="$PWD/recovery12:$PWD"
python3 recovery12/lift_input12.py
~~~

The JavaScript module ran under V8. The Node command line and Python integration are pending replay. The audit exercised 20 synthetic soluble words per system, checked 6,320 individual local memberships of returned constants, compared direct membership against pairing rows on 3,792 additional examples and checked pairing symmetry. Among the single-bit words, respectively 20, 22, 22, 21 and 22 fail a parity. Five separate corruptions of a conic, probe, column, obstruction or kernel mask were rejected. These are solver tests only.

The standalone Node command also accepts a JSON file argument with numeric "extra" and object "values" keyed by every place in the system. Each value is a pair of decimal integer strings in the basis $1,r$ after clearing denominators by squares. Certify precision before calling. Output gives the target and the three obstruction bits, and if soluble four masks and constants for the normalized function. The Python interface is intended to check every stored branch, undo the multipliers and compare the two normalizations modulo torsion for each scale. It expects the specific residual primes above and must be adapted if recovery yields different ones.
