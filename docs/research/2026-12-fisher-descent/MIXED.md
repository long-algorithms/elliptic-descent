# Evaluating the ninth obstruction on the eighth covering

The [group calculation](NINTH.md) leaves a single sign to determine per row. Here we reduce it to a mixed Cassels–Tate pairing on $F$ and certify the complete second input over a quadratic field. The verification below does not evaluate the sign. That also requires an explicit function with the specified divisor on the eighth curve and a check of its vertical divisors.

## Why this mixed pairing suffices

Write $x_8\in\mathrm{Sel}_{16}(F)$ for the displayed class of the [locally soluble 16-covering](FOUR.md), above $\alpha$. It lifts to $x_9\in N_9$. Since the entire $\phi$-Selmer group $V_1$ consists of boundaries, the map $\mathrm{Sel}_2(F)\to U_1$ induced by $\phi$ identifies its source with $U_2$. Let $y_2$ be the unique preimage of $\eta$. In formulas for the pairing we suppress the maps to $\mathrm{Sha}$. By [Fisher, Theorem 3.1(i) and the odd case in the proof of Theorem 2.1](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.pdf),
$$
\Theta_9(\alpha,\eta)
 =\langle x_9,\eta\rangle_G
 =\langle x_9,\phi y_2\rangle_G
 =\langle\hat\phi x_9,y_2\rangle_F
 =\langle x_8,y_2\rangle_F .
$$
This uses only existence of $x_9$. Alternatively, for any $y_4\in\mathrm{Sel}_4(F)$ lifting $y_2$, the same value is $\langle 2x_8,y_4\rangle_F$. Such lifts exist by the reduction dimension at level four. These are additive values in $\frac12\mathbf Z/\mathbf Z$, identified with signs via $t\mapsto\exp(2\pi i t)$.

## Quadratic coordinates and witnesses

Use the $A,B$ of the first record in `lfour12_1.json` or `lfour16_1.json`. Write
$$
F:y^2=x(x^2+Ax+B),\quad A^2-4B=s^2d,\qquad
s>0,\quad K=\mathbf Q(r),\quad r^2=d,\quad \theta=(-A+sr)/2 .
$$
The ordered étale algebra is $\mathbf Q\times K$, with coordinates at $0,\theta$. Its norm-square subgroup modulo squares represents $H^1(\mathbf Q,F[2])$. For $x\ne0,\theta,\bar\theta$ the Kummer coordinates are $(x,x-\theta)$, and at $T=(0,0)$ they are $(B,-\theta)$. Projection to $U_1$ takes the first coordinate. These are the usual two-descent functions with divisors $2[T_i]-2[O]$.

For each row choose $u=t(X+Yr)$ and take $(\eta,u)$ to represent $y_2$. The equation $X^2-dY^2=\eta Z^2$ verifies $N u=\eta(tZ)^2$.

| Row | $d$ | $\eta$ | $X$ | $Y$ | $Z$ | $t$ |
|---|---:|---:|---:|---:|---:|---:|
| 12 | 828680528299 | −6571815 | −9519502 | 89 | 31385 | −86 |
| 16 | 288950584484881 | 26093989 | −1899955883 | 38 | −349785 | −296763841 |

Use $S$ from the corresponding first record. The checker verifies that it includes infinity, 2 and every prime dividing $BCt\eta d$, with $C=A^2-4B$, and that $\gcd(X,Y,Z)=1$. Away from $S$ the two coordinates are units modulo squares. Indeed if $p$ divides $Z$ and is inert, $X+Yr\equiv0\bmod p$ gives $p\mid X,Y$, a contradiction. At a split prime the same argument rules out divisibility in both components. Thus all the valuation of the norm occurs in one component and is even. The local Kummer condition follows at these odd primes of good reduction. For clarity, the quadratic algebra is unramified, so a unit modulo squares represents an unramified class. The Kummer image on $F$ is exactly the unramified subgroup. Reduction modulo $p$ identifies $F(\mathbf Q_p)/2$ with $F(\mathbf F_p)/2$ because 2 is invertible on the formal group. These Kummer images are unramified by étaleness, and their size $\#F[2](\mathbf F_p)$ equals the size of $F[2]/(\mathrm{Frob}-1)F[2]$.

At $v\in S$ the files [eta_12.json](eta_12.json) and [eta_16.json](eta_16.json) give $z=2x$ for local points, using `null` for the identity and key 0 for the real place. For $z\ne0$ the checker tests that both $2z\eta$ and $2z((z+A)^2-s^2d)=16y^2$ are nonzero local squares. For $z=0$ it tests $B\eta$. In either case it tests that $u(2(z+A)-2sr)=4u(x-\theta)$ is a square in $K\otimes\mathbf Q_v$. For the identity the two coordinates must already be squares.

Here is the local square test for $g=a+br$ of nonzero norm. If $b=0$, test $a$ or $da$ for a rational local square. Otherwise require $h^2=N g$ in the base field. Then
$$
(a+h+br)^2=2(a+h)g ,
$$
so the same scalar test applies to $2(a+h)$. At finite places the checker chooses an approximate root $h_0$ with $v(h_0^2-Ng)>2v(2h_0)$. It requires $v(h_0^2-Ng)-v(2h_0)> v(a+h_0)+2[v=2]$ to preserve the squareclass. At infinity both components must be positive.

## One function over the quadratic field

Let $C_8$ denote the 16-covering and $T_2=(\theta,0)$. Suppose $f\in K(C_8)^\times$ satisfies
$$
\operatorname{div} f=2D,\qquad [D]=T_2\in\operatorname{Pic}^0(C_8)=F .
$$
Take the three functions at the roots $0,\theta,\bar\theta$ to be $Nf,f,\bar f$, where $Nf=f\bar f$. The half-divisor of $Nf$ has class $T_2+\bar T_2=T$, and their product is $(Nf)^2$. Thus the hypotheses of [Fisher, Schaefer and Stoll, §4, equation (4.2) and Theorem 6.3](https://www.mathe2.uni-bayreuth.de/stoll/papers/yoga.pdf) hold. The choice of root matters. Reversing the identification of $T_2$ and $\bar T_2$ requires conjugating the quadratic Kummer coordinate too.

For each $v$ take $P_v\in C_8(\mathbf Q_v)$ away from the divisors. At split places use this same point in both components. Put $a_v=f(P_v)$ and $\delta=\bar u$. The local factor of the mixed pairing simplifies by the projection formula for quadratic Hilbert symbols,
$$
 (N a_v,\eta)_v\prod_{w\mid v}(a_v,u)_w
 =\prod_{w\mid v}(a_v,\eta u)_w
 =\prod_{w\mid v}(a_v,\delta)_w.
$$
The last equality uses $Nu=\eta(tZ)^2$. The relevant quadratic constants are
$$
\delta_{12}=818677172+7654r,\qquad
\delta_{16}=563838205569626603+11277025958r .
$$

For $a_v=\lambda+\mu\delta$ with $\lambda\mu\ne0$, the product over $w$ is
$$
  (\lambda,\eta)_v (N a_v,-\mu/\lambda)_v .
$$
Indeed $(1+\mu\delta/\lambda,-\mu\delta/\lambda)_w=1$ by the Steinberg relation. Apply the projection formula and remove the square $\lambda^2$ from the norm. If $\mu=0$ the answer is $(\lambda,\eta)_v$. If $\lambda=0$ it is $(-\mu,\eta)_v$ by $(\delta,\delta)_w=(\delta,-1)_w$.

For finite $p$, `symbol(i,A,B,p,precision=e)` in [eta_lift.py](eta_lift.py) accepts rational approximations $A,B$ to the coefficients of $a_v$ in the basis $1,r$, each with error of valuation at least $e$. The caller must prove those error bounds. It checks
$$
 e+\min(v_p(A),v_p(B))-v_p(A^2-dB^2)>2[p=2].
$$
Multiplying the error by $(A-Br)/(A^2-dB^2)$ then shows the true and approximate values have square ratio in every component by Hensel's lemma. With omitted precision the arguments must be exact.

## Identifying the half-divisor without a global choice of origin

Suppose evenness of $\operatorname{div} f$ has been proved, but the class of its half is unknown. On both rows $K$ splits at 3 and $B$ is a nonsquare in $\mathbf Q_3$. The last deck transformation $C_8\to C_8$ over $C_7$ changes the sign of the final square root. Since $C_8\to C_7$ is a $\phi$-covering, this is translation by $T$. Take $P\in C_8(\mathbf Q_3)$ such that neither $P$ nor $P+T$ is a zero or pole in either component. Then $f(P+T)/f(P)$ has one of the following four squareclasses in $K\otimes\mathbf Q_3$.

| Half-divisor class | Squareclass of ratio |
|---|---|
| $O$ | $1$ |
| $T$ | $B$ |
| $T_2$ | $-\theta=(A-sr)/2$ |
| $\bar T_2$ | $-\bar\theta=(A+sr)/2$ |

Indeed, use $P$ as local origin to identify the torsor with $F$. In each component a function with the specified half-divisor class is the corresponding one of $1,x,x-\theta,x-\bar\theta$ times a constant and a rational function squared. This follows by subtracting the corresponding degree-zero divisor representing the class. At $O$ the leading coefficient of each nonconstant standard function is 1 in the parameter $-x/y$. At $T$ the leading coefficient of $x$ in the parameter $y$ is $1/B$. Taking the ratio therefore gives the displayed classes even if the representative function has a zero or pole at one of these points. The first two classes have equal components and are distinct. The last two have distinct components since their norm is $B$, and they are interchanged by conjugation. This proves the test distinguishes all four possibilities.

The routine `orientation.identify(i, value, translated, precision=(e1,e2))` checks the local hypotheses and distinguishes the four classes from the two pairs of coefficients. Each exponent must be justified for both coefficients of its pair. Run `python orientation.py` for synthetic tests with square factors, scaling, finite precision and deliberate underprecision. These tests do not use an actual function on $C_8$.

## Where the evaluation is needed

Within $S$ the following components have nonsquare $\delta$. The symbol $+$ refers to the smaller root modulo an odd split prime, the root congruent to 1 modulo 4 at a split dyadic prime, or the positive real embedding. The other root is $-$. A prime without a subscript gives one quadratic field.

| Row | Components |
|---|---|
| 12 | $\infty_-,3_+,5_+,19_\pm,43,73_-,251,401_+,23059_\pm$ |
| 16 | $2_-,7_-,59_\pm,139_-,2069,442271_+$ |

Thus the real factor is the sign of $A-B\sqrt d$ on row 12, and always $+1$ on row 16. At split finite places the checker lifts the root to a precision beyond $v_p(N\delta)+2[p=2]$, enough for either integral component.

**Outside $S$ an extra condition on the function is essential.** The even valuations of $\delta$ suffice if the evaluations of $f$ have even valuations too. For example, on a proper smooth model over the local ring of $K_w$ with geometrically integral special fibre, the horizontal divisor is even by hypothesis. If the vertical coefficient is even as well, pulling the divisor back along a section avoiding its generic support gives an even order. The Hilbert symbol of two units at an odd prime is trivial. One must prove this support assertion for the actual function or include exceptional places in the evaluation. Scaling by a global constant in $K^\times$ changes individual factors but leaves the complete product unchanged by reciprocity.

Run `python eta_lift.py` to certify the inputs and list active components. Run `python test_eta.py` to compare the rational Hilbert reduction for 290 sample values at finite places with PARI's local `nfhilbert`. This check uses local symbols and prime decomposition only. No class group, analytic rank, parity or finiteness assumption enters the reduction.

