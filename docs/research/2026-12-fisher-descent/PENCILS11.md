# Four half-hyperplane systems for the eleventh pairing

On [each of the two twists](ELEVEN.md) consider the marked tower
$$
 Y=C_{10}\xrightarrow{\sigma} Z=C_8\xrightarrow{\pi} X=C_6 .
$$
The curves are respectively 32-, 16- and 8-coverings. Both arrows induce multiplication by two on Jacobians up to sign. We construct **four new embeddings of the two curves $X$**, two per row. These are auxiliary models for computing $\langle x_{10},y_2\rangle$. Neither eleventh sign has been determined.

## Why take another half?

Use the notation of [the ninth-pairing construction](HALVES9.md). For $j=0,2$ the classes on $X$ have $2B_j=[A_j]$ of degree eight and $[A_2-A_0]=T_3$, a nonrational two-torsion point. On $Z$ put $[E_j]=\pi^*B_j$, of degree sixteen. A ninth-stage function $a$ has divisor $2(E_2-E_0)$, adjusting representatives by principal divisors as needed. Over the algebraic closure choose degree-two classes $D_j$ on $X$ with $2D_j=B_j$. The desired degree-32 classes on $Y$ are
$$
 [F_j]=\sigma^*\pi^*D_j,\qquad
 2[F_j]=\sigma^*[E_j],\qquad [F_2-F_0]=T_3.
$$
Indeed the composite acts by $\pm4$ on differences. Changing a half of $[E_j]$ on $Z$ does not change its pullback, since $\sigma^*$ kills two-torsion. Thus the classes descend to the field of $E_j$, and local solubility of $Y$ removes the Brauer obstruction there. A singular quadric of the degree-four embedding by $B_j$ gives a geometric half $D_j$ by its ruling. This motivates the new pencils.

To finish by this route one still needs a function $b$ on $Y$ with $b^2=c\,\sigma^*a$ for a nonzero constant $c$, and functions with $\operatorname{div}(h_j)=2F_j-\sigma^* E_j$. Then $b h_2/h_0$ has divisor $2(F_2-F_0)$. This is a divisor calculation, with no claim that we have computed these functions or their normalization. Local evaluation, orientation and the vertical orders away from the obvious bad primes all matter, as in [the earlier mixed pairing](MIXED.md).

## Computing the embedding on $X$

Work over the field $M$ already used for the normalized tangent. For model zero it is $L(e)$ with $L=\mathbf Q(\sqrt{k})$ and $e^2$ the element named **d** in **dlfour**. For model two use $L=\mathbf Q(r,\epsilon)$, $M=L(e)$ with $r^2=d,\ \epsilon^2=q,\ e^2=\delta$ as in **theta7**. In either case star denotes $e\mapsto-e$ fixing $L$. Conjugation of the two coordinate blocks below is a different operation, on the lower field.

In the system $[A_j]$ on $X$ write $x,y$ for the two blocks of four coordinates over the intermediate double quotient. The involution fixes the first block and negates the second up to common scaling. The ten products in each block are given by the two conjugate tables $U,V$ of [the previous stage](HALVES9.md). Each table uses the same eight coordinates on the quotient. The two blocks are independent by the eigenspace decomposition and the rank of their product tables.

Use the earlier normalized linear forms $A,S$ on $x$ and $B$ on $y$. They satisfy
$$
 (A+B)(A-B)=\kappa S^2,\qquad \kappa\ne0.
$$
The earlier disjointness checks exclude $A=S=0$. Here $A+B$ cuts out twice the effective divisor of class $B_j$. For model two the inputs are the rows $b,t\gamma,s$ and scalar $1/c$ of [the normalization](HALF2_16.md). For model zero use the corresponding normalized tangent identity in [pencil9.py](pencil9.py) and [check_norm16.py](check_norm16.py).

Find triples of linear forms $(a,b,c)$ on $x,y,x$ respectively by solving
$$
 A a-B b=S c.
$$
The twelve columns have rank eight in each case. Every $\ell=a+b$ vanishes on the required half since $A\ell=S c+(A+B)b$, with $A$ a unit there and half the vanishing order given by $S$. The map from triples is injective by independence of the two blocks and $S\ne0$. After the common divisor is removed this gives four independent sections of $[A_j]-B_j=B_j$. Riemann–Roch makes this the complete, very ample system.

Given another triple $(r,s,u)$, solve for linear forms $P,Q$ on the respective blocks by
$$
 A P=bs+cu/\kappa,\qquad B Q=ar-cu/\kappa .
$$
Then $(A+B)(P+Q)=(a+b)(r+s)$. The even parts agree by addition. For the odd parts multiply through by $AB$ and use $(Aa-Bb)(Ar-Bs)=S^2cu$. Both systems are solved on their exact images. The resulting ten product columns have rank eight. Their two relations generate the quadrics of the embedded genus-one normal quartic. The product order throughout is lexicographic on $0\le i\le j<4$ with off-diagonal terms counted once.

[quartic11.py](quartic11.py) performs this calculation. [compact11.py](compact11.py) uses one rational polynomial per field element, changing to the power basis of $e$ or $\epsilon+e$ by an invertible rational matrix. Division uses successive quadratic norms. The sign change at each stage only acts on the subfield reached at that stage.

## Reduction and independent checks

[short11.py](short11.py) expands all field multiples of the section rows in the rational tower basis to give a matrix $T$. If $dT$ is integral and $H$ is the square row Hermite basis of $(dT)^t$, a coefficient row $w$ satisfies $wT$ integral exactly when $Hw^t$ belongs to $d\mathbf Z^n$. Thus $d H^{-t}T$ spans the saturated lattice. Reduce by LLL, choose four rows independent over $M$ and repeat on the two equations after changing coordinates. With section change $W$ and equation change $S_0$, the final test substitutes $W$ in both reduced forms and checks the result is $S_0$ times the original pair.

[verify_short11.py](verify_short11.py) bypasses this reduction and the new product computation. It checks independence and membership in the half system using the original tower arithmetic. After substitution the even parts vanish in the eight-dimensional space. The mixed parts multiplied by $x_0 y_0$ become quartics in $x$ by expressing $y_0 y_i$ in the first product table. They lie in the rank-19 degree-four piece generated by the two old quadrics. Cancellation holds on the integral curve. These checks require only **basis11** and earlier data.

[audit11.py](audit11.py) independently specializes the unreduced equations, enumerates every projective point, tests smoothness there, recovers the eight coordinates from the ten products, checks both lower product blocks together and checks the four new section values up to the prescribed product scale. The counts equal a separate direct count on the Weierstrass twist. This tests specializations and does not prove the global pairing.

| Row | Model | Raw equation bits | Prime and point count |
|---:|---:|---:|---|
| 12 | 0 | 10,510 | 97 → 100, 127 → 126, 137 → 140 |
| 12 | 2 | 181,625 | 67 → 60, 107 → 120, 151 → 140 |
| 16 | 0 | 26,806 | 31 → 24, 41 → 40, 67 → 56 |
| 16 | 2 | 102,180 | 41 → 40, 103 → 100, 149 → 160 |

Bit counts are maxima over the absolute numerators and denominators in the rational tower basis. Total points checked across the twelve reductions are 1,106.

## Fixed quadrics for model zero

In the [first](basis11_12_0.json) and [second](basis11_16_0.json) compact certificates the largest equation coefficients have 293 and 180 bits. The change of basis does not depend on any guess about a point. [fixed11.py](fixed11.py) writes
$$
 a^{-1}\det(xH+J)=x^4+b x^3+c x^2+d'x+e'
 =(x^2+r x+s)^2-D(x+h)^2,\qquad a=\det H.
$$
Here $H,J$ are the symmetric matrices of the stored pair. The script compares the monic binary quartic invariants with the Weierstrass invariants by $I=t^2 c_4,\ J_{\rm bin}=2t^3 c_6$ and checks $at$ is a square. For the twist $y^2=x(x^2+A_Fx+B_F)$ use
$$
 r=b/2,\qquad s=(c-4A_Ft)/6,\qquad
 D=r^2+2s-c,\qquad h=(rs-d'/2)/D .
$$
All coefficients are checked exactly. Put $v=h^2-rh+s$. The involution $x\mapsto v/(x+h)-h$ swaps the roots within each quadratic factor, since their translates by $h$ have product $v$.

Let $D_0$ be the discriminant stored in the previous **pencil9** factor and $N=M(z)$ with $z^2=D_0$. We find $u,g\in M$ with $u^2D_0=D$ and $g^2D_0=v^*$. Thus $\lambda=-h^*+gz$ is fixed for the conjugate involution. The sign of $g$ is chosen to verify, for $R\in N^\times$,
$$
 Q=\lambda H^*+J^*,\qquad
 \det Q=R^2\big((r+uz)^2-4(s+uhz)\big)\ne0 .
$$
We compare the determinant directly as well as through the quartic. The **small_fac11** output lists $a,b,c,d',e',t,r,s,D,h,v$. The **small_fx11** output lists $u,g,R_0,R_1$ with $R=R_0+zR_1$. These choices of square root have no bearing on the Cassels–Tate sign.

## Point search on these quadrics

[trace11.py](trace11.py) writes the eight coefficient equations of the quadric over the rationals. The coordinates are four blocks of eight, using the preceding tower basis in $N$ in each block. Saturation and LLL give an invertible change of equations $L$ and integral coefficients. Let $A_i$ be the symmetric matrices for twice these equations.

[shrink11.py](shrink11.py) changes the variable lattice simultaneously for all eight forms. Here is the step for any modulus $m>1$. Let $U$ be a row basis of the vectors annihilated modulo $m$ by all $A_i$. Form $B_i=U A_i U^t/m$ and repeat the kernel construction on these matrices to obtain $V$. Then $H=VU$ gives an integral system $H A_i H^t/m^2$. The new variable lattice contains the old one because $m\mathbf Z^n$ lies in the row span of $H$. Indeed $m e_j=wU$ with $w$ integral and $wB_i=e_j A_i U^t$ vanishes modulo $m$. Its index of enlargement is $m^n/|\det H|$. Each strict enlargement divides the absolute determinants by the square of that index. For small primes the code uses modular linear algebra. For composite moduli the kernel lattice is obtained by dualizing the row Hermite basis of the stacked matrices with $mI$ appended. This needs no assumption of primality. Smith invariant quotients and common determinant factors supply trial moduli, split by gcd and exact square tests. No maximality claim is made.

The code also tries a unimodular change from the Gram matrix $\sum_i A_i^2$ of the current system, accepting it only if the sum of squared entries decreases. The final **bal11** file gives a rational invertible row change $X$ and eight integer matrices $G_i=X A_i X^t$ in row-major order. A rational row $w$ satisfying $wG_iw^t=0$ for all $i$ gives the four coordinates of a zero of $Q$ by grouping $wX$ into octets. [check_trace11.py](check_trace11.py) reverses the equation change and compares all 528 polarizations with direct octic arithmetic for each row.

| Row | First absolute determinant bits before → after | Largest final matrix entry bits |
|---:|---:|---:|
| 12 | 18,717 → 2,741 | 99 |
| 16 | 12,438 → 1,833 | 74 |

These are exact equivalent systems. No nonzero solution has yet been extracted. Even an isotropic vector gives only an input to the tangent transfer and subsequent norm and field descent steps. The larger model-two lattice reductions are still experimental. The model-two evidence here covers construction and finite checks. No BSD or GRH assumption is used for these calculations.

## Replay

Use the research directory, Python 3.12 with assertions enabled, python-flint 0.9.0, SymPy and the dependencies from [the earlier stages](README.md). Use a fresh working copy. With the tracked certificates the first two compact models need only the following commands.

~~~sh
for i in 12 16; do
    python verify_short11.py "$i" 0
    python fixed11.py "$i" 0
    python trace11.py "$i"
    python shrink11.py "$i"
    python check_trace11.py "$i"
done
~~~

For full construction first regenerate the large model-two inputs from the earlier stages. The two transfer scripts use cypari2. If those inputs already exist, check their hashes before rebuilding.

~~~sh
python third_pencil.py
python short_comp.py
python transfer12.py
python transfer_comp16.py
python check_transfer12.py
python check_comp_transfer16.py
for i in 12 16; do
    for j in 0 2; do
        python quartic11.py "$i" "$j"
        python audit11.py "$i" "$j"
    done
    python short11.py "$i" 0
done
~~~

The large generated JSON files are omitted. The [hash list](pencils11.sha256) includes the six prerequisite files and four raw outputs. LLL can return different bases on other builds. To test an alternate reduction, use a separate working copy and move its two tracked **basis11** files aside before generation. Then test the new basis directly. The raw construction precedes LLL.
