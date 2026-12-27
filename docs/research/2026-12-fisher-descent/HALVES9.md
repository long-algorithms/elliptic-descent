# From the quartic models to the missing functions

The aim is to construct a function on $Z=C_8$ with even divisor whose half-divisor represents one of the nonrational points of order two. This note specifies the remaining equations. The new calculations give six quartic models across the two twists, fixed parameters for four pencils and the first quartic-field half-divisor on entry 12. They do not yet give the required function.

## The three models on each twist

Write $\rho:X=C_6\to C=C_4$ and $\pi:Z\to X$. Both induce multiplication by two on Jacobians up to sign. Write $H,H_1,H_2$ for the three degree-four classes on $C$ from the [two rational systems](CHECK_SEVEN.md) and the [quadratic companion](CHECK_LAST.md). The differences from $H$ are $0,T,T_3$ in that order, with the last label now fixed by [the orientation test](ORIENT6.md). All three classes pull back to the same degree-16 class on $X$.

For models 0 and 1 the intermediate curve is $D=C_5$ and the source coordinates are $(x,y)$ or $(y,x)$ as in [the quartic audit](QUARTIC9.md). For model 2 use the different intermediate curve $D_2$ over $K=\mathbf Q(r)$, $r^2=d$. It corresponds to $H_2-H$. Its degree-eight system has coordinates $(y^{(2)},x)$ with
$$
 y^{(2)}_i=(A_i+wB_i)/v,\qquad y^{(2)}_i y^{(2)}_j=2T_{ij}(x)
$$
as in [CHECK_LAST.md](CHECK_LAST.md). To see the factorization, a ratio $y^{(2)}_i/x_j$ has square on $C$. Its half-divisor class is $H_2-H\ne0$. Every other such ratio belongs to the same quadratic function field by the product identities. On $D_2$ the four $x$ and the four $y^{(2)}$ are independent since the involution fixes the first tuple and negates the second. All products and assertions are on the normalizations.

The third matrices are over $L_2=K(\epsilon)$ with $\epsilon^2=q$ as in **theta7**. Concatenate the two files named **pair9_i_2_0.json** and **pair9_i_2_1.json** in that order for row $i$. The resulting ten columns are in the pair order of [QUARTIC9.md](QUARTIC9.md). Each entry is a list of four rational strings for $1,r,\epsilon,r\epsilon$. The first column is $2\mu(L+p)$ with the forms of **theta7**, using the block order above. The other nine columns are the remaining products in a basis of four sections of a half-hyperplane system.

[third9.py](third9.py) verifies the first column exactly and all 20 product relations in the quadratic Veronese ideal. It compares the even parts using $y^{(2)}_iy^{(2)}_j=2T_{ij}$ modulo the original two quadrics. It multiplies the mixed parts by $y^{(2)}_0$ and compares the resulting cubics there. The rank-eight witnesses $(p,r,\epsilon)$ are $(107,32,48)$ on 12 and $(103,30,32)$ on 16. All reductions are at primes with unit denominators. These checks use FLINT rational arithmetic. The exploratory generator using nested PARI fields reported allocator errors on exit after writing both third matrices. The verifier uses neither that generator nor its field implementation.

For each model the products span the entire degree-eight system. Hence they have no common zero, and factoring the map through the Veronese gives a line bundle $\mathcal B_j$ of degree four on the respective intermediate curve. Its four sections are independent, since three could span at most six products. Riemann–Roch makes the system complete and very ample. Its two quadratic equations are the kernel of the matrix. This also proves smoothness for model 2 without any number-field factorization. In models 0 and 1 explicit equations and the discriminant check are also supplied.

## The divisor calculation

Let $A_j$ on $X$ be the half-divisor of the corresponding section $D_0/w,D_1/w,F_2/w$ from the preceding stages. These sections use one common identification of the degree-16 bundle, so the differences of the divisors are defined by ratios. Multipliers by nonzero constants are immaterial here. In particular
$$
 2(A_2-A_0)=\operatorname{div}_X((U+rJ)/V),\qquad
 [A_2-A_0]=T_3 .
$$
The pullback of $\mathcal B_j$ to $X$ has class $[A_j]$. Indeed its distinguished linear form squares to $2\mu(L_j+R_j)$ on the intermediate curve. In model 2, $R_j=p$. On $X$ the product of this square with its conjugate over the ground field is a square by the norm identities in the preceding certificates. The two half-classes on $X$ therefore add to the class of the degree-16 bundle. Each doubles to this class, so they coincide. The half trace plus a chosen norm root gives a square of a sum or difference in the common class, giving the assertion.

Choose geometric degree-four classes $B_j$ on $X$ such that $2B_j=[A_j]$. They are **one further halving** beyond $\mathcal B_j$. All choices give the same degree-16 class $\pi^* B_j$ since $\pi^*$ kills two-torsion. It is Galois invariant over the ground field. It is represented by a divisor there, since $Z$ has points everywhere locally and the Brauer obstruction vanishes by the local-global theorem for the Brauer group. Such a divisor can be chosen effective by Riemann–Roch.

Concretely one needs functions $h_j$ on $Z$ and divisors $E_j$ with
$$
 [E_j]=\pi^* B_j,\qquad
 \operatorname{div}(h_j)=2E_j-\pi^* A_j.
$$
For $j=0,2$ these can be taken over $K$. Rational principal divisors descend by Hilbert 90. Then, with $z$ and $J$ on the original eighth model, set
$$
 g=z+\frac{rJ}{c_* k_8 V z},\qquad f_3=g\,h_2/h_0.
$$
Since $g^2=2(U+rJ)/(c_* k_8 V)$, we have $\operatorname{div}(f_3)=2(E_2-E_0)$. Its half-class is $\pi^*(B_2-B_0)=T_3$. Thus $\bar f_3$ is the function required in [MIXED.md](MIXED.md). The rational analogue with $j=1$ uses the square root of $D_1/D_0$ up to a constant on the seventh curve. All these statements concern divisor classes. For evaluation one must still find the $h_j$, check the half-classes, control vertical orders and evaluate the local factors. A square in the wrong half-class would invalidate the test.

## A concrete search over the first two models

For $j=0,1$ let $L=\mathbf Q(\sqrt{k})$ be as in [the audit](QUARTIC9.md). Write $\delta$ for the corresponding **d** in **dlfour** or **comp7**. Set $M=L(e)$ with $e^2=\delta$ and use a star for conjugation over $L$. Let $A,B$ be the symmetric matrices of the stored pencil. In [pencil9_12.json](pencil9_12.json) and [pencil9_16.json](pencil9_16.json) the four elements in **factor** are $b,c,D,z_0$ in $M$. The two coordinates of an element are its constant and $e$ coefficients in $L$. The checker verifies
$$
 \det(x A+B)=\det(A)(x^2+bx+c)(x^2+b^*x+c^*),\qquad D=b^2-4c .
$$
Write $b=b_0+e b_1$, $c=c_0+e c_1$. Use a bar for conjugation of $L/\mathbf Q$. For the stored **fixed** pair $y,g_0$ it checks
$$
 y=-\overline{c_1/b_1},\quad \delta g_0^2=y^2+\bar c_0+y\bar b_0,\quad
 Q=(y+eg_0)\bar A+\bar B,\quad \det Q=D z_0^2\ne0.
$$
Indeed the root pairs in the conjugate pencil satisfy $(x_1-y)(x_2-y)=\delta g_0^2$, so $y\pm eg_0$ are the fixed parameters for the involution interchanging the members of each pair.

An isotropic vector $v$ of $Q$ over $M$ would give a tangent plane $Qv$ on this smooth quadric. The intended use is to transfer its square to the first pencil and split a rank-two representative into two tangent factors. Neither the fixed-parameter identity nor the determinant test alone proves the required factorization.

For row 12, model zero, we also supply a nonzero scalar $\lambda$ in **eta** (unrelated to the Selmer label $\eta$) and three columns **spaceL**. Each column is $w_0+ew_1$ with the four coordinates of $w_0$ preceding those of $w_1$. For their matrix $W$, [pencil9.py](pencil9.py) verifies $H=\lambda W^t Q W$ equal to the nonsingular symmetric matrix **HL** over $L$. Thus an $M$-point on the ternary $H$ suffices.

One sufficient test over $L$ is isotropy of $H\oplus\langle\delta\det H\rangle$. For a solution with last coordinate zero this is immediate. Otherwise the first three coordinates, scaled by the last, give a vector of norm $-\delta\det H$. Its orthogonal complement has determinant $-1/\delta$ up to squares, so it is isotropic over $M$. This proves the reduction without assuming solubility of the new form. Failure on one restricted ternary would not prove failure on $Q$.


## Entry 12, model zero. A half-divisor over the quartic field

We solved the auxiliary quadric and the next norm equation over $M$ in this case. This gives a function for the $A_0$ calculation after scalar extension to $M$. It still needs to descend to the ground field on $Z$. No analogous tangent is supplied here for the other pencils.

The vector $v_0$ in **point** is a nonzero $M$-solution of $v_0^t Q v_0=0$. Thus $\gamma=Q v_0$ is the tangent plane. For **rank_two**, take the ten upper-triangular **matrix entries** in lexicographic order, with no factor of two. Denote the symmetric matrix by $R$. With $S$ from **pair9_12_0** the checker verifies
$$
 S\,\mathrm{flat}(R)=\overline S\,\mathrm{flat}(\gamma\gamma^t),
$$
where flattening doubles the off-diagonal entries. This compares products of sections on the intermediate double cover. The bar acts on $S$ over $L$, with no need to extend this involution to $M$.

Write $a=R_{00}$ and let $\ell$ be the first row. The verifier computes $Z_0$ such that
$$
 aR=\ell^t\ell-DZ_0^tZ_0,\qquad
 a\ne0,\qquad (Z_0)_0=0,\quad (Z_0)_1\ne0 .
$$
It takes a square root of $(R_{01}^2-aR_{11})/D$ in $M$, obtains the rest of $Z_0$ from the cross terms and checks every entry. The rank is two. The first two rows cut the same line as $\ell,Z_0$. At $(p,\sqrt{k},e)=(127,119,99)$ the two quadrics and these two linear forms generate the entire cubic piece, of dimension 20. Hence the line is disjoint from the original quartic over the algebraic closure. Here the original quartic in this pencil is the model of $D=C_5$. At this same embedding the scalar discriminant reduces to $125$, a nonsquare modulo 127. The two defining quadratic extensions have simple roots in the indicated reduction, so this proves nonsquareness over $M$ as well.

### The norm equation

All elements of $M$ are in the basis $1,e$ over $L$, except for **norm_solution**, **a_short** and **D_short**. Their second coordinate uses $e'=me$, where $m$ is **basis** and $(e')^2$ is **square**. In **norm_form** put
$$
 \nu=s_a(s_0,s_1,0,0)^t,\qquad
 a_1=\nu^t R\nu,\qquad D_1=s_D^2D.
$$
Here **direction** gives $s_0,s_1$ and the two arrays **a** and **D** give $(a_1,s_a)$ and $(D_1,s_D)$. These are temporary scalar names, independent of the earlier sections. The two columns of **norm_solution** are the constant and $e'$ coefficients, with rows $u,v$. The checker verifies
$$
 u^2-D_1v^2=a_1\ne0 .
$$
With $L'=\nu^t R$, $Z'=(\ell(\nu)Z_0-Z_0(\nu)\ell)/(a s_D)$, set
$$
 L_0=(u L'-D_1v Z')/a_1,\qquad
 Z_1=(u Z'-v L')/a_1 .
$$
The verifier checks $R=L_0^t L_0-D_1 Z_1^t Z_1$ coefficient by coefficient. The row space is unchanged.

### Which divisor this supplies

Write $\xi,\xi'$ for the coordinate systems with products given by $S,\overline S$. On $D$ their bundles $\mathcal B_0,\mathcal B'_0$ have the same double. On $X$ choose their relative sign by requiring
$$
 \lambda(\xi)\lambda'(\xi')=2C_0 v_X/w ,
$$
where $\lambda$ is the distinguished linear form in [QUARTIC9.md](QUARTIC9.md), $\lambda'$ its conjugate, $v_X$ is the sixth-stage coordinate and $C_0$ is the third entry of **beta_12**. The square of this relation holds by the norm identity in [CHECK_SEVEN.md](CHECK_SEVEN.md). Consequently their pullbacks are identified, and $(\lambda(\xi)+\lambda'(\xi'))^2=4D_0/w$ using the pre-content section. The common sign cancels from ratios. For explicit evaluation one can divide all sections by $\lambda(\xi)$ and use the stored quadratic products and this cross term.

The routine `pencil9.half_coefficients()` returns **m**, **A**, **B** in the ordered basis $(x,y)$ of the rational companion, with entries in the field basis $1,\sqrt{k},e,e\sqrt{k}$. They represent $m=\lambda(\xi)^2$, $A=\lambda(\xi)L_0(\xi)$, $B=\lambda'(\xi')\gamma(\xi')$. With $n=\text{cross}\,v_X/w$ the returned constant **cross** is $2C_0$. On the open chart the quotient below equals $(n A + m B)/(n(m+n))$.

On $D$ the disjoint factors $L_0(\xi)\pm\sqrt{D_1}Z_1(\xi)$ have product $\gamma(\xi')^2$. Each therefore has even zero divisor. Their two half-classes add to $\mathcal B'_0$, and each doubles to $\mathcal B_0$. They agree after pullback to $X$. Taking square roots as sections over the algebraic closure with product $\gamma(\xi')$ shows that $L_0(\xi)+\gamma(\xi')$ is half the square of their sum. Alternatively the product of the sum with the difference is $D_1 Z_1(\xi)^2$ and a common zero would force $L_0(\xi)=Z_1(\xi)=0$, excluded above. The numerator and denominator below are nonzero sections, since the involution of $X/D$ changes the relative sign and each summand is nonzero. Thus the function
$$
 h_{0,M}=\frac{L_0(\xi)+\gamma(\xi')}{\lambda(\xi)+\lambda'(\xi')}
 \in M(X)^\times
$$
has divisor $2B'_0-A_0$ with $2[B'_0]=[A_0]$. Its pullback to $Z$ has the required geometric class for the first half of the construction. The remaining task for this branch is to descend the resulting squareclass on $Z$ and control its support. For the mixed pairing one also needs the corresponding $A_2$ construction. The point $v_0$ is on a quadric in the pencil and gives no Mordell–Weil point.

### Replay and scope

Run the preceding [quartic checks](QUARTIC9.md), then

~~~sh
python3 third9.py 12 16
python3 pencil9.py
python3 test_pencil9.py
~~~

The exploratory searches used trace forms, rational isotropic subspaces, integral changes of basis and searches for suitable polars. Several exploratory cypari processes reported allocator errors on exit or failed while printing after writing a witness. The exact replay uses rational coefficient arithmetic in a separate implementation, checks the exported identities directly, and requires no assumptions about factors, primality tests or success of those search processes. No exploratory output is used to assert nonexistence.

