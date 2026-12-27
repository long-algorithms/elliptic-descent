# The degree-eight model and its point search

27 December 2026. The [twenty quadrics](octic.json) define a projective model of the specific [8-covering](cover8.json) constructed in the first audit. For this model we excluded every rational point with primitive integral coordinates satisfying

$$
 \max_{0\le i<8}|Y_i|\le 2\cdot10^{17}.
$$

The [seventh pairing](THETA7.md) independently excludes a global point on this lift. The search by itself covers one immersion of one lift and only the height range shown. The search does not establish an upper bound on the canonical height of a missing point.

## From the tangent orbit to eight sections

Use [the earlier notation](AUDIT.md). The old quartic is $C$ and the smooth 8-cover is $X$. Write $L=\mathbf Q(t)$, $t^2=224221206$, and $M=L(s)$, $s^2=\delta$. The four tangent sections are the conjugates of $l+sz$. Number them in pairs over $L$. Write $P=N_L(R+wl)$ and $v^2=P/c_6$ with $c_6=10230c$. The norm witness is

$$
 \beta=1674430678894159878792723677300947472503768194
       +86297335720578045581755366202937134460533t.
$$

Set $b=\beta/e$ with $e$ the positive second entry of [tspace.json](tspace.json). Then $C_b=\sqrt{N_L(b)c_6}$ is rational and positive. Over the geometric generic point choose

$$
 \xi_1^2=b(l+sz),\quad \xi_2^2=b(l-sz),\quad
 \xi_1\xi_2=bR/w
$$

and the conjugate equations for $\xi_3,\xi_4$, imposing

$$
 (\xi_1+\xi_2)(\xi_3+\xi_4)=2 C_b v/w.
$$

These prescriptions are compatible by $R^2=w^2(l^2-\delta z^2)$ and the equation for $v$. The choices over fixed $(x,w,v)$ differ by common sign. Under rescaling of $x$ all four square roots scale by a common square root. The eight projective coordinates

$$
 Y_j=\sum_{i=1}^4 \frac{u_j^{(i)}(x)}{\xi_i}
$$

therefore give a rational map over $\mathbf Q$. Here $u_j=U_j+sV_j$ is the linear form specified by column $j$ of the 16-by-8 matrix in tspace.json. For each successive coefficient use the basis $1,t,s,ts$. Superscripts indicate the four embeddings, and all quadratic coefficient lists in octic.json use nondecreasing index pairs in lexicographic order.

The search for $u_j$ starts with forms vanishing on the corresponding cone generator, as in the trace construction for 8-descent. [tracebasis.py](tracebasis.py) uses multiplication matrices, the coefficient ideal in the quartic field, a change of lattice using the Smith factors and a weighted real reduction over all four embeddings. The largest absolute coefficient among the 20 resulting quadrics is 12782022. Numerical weights choose a basis. The proof below checks the model in exact arithmetic and does not require optimal reduction or a minimality claim.

## Checking the embedding and the projection

[audit_octic.py](audit_octic.py) expands $Y_iY_j$ directly. Each product has three types of terms.

- The diagonal terms sum to $2\operatorname{Tr}_L(((U_iU_j+\delta V_iV_j)l-\delta(U_iV_j+U_jV_i)z)/(b(l^2-\delta z^2)))$.
- The terms within pairs give $2w\operatorname{Tr}_L((U_iU_j-\delta V_iV_j)/(bR))$.
- For the other terms use $N_i=U_iR$ and $M_i=U_i l-\delta V_i z$. The sum in the first pair for $Y_i$ is $2(N_i+wM_i)/(R(\xi_1+\xi_2))$. Multiply by its conjugate for $j$, add the conjugate term and reduce $w^2$ to $W=f/m$. The odd and even parts have common factor $4/(N_L(R)(\xi_1+\xi_2)(\xi_3+\xi_4))$.

Clearing denominators separately gives four rational coefficient blocks in degrees $5,4,6,5$ on $C$. The last two encode even and odd powers of $w$ before the common factor. Relations are checked in the quotient by the two defining equations. The four components are independent over the function field of $C$ after stripping their fixed factors, by the biquadratic basis $1,w,v,wv$. The block matrix has rank 16. All 20 independent rows of `quadrics` vanish on the products. The four rows of `map` give a single nonzero constant times the coordinates $x$ in the diagonal block, with all other blocks zero.

For completeness, the sections really do give a complete linear series. Over a generic $x$ the eight even sign changes of the four $\xi_i$ give the four points of $X$ up to simultaneous sign. Indeed the pair products determine $w$, then the product of the two sums determines $v$. If a linear relation held, summing it over these sign changes with the individual sign characters would force the relation on each individual $u_j^{(i)}(x)$ separately. Each resulting linear form vanishes on the nondegenerate quartic. The coefficient matrix has rank eight over $\mathbf Q$, hence also after scalar extension and change to the four embeddings.

The rational map from the smooth curve $X$ extends over every point. The 20 quadrics and the four projection forms times the eight variables span all 120 cubics modulo 359, hence over $\mathbf Q$. Consequently the projection does not have a base point on the image. Twice the degree of the linear series is the degree $4\cdot4=16$ of the pullback from $C$. The degree is eight and Riemann–Roch gives dimension eight. This complete series on a genus-one curve is very ample. Its image is an elliptic normal curve whose ideal is generated by quadrics. For the exclusion it would already suffice that all rational images satisfy the 20 equations. [recover_octic.py](recover_octic.py) verifies an integral candidate and composes the projection with the earlier map to the twist.

## Exhausting the finite residue classes

[points8.py](points8.py) checks modulo each search prime that the projection has no base points, and that both quartic equations after projection are in the degree-four ideal generated by the 20 quadrics. It enumerates projective points of $C$ by eliminating the last variable in each chart. The pure last-coordinate point is excluded by a unit coefficient. For each image point impose three additional quadratic equations expressing proportionality of the projection. The space of cubic evaluation vectors annihilating the resulting products by linear forms has dimension four in every fibre used here.

To see why the enumeration is exhaustive, write $K$ for the matrix whose columns span this last space. The vector of cubic monomials of any solution is $Kz$ for some $z\ne0$. The code finds four quadratic monomials and an index $j$ for which the four rows corresponding to these monomials times $Y_j$ give an invertible matrix $U$. Thus $Y_j\ne0$. Using the same monomials times $Y_i$ gives $U_i$ with $U^{-1}U_i z=(Y_i/Y_j)z$. A tested linear combination has squarefree characteristic polynomial, so the rational eigenlines include every rational solution. The code checks the resulting candidates on the original equations and projection.

| Prime | Projective points | Use |
|---|---:|---|
| 113 | 120 | Regression |
| 149 | 160 | Regression |
| 359 | 380 | Search |
| 401 | 420 | Search |
| 827 | 840 | Regression |

The counts agree with direct counts on the twist. At both search primes a second enumeration using the four split tangent factors gives exactly the same point lists. The tangent formulas alone can miss exceptional points at other primes.

## Two bounded-search proofs

Fix a residue point and a unit-coordinate chart. Six of the quadrics have an invertible Jacobian minor in six affine variables. For the seventh variable take a lift of its residue and add the parameter $t$. By the integral implicit-function theorem there is a unique power series branch for the six selected equations. Every lift satisfying all twenty equations lies on that branch. Taylor coefficients through order six suffice for $t\in p\mathbf Z_p$ modulo $p^7$.

[jets8.py](jets8.py) computes the constant term by Newton lifting and subsequent coefficients by linear solves. Write these row vectors as $v_i$. Every integral representative, including an arbitrary unit multiple in the chosen chart, belongs to the lattice spanned by $p^iv_i$ for $0\le i\le6$ and $p^7\mathbf Z^8$. The index is checked to be $p^{28}$ for every residue point. Combine two triangular row bases $A,B$ for coprime moduli by taking row $i$ congruent to $B_{ii}A_i$ at the first prime power and $A_{ii}B_i$ at the other. The diagonal entry is $A_{ii}B_{ii}$. Containment and determinant prove equality with the intersection.

For an LLL-reduced row basis $V$, an integer coefficient of $yV^{-1}$ is bounded by the height times the absolute column sum of $V^{-1}$. A bound strictly below one forces the coefficient to vanish. [search8.py](search8.py) also tests whether the restricted quadrics span all quadrics on the remaining subspace, using a full-rank test modulo 1000003. This suffices over the rationals. The code can enumerate remaining coefficient boxes if necessary.

[dual8.py](dual8.py) instead lifts at seven parameter values by digit-by-digit corrections. The seven values at $0,p,\ldots,6p$ span the same truncated local lattice because the Vandermonde matrix on $0,\ldots,6$ is invertible modulo the chosen primes. This calculation checks all twenty equations on each sample. It computes scaled dual lattices, intersects them, and excludes bounded points by short linear functionals. A row of the dual scaled by $M=(359\cdot401)^7$ with $\ell^1$ norm strictly below $M/H$ annihilates every vector of sup norm at most $H$. Remaining one- or two-dimensional spaces are eliminated by the restricted quadrics. The modular nullspace test is valid because the full row lattice has determinant $M^4$, a unit modulo 1000003.

| Surviving linear dimension before the quadratic test | Primal calculation | Dual calculation |
|---|---:|---:|
| 0 | 159029 | 159146 |
| 1 | 570 | 453 |
| 2 | 1 | 1 |
| Total | 159600 | 159600 |
| Nonzero points in the box | 0 | 0 |

The counts by dimension can change with the chosen basis. Both runs exhaust $380\cdot420$ pairs. They share the curve data, the finite-field enumeration as a cross-check, FLINT and the CRT principle. They use different local lifting procedures and different certificates for the linear elimination. [check_octic.py](check_octic.py) plants $(1,2,4,8,16,32,64,128)$ on a rational normal curve, recovers it at height 128 and excludes it at 127. It also rejects four damaged inputs. These are separate computational checks by the same research assistant. No external referee or second machine is claimed.

An exploratory PARI implementation aborted during cleanup after a large number-field matrix calculation. The committed generator instead obtains the product matrix by polynomial arithmetic in FLINT. It reproduces the same saved model exactly. The bounded search and the certificate check do not depend on the aborted process.

## Attribution and priority

The construction follows the tangent and trace approach in [Fisher’s 2007 workshop notes on 8-descent](https://mathe2.uni-bayreuth.de/stoll/workshop2007/fisher.pdf), and the isogeny and companion formalism of [Fisher, Higher descents on an elliptic curve with a rational 2-torsion point](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.pdf). The [Magma handbook](https://www.math.uzh.ch/sepp/magma-2.26.5-dm/html/text1513.htm) credits Fisher and Stamminger for earlier 8-descent implementations. See also [Fisher and Sills](https://arxiv.org/abs/1103.4944) for local tests and point searches. The local lattice idea is in the tradition of the $p$-adic determinant method. We make no priority claim for that strategy, 8-descent, or the isogeny filtration.

The renewed check on 27 December 2026 covered the twist parameter, the named record holders, the [Zagreb table](https://web.math.pmf.unizg.hr/~duje/tors/torsquad.html), and higher descent literature and software. We did not locate an earlier public solution of this specific twist in the sources checked. This does not establish priority. Our contribution here is the explicit model, the bounded search and the [seventh-step certificate](SEVENTH.md) for this example.
