# Auxiliary point and tangent transfer on Fisher 12

We have an explicit [isotropic vector](point11_12.json) for the first fixed quadric of [entry 12](PENCILS11.md). Its tangent square transfers to a form of rank two, with the desired discriminant class and no base point on the source quartic. For entry 16 we have a certified everywhere soluble ternary section of its first fixed quadric. This work is on the model-zero branch. Neither a point of infinite order on either twist nor an eleventh pairing value follows yet.

## Exact certificates

The notation $L\subset M\subset N=M(z)$ and $Q=\lambda H^*+J^*$ is from [the four embeddings](PENCILS11.md). In the point file the four entries are each eight rational strings in the basis
$$
 1,\sqrt k,e,\sqrt k e,z,\sqrt k z,ez,\sqrt k ez.
$$
The rows of the certificate are wrapped in a one-element array. [audit_point11.py](audit_point11.py) uses block multiplication matrices over the rationals to verify $v^t Q v=0$, $\gamma=Qv\ne0$ and invertibility of the 32-dimensional matrix of $Q$. It rejects increasing any one of the 32 rational coefficients by one. The point is independent of any assumptions about ranks or L-functions. The direct check needs only the small fixed-parameter outputs and the point.

| Row | First quadric | Ternary section | Stacked row lattice index | Dyadic precision used |
|---:|---|---|---:|---:|
| 12 | Explicit point | [Plane](plane11_12.json) | 16 | $2^7$ |
| 16 | Point still needed | [Plane](plane11_16.json) | 256 | $2^3$ |

## Proof of solubility of both sections

After [the exact polarization check](check_trace11.py), the eight rational quadratic forms encode one form over $N$. In each plane file the rectangular matrix **X** restricts the variables to a rational subspace of dimension 24, and **L** recombines the equations invertibly. Write $\Lambda$ for the lattice on the restricted variables and $I$ for the lattice of values with integral coordinates in the new output basis. Let $B$ be the resulting $N$-valued bilinear form and $G_j$ its eight integral symmetric matrices. The common rational factor two from polarization has no effect on the zero set.

[local11.py](local11.py) checks that the two lattices are stable under the supplied order of $N$, with bases in [ob11_12](ob11_12.json) and [ob11_16](ob11_16.json). In particular the 24-dimensional rational source spans a three-dimensional space over $N$. The two tower extensions after $\mathbf Q(\sqrt k)$ are genuine by nonsquare reductions, using the norm to the quadratic subfield for the last extension. The primes used in the two tests are 17 and 23 on row 12, 31 and 41 on row 16.

Here are details of the maximal-order check at odd primes. Only $p^2$ dividing the trace discriminant can contribute to the index. For each such odd $p$ the preimage $J$ of the nilradical modulo $p$ is computed using the kernel of the $p^3$ power map. This works since the residue algebra has dimension eight. The action of the order modulo $p$ on $J/pJ$ is faithful by a rank-eight test. Hence no $x$ in the order outside $p$ times the order can satisfy $xJ\subset pJ$. If a strictly larger local integral order existed, its quotient by this order would have a nonzero class $y$ killed by $J$, by taking a simple submodule. Then $py$ is in the order but outside $p$ times it. For $j\in J$, $yj$ is in the order and is nilpotent modulo $p$ there. Indeed $j$ is in the radical at every prime above $p$, and contraction from an integral extension preserves this condition. Thus $pyJ\subset pJ$, a contradiction.

At odd primes the lattice map
$$
 \Lambda\longrightarrow\operatorname{Hom}_{\mathcal O_N}(\Lambda,I),
 \qquad x\longmapsto B(x,-)
$$
is an isomorphism locally. To see this, the stacked row lattice of the eight $G_j$ has index a power of two. Hence reduction modulo any odd rational prime gives injectivity even into the larger module of rational-prime linear maps. Locally the source and the module of order-linear maps have equal rank, since $I$ is locally free of rank one. After trivializing $I$ at each place, the ternary form is unimodular. A nonsingular ternary quadratic form over a finite field of odd order has a nonzero zero, which lifts by smoothness.

At 2 the supplied vectors ([12](hens11_12.json), [16](hens11_16.json)) annihilate all eight forms modulo $2^{2h+1}$ for $h=3,1$ respectively. The Jacobian image contains $2^h\mathbf Z_2^8$ by Hermite reduction. Newton lifting preserves full row rank and gives a simultaneous zero. It is nonzero in every factor of $N\otimes\mathbf Q_2$ since a zero component would force rank loss. Entry 12 has no real place. On entry 16 all four real restrictions have both signs, checked by exact diagonalization and signs in the quadratic tower. Hasse–Minkowski now proves solubility of each ternary section.

## Discovery

[reduction11.py](reduction11.py) recovers field multiplication from ratios of the rational matrices, extends the variable lattice by integral multipliers and reduces it at individual prime ideals. A common radical need not be small over the rational residue field. Separating its components over individual residue fields lets us enlarge along an isotropic line or interchange the two rank-two blocks when that is necessary. The result is checked independently of these search choices.

[section_search11.py](section_search11.py) works in the dual lattice. A dual vector cuts out an octic hyperplane by annihilation of its entire order orbit. We screened for a relative value norm with a single large odd prime after removing powers of two. The selected primes have 504 and 522 bits. Restriction followed by a lattice change using one of the two lines of the binary reduction at that prime leaves only powers of two in the index. Trial primality and local filters in this search are unnecessary for the final certificate.

[wedge11.py](wedge11.py) performs a second normalization. Pair the 24 rational lattice generators with an octic basis given by the first three rows. Write $H_0$ for the ternary Gram matrix in this basis, after rescaling the value lattice to an integral ideal. Form all pairwise cross products of the three pairing coordinates and multiply their span by the inverse value ideal. In three dimensions the induced pairing on the exterior square of the dual has matrix
$$
 \operatorname{adj}(H_0^{-1})=H_0/\det H_0.
$$
The program checks integrality of its values on this lattice and obtains eight rational equations in 24 variables. The normalization is for computation. Every zero used here is checked by substitution.

For entry 12 we split successive rational forms, closing subspaces under the intermediate field actions and using reflections to change restrictions when a determinant or a local test failed. For example, one six-dimensional form had rational obstructions at 2 and 421. The eventual choice uses parameter $115$ in a family of reflections over $\mathbf Q(\sqrt{-42697082055})$. The [stored three-row restriction](overQ11_0.json) annihilates the seven nonconstant components. The remaining rational ternary $C$ is nonsingular. The replay starts from this successful restriction and does not repeat the search for it.

[recover11.py](recover11.py) solves
$$
 x^t\operatorname{adj}(C)x+k t^2=0,\qquad k=-42697082055.
$$
If $t\ne0$, the binary restriction to $\ker x^t$ has determinant $-k$ times a square and splits over $\mathbf Q(\sqrt k)$. If $t=0$, use $\operatorname{adj}(C)x$. Multiplication by $\sqrt k$ on the full 24-space gives the rational coordinates of the resulting octic zero. The three-row restriction is checked before use and all eight equations are tested after lifting. [point11.py](point11.py) reduces the point projectively to at most 1,762 bits per coordinate component. PARI factor hints are for discovery only.

## Transferred square

Let $U_{ij}$ be the ten product columns of the first small quartic system, obtained by the symmetric square of the stored change of basis from [the raw product table](quartic11.py). The second table is $U_{ij}^*$, where star negates $e$ in $M/L$. In the common eight-coordinate basis [lift11.py](lift11.py) finds a symmetric matrix $R$ over $N$ satisfying
$$
 \sum_{i,j}R_{ij}U_{ij}=\sum_{i,j}\gamma_i\gamma_j U_{ij}^* .
$$
The eight linear equations leave two parameters. Linearizing the ten third minors in their nonconstant monomials recovers the parameters at the eight embeddings above 647. Reconstruction used $647^{2048}$. [checklift11.py](checklift11.py) verifies all eight identities in characteristic zero on the unreduced product table, using instead the congruence on the two coefficient matrices. It also verifies the Schur complement is zero with a nonsingular leading block. For $a=R_{00}, b=R_{01}, c=R_{11}$, the squareclass of $b^2-ac$ agrees with that of the discriminant $(r+uz)^2-4(s+uhz)$ in the fixed-parameter check. The projective kernel line misses the quartic by a nonzero binary resultant modulo 647. The generated file is in lexicographic upper triangle order, counting each off-diagonal entry once.

## Correction to the tangent normalization

The unscaled conic proposed in the first version is **insoluble**. The rank and product checks above are unchanged. The two product tables use different denominators, so a scalar must be restored before solving for a norm.

Let $P=A+B$ and $J_0=\lambda(\xi)+\lambda'(\xi')$ as in [the earlier half-section](HALVES9.md), so $h_{0,M}=P/J_0$. Star acts on coefficients in $M/L$ and fixes the two original coordinate blocks and $J_0$. The sign between the blocks is fixed by the cross product there. No extension of star to an automorphism of $N$ is used. For the four sections $\ell_i$ after the change of basis, the tables represent $\ell_i\ell_j/P$ and $\ell_i^*\ell_j^*/P^*$. Therefore on $X$
$$
 R(\ell)=\frac{P}{P^*}\left(\sum_i\gamma_i\ell_i^*\right)^2.
$$

Use $\eta$ from the **multiplier** field in [star_12.json](star_12.json), and set $\kappa=\eta\eta^*\in L^\times$. This is unrelated to the Selmer argument. The [scalar and polynomial checks](star_check.py) and the formulas in [trace12.py](trace12.py) give
$$
 \kappa\frac{P P^*}{J_0^2}=B'^2 u^2,\qquad
 u^2=\frac{D_1}{s_7 D_0},\qquad s_7=-638958524646.
$$
Here $B'$ is the variable called **B** in the return of **half**, and $D_0,D_1$ are the content-normalized sections there, independent of the pencil discriminant notation. Indeed the two quantities $U,V$ of [the seventh check](check_seven.py) are $vD_1,vD_0$. Thus $u$ is defined on the chosen seventh cover. In particular
$$
 \kappa P/P^*=\left(\frac{\kappa P}{J_0 B' u}\right)^2.
$$
This identity holds on the cover, without asserting the ratio is a square on $X$.

The corrected conic over $N$ is
$$
 \boxed{\kappa(a x^2+2bxy+c y^2)=t^2.}
$$
It has a point by Hasse–Minkowski. At each completion of $N$ take a point on the seventh cover, using its local solubility over the underlying rational completion. Smoothness lets us avoid the finite exceptional loci, including the zero divisor of the nonzero tangent section. The above identities represent a nonzero square by $\kappa R$. To pass to two variables, project along the radical onto the first two coordinates using the inverse leading block. This preserves the value since the Schur complement vanishes. Finally a smooth conic with a point over the infinite field $N$ has points away from $t=0$. [An explicit point and the resulting half-function](HALFNORM11.md) are now available.

### Local falsification of the old equation

[scale11.py](scale11.py) lifts the four simple degree-one embeddings at $p=442499$ to precision $p^{12}$, clearing rational denominators before extracting unit parts. Write $d=b^2-ac$. Completing the square gives the local test $(a,d)$ for the old equation and $(\kappa a,d)$ for the corrected one. All four have $\sqrt k=367696\bmod p$ and $v_p(\kappa)=1$.

| $e$ mod $p$ | $z$ mod $p$ | $v_p(a)$ | $v_p(d)$ | Old | Corrected |
|---:|---:|---:|---:|---:|---:|
| 23738 | 56016 | 1 | 2 | +1 | +1 |
| 23738 | 386483 | 1 | 2 | −1 | +1 |
| 418761 | 202070 | −1 | −2 | +1 | +1 |
| 418761 | 240429 | −1 | −2 | −1 | +1 |

### Small equations for point recovery

[scaled_conic11.py](scaled_conic11.py) projects the four standard vectors along the radical and takes the lattice spanned by their order multiples in $N^2$. Use the order itself for the third variable. After changing the value basis, simultaneous lattice enlargements as in [the pencil computation](PENCILS11.md) reduce the maximum entry size from 3,619 to 91 bits on this run. The result is eight symmetric integral matrices of size 24. No prime factorization of the large composite moduli is required.

[audit_conic11.py](audit_conic11.py) independently uses $\kappa=c_{\rm star}j/\operatorname{contents}()$ and the uncompressed field tower. It checks all eight congruences of matrices over the rationals and both changes of basis for invertibility. For a rational row vector $w$ annihilating the reduced forms, the three consecutive eight-coordinate blocks of $wT$ give $(x,y,t)$ in the original tower. The matrix $T$ is called **T** in that verifier.

The other branch, field descent, class checks and local evaluations are still required. The auxiliary point cannot be counted as a point on the elliptic twist.

## Reproduction

Use the pinned working directory and dependencies of [the pencil calculation](PENCILS11.md) with assertions enabled. For the point alone run the following commands.

~~~sh
python fixed11.py 12 0
python audit_point11.py
~~~

For both section checks first follow the compact replay in PENCILS11 through **check_trace11.py**. Then use the following commands.

~~~sh
python local11.py 12
python local11.py 16
python wedge11.py 12
python recover11.py
python quartic11.py 12 0
python short11.py 12 0
python lift11.py
python checklift11.py
python check_seven.py 12
python star_check.py
python scale11.py
python scaled_conic11.py
python audit_conic11.py
sha256sum rank11_12.json scred11.json
~~~

The hash of **scred11.json** was **755da51a5b57d93dfa7538b2053ab4baa4b893b6624cbf95caf1c0d82a4ecc0a**. The hash of **rank11_12.json** was **2e4fb03f5703a43b802f2102e04fffdbbd3003e70f424dd45fbe1dbdc0128dcd**. In the tested environment recovery reproduced the stored point and the rank-two transfer byte for byte in a separate directory. The optional discovery commands are **python reduction11.py 12** then **python section_search11.py 12**, and similarly for 16. PARI and lattice basis choices can differ across versions. Use a separate working directory for alternate outputs. For reproducibility, the point check and local section checks do not require cypari2.
