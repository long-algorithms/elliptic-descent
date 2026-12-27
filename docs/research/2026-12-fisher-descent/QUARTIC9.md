# The first two quartic models used in the ninth pairing

Run `python quartic9.py 12 16` with the numbered certificates for the earlier stages in the same directory. The script reads `pair9_i_j.json` for each row $i$ and $j=0,1$. It uses exact rational arithmetic in FLINT and a split-prime rank and discriminant test. It does not invoke the model construction code. Run `python test_quartic9.py 12 16` for the corruption tests.

The checks concern these four quartics and their maps. They use the previously certified double cover and rational companion from [CHECK_SEVEN.md](CHECK_SEVEN.md). They do not compute a ninth pairing value or prove a new rank.

## Coordinates and field

Write $D=C_5$ for the smooth genus-one double cover of the original quartic $C=C_4$. On $D$, use the two four-tuples $x,y$ of sections of the same degree-eight line bundle, with
$$
 y_i y_j = B_{ij}(x),\qquad w=l_0(y),\qquad w^2=f(x)/m.
$$
Here the $B_{ij}$ are the columns of the rational companion transfer matrix. The tuples belong to opposite eigenspaces of the involution over $C$. In each tuple the four sections are independent and the eight together form a basis.

The calculation uses the quadratic field $L=\mathbf Q(\sqrt{k})$ with the following radicands. The last two columns give the selected specialization $\sqrt{k}\mapsto r\pmod p$.

| Row | Model $j$ | $k$ | $p$ | $r$ |
|---|---|---:|---:|---:|
| 12 | 0 | −42697082055 | 127 | 8 |
| 12 | 1 | −2807 | 101 | 18 |
| 16 | 0 | 14595 | 103 | 22 |
| 16 | 1 | 1226417483 | 101 | 6 |

Each field element in the new matrices is a pair of rational strings for the basis $1,\sqrt{k}$. The two JSON arrays store matrices by columns. The first matrix $S$ has size $8\times10$. Its ten columns are linear sections $s_{ab}$ in the coordinates $(x,y)$ for $j=0$ and $(y,x)$ for $j=1$. The second matrix has the two coefficient columns $F,G$ of quadrics in four variables. Both sets of ten indices are ordered lexicographically on pairs $0\leq a\leq b<4$. The mixed coefficient of a quadratic form is twice the corresponding off-diagonal entry of its symmetric matrix.

## Rank, smoothness and product identities

The identities $SF=SG=0$ hold over $L$. At the displayed prime the ranks are eight for $S$ and two for the relation matrix. These maximal ranks hold over $L$, so $F,G$ span the whole kernel. At the same specialization the determinant polynomial of the twice-symmetric pencil $2F+2T G$ has degree four and is coprime to its derivative. Thus the homogeneous determinant has four distinct geometric roots in characteristic zero. This implies smoothness of the intersection in projective three-space. Indeed, at a singular point some member of the pencil has that point in its radical, and the pencil determinant and its derivative would both vanish there. The complete intersection is a smooth geometrically connected curve of degree four and genus one.

There are 55 unordered products of the ten $s_{ab}$. Grouping them by the sorted multiset of four indices leaves 35 distinct multisets. The checker compares all 20 remaining products to their respective representatives. This checks the quadratic Veronese relations.

* For the even part, replace $y_i y_j$ by $B_{ij}(x)$ and reduce the resulting quadratic in $x$ modulo the two defining quadrics of $C$.
* For the odd part, multiply by $w$ and replace $w y_j$ by $\sum_k (l_0)_k B_{jk}(x)$. Reduce the resulting cubic modulo all eight products of the defining quadrics with individual $x_i$. Multiplication by the nonzero section $w$ is injective on sections of the integral curve.

Both components of each field coefficient are checked over the rationals. The reduction matrices are computed by row reduction on the defining ideal in the indicated degree.

Since the ten sections span the eight-dimensional space, they have no common zero and their image lies on the quadratic Veronese. The resulting map to projective three-space lands on the smooth quartic cut out by $F,G$. Its pullback of $\mathcal O(2)$ has degree eight, which is also the degree of $\mathcal O(2)$ on the target. The map has degree one and is an isomorphism. In particular these identities describe a full model of $D_L$.

## Square of the distinguished linear form

For model zero let $L_0(x)$ be the original linear form in the fifth-stage certificate and $\mu=\beta$. Solve for $R_0(y)$ from $wR_0(y)=\mathrm{cross}(x)$ modulo the original quadrics. The coefficient system has rank four. For model one use the companion linear form $L_1(y)$, the companion plane $R_1(x)$ and $\mu$ from the seventh-stage certificate. Write $b$ for the eight coefficients of $2\mu(L_j+R_j)$ in the specified block order.

Before the coordinate change the desired square is written $(\xi_1+\xi_3)^2$. The checker recovers its linear form directly in the **stored** basis. First solve $S T=b$. All lifts are $T+cF+dG$, so the symmetric matrix of a candidate lift is affine in $c,d$. Its 36 two-by-two minors give a linear system in
$$
 c,\ d,\ c^2,\ cd,\ d^2.
$$
The coefficient rank is five in each case. The checker solves this system by restricting scalars to the rationals and verifies the three multiplicative relations. It then takes a square root of a nonzero diagonal entry **in** $L$, recovers the four linear coefficients from the corresponding row, and verifies both the ten coefficients of the square and its exact image under $S$. This last step distinguishes a square from a nonsquare scalar multiple of one. If `line_i_j.json` is present its coefficients are compared up to a single overall sign.

The negative controls change one coefficient of a relation, rescale one base coordinate while preserving the kernel, and double the target section. The last change retains a rank-one form but multiplies it by 2, a nonsquare in each of the four fields.
