# Fisher 12, model two. An explicit companion point and tangent

We now have a nonzero point over $M$ on the [fixed companion](THIRD_PENCIL.md) and its tangent. It comes from a point on the [soluble conic](SECTION12.md). The point is on a single pencil member. This does not give a twist point, the second half-divisor function or a ninth pairing.

## Direct certificate

[The three coordinates](conic_point12.json) of $x$ are arrays of eight signed decimal integers in the basis $1,r,\epsilon,r\epsilon,e,re,e\epsilon,re\epsilon$. The maximum bit length is 1,009. Use $P,T$ from [the section](section12.py), $B$ and the change matrix $U$ from [the reduction](PLANE2.md), and $A$ the shortened matrix. Thus $B=UAU^t$. In row notation put
$$
 w=(x_0,x_1,Px_2,Tx_2),\qquad v=wU,\qquad \gamma=Av^t.
$$
Then $wBw^t=vAv^t=v\gamma=0$ and $\gamma\ne0$. The tangent plane has equation $z\gamma=0$ for row variables $z$. The earlier shortening scalar relates $\gamma$ to the polar of the original pencil member. The checker reconstructs both relations from the ten product columns and checks all four coordinates of this equality and the original quadratic equation.

Run after generating the [fixed members](THIRD_PENCIL.md) and [shortened matrices](SHORT_COMP.md), with assertions enabled.

~~~sh
python3 tangent12.py
python3 audit_tangent12.py
python3 recover_point12.py
~~~

[The first program](tangent12.py) verifies the certificate and exposes the point and tangent as follows.

~~~python
from tangent12 import run
v, gamma = run()
~~~

[The audit](audit_tangent12.py) uses ordinary rational fractions and reduces products of monomials by the three defining equations separately. It checks the upper triangle of the reduced matrix directly, including the factor of two for mixed terms. It verifies the polar is nonzero. The exact checker also rejects all 24 single-coordinate increments. Neither direct test relies on the auxiliary factors, Hasse–Minkowski, BSD or GRH.

## Rational restriction and reconstruction

Write $H$ for the three-by-three section matrix and $D=\det H$. The rows of [the restriction matrix](rational_section12.json) define $Y\in\mathrm{GL}_3(M)$. The key identity is
$$
 \frac{\delta}{D}Y H Y^t=\alpha A_0,\qquad
 \alpha\in\mathbf Q_{>0},\quad A_0\in\mathrm{Sym}_3(\mathbf Z).
$$
The primitive matrix $A_0$ has maximum entry length 3,085 bits. Projectively $xY^{-1}$ is over $K=\mathbf Q(\sqrt d)$. [The reconstruction](recover_point12.py) verifies these facts exactly by products and minors.

To find a point over $K$, solve the rational equation
$$
 t^t\operatorname{adj}(A_0)t=-d\,s^2.
$$
For $s\ne0$ the restriction to $t^\perp$ (ordinary dot product) has determinant $-d$ times a rational square. Indeed the cross product of any two basis rows of this plane is a nonzero rational multiple of $t$, and the Gram determinant is the adjugate on that cross product. Hence this binary form has a zero over $K$. Map it back by $Y$ and check the conic equation. The replay uses [two trial factors](section_aux12.json) of the determinant to accelerate PARI qfsolve. No primality assumption on those inputs enters the result. It checks the returned vector, the binary determinant and the final equation. Different solver choices can give different points. The stored point was shortened by taking an integral multiple in $M$ via the dual lattice of its 24 coordinate functionals and LLL.

## Search method

We describe the intermediate choices to distinguish discovery from the exact certificates. The replay starts from the recorded $Y$. The full search through intermediate spaces is not required to check or use $Y$.

1. Normalize the conic by $1/D$ and start from the 24 rational directions in [conic_lattice12.py](conic_lattice12.py). The coefficient of $e\epsilon r$ yielded a split 24-variable rational form. Find a maximal isotropic subspace by repeatedly solving on the orthogonal complement modulo its radical. On this 12-space the coefficient of $e\epsilon$ gave four rational isotropic directions, with a four-dimensional anisotropic quotient obstructed at 751379.
2. Over $K$ the quotient splits. To lift a first vector, choose a rational vector $a$ of nonzero value and solve for a rational $b$ orthogonal to $a$ of value $-d$ times the value of $a$, allowing a rational rescaling of $a$. This gives $b+ra$. Solve the remaining binary quotient by a square root in $K$. In this way obtain six directions over $K$ annihilating the entire $e\epsilon$ coefficient.
3. Vary this space by orthogonal reflections of the form just killed. The remaining coefficient of $e$ over $K$ gives two rational forms. A reflection with integer parameter $-87$ gave a split first form. Two rational directions for the second restriction and a binary lift over $K$ supplied three directions whose $L$-span kills the $e$ coefficient. Their three-by-three Gram matrix over $M$ thus has entries in $L$.
4. Repeat with the two lower extensions. At each stage choose a reflection vector $v_0+t v_1$ with small initial vectors. For a quadratic extension, the coefficient outside the smaller field gives the symmetric bilinear form $b$ used for reflection. On underlying rational coordinates the reflection subtracts twice the projection onto the smaller-field line generated by the vector, using $b$. Such reflections preserve the zero restriction for that coefficient while changing the remaining form. Local Hilbert tests and interpolation of determinant factors helped to select parameters. Values $84462508$ and $6810$ in the recorded bases led to a ternary over $K$ and then, after scaling by $\delta$, to $A_0$ over the rationals. These parameters depend on basis choices. The exact change $Y$ records the outcome.

## Next equation

Transfer the square of $\gamma$ through the conjugate section products and find a rank-two representative modulo the two relations of the unconjugated pencil. Verify the discriminant, disjointness of the factor line and the required norm equation before using a function in [the half-divisor construction](HALVES9.md).
