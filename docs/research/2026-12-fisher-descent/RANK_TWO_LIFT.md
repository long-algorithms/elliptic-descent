# Lifting a rank-two member of an affine plane

The [lifting routine](rank_two_lift.py) works over an odd prime power. Its inputs are a symmetric $4\times4$ matrix $A(u,v)=C+uD+vE$ given by ten rows of three integers, a solution modulo $p$ with invertible upper left two by two block, an odd prime $p$ and a positive target exponent $k$. The row order is lexicographic on $i\leq j$. It returns the ten entries modulo $p^k$. One can start the search modulo $p$ with the third-minor linearization of [trans11.py](trans11.py).

## Proof and scope

Write the matrix in blocks as
$$
 A=\begin{pmatrix} B&X\\ X^t&Y\end{pmatrix}.
$$
Where $\det B$ is a unit, the rank condition is equivalent by invertible block operations to the vanishing of the three entries of
$$
 F(A)=(\det B)Y-X^t\operatorname{adj}(B)X .
$$
Each is a homogeneous cubic in the matrix entries. Consequently the derivative in direction $H$ is exactly
$$
 \frac{F(A+H)-F(A-H)}2-F(H).
$$
The subtraction of the cubic term matters even over the residue field. The identity works at 3 as well. Use the two directions $D,E$ and choose a pair of equations with Jacobian determinant a unit. From a solution modulo $p^j$ the Newton correction is divisible by $p^j$, so all higher Taylor terms vanish modulo $p^{2j}$. This gives a unique lift for that pair at the next precision. Recheck **all three** equations at each stage. An incompatible third equation rules out this residue class at that precision. Failure to find a unit Jacobian minor leaves the singular case undecided.

The lift needs only two parameters and one modular inversion per precision increment. A residue solution alone does not imply a characteristic-zero solution. When using all split embeddings of a number field, interpolate the lifted solutions in a field basis, reconstruct rationals and verify the original equations in the field.

## Test

Use Python with python-flint 0.9.0 and assertions enabled. Run `python rank_two_lift.py`. The self-test includes non-power-of-two precision, signed coordinates, a varying leading block and a deliberately incompatible third equation. The lifting calculation was also used at 16 split places with precision $3137^{16384}$ in the Fisher 16 model-two computation. The resulting transfer passed exact substitution. This is an auxiliary matrix rank calculation.
