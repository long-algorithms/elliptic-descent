# Six simultaneous contractions and a degree-eight determinant sieve

[Quartic descent](QUARTIC64.md) supplied 24-dimensional spaces satisfying four rational equations. We now have 12-dimensional rational subspaces satisfying **six** independent contractions on both Fisher entries. The certificate in each case is an integer matrix $Y$ of size $12\times48$ and six output rows $C$. These are subspaces of the ternary sections, so a simultaneous zero of the remaining equations still needs to be found. No analytic conjecture or rank assertion enters this result.

| Entry | Reflected parameter | Certificate | Remaining independent equations | Obstructions on the tested seventh form |
|---|---:|---|---:|---|
| 12 | 1377 | [Map](opp_plane_12_1377.json) | 10 | 3, 7, 73 |
| 16 | 1216 | [Map](opp_plane_16_1216.json) | 10 | 5 |

[Independent audit](audit_reflected64.py) uses the archived ternary matrices directly. It checks saturation and ranks, forms the 16 rows $D_j=\operatorname{vec}(YG_jY^t)$ and checks $CD=0$ and $\operatorname{rank}D=10$. The space of octic contractions restricts to a two-dimensional pencil. The first nonzero member in the specified basis has square determinant and signature $(6,6)$. Successive leading minors give the diagonal square classes. Its Hasse invariant differs at the displayed primes from the split invariant $(-1,-1)^{15}$. These are obstructions to a maximal isotropic space for that scalar form. They do not rule out an individual point.

## Reusing the determinant

Let $T$ be a six-row maximal isotropic basis for the last split 12-dimensional form $Q$ in the quartic descent. Choose isotropic dual rows $D$ with $DQT^t=qI$. A right inverse for the pairing followed by subtraction of half the Gram correction constructs them. Subtracting an alternating multiple of $qT$ shortens them without changing the identities. Put $E$ equal to the second dual row, the negative first dual row, then four zero rows, and remove common integer content. The identities

$$TQT^t=EQE^t=TQE^t+EQT^t=0$$

hold separately. Thus $T+xE$ is isotropic for every rational $x$. Use four copies to take the quartic span. In the resulting 24-row matrix just eight rows depend linearly on $x$. For any fixed symmetric form the pulled-back determinant has degree at most 16 by multilinearity in the rows and columns separately.

[Implementation](degree8_sieve.py) evaluates the determinant at 0 through 16, interpolates over the integers, recovers a square root by coefficient comparison and checks the entire polynomial identity $F(x)=g^2P(x)^2$ with primitive $P$ of degree eight. Fresh evaluations at $-23,53,1127$ verify the formula by direct determinants. This is an exact identity for the computed families. The sieve then strips primes below 5,000 by residue classes and tests the remaining part for probable primality. Counts are search statistics only.

| Entry | Original hits among 8,000 | Reflected hits among 8,000 |
|---|---:|---:|
| 12 | 62 | 49 |
| 16 | 60 | 53 |

The four polynomials are [12](poly_12.json), [16](poly_16.json), [reflected 12](refpoly_12.json) and [reflected 16](refpoly_16.json). Coefficients run from degree zero upwards and $g$ is hexadecimal. For the original entry 12 parameter 183 we also have a [PARI prime certificate](polycert_12_183.json) for the 2,889-bit residual after division by 896. Discovery uses probable primes as hints. The final integer identities and nonsquare tests are independent of those hints.

## Why we changed the earlier quartic space

For entry 12 parameter 183 the scalar combination $(1,2,-1,0)$ in the reduced basis split. After the next quadratic closure both [choices](six_plane_12_183.json) of [six-equation space](opp_plane_12_183.json) gave a nonsquare determinant in dimension 12. There is an obstruction to the entire planned maximal-space extension at this quartic space.

Write $k\subset F\subset L$ for the subfields of degrees two, four and eight. The 24-dimensional rational parent $W$ is six-dimensional over $F$. The four already vanishing output functionals form an $F$-line in the eight-dimensional rational space of octic functionals. The quotient is one-dimensional over $F$. Thus the next four contractions are the scalar components of a single $F$-valued symmetric form $h$ on $W$. This follows by the trace duality of $F$, using that multiplication on variables is self-adjoint and transports to multiplication on values. Likewise two further vanishing rational equations on the six-dimensional $k$-space $Y$ cut the values down to a $k$-line. These stability and rank checks are in [the direct audit](check_six64.py).

The audit verifies $FY=W$. A $k$-basis of $Y$ is therefore an $F$-basis of $W$. In this basis the matrix of $h$ is a scalar times a matrix $H$ over $k$. Let $d$ be the determinant of the first nonzero remaining rational contraction. Modulo rational squares, $d=N_{k/\mathbb Q}(\det H)$. Indeed the determinant of the trace pairing with the chosen scalar occurs to the sixth power. The audit also verifies that all nonzero members of the remaining pencil have this same determinant class by the characteristic polynomial of the quadratic generator.

If $h$ had a three-dimensional totally isotropic $F$-space, its determinant would be minus a square. Thus $-\det H$ would be a square in $F=k(\sqrt{\delta})$. An element of $k$ becoming square there is a square or $\delta$ times a square in $k$, by squaring in the quadratic basis. Consequently either $d$ or $d\,\operatorname{disc}(F)$ must be a rational square. Here $N_{k/\mathbb Q}(\delta)$ represents the quartic discriminant class by the discriminant tower identity. We can equivalently use the discriminant of the quartic generator's minimal polynomial. **Both tests fail.** Hence no choice of a maximal three-space over $F$ can complete this stage on that parent.

### Intersection parity

A useful way to vary the parent is to move to a different component one stage earlier. For clarity, let $L/F$ be quadratic with conjugation denoted by a bar. Suppose a symmetric $L$-form has two $F$-spaces of the same dimension as its $L$-dimension, each spanning over $L$, on which the Gram matrices are nonsingular and defined over $F$. A common scaling is allowed. Let $A$ be the change of basis. Then $O=A\bar A^{-1}$ preserves the first Gram matrix. The rank of $I-O$ is the codimension $r$ of the intersection over $F$, since $A-\bar A$ is a fixed imaginary scalar times a matrix over $F$. An orthogonal transformation has determinant $(-1)^{\operatorname{rank}(I-O)}$. On the generalized minus-one space this follows directly, and on its orthogonal complement the Cayley transform is skew-adjoint and has even rank, with the eigenvalues of $O$ paired by inversion. Thus $\det A$ is real over $F$ for even $r$ and purely imaginary for odd $r$. The determinant ratio $(\det A)^2$ is respectively a square or the quadratic extension class.

Here the octic projection of the original pairing can be scaled to be $F$-valued on all three quartic spaces, since the same four contractions vanish. The octic functional space is an $L$-line and the four vanishing components impose the same $F$-line on the projected values. The audit checks transversality and intersection ranks. The parameter-183 space meets the original quartic space in codimension two over $F$. The [reflected space](opposite_quartic_12.json) meets them in codimensions three and one respectively. This changes the determinant class, a necessary distinction when choosing the next search. We still need to resolve local obstructions.

## Replay

Run the parent and section checks in [QUARTIC64](QUARTIC64.md). The direct checkers need the archived maps, ternary matrices, field basis and actions. They bypass all discovery computations.

~~~sh
python check_six64.py
python audit_reflected64.py 12
python audit_reflected64.py 16
~~~

For discovery first run through octic64.py as in the previous replay. Use a fresh process per numbered stage. The script expects assertions enabled. With a different software version reduction choices can change.

~~~sh
for j in 0 1 2 3 4 5 6 7 8; do python degree8_sieve.py 12 "$j" 183 || exit 1; done
for j in 0 1 2; do python degree8_sieve.py 16 "$j" 400 || exit 1; done
for i in 12 16; do
  for j in 9 10 11 12 13 14 15; do python degree8_sieve.py "$i" "$j" 1400 || exit 1; done
done
~~~

Use 8000 as the final argument for stages 2 and 9 to repeat the full sieves. For the optional prime certificate, use PARI primecertisvalid on the twice JSON-decoded certificate and compare its first record's first integer with the parameter-183 residual. The primality of other large residuals is not claimed. No new elliptic curve point, rank or pairing sign follows from these intermediate subspaces.
