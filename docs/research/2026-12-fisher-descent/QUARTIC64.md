# Maximal spaces for four simultaneous rational forms

Starting from the [soluble ternary sections](SECTION64.md), we have constructed a 24-dimensional rational subspace for each entry on which **four independent contractions vanish identically**. These are six-dimensional spaces over the quartic subfields. The restricted systems have exactly twelve independent rational equations on 24 variables. A simultaneous zero of these restrictions would give a point on the corresponding conic. We have not proved existence on either chosen subspace. Restriction can lose solutions.

## Certificates independent of the search

Each file gives a row map $Y$ with 24 rows and 48 columns and a matrix $C$ of four rows of length 16. Use the archived polar matrices $G_j$ from the ternary sections. Write $D$ for the matrix whose row $j$ is the flattened matrix $Y G_j Y^t$.

| Fisher entry | File | Maximum bits in $Y$ | Rank of $D$ | Rational equations killed |
|---|---|---:|---:|---:|
| 12 | [quartic_plane_12.json](quartic_plane_12.json) | 230 | 12 | 4 |
| 16 | [quartic_plane_16.json](quartic_plane_16.json) | 211 | 12 | 4 |

[Direct checker](plane_audit64.py) verifies $\operatorname{rank}Y=24$, saturation, $\operatorname{rank}C=4$, $CD=0$ and $\operatorname{rank}D=12$. It separately checks that each selected contraction $\sum_j C_{ij} G_j$ is nonsingular. A totally isotropic subspace is contained in its orthogonal complement, so 24 is maximal even for each of these individual forms. This dimension is unrelated to the Mordell–Weil rank.

The action matrices for two integral multiples $a,b$ of the original field basis elements have minimal degrees 2 and 4. The span of $1,a,b,ab$ has dimension four and contains $b^2$. Together with the quadratic relation of $a$ this proves closure under multiplication, hence gives the quartic field. The checker verifies that the rows of $C$ are proportional respectively to the translates of its first row by $1,a,b,ab$ on the values. It checks stability of the space under both variable actions. No factorization, numerical reduction or conjecture is needed to check these certificates.

Run the direct [section replay](SECTION64.md) through check_section64.py with --archive. Then run the following for the appropriate entry.

~~~sh
python plane_audit64.py 12
python plane_audit64.py 16
~~~

## How the spaces were found

1. Identify the value lattice with an ideal $I$ in the degree-sixteen field by the orbit of a nonzero output vector. For the ternary lattice $M$ use the exterior square divided by $I$. In a field frame with Gram matrix $h$, represent a wedge by the cross product of the two vectors of pairings with the frame. The induced form in those coordinates is $h/\det h$, by the cofactor identity. The second compound of the original pairing takes values in $I^2$, so the new form is integral. Two row Hermite reductions and LLL give a basis. A separate matrix calculation recovers the map to the original section and verifies every pulled-back coefficient.
2. Select a linear functional vanishing on the octic subfield. The normalized ternary form is isotropic with square determinant, hence isometric to a hyperbolic plane plus a line of square class $-1$. Its rational transfer is split. Indeed, in that diagonalization the three copies of the octic field form a totally isotropic rational space of dimension 24. This argument does not supply coordinates in the input frame.
3. Enlarge an integral rational lattice at the determinant primes. For each prime $p$ restrict the matrix to its radical modulo $p$, divide the restriction by $p$ and find a totally isotropic space modulo $p$ there. Adjoin the lifts divided by $p$. The implementation checks every index change and the final congruence to a unimodular form. A positive definite majorant obtained from the absolute eigenvalues gives a short integral basis. Floating point guides the basis choice only. All isotropy identities are exact.
4. Split the reduced rational form and vary the maximal space using reflections in vectors of norm $\pm1,\pm2$. On that space restrict the form obtained by multiplying the functional by the quadratic generator. Split this second form and close the resulting twelve vectors under the quadratic action. Saturate and reduce. The same procedure for two more contractions gives six vectors whose quartic span has dimension 24 over the rationals. Each step checks that the expected rank was attained.

The first degree-two choices on entries 12 and 16 had nonsquare determinants at the next restriction. Changing the family of maximal spaces corrected this. The first small-prime screen still missed local obstructions. On entry 12 reflections 5 and 14 failed at 239 and 28219 respectively. On entry 16 reflection 7 failed at a 523-bit prime and reflection 80 had one wrong signature and a failure at 63179 on the other form. Reflections 24 and 36 respectively had unresolved cofactors. We moved to a determinant screen seeking a single prime residual factor. The successful replay uses first reflection indices 97 and 18, then 128 and 134, and finally 10 and 71, respectively. The normalized basis sizes at the quartic step were 101 and 84 bits.

## Discovery replay and next tests

Use scratch directories containing the parent outputs and the corresponding success64 data file. Run the stages in fresh Python processes with the scripts on the module path, cypari2 and python-flint, and assertions enabled. The discovery replay regenerates the chosen reflections, omitting rejected trials after their random draws. It is sensitive to changes in reduction software. The independent checker above uses the archived integer maps directly.

~~~sh
i=12
for j in 0 1 2 3 4 5 6 7 8; do python transfer64.py "$i" "$j" || exit 1; done
for j in 0 1 2 3; do python quartic_transfer64.py "$i" "$j" || exit 1; done
python plane_audit64.py "$i"
python octic64.py 12 128
python checko64.py 12 128
~~~

Repeat with i=16 and the final two argument pairs set to 16 134. Both regenerated maps matched the archived files byte for byte. The checks share the section inputs and arithmetic libraries.

On the next four scalar forms all eight determinants were positive squares and all signatures were $(12,12)$. For dimension 24 the Hasse invariant of the split form is $(-1,-1)^{66}=1$. The table gives primes at which the leading-minor diagonalization test disagrees.

| Entry | Form 0 | Form 1 | Form 2 | Form 3 |
|---|---|---|---|---|
| 12 | 2, 13, 31, 43 | None found so far | 13, 43 | 2, 13, 29, 251 |
| 16 | 11, 17, 23, 61, 227, 2069, 5981 | 11, 17, 23, 61, 227, 2069, 5981 | 11, 61, 89, 227, 5981 | 11, 89, 227 |

The checked primes are incomplete. In particular the common polar index includes a 1,660-bit unresolved cofactor on entry 12 and a 1,439-bit one on entry 16. The next direction is to vary the quartic spaces, beginning with entry 12, and screen the variable part of that index. A local obstruction here rules out a particular maximal-space extension. Neither the conic nor the twist rank is excluded.
