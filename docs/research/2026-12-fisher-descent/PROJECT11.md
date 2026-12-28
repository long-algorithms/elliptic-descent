# A compact second pencil for Fisher 12 by reducing a projection

[Compact sections and equations](basis11_12_2.json) · [Construction](project11.py) · [Staged reduction](graph11.py) · [Direct check](verify_short11.py)

## Starting from the preceding cover

Use $M$ and the octic coefficient order from [PAIRED11](PAIRED11.md). Let $U,V$ denote the two product tables. As in [quartic11.py](quartic11.py), section coordinates satisfy
$$
 A a - B b = S c
$$
in the eight-dimensional product space, where the two sides of the preceding embedding use the appropriate product tables. All three unknowns are four-vectors over $M$. Solving for $(b,c)$ with $a$ prescribed works on this row. The eight columns for those two unknowns are independent, which we check by elimination. The projected sections $(a,b)$ are thus a graph on the first four coordinates. As a check we took the original large system of sections, inverted its first block and recovered precisely the same graph. Projection to the second four coordinates failed the invertibility test.

## Staged reduction

Write out a rational graph $[I\mid X/d]$ with $X$ integral and $d>0$, using the eight rational basis multiples of each field row. If $n$ is the number of rational rows, let $H$ be an upper triangular Hermite basis of the rows of
$$
\begin{pmatrix}dI_n\\ X^T\end{pmatrix}.
$$
The allowed first coordinates are exactly the rows $z$ with $zH^T\in d\mathbf Z^n$. This equivalence includes $z\in\mathbf Z^n$ because the Hermite lattice contains $dI_n$. Thus $dH^{-T}$ is an integral basis for the projection. The program solves one row at a time by triangular substitution and reduces its tail by the earlier rows. This avoids a direct reduction on a wide matrix with very long entries.

Let $b_i$ be the integer part of the binary logarithm of the resulting positive diagonal entry in column $i$. Use $N=\max(1,\lceil\max_i b_i/128\rceil)$ stages. At stage $j=1,\ldots,N$ let $s_i=\lfloor(N-j)b_i/N\rfloor$ and $a=\lfloor\sum_i(b_i-s_i)/n\rfloor$. Apply LLL to the matrix with column $i$ multiplied by $2^{224-a-s_i}$ and rounded down to integers. Each step checks the change of basis is unimodular and applies it to the exact unscaled rows. The approximation only proposes a basis. Finish with exact integer input to LLL, restore the other coordinates by exact division by $d$, and reduce the complete rows once more. The graph construction checks every division and the determinants of the row operations. No LLL quality assumption is needed for the lattice identity.

## Recovering and checking the two equations

Choose four field-independent rows $w_i=(a_i,b_i)$ of the reduced section lattice. Compute the ten columns
$$
 U(a_i,a_j)+V(b_i,b_j),\qquad i\le j.
$$
The even-product kernel has dimension two over $M$. For this choice of rows it has identity columns 8 and 9, indexed from zero. Apply the same graph computation to this two-row kernel and select two independent equations.

The even equations alone do not check the mixed terms. An independent check confirmed the rank and base divisor of the sections, the rank of the pencil and the vanishing of both the even and mixed terms for each equation. The direct checker expresses $y_0y_j$ in the $x_i x_k$ basis. Multiplying a mixed relation by $x_0 y_0$ produces a quartic in the $x_i$. Membership in the degree-four part of the old ideal is tested by adding that row to the span of the 20 products of its two quadrics with the ten degree-two monomials. The reference span has dimension 19.

| Calculation | Rational dimensions | Denominator bits | Stages | Largest selected coefficient in bits |
|---|---|---:|---:|---:|
| Sections | 32 by 64 | 89,116 | 691 | 5,364 |
| Pencil | 16 by 80 | 69,384 | 542 | 4,385 |

The first construction used the old sections to obtain the graph. Regenerating directly from $A,B,S,U,V$ produced byte-identical output. The previous single reduction started with 107,148-bit entries. We have no controlled timing comparison.

## Determinant and rational equations

Use $\tau$ changing $\epsilon$ alone. The compact pencil passed the exact determinant match and the separate five-value and paired-determinant check. Its square witness has at most 80,340 bits per component. For the compact radicand $D$, the place $(p,r_0,\epsilon,e)=(151,142,7,99)$ gives $D=111$ in the residue field, a nonsquare. At $(151,142,144,99)$ its residue is 98, a nonzero square. There the two normalization constants have nonsquare residues 131 and 61. The raw radicand had residue 97 at this second place. The [scale checker](check_scale2_11.py) now imports the coordinate flattener from its defining module. The earlier re-export was absent, and replay failed until that import was corrected. The raw 12 and compact 12 and 16 replays all passed after the fix.

The first four powers of the parameter reduced to a table with entries of at most 4,285 bits. The 16 integral forms in 64 variables have entries of at most 8,707 bits. An independent multiplication-table check verified both invertible transformations and all 33,280 coefficients. A common nonzero rational vector is still needed. These are auxiliary equations and give neither a rational twist point nor an eleventh sign.

## Replay

Use the research directory with its earlier inputs. Work in a clean output directory or preserve matching files because the writers reject conflicting results. The compact JSON is supplied so the first command can be omitted if the basis is not being regenerated.

~~~sh
export PYTHONPATH="$PWD/recovery12:$PWD:$PYTHONPATH"
python project11.py 12
python verify_short11.py 12 2
python paired11.py 12
python audit_paired11.py 12
python check_scale2_11.py 12 --compact12
python cubictrace11.py 12
python pencil_forms11.py 12
python audit_forms11.py 12
~~~

| File | SHA-256 on this run |
|---|---|
| basis11_12_2.json | 2ac0738cb4c3b4b621a13b92eaeab340a6c55f395b235fdfee38888d0d3f2854 |
| small_fac11_12_2.json | 3bc93d4747bc447a7ba5a831fa23f42a13a5eca6e6e1cfc05e9e33a0bf2d4fb1 |
| small_paired11_12_2.json | af0ca5953f0fd032498370b810dc25d86be8cb98879b25e16e41859fcfd38745 |
| cubic11_12.json | 746f2d78efb5e56b1d0bd89eeb7ad47ebcfc5de899464b19d6f32c9d28072204 |
| quad16_12.json | 4cda691c40d13589ffb94f21b548e898cf172100e74574d2233eaa9426a05c7e |
