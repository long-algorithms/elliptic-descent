# Reducing the two companion quadrics

28 December 2026. After the [fixed members](THIRD_PENCIL.md), the task is to find a nonzero solution of $v^t Qv=0$ over $M$. We give smaller matrices defining exactly these projective quadrics and exclude a limited family of rational lines. Isotropy over $M$ is still open.

## Exact rescaling

Use the ordered basis $1,r,\epsilon,r\epsilon,e,re,\epsilon e,r\epsilon e$ of $M$ over the rationals. For each scalar $a\in M$ concatenate the coordinates of the ten upper triangular entries of $aQ$ in lexicographic order, including the off-diagonal entries just once. This gives a linear map from eight coordinates to 80, written on row vectors as $a\mapsto aX/n$, with a common denominator $n>0$ and integer matrix $X$.

Let $H$ consist of the nonzero rows in the row Hermite normal form of $X^t$. There are eight rows since some entry of $Q$ is nonzero. Then $aX/n$ is integral exactly when $aH^t/n$ is integral, so $H^{-t}X$ is an integral basis of the image lattice. [short_comp.py](short_comp.py) reduces this basis using LLL on the eight-by-eight Gram matrix. If the first transformation row is $u$, take multiplier $nuH^{-t}$. No optimality is claimed.

| Entry | Maximum bits in X | Before LLL in image basis | Maximum after LLL |
|---|---:|---:|---:|
| 12 | 46,732 | 27,473 | 3,773 |
| 16 | 20,097 | 11,500 | 1,795 |

The last column bounds all eight reduced rows. The actual first rows used for the two serialized quadrics have maxima of 3,772 and 1,794 bits respectively. The first column includes the eight products by basis elements, so the metric is tied to this choice of basis. [audit_short.py](audit_short.py) checks the multiplier is nonzero and reconstructs all ten entries of the stored quadric directly, without computing HNF or LLL.

## Negative result on a bounded family of lines

[companion_lines.py](companion_lines.py) enumerates the rational lines spanned by two distinct projective points admitting primitive integer representatives of maximum absolute coordinate at most two. Normalized Plücker coordinates remove duplicates, leaving 18,074 lines per row. For a line spanned by $x,y$ and the shortened matrix $A$, intersection over $M$ requires
$$
 (x^tAy)^2-(x^tAx)(y^tAy)
$$
to be a square or zero in $M$ by the binary quadratic formula. This includes degenerate restrictions. At an odd prime choose nonzero roots of $d,q,\delta$ successively modulo the prime, avoiding coefficient denominators. They give an embedding into the local field by Hensel lifting. The matrix entries are integral in this embedding, so a nonsquare residue excludes the line. Zero residues are retained. [The output](companion_lines.txt) gives the prime, the three selected residues and the remaining count. Both searches reached zero. This does not test lines over $M$ with general coefficients, nor all rational lines.

## Replay

Run after generating the fixed members, with assertions enabled.

~~~sh
python3 short_comp.py
sha256sum -c short_comp.sha256
python3 audit_short.py
python3 companion_lines.py | diff - companion_lines.txt
~~~

The two generated JSON files store the scalar in nested pairs and the ten rows of eight integers in **quad**. A different valid lattice reduction can change the hashes, and its new integral matrix must be checked on its own. The next search should use field-valued subspaces, for example a ternary restriction over $L$ after rescaling, as in [the earlier pencil calculation](HALVES9.md).
