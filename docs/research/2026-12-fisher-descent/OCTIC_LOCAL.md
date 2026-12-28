# Local obstruction on entry 16's first octic conic

**The octic conic obtained from trial 32 has no point over the octic field.** The degree-sixteen [parent conic](SECTION64.md) remains soluble. This check rules out only the [particular restriction](OCTIC64.md).

The first calculation finds a negative Hilbert symbol at a place over each of 2, 3, 5, 7 and 139. We checked the four odd-prime failures a second way. One would suffice. This is a partial scan of the ramification set, so the five observed places need not be all of them.

## Computation

Recover the octic field from the same degree-eight multiplier as the direct subspace check. Its integer ring is the intersection of its rational span with the maximal order of the degree-sixteen field. The saturated power span gives the integral basis. Both routes use this field and PARI. There are no real embeddings.

The [first route](checkl8.py) takes the first three variable rows and expresses the pairing values in the orbit of the first diagonal value. The [second route](ind8.py) takes the last three rows and the last diagonal value. Each checks the field frame and the exact reconstruction of the values. For Gram rows $(a,b,c),(b,d,e),(c,e,f)$ put $u=ad-b^2$. As in the original section proof, the relevant pair is $(-u,-au\det G)$. The two routes compute the determinant differently.

The first route reduces arguments with relative precision exceeding twice the valuation of 2 and calls the local Hilbert symbol routine. At the odd places the second route strips powers of a uniformizer, then raises the residue units to $(q-1)/2$. With argument valuations $j,k$ and residue characters $r,s$, the sign is $(-1)^{jk(q-1)/2}r^k s^j$. The table records the second calculation. Place numbers refer to the one-based PARI ordering for the supplied field.

| Prime | Place | Ramification index | Residue degree | $j$ | $r$ | $k$ | $s$ | Sign |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 6 | 1 | 1 | 2 | −1 | 7 | +1 | −1 |
| 5 | 3 | 1 | 2 | 2 | −1 | 7 | +1 | −1 |
| 7 | 1 | 2 | 1 | 1 | +1 | 5 | +1 | −1 |
| 139 | 3 | 2 | 1 | 1 | +1 | 4 | −1 | −1 |

After the short [octic replay](OCTIC64.md) for entry 16, run the following with assertions enabled.

~~~sh
python checkl8.py
python ind8.py
~~~

The next search should vary the last isotropic three-space before taking its octic span. Test these odd places on each new restriction before the full local audit. No conclusion about the elliptic curve rank follows.
