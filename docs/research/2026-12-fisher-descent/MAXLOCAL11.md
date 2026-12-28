# Local maximality on entry 16 outside the two large bases

**Result.** The integral lattice constructed below admits no strictly larger common integral lattice locally at any prime not dividing $bc$, where $c$ and $b$ are the 2,163-bit and 2,600-bit integers of [DUAL11](DUAL11.md). Here integrality means that all sixteen quadratic forms are integral. We make no assertion at primes dividing $bc$. The order of the quotient by the stacked polar rows on the final lattice is
$$
 2(11\cdot17\cdot23\cdot59\cdot61\cdot89\cdot2069\cdot5981)^4 c^6 b^{24}
$$
with 75,586 bits. This statement concerns a specified lattice and its superlattices. Other lattices of different shape and changes of value coordinates remain possible. The result supplies no global isotropic vector, rank bound or Cassels–Tate sign.

## Quadratic components

Begin with **joined_iso16.json** from [the first common isotropic spaces](ISO11.md). As there, take kernel rows $U$ modulo an odd prime $p$, restrict the polar matrices to $M_i=UG_iU^T/p$ modulo $p$ and choose a nonsingular linear combination $A$. The operators $A^{-1}M_i$ commute in the cases tested. For a linear combination $T$ and an irreducible quadratic factor $(x-a)^2-d$ of its characteristic polynomial, put $L=T-aI$. On the kernel of $L^2-dI$ we may represent $\theta=\sqrt d$ by right multiplication on rows by $L^T$. For the $A$-pairing $g$ use
$$
 g(x,y)+\theta\,g(x,yL^T)/d.
$$
This is bilinear over the quadratic field by self-adjointness and $L^2=dI$ on this subspace. Search a binary restriction for a zero and take its two coordinate directions under multiplication by $1,\theta$. Accept only after testing all sixteen restricted forms and mutual pairings. This last test also covers components on which an operator does not act as a scalar.

[The search](quadiso11.py) gives the following [independently checked local rows](quadiso16.json). For each prime the direct test verifies $V G_i=0\bmod p$ and $V G_i V^T=0\bmod p^2$ and full row rank modulo $p$. The index of the enlargement has 180 bits.

| Prime | 5 | 7 | 47 | 59 | 442271 |
|---|---|---|---|---|---|
| Directions | 4 | 4 | 2 | 6 | 6 |
| Remaining kernel dimension | 0 | 4 | 0 | 4 | 2 |

## Further local steps

At odd primes [oddblock11.py](oddblock11.py) uses generalized primary subspaces. The search checks that the block bases span, that the blocks are mutually orthogonal for every form, and that the ranks of the separate spans of restricted forms sum to the dimension of their joint span. The latter equality prevents cancellation between the vectors of values on distinct blocks. Enumerate projective lines in each block and combine mutually orthogonal isotropic directions.

At 2 write $Q_i=UG_iU^T/2$. Before adjoining $xU/2$ we need $xQ_ix^T=0\bmod4$. Modulo 2 the diagonal test is linear. After restriction to its kernel the resulting matrices $R_i$ have even diagonal. For each $i$ the remaining condition on $v$ is
$$
 \sum_j (R_i)_{jj} v_j/2 + \sum_{j<k}(R_i)_{jk}v_jv_k=0\bmod 2.
$$
First take permissible directions in the common radical of these polar forms modulo 2. This yields five directions. On repeating the step, [binary11.py](binary11.py) checks all $2^{27}$ vectors by using a Gray code on the high bits and a vector table on the low bits. The 2,115,072 common zeros including zero contained a space of dimension 15. The code checks that every vector of the selected span belongs to the zero set.

The [final local steps](maxlocal16.json) have dimensions 5 and 15 at 2, two at 7, one each at 11, 17 and 23, two each at 61 and 89 and one at 442271. The additional index has 82 bits. With all previous steps the variable lattice has a 47,749-bit index over the original one. The largest polar entry has 2,054 bits. This last step targets local maximality and slightly increases the maximum entry.

## Independent terminal test

For a strict integral superlattice at $p$ there must be an element of order $p$ modulo the current lattice. A representative $x/p$ requires all $G_i x^T=0\bmod p$ by polarization. Its value must also be integral. [terminal11.py](terminal11.py) uses row reduction of the entire stack and tests the latter condition independently of the search decompositions. It verifies the final inclusion and index and compares all the original coefficients under the inverse change.

* At 2 the kernel has dimension one. The nonzero vector fails the required divisibility by 4 for at least one $Q_i$.
* At the odd primes left in the displayed index other than divisors of $bc$, the kernel has dimension four. At 11, 17, 23, 61, 89, 2069 and 5981, products of the restricted quadratics by degree-three monomials span all 56 monomials of degree five. Thus no nonzero common zero exists even over an algebraic closure.
* At 59 the corresponding rank is only 36. Exhausting all 208,920 points of $\mathbf P^3(\mathbf F_{59})$ excludes a common zero over the residue field.
* At every other prime of the earlier support outside $bc$ the kernel is zero. No new prime can enter since the changes are locally invertible away from the primes used. The [preceding index calculation](DUAL11.md) accounts for the support and the exponents at $bc$. At the surviving small primes a single column enlargement kills the kernel, so their valuations equal the stated kernel dimensions.

## Replay

After [ISO11](ISO11.md), use Python with NumPy, python-flint and SymPy. The committed local rows and matrices allow omission of the two discovery commands **quadiso11.py** and **finalsmall11.py**. The files are basis dependent.

~~~sh
python quadiso11.py
python secondiso11.py
python finalsmall11.py
python -c 'from apply_iso11 import run; run("joined_quad16","maxlocal16","maximal16",True)'
python terminal11.py
~~~

| File | SHA-256 |
|---|---|
| quadiso16.json | 64edc9e33330f2e46d4b4958ab36a3cfc3e4de402f29d8e53a02f9921bc54a2d |
| joined_quad16.json | 68ddb4328b6cbb4eb38e30bf3a4851a19faaa221078996acccd3a926a9efb099 |
| maxlocal16.json | 088b4277e70bf1d0980f305e9307870eb405e78ff722b14b6ce944175cb7c149 |
| maximal16.json | 7d73fe1be2590eff063a0393a900a9c88b2c99aa0996d816f4067f21011cd596 |
