# The fixed four-variable quadrics on entries 12 and 16

The calculations here start with the [audited sixteen polar matrices](JOINT.md) for each second pencil. They concern auxiliary quadrics over number fields of degree sixteen. A zero of one of these quadrics supplies an input for the next tangent calculation. It does not by itself determine the eleventh sign or supply an elliptic curve point.

## Small integer systems

For each entry the following JSON files give the same rational problem in different coordinates. The upper triangles of four consecutive symmetric polar matrices are stored in each file. Read in row order, including the diagonal. All the equations are $x^T T_j x/2=0$.

| Entry | Largest polar entry, bits | Polar quotient order, bits | Matrices in groups of four | Map from the preceding model |
|---|---:|---:|---|---|
| 12 | 67 | 187 | [0](compact_12_0.json), [1](compact_12_1.json), [2](compact_12_2.json), [3](compact_12_3.json) | [12](compact_map12.json) |
| 16 | 69 | 600 | [0](compact_16_0.json), [1](compact_16_1.json), [2](compact_16_2.json), [3](compact_16_3.json) | [16](compact_map16.json) |

Each map contains the variable matrix $V$ under `dual` and the equation matrix $W$ under `change`. They satisfy $V^T T_j V = \sum_h W_{jh}G_h$, where $G$ denotes the preceding polar system. The forward map is $x\mapsto Vx$ on columns.

For entry 12, the extra base $a$ in the preceding calculation is exactly $q^2$ with $q=518255307493918521686741$. The earlier attempt to divide by the full base required a common isotropic subspace modulo $a$. Division by $q$ is simpler. If $A$ is the common polar kernel modulo $a$, its integral representatives pair with the entire lattice into $q^2\mathbf Z$. Adjoining $A/q$ therefore preserves all pairings, and $q$ is odd. [The square step](square12.py) checks the index $q^{16}$, every matrix and the resulting Smith order. The polar quotient order drops from 2,708 bits to 187. The previous claims about the other primes are unaffected.

For 16 we use the full ring of integers as described below. The 69-bit system has a larger polar quotient than the previous 77-bit system, so we retain both. The transformation of the equations in this step has nonunit determinant. The [cumulative checker](audit_rebase.py) includes this additional factor and checks the product of the two maps. Both compact systems have been checked against all 33,280 original coefficients per entry.

## Passing to the ring of integers

[The field actions](fieldaction.py) supply 16 independent matrices on values and corresponding actions on variables. [ordercheck.py](ordercheck.py) checks commutativity, closure under multiplication and containment of the identity. One element has irreducible minimal polynomial of degree 16, so the algebra is a field $K$. Its actions make the variable space four-dimensional over $K$ and the value space one-dimensional over $K$. The identities verified for the polar matrices give bilinearity over $K$.

To enlarge an order $O$ at a prime $p$, take the kernel of the power map $x\mapsto x^{p^j}$ on $O/pO$ with $p^j\geq16$. This kernel is the nilradical, as nilpotence indices are bounded by the dimension. Lift its preimage $I$ in $O$. The multiplier ring $(I:I)$ lies between $O$ and $(1/p)O$ since $p\in I$. The additional elements are $x/p$ with $xI\subseteq pI$. We check these relations by matrix multiplication and repeat. [A separate verification](audit_order.py) converts the resulting integral basis to a power basis, checks the discriminant and index, and tests the field with PARI. Both calls to `nfcertify` returned empty lists.

| Entry | Initial order discriminant bits | Field discriminant bits | Real places | Complex pairs |
|---|---:|---:|---:|---:|
| 12 | 1,226 | 874 | 8 | 4 |
| 16 | 1,264 | 949 | 0 | 8 |

[Transport](transport_order.py) takes the spans of both lattices over the ring of integers and changes the equations accordingly. [The module check](check_modules.py) verifies the transformations, integrality and every action on each of the resulting polar systems, then computes the polar quotient by Smith form. For the local analysis we use these full modules on both entries, including the 105-bit system on 12.


## Local tests and the global conclusion

**Claim.** For each entry the second fixed quadric has a nonzero point over its degree-sixteen field. Equivalently the associated system of sixteen rational quadratic forms has a simultaneous nonzero rational zero.

[The local check](fastplace64.py) recovers the form using the first four, or alternatively the last four, coordinate vectors as a basis over $K$. In each case applying the sixteen basis actions to these four vectors gives a nonsingular rational matrix of size 64. Applying the value actions to one output vector identifies the output with $K$. The resulting change has full rank 16. Denominators are cleared by one common scalar. The resulting four by four Gram matrix has nonzero successive leading minors $D_j$, with $D_0=1$. Thus its diagonal coefficients are $D_j/D_{j-1}$, equivalent up to squares to $D_jD_{j-1}$.

At every real place the form has signature $(2,2)$, checked by the signs of these products. For entry 16 there are no real places. All complex places are automatic.

For the finite places we use the variable and value modules over the verified ring of integers. Locally these are free of ranks four and one. Let $p$ be an odd rational prime outside the support of the polar quotient of this module system. At any place over $p$ the local pairing is unimodular. Indeed, a nonzero radical vector modulo the uniformizer $\pi$ would give a vector killed by all the polar forms modulo $p$: lift the vector, multiply by $\pi^{e-1}$ for the ramification degree $e$ and put zero in the other local components. Its class modulo $p$ is nonzero. This contradicts the full column rank of the rational polar stack modulo $p$. A nonsingular four-dimensional form over a finite field of odd characteristic has a smooth nonzero zero, which lifts. The code checks that the finite test list contains 2 and exhausts the prime divisors of the full polar quotient order.

For a remaining finite place, a nonsquare determinant implies isotropy by the local classification of quadratic forms. In the square determinant case, write the diagonal as $(a,b,c,d)$. Isotropy is equivalent to $(-ab,-ac)=1$ for the local Hilbert symbol. Indeed, up to scale and squares this is the norm form of the corresponding quaternion algebra. Thus the three square classes used in the test are
$$
 D_4,\quad -D_2,\quad -D_1D_2D_3 .
$$
When replacing an integral representative of valuation $k$ by a short one, the difference has valuation strictly greater than $k+2v(2)$. Their quotient is therefore a square by Hensel's lemma. This covers the dyadic as well as the odd places.

| Entry | Rational primes tested | Finite places | Nonsquare determinant | Square determinant and symbol $+1$ |
|---|---:|---:|---:|---:|
| 12 | 15 | 69 | 30 | 39 |
| 16 | 13 | 58 | 28 | 30 |

The table counts the alternate basis runs. The logs [12](cross_system12.json) and [16](cross_system16.json) encode nonsquare determinant by 0 and the split quaternion by 1. With the first basis the [12 check](local_fast12.json) agrees exactly. The [16 check](local_fast16.json) uses a different test at the four dyadic places, marked 2. A direct Hilbert-symbol evaluation was slow in this basis. We found integral local vectors instead, archived in [0](dyadic16_0.json), [1](dyadic16_1.json), [2](dyadic16_2.json) and [3](dyadic16_3.json), in PARI's prime order.

For these witnesses multiply the diagonal coefficients $D_jD_{j-1}$ by even powers of $\pi$ so their valuations are $h$ or $h+1$. Divide the form by $\pi^h$. With the indicated pivot coordinate equal to one and its coefficient a unit, the derivative in this coordinate has valuation $v(2)$. The witness value has valuation strictly greater than $2v(2)$ on the divided form. Hensel's lemma gives a nonzero local point in each case.

By the Hasse–Minkowski theorem over number fields, the local results imply the claim. The field and module identifications and both invertible rational changes preserve nonzero solutions. No analytic conjecture enters this proof. The two checks use different bases and share PARI and the input matrices. No novelty claim is made for the local criteria. We have not constructed a global vector, and these tests give no rank lower bound on the twist.

## Replay

Start with the four files for the appropriate entry from [JOINT](JOINT.md). The local calculation uses only these small matrices, the scripts and the Python environment with python-flint, cypari2 and SymPy. Run with assertions enabled. Run once with 12 and once with 16.

~~~sh
python fieldaction.py 12
python ordercheck.py 12
python audit_order.py 12
python transport_order.py 12
python check_modules.py 12
python fastplace64.py 12
python fastplace64.py 12 --cross
~~~

For the cumulative transformations also generate the earlier balanced systems and base data per [JOINT](JOINT.md). Then run the following commands in the respective working directories. Generated files are checked against existing files when present. The matrix bases can depend on the reduction software, so use a fresh directory when changing versions.

~~~sh
python square12.py
python compact64.py 12
python audit_rebase.py 12 square_final

python compact64.py 16
python audit_rebase.py 16 integral_final
~~~
