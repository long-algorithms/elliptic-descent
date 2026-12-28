# An explicit conic over the octic subfield for Fisher entry 16

**Result.** On [section 69](SECTION64.md) the [integer map](octic_plane_16_32.json) embeds a three-dimensional vector space over the octic subfield $L$ of the original degree-sixteen field. The original pairing on this subspace has values in a single $L$-line and is nondegenerate. This gives a conic over $L$. An $L$-point would give a point on the original section. We have not established local or global solubility of this new conic. The map does not imply a twist point, pairing sign or additional rank.

## Direct proof from the small archive

[The checker](audit_octic64.py) uses the published ternary matrices $G_j$, section actions, integral basis and four quartic covectors $P$ as in [the quartic calculation](QUARTIC64.md). Write $Z$ for the value action of the selected degree-eight element. The eight rows $C=(P;PZ)$ are independent and their span is $Z$-stable. Their common kernel in the sixteen-dimensional value module is therefore one-dimensional over $L$.

For the new $24\times48$ row map $Y$, the checker verifies saturation, rank 24 and stability under the corresponding variable action. It forms $D$ with rows $\operatorname{vec}(Y G_j Y^t)$ and verifies $CD=0$ and $\operatorname{rank}D=8$. A nonzero scalar component has nonsingular Gram matrix over the rationals, so the induced ternary form over $L$ has zero radical. A projective zero is exactly a nonzero rational row of length 24 annihilating these restrictions. There are eight independent rational quadratic equations. The auxiliary eight-dimensional space of equations is unrelated to the elliptic curve rank.

## Search and the excluded branches

We varied two isotropic rows in a six-space using alternating dual rows as in [the degree-eight sieve](SIX64.md), this time taking two copies for the quadratic closure. Only four rows depend on the parameter. The determinant has degree at most eight and interpolation at nine integers verifies the exact square of a degree-four polynomial, including its fixed scale. Direct determinants at three additional integers were checked per family. The Smith factors of one sample separate much of the fixed scale before factoring. The discovered bases, integer maps and obstructions are checked independently of the probable-prime filter.

| Entry | Starting trial | Positive parameters scanned | Probable-prime hits | Parameter used | Seven-equation map |
|---|---:|---:|---:|---:|---|
| 12 | 424 | 30,000 | 2,120 | 4380 | [six rows](seven_map_12_424.json) |
| 16 | 32 | 1,500 | 126 | 0 | [six rows](seven_map_16_32.json) |
| 16 | 40 | 1,500 | 130 | 15 | [six rows](seven_map_16_40.json) |

Zero was checked separately on trials 424 and 32. A hit records a probable prime after removing factors below 5,000. It is not a local-solubility test. For entry 12 the first 1,500 parameters gave 100 hits and none passed the selected transfer. The extended search reached 4380 after 279 earlier failures including zero. The odd-place routine in local_pencil64.py now also reduces dyadic units modulo eight for the new use at 2. The earlier odd-place proofs are unchanged.

For each of the three six-row maps $Y_7$, the restricted system has rank nine and the eight chosen components have rank one. Let $k$ denote the quadratic subfield. The $k$-span of these six rows has rational dimension twelve. On this span the eight components have rational rank two, forming a single $k$-valued quadratic form up to a basis of the output line. Indeed the image of the pairing under these components is stable under $k$ and has rational dimension two. In the displayed six-row $k$-basis its Gram matrix is a scalar times a rational matrix $H$, because the products on the original rational span lie in a single rational line.

Two searches of 30,000 reflection trials did not produce the next space. The direct proof explains the obstruction. In each of those cases $-\det H$ is a positive rational square. At the following odd primes the quadratic field splits, and the rational form has Hasse invariant $-1$ instead of the split value $(-1,-1)_p^3=1$.

* Entry 12, trial 424, parameter 4380 fails at 7 and 73.
* Entry 16, trial 40, parameter 15 fails at 5 and 7.

At either place of $k$ above such a prime the form is similar to $H$ over $\mathbb Q_p$. It cannot contain a three-dimensional totally isotropic $k$-space. These failures concern these specific twelve-dimensional spans. They do not exclude the whole family or individual points.

Entry 16 trial 32 succeeded at reflection index 6. Taking the quartic and then octic span produced the archived map. The direct audit verifies its final identities without requiring the search path. The next task is an octic local audit, including primes from the restricted polar index. A rational scalar restriction alone cannot decide the octic conic's solubility.

## Replay

For the short proof start with the [section archive](SECTION64.md) through check_section64.py --archive and the [quartic maps](QUARTIC64.md). Run with assertions enabled in the respective working directories.

~~~sh
python audit_octic64.py 12
python audit_octic64.py 16 32
~~~

The longer discovery run uses the previous [reflected replay](SIX64.md) through stage 15. The reduced bases and search order can depend on software versions. The polynomial files and factorizations are archived for comparison.

~~~sh
python degree4_sieve.py 12 424 30000
python fixedfac64.py 12 424
python seventh64.py 12 424
python eight64.py 12 424

python degree4_sieve.py 16 32 1500
python degree4_sieve.py 16 40 1500
python fixedfac64.py 16 32
python seventh64.py 16 32
python seventh64.py 16 40
python eight64.py 16 32
python eight64.py 16 40
python octic_conic64.py 16 32
~~~

The entry 16 trials use the same prime support for the fixed part. The seventh-stage script checks that the fixed factor is exhausted. All scripts use the same arithmetic libraries. No analytic assumption is needed.
