# Two new octic restrictions

We found a first octic conic on Fisher entry 12 and a replacement on entry 16. Both are direct restrictions of the original ternary systems to saturated rank-24 lattices. These results concern auxiliary conics in the eleventh pairing calculation. No sign or new rank follows.

| Entry | Map | Local result |
|---|---|---|
| 12 | [replacement line 425, parameter 116](octic_plane_12_425.json) | Obstructed at one real place, one place above 67 and two above 73 |
| 16 | [trial 32, reflection 6, sample 59490](octic_plane_16_59490.json) | Passed all 29 places above 2, 3, 5, 7, 59 and 139. Only divisors of a [4883-bit composite](residual16.json) remain possible obstructions |

## Short verification

Use the section and quartic archives as in [the first octic calculation](OCTIC64.md), including its seven_map files. In the two respective directories run with assertions enabled.

~~~sh
python check_new64.py 12
python check_new64.py 16
~~~

[The checker](check_new64.py) verifies the original 16 pairings and the two field actions, then reconstructs a ternary form in **two** bases over the octic field using the first and last triples of the 24 rows. Each triple generates the whole restriction. See [the local criterion](OCTIC_LOCAL.md). The first calculation uses PARI local symbols on square-class representatives. The other uses leading residue symbols at odd places and a finite Hensel test at the four unramified quadratic dyadic completions on entry 16. Both give the same results. Entry 12 was stopped after proving obstructions.

For the dyadic test reduce the valuations of the two symbol arguments modulo two, replacing $(x,y)$ by $(x,-xy)$ first if both are odd. Use a lifted root of $w^2+w+1$ in the unramified quadratic ring modulo eight. The two coordinate functionals come from the inverse ideal matrix for $\mathfrak p^{v+3}$, normalized by $2^{v+3}$. They give the two coordinates of an element of valuation $v$ modulo $2^{v+3}$ in the basis $1,w$, before division by $2^v$. We enumerate $r^2=xs^2+yt^2$ modulo eight with $s$ or $t$ a unit. This is necessary for a primitive solution. It is sufficient since at most one coefficient has valuation one and a primitive solution modulo four must use a unit variable at a unit coefficient. The corresponding derivative has valuation one, so Hensel applies.

## Why the remaining support is finite and explicit

On entry 16 the checker verifies stability of the saturated lattice under an integral basis of the full ring of integers of the octic field $L$. For eight integral scalar Gram matrices spanning the restricted equations, the gcd of the absolute determinants is
$$
2^{34}3^{17}5^6 7^3 139^3 R^2,
$$
where $R$ is the archived composite. Each scalar component is a rational linear functional on an $L$-valued ternary pairing, hence a trace against a scalar in $L$. At a rational prime outside the gcd one such trace pairing is unimodular. Its orthogonal factors at the places of $L$ are unimodular too, by self-adjointness of the local idempotents. On each free rank-three local summand the ternary pairing, after scaling by a generator accounting for the trace dual and the scalar, is unimodular. Indeed the trace dual of the local integer ring is the inverse different, a principal fractional ideal locally. At odd residue characteristic its reduction has a nonsingular projective zero over the finite field and Hensel lifts it. This argument only needs a multiple of the possible bad support. It does not assume the eight determinants generate a basis-independent invariant.

## Discovery replay

The first [entry 12 line](COVER12.md) was excluded entirely. Replace its isotropic basis $T$ by $T+UD$ with $D$ its isotropic dual and [the skew matrix](new12.json) selected by testing both split factors at 73 and then varying the lift modulo 73. Move along the old rank-two direction multiplied by $7^2 73^2\cdot60$. Of 20,000 positive parameters, 950 passed the probable-prime filter. The first two, 29 and 83, failed at 19 and 23. The third, 116, led to the new map at reflection 1. Label 425 denotes this new line, not a further random trial of degree4_sieve.py.

On entry 16 the [original restriction](OCTIC_LOCAL.md) had five known bad places. Retain the last split six-dimensional form $F$ before choosing a maximal isotropic three-space. For isotropic rows $S,W$ paired by a scalar identity, take $wS+K(x,y,z)W$, where $K$ is skew with upper entries $x,y,z$. The [family constructor](framefamily.py) checks that all eight contracted Gram matrices on this six-space are multiples of $F$. Subtracting a multiple of $F$ therefore puts the remaining products in a single octic line without changing the restrictions. Multiplication by a short element of the inverse coefficient ideal reduces the numbers used in the search. In 60,000 indexed draws, sample 59490 gave the projective parameter $(-89,42,93,50)$.

Use the previous octic discovery run through degree4_sieve.py for 12 and seventh64.py for 16. Search order can depend on lattice reduction choices. The short verification is independent of all such choices.

~~~sh
python restart12.py 20000
python sweep7.py 12 425
python lastfamily64.py 12 425 116
python select64.py 12

python lastfamily64.py 16 32
python framefamily.py 16 32 -1 6
python scan16.py 6 60000
python select64.py 16
~~~
