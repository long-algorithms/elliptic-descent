# Higher descent on nine quadratic twists

27 December 2026

**Four of the nine twists still allow rank two.** The other five cannot improve the [quadratic rank-five record](https://web.math.pmf.unizg.hr/~duje/tors/torsquad.html) for $C_2\times C_{10}$. We found no new independent point. The [initial screen](SCREEN.md) explains the row numbers, the base rank four, the exact torsion over the quadratic field, and the rank decomposition.

Here $F=E^{(d)}$, $K=\mathbf Q(\sqrt d)$, and each $E$ is the rational curve from the corresponding row of [Dujella's list](https://web.math.pmf.unizg.hr/~duje/tors/z10.html). The upper bounds and Selmer calculations are algebraic. Only the last column uses strong BSD.

| Row | $d$ | Bound on rank of $F$ | Decisive calculation | Rank of $E(K)$ assuming BSD |
|---:|---:|---:|---|---|
| 3 | 1242408188659 | 2 | 2 locally soluble sixth-stage scales | 4 or 6 |
| 5 | 1193609292799 | 0 | Nonzero fourth pairing | 4 |
| 13 | −1605262625535 | 2 | Opposite third pairing, then 8 sixth-stage scales | 4 or 6 |
| 6 | 431209253497 | 1 | Nontrivial Cassels–Tate pairing | 5 |
| 12 | 828680528299 | 2 | 2 sixth-stage scales | 4 or 6 |
| 15 | −140843918670335 | 0 | Nonzero fifth pairing | 4 |
| 16 | 288950584484881 | 2 | 2 sixth-stage scales | 4 or 6 |
| 19 | −735102610552871 | 1 | Nontrivial Cassels–Tate pairing | 5 |
| 22 | −16465797612729839 | 0 | Nonzero fifth pairing | 4 |

The ranks four in rows 5, 15 and 22 are unconditional. Each of those three twists has $\mathrm{Sha}(F)[2^\infty]\simeq C_4^2$. The other four even-sign twists have two independent order-eight Selmer classes. Their possible origin in the Tate–Shafarevich group is the remaining ambiguity.

## Evidence and reproduction

Use Python with assertions enabled and [the pinned packages](requirements.txt) in this directory. The following commands check the claims above.

~~~sh
python3 search10.py
python3 projections.py
python3 audit_odd.py
python3 opposite13.py
python3 test_nine.py
python3 bsd_nine.py
~~~

- [The odd-sign check](ODD.md) pairs the two explicit genus-one curves against isogeny classes. The nonzero values force two dimensions of 2-torsion in the Tate–Shafarevich group on each twist.
- [The opposite pairing for 13](OPPOSITE13.md) cuts the original rank bound from four to two. Simply testing one fourth-stage model against the whole opposite first Selmer group can give a misleading obstruction here.
- [The independent geometric and local checks](INDEPENDENT.md) reconstruct the maps, pushouts, normalizations, local symbols and complete lists of admissible scales. [The filtration argument](FILTRATION.md) proves that the chosen test classes lie in the required higher groups and determines the exact 8-Selmer groups on seven rows.
- [The regression driver](test_nine.py) checks the geometry and signs for rows 3, 5, 12, 13, 15, 16 and 22. It compares two content computations and checks the finite Hilbert factors with PARI. It also rejects six corruptions of row 3, changing either a coefficient, a local square root or a real interval. The independent verification uses the same input data, with separate implementations by AI agents. No external referee review is claimed.

## How the sixth-stage models are specified

For example, take row 3. The suffix `_1` identifies the chosen starting branch. In [lfour3_1.json](lfour3_1.json) the fourth-stage model is the intersection of the two quadrics in the fourth array element. In [dlfour3_1.json](dlfour3_1.json) the same quadrics are named `F,G`. The fifth equation is $mw^2=f(x)$. The [local certificates](check_local.py) use [c5_3.json](c5_3.json) and the real place is keyed by zero. The sixth equation is $kz^2=g(x,w)$ with $g$ the normalized norm reconstructed by [check_five.py](check_five.py). Take the smooth model of the resulting function field, removing square factors locally. The composite to $F$ has degree 64 and induces multiplication by eight up to sign. Indeed the first two double covers after the fourth stage correspond to the unique rational order-two subgroups on the successive Jacobians, so their composite induces doubling.

| Row | Fifth scale $m$ | One sixth scale $k$ | Number of admissible $k$ |
|---:|---:|---:|---:|
| 3 | 69 | 739059 | 2 |
| 12 | −51887670 | 41610 | 2 |
| 13 | 111 | −518 | 8 |
| 16 | −9415086846 | 1122 | 2 |

These counts apply to the chosen fifth models. They give no lower bound on the number of independent points. Local solubility at the sixth stage follows from the exact coset calculation. The files give local representatives on the fifth models and need not give a point on every sixth model.

The constructor uses a polar section of a companion pencil specified by a rational vector over a quadratic field, solves a conic by trace reduction, and recovers paired tangent forms by an exact norm equation. For entries 12, 13 and 16 the first fifth-stage equations gave trivial fifth pairing on the relevant subspace but a nonzero obstruction on the larger first group. Changing the fifth scale by the square class $r$ changes this character by the first pairing with $r$. We solved for $r$ using the tangent to the conic of the first isogeny descent. The respective changes were $-399,814,-1656013299$. For the new squarefree scale $m'$ the constructor solves $a^2-\delta b^2=m'/m$ and replaces $(L,Z)$ by $(aL+\delta bZ,bL+aZ)$. The new equations and local classes are checked from scratch. The scale search is not a premise of the proof.

~~~sh
python3 build_five.py 3 12 13 15 16 22
python3 check_c5.py 3 12 13 15 16 22
python3 firstpairs.py 3 12 13 15 16 22
~~~

The first command writes separate files prefixed with `rebuilt-`. All six sets of coefficients matched in the pinned environment. The third command computes possible fifth scales starting from the saved models. Its output includes the unchanged scale for the four surviving rows. The helper [find_c5.py](find_c5.py) regenerates local witnesses and overwrites the corresponding witness file if run in place.

## Bounded rational point search

~~~sh
python3 search_four.py 100000000000000000 3 13 12 16
~~~

We found no nonzero rational projective point with primitive integral coordinates of maximum absolute value at most $10^{17}$ on the selected fourth model of each of the four rows. The search combines local lattice restrictions at distinct odd primes. A rank-one pencil member imposes a linear condition. For a rank-two member one takes both linear factors when split and the radical otherwise. Recursing in each sublattice and retaining the unrestricted lattice at a depth cutoff covers every primitive solution. The inverse basis gives outer coordinate bounds. Two enumerations on these same lattices use direct quadratic roots and a modular resultant followed by exact substitution. The two enumerations share the lattice construction. This coordinate bound has no role in the rank proof and does not cover all Selmer classes or give a canonical-height exclusion on $F$.

## What strong BSD adds

Assume [the December 25 statement for elliptic curves over the rationals](https://github.com/openai/math/blob/main/history.md#december-25-2026). This note does not audit that proof. The functional equation and the rank equality imply the parity used in the table. In particular **one certified point of infinite order** on any of 3, 12, 13 and 16 would suffice for quadratic rank six under that assumption.

There is also an exact test for a central-value computation. Write $\Omega_F$ for the full real Néron period. Each surviving twist has rational torsion of order two. At rank zero the [8-Selmer calculation](FILTRATION.md) forces $|\mathrm{Sha}(F)[8]|=64$ for 3, 12 and 16 and $1024$ for 13. The finite alternating pairing implies that the quotient of the full order by this number is an integer square. Thus for each row
$$
\frac{L(F,1)}{\Omega_F}=0\quad\text{or}\quad u n^2,\qquad n\in\mathbf Z_{>0}.
$$

| Row | $\prod c_p$ | $u=\#\mathrm{Sha}(F)[8]\prod c_p/4$ at rank zero |
|---:|---:|---:|
| 3 | 409600000 | 6553600000 |
| 12 | 204800000 | 3276800000 |
| 13 | 102400000 | 26214400000 |
| 16 | 16384000000 | 262144000000 |

The [arithmetic check](bsd_nine.py) recomputes conductors, torsion, root numbers and local Tamagawa products. It does not evaluate $L(F,1)$. A rigorous upper bound strictly below the appropriate positive threshold would force rank two. The conductors range from about $1.75\cdot10^{38}$ to $2.99\cdot10^{42}$ on these four rows. The next algebraic test is the seventh pairing on the two surviving directions in each row, as in [the earlier obstruction on row 7](THETA7.md).

## Priority check on 27 December 2026

The [rank-four inputs](https://web.math.pmf.unizg.hr/~duje/tors/z10.html) are credited to Elkies (3), Dujella (5 and 6) and Fisher (12, 13, 15, 16, 19 and 22). The [quadratic table](https://web.math.pmf.unizg.hr/~duje/tors/torsquad.html) lists Helm and Voznyy at rank five over $\mathbf Q(\sqrt{2740223761})$. The two conditional ties above do not supply new generators.

The base change to the field of the remaining 2-torsion already appears in [Bosman, Bruin, Dujella and Najman, Theorem 6](https://web.math.pmf.unizg.hr/~duje/pdf/ranknf.pdf) and [Aguirre, Dujella, Jukić Bokun and Peral, §4.16](https://dujella.github.io/pdf/RankQFweb.pdf). The latter also discusses the parity argument for an earlier example. The filtration, companion constructions and pushout method are due to earlier work, especially [Fisher, Theorem 2.1 and §§3–4](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.pdf). Our search of these sources, the record tables and indexed results for the nine radicands found no earlier publication of these particular higher-pairing certificates. This limited search does not establish priority. No new record or general descent theorem is claimed.
