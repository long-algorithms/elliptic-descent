# Fisher’s twist through seven degree-two steps

**27 December 2026. Research prototype. The rank record is unchanged.**

We constructed a [locally soluble degree-128 lift](SEVENTH.md) above the selected 8-covering. The [degree-eight model and search](OCTIC.md) exclude primitive coordinate height through $2\cdot10^{17}$ on that model. Two lattice calculations agree. The next pairing and the rank of the twist remain open.

We verified a locally soluble 8-covering above the squareclass $35$ on the twist by $d=1646853330721$ of Tom Fisher’s seventh entry on the [rank-four page for cyclic torsion of order ten](https://web.math.pmf.unizg.hr/~duje/tors/z10.html). The 2-Selmer computation, the covering and the higher descent pairings give

$$
\operatorname{Sel}_8(F/\mathbf Q)\simeq C_2\times C_8\times C_8.
$$

Here $F=E^{(d)}$ is the twist. This is a computational result with an explicit certificate and a mathematical argument in [AUDIT.md](AUDIT.md). It requires no analytic rank assumption or finiteness conjecture. We found no non-torsion rational point on $F$.

| Quantity | Result |
|---|---|
| Rank of $E(\mathbf Q)$ | 4 |
| Torsion of $E(\mathbf Q(\sqrt d))$ | $C_2\times C_{10}$ |
| Rank of $F(\mathbf Q)$ | 0 to 2, either 0 or 2 under rank parity |
| Quadratic rank | 4 to 6, either 4 or 6 under rank parity |
| [Zagreb record](https://web.math.pmf.unizg.hr/~duje/tors/torsquad.html) | At least 5 over $\mathbf Q(\sqrt{2740223761})$, Helm and Voznyy |
| Rank needed here | 6 |

If the twist has rank zero then its Tate–Shafarevich group already contains $C_8\times C_8$. If the twist has rank two then its 2-primary Tate–Shafarevich group is trivial. The covering and the finite point searches do not distinguish those two cases. The reported height near 12384 and the 64-descent belong to the different field in the record announcement.

## What was computed

The exact curve equations, the original four rational abscissas, and the two initial quartics with their maps are in [fisher.json](fisher.json). The coefficient lists for homogeneous binary forms run from the highest power of the first variable to the highest power of the second. The two quartics give squareclasses $1365$ and $35$, respectively.

| Step | Output |
|---|---|
| Two successive degree-two lifts of each quartic | 32 candidate scales per quartic. Eight per quartic have lifts in the calculation, with two choices each. [All 32 explicit intersections](covers4.json) have [local certificates](local.json). |
| Point search | No point with primitive projective sup norm at most $10^{16}$ on any of the 32 models. The bound was $10^{18}$ on the model used for the next certificate. See [search.txt](search.txt). |
| Fifth degree-two step from $F$ | [Companion forms and scale candidates](covers5.json) on the 32 models. Each list has 32 entries. |
| Sixth degree-two step from $F$ | One [explicit 8-covering](cover8.json) with [finite witnesses](places8.json) and a real sign test. The fifth and sixth scales used here are $1558728490$ and $10230$. |
| Degree-eight model of the sixth curve | [20 quadrics and a projection](octic.json) from [eight trace sections](tspace.json). No primitive point through $2\cdot10^{17}$ in sup norm. |
| Seventh degree-two step from $F$ | [Companion](comp7.json), [mixed product and scale](lift7.json), [direct finite witnesses](direct7.json). The scale is $-22494$. |

The models are marked by their maps. The counts include different presentations and do not count distinct elements of Sha. The search heights refer to the particular integral four-coordinate systems. A bound on one model need not transfer to another. The value $10^{18}$ gives no corresponding bound of 18 digits on the original elliptic curve. The reduced degree-eight model is a separate search. Global minimality has not been established.

## Reproduce

Use Python 3.12 in this directory with assertions enabled. The main certificate checks use SymPy and python-flint independently of the PARI construction. The remaining commands also use cypari with PARI 2.15.4 and the modular cross-check uses NumPy.

~~~sh
python3 -m pip install -r requirements.txt
python3 audit.py
python3 audit8.py
python3 bounds.py
python3 regression.py
~~~

For a full rebuild, run each command in a fresh process. The first two commands reconstruct the 4-coverings and the local witnesses. The witness generator writes local.json, so use a working copy for that command.

~~~sh
python3 descent.py
cmp rebuilt.json covers4.json
python3 witnesses.py
python3 fifth.py
cmp rebuilt5.json covers5.json
python3 make8.py
python3 find8.py
cmp rebuilt-places8.json places8.json
~~~

The selected non-split 8-covering uses a [tangent plane and norm solution](seed8.json) as explicit inputs. The replay constructs the companion model, tests tangency, and reconstructs the output exactly. Finding such seeds on arbitrary new curves remains experimental. The checker verifies the final identities without using the seed or the seed search.

~~~sh
python3 search.py 10000000000000000 4 > main-search.log
cmp main-search.log search.txt
python3 audit_search.py 4 > alternative.log
tail -n +2 search.txt | diff - alternative.log
~~~

The numeric argument at the end is the worker count. The search log gives the initial quartic number, third scale, fourth scale, number of initial lattices, number of final boxes, number of three-coordinate tuples and the hits. The search includes a few extra vectors beyond the stated bound. For a primitive hit pass the quartic number, the two signed scales and its four coordinates to recover.py. It checks both quadrics and the image equation.

## Degree eight and the seventh lift

Run the following after the earlier certificate checks. The fourth command checks the two lattice methods on a planted point and rejects corrupted inputs.

~~~sh
python3 audit_octic.py
python3 audit7.py
python3 pairs7.py
python3 check_octic.py
~~~

The following commands rebuild the octic, the companion, the mixed product, the scale and both sets of local witnesses. Numerical reduction can choose a different integral basis on another platform. The exact model checks run on the committed data.

~~~sh
python3 tracebasis.py
cmp rebuilt-tspace.json tspace.json
python3 build_octic.py
cmp rebuilt-octic.json octic.json
python3 make7.py
cmp rebuilt-comp7.json comp7.json
python3 compare7.py
python3 find7.py
python3 pairs7.py --rebuild
~~~

For the full point search use the commands below on a system with multiprocessing fork support. The final numeric arguments are worker counts. Both searches compute their inputs from the equations. Their detailed counts and limitations are in [OCTIC.md](OCTIC.md). A future hit can be checked by passing eight integer coordinates to recover_octic.py.

~~~sh
python3 points8.py
python3 search8.py 4
python3 dual8.py 4
~~~

## Remaining obstruction

[SEVENTH.md](SEVENTH.md) gives the exact quotient whose square root defines the seventh lift and the local factors for the remaining pairing. A normalized pushout on that new curve is still needed to evaluate $\Theta_7(35,1365)$. A nonzero value excludes the twist as a rank-six route. A zero value permits another descent step. Neither local solubility nor bounded point exclusion settles this question.

The [original audit](AUDIT.md) covers the rank bounds and descent through 8. The [octic audit](OCTIC.md) includes the renewed priority check. This directory is separate from the released Sage interface.
