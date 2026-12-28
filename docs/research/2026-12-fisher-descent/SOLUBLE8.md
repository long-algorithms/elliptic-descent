# Fisher 16. A soluble octic conic

**Result.** For entry 16, section 69, the [new 24-row restriction](octic_plane_16_100765.json) is a smooth conic over the octic field $L$ and has an $L$-point. This is an unconditional existence result. This proof establishes existence. A subsequent calculation extracted an auxiliary point and used [the lifting routine](RANK_TWO_LIFT.md) for the next transfer. This is not an elliptic curve point, an eleventh pairing sign or a rank improvement.

## Proof and minimal replay

Use the same original section, quartic and seven-equation archives as in [the replacement check](REPLACEMENTS.md). Add the map above, the [integer m](likely16_765.json) and the [row X](line16_765.json). Run [verify765.py](verify765.py) as follows with assertions enabled.

~~~sh
python verify765.py
~~~

The direct audit verifies saturation, octic stability, the eight equations killed and nondegeneracy from the original pairing. It takes eight integral symmetric Gram matrices $G_i$ spanning the remaining rational equations. The lattice $\Lambda$ of the 24-row map is stable under an integral basis of $\mathcal O_L$ and each action is self-adjoint for the eight scalar forms. These checks use the [octic field construction](checkl8.py).

The gcd of the absolute determinants is exactly
$$
m^2 2^{40}3^{17}5^6 7^3 139^3,
$$
where $m$ is a 5528-bit positive integer. Use the row $X$ to extend $\Lambda$ by $X/m$ in lattice coordinates. A coordinate of $X$ is invertible modulo $m$, so the index is exactly $m$. The checker verifies
$$
XG_i \equiv 0 \pmod m,\qquad XG_iX^t\equiv 0\pmod {m^2}.
$$
Consequently all eight forms are integral on the extension. For each row-action matrix $C$ in the integral basis it checks $XC=b_C X\bmod m$ for a scalar $b_C$. Thus the extension is still an $\mathcal O_L$-lattice. Each determinant loses a factor of $m^2$. The new gcd is exactly 2043712040662488959328190464000000.

The trace-duality argument of [the support lemma](REPLACEMENTS.md) now gives local points above every odd prime other than 3, 5, 7 and 139. In particular **no primality assumption about $m$ enters the proof**. The direct local audit in two different octic bases then gives the following complete check.

| Rational prime | Places tested | Hilbert symbols equal to −1 |
|---:|---:|---:|
| 2 | 4 | 0 |
| 3 | 6 | 0 |
| 5 | 4 | 0 |
| 7 | 4 | 0 |
| 139 | 6 | 0 |
| 59 (redundant) | 5 | 0 |

There are four complex places and no real places. Hasse–Minkowski proves the assertion. The first local calculation uses odd residue symbols and a dyadic Hensel test, the second uses PARI local Hilbert symbols, with distinct triples of lattice rows.

## Discovery

The starting [sample 59490](REPLACEMENTS.md) passed the small local tests but left a 4883-bit composite. We moved along
$$
(w,x,y,z)=(-89,42+2^6 3^4 5^5 7^2 139\,h,93,50)
$$
in the same skew chart. The [quadratic expression](halfdet16.py) is obtained by expanding a prospective square root of the determinant ratio to order two. The code performs spot checks of the expression. It is only a discovery filter. The proof above recomputes everything from the final map and two integer witnesses. The [norm search](normsearch16.py) uses a probable-prime filter after removing small factors. Parameter 475 had a local obstruction above 59. Parameter 765 led to the map above.

After the entry 16 replay in REPLACEMENTS.md, run the following. The last command also constructs the reduced lattice with 65-bit Gram entries, down from 524 bits in this run. It can be used for explicit point search. Lattice reduction and discovery choices may depend on versions.

~~~sh
python halfdet16.py
python normsearch16.py 766
python select64.py 16 765
python shrinkoct16.py 765
python verify765.py
~~~

A probable-prime test was useful for finding a line in the common radical. The short verification uses divisibility, linear algebra and local calculations only. The index extension replaces the need for a primality certificate or a claim about the number of places above a large factor.
