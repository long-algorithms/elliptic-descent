# The eleventh pairing on Fisher 12 and 16

Both rows now have explicit, locally soluble inputs for a mixed Cassels–Tate pairing on the original twist. We have **not evaluated this pairing**. No BSD, GRH, parity or finiteness assumption is used. Neither row has a certified non-torsion twist point.

| Row | $\alpha$ | $\eta$ | Third scale $k$ | Fourth scale $h$ | Fifth scales over this model |
|---:|---:|---:|---:|---:|---:|
| [12](eta5_12.json) | −2807 | −6571815 | 30634997757 | 251 | 32 |
| [16](eta5_16.json) | 1226417483 | 26093989 | 23984040609417 | 305031 | 128 |

The new models are for $\eta$. In each file the field `alpha` denotes the starting squareclass of that file, hence $\eta$ in this table. The last column counts choices of scale for the fixed pushout. It is not a count of distinct Selmer classes.

## A mixed pairing using the existing models

Keep [the notation and exact sequence](NINTH.md). Write $\psi=\hat\phi:G\to F$, where $\phi:F\to G$ is the quotient of the twist by its rational two-torsion, and $M_j=\mathrm{Sel}_{2^j}(F)$. The subscript on a covering denotes the number of degree-two steps, so $x_{2j}$ belongs to $M_j$. The earlier [ninth signs and marked lifts on row 12](recovery12/MARKED32.md) and [row 16](recovery12/MARKED32_16.md) give
$$
 U_2=\cdots=U_{11}=\langle B,\alpha,\eta\rangle,\qquad
 M_j\simeq C_2\oplus C_{2^j}^2\quad(1\le j\le5).
$$
Indeed the positive ninth pairing on the two generators modulo torsion gives $U_{10}=U_9$, and $V_1$ consists of rational boundaries so $U_{11}=U_{10}$.

Take any of the four marked $x_{10}$ above the [eighth model](FOUR.md) $x_8$. There exists a lift $x_{11}$ in $\mathrm{Sel}_{[32]_F\circ\psi}(G)$ by exactness with $a=\psi$ and $b=[32]_F$, since the obstruction pairs against $V_1$. As in [the ninth calculation](MIXED.md), $M_1\to U_2$ is an isomorphism and $y_2$ denotes the preimage of $\eta$. Let $y_4$ be the new 4-covering above it.

In the following equalities take images in the Tate–Shafarevich groups. By [Fisher, Theorem 3.1 and the odd case in the proof of Theorem 2.1](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.pdf),
$$
\begin{aligned}
 \Theta_{11}(\alpha,\eta)
 &=\langle x_{11},\phi y_2\rangle_G
 =\langle\psi x_{11},y_2\rangle_F\\
 &=\langle x_{10},2y_4\rangle_F
 =\langle 2x_{10},y_4\rangle_F
 =\langle x_8,y_4\rangle_F.
\end{aligned}
$$
The value belongs to $\tfrac12\mathbf Z/\mathbf Z$. A different lift of $y_2$ changes $y_4$ by a class killed by two, annihilated by $x_8=2x_{10}$. The last expression therefore needs no choice among the four marked lifts. It is also $\langle x_6,y_6\rangle_F$ for $x_6=2x_8$ and any lift of $y_4$ to $M_3$. Such lifts exist because the reduction $M_3\to M_2$ has kernel of order $|M_1|/2=4$ and image of order $128/4=32=|M_2|$.

### What the sign will decide

Use the sign $\exp(2\pi i\Theta_{11})$. The pairing on $U_{11}$ modulo the torsion line is alternating on two dimensions. Its radical on the full space is $U_{12}$. As $V_1$ consists of boundaries, $M_6$ reduces in $M_1$ to the preimage of $U_{12}$. The [same size argument](NINTH.md) gives $|M_6|=|M_5||U_{12}|/2$.

* Negative sign. Only torsion survives in $U_{12}$, forcing twist rank zero because all rational classes survive. Then $|M_6|=|M_5|$, so $\mathrm{Sha}(F)[64]=\mathrm{Sha}(F)[32]$. The rational $C_2$ is a direct summand of $M_5$, giving $\mathrm{Sha}(F)[2^\infty]\simeq C_{32}^2$ by stabilization.
* Positive sign. All of $U_{11}$ survives. There are two factors of order 64 in $M_6$ since $32M_6$ has dimension two. The order gives $M_6\simeq C_2\oplus C_{64}^2$. Reduction to $M_5$ has kernel of order four and is surjective. Even this outcome would not prove positive rank.

## Checking the second input

The five objects in each file give the binary quartic, conic, third scale and pushout, fourth model and projection, and fifth pushout with local witnesses. The fourth model uses the ten quadratic monomials in lexicographic index order $00,01,02,03,11,12,13,22,23,33$. The two quadrics cut out a smooth curve in projective three-space.

[The model checker](check_four.py) verifies the twist, quartic invariants, pencil discriminant, projection identities modulo the two quadrics, and absence of base points for the first two projection coordinates. Their ratio has degree eight by the hyperplane degree. The conic identity gives the intermediate quartic coordinate, so the map down to $z^2=Q$ has degree four. On the quartic $x=W/Q$ gives a degree-four map to $F$ because $W,Q$ are coprime quartics and the two vertical double covers have degree two. The checker tests the sextic square giving the other coordinate. The invariants identify the Jacobians over $\mathbf Q$ with $F$. Each degree-four map induces $\pm[2]$ since rational endomorphisms are integers. The composite is a 4-covering up to sign. The checker also verifies the real interval, finite Hensel inequalities and fifth pushout. The discriminant support and good reduction cover the other primes.

[The additional check](check_eta4.py) verifies independence of the three squareclasses and the exact orientation of the second input. With $\theta=(-A+s\sqrt d)/2$, $s>0$, it checks that $W/\eta$ and $(W-\theta Q)/u$ are squares of binary quadratics, using the $u$ of [the original second input](MIXED.md). Thus the same ordered Kummer coordinates $(\eta,u)$ occur here. The negative places against the opposite torsion class in the fifth check are 13 and 29 on row 12, and 61 and 89 on row 16. Both products are positive. **They do not give the eleventh sign.**

## Additional point search and negative controls

[Searching](eta_search.py) the two new fourth models by the [local lattice method](JETS.md) found no primitive integral representative of sup norm at most 10⁸ on either. This search used all smooth residue discs, with no restriction to marked lifts. The bounds apply to these specific equations. They say nothing about points at larger heights.

| Row | Modulus | Discs | Primitive candidates tested | Satisfy first quadric |
|---|---:|---:|---:|---:|
| 12 | 23⁴ | 219006 | 321175 | 0 |
| 16 | 67³ | 251384 | 247418 | 0 |

[Negative controls](test_eta4.py) separately changed one projection coefficient, replaced the dyadic witness, dropped a scale, changed a pushout coefficient and conjugated the oriented quadratic input. The verifier rejected all five on each row.

## Replay

Run from this directory with assertions enabled. The independent checks require SymPy and python-flint. They do not import the solver or PARI.

~~~sh
python3 check_eta4.py
python3 test_eta4.py
python3 eta_search.py
~~~

To regenerate the models separately, use cypari2 2.2.4 with PARI 2.17.2, python-flint 0.9.0 and SymPy 1.14.0 in an environment without cypari. The builder replays the selected third scales, skipping the other branches after their enumeration.

~~~sh
for row in 12 16
do
    python3 build_eta4.py "$row"
    cmp "replay_eta5_$row.json" "eta5_$row.json"
done
~~~

Both comparisons passed. The older generator still prefers cypari when installed. With cypari 2.5.7 and PARI 2.15.4 the earlier `descent.py` regression reproduced `covers4.json` byte for byte. Switching PARI versions can change conic parametrizations and the subsequent scale representatives.
