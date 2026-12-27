# Seventh pairings and explicit 16-descent on four twists

27 December 2026

**Entries 3 and 13 have rank four over their respective quadratic fields. Entries 12 and 16 each admit an everywhere locally soluble 16-covering above the marked first class.** Neither surviving entry has a certified new point. The [rank-five record](https://web.math.pmf.unizg.hr/~duje/tors/torsquad.html) for $C_2\times C_{10}$ stands.

We use the [numbering and rank-four inputs](SCREEN.md) and write $F=E^{(d)}$ for the rational quadratic twist. The [previous calculation](FILTRATION.md) gives the input dimensions through $\mathrm{Sel}_8$. The following results are algebraic, including the rank-zero conclusions.

| Entry | Twist $d$ | $\alpha$ | $\eta$ | Places with negative symbol | $(-1)^{\Theta_7(\alpha,\eta)}$ |
|---:|---:|---:|---:|---|---:|
| 3 | 1242408188659 | −209605215 | 3545 | 3, 5, 7, 79, 709 | −1 |
| 12 | 828680528299 | −2807 | −6571815 | $\infty$, 5, 73, 23059 | +1 |
| 13 | −1605262625535 | 150702211 | 38665 | 11, 37, 97 | −1 |
| 16 | 288950584484881 | 1226417483 | 26093989 | 139, 442271 | +1 |

The table uses the final scale on each branch. Local symbols depend on the choices. The product on this pairing domain is invariant.

| Entry | $\mathrm{Sel}_{16}(F/\mathbf Q)$ | Rank of $F$ | $\mathrm{Sha}(F)[2^\infty]$ or its known part |
|---:|---|---|---|
| 3 | $C_2\oplus C_8^2$ | 0 | Exactly $C_8^2$ |
| 12 | $C_2\oplus C_{16}^2$ | $\le 2$ | At rank zero, $\mathrm{Sha}[16]=C_{16}^2$ |
| 13 | $C_2\oplus C_4^2\oplus C_8^2$ | 0 | Exactly $C_4^2\oplus C_8^2$ |
| 16 | $C_2\oplus C_{16}^2$ | $\le 2$ | At rank zero, $\mathrm{Sha}[16]=C_{16}^2$ |

## Equations and branch choices

The [seventh covering](CHECK_SEVEN.md) gives $v^2=P/c_6$ and $k_7 u^2=D_1/D_0$ above the fifth stage, with the primitive $D_i$ used throughout. The [last pushout](CHECK_LAST.md) constructs $U,J,V$ and the positive content $c_*$. Over the sixth curve take the normalization of

$$
 R^2=U^2-dJ^2,\qquad k_8 z^2=\frac{U+R}{c_* V}.
$$

The first equation presents the same seventh covering as the equation in $u$. The second is its double cover. The composite of the eight alternating degree-two maps induces $[16]$ up to sign on the Jacobian and has degree 256. These are explicit 16-coverings given as a tower of equations. The corresponding files contain the forms in monomial order, scalar norm witnesses, prime support and local choices.

| Entry | $k_6$ | $k_7$ | $c_*$ | All admissible $k_8$ on this model |
|---:|---:|---:|---:|---|
| [3](theta7_3.json) | 739059 | 31336262265 | 1 | [None](eighth_3.json) |
| [12](theta7_12.json) | 41610 | −638958524646 | 555198069 | [−393742947, −36439279257](eighth_12.json) |
| [13](theta7_13.json) | −28490 | −301599366 | 301599366 | [None](eighth_13.json) |
| [16](theta7_16.json) | 1122 | 25126137781294 | 149783235656 | [−885182163, −56762698443](eighth_16.json) |

Two admissible scales above one initial class do not give two independent points. On 12 and 16 the two scales differ by the opposite torsion class. The local checks use the same projections as the seventh witnesses except for the sign of $v$ at 43 on entry 12. The verifier tries both signs of $R$ for each requested class. It checks the changed projection on the seventh cover again.

**Why the branch matters.** On 13 the previous model with $k_6=-518$ did not lift. The new inputs [lfour13_7](lfour13_7.json), [dlfour13_7](dlfour13_7.json) and [c5_13_7](c5_13_7.json) keep the initial $\alpha$ but change an earlier lift. The new fifth scale is 2363190. This leaves the earlier files and checks intact.

On 12 and 16 the first locally soluble seventh models had no compatible eighth scale even though the seventh pairing on $U_7$ vanished. The obstruction for a fixed model tests the larger group $U_1$. Searching the first pairing for a change of seventh scale suggested multiplying $-63510$ by $251518865$ on 12 and $-136554$ by $-1656013299$ on 16, then taking signed squarefree representatives. The proof uses only the final equations and their fresh local certificates. A failed search on one model would not justify excluding an initial class.

## Why the signs give the groups

Use the notation of [the filtration calculation](FILTRATION.md). It proves $U_7=\langle B,\alpha,\eta\rangle$ of dimension three and $V_7$ equal to the opposite torsion line. Both torsion lines survive indefinitely. By [Fisher, Theorem 2.1 and Lemma 2.2](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.pdf), the seventh pairing on $U_7$ is alternating with radical $U_8$. Its only independent entry modulo torsion is the one displayed. Hence $\dim U_8$ is one for 3 and 13 and three for 12 and 16. Since $\dim V_7=1$, the dimension $d_4$ of the image of the 16-Selmer group in the 2-Selmer group equals $\dim U_8$. Rational points inject modulo two into this image and account for the torsion line. This proves the rank bounds and explains why the exclusions cover every lift of the initial class.

For clarity, let $M_n=\mathrm{Sel}_{2^n}(F)$. Reduction to $M_1$ has kernel the image of $M_{n-1}$ under inclusion of coefficient groups. The kernel of that inclusion has order two, generated by the Kummer image of the rational point of order two at level $n-1$, since $F(\mathbf Q)[2^\infty]=C_2$. Thus $|M_4|=|M_3|2^{d_4-1}$. Multiplication by eight on $M_4$ factors through reduction to $M_1$ and inclusion back into $M_4$. That inclusion kills precisely the torsion class, so $\dim 8M_4=d_4-1$.

For the negative signs, the rank is zero and the size formula forces $\mathrm{Sha}[16]=\mathrm{Sha}[8]$ by the Kummer sequences. This rules out every higher order. The exact groups in [the earlier table](FILTRATION.md) therefore give the claimed full 2-primary groups. The torsion class splits off in $M_4$ since its reduction is nonzero. For the positive signs there are two cyclic summands of order 16. Their orders account for all but a factor of two in $|M_4|$, giving the other two entries of the table.

## Construction and independent checks

[build_seven_companion.py](build_seven_companion.py) solves the first quadratic-field conic with saved polar vectors. [build_second.py](build_second.py) obtains the second companion by linear algebra on the quartic $C$. In the notation of the fifth model, let $P=P_0+wP_1$, $w^2=W$, and let $\delta$ be the discriminant in its quadratic coefficient field. Take $r^2=d$ and $s=\sqrt{N(\delta)/d}$. The builder works with quadrics

$$
 b=N(L)+sr\,N(Z)+N(R_0)/W,\qquad
 b'=\operatorname{Tr}((\delta+sr)Z\overline L),
$$

where $R_0$ is the earlier cross form. In the graded ring of $C$ it solves $b'Q=bQ'$ for quadrics $Q,Q'$ and reduces a basis $Q_i$ of the four-dimensional projection. The identities $P_1^2+Wb^2=2bP_0$ and $v^2=P/c_6$ give

$$
 y_i=\frac{P_1Q_i/b+wQ_i}{v},\qquad y_i y_j=2c_6 Q_iQ_j/b.
$$

The checker verifies the resulting products directly. It independently verifies the smooth pencil member, tangency, disjointness, norm identities, coefficient support and full-rank character determination of $h$. The quartic-field points and norm solutions are supplied as search witnesses. Finding them for other curves remains a separate computational task.

Run in this directory with Python assertions enabled and the [pinned dependencies](requirements.txt). First reproduce the [earlier checks](NINE.md), including [the opposite pairing on 13](OPPOSITE13.md). Then run

~~~sh
python3 check_local.py dlfour3_1.json dlfour12_1.json dlfour13_7.json dlfour16_1.json
python3 check_seven.py 3 12 13 16
python3 check_last.py 3 12 13 16
python3 direct_eight.py 12 16
python3 test_last.py
python3 bsd_nine.py
~~~

[check_last.py](check_last.py) checks the Hilbert products using both root signs at each active place and invokes [search_eight.py](search_eight.py). Two computations of the local Kummer images and global square classes must agree. The separate [direct check](direct_eight.py) uses Hensel bounds and real intervals to verify the actual lifts for each admissible class. [test_last.py](test_last.py) changes the quartic point, omits a support prime, flips the sign of $h$, deletes a character and alters a cubic coefficient on each row. All twenty corrupted inputs were rejected.

Optional construction replays are `python3 build_seven_companion.py`, `python3 build_second.py` and `python3 rebuild_local.py 12`, replacing 12 by any of the four entries for the last command. They write separate files with a rebuilt prefix. The argument only requires the verification commands.

## Implications for the record and priority

Assume [strong BSD for rational elliptic curves](https://github.com/openai/math/blob/main/history.md#december-25-2026). The root numbers are positive, so the only remaining quadratic ranks are four and six on 12 and 16. At rank zero on the twist, $\#\mathrm{Sha}[16]=256$ and the quotient of the full order by 256 is a square. For the full real Néron period $\Omega_F$ the possible positive values of $L(F,1)/\Omega_F$ are consequently $13\,107\,200\,000\,n^2$ on 12 and $1\,048\,576\,000\,000\,n^2$ on 16 for positive integers $n$. Each lower threshold is four times its 8-descent counterpart. Neither central value has been evaluated here. A certified point of infinite order on either twist would suffice for rank six under the assumption.

The next pairing at level eight vanishes because the opposite space is the torsion line. The next potentially decisive pairing is $\Theta_9$. Entry 12 has the smaller conductor, about $1.32\cdot10^{39}$ versus $2.99\cdot10^{42}$ for 16. This favors 12 for an analytic computation but gives no ranking of the probabilities of rank two.

On 27 December 2026 we checked the [quadratic records](https://web.math.pmf.unizg.hr/~duje/tors/torsquad.html), the [rational input list](https://web.math.pmf.unizg.hr/~duje/tors/z10.html), Fisher's paper and indexed searches for the four radicands. The listed rank-five example is due to Helm and Voznyy over $\mathbf Q(\sqrt{2740223761})$. The rational inputs are due to Elkies (3) and Fisher (12, 13, 16). See [the earlier priority notes](NINE.md) for precedents for this base change. The filtration and higher pairing method are established. We did not locate earlier public calculations of these four seventh pairings. The search cannot establish priority. The contribution here is the explicit arithmetic and reproducible checks.

