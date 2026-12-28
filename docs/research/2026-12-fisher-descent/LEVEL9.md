# Ninth pairing and partial 32-descent on entries 12 and 16

27 December 2026

**Updated status** · [Entry 12 gives sign +1 and four marked lifts](recovery12/MARKED32.md). For entry 16 [the first function is rational](TRACE16.md) and [the second auxiliary quadric is soluble](ISOTROPY16.md). The [scale transport](TRANSPORT.md) works for both rows.

## Original calculation before the marked lifts

**28 December update.** [Entry 12 now has a first half-divisor over a quadratic field on the seventh cover](STAR12.md). The remaining descent and companion are open.

**Both marked ninth signs are open.** The [rank-five record](https://web.math.pmf.unizg.hr/~duje/tors/torsquad.html) stands. In each row the [16-covering](FOUR.md) $x_8$ lies above $\alpha$. A ninth lift exists, but a tenth lift above $x_8$ is undecided. No point of infinite order on either twist is claimed. All completed results below are algebraic.

| Entry | Quadratic radicand | $\mathrm{Sel}_{32}(G)$ for the 2-isogenous quotient | Ninth classes above $x_8$ | Explicit 32-covering classes on $F$ above other fibres |
|---|---:|---|---:|---:|
| 12 | 828680528299 | $C_{32}^2\oplus C_2^3$ | 16 | 16 |
| 16 | 288950584484881 | $C_{32}^2\oplus C_2^5$ | 64 | 16 |

* [Group proof](NINTH.md). Each earlier pair of eighth scales gives the same 16-Selmer class once the intermediate map is forgotten. For a fixed model the ninth scales form a coset of size 32 on 12 and 128 on 16. The class counts in the table follow by dividing by the rational boundary. These are existence and counting results.
* [Explicit 32-coverings](DOUBLE32.md). Four twists and four maps per twist give every lift above $\pm2x_8$ and $\pm2x_8+\delta_{16}(T)$. Their source curves, maps and distinctness are specified. All have order 16. The labels and orientation use [a test at 3](ORIENT6.md).
* [Mixed pairing](MIXED.md). The remaining sign equals the Cassels–Tate value of $x_8$ against a fully specified 2-Selmer class. Only one quadratic-field function on $C_8$ is needed. We supply the [local inputs](LOCAL8.md) for its evaluation and the Hilbert-symbol reduction.
* [Quartic models](QUARTIC9.md) and [the next half-divisors](HALVES9.md). On 12 we found the first normalized tangent and a function $h_{0,M}$ over a quartic field. It supplies one of the two required geometric classes. The next steps are to descend its squareclass on $C_8$, construct the companion for $A_2$, and check support and local products. On 16 all three quartic models are checked, with the first normalized tangent still to be found.
* [Priority check](PRIORITY9.md). The underlying pairing methods are established. This is a set of computations on two specific twists.

For the original twists $F$ the only two possibilities for $\mathrm{Sel}_{32}(F)$ are $C_2\oplus C_{16}^2$ for sign $-1$ and $C_2\oplus C_{32}^2$ for sign $+1$. The former forces twist rank zero and $\mathrm{Sha}(F)[2^\infty]=C_{16}^2$. The latter would give four lifts above the marked $x_8$ and would still permit rank zero. Under the strong BSD assumption, the quadratic ranks still possible on each surviving row are four and six.

## Verification

Use Python with assertions enabled and [these versions](requirements.txt) in this directory. First run the checks through [FOUR.md](FOUR.md). The new checks are

~~~sh
python3 audit_ninth.py --replay
python3 eta_lift.py
python3 test_eta.py
python3 orientation.py
python3 audit_inputs.py 12 16
python3 test_inputs.py 12 16
python3 orient6.py 12 16
python3 double32.py
python3 check_double_inputs.py 12 16
python3 quartic9.py 12 16
python3 test_quartic9.py 12 16
python3 third9.py 12 16
python3 pencil9.py
python3 test_pencil9.py
~~~

The arithmetic checks include 290 comparisons against local PARI symbols, 31 checks of the first Kummer coordinate pair at the chosen places, and 51 negative controls. The 28 local, 12 first-quartic and 11 further geometric corruptions were rejected. Independent review also recovered the first tangent identity on 12 in a quartic power basis and checked line disjointness by a binary resultant. The reviews cover the stated identities and group deductions. They cannot certify either unevaluated sign.

