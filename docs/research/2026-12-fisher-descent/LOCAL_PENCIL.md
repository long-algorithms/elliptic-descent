# Obstructions for every member of the two residual pencils

**Result.** On each of the two 12-dimensional rational spans in [the six-equation calculation](SIX64.md), no nonzero rational combination of the next two scalar forms has a six-dimensional totally isotropic rational space. Entry 12 fails at each of 3, 7 and 73. Entry 16 fails at 5. The result concerns these specific spans and this maximal-space procedure. It says nothing against the existence of a point on the conics.

## Proof

Take the two independent symmetric matrices $A,F$ constructed in [the checker](local_pencil64.py) from the original ternary section and the archived rows. The code checks equality of their span with the next pencil, invertibility of $A$ and the quadratic minimal polynomial of $A^{-1}F$. Subtract half the trace in this quadratic algebra and clear denominators to get an integral matrix $W$ satisfying $W^2=dI$ with $d$ nonsquare. Its characteristic polynomial is $(X^2-d)^6$. It is self-adjoint for $A$. We seek split members among $A(uI+vW)$.

For any nonzero rational pair $(u,v)$ the multiplier $uI+vW$ is a unit of the quadratic field. Over a completion at $p$ two multipliers in the same square class of the quadratic algebra give congruent forms. Indeed multiplying by $s^2$ corresponds to the invertible variable substitution $s$ by self-adjointness. At all the tested places the quadratic algebra splits. Divide $W$ by $p^a$ so that $d/p^{2a}$ is a unit. With $t$ a square root of that unit modulo $p^2$, the two embeddings evaluate at $t$ and $-t$ to this precision. For a nonsquare unit $n$ choose independently in the two factors a target from $1,n,p,np$. Solve for the two coefficients modulo $p^2$ and restore the scale. This precision distinguishes both valuations and unit square classes. All 16 local possibilities are covered. Rational parameters cannot give a zero component because $d$ is nonsquare over the rationals.

For each representative the checker computes the Hasse invariant using leading principal minors and PARI's rational Hilbert symbols. A second calculation uses trailing principal minors and the odd-prime unit and valuation formula. Nonzero pivots are checked separately in both orders. The two calculations agree on all 64 representatives.

| Entry and parameter | Prime | Hasse invariant −1 | Hasse invariant +1 |
|---|---:|---:|---:|
| 12, 1377 | 3 | 16 | 0 |
| 12, 1377 | 7 | 16 | 0 |
| 12, 1377 | 73 | 16 | 0 |
| 16, 1216 | 5 | 16 | 0 |

For a split form of dimension twelve the Hasse invariant is $(-1,-1)_p^{15}=1$ at an odd prime. A six-dimensional totally isotropic space would force splitting. This proves the assertion. The next search must vary the span itself or use a construction that needs fewer isotropic vectors.

## Replay

After the parent and section audit, with assertions enabled, use the archived opp_plane and quartic_plane files and run each command in the corresponding directory.

~~~sh
python local_pencil64.py 12
python local_pencil64.py 16
~~~
