# Local coordinates for the eighth covering

The two locally soluble eighth scales for each row have the following lifts above the chosen seventh-stage projections. The count includes both signs of each nonzero final root.

| Row | Seventh scale | Eighth scales | Finite places | Finite lifts | Real lifts |
|---|---:|---|---:|---:|---:|
| 12 | −638958524646 | −393742947, −36439279257 | 14 | 88 | 8 |
| 16 | 25126137781294 | −885182163, −56762698443 | 15 | 92 | 8 |

The points specify local inputs to a further descent. They give no rational point by themselves. The counts are over the projections in these certificates. No enumeration of all local points is implied.

## Equations

Use the rational seventh-stage coefficients from `check_seven.get` and the normalized pair of sections from `last_char.verify`. Write their associated values as $U,J$, put $K=\operatorname{sf}(A^2-4B)$, and denote their positive rational content by $d$. If the seventh-stage function on the preceding curve is $A_0/V$, the seventh scale is $s$, and the eighth scale is $t$, then

$$
 A_0/(sV)\in\mathbf Q_p^{\times2},\qquad
 R^2=U^2-KJ^2,\qquad z^2=(U+R)/(d V t).
$$

The projection at 43 on row 12 uses the opposite sign of $v$ from the original seventh-stage table. All other projection signs are unchanged. Each eighth scale is tested separately. An omitted sign of $R$ is checked to give a nonsquare for $z^2$ at finite places, or a negative real value.

## Files

Read `adic8_12.json` or `adic8_16.json` as `doc`. Each scalar is an exact pair of integers giving numerator and positive denominator. The four coordinates in `X` are integers. This snippet yields all stored representatives over one projection.

```python
from fractions import Fraction as Q

point = doc["finite"][str(p)]
X = point["X"]
w, v = (Q(*point[key]) for key in ("w", "v"))
for branch in point["branches"][str(t)]:
    R = Q(*branch["R"])
    for pair in branch["z"]:
        z = Q(*pair)
```

The reader `read8.py` exposes `finite_points(i,p,t)` and `real_points(i,t)`. It uses the deeper coordinates at 2 and 3 when present. The minimum certified exponent across both rows, all eighth scales and all finite places is then 447.

The corresponding `margins8_*.json` stores the certified absolute exponents for $X,w,v$ in `base`, then for $R,z$ in each branch. The entry `slack` records the excess in the strong Hensel inequality. A coordinate of exponent $e$ has an exact solution differing from its stored representative by an element of $p^e\mathbf Z_p$. The file `deep8_i_p.json` supplies a higher-precision alternative in `point`, together with its own margins, for $p=2,3$.

| Row | Minimum exponent | Minimum Hensel slack | Minimum exponent at 2 with deeper lift | At 3 with deeper lift |
|---|---:|---:|---:|---:|
| 12 | 340 | 336 | 1171 | 795 |
| 16 | 439 | 441 | 1271 | 800 |

For real data, `real8_i.json` includes a rational bracket for the section parameter. Each coordinate or scalar has a lower and an upper bound, each encoded as an integer pair. The real checker verifies widths at most $2^{-650}\max(1,|l|,|h|)$ for coordinate bounds $[l,h]$.

## Verification

From the directory containing all numbered certificates and checker modules, run

```sh
python audit_inputs.py 12 16
```

The dependencies are the same as for the prior checkers. The arithmetic of the seventh covering is reconstructed anew. Temporary coefficient caches used to generate the witnesses are ignored. The input directory can be specified with `audit_inputs.audit(i, src, path)`, where `src` contains the prior numbered certificates and `path` the new coordinate files.

The finite verifier uses integer polarization to obtain the two gradients. If the smaller residual valuation is $n$ and a Jacobian minor has valuation $a$, it checks $n>2a$. Holding the two other coordinates fixed gives a base solution to precision $n-a$. Error exponents are propagated through sums, products and reciprocals using the ultrametric inequality. For a proposed nonzero root $y$ of $x^2-b$, let $m$ be the smaller of the residual valuation and the known precision of $b$. The checked inequality $m>2v_p(2y)$ gives precision $m-v_p(2y)$. This follows by applying Hensel to the relative equation at 1, including when $y$ is nonintegral. Each successive check therefore holds above an actual lift of the preceding coordinates.

The real verifier first checks an exact sign change on the defining polynomial of the rational section. It then encloses all roots and all lifted coordinates by 4096-bit Arb arithmetic over that entire bracket. The real generator instead uses rational interval arithmetic and integer square roots.

To regenerate coordinates run `lift_adic8.py`, `make_real8.py` and `deepen8.py`, each with arguments `12 16`. For other local depths use `deepen8.deepen(i, depths={p: N})`. The paths to checker modules and numbered certificates must agree with those used for the audit.

Negative controls in `test_inputs.py` perturb the base coordinates, the intermediate roots, the last root and its sign, and remove a branch. All 28 corruptions at 2 and 3 fail verification.
