# Fisher 16 · Four explicit 32-lifts of the marked class

The [ninth sign](../SIGN16.md) is positive and the four predicted classes have been constructed. The two eighth models are [isomorphic presentations](../TRANSPORT.md) of the same 16-class. Count four lifts in total. No non-torsion twist point has been certified.

## Equations

Use the eighth covering of [FOUR](../FOUR.md) and the function $a=\overline{b_Z h_2/h_0}$ from [BAR2_16](../BAR2_16.md), evaluated by [mixed16.py](../mixed16.py). Put $r^2=d=288950584484881$. Read the field **original** in [marked32_16.json](marked32_16.json), indexed by the eighth scale and normalization index. For each pair $c_0,c_1$ and $a=a_0+a_1r$ take the smooth projective normalization after adjoining
$$
 X^2+dY^2=c_0a_0+dc_1a_1,\qquad 2XY=c_0a_1+c_1a_0 .
$$
These equations describe the covering as a tower, initially away from zeros and poles. The field **constants** instead applies to the rescaled function $m h a$. The [Selmer group calculation](../NINTH.md) bounds the fibre above the marked class by four.

## Support and linear solve

For each normalization in [the vertical audit](../SIGN16.md) let $m$ be its multiplier and $D$ its residual ideal. At every extra prime $q$, the [bridge](lift_input16.py) verifies a primitive conic solution $x^2-dy^2=nz^2$ with $|n|$ equal to $q$ after removing factors in the stored set. It selects $x\pm yr$ by checking both ideal generators at the required root of $d$ modulo $q$. This term has order one there and zero at the conjugate prime. At other odd primes outside the set, primitivity excludes simultaneous vanishing at conjugates and the norm has even valuation. The product $h$ of these terms therefore gives even orders for $m h a$ off the stored set.

| Scale | Index | Extra primes with selected roots | Target in hex | Obstruction bits |
|---:|---:|---|---|---|
| −885182163 | 0 | 2141753 → 1539950 | 14b677f | 000 |
| −885182163 | 1 | 284707 → 58191 | 193c756 | 000 |
| −56762698443 | 0 | 211 → 162 and 547 → 409 | 1129089 | 000 |
| −56762698443 | 1 | 15149 → 11676 | 1d899ed | 000 |

The [25-column matrix](AUDIT_LIFTS.md#entry-16) has rank 22. Quotienting by the rational torsion line gives four choices. Clear denominators in the rescaling by a rational square. For each scale, every original constant from one normalization agrees with exactly one from the other modulo squares and the torsion class $2A-2sr$. Array order is immaterial.

## Replay

Use the parent Fisher directory with assertions enabled. Follow [the function checks](../BAR2_16.md), then run

~~~sh
export PYTHONPATH="$PWD/recovery12:$PWD"
python3 audit_inputs.py 16
python3 ninth16.py
node recovery12/lift16.cjs
python3 recovery12/lift_input16.py
python3 recovery12/audit_marked16.py
~~~

See the [sign log](../ninth16.txt) and [lift log](marked16.txt). The bridge checks agreement with both stored JSON outputs. [Independent standard Python arithmetic](audit_marked16.py) enumerates the local Kummer images and tests all four classes, both normalizations and both models at [100 stored branch values](branches32_16.json), giving 800 membership tests. At 2 the algebra splits because $d\equiv1\bmod 8$. The checker lifts a root of $d$ one bit at a time to precision $v_2(N)+3$ for the integral norm $N$, then tests both factors separately. It also checks distinctness and agreement modulo torsion. This audit uses the stored function values. It does not independently derive the covering geometry or prove global solubility.
