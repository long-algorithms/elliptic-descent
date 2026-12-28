# Fisher 12 · Four lifts of the marked class

On each of the two eighth models the ninth sign is $+1$. Four 32-Selmer classes lie above the marked 16-class. The two models represent the same class at level 16, so the four lifts are counted once. This uses the earlier geometric identifications and [Selmer group argument](../NINTH.md). No analytic hypothesis enters. Local solubility gives no non-torsion rational point on the twist. The quadratic rank is still bounded between four and six.

## Equations and data

Use the marked 16-model of [FOUR](../FOUR.md) with the specified eighth scale. Set $r^2=828680528299$ and take $a$ from [the final quadratic function](BAR2_12.md), evaluated by [mixed12.value](mixed12.py). Choose one pair $(c_0,c_1)$ from **original** in [marked32.json](marked32.json), indexed first by the signed scale and then by the normalization index. For $a=a_0+a_1r$, take the smooth projective normalization after adjoining

$$
 X^2+dY^2=c_0a_0+d c_1a_1,\qquad 2XY=c_0a_1+c_1a_0.
$$

Work initially away from zeros and poles. These are equations in a tower. The file gives four choices per presentation. The field **constants** instead refers to the rescaled function $m h a$. Using those constants directly with $a$ changes the problem.

## Removing residual primes

The [vertical calculation](SIGN12.md) gives an integral ideal $D$ with the parity of $ma$ off the stored set. For each residual prime $q$, [the bridge](lift_input12.py) verifies a primitive solution $x^2-dy^2=nz^2$ with $|n|$ equal to $q$ after removing stored primes. Check that $q$ splits and occurs once in the ideal norm. Choose $\epsilon$ so that $x+\epsilon yr$ vanishes at the prime of $D$ over $q$. This is checked on both ideal generators. The column labelled root gives $r$ modulo that prime.

| Scale | Index | $q$ | Root | $\epsilon$ |
|---:|---:|---:|---:|---:|
| −393742947 | 0 | 25793 | 20892 | −1 |
| −393742947 | 1 | 1780201 | 1733516 | +1 |
| −36439279257 | 0 | 107 | 32 | −1 |
| −36439279257 | 1 | 97 | 38 | −1 |
| −36439279257 | 1 | 36497 | 35946 | +1 |

Take $h$ to be the product of the indicated elements for a row and index. Primitivity excludes simultaneous divisibility in both split components and excludes inert divisibility. Away from the stored set and $q$, the norm has even valuation, so all such orders of each element are even. At $q$ its order is one at the required prime and zero at the conjugate prime. Thus $mha$ needs only the [base system](LIFTS12.md), even for the last normalization. This works without adding local variables at either 97 or 36497.

| Scale | Index | Target | Obstruction bits | Four masks |
|---:|---:|---|---|---|
| −393742947 | 0 | 3b82b9 | 000 | 819ea3 a1ce22 c09780 e0c701 |
| −393742947 | 1 | b380a0 | 000 | 819e00 a1ce81 c09723 e0c7a2 |
| −36439279257 | 0 | a72ec1 | 000 | 96c64c b696cd d7cf6f f79fee |
| −36439279257 | 1 | 262cf5 | 000 | 964feb b61f6a d746c8 f71649 |

The base matrix has nullity three. Quotient by the rational torsion line gives four solutions. Each constant is multiplied by $mh$ with denominators cleared by a rational square. Within each scale every choice in one normalization agrees with exactly one choice in the other modulo squares and $2A-2sr$. No identification by matching array indices is assumed.

## Scope of the independent calculation

[The standard Python checker](audit_marked12.py) reads the original constants and [96 local values](branches32.json). It tests actual membership by enumerating the entire local Kummer image using the probes, without using the Hilbert matrix or the norm square-root algorithm of the bridge. It verifies the probes and their independence. At split primes it checks both components separately. At ramified primes of even norm order $k$ it multiplies by the $k$th power of the conjugate uniformizer divided by $p^k$. This removes the valuation by a square. Dividing by $p^{k/2}$ alone can change the class. At 2 the uniformizer is $1+r$. Unit squares modulo 8 suffice by Hensel since the valuation of 8 is six and twice the valuation of 2 is four.

For an integral pair $g$ the saved finite residue uses $v_p(Ng)+1$ digits at odd primes and $v_2(Ng)+3$ at 2. Dividing the error by $g$ then gives a multiple of $p$ or 8 respectively. Real pairs encode signs only. To compare global classes the checker uses that a square root of an integral element belongs to $\mathbf Z[r]$ and tests both signs of its norm.

There are $96\cdot 2\cdot 4=768$ memberships. They all passed. Altering a real branch and changing the first coefficient of one original constant were each detected in separate negative controls. The independent check starts from these local values. The full [replay](README.md) regenerates them, checks the constant arrays exactly, and includes the earlier ideal calculation. Neither test independently reproves the geometric identifications of the preceding stages.
