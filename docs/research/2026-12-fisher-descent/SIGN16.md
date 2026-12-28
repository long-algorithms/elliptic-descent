# Fisher 16 · Ninth Cassels–Tate pairing

On the twist with $d=288950584484881$ both eighth models give
$$
 \Theta_9(1226417483,26093989)=+1 .
$$
They have opposite products over the stored places. The vertical correction is essential. By [the Selmer calculation](NINTH.md) this gives $\mathrm{Sel}_{32}(F)\simeq C_2\oplus C_{32}^2$ and gives [four explicit lifts above the marked class](recovery12/MARKED32_16.md). It does not prove positive twist rank. We use the earlier covering, filtration and mixed-pairing arguments. No BSD, GRH or finiteness of Sha is needed.

## Local evaluations

Use $a=\overline{b_Z h_2/h_0}$ from [the quadratic descent](BAR2_16.md) and $\Delta=563838205569626603+11277025958r$ from [the mixed formula](MIXED.md). The [stored inputs](LOCAL8.md) passed the audit on 16 places. The set $\mathcal S$ consists of infinity and
$$
 2,3,5,7,11,17,23,47,59,61,89,139,2069,5981,442271.
$$
Each model has 46 finite and four real branches. [The evaluator](mixed16.py) checks the identities on each branch, propagates absolute precision and uses the mixed square-stability inequality. At infinity Arb bounds exclude zeros and $\Delta$ is positive at both embeddings. At 3 the deck translations identify $T_2$ for all eight ordered comparisons. Take only one symbol per scale and place after checking agreement on the other branches.

| Scale | Negative places in the stored set | Stored product | Outside product | Ninth sign |
|---:|---|---:|---:|---:|
| −885182163 | 2, 7, 59, 139 | +1 | +1 | +1 |
| −56762698443 | 139 | −1 | −1 | +1 |

## Vertical orders

Use the proof for [entry 12](recovery12/SIGN12.md#computing-good-vertical-orders) with $k=14595$, $j=1226417483$ and the current theta7 data. We give the specialization to fix the signs and the scope of the ideal argument. Work at the generic point of a good fibre outside $\mathcal S$. The connected prime-to-characteristic coverings extend, after strict henselization and choice of origins, as isogenies of good curves. The valuation is invariant under their deck transformations. For any involution the order of a sum of an invariant and an anti-invariant part is the minimum of their orders since both projections are integral.

For the normalized trace section $V_i(W)=(W\xi+W'\xi')/(\lambda\xi+\lambda'\xi')$ take the product under relative sign change. Twice its valuation is the valuation of the imaginary coefficient of $(W\xi)^2$ minus the corresponding valuation for $\lambda$. For models 0 and 1 the mixed product changes sign with the seventh coordinate. For model 2 the mixed product has square on $D_2$ and is not invariant. Invariance would force the even part of $F_2/w$ onto $C_4$ despite the term $f_2/w$ with $f_2$ nonzero modulo the quadrics. The code checks this last condition. The two coordinate blocks have opposite involution signs. Squaring their respective terms and taking the minimum computes four times the trace valuation. For the companion block use the transfer quadrics, with the factor two in model 2. The computation uses saturated coefficient quotients by the two defining quadrics, via unimodular Hermite transforms. Their ranks are unchanged on good complete-intersection fibres.

Write $V_0+uV_1$ for the imaginary coefficient of the scaled first function before its last trace as in [TRACE16](TRACE16.md). The involution reversing $b_Z$ gives
$$
 4v(h_0)=2v(k)+\min(4v(V_0),4v(V_1)).
$$
Here $u$ is a unit at the generic point. The eight linear equations defining $V_0$ are checked for consistency. For the second function take the $\epsilon$ coefficient of $\lambda_1 H$ in BAR2_16, say $V_2+V'_0/b_Z$. Reversing $u$ fixes $H$ and negates $T_*$. Hence
$$
 4v(b_Zh_2)=2v(q)+\min(4v(V_2)+2v(2f/\alpha),4v(V'_0)).
$$
This uses $T_*^2=N(\lambda_1H)$, so the change of sign inside the section identity compared with row 12 does not alter this formula. Compute the order of $f$ from the four normalized theta components as the denominator is primitive. Subtract the first order and conjugate to get [the ideal](vertical16.py) $I$ with $v(I)=4v(a)$ off $\mathcal S$.

## Two normalizations

Work in $\mathbf Z[r]$ away from 2. Its index in the maximal order is two and 2 belongs to $\mathcal S$. [The reduction](finish16.py) takes fourth roots of the prime-to-support diagonal factors of the triangular ideal basis and checks the result by ideal multiplication. For each of two short multipliers $m$ it verifies that $D$ is integral and $m^4 I/D^4$ is trivial off $\mathcal S$ by checking denominators and determinant. Thus the valuation of $ma$ at good local points has parity given by $D$, since the horizontal divisor is even. The norm of $\Delta$ has only one prime outside $\mathcal S$, namely $2591^2$ as a factor. Its two coefficients are coprime at 2591, so the valuation is even there as well. At the residual primes $\Delta$ is a unit.

Compute the resulting residue characters and remove the multiplier by Hilbert reciprocity. [Direct evaluation](residual16.py) at one smooth lifted point per residual prime also gives norm valuation one and the same characters. The direct tests use exponent 80 with 64 digits retained after root extraction. They supplement the all-prime calculation.

| Scale | Index | Norm of $D$ | Residual primes and signs | Product for $m$ on $\mathcal S$ | Outside product |
|---:|---:|---:|---|---:|---:|
| −885182163 | 0 | 14992271 | 2141753 (−) | −1 | +1 |
| −885182163 | 1 | 13665936 | 284707 (+) | +1 | +1 |
| −56762698443 | 0 | 1731255 | 211 (−), 547 (−) | −1 | −1 |
| −56762698443 | 1 | 3029800 | 15149 (+) | −1 | −1 |

## Replay and scope

After [the function checks](BAR2_16.md), run from this directory with assertions enabled. See [the full output](ninth16.txt).

~~~sh
python3 audit_inputs.py 16
python3 ninth16.py
~~~

The [Zagreb table](https://web.math.pmf.unizg.hr/~duje/tors/torsquad.html) lists five for the torsion category. Searches for the radicand and pairing arguments did not establish priority. The two X feeds were unavailable for confirmation. See also [the prior review](PRIORITY9.md) and [Fisher's higher descent](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.pdf). No novelty or record claim is made.
