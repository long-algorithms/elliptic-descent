# Recovering a marked Cassels–Tate pairing from ranks on auxiliary twists

24 December 2026. Research code for elliptic curves over Q. This extends the [graph experiment](README.md) to the first Cassels–Tate pairing on two different families. The calculator returns the full binary matrix in local coordinates, a basis of its radical, a rank upper bound and the abstract 4-Selmer type. No independent points are inferred from the radical.

## Two finite experiments

Start with E given by [1,-1,1,-9,-8]. Fix one row of the following table. Let D be the product of the marked primes. The parameters are D times every subproduct of the first 30 admissible primes in the corresponding transcript. These primes differ between the two experiments.

| Dimension | Marked primes | D | Transcript |
|---:|---|---:|---|
|4|7, 31, 359, 599|46663897|[ct4.json](ct4.json)|
|6|13, 181, 269, 421, 829, 941|207874135925833|[ct6.json](ct6.json)|

Each column below sums to 1,073,741,824. Counts are exact conditional on the stated arithmetic inputs. The upper bound is the radical dimension.

| Rank upper bound | Dimension four | Dimension six |
|---:|---:|---:|
|0|469,762,048|455,081,984|
|2|587,202,560|597,295,104|
|4|16,777,216|21,331,968|
|6|0|32,768|

In both experiments every alternating matrix occurs equally often, by a finite span computation. In dimension six exactly 1 in 32,768 twists survives the rank-six filter. A rank-six search can skip the other 1,073,709,056 twists. These counts describe selected families with fixed 2-Selmer dimension. They give no density over unrestricted twists.

## Reconstruction argument

**Markings.** Use an even set V of n good odd transposition primes with pair products locally square at 2 and the original bad primes. Assume zero initial 2-Selmer and verify the edgeless switching graph as in the [previous argument](README.md). The classes c_i given by the individually switched Selmer structures have the indicated unit ramification coordinates. For every even subset I their sublist is a basis for the Selmer space of the twist by the product over I. This uses the common quadratic refinement and local lines of [Klagsbrun–Mazur–Rubin](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf), §§3–5. In particular c_i and c_j are literally the same cohomology classes for the pair twist and for the full twist. All these curves have the same 2-torsion representation and no rational 2-torsion.

**Admissible directions.** Include infinity, 2, all primes of the original integral discriminant and all marked primes in S. Each new p is 1 modulo 8, a square at every odd place in S and a good three-cycle, tested by irreducibility of the completed-square cubic. Products stay locally square at S. Each new prime has zero local H^1 on the common 2-torsion module, by local duality and the Euler characteristic formula. This keeps the marked Selmer spaces unchanged.

**What transfers.** Write B_I(m) for the Cassels–Tate form on the indicated Selmer classes after the additional twist by m, identifying 1/2 with 1. For i,j in I the difference
```
B_I(m)[i,j] + B_I(1)[i,j]
  = sum over p dividing m of ( B_{i,j}(p)[i,j] + B_{i,j}(1)[i,j] ).
```
Indeed apply [Morgan, Proposition 3.3](https://arxiv.org/abs/2309.02374) to the same two cocycles and the same cochain trivializing their Weil cup product. Global triviality follows by local isotropy and reciprocity. Cocycles are unramified outside S. The cochain can be made unramified there by subtracting quadratic characters of the finitely many offending odd primes, since on inertia its restriction is a character and the wild inertia has odd residual characteristic. At a new prime the Frobenius expression uses only these common data. Twisting does not alter the Weil pairing on 2-torsion. This is the simultaneous change formula used by [Roy van Rijn, Volume IV, Theorem G](https://doi.org/10.5281/zenodo.25601687). No governing-field minimality, Chebotarev realization, asymptotic distribution or higher-layer claim from the monograph is needed.

**Why ranks suffice here.** A binary alternating form on a plane has one bit, half its rank. PARI ellrank returns the pairing rank in its third component. For each p and also 1 record these bits on all pairs in lexicographic order, low bit first, as w(p). Define U(p)=w(p) XOR w(1). The full matrix at mask J is encoded by

    C XOR (XOR of U(p) for p selected by J).

The starting matrix C must be determined separately. Equating C to w(1) would already fail in dimension four, where the two values are 37 and 32. Enumerate the 2^(n choose 2) possible constants. Intersect the sets giving the observed target ranks first at D, then at successive Dp until the constant is unique. An empty intersection is an error and ambiguity is reported if probes run out. In these runs 7 and 16 target ranks isolated constants 37 and 32203, respectively. An arbitrary family need not admit identification. No prediction relies on uniqueness from an assumed probability model.

**Interpretation.** The pairing radical is the image of Selmer-4 in Selmer-2. With no rational 2-torsion, Selmer-2 injects as the kernel of the projection, and doubling is projection followed by injection. Thus radical dimension a gives (Z/4)^a plus (Z/2)^(n-a). A zero radical forces rational rank zero and elementary 2-primary Sha of dimension n, since a class of order four would have a nonzero double in the radical. Positive a gives only an upper bound on rank.

## Computation and search

The expensive input count is (k+1) times binomial(n,2) pair ranks plus the number of target probes, along with the initial graph tests. For k=30 these are 193 and 481 ellrank calls. The current implementation caps n at six. Once calibrated, evaluation XORs selected columns and eliminates a small matrix. The histogram algorithm propagates counts and minimum multipliers over at most 2^(n choose 2) forms, including multiplicities for zero and repeated directions. We do not enumerate a billion global descents.

For record searches solve Ux=C. In dimension six the solution space is a translate of a 15-dimensional binary kernel. [shortlist.py](shortlist.py) uses a Walsh–Hadamard transform to compute for all survivors the heuristic score

    -sum over good primes l <= 100000 of (d/l) a_l(E) log(l)/l,

omitting 2 and all primes dividing the base discriminant or any parameter in the family. Each Legendre symbol on this affine space is a constant sign times a binary character, so accumulate by character index before transforming. The [top ten](leaders.json) are ordered by this score, a truncated prime sum with no certified rank implication. This is a search aid. For background see [Watkins et al. on twist searches](https://pmb.centre-mersenne.org/articles/10.5802/pmb.9/).

The smallest twist with zero pairing in dimension six is 16375359516789937827076333828733273. In base x-coordinates a finite point on the twist requires
```
b(4a^3 - 3a^2 b - 34ab^2 - 31b^3) = d z^2,   x=a/b in lowest terms.
```
The left side is nonzero by irreducibility. Squarefreeness forces rational z to be integral. Thus max(|a|,|b|) >= (d/72)^(1/4), at least 122,804,587 for every six-dimensional zero-pairing survivor. For the highest-scoring twist the lower bound is 730,869,032,903,121,690. This explains the incentive to search on covering curves. It is a bound on the specified coordinate height only.

## Reproduction

Use the same Python and cypari as in the parent README. Run from this directory. The run scripts regenerate the tracked transcripts and shortlist, so use a scratch checkout when comparing them. The in-memory lookup functions assume trusted, validated inputs.
```sh
python run_pairing.py 4
python run_pairing.py 6
python audit_pairing.py 4 --fresh
python audit_pairing.py 6 --fresh
python validation.py 4 124
python validation.py 6 40
python test_pairing.py
python shortlist.py
```

For a single query run
```python
import json
from pairing import evaluate
with open("ct6.json") as stream:
    cert = json.load(stream)
print(evaluate(cert, 0))
```

Rows and radical vectors are bit masks in the marked basis, not indices of PARI quartics. For mask zero in dimension six the radical basis is [19,39]. See [audit and timing details](PAIRING-AUDIT.md).
