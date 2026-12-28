# Complete 8-covering fibres for the second inputs on Fisher 12 and 16

We constructed all the locally soluble 2-coverings of each **fixed** fourth model above $\eta$. They give all four lifts of the corresponding 4-Selmer class to the 8-Selmer group. This gives explicit inputs for the 8-by-8 form of [the eleventh pairing](ELEVEN.md),
$$
\Theta_{11}(\alpha,\eta)=\langle x_6,y_6\rangle_F.
$$
Here $x_6$ is obtained by projecting the previous [16-covering](FOUR.md) to its sixth stage, and $y_6$ may be any one of the new lifts. This identity is in additive notation and uses the previously computed positive ninth pairing. **The eleventh sign has not been evaluated.** All calculations below are algebraic.

## Equations

Use the fixed [fourth models](ELEVEN.md) for $\eta$. Write their two quadrics as $Q_1,Q_2$ and their fifth pushout as $f$. For each linked file take the normalizations after adjoining the two indicated square roots in succession,
$$
 Q_1(X)=Q_2(X)=0,\qquad m w^2=f(X),\qquad k z^2=g(X,w).
$$
Here $m$ is in the table. Both $k$ in each file's scales array are admissible. For example, at index zero they are 162110 and 511184090 on row 12, and 1704405570 and 26025150234930 on row 16. They differ by the opposite torsion squareclass $d$.

| Index | Fifth scale on 12 | Fifth scale on 16 |
|---:|---:|---:|
| 0 | [-2795](eta6_12.json) | [-281770352710](eta6_16.json) |
| 1 | [7845565](eta6_12_1.json) | [-3357092488002](eta6_16_1.json) |
| 2 | [734728917](eta6_12_2.json) | [-157783346936094](eta6_16_2.json) |
| 3 | [-18159115](eta6_12_3.json) | [-13243206577370](eta6_16_3.json) |
| 4 | [-13399309302913443](eta6_12_4.json) | [-1182762688691071686](eta6_16_4.json) |
| 5 | [4773533773749](eta6_12_5.json) | [-99272647731864530](eta6_16_5.json) |
| 6 | [50972635805](eta6_12_6.json) | [-2112183994294990](eta6_16_6.json) |
| 7 | [-2062384070019](eta6_12_7.json) | [-25165163589171738](eta6_16_7.json) |

The model contains linear forms $L,Z$, the scalar $d_0$ (field key `d`) and the quadratic form $C$ (field key `cross`) over $K_0=\mathbf Q(\sqrt D)$. The identity $f(L^2-d_0 Z^2)=mC^2$ holds modulo the quadrics. Form $g=N_{K_0/\mathbf Q}(wL+C)/c$, reducing $w^2$ to $f/m$. Here $c>0$ is the common content in the saturated quotients of the quartic and cubic coefficient spaces. The equations are homogeneous with weights $1,1,2$ for $X,w,z$ respectively. [The geometry verifier](check_five.py) reconstructs $g$, checks the identity and certifies that its geometric squareclass has even divisor and is nontrivial by the disjointness and rank tests described there. The two successive covers induce the dual pair of rational degree-two isogenies, so the composite on Jacobians is doubling up to sign. Together with the map on the fourth model this gives an 8-covering of $F$.

The [first branch for row 16](eta6_16_initial.json) with $m=-6853$ had **no** sixth scale. Against the first Selmer class 170, the negative Hilbert symbols occur at 3, 5 and 17. Changing $m$ by squareclass 325682615470 gave the successful index zero. The failed branch cannot exclude the underlying fourth class.

## Why the list is complete

Keep the notation of [NINTH.md](NINTH.md). Fix an index-zero 2-covering over the fourth curve $Y$. Over the algebraic closure its automorphisms over $Y$ are precisely the translations by $F[2]$. Thus the 2-coverings of $Y$ are twists by $H^1(\mathbf Q,F[2])$. At each completion use a point on the index-zero covering and its image as origins. The map becomes doubling, so the soluble twists are exactly the local Kummer image. The locally soluble twists over the fixed $Y$ therefore form a torsor for $M_1$, of size eight.

Quotienting the 2-covering by the rational order-two subgroup gives the intermediate cover $mw^2=f$. The quotient twist is the ratio of the two fifth scales. Its class is the projection $M_1\to U_2$, an isomorphism since the opposite isogeny Selmer group consists of rational boundaries. The eight scales in each column are pairwise distinct modulo squares. Each admits a lift, so the list exhausts the eight twists. Indices $j$ and $j+4$ differ by the class $B$ of rational two-torsion for $0\le j<4$. Forgetting the map to $Y$ kills this difference because $M_1\to M_3$ by coefficient inclusion has kernel precisely that torsion line. Equivalently translation by the torsion point on $Y$ does not change its composite map to $F$. Thus there are four distinct classes over $F$.

In particular **every rational point on $Y$ lifts to one of the eight covers**. Given such a point, take it as origin to identify $Y$ with $F$ and use doubling onto $Y$. That is a soluble 2-covering with the specified point in its image. Retaining just one index from each pair could miss projections.

## Finding a polar section

The [sieve](polar_sieve.py) searches for an isotropic ternary section of the auxiliary nonsingular quaternary form $Q$ over $K_0$. For a trial vector $u$ write $a=Q(u)\ne0$ and $\Delta=\det Q$. If $u^\perp$ is isotropic then locally $Q$ is equivalent to $\langle 1,-1,a,-\Delta/a\rangle$ up to square factors. Its Hasse invariant is
$$
\epsilon(Q)=(-1,-\Delta)(a,\Delta).
$$
This gives a cheap rejection test. The code precomputes the target at primes above $2\Delta$, checks the real signatures and tests the remaining primes above the norm of $a$ only on survivors. At other finite places the integral form is unimodular at odd residue characteristic and both relevant entries are units. Only the exact constructed tangent and the independent geometry checks are used as evidence.

On 12, polar vectors passing the scarce dyadic and 29-adic conditions suggested a sublattice of index 1856. We sampled in it and imposed vanishing of the rational coefficient of $a$ modulo 89. These are search restrictions with no completeness claim. Of 3049 draws, 52 primitive vectors passed the preliminary filter and six reached the final prime checks. The successful vector was $(105,-85,-128,-92)$. On 16 we ordered places by rejection frequency from small samples. Of 2178 draws, 2009 were primitive nonisotropic candidates and one reached the final checks. It was $(-3,-22,18,-4)$. The [builder](build_eta6.py) uses these vectors, then solves the conic and the norm equation by rational trace reduction. Alternate scales reuse the tangent.

## Verification

[The verifier](check_eta6.py) imports no PARI or builder. It checks the fourth models and Kummer coordinates, geometric nontriviality, content, all fifth and sixth scale conditions, and the torsion identifications. The coset calculation uses [local Kummer images and support](check_local.py). At the remaining odd good primes the smooth integral model, even horizontal divisors and primitive contents allow removal of local squares. The normalized covers are smooth with geometrically integral fibres, so local solubility follows from the finite-field bound and Hensel lifting.

In a second check, for **each** $k$ the direct array specifies a fifth point and a bit selecting the sign of $w$. A null point entry reuses the first witness. For residual precision $n$ and valuation $j$ of a chosen three-variable Jacobian minor, the checker requires $n>2j$. Correcting the fifth point changes its coordinates by multiples of $p^{n-j}$. If $b$ clears the coefficients of $g$, the integer $bk(bg)$ represents the squareclass of $g/k$. It is stable modulo $p^{n-j+v_p(bk)}$. Removing an even valuation, the verifier tests a nonzero square modulo $p$ or an odd square modulo 8. It verifies the real sign using rational intervals. Across both rows this checked 464 finite and 32 real cases, counting both scales. The least surplus in the finite precision inequality was 113 on row 12 and 116 on row 16. The [negative controls](test_eta6.py) change the norm identity, dyadic witness, scale, direct projection or root sign separately on each row.

## Searching the fixed fourth models

[The search](eta_residues.py) found no point within the bounds below. Height means the largest absolute coordinate of a primitive integral vector on the fourth model in the stored coordinates. The first two lines cover every rational point on that model. The last two lines cover the projected images of the specified equations alone.

| Row | Indices | Primes | Height | Residue combinations | Primitive vectors tested |
|---|---|---|---:|---:|---:|
| 12 | all eight | 31, 67, 71, 103 | 5 × 10¹⁰ | 300000 | 1050440 |
| 16 | all eight | 31, 41, 83, 113 | 4 × 10¹⁰ | 288000 | 1755538 |
| 12 | 0 | 17, 37, 53, 67, 83 | 2 × 10¹² | 360000 | 917039 |
| 16 | 0 | 19, 41, 79, 83, 97 | 10¹³ | 400000 | 1781981 |

At each chosen good prime we find an origin on the fourth curve by solving both extra equations with nonzero right sides modulo the prime. It lifts by smoothness and Hensel. With that origin the projected points reduce to the doubles on the fourth curve. We compute the doubles by plane sections, check the size against the Weierstrass point count divided by the rational two-torsion size over the residue field, and compare with direct testing of both square equations. Zeros of either right side are treated as ambiguous in the direct test. The group calculation resolves them. The sets agree for the two sixth scales at each index. Across primes we retain a common index and deduplicate identical Cartesian products.

For the full search the distinct products correspond to pairs (0,3), (1,6), (2,5), (4,7) on row 12 and (0,1), (2,3), (4,5), (6,7) on row 16. The [local lattice enumeration](JETS.md) uses exact bounds from an inverse basis for every combination. In all four runs no tested vector satisfied the first quadric. These coordinate bounds do not give a rank exclusion or a canonical height bound on the twist.

## Reproduction

From the Fisher directory use the [same packages as for the fourth models](ELEVEN.md). The first two commands below check the certificates and negative controls without PARI. The search also uses only the verifier dependencies. The final four commands replay discovery and generation with cypari2 and compare all 17 model files with their regenerated bytes.

~~~sh
python3 check_eta6.py
python3 test_eta6.py
for row in 12 16
do
    python3 eta_residues.py "$row"
    python3 eta_residues.py "$row" --first
done
python3 polar_sieve.py
python3 build_eta6.py 12
python3 build_eta6.py 16
python3 build_eta6.py 16 --initial
~~~

The arithmetic uses the [existing higher descent framework](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.pdf). See [the earlier fifth and sixth steps](NINE.md) for the companion construction. The [Zagreb table](https://web.math.pmf.unizg.hr/~duje/tors/torsquad.html) still lists five. Neither a priority claim nor a new rank record follows from this computation.
