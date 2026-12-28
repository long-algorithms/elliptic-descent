# Searching the marked 32-coverings by projection to two quadrics

For each marked lift we searched the height of its projection on a specified model of the fourth stage. **No rational point occurred within the bounds below.** The eight searches concern four marked lifts per twist. They give no rank exclusion. A point projecting to larger coordinates would escape the search.

| Fisher row | All points on the fourth stage | Projections of points on each marked lift | Distinct products of residue sets |
|---|---:|---:|---:|
| 12 | 10⁸ | 3 × 10²⁰ | 4 |
| 16 | 10⁸ | 2 × 10²⁰ | 2 |

Both bounds use the maximum absolute coordinate of a primitive integral vector in the same reduced projective 3-space. The larger bound uses the higher covering as a constraint. It applies only to the specified projection. It is neither a canonical height bound on the twist nor a bound on a parameter of the earlier [quartic search](BOXES.md).

## Model certificates

Take the pair of quadrics F,G from the fourth item of [lfour12_1](lfour12_1.json) or [lfour16_1](lfour16_1.json). In [small12](small12.json) and [small16](small16.json) let L be the change matrix. The old column vector is L times the new one. Each coefficient list uses the lexicographic order of pairs with repetition. [Independent verification](check_small.py) checks that L is invertible and that the substituted old quadrics span exactly the new two-dimensional space over ℚ.

Write D for the discriminant of the archived minimal twist equation. The discriminant of the determinant of the Hessian pencil equals 256 D times the twelfth power of the multiplier in the table. In particular both new intersections are smooth and their models have good reduction at every odd prime used below.

| Row | det L | Multiplier before | After | Largest absolute coefficient before | After |
|---|---:|---:|---:|---:|---:|
| 12 | 2⁶² | 2²⁴ | 1 | 4676946119024 | 202903181 |
| 16 | 22 | 22 | 1 | 3879129875 | 911733345 |

[Construction](reduce_jet.py) searches subspaces modulo a prime, takes their inverse images in the integer lattice and saturates the pencil at that prime. A codimension c change followed by saturation of index p^k lowers the local level by k − c. For these examples strict improvements suffice. Coordinate shears and lattice reduction then lower the coefficient norm. Only the equivalence and discriminant checks are required to use the printed models.

## Why seven primes suffice to filter the searches

Use the first scale and normalization index zero, in the array called original in [the row 12 data](recovery12/marked32.json) and [the row 16 data](recovery12/marked32_16.json). Indices below start at zero. The scales are −393742947 and −885182163 respectively. We use the previously checked [row 12](recovery12/MARKED32.md) and [row 16](recovery12/MARKED32_16.md) towers.

The map from stage ten to stage four is a composition of six alternating degree-two covers and induces multiplication by eight up to sign on the Jacobian. For each lift and prime we exhibit one local point and take its image O on stage four as origin. Every global point on that lift projects modulo p into the coset represented by O plus eight times the finite group. Indeed over ℚₚ the difference from the exhibited point maps to an eightfold multiple. Reduction on the smooth fourth model with the chosen origin is a group homomorphism. This argument needs no assumption of smoothness of the displayed higher equations modulo p.

[The local checker](tower_seeds.py) reads [12](seeds12.json) and [16](seeds16.json). Each witness gives a reduced fourth-stage point and a branch index. The checker lifts the two quadrics by a unit minor, recovers the successive nonzero square roots through the eighth stage and evaluates the same quadratic-field function as the marked descent. It tests the product with the original constant for squareness in the local quadratic algebra. In the split case it checks both components. In the inert case it checks even valuation and square unit norm. It also reconstructs a root via the norm and checks the strong Hensel inequality for the pair of quadratic equations. The minimum excess precision in this last check was 149 across the 56 witnesses. The two tests use the same upstream functions. Branch indices use the PARI root order in the tested environment.

[Finite field arithmetic](reduction_group.py) uses a plane cutting 2A + C + B and a plane cutting B + C + O + S. The two sections are linearly equivalent, so S is twice A with origin O. The first plane contains the tangent at A. The second handles a repeated intersection by tangent membership. Iterating three times gives the required image without computing any elliptic logarithms. [The audit](audit_jet.py) verifies each size independently from the invariant factors of the minimal twist modulo p.

| Row | Primes in order | Numbers of residues per lift | Products per lift |
|---|---|---|---:|
| 12 | 17,149,83,71,353,317,37 | 2,5,5,5,10,10,5 | 125000 |
| 16 | 31,97,79,83,313,41,163 | 3,5,5,5,10,5,10 | 187500 |

For row 16 the products for 0 and 1 coincide, as do those for 2 and 3. The two pairs are distinguished at 83 and 313. The full run repeated the equal products and obtained matching counts. There are 875000 distinct products across the two rows. The coincidences concern only these local restrictions.

## Exhaustive lattice enumeration

[The jet routine](jet_search.py) works in a chart with one coordinate one, a free coordinate t, and an invertible Jacobian minor for the other two coordinates. For q a power of p, fix t modulo q and lift the centre P to precision q³. Write t + qh for the free coordinate. Solve successively for the first and second coefficients A and B of the local parameterization, with free entries 1 and 0. The first coefficient solves the tangent equations. The second has right sides −F(A), −G(A). The unit minor gives uniqueness, including when the quadratic coefficient degenerates. Hence the lifted point is congruent to

    P + qh A + q²h² B   modulo q³.

Undoing the projective normalization only multiplies this vector by a unit. Thus every primitive representative is in the lattice spanned by P, qA, q²B and q³ times the coordinate axes. The search for all fourth-stage points used q = 23⁴ for row 12 and q = 67³ for row 16.

For the [marked search](marked_search.py) use q = p at each of the seven primes. Set M equal to the cube of their product. Sum corresponding generator rows with weights M/p³, and adjoin M times the four coordinate axes. Modulo each p³ only the local rows survive, scaled by a unit. The Chinese remainder theorem gives the full intersection since the coefficients of the rows can be chosen separately modulo each p³.

We compute an integral basis and reduce it by LLL. The code checks determinant preservation and membership of all required generators. For row basis B and v = nB of sup norm at most H, each integer nᵢ has absolute value at most H times the sum of the absolute entries of column i of B⁻¹. The code takes exact rational floors. It enumerates the resulting box up to simultaneous sign and discards nonprimitive vectors. A common divisor of the coefficients also divides v. The final tests use integer evaluation of the quadrics. The [transcript](jet_results.txt) counts primitive candidates before testing the first quadric. None passed even that test.

## Replay and limits

Use the Fisher directory with Python 3, python-flint, SymPy, mpmath and cypari2. The witness checks use the existing tower files. First reconstruct the large omitted intermediates as in the [recovery instructions](recovery12/README.md), including fixed2, short_comp and the rank-two transfer data. Run from this directory with assertions enabled. The model checks, finite image audit and lattice searches can also run separately from the slower upper tower arithmetic.

~~~sh
export PYTHONPATH="$PWD/recovery12:$PWD"
python3 reduce_jet.py
python3 check_small.py
python3 test_jet.py
python3 audit_jet.py
python3 jet_search.py small12.json 23 4 100000000
python3 jet_search.py small16.json 67 3 100000000
for row in 12 16
do
    python3 tower_seeds.py "$row"
    for k in 0 1 2 3
    do
        python3 marked_search.py "$row" "$k"
    done
done
~~~

[Regression tests](test_jet.py) compare with direct primitive enumeration on four other elliptic models, check recovery of known points through the combined lattices and compare doubling images against the Weierstrass group law for 435 finite-field origins. The audit checks all 1800 finite points used to derive the residue sets, including the Taylor equations and lattice determinants.

For background see [Cremona, Fisher and Stoll on minimisation](https://arxiv.org/abs/0908.1741), [Elkies on searching by approximation and lattice reduction](https://arxiv.org/abs/math/0005139) and [Watkins on the p-adic method](https://magma.maths.usyd.edu.au/~watkins/papers/heegner.pdf). This is an application to particular covers. No priority or rank record claim is made.
