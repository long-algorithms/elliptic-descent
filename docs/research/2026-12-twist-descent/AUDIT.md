# Audit, 24 December 2026

## What was checked

* A different mathematical route for E113. Use [Bruin–Hemenway, Theorem B](https://www.impan.pl/shop/en/publication/transaction/download/product/83557), together with (1.3b). In the notation of that paper take alpha squared equal to 1+i and delta = 9-2i+6i alpha of relative norm 113. At zeta=18, i=98, alpha=41 modulo 113 the value of delta is 78. The first test passes and the second has residue 47 with 47^56 = -1 modulo 113. Thus the classes lift once but not twice. This agrees with the isogeny argument. The criterion is confined to check.py.
* E113 replay, rejected tampered factors, a translated and sheared integral model, E17, E41, E337, 571a1, rational order-four torsion, bad prime sets and an unresolved twist (431 model twisted by 217). The last case retains d3 in {0,2}.
* Direct ell2cover agreed on all 128 even twists of the first eight vertices. All 378 pairs in the 28-vertex graph were recomputed separately with fresh initializations. The two C++ programs agreed on the entire 28-vertex histogram and with brute-force kernel counting on 45 small graphs. Python elimination on the 20-vertex prefix agreed with C++. Counts sum to 2^27.
* The first 20 primes give counts 233235, 283617, 7435, 1 at dimensions 0, 2, 4, 6. PARI returned [0,2,4,[]] on the sole dimension-six twist. Among the 30 four-prime subsets of that prefix reaching dimension four, ten gave [0,0,4,[]] and twenty [0,2,2,[]]. Direct descent on the unique dimension-eight twist of the larger graph returned [0,0,8,[]].
* Both (i) a zero upper bound obtained after transferring across a 2-isogeny and (ii) a zero radical after factoring out torsion force the indicated exponents without assuming BSD. The divisibility argument uses the whole primary group. Applying the isogeny just to rational 2-torsion would not suffice.

## Timings

Single Linux workspace, Python 3.12.16, cypari 2.5.7, PARI 2.15.4, g++ -O3. Wall times vary with machine load and PARI initialization. These are observations, with no universal speed claim.

| Task | Time |
|---|---:|
| E113 base profile, 21-run median | 159 ms |
| E113 including the successful quotient, 21-run median | 233 ms |
| First 8 vertices, build + Python nullities | 0.1985 s |
| Same 128 twists, fresh direct ell2cover | 1.545 s |
| First 20 vertices, graph build | 2.16 s |
| First 20, Python sweep / C++ sweep | 3.28 s / 0.081 s |
| All 28, graph build / C++ sweep | 10.82 s / 23.26 s |

The matched eight-vertex measurement is about 7.8 times faster than fresh individual descents. The baseline includes per-twist setup. The 28-vertex times exclude compilation, audit and the expensive peak follow-up. No full direct 28-vertex baseline was attempted. Rebuilding the 378 pairs individually took 2.39 s in another run, so a speedup from shared initialization itself is unsupported. The scaling advantage comes from using quadratically many arithmetic inputs for exponentially many dimensions.

## Trust boundary and related work

This is an algorithmic cross-check by the implementer. It has no independent human sign-off. PARI's ell2cover basis, elltors, pairing rank, and point independence are trusted. Repeating PARI with fresh contexts does not audit the arithmetic kernel. The program checks point membership, consistency and rank bounds. It does not emit a standalone local-solubility or class-group proof. See [PARI ellrank](https://sources.debian.org/src/pari/2.15.2-1/src/functions/elliptic_curves/ellrank), [Gillibert–Gillibert on Kummer splitting](https://www.numdam.org/item/PMB_2019___2_19_0.pdf), [Fisher on higher descent](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.pdf) and [interlace polynomial recurrences](https://mathworld.wolfram.com/InterlacePolynomial.html). The graph argument uses the local results cited in the README. The numerical experiment neither verifies the monograph nor assumes its infinite-tower conclusions. No priority claim is made.

The algorithm does not yet resolve all rational curves, especially those with no rational 2-isogeny and an ambiguous second layer. Searching the graph for rank records needs a further sieve for pairing radicals and independent rational points. An abundance of large Selmer spaces alone can select large Sha instead.
