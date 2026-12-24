# Audit and benchmark of the pairing reconstruction

24 December 2026. All runs used Linux, Python 3.12.16, cypari 2.5.7 and PARI 2.15.4. See [the mathematical argument](PAIRING.md) for the input restrictions and proofs.

## Independent checks

* A standalone audit script imports neither the reconstruction module nor its descent helpers. It checks the conductor-431 model's discriminant, zero initial Selmer dimension, the marked primes and every pair dimension directly. It checks each new prime by a polynomial gcd rather than the production factorization test. It runs fresh PARI ellrank on every pair observation and every target probe without sharing ellrankinit. All 674 ranks agreed.
* The verifier computes matrix ranks by counting kernel vectors. Its candidate intersection uses translated rank strata. Candidate counts and both final constants matched. It verifies surjectivity by constructing the span and computes the smallest full-lifting twists by a meet-in-the-middle search. The counts agreed with forward dynamic programming.
* [heldout.json](heldout.json) contains [mask, pairing rank] records excluded from calibration. All 128 four-dimensional and 40 six-dimensional direct computations agreed. The first sample uses 124 pairs of directions and masks 7, 21, 45, 63. The second uses the first 40 pairs. These deterministic tests favor small support. Conditional only on the auxiliary increments, **each held-out set independently singles out the same constant** without using the original target probes. Repeating both batches reproduced every entry.
* Direct ellrank on the smallest zero-pairing twists returned [0,4,0,[]] and [0,6,0,[]]. These are inconclusive rank intervals. Neither calculation produced independent points.
* The tests compare all rank tables with exhaustive vector counts and verify the radical dimension, independence and orthogonality on selected matrices. They enumerate the full six-dimensional zero fiber and check its size, minimum and 4-Selmer types. Negative tests cover altered constants, invalid masks and primes, nonempty switching graphs, ambiguity and contradictory observations. All six test methods passed.
* The top ten Walsh scores agreed with direct Kronecker-symbol summation to absolute tolerance 1e-8. Tests also sample every 257th entry at cutoff 200. These checks assess score arithmetic, not predictive power.

An initial negative test passed rank zero as its first observation, which already uniquely determines a form. The solver correctly stopped before the second observation. The corrected test forces a contradiction before uniqueness. The solver stops on identification. To audit unused data run the separate checker.

## Wall times in seconds

| Step | n = 4 | n = 6 |
|---|---:|---:|
| Find directions, verify switching graph and measure pair changes | 10.86 | 36.53 |
| Cumulative through identification | 12.35 | 71.06 |
| Cumulative through histogram and minimum | 12.35 | 73.80 |
| Independent arithmetic and matrix audit | 20.69 | 60.31 |
| Final held-out PARI batch | 42.43 | 60.47 |
| Same batch via already calibrated evaluate, including radical bases | 0.00161 | 0.00053 |

Dimension-six search scores for the 32,768 survivors took 1.53 s excluding direct score verification. Times are observations in a shared workspace with some jobs concurrent. Earlier direct batches took 53.72 s and 48.47 s. The PARI baseline shares twist initialization but also does point search and other work. The amortized method does not return points. On 128 dimension-four queries the full calibration plus lookup already beat the direct batch. On 40 dimension-six queries the calibration cost exceeded the direct batch. No billion-twist direct baseline was run. The histogram aggregates by form. It does not materialize a billion results.

## Limits

Both arithmetic routes trust PARI for Selmer and Cassels–Tate ranks. This is an independent algorithmic cross-check by the implementer, not a second arithmetic backend, separate human review or formal verification. No external claims about ranks rely on analytic estimates. The release code was not changed. The method needs the common markings and local hypotheses in the proof, and the finite calibration may be ambiguous. Its exhaustive search in the space of forms is exponential in the number of matrix entries. There is no general-purpose 8-descent, proof of a rank record or resolution of the unbounded-rank conjecture here.
