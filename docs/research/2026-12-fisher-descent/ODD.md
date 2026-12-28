# An odd isogeny check on the Fisher twists

The 5-isogeny Selmer dimensions in the forward and dual directions are **0 and 6** for both entries. This gives information about the Tate–Shafarevich group on the quotient. The two original twist ranks remain between zero and two.

## Replay

Run `python odd_twist.py` with cypari2 from this directory and compare with [the transcript](odd_twist.txt). Certification of the real quadratic class groups can take some time. The input is [the original list](curves10.json), indexed from one. The function `inspect(model,d,ell)` also works for odd primes other than five under the hypotheses below. The local tuples give the prime, quadratic splitting symbol, source Tamagawa number and target Tamagawa number. PARI supplies the curve arithmetic and certified number field computations.

## Bound

Let E over ℚ have a rational point of odd prime order ℓ. Quotient by its cyclic group and twist both curves by the same squarefree d different from 0 and 1. Write φ from F to G for the resulting isogeny and ψ for its dual. Write K = ℚ(√d) and χ for its character. The kernel characters are χ and the cyclotomic character times χ. Exclude (ℓ,d) = (3,−3), so neither kernel has rational fixed vectors.

Let a and b be the dimensions of Sel(φ,F) and Sel(ψ,G). With minimal differentials put t equal to the ℓ-adic valuation of the pullback multiplier of φ. Then

    δ = b − a = ord_ℓ ∏ₚ(cₚ(F)/cₚ(G)) + [d > 0] − t.

Indeed the real cokernel of φ is trivial and its real kernel has size ℓ exactly for positive d. At finite places use the Tamagawa ratio and inverse absolute derivative. Apply the global Selmer ratio formula to φ and invert. See [Bhargava, Klagsbrun, Lemke Oliver and Shnidman, Proposition 2.1](https://arxiv.org/pdf/1904.00116) and [the same authors, Proposition 10.2](https://arxiv.org/pdf/1709.09790).

The normalized Vélu map has leading x coefficient one at infinity. Common twisting preserves that normalization up to sign. For each twisted equation write its discriminant as u¹² times the minimal discriminant. Pullback of the minimal differential to that equation multiplies its differential by u. Thus t is the target valuation of u minus the source valuation. The code checks the scaling of both invariants and that t is zero or one.

By restriction to K and Kummer theory the dual Selmer group lies in the minus part of K*/K*^ℓ. The degree two of K is prime to ℓ. Over good primes away from ℓ the classes are unramified and their valuations vanish modulo ℓ. At nonsplit primes this valuation condition follows from conjugation. For p different from ℓ the local image F(ℚₚ)/ψG(ℚₚ) has dimension

    ord_ℓ(cₚ(F)/cₚ(G)) + [p χ(p) ≡ 1 mod ℓ].

Here χ is zero at ramified primes. The second summand counts the fixed dual kernel dimension. If this image vanishes we can exclude the prime from the support, and all local classes must be trivial there.

Retain in S the split bad primes with possible nonzero local image and ℓ if split. The ambient space with this valuation support has dimension at most

    |S| + [d > 0] + dim Cl(K)[ℓ].

Each split pair allows one independent valuation, and the everywhere divisible valuation kernel is bounded by the units modulo ℓ and ℓ-torsion in the class group via the ideal of an ℓ-th root of the principal ideal. The script uses bnfcertify and does not require GRH. Further independent local tests of rank k on this ambient space reduce the upper bound for b by k. Since a = b − δ, the rank is at most 2b − δ by the two Mordell–Weil quotients. This bound is useful even without a complete description of the local image at ℓ.

## Fisher 12 and 16

| Entry | d | Class group invariants | S | δ | Ambient upper bound |
|---|---:|---|---|---:|---:|
| 12 | 828680528299 | 4,2,2,2 | 3,5,7,73,401 | 6 | 6 |
| 16 | 288950584484881 | 2,2,2,2,2 | 2,3,5,7,47,139 | 6 | 7 |

Both have t = 0. For 12 the lower bound b ≥ δ already gives equality. For 16 the split prime 442271 has Tamagawa numbers 2 and 10 and contains fifth roots of unity locally. Thus its dual local image is zero.

A Pell unit for 16 yields a nontrivial test. In the ordinary square root continued fraction, after k terms the convergent P/Q satisfies P² − dQ² = (−1)^k times the new complete denominator. At k = 919926 that denominator is one. The recurrence evaluates P + Q√d modulo 442271 at √d = 103687, giving 421047. Its 88454th power is 369986, different from one. The unit is anti-invariant modulo fifth powers since its norm is one. This removes at least one dimension, so again b = 6.

## Consequence

In both cases a = 0 forces G(ℚ) = φF(ℚ) and Sha(F)[φ] = 0. Therefore ψG(ℚ) = 5F(ℚ). Also ψ sends Sha(G)[5] into Sha(F)[φ], giving Sha(G)[5] = Sha(G)[ψ]. As F has no rational 5-torsion, the dual Kummer sequence gives

    dim Sha(G)[5] = 6 − rank F(ℚ).

The earlier 2-descent bound of two thus implies at least four dimensions on **G**. This does not produce a rational point on F. No BSD or parity assumption is needed. These computations apply established descent formulas and make no priority claim.
