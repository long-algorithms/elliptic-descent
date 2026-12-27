# Scope and priority of the ninth-stage calculation

Checked 27 December 2026. See [the original candidate list](SCREEN.md), [the earlier priority check](NINE.md) and [the seventh pairings](FOUR.md) for attribution of the inputs and earlier steps.

## Record and comparison

[Dujella’s quadratic torsion table](https://web.math.pmf.unizg.hr/~duje/tors/torsquad.html) lists rank five for $C_2\times C_{10}$ over $\mathbf Q(\sqrt{2740223761})$, credited to Helm and Voznyy. The supplied screenshot of Dujella’s 27 December announcement reports a final point of height about 12384 found by 64-descent. The table cites personal communications. It does not document the algorithm, publish a ninth pairing on the two twists here, or justify inferring how the point was found from the size of its height.

The [explicit lifts](DOUBLE32.md) here concern doubled classes and their translates. Our rows 12 and 16 are base changes of [Fisher’s rational examples](https://web.math.pmf.unizg.hr/~duje/tors/z10.html) to different fields. The [group calculation](NINTH.md) determines the abstract 32-Selmer groups of the quotients and counts lifts. Neither those groups nor the mixed-pairing inputs exhibit a point of infinite order on either twist.

## Prior methods

* [Fisher, *Higher descents on an elliptic curve with a rational 2-torsion point*](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.pdf), Theorems 2.1 and 3.1, Lemma 2.2 and §§3–4, supplies the filtration, adjointness and image criterion, and the pushout method. Its abstract pairing theory applies at arbitrary depth.
* [Fisher, Schaefer and Stoll, *The yoga of the Cassels-Tate pairing*](https://www.mathe2.uni-bayreuth.de/stoll/papers/yoga.pdf), §4 and Theorem 6.3, explicitly treat the pairing of an $n$-Selmer class with a 2-Selmer class using functions on the $n$-covering, attributing this generality to Swinnerton-Dyer. The [mixed formula](MIXED.md) specializes this construction to $n=16$ and a quadratic algebra factor.
* [Morgan and Smith, *The Cassels–Tate pairing for finite Galois modules*](https://arxiv.org/abs/2103.08530), Theorem 1.3, Example 1.4, Definitions 3.2 and 3.8 and §6.1, give a general construction with cochains. The exact sequence $0\to F[2]\to F[32]\to F[16]\to0$ with Kummer local conditions gives the same lifting obstruction. The alternative grouping uses $F[4]$ and $F[8]$ at the ends. This supplies a theoretical route even without explicit divisor functions. Computing the requisite global and local cochains is a separate task.
* [Shukla and Stoll, *The Cassels-Tate pairing on 2-Selmer groups of elliptic curves*](https://arxiv.org/abs/2302.01640), give an explicit treatment from the Albanese–Albanese definition for two 2-Selmer inputs.

## Search limits

The web and literature searches included the two radicands 828680528299 and 288950584484881, exact coefficients of the rational inputs and twists, the reported rank-five radicand, the names Helm, Voznyy and Fisher, and combinations of “32-descent”, “64-descent”, “higher Cassels–Tate”, “cochains” and “elliptic curves”. We did not locate public evaluations of the ninth pairing or explicit 32-coverings above the marked classes of either twist. This search can miss private calculations, alternate models and unindexed records. No priority is claimed for a method, for descent to a given depth, or for a rank record.
