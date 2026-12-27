# elliptic-descent

Compute explicit 4-Selmer groups and marked coverings of elliptic curves over
the rationals. The curve-level API returns the labelled 2-Selmer group,
Cassels–Tate pairing, global 4-Selmer classes and their group law. It retains
generators, invariant factors, relations, coordinates and covering maps to
the original curve, together with arithmetic assumptions and evidence.

[Download v0.5.0](https://github.com/long-algorithms/elliptic-descent/releases/tag/v0.5.0)
· [Release contract](docs/v0.5.md) · [Public API](docs/public-api.md)
· [Research notes](#research-notes)

The implementation targets exact descent. General point search, minimization,
Mordell–Weil rank and saturation are outside its scope. Difficult number fields
and local calculations can require substantial time and memory.

## Install and run

Full descent requires SageMath. Download the wheel from the release above and run

```sh
sage -pip install ./elliptic_descent-0.5.0-py3-none-any.whl
```

To reproduce the released source tests, start in a clean checkout of the
[v0.5.0 tag](https://github.com/long-algorithms/elliptic-descent/tree/v0.5.0).

```sh
sage -pip install '.[test]'
ELLIPTIC_DESCENT_REQUIRE_SAGE=1 sage -python -m pytest -q
```

The optional `fast` extra enables exact FLINT acceleration with the same proof
requirements. Python 3.10+ and SymPy suffice for pure geometry, portable
evidence replay and many tests. Releases are distributed through GitHub.

Run the examples with Sage's Python interpreter (`sage -python`).

```python
from elliptic_descent import four_descent

R = four_descent((0, 0, 0, 4, 0), proof=True)  # y^2 = x^3 + 4*x
G = R.require_group(certified=True)
assert G.invariant_factors == (4,)
g = G.generators[0]
assert g.order() == 4 and 4*g == G.zero
assert 2*g == G.include_two_selmer(G.projection(g))
assert R.covering(g.key) is g.covering
print(g.covering.target)  # The user's original elliptic-curve model.
```

## Stages, reuse and certification

`DescentSession` reuses arithmetic contexts, completed decisions and constructed
coverings. `finished` means the requested stage completed; `complete` means the
full group was constructed; `certified` additionally requires unconditional
arithmetic and a fresh evidence check. Verification verdicts are not cached.

```python
from elliptic_descent import DescentSession, DescentLimits

session = DescentSession((0, 0, 0, -1, 1), proof=True)
partial = session.run(limits=DescentLimits(two_selmer_candidates=0))
assert not partial.complete
result = session.run()  # Resume with no artificial candidate limit.
```

Explicit limits preserve partial ledgers; unknown is never silently replaced
by insolubility. `proof=False` retains any number-field assumptions. Later
unconditional work cannot erase an earlier conditional dependency. Sessions
are in-memory workspaces, not durable checkpoints or thread-safe global caches.
See [the public API](docs/public-api.md) for the full status and budget contract.

## Relative descent remains available

The lower-level solver handles every squarefree **degree-four** quartic over Q:

```python
from elliptic_descent import relative_four_descent

R = relative_four_descent((172, -120, 20, 12, -7), proof=True)
assert R.complete and R.certified and R.verify_evidence()
D = R.coverings[0]
print(D.quadrics)
print(D.map_xyz)  # Degree-four map to the specified intermediate quartic.
```

Here `coverings` counts diagrams over a fixed quartic, not global classes over
an elliptic curve. For factor types `4` and `2+2`, both map orientations are
retained; a rational-root involution identifies them in the other three types.
`unoriented_coverings` is the further quotient by the quartic involution.
The curve-level API separately performs the verified rational-torsion orbit
quotient and exact-sequence accounting. See [global fibres](docs/four-selmer-fibres.md)
and the retained [v0.4 relative contract](docs/v0.4.md).

Cubic presentation conversion is explicit through `CubicToQuartic`; a cubic is
not silently treated as a quartic algebra. Singular curves, inexact inputs and
unsupported base fields are rejected.

## Validation and benchmarks

```sh
sage -python benchmarks/four_selmer_group.py --verify > groups.jsonl
python benchmarks/replay_four_group.py groups.jsonl
sage -python benchmarks/independent_mw.py --fixture all
sage -python benchmarks/public_api.py --verify
```

Pull requests and ordinary pushes to `main` run [Quick checks](.github/workflows/quick.yml).
This single Python job has a three-minute timeout. It checks arithmetic,
API contracts, release safeguards and both research examples.

[Marked release candidates](docs/release-publication.md#publishing-a-new-version)
run the full Sage and Python suites, independent comparisons, evidence
replays and distribution audits. Six independently bounded rational quotients check group structure;
four also compare every named covering and sum using rational points and exact
Sage division tests. This is distinct from replaying our own geometric evidence.
Published Magma examples and eclib/PARI comparisons remain in the corpus; no
new live Magma comparison or external mathematical review is claimed.

The [v0.5.0 release](https://github.com/long-algorithms/elliptic-descent/releases/tag/v0.5.0)
includes the wheel, source distribution, checksums, distribution manifest,
audit report and verification bundle. All nine required workflows must pass
on the same commit. See the [audit inventory](docs/v0.5.md#required-final-revision-gates)
and [publication procedure](docs/release-publication.md). Finite tests cannot
establish formal correctness or independently verify every number-field class group.

## Research notes

These experiments are outside the v0.5.0 release. Run the checks
from the repository root with Python 3.10+.

- [Ninth pairing and partial 32-descent](docs/research/2026-12-fisher-descent/LEVEL9.md)
  on entries 12 and 16 give the exact 32-Selmer groups of the 2-isogenous quotients
  and 16 explicit classes on each twist above doubled and translated classes.
  The two marked ninth signs and the rank record remain open for this search.
- [Higher descent on nine quadratic twists](docs/research/2026-12-fisher-descent/NINE.md)
  and the [four seventh pairings](docs/research/2026-12-fisher-descent/FOUR.md) exclude seven candidates for quadratic rank six with torsion
  $C_2\times C_{10}$. Entries 12 and 16 survive with explicit locally soluble 16-coverings.
  The [filtration calculation](docs/research/2026-12-fisher-descent/FILTRATION.md)
  gives seven exact 8-Selmer groups.
- [Seventh pairing on Fisher’s twist](docs/research/2026-12-fisher-descent/THETA7.md)
  computes the obstruction to 16-descent using a locally soluble degree-128 lift.
  The twist by $1646853330721$ has rank zero and 2-primary Tate–Shafarevich
  group $C_8\times C_8$. The original curve has rank four over the quadratic field.
  [Certificate and replay](docs/research/2026-12-fisher-descent/).
- [Amortized Cassels–Tate reconstruction](docs/research/2026-12-twist-descent/PAIRING.md) recovers
  marked pairings on two families of 2^30 twists and ranks candidates for
  point searches. Includes direct comparisons and independent matrix checks.
- [Abstract 8-Selmer bounds and a twist search](docs/research/2026-12-twist-descent/) resolves
  E113 via a 2-isogeny and screens 134,217,728 twists of a conductor-431
  curve using pair data. The prototype trusts PARI and reports unresolved
  bounds when they do not coincide. It does not construct 8-coverings.
- [Unified descent](docs/research/2026-12-unified-descent/) explores fixed
  residual fields and a stopping criterion for the primary exponent of the
  Tate–Shafarevich group. The prototype checks finite modules and synthetic
  profiles. Computing higher Selmer groups and bounding all relevant primes
  remain open tasks in this project.
- [Small-prime certificates](docs/research/2026-11-square-class-certificates/)
  separate rational square classes. The prime bound assumes Dirichlet GRH.
  The exhibited certificate can be checked unconditionally.

```sh
python3 docs/research/2026-12-unified-descent/test_core.py
python3 docs/research/2026-11-square-class-certificates/verify.py
```

## Documentation

- [v0.5 release contract, independent checks and audit](docs/v0.5.md)
- [Public API and certification](docs/public-api.md)
- [Labelled 2-Selmer arithmetic](docs/two-selmer.md), [quartic representatives](docs/selmer-quartics.md) and [pairing](docs/cassels-tate.md)
- [Global fibres](docs/four-selmer-fibres.md) and [exact group arithmetic](docs/four-selmer-group.md)
- [Completeness specification](docs/completeness.md), [development milestones](docs/v0.5-plan.md) and [changelog](CHANGELOG.md)

## References

The references below cover the 4-descent implementation. See the
[**descent-algorithms bibliography**](docs/descent-references.md) for 2-, 3-,
5-, 6-, 7-, 8-, 9- and 12-descent, isogeny descents, arithmetic and software.
The proof and coordinate conventions are in
[the relative-descent documentation](docs/relative-descent.md).

- **S. Siksek (1995)**,
  [*Descents on Curves of Genus 1* (PhD thesis)](https://samirsiksek.github.io/siksek.github.io/papers/phdnew.pdf).
  Geometric foundations of genus-one higher descent.
- **J. R. Merriman, S. Siksek and N. P. Smart (1996)**,
  [*Explicit 4-descents on an elliptic curve*](https://samirsiksek.github.io/siksek.github.io/papers/fourdesc.pdf),
  *Acta Arithmetica* **77**, 385–404. Original 4-descent construction.
- **T. Womack (2003)**,
  [*Explicit Descent on Elliptic Curves* (PhD thesis)](https://johncremona.github.io/theses/womack.pdf).
  Detailed quartic-algebra constructions and algorithms.
- **E. F. Schaefer and M. Stoll (2004)**,
  [*How to do a p-descent on an elliptic curve*](https://mathe2.uni-bayreuth.de/stoll/papers/p-descent-long.pdf),
  *Trans. Amer. Math. Soc.* **356**, 1209–1231.
  Selmer groups, finite support, units and class groups.
- **T. A. Fisher (2008)**,
  [*Some improvements to 4-descent on an elliptic curve*](https://www.dpmms.cam.ac.uk/~taf1000/papers/fourdesc.pdf),
  *ANTS VIII*, LNCS **5011**, 125–138. Less redundant global arithmetic.
- **J. E. Cremona, T. A. Fisher and M. Stoll (2010)**,
  [*Minimisation and reduction of 2-, 3- and 4-coverings of elliptic curves*](https://arxiv.org/abs/0908.1741),
  *Algebra & Number Theory* **4**, 763–820. Small integral models.
- **T. A. Fisher and G. F. Sills (2012)**,
  [*Local solubility and height bounds for coverings of elliptic curves*](https://arxiv.org/abs/1103.4944),
  *Math. Comp.* **81**, 1635–1662.
  Local conditions, maps and point searches (2011 preprint).

## License

MIT. Copyright (c) 2026 Christopher D. Long.
Sage/PARI remain separate dependencies under their own licenses.
