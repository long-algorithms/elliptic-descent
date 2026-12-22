# Changelog

## Unreleased

- Run a short Python suite on pull requests and ordinary pushes to `main`.
  Reserve the nine full audits for pushes that change `.github/release-candidate`.

- Require manual publication from `main` after all nine audits pass on the
  same commit. Remove the one-time draft recovery arguments used for v0.5.0.
- Test that a conflicting release tag blocks publication before artifact
  downloads or draft changes, including when recovery arguments are supplied.
- Document the [unified descent prototype](docs/research/2026-12-unified-descent/)
  and [square-class certificates](docs/research/2026-11-square-class-certificates/).
  These experiments do not change the released API.

## [0.5.0](https://github.com/long-algorithms/elliptic-descent/releases/tag/v0.5.0) — Curve-level 4-Selmer groups over Q · 2026-11-01

- Add six independent eclib/torsion/rational-quotient audits on installed wheels.
- Compare all named covering classes and sums with rational Kummer-4 classes on four curves.
- Gate publication on exact-head tests, complete benchmark inventories and audited distributions.
- Retain original CI evidence, checksums and source provenance with the GitHub release.

- Add `four_descent` and `DescentSession` for the complete curve-level pipeline.
- Distinguish intermediate completion, full-group completion, certification and assumptions.
- Retain partial ledgers and earlier stages at explicit limits; add typed field-degree stops.
- Reuse arithmetic, quartics, pairing entries, fibre witnesses and immutable class wrappers.
- Add public-API documentation, genuine-Sage integration and work-count benchmarks.

- Implement exact group operations on assembled 4-Selmer classes via geometric
  Galois cocycles and all E[4] coboundaries, not cardinality-only assignment.
- Retain actual covering generators, invariant factors, relations and coordinates;
  check projection, kernel inclusion and doubling on every class.
- Add portable normal-field/covering evidence and all-curve Sage acceptance gates.
  Retain the merged implementation's genuine-Sage and exact-replay regression gates.

- Assemble global 4-Selmer fibres by verified rational 2-torsion actions on relative coverings.
- Retain explicit equivalence matrices, projection, and the actual kernel injection from labelled Selmer-2 classes.
- Check torsion stabilizers, including rational 4-torsion, and preserve partial/conditional status.
- Add independent split orbit tests and portable exact geometry/kernel benchmark replay.

- Compute the labelled Cassels–Tate pairing and its radical from Fisher's quartic formula.
- Retain common-invariant normalization, product square roots and exact local Hilbert-symbol evidence.
- Add direct/basis/model/liftability checks and portable pairing-evidence benchmarks.

- Construct marked binary quartics for every labelled 2-Selmer vector, including arbitrary sums.
- Retain exact conic parametrizations, inverse charts, arithmetic labels and signed Jacobian changes.
- Connect labelled representatives to relative descent without discarding conditional assumptions.

- Compute labelled 2-Selmer spaces using the certified cubic norm kernel and exact local decisions.
- Add arithmetic representatives, basis/model transport, Kummer maps, torsion kernels and exhaustive rational halving.
- Retain explicit partial/conditional outcomes and independent eclib/count and class-coordinate tests.

- Add exact marked Weierstrass models, inverse/composed changes, and target translations.
- Convert cubic presentations explicitly to quartics, retaining branch/infinite points and supplied maps.
- Construct the zero 2-Selmer class as multiplication by two on the original curve.
- Preserve markings through relative descent, Sage normalization and verified imported-map adapters.
- Add the eight-step v0.5 plan, exact regression tests, Sage comparisons and interface benchmarks.

## 0.4.0 — All squarefree degree-four factorization types

- Add exact quartic etale arithmetic and factorwise square-class spaces (PR #5).
- Extend complete relative descent to two irreducible quadratic factors, with
  explicit orientation hypotheses and verified scalar-square transformations.
- Add independent eclib Selmer-cardinality comparisons, locally obstructed
  sources, additional exact tests and type-2+2 benchmark artifacts.
- Extend relative descent to all rational-root patterns with an explicit
  norm-minus-one involution, avoiding double-counted orientations.
- Add exact rational-root/Jacobian identifications, inverse point maps and
  verification of the canonical map against doubling.
- Fix touching rational-root isolation intervals and extend independent eclib
  count checks, regression tests and benchmark artifacts.
- Retain the affine candidate space and verify unique labels, membership and
  dimension/count consistency before reporting complete enumeration.
- Add a release-wide benchmark validator, independent split candidate/class
  enumeration, and tested wheel/sdist packaging with content checksums.
- Full curve-level 4-Selmer assembly, degree-three input conversion and point
  search remain separate milestones; see docs/v0.4.md for the release contract.

## 0.3.0 — Complete relative descent for irreducible quartics

- Assemble an exhaustive norm-pair descent with the rational-scalar quotient
  and both fixed-target orientations; keep the involution quotient explicit.
- Add canonical quartic-to-Jacobian maps and composition of covering maps.
- Add complete real sign decisions and unbounded p-adic decisions on smooth
  models, with exact finite-field elimination and linearized lifting.
- Resolve difficult reductions through verified integral coordinate/equation
  changes; retain independent positive and negative certificate verification.
- Add a fast exact construction audit backed by the published construction
  theorem; retain generic Groebner audits as an independent reference.
- Extend certified primality beyond 64 bits through Sage/PARI.
- Add published positive/empty descents, torsion and quotient-dependency cases,
  tamper/budget tests, end-to-end benchmarks, and reproducible arithmetic exports.
- Document the supported domain, completeness argument, equivalence, and trusted
  arithmetic dependencies. Full curve-level 4-Selmer computation remains future work.

## 0.2.0 — Arithmetic and local foundations

- Add finite-support square classes, exact affine norm equations, explicit norm
  witnesses, and bounded candidate enumeration with a separate exhaustion flag.
- Add optional Sage `K(S,2)` and PARI `ell2cover` adapters; preserve original
  quartic models, maps, proof settings, and class-group contributions.
- Add exact p-adic and real certificates, independent verification, explicit
  unknown outcomes, and a conservative finite good-reduction prime bound.
- Add a candidate-to-local-screening pipeline that never claims complete
  relative descent and never discards unresolved candidates.
- Add arithmetic/local/backend regression tests and dedicated Sage CI.
- Add JSONL foundation benchmarks, proof/scope metadata, and CI artifacts.
- Document support bounds, local correctness arguments, dependencies, and
  outstanding v0.3 obligations.

## 0.1.x — Geometric reference implementation

- Construct candidate quadric intersections from supplied quartic square classes.
- Retain explicit maps and verify exact algebraic identities, projective
  smoothness, and absence of map basepoints.
- Establish conservative status bookkeeping and formal completeness gates.
