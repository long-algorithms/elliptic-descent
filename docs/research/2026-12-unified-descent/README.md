# Unified descent: residual-field reduction, exact primary exponent certificates and arithmetic tensor effectivity

Christopher D. Long research program — working note, 21 December 2026.
This is a research prototype, not a new release of elliptic-descent or an originality claim.

## 1. Scope and source audit

The existing long-algorithms/elliptic-descent v0.5.0 is a reference implementation for complete marked 4-Selmer groups over Q. Its docs/two-selmer.md explicitly says it enumerates the norm kernel; docs/four-selmer-fibres.md notes that repeated descents of all image classes are expensive. The November square-class note provides conditional small-prime separation for rational square classes, and does not certify arbitrary class groups.

A guiding methodological principle, drawn from our research review, is to compare the same tensor with a common local frame and not assume that the existence of a finite exceptional set gives a tractable enumeration. These are directly relevant to quantitative Sha finiteness; no shortcut from a period-relation bound to a Sha exponent is established.

Primary literature:
- Cremona, Fisher, O'Neil, Simon and Stoll, [Explicit n-descent III](https://arxiv.org/abs/1107.3516), Theorem 2.2 (general finite Selmer algorithm given class/unit groups). Beware that the unordered-pair construction has large fields.
- Schaefer and Stoll, [How to do a p-descent](https://www.mathe2.uni-bayreuth.de/stoll/papers/p-descent-long.pdf).
- Fisher, [Some improvements to 4-descent](https://www.dpmms.cam.ac.uk/~taf1000/papers/fourdesc.pdf), generator/group-law amortization.
- Swinnerton-Dyer, [2^n-descent for all n](https://doi.org/10.1112/jlms/jds063), established fixed-field 2-power method. This pass retrieved the abstract, not the full paper: do not claim a stronger result than it.
- Étienne, [An algorithm to compute Selmer groups via resolutions by permutation modules](https://arxiv.org/abs/2504.13506), general finite Galois module framework.
- OpenAI, [Finiteness of Tate–Shafarevich groups](https://github.com/openai/math/tree/main/preprints/Finiteness-of-Tate-Shafarevich-groups-of-abelian-varieties-over-number-fields-December-19-2026), source build/main.tex retrieved from GitHub, blob SHA 3b3f90d44fd6e929c9b0eba93b8d7a18e15f6c52.
- OpenAI, [Arithmetic tensor geometry](https://github.com/openai/math/tree/main/preprints/Arithmetic-tensor-geometry-December-11-2026) and [simultaneous adelic comparison](https://github.com/openai/math/tree/main/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026).
- OpenAI, [BSD rank equality over Q](https://github.com/openai/math/tree/main/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026). Rank equality, not full leading-term BSD in general.

The OpenAI inputs are recent reported proofs, not independently reverified here. All elementary reductions below are proved without these inputs; their termination consequences invoke Sha finiteness explicitly.

## 2. Exact p-primary exponent from sizes alone

Let A/K be an abelian variety over a number field; S_k = Sel_{p^k}(A/K), T_k = A(K)[p^k], G = Sha(A/K)[p^infty], with S_0 and T_0 trivial. Set

    h_k = log_p(|S_k| / |T_k|),  h_0 = 0,
    d_k = h_k - h_{k-1}.

The finite Kummer exact sequence and the structure of the finitely generated group A(K) imply

    h_k = k*r + log_p |G[p^k]|,
    d_k = r + dim_Fp(G[p^k] / G[p^{k-1}]).

The quotient is killed by p. Multiplication by p gives an injection of the next quotient into it, so d_k is nonincreasing.

**Stopping theorem.** Given a proved rank lower bound L, if any d_k = L then rank r = L and p^{k-1} kills the whole p-primary Sha. In fact d_k = r forces G[p^k] = G[p^{k-1}]; an element of order at least p^k would have a multiple of exact order p^k, contradiction. If k_0 is the *first* level with d_{k_0}=L, the exact exponent is p^{k_0-1} (including the zero group, exponent 1). If a later level stops after the rank lower bound is improved, retrospectively check the earlier slopes. No finiteness assumption is required for a successful certificate.

**Reconstruction.** The number of summands Z/p^j in the finite p-primary group is d_j-d_{j+1}, j<k_0. Thus consecutive Selmer orders and rational torsion orders alone recover the full abstract primary Sha group, when a certificate is obtained. For elliptic curves the finite Cassels–Tate pairing implies paired invariant factors; this is a useful additional consistency check, not assumed for arbitrary polarized abelian varieties.

**Termination.** Enumerate rational points while computing successively deeper full Selmer orders. Certify independent points using height Gram determinants with rigorous error bounds (or another exact method). Dovetail the two tasks. Once G is finite, d_k stabilizes at r. Point enumeration eventually supplies L=r. Hence the process terminates for each specified prime if the reported new finiteness theorem holds. Over Q one may instead use the reported BSD rank theorem with certified nonzero Taylor coefficients and independent points. This avoids proving a derivative vanishes.

This gives an algorithmic effective primary exponent, not a fast a priori bound. Arbitrarily long plateaux above r are possible: G=(Z/p^N)^2 gives d_1=...=d_N=r+2. A finite specified set of primes is tractable in principle. Computing the full exponent by looping over every prime is NOT a terminating algorithm without an effective bound on the prime support.

Priority: Kummer size identities and primary invariants are standard. The OpenAI Sha paper itself states its stabilization corollary for image maps, at source label cor:stabilize. This size-only stopping scheme is a useful implementation consequence, not claimed as previously unknown mathematics.

## 3. Fixed residual field and universal finite quotient

Fix p, a number field K, A/K of dimension g, and S containing bad reduction, primes over p, and archimedean places. Let F=K(A[p]) and let G_K,S be the Galois group of the maximal extension unramified outside S. F is in that extension by good reduction away from p. Write H=Gal(K_S/F), and let N be the kernel of the maximal pro-p quotient of H. N is characteristic in H, hence normal in G_K,S. Let Gamma=G_K,S/N and Pi=H/N.

For each k>=1 put M=A[p^k] as a free Z/p^k-module of rank 2g. The H-action on M is congruent to identity modulo p, so its image is a p-group. For a continuous cocycle c, the homomorphism

    h -> (c(h),rho(h))

takes H to the p-group M semidirect (1+p Mat_{2g}(Z/p^k)). It kills N by the definition of the maximal pro-p quotient. Thus every cocycle on G_K,S, and the action itself, factors through Gamma. Coboundaries do too, giving an exact H^1 identification by inflation.

This is a fixed residual-field *profinite presentation reduction*, not yet a bounded-degree number-field arithmetic algorithm. The rank of Pi's Frattini quotient is finite: class field theory identifies its dual with unramified-outside-S characters of degree p, computed by a finite ray class group of F. By the pro-p Burnside basis theorem, Pi has a fixed finite generating set, of cardinality d. Adding lifts of a finite generating set of Gal(F/K), Gamma has a fixed number D of topological generators. A cocycle is determined by at most 2gD coordinates over Z/p^k, independent of k. The difficult data are the relations and local restrictions, not the number of global cocycle variables.

**Finite quotient lemma.** Let Pi_1=Pi and Pi_{i+1}=closure(Pi_i^p [Pi,Pi_i]). In the semidirect target define P_i to consist of pairs (x,U) with x divisible by p^{i-1} and U congruent to I modulo p^i. Then [P_1,P_i] is contained in P_{i+1} and P_i^p is contained in P_{i+1}. This follows by reducing the matrix products and translation components modulo p^{i+1} and p^i respectively; for powers use sum_{j=0}^{p-1} U^j x, which is divisible by p^i. The filtration ends with P_{k+1}=1. Hence any cocycle/action factors through G_K,S modulo the pullback of Pi_{k+1}. That quotient is finite since Pi is finitely generated.

An effective, though costly, construction uses F_0=F, then F_{i+1} the maximal elementary abelian p-extension of F_i unramified outside primes above S. Every F_i is Galois over K by characteristic construction. The Frattini iterates lie inside the lower p-central terms, so after k steps F_k contains the finite quotient needed above. Class field theory supplies F_{i+1} via the p-quotient of an appropriate ray class group: at finite places v dividing p use conductor exponent 2v(p)+1 (Hensel gives 1+m^{2v(p)+1} among pth powers); at other places in S exponent 1 suffices; include real places for p=2. This constructs a common finite quotient for all cocycles, not a separate torsor field per class. It may be huge and requires class groups of fields of increasing degree. It does not solve Swinnerton-Dyer-style fixed-degree arithmetic for p>2.

If the group presentation and matrix actions are known, a relation word supplies linear equations in generator cocycle values: c(uv)=c(u)+rho(u)c(v), c(s^{-1})=-rho(s)^{-1}c(s). Coboundaries are the image of the stacked matrices rho(s)-I. Every relation is linear, including local Kummer membership expressed by linear restrictions and auxiliary variables. If relations in a finite presentation are available, no class enumeration is needed. With infinitely many relations there EXISTS a subsystem with at most 2gDk strictly decreasing kernel cuts (finite module length); this does not supply an algorithm to identify a complete subsystem. A finite group can be given a complete finite presentation, e.g. its Cayley multiplication relations. Restriction to decomposition groups and comparison with independently computed local Kummer images gives the Selmer subgroup. Inflation to the absolute local group is injective in H^1 for the quotient through which the action factors; compare actual Kummer images, not a guessed local cocycle kernel.

The genuine fixed-field target is now precise: produce effective relation and restriction data through every k while all global class/unit computations stay in a finite set of fields chosen independently of k. The tower proof by itself does not do this. A certified presentation of the relevant maximal pro-p group, including effectively evaluable relators and local embeddings, could achieve this once the action matrices are also effectively available without high-degree class-group computations. No such presentation or complexity theorem is supplied here.

## 4. Arithmetic tensor geometry and an all-prime exponent bound

The OpenAI Sha source is 51,044 lines; this pass checked the relevant named statements and conclusion, NOT its entire proof. Source labels:
- lem:reduction: reduce up to isogeny and fixed finite extension to geometrically simple principally polarized factors.
- abseed:requests: auxiliary P=log(q) asymptotic to (log M)^(1/102) for torsor order M (the manuscript names the auxiliary prime p; use q here to distinguish the descent prime).
- prop:square: common tensor model with some signed nonzero difference having absolute increment <=P^-4.
- assembly:main: for every such signed difference the increment is >=c_{X,F}/P for sufficiently large P, c_{X,F}>0 fixed.
- sec:end: combine both bounds on the SAME increment and obtain c_{X,F}<=P^-3.
- cor:stabilize: image at a lower Selmer level is the preimage of the corresponding multiple of Sha.

**Quantitative extraction target.** If one can compute M_0, P_0, c_0>0 so that for every torsor order M>=M_0 the common construction is valid whenever P>=P_0, c>=c_0, and P>=(log M)^(1/102)/2, then

    M <= max(M_0, exp((2 max(1,P_0,c_0^(-1/3)))^102)).

Round upwards using a rational overestimate if desired. Indeed for any M violating this bound, P is beyond every relevant threshold and P^3>c_0^-1, contradiction. This would bound the exponent itself, since a finite abelian group has an element of order its exponent.

**Transfer.** If Sha(B/L) is killed by D and A_L -> B -> A_L composes to [m], restriction/corestriction shows Sha(A/K) is killed by [L:K] m D. For a product use the lcm of the factor annihilators. This is the exact bookkeeping required to transfer explicit simple-factor bounds back to the original variety. No new theorem of isogeny effectiveness is assumed.

This is NOT a numerical bound today. The difficult step is extracting all uniform thresholds in the new proof, including effective construction of switches, quantitative arithmetic tensor comparison in common frames, all error terms and the limiting argument producing the uniform detection constant. A theorem saying a common comparison exists does not automatically give a finite algorithm for its witnesses. Audit every asymptotic dependence separately, especially constants depending on a fixed variety versus the growing torsor, field, tensor dimension and normalization. The requirement of a common tensor and no hidden selector is essential here. Do not substitute qualitative GRH/abc or effective subspace results for these missing bounds.

## 5. Eight-direction implementation plan and current evidence

1. **2-/4-descent linear algebra:** replace global norm-kernel enumeration by intersection of preimages of local Kummer images, with the norm condition as another row. At a nonarchimedean place v, the exact size of A(K_v)/p^k A(K_v) is |A(K_v)[p^k]| multiplied by p^(kg[K_v:Q_p]) if v divides p; otherwise it equals the torsion size. This follows from a finite-index open subgroup isomorphic to g copies of the additive integer ring and the kernel/cokernel equality on the finite quotient. At real places use component group (identity component divisible); complex place is divisible. One can sample dense local points with exact Kummer computations and stop once the known size is attained; no polynomial sample bound is asserted. This is a concrete upgrade to the v0.5 reference path, not integrated yet.
2. **Generator-only:** above a known nonempty image fibre, lift a generating set and include generators of the kernel; account for rational torsion via exact Kummer sequences. For Sel_{p^k} -> Sel_{p^a}, with b=k-a, the kernel is the image of Sel_{p^b}; its own kernel is the Kummer image of A(K)[p^a] modulo p^b. This follows from the torsion exact sequence and compatible local conditions (a local lift of a Kummer class differs from a smaller Kummer class by a boundary from local torsion, itself Kummer). Build geometric models only on demand; actual exact group law on markings must be certified. Fisher has priority for 4-descent amortization.
3. **Practical arbitrary 2^n:** benchmark Swinnerton-Dyer's fixed-field approach and our universal quotient, with first hard goal 8- and 16-descent on irreducible mod-2 curves with known Sha. No implementation at these levels is claimed.
4. **Unified prime powers:** Section 3 provides one cohomology reduction at all p,k. Composite n decomposes canonically by CRT into prime-power Selmer groups; explicit joint covering geometry is an additional task. CRT abstract generators need not furnish a small genus-one model.
5. **Number fields:** Sections 2–3 hold over arbitrary number fields and abelian varieties. Implement decomposition groups, ray class, local maps, rational torsion. A runtime test over a nonrational field is still missing.
6. **Class-group-light:** use only ray-class elementary p-quotients in the tower, and certified unit/class p-components in the standard étale model. Lower bounds from independent samples do not certify completeness. A fixed-field compressed presentation must provide complete relations and local images. The previous rational square-class note is not a general number-field theorem.
7. **Sha exponents:** Section 2 exact stopping/reconstruction; Section 4 explicit a priori all-prime bound is a conditional extraction target, not completed.
8. **Abelian varieties:** all group-theoretic reductions hold with rank 2g; computing local Kummer images and effective explicit coverings are the major remaining geometric tasks. Avoid assuming every principal polarization induces alternating Sha pairing.

## 6. Reproducible research kernel

Run python test_core.py. Python standard library only. core.py implements kernel generators over Z/p^k by valuation-minimal diagonal elimination, independent cyclic orders, quotient cardinality, signed-word cocycle relations and the Sha stopping certificate. The pivot p^v divides the active entries; row and column operations preserve the kernel up to the tracked invertible column change. Remaining free coordinates have order p^k. The tests compare with exhaustive enumeration and verify a few abstract group presentations. They do NOT compute any actual elliptic curve Selmer group, prove the arithmetic inputs, benchmark Sage/Magma, or prove an improvement in end-to-end runtime.

Next gates: independent mathematical audit; compare full curves against v0.5 over Q; validate local-image sizes and actual classwise labels; implement alternative 8/16-descent; construct fixed-residual-field relation certificates; audit the quantitative ATG chain. Do not change release completeness claims before those gates pass.
