# Fisher 12 and 16. Local audit and elimination of extra primes

The [shared solver](lift12.cjs) implements the [entry 12 construction](LIFTS12.md) also for [entry 16](lift16.json). This tests the homogeneous systems and the linear reduction of hypothetical local input. [Entry 12](MARKED32.md) and [entry 16](MARKED32_16.md) now have four marked lifts each. The rank bounds remain unchanged.

## Eliminating two rows on entry 12

Each residual prime $q$ gives two additional rows. The original 24 columns have zero in both. Deleting columns 14 and 25 (zero based) exactly recovers the base matrix after dropping these rows. The two deleted columns represent $q$ and $g=x+yr$, with $v_q(Ng)=1$, and their two-bit tails form a basis. The odd valuation of $g$ is at $r\equiv -x/y\bmod q$. Multiplication by $q$ exchanges the two valuation parities. Thus one can cancel the residual valuations by multiplying the normalized function by $g$ or $qg$. These have even valuations outside $\mathcal S\cup\{q\}$. The remaining solve uses the same 24 columns for both models.

For the provisional inputs in [SIGN12](SIGN12.md), the odd place of $ma$ has residue character of $\Delta=818677172+7654r$ equal to the recorded residual sign. At two primes the two characters are distinct, so that sign alone fixes the odd place. At the others the characters coincide and both choices remain here. The ideal calculation on replay can decide between them.

| Scale | $q$ | $r$ at the odd place modulo $q$ | Modifier | Two high bits as integer | XOR into the 24 low bits |
|---:|---:|---:|---|---:|---:|
| −393742947 | 25793 | 20892 | $qg$ | 1 | 09402c |
| −393742947 | 1780201 | 1733516 | $g$ | 3 | 8002a7 |
| −393742947 | 1780201 | 46685 | $qg$ | 1 | a10427 |
| −36439279257 | 51721 | 13321 | $g$ | 1 | 80063b |
| −36439279257 | 51721 | 38400 | $qg$ | 3 | a100bb |
| −36439279257 | 17669 | 9128 | $g$ | 2 | 29445c |

For the two unique choices the respective $g$ are $-22647793-26r$ and $-13173443-26r$. The table uses the *normalized* function $ma$ on $\mathcal S$. Do not apply it to the signs of $a$ or to an unscaled input. If the base solution is $c_0$, the constant for the original $a$ is $c_0 m$ times the indicated modifier. The full solver instead retains both extra rows, an alternative that allows the same reduction to be checked on replay.

## Entry 16

Read $A,B,\mathcal S$ from the first model in [lfour16_1.json](../lfour16_1.json). Use $d=288950584484881$, $\alpha=1226417483$, $\eta=26093989$. The rational basis omits 5981, a divisor of $d$. There are 15 rational columns and ten independent norm witnesses. Although the maximal order now contains $(1+r)/2$, the support proof for primitive integral witnesses only concerns odd primes outside $\mathcal S$. At 2 the algebra splits and the three probes $z=16,-16,22$ account for the full local image. The 25 by 25 matrix has rank 22.

| Class | Kernel mask on columns | Obstruction mask on rows |
|---|---|---|
| Torsion | 1260e08 | a8b550 |
| Alpha | 1062ae5 | b0a0b8 |
| Eta | 1042ec7 | 1b1820e |

Only the base system is included for entry 16. A marked application requires a function on the covering and a proof of even vertical orders away from the input set, or an explicit correction. The sign of its ninth pairing remains open.

## Tests

Run from the Fisher directory

~~~sh
node recovery12/lift12.cjs
node recovery12/lift16.cjs
node recovery12/audit_lifts.cjs
~~~

[The audit](audit_lifts.cjs) enumerates a full set of representatives at each distinct place by the square test. It checks that every local quotient label has the required multiplicity and tests direct membership on every representative. At each split place it computes the row by the two crossed rational Hilbert symbols in separate embeddings. At 2 a lift from 1 modulo 8 uses one extra bit for the loss in dividing by two. At each finite split place the root precision exceeds every relevant norm valuation by at least six. The product over the input places on all global column pairs must be trivial by reciprocity, since every class has even valuations outside the input places.

| Check | Entry 12 | Entry 16 |
|---|---:|---:|
| Local representatives | 232 | 208 |
| Split embedding checks | 388 | 420 |
| Global pairs including diagonal, counted per system | 1704 | 325 |
| Synthetic solution memberships | 6320 | 1280 |
| Additional comparisons | 3792 | 768 |

The modules ran under V8. These checks share arithmetic primitives with the solver. They test independent identities, without an independent implementation of the full descent. The Node wrappers and Python integration have since been replayed. No BSD or analytic assumption enters these tests.
