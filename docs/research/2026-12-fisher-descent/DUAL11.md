# Shortening the degree-16 quadric on Fisher 16

The [lattice calculation](BLOCK11.md) supplies $H,L,M$ with $LH=MI$. The over-lattice has row basis $H/M=L^{-1}$. We work with an integral inverse change of variables. Its dual lattice has the integral basis $L^T$.

## Staged calculation

[stageddual11.py](stageddual11.py) starts with this upper triangular basis. Subtract integer multiples of later rows to reduce the entries above each diagonal entry. Let $b_i$ be the binary logarithm of the positive diagonal entry in column $i$, rounded down. Use $N=\lceil\max_i b_i/64\rceil$ stages. At stage $j$ divide column $i$ of the current basis by $2^{\lfloor(N-j)b_i/N\rfloor}$, keeping 128 fractional bits. Use the integer matrix after clearing this power-of-two denominator to choose a unimodular row operation by LLL. Check the determinant of the operation and apply it to the exact unscaled basis. Finish by running LLL on the exact basis.

The intermediate matrices serve only to choose unimodular operations. For the final integral matrix $B$, testing
$$
 BH^T\equiv0\pmod M,\qquad |\det B|=|\det L|
$$
proves equality with the dual lattice by inclusion and covolume. This is independent of the quality of approximate reduction.

The 98 stages gave a dual basis with entries of at most 737 bits. The initial triangular dual had entries of up to 36,145 bits. For each of the 16 polar forms, [dual_forms11.py](dual_forms11.py) computes $T_t=B^{-T}G_t B^{-1}$, checks integrality and even diagonal, then verifies $B^T T_t B=G_t$ exactly. This is the inverse direction from constructing the reduced forms. The largest entry dropped from 3,575 to 2,109 bits. To send a row solution of the reduced system to the original coordinates, multiply it on the right by $B^{-T}$.

[balance64.py](balance64.py) uses the Gram matrix $\sum_t T_t T_t^T$ to propose changes $T_t\mapsto U T_t U^T$ and updates $B\mapsto U^{-T}B$. It accepts a change only if the sum of squared entries decreases. Two accepted changes brought the largest polar entry first to 2,076 and then to 2,062 bits. The code checks the determinant and all 16 reverse identities again.

## What the second kernel test leaves open

[retest11.py](retest11.py) treats the three moduli in the first combined step separately. For the local change $X/m$, first impose the constraints from the old lattice via $WX^T/m$. Add the polar rows coming from the new generators $V/m$, so a row $u$ in the first kernel must also satisfy
$$
VG_tX^T u^T/m^2=0\pmod m
$$
for every $t$. This exhausts the rows since the old generators and the added rows together span the local enlargement. For a basis $U$ of this kernel, repeat the second kernel test using the matrices
$$
 UXG_tX^TU^T/m^3 \pmod m.
$$

At the 2,163- and 2,600-bit cube roots the first two sets of constraints leave modules of ranks 6 and 24, respectively. The last common kernels are zero. The 527-bit modulus has zero kernel already at the first step. This rules out another step of this specific radical calculation. It does not rule out common totally isotropic submodules. In particular, a vector on which all restricted forms vanish need not lie in the radical of each form.

## Exact residual row index

Let $P$ be the quotient of $\mathbf Z^{64}$ by the rows of all $T_t$. Set $a=442271$, and let $c,b$ be the 2,163-bit and 2,600-bit cube roots from [BLOCK11](BLOCK11.md), respectively. The quotient has order
$
a^{20}c^6b^{24}
2^{37}3^{14}5^{18}7^{16}11^{14}17^{16}23^{16}47^8
53^{24}59^{16}61^{16}79^{12}89^{22}139^8 2069^4 5981^4 84659^6.
$
This is a 76,915-bit index. More precisely, each factor $m^d$ displayed here gives a direct summand $(\mathbf Z/m)^d$. The bases $m$ are pairwise coprime. The argument needs no primality assumption on $b,c$.

**Upper bound.** Write $D=|\det W|$ and $g=|\det B|$. Since $G_t B^{-1}=B^T T_t$, the lattice in question contains the rows of $WB^{-1}$ and hence its index divides $D/g$. Intersect this divisibility condition with divisibility by the determinants of the first two $T_t$. The resulting gcd has 76,982 bits. Its part supported away from primes below 200,000 equals $a^{20}c^6b^{24}$ exactly, as checked by [index64.py](index64.py).

**Matching lower bound for the three large factors.** The change at $a$ is invertible locally and the old kernel has 20 free directions modulo $a$. At $c,b$ use the ranks 6 and 24 from the second-step calculation above. Each local change agrees with the full lattice locally because the other CRT denominators are units there. The eliminations use only unit pivots. Thus the kernel bases define surjections from $P$ onto the stated free modules modulo each factor. Explicitly, send a row to its pairings with the kernel vectors. The kernel vectors span a direct summand because elimination keeps free coordinates. These surjections realize the full upper bound away from the small primes.

**Small primes.** At each remaining prime $p$, take the common kernel rows $U$ of the current stacked matrix modulo $p$ and a row basis $J$ for the lattice generated by $U$ and $pI$. Right multiplication by $J^T/p$ is integral on the stacked rows and divides their index by $p^{\dim U}$. It suffices to compute modulo successive powers of $p$ and drop a digit at each step. Here one such step at each of the 17 primes leaves zero kernel. Consequently each listed exponent gives both the valuation and the dimension modulo that prime. The exact index and small-prime dimensions are in [residual16.json](residual16.json).

These are indices of polar rows, distinct from the 47,083-bit index of the variable lattice enlargement. Neither index is the order of a Selmer group.

## Replay

After [BLOCK11](BLOCK11.md), run

~~~sh
python stageddual11.py checkedjoin16
python dual_forms11.py checkedjoin16
python retest11.py
python index64.py
python balance64.py
~~~

| Generated file | SHA-256 for this basis |
|---|---|
| checkedjoin16_dual.json | cea8faa8f2f4427014c9c5ccc0b8767ce676675f6f60d06343daaadf8e0ee7f3 |
| checkedjoin16_short.json | f722005dff05803a2b241ffc9d0e41583d1a349f651476cc69d24340756a177f |
| checkedjoin16_balanced.json | 5f797328b8406d42c170fd43a53e712e4b0d3efddc3847d35ed81a1b02839207 |
| residual16.json | 9f89392d94877eb22d7abce1b7d57ba2a2e6bab0fa40ac352bc0eba8c2376082 |

Neither isotropy of the quadric nor the eleventh pairing on the twist is established by lattice reduction.
