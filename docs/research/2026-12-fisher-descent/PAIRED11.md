# Choosing a conjugation for the second pencil

The two rows require different tests. For Fisher 16 we have a fixed parameter and a determinant match over a degree-16 field. For Fisher 12 we have selected the only remaining conjugation among the four tested by reductions. A determinant match alone does not establish a valid transfer between embeddings or give a pairing value.

## Criterion

In model two write $K=\mathbf Q(r_0)$ for the quadratic base field and $M=K(\epsilon,e)$ with $\epsilon^2=q,\ e^2=\delta$ from **theta7**. The independence check is in [third_pencil.py](third_pencil.py). Use the [pencil notation](PENCILS11.md)
$$
 \det(T H+J)=a\left((T^2+rT+s)^2-D(T+h)^2\right),\quad
 v=h^2-rh+s.
$$
Here $r$ is a pencil coefficient, distinct from $r_0$. For a $K$-automorphism $\tau$ try $z^2=D$ and $\lambda=-\tau(h)+gz$ with $g^2D=\tau(v)$. This makes $(\lambda+\tau(h))^2=\tau(v)$. We also test
$$
 \det(\lambda H^\tau+J^\tau)=
 (R+z S)^2\left((r+z)^2-4(s+hz)\right)\ne0.
$$
Thus a necessary condition in this construction is that $D\tau(v)$ be a square in $M$. The older choice $z^2=D_{\rm old}$ would additionally require $D/D_{\rm old}$ to be a square. The test concerns this fixed parameter construction only.

## Rejections on the original pencils

[test_involutions11.py](test_involutions11.py) reconstructs the quartic factorization modulo odd rational primes with simple roots for the tower generators and unit denominators. It tested 48 degree-one places per row. Listed below are places $(p,r_0,\epsilon,e)$ and residues $(D,c)$ for which $Dc$ is a nonsquare unit. A single such place rules out the corresponding square in the field. For the old radicand use $c=D_{\rm old}$. Otherwise use $c=\tau(v)$ with the indicated signs changed.

| Entry | Rejected choice | Place | Residues |
|---:|---|---|---|
| 12 | old radicand | 67, 66, 10, 4 | 30, 23 |
| 12 | identity | 67, 66, 10, 4 | 30, 59 |
| 12 | $e$ | 67, 66, 10, 4 | 30, 59 |
| 12 | both | 277, 131, 32, 136 | 2, 22 |
| 16 | old radicand | 41, 8, 4, 14 | 28, 16 |
| 16 | identity | 41, 8, 4, 14 | 28, 1 |
| 16 | $e$ | 41, 8, 4, 14 | 28, 21 |
| 16 | $\epsilon$ | 179, 128, 77, 35 | 103, 101 |

The residues $D=30$ modulo 67 and $D=28$ modulo 41 also prove that both raw radicands are nonsquares. The surviving maps change $\epsilon$ alone on 12 and both signs on 16. Passing the residue tests is only a filter. These witnesses use the raw **quartic11** pencils and need not have the same residues for another basis.

## Entry 16 in characteristic zero

The [compact model](basis11_16_2.json) has maximum component sizes 3,213 bits for its four sections and 1,798 for the pencil. [verify_short11.py](verify_short11.py) checks independence and the base-divisor condition, then verifies both quadrics by separating the even and mixed terms on the earlier intersection. The model-two path now uses [compact polynomial arithmetic](compact11.py) during elimination.

On this compact pencil at $(149,76,18,54)$ the residues of $(D,D_{\rm old},v^{e\mapsto-e},\tau(v))$ are $(55,74,110,65)$. Here $D$ and $110D$ are nonsquares. At $(149,76,131,54)$ the corresponding tuple is $(103,48,65,110)$ with $48D$ nonsquare. In particular the quadratic extension $M(z)$ is genuine and the old radical and single $e$ conjugation fail the compact checks as well.

[paired11.py](paired11.py) solves the two square equations over the actual tower. [audit_paired11.py](audit_paired11.py) verifies the quartic identity at five distinct rational parameters, which suffices by the degree bound. It computes the paired determinant independently using complementary two-row minors. The generated witness is one array with entries $1,g,R,S$ over $M$.

## Replay

In the pinned working directory of [PENCILS11.md](PENCILS11.md), use the supplied compact model and earlier model-two inputs with assertions enabled.

~~~sh
python verify_short11.py 16 2
python paired11.py 16
python audit_paired11.py 16
~~~

For the rejection table, first regenerate both original model-two pencils and check their hashes against **pencils11.sha256**. Then run

~~~sh
python test_involutions11.py 12
python test_involutions11.py 16
~~~

The raw version of the exact search for entry 12 uses **python paired11.py 12 --raw**. The corresponding checker takes the same arguments. Raw coefficients are considerably larger. The [subsequent calculation](BLOCK11.md) gives a determinant match on the raw pencil.

| File | SHA-256 |
|---|---|
| basis11_16_2.json | b64b7c088f2aa78114ea5c58b686bb51fa24d12bf7b0fe0a45e5e9f0b7039774 |
| small_fac11_16_2.json | 09ffaaf503d211aa81c285ac77bde95e6c44d6c7e73f502738271b5c89261f46 |
| small_paired11_16_2.json | 527d0e36920c352f5646f189f0552951d85bd822d74d061571a2a9f49c642ea7 |

For the next transfer one must align the two coordinate blocks under $\epsilon\mapsto-\epsilon$, track their relative sign and justify the ratio of section denominators on the chosen cover. The fixed quadric still needs an explicit point. None of these tests determines either eleventh sign.
