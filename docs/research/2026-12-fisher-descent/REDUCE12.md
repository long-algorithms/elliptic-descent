# Reducing the second fixed quadric on entry 12

Begin with the [compact pencil and its 16 integral forms in 64 variables](PROJECT11.md). As in [BLOCK11](BLOCK11.md), $G_i$ denotes the polar matrix of the $i$-th form, with diagonal entries doubled. The variable lattice and the lattice spanned by the polar rows have different indices throughout.

## First enlargement

The four checked row compressions yield a square matrix $W$ with a 414,632-bit absolute determinant. Remove the primes below 200,000 to obtain a 409,923-bit integer. [reduce12.py](reduce12.py) separates the remaining support with gcds against the norms of the pencil data, exact power tests and modular eliminations. The largest perfect cube has a 33,202-bit root. A nonunit pivot splits that root into $c b^4$, where $c,b$ have 1,506 and 7,924 bits. The 1,035-bit part of the support contains the square of a 158-bit integer $a$, plus two other coprime bases. We require no primality of $a,b,c$.

The complete table for the factors above the prime cutoff is below. The 18-bit base is the prime 203659. The exponent column refers to $|\det W|$. The last column is measured after the first enlargement, before searching for further isotropic directions. The actual bases are in [largerows12.json](largerows12.json) in increasing order with their final column from this table.

| Base bits | Exponent | Kernel dimension | Added dimensions | Remaining dimensions |
|---:|---:|---:|---:|---:|
| 18 | 24 | 24 | 16 | 8 |
| 76 | 16 | 16 | 16 | 0 |
| 158 | 16 | 16 | 0 | 16 |
| 298 | 8 | 4 | 4 | 0 |
| 402 | 4 | 4 | 4 | 0 |
| 422 | 8 | 4 | 4 | 0 |
| 1,506 | 12 | 6 | 3 | 6 |
| 7,924 | 48 | 24 | 12 | 24 |

[The first reduction](reduce12.py) also repeats the small-prime kernel test. After combining the local lattices and reducing the triangular tails, the common denominator has 10,792 bits and the index in the original variable coordinates has 108,094 bits. [Independent verification](audit_block11.py) checks the inverse, both exact divisions and even diagonal for every form. A second run from the compressed rows reproduced the same change. The largest polar entry is 8,660 bits before the dual reduction. In 167 stages the [dual method](DUAL11.md) produced an inverse change with entries up to 1,690 bits. The largest polar entry then fell to 5,337 bits. Every original matrix was recovered by multiplication in the reverse direction.

## Why the composite-modulus calculation determines the polar index

Fix one of the large bases $m$. The local variable basis is $H/m$. The old integral lattice together with the rows $V/m$, where $V$ consists of the nonzero rows of $H\bmod m$, generates the enlarged lattice. To find the common kernel in the new basis, [residual12.py](residual12.py) first tests the old rows using $WH^T/m$, then imposes the additional conditions using $VG_i H^T/m^2$. It suffices to apply the second set to vectors surviving the first. All divisions are exact and all kernel pivots are units. The resulting basis $U$ modulo $m$ is a free direct summand of the indicated dimension $k$.

For $G'_i=HG_iH^T/m^2$, the final test shows that the stacked matrices
$$
 U G'_i U^T/m\pmod m
$$
have zero common kernel by unit pivots. This proves exact exponents. Indeed, fix $p^e\parallel m$. Reducing the unit-pivot eliminations modulo $p^e$ and $p$ shows that precisely $k$ elementary divisors of the polar stack are divisible by $p$, all by at least $p^e$. If one were divisible by $p^{e+1}$, there would be a primitive kernel vector modulo $p^{e+1}$. Locally write its row as $xU+p^e y$. Pair with $U$, divide by $p^e$ and reduce modulo $p$. The $y$ term drops out and $x$ lies in the last common kernel modulo $p$, a contradiction. Thus the part of the quotient supported on $m$ is $(\mathbf Z/m)^k$.

[The small-prime calculation](smallrows12.py) uses successive column divisions as in [DUAL11](DUAL11.md) and repeats the calculation at 203659. Count that prime only once. The order of the first enlarged system's polar quotient has 202,991 bits. The original determinant controls the support since every change is integral and invertible at primes not used in the enlargement.

## Further local directions

[Prime and quadratic components](eigenlayers12.py) supplied 90 local directions across 14 primes with a 477-bit additional index. At 2 the first step added two directions, followed by seven obtained by testing all $2^{26}$ binary choices. [The separate local audit](audit_eigen12.py) checks the composite changes against the original forms, the determinant, inclusion of the preceding lattices and the new kernels. For the odd primes it is enough to check divisibility at the prime in question. At 2 we also require the even diagonal.

At 23059 there was a remaining eight-dimensional kernel. In the restricted system take a nonsingular combination $A$ and an operator $T=A^{-1}B$ for another combination $B$. The [quartic component calculation](quarticprime12.py) checks that
$$
 f(T)=0,\qquad f(x)=x^4+15445x^3+3569x^2+2398x+20574
$$
with $f$ irreducible, and the restricted forms span precisely the four matrices $AT^j$ for $0\le j<4$. Over $K=\mathbf F_{23059}[z]/f(z)$ the space becomes binary, with $z$ acting by $T$ on columns. Recover its bilinear form $h$ by requiring the coefficient of $z^3$ in $z^j h(x,y)$ to equal $x^T AT^j y$. The code inverts the coefficient matrix of these four functionals. A zero of the binary restriction gives a line over $K$. All four prime-field directions and their mutual pairings were checked directly.

The [combined extra change](joinlayers12.py) adds all 94 directions, with additional index of 535 bits and total variable index of 108,628 bits. The largest polar entry is now 5,322 bits. For each original polar matrix $G_i$ and final matrix $T_i$, the code checks $C^T T_i C=G_i$ with the same integral matrix $C$.

## What the final lattice excludes

The [terminal audit](terminal12.py) recovered the index and all 33,280 original coefficients. The polar quotient now has order
$
2^9\,13^2(19\cdot29\cdot43\cdot89\cdot203659)^4\,251^2 a^{16} c^6 b^{24},
$
an integer of 201,914 bits. The local changes in this last stage are invertible at every prime dividing $abc$.

Any proper integral enlargement at a prime $p$ would contain a vector $u/p$ with $u$ nonzero modulo $p$. Pairing with the old lattice forces $u$ into the common polar kernel. For a row basis $U$ of that kernel, put $F_i=U T_i U^T/p$. The new vector would give a nonzero $x$ satisfying $x F_i x^T=0$ modulo $p$ for odd primes and modulo four at 2. These tests are independent of the lift since each $T_i$ has even diagonal.

The [checker](terminal11.py) rejects all 511 nonzero binary possibilities. At 13, 29, 43 and 203659 the cubic multiples of the restricted quadrics span the full degree-five space, so even the fifth powers of the coordinates must vanish. At 19, 89 and 251 the checker exhausts the projective points directly. Every other prime outside $abc$ has trivial common kernel. Thus the chosen variable lattice is locally maximal away from $abc$ for this fixed system of forms. This leaves open enlargement at the remaining support, changes to the system of forms and the search for a rational point.

## Replay

After the [compact model](PROJECT11.md) and its rational forms have been generated, run the commands below with assertions enabled and the same Python environment. The stage for the 94 directions uses NumPy. The checked local files are tied to the chosen basis. Use a fresh directory if changing that basis.

~~~sh
python reduce12.py
python audit_block11.py checkedjoin12
python residual12.py
python smallrows12.py
python stageddual11.py checkedjoin12
python dual_forms11.py checkedjoin12
python eigenlayers12.py
python audit_eigen12.py
python quarticprime12.py
python joinlayers12.py
python terminal12.py
~~~

| Generated file | SHA-256 on this run |
|---|---|
| wblock12.json | 26b81605269112903bb8b52799c1fcdedd022b0e058f701ab7a4920bbc9806fa |
| checkedjoin12.json | 8b5d82465ecee11eb740c2531b56d018f1c4745411b9f05605713f2d03f821da |
| checkedjoin12_dual.json | 06854af9bc4a9b6f1036fc7e469f07412d78929656c71db910b4053f66c95536 |
| checkedjoin12_short.json | 825f2885bfedb5cfb9305a3c7642236a88729a9098289dc701fe6ce662110e91 |
| maximal12.json | 2ca37baa85c027cf347b3fbcf923f2c74fe9b5ed6da5f3801e73102122d04215 |

No analytic hypothesis enters this computation. These changes preserve rational solubility and do not establish it.
