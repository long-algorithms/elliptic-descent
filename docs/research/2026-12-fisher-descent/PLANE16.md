# Fisher 16 · A soluble plane section of the first fixed quadric

**Result.** The fixed quadric of model zero has a point over the quartic field $M$. More specifically, the section
$$
 x_0=mz,\quad x_1=nz,\quad x_2=u,\quad x_3=v,\qquad
 (m,n)=(22682697053963771572421418,9344499910278226296575941)
$$
is a smooth conic with an $M$-point. This proves existence of a tangent on the pencil member. The coordinates of a point, transfer of the tangent, the ninth pairing and the twist rank remain open. No analytic or finiteness hypothesis is used.

## Exact input

Use $L=\mathbf Q(r)$, $r^2=14595$, $M=L(e)$, $e^2=\delta$ and $T=\lambda\bar A+\bar B$ from [the fixed-member calculation](HALVES9.md). This plane is independent of the [earlier two restrictions](RESTRICTIONS16.md). Let $H$ be the restriction of $T$ in variables $(u,v,z)$, with no scalar multiplier. Write $a,b,D$ for its successive leading minors. All are nonzero.

By completing squares the ternary is equivalent to $\langle a,b/a,D/b\rangle$. After multiplying by $a$ and changing coordinates by a factor $b$, use $\langle 1,b,abD\rangle$. Thus the local test is the splitting of the quaternion algebra $(-b,-abD)$.

## Certificate

Run from the Fisher directory with cypari2 and assertions enabled.

~~~sh
python3 plane16.py
~~~

[The checker](plane16.py) uses fractions for the input and all matrix calculations. It verifies that $he$ for $h^2$ the denominator of the rational component of $\delta$ generates a degree-four field, and converts each tower element to this presentation. It checks the norm of the determinant in both presentations. It proves primality of all rational primes used, including the [1270-bit prime in the log](plane16.txt).

Both embeddings of $L$ give $\delta>0$. Order the extensions by $(\operatorname{sgn} r,\operatorname{sgn} e)=(+,-),(+,+),(-,-),(-,+)$. Exact comparison by successive norms gives the following signs.

| Minor | First | Second | Third | Fourth |
|---|---|---|---|---|
| $a$ | − | + | + | + |
| $b$ | − | − | + | − |
| $D$ | − | + | − | − |

All four real forms are indefinite. At finite places use the 31 rational primes in the checker. These include 2 and all denominators of the entries in the power basis. After stripping these primes, the absolute rational norm of $D$ has denominator one and numerator a prime $q$. There are 92 places over the original list. The three over $q$ have (residue degree, determinant order) equal to $(1,0),(1,1),(2,0)$. [PARI's local Hilbert symbol](https://pari.math.u-bordeaux.fr/dochtml/html/General_number_fields.html#nfhilbert) gives +1 at every one of the 95 places. The program repeats the tests with the diagonalization order reversed. The two runs share the local symbol implementation.

At every other finite place the ternary matrix is integral and unimodular in odd residue characteristic. Its reduction has a nonzero smooth isotropic vector over the finite residue field, which lifts by Hensel. This also explains why reciprocity could have replaced the test at the sole place over $q$ with positive determinant order. We checked that place directly. By the [Hasse–Minkowski theorem for global fields](https://www.math.uni-sb.de/ag/schulze/rsp_lecturenotes_quadraticforms.pdf), this proves the assertion.

## Search details

In the family $x_1=(n/m)x_0$ one of the real conditions is very narrow. Use rational approximations to $2069$ times the decimal $0.411965997167223427171781512754889221470034$ with denominator bounds $10^{22}$ and $10^{21}$. Multiply each denominator by 2069 to obtain candidate pairs $(m,n)$. The displayed pair is the first plus 23 times the second. The multiple of 2069 was chosen from local trials. The prime cofactor filter reduces the cost of proving there are no other bad places. The decimals only guide discovery. No real sign in the proof is inferred from rounded roots.
