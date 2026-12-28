# A further enlargement at 14 odd primes

Use the [balanced polar matrices](DUAL11.md) $G_t$ on entry 16. The second radical test can miss a common totally isotropic subspace. At 14 primes the [stored witnesses](isotropic16.json) give such enlargements, with an additional index of 406 bits. There is no claim of maximality.

For each prime let $U$ span the common kernel of the $G_t$ modulo $p$. Form $M_t=UG_tU^T/p\bmod p$. Choose a nonsingular combination $A$ and consider the $A$-self-adjoint operators $A^{-1}M_t$. The program checked commutation on the tested inputs. On a simultaneous eigenspace over $\mathbf F_p$ all restricted forms are proportional to $A$. Distinct joint eigenspaces are orthogonal because at least one operator separates them. Thus we can take the direct sum of totally isotropic spaces for $A$ inside those eigenspaces. This method can miss solutions over extension fields or along generalized eigenspaces.

| Prime | 3 | 5 | 7 | 11 | 17 | 23 | 47 | 53 | 61 | 79 | 89 | 139 | 84659 | 442271 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Dimension | 7 | 5 | 2 | 4 | 5 | 5 | 2 | 12 | 4 | 6 | 7 | 4 | 3 | 3 |

The search returned no directions at 59, 2069 or 5981. No impossibility follows.

For each stored matrix $V_p$ the [independent verifier](audit_iso11.py) checks primality, row independence modulo $p$, and
$$
V_pG_t\equiv0\bmod p,\qquad V_pG_tV_p^T\equiv0\bmod p^2
$$
for every $t$. These suffice to adjoin the rows $V_p/p$ while preserving integrality. Cross terms with another prime are divisible in the numerator by both primes. The diagonal stays even because the denominators are odd. Independence and coprimality give index $\prod p^{\operatorname{rank}V_p}$. This calculation concerns only the variable lattice. No vector is claimed to give a global zero.

After the balanced equations have been regenerated, run **python audit_iso11.py**. To repeat the search, run **python localiso11.py** with the original balanced basis. Other choices of LLL basis or finite-field root order can change the representatives. The certificate is tied to **checkedjoin16_balanced.json** with the hash in [DUAL11](DUAL11.md).

The SHA-256 of **isotropic16.json** is fc34de4cd1e4396a31bf6bb28cde139bc62771eeecab2963f31db76d20c7bd0c.

## Combining the certificates

The [combined calculation](apply_iso11.py) adjoins all the rows $V_p/p$ to the balanced variable lattice. With $M$ the product of the 14 primes, take a Hermite basis of the rows $MI$ and $(M/p)V_p$, followed by an integral basis reduction. Call this resulting matrix $H$. The new basis in the balanced coordinates is $H/M$. Put $D=MH^{-1}$, an integral matrix. If $B$ is the inverse change stored with the balanced forms, the new inverse change in our convention is $C=D^T B$. Indeed, with $T=(H/M)G(H/M)^T$ we have
$$
 C^T T C=B^T G B.
$$
Using $DB$ instead failed this check in the first trial. The stored change uses the transpose.

The [audit](audit_joined11.py) reconstructs $D$ independently from $B,C$, checks inclusion of all the local rows in the combined lattice and checks $|\det D|$ against the product of local indices. It compares all 33,280 original upper-triangle coefficients. The largest polar entry is now 2,054 bits. The cumulative index $|\det C|$ in the original variable coordinates has 47,489 bits.

The following table records the dimensions of the common kernel of the new polar matrices at the affected primes. [The local computation](nextiso11.py) also checks whether the next radical step can enlarge the lattice at these primes. It found no further step by that test.

| Prime | 3 | 5 | 7 | 11 | 17 | 23 | 47 | 53 | 61 | 79 | 89 | 139 | 84659 | 442271 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Remaining dimension | 0 | 8 | 12 | 6 | 6 | 6 | 4 | 0 | 8 | 0 | 8 | 0 | 0 | 14 |

For each nonzero dimension, one step of the column-index test in [DUAL11](DUAL11.md) leaves zero kernel. Thus at these primes the exponents in the polar index decrease by twice the respective dimensions of the added spaces. At the other primes the change is locally invertible. The new index of the polar row lattice is therefore the order in [residual16.json](residual16.json) divided by $|\det D|^2$, with 76,104 bits.

~~~sh
python apply_iso11.py
python audit_joined11.py
python nextiso11.py
~~~

The generated file **joined_iso16.json** has SHA-256 6e18cc0e0859c2e3135a91525b46cbdb998e26fe9b3ec917ab2912bdc1e99770 on this run.
