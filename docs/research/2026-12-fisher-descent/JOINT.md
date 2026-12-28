# Changing the equations and the variable lattice together

The [residual algebra argument](RESIDUAL_ALGEBRA.md) gives an existence result with the equations held fixed. We can go further by changing their basis over the rationals. This produces explicit integral equations for the same rational problem. The new variable index is measured relative to the original 64 coordinates. Its increase is accompanied by a change of equation index, so these numbers describe a different operation from the fixed-equation enlargement.

## Explicit results

| Entry | Polar bits before | After changing bases | After balancing | Variable index bits, total | Equation index bits | Polar quotient order bits |
|---|---:|---:|---:|---:|---:|---:|
| 12 | 5,322 | 145 | 103 | 341,035 | 33,202 | 2,708 |
| 16 | 2,054 | 102 | 77 | 135,680 | 12,562 | 217 |

Polar bits measure the largest absolute entry of the 16 symmetric polar matrices. The equations are $x^T G_j x/2=0$, so the diagonals are twice the square coefficients. The four JSON files per row contain four matrices each in order. Each list gives the upper triangle in row order including the diagonal. Use exact integers. For entry 12, start with [polar_12_0.json](polar_12_0.json), [1](polar_12_1.json), [2](polar_12_2.json) and [3](polar_12_3.json). For entry 16, start with [polar_16_0.json](polar_16_0.json), [1](polar_16_1.json), [2](polar_16_2.json) and [3](polar_16_3.json). The function `forms(i)` in [fieldaction.py](fieldaction.py) reads the four files.

## Local argument

For each entry write $c,b$ for the two large coprime odd bases of polar multiplicities 6 and 24, respectively. At $m=c,b$ put $d=1,4$ respectively and $R=\mathbf Z/m$. Start from the previously constructed integral forms on the [entry 12](REDUCE12.md) or [entry 16](MAXLOCAL11.md) lattice. Let $U$ span their common kernel modulo $m$. The restrictions $P_j=U^T G_j U/m\bmod m$ have rank $d$ as a family, with the first $d$ a basis. This is checked by the [residual algebra computation](residual_algebra.py).

Multiply the first $d$ equations by $m$. For each other equation subtract a linear combination of the original first $d$ equations that makes the restriction zero. The resulting change $W_m$ has determinant $m^d$. Write $\widetilde G_j=\sum_l (W_m)_{jl}G_l$. Merely annihilating the restrictions would permit using all $6d$ old directions. In fact the following stronger conditions hold in each computed case, and we check them directly in [adjust.py](adjust.py).

* The common kernel of the changed forms is free of rank $7d$. A linear combination has an invertible leading block of size $64-7d$. Solving the top rows gives a matrix $A$ with an identity bottom block. Every $\widetilde G_j A$ vanishes modulo $m$.
* Every $A^T\widetilde G_j A$ vanishes modulo $m^2$.

Consequently all columns of $A/m$ can be adjoined simultaneously. The first check handles cross terms and the second handles the pairings of the new vectors. Diagonal parity persists since $m$ is odd. The identity block proves that the variable index is exactly $m^{7d}$. Both checks use integer arithmetic and verified matrix inverses. This computation requires no field hypothesis on $R$.

## Combining and verifying

[adjjoin.py](adjjoin.py) intersects the two equation lattices and the two dual variable lattices by triangular Chinese remaindering. It checks inclusion at each base and both determinants after reduction. For $L=c b^4$, the resulting equation index is $L$ and the additional variable index is $L^7$. In particular the two large supports can be handled without computing the hyperbolic planes in the fixed-equation proof.

Let $B$ be the matrix whose rows span the new dual variable lattice and $W$ the equation change. [rebase.py](rebase.py) recovers the entries of $T_j=B^{-T}(\sum_l W_{jl}G_l) B^{-1}$ first by centered residues, then checks the full integer identities by multiplication. The modular reconstruction supplies candidates only. [shorten_system.py](shorten_system.py) alternates unimodular equation and variable reductions and retains both transformations.

Independently, [audit_rebase.py](audit_rebase.py) reads the original quadratic coefficients before any lattice reduction. It checks the determinants are nonzero, all polar matrices are symmetric with even diagonal and
$$
V^T T_j V=\sum_l W_{jl}G_l^{\rm original}
$$
for the cumulative transformations, testing all 33,280 coefficients. Hence rational solutions correspond in both directions by $y=Vx$. The gcd of the final polar determinants with $cb$ is one. [profile_system.py](profile_system.py) takes the Smith form of the stacked rows and verifies that the lattice spanned by the quadratic values is primitive. The latter calculation uses the undoubled diagonals and the cross coefficients.

For entry 12 the Smith calculation gives the order
$$
2^9 13^2(19\cdot29\cdot43\cdot89\cdot203659)^4 251^2 a^{16},
$$
with the 158-bit base $a$ of [REDUCE12](REDUCE12.md). Before the reduction the order had 201,914 bits. A [separate trial change](trial158.py) at $a$ doubled the kernel dimension from 16 to 32 but only 16 dimensions survived the next divisibility test. The resulting kernel again had dimension 16 and span rank eight. We kept the original lattice at $a$. To replay this trial, run `python trial158.py` after generating `restrict12_158.json` in the first reduction.

For entry 16 the Smith invariants are 60 ones, three copies of $s=17048084484607979$ and one copy of $2s$. Thus the polar quotient order is $2s^4$, down from the previous 75,586-bit order. Since both transformations for the additional step are invertible away from $cb$, the local exclusions at the other primes persist.

## Replay

Use the same environment as the preceding lattice calculations, with assertions enabled. The files for the starting lattice and its base data must already exist. Replace 16 by 12 in each command for the other entry. The checks do not need the octic field embeddings used during discovery.

~~~sh
python adjust.py 16
python adjjoin.py 16
python rebase.py 16
python audit_rebase.py 16
python shorten_system.py 16
python audit_rebase.py 16 balanced_system
python profile_system.py 16
python fieldaction.py 16
~~~

[The action computation](fieldaction.py) uses a nonsingular first matrix and recovers structure constants for the operators $G_0^{-1}G_j$ from their effect on the first coordinate vector. After saturation and reduction it checks every identity $G_h T=\sum_l U_{hl} G_l$ for each recovered action, clearing denominators. On both entries all 16 variable actions are integral. This does not assert that the order is maximal.

This is an unconditional reduction of the auxiliary equations. It does not settle their rational solubility or the eleventh sign.
