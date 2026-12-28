# Explicit normalization and first half-function for Fisher 12

The [corrected conic](POINT11.md#correction-to-the-tangent-normalization) has the explicit [point](norm_point11_12.json) $(x,y,t)$ with $t\ne0$. We use it to construct the first auxiliary half-function for the eleventh pairing over $N$. The model-two calculation, descent to the evaluation fields, relative normalization, orientation and local pairing computation are still open. This calculation does not give a new point on the elliptic twist.

## The two certificates

* [conic_zero11_12.json](conic_zero11_12.json) is a row of 24 integers of at most 1,038 bits. It annihilates the eight integral forms of **scred11.json**.
* [norm_point11_12.json](norm_point11_12.json) contains a one-row array with three entries in the [same tower basis](POINT11.md) as the earlier point. The largest integer here has 6,078 bits. Use this certificate directly for an implementation independent of the lattice reduction choices.

Write $R$ for the unscaled rank-two form and $a,b,c$ for its leading block in the earlier convention. In the notation of the [fixed pencil](PENCILS11.md) take
$$
 \Delta=(r+uz)^2-4(s+uhz),\qquad
 d^2=(b^2-ac)/\Delta .
$$
Here $u$ is the fixed-pencil coefficient. The conic equation is
$$
 \kappa(ax^2+2bxy+cy^2)=t^2 .
$$
For each $i$ project column $i$ onto the leading two coordinates by solving
$$
 \begin{pmatrix}a&b\\ b&c\end{pmatrix}
 \binom{p_i}{q_i}=\binom{R_{0i}}{R_{1i}}.
$$
The two rows
$$
 A_i=\kappa(x R_{0i}+y R_{1i})/t,\qquad
 S_i=\kappa d(xq_i-yp_i)/t
$$
satisfy $A^t A-\Delta S^t S=\kappa R$. This follows from the two-dimensional Gram determinant identity and the zero Schur complement. Their leading minor is $\kappa d\ne0$. They therefore have the same common kernel as $R$, which misses the embedded curve by [the earlier check](checklift11.py).

[normalized11.py](normalized11.py) constructs the rows and checks the ten distinct coefficients exactly. [audit_normalized11.py](audit_normalized11.py) recomputes $\kappa$ from the companion, replaces field elements by rational multiplication matrices and checks the point, the leading minor and all coefficients. It also verifies that increasing any one of the 24 rational components by one invalidates the equation. No analytic hypothesis is used.

## Function and divisor over the octic field

Let $B_0$ now denote the effective divisor on $X=C_6$ cut out twice by $P$, and $\ell$ the four small linear sections before removing their base divisor $B_0$. Put $\rho:C_7\to X$. With the [seventh-cover notation](POINT11.md#correction-to-the-tangent-normalization) set $w=J_0 B' u_7$, where $u_7$ denotes the seventh radical, so $w^2=\kappa PP^*$. The rows $A,S$ above are new. Only $\ell$ and $P$ are conjugated by star. On $C_7$ define
$$
 f=A\ell/P,\qquad g=\kappa\gamma\ell^*/w,\qquad
 s_0=S\ell/P,\qquad h_\pm=f\pm g .
$$
The transfer identity gives $g^2=\kappa R(\ell)/P^2$, hence
$$
 h_+ h_-=\Delta s_0^2.
$$
All terms are homogeneous of degree zero. The construction uses the earlier tangent $\gamma$ and needs no extension of star to $N$. Changing the choice of $w$ interchanges the two functions.

Here is the divisor check. The four $\ell_i/P$ form a base-point-free system with pole allowance $B_0$ by [the half-hyperplane construction](PENCILS11.md). Thus $f,s_0$ are sections with allowance $\rho^*B_0$ and have no common zero as sections. The formula for $g^2$ gives the same allowance for $g$ by taking valuations. The two sections $h_\pm$ are nonzero since their product is nonzero. They have no common zero since any such zero would annihilate both $f$ and $s_0$. Consequently
$$
 \operatorname{div}(h_\pm)+\rho^*B_0=2D_\pm
$$
for effective degree-four divisors $D_\pm$. Indeed the sum of the two effective divisors on the left is twice the zero divisor of $s_0$ with its allowance, and they are disjoint.

Pulling to $Z=C_8$ and then $Y=C_{10}$ gives the desired divisor shape $2F_0-\sigma^*E_0$ for the specific representative $E_0=\pi^*B_0$, where $F_0$ is the pullback of $D_\pm$ to $Y$. The two choices have the same class there, since their difference on $Z$ is killed by two and $\sigma^*$ kills two-torsion. A different representative for $E_0$ in the ninth-pairing data requires a corresponding principal-divisor adjustment. This calculation does not yet supply that comparison or a ground-field evaluation.

[halfnorm11.py](halfnorm11.py) evaluates the function in the original eight coordinates with the extra coordinate $w$. The reduction test enumerated 600 points of the quartic at each of the eight degree-one embeddings above 647 and tested both signs wherever $w$ exists and is nonzero. All 4,784 chart evaluations passed the product and sign tests. Local pairing values remain to be computed.

## Search and replay

We first removed the remaining lattice index one prime ideal at a time. The operations were integral enlargements along isotropic residue lines, or restriction to the radical followed by resaturation of the value forms when the two Jordan blocks had to switch. Repeating at the same place mattered. The final stacked row index was one with entries of at most 42 bits. We applied the exterior-square construction of [wedge11.py](wedge11.py) using rows 0, 1 and 8 as the octic basis.

The search successively restricted to spaces of dimensions 12, 6 and 3 on which the last four, six and seven tower components vanished. We used reflections over intermediate fields to vary restrictions without losing the preceding zero identities. The final six-dimensional restriction used parameter $-24$ and a 2,930-bit probable prime in the determinant sieve. After the rational ternary step we reduced the resulting octic line in the original 24-variable system. These are discovery details. The stored zero permits replay without the search or primality assumptions.

For the short replay, use the working directory of [POINT11.md](POINT11.md) with **rank11_12.json** regenerated and verified. Run with assertions enabled.

~~~sh
python normalized11.py
python audit_normalized11.py
python halfnorm11.py
~~~

The finite test additionally uses **quartic11_12_0.json**. To recover the point from the small zero, first reproduce and verify **scred11.json** and **scnorm11.json** as in POINT11. Then run **python recover_norm11.py** before the three commands. This recovery reproduced the stored point byte for byte. Different LLL choices can change the reduced coordinates or projective representative. Use a separate directory for such experiments.

| File | SHA-256 in the replay |
|---|---|
| conic_zero11_12.json | 129b5a69b098c0eb6a9cb650e89ec104fee7703cfebe7d77d94da7cff2592e24 |
| norm_point11_12.json | 9842f29298b95103d0b3a4dc5a3af83ca5a1d254d7a4f4805e2248ae23d3b764 |
| normalized11_12.json (generated) | 15b819d46e63cc4fef63a0b754058df034fe9b951b7a7177022a16ea5848c2b9 |
