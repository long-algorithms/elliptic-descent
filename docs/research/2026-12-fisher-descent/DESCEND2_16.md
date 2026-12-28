# Fisher 16 · The second function over the quartic field

We descended the [octic function](HALF2_16.md) to $L=K(\epsilon)$ on both eighth coverings, with $K=\mathbf Q(\sqrt{288950584484881})$. The next descent is to $K$. The ninth pairing is still open.

## Explicit representative

Keep the notation $M=L(e)$, $e^2=\delta$, and $N=N_{M/L}$ from [the conjugate product](STAR2_16.md). We have $fN(h)=\beta S^2$. For $k_8=-885182163,-56762698443$ put $\alpha=149783235656 k_8$ and take
$$
 b_Z=z+\frac{rJ}{\alpha Vz},\qquad b_Z^2=2f/\alpha
$$
from [the eighth model](TRACE16.md). The [scalar file](scalar2_16.json) gives $v$ in the field named h, $B$ in beta, and $w$ in solutions indexed by $k_8$. The octic coordinates follow HALF2_16 and quartic elements use nested pairs in $1,\epsilon$ with entries in $1,r$. The exact equations are
$$
 B=\beta N(v),\qquad \alpha N(w)=2B,\qquad
 2\beta N(\mu)=\alpha,\qquad \mu=v/w .
$$
On $X$ write $\mu h=x+ey$ and on $Z$ put $W=S/b_Z$. Then $x^2-\delta y^2=W^2$, so
$$
 h_{2,L}=x+W=\frac{(\mu h+W)^2}{2\mu h}.
$$
This is nonzero because changing the sign of $z$ preserves $x$ and negates $W$. It has poles bounded by $\pi^*A_2$ since $\operatorname{div}(b_Z)=\pi^*(A_2-A_0)$ and the pole bounds of $x$ and $S$ are $A_2$ and $A_0$. The square identity preserves the geometric squareclass up to constants. In particular $\operatorname{div}(h_{2,L})=2E_2-\pi^*A_2$ with $E_2$ effective and $[E_2]=\pi^*[B_2]$.

## Finding the witnesses

Common factors of the octic section coefficients, ideal gcds and short elements in inverse ideals reduced the absolute norm of $\beta$ from a 16452-bit numerator and 771-bit denominator to a 398-bit integer for $B$. Only the multiplier $v$ and the final identities enter verification.

The [intermediate certificate](planes2_16.json) supplies $\theta=X+eY$ with $X,Y\in K$ and $X^2-\delta Y^2=N_{L/K}B$. To find this point we used the adjugate of the diagonal ternary over $K$, made its $r$ coefficient zero on a rational three-space and solved the remaining rational ternary over $K$. Write $B=B_0+\epsilon B_1$ and put
$$
 P=2(B+\theta)/\alpha,\qquad k=4(B_0+X)/\alpha.
$$
Then $N(P)=2Bk/\alpha$. To divide out $k$, solve
$$
 a^2-\delta b^2-kc^2+k\delta q d_0^2=0 .
$$
This gives $w=P(c+e\epsilon d_0)/(a+eb)$. We varied isotropic three-spaces for the $r$ coefficient of the four-variable form by rational reflections. Reflection vectors $(1,t,1,0,1,0,1,0)$ with $t=2,43$ respectively gave the stored planes. Each consecutive coordinate pair is in the order $1,r$. The resulting rational ternaries are solved over $K$ by the adjugate method. Factor hints only accelerate the solver. No primality assumption about the hints enters either exact identity.

## Replay and audit

After the [product verification](STAR2_16.md), run with assertions enabled

~~~sh
python3 descend2_16.py
python3 audit_descend2_16.py
python3 scalar2_16.py
python3 recover_descend2_16.py
~~~

[Direct verification](descend2_16.py) checks the original constant for both scales. [Independent substitution](audit_descend2_16.py) implements the involution by polynomial substitution in a primitive octic generator and rejects all 16 single-coordinate increments to the two witnesses. [Local checks](scalar2_16.py) reassemble the relevant principal ideals, certify the rational primes and verify 58 places over 22 primes for each scale. At odd places a residue power test checks the Hilbert symbol independently. At the two real places $r$ is positive and $2B/\alpha$ is positive by its trace and norm. [Reconstruction](recover_descend2_16.py) reproduced both witnesses exactly here. A different conic solution can change the representatives.

No BSD or GRH assumption enters these identities. The remaining descent, vertical corrections and ninth sign still require verification. These are auxiliary solutions and give no new rank bound.

[The quadratic descent](BAR2_16.md) has since been verified.
