# Finding a rank-one representative modulo a symmetric pencil

Given symmetric matrices $T,H,J$ over an exact field, seek a rank-one matrix $L=T+xH+yJ$. Suppose $H$ is invertible. Put
$$
 K=JH^{-1},\qquad C=KT-TK^t.
$$
Then $KH=HK^t$ and $KJ=JK^t$, so $C=KL-LK^t$ for every choice of $x,y$. If $L=\lambda uu^t$ with $\lambda\ne0$ then
$$
 C=\lambda\big((Ku)u^t-u(Ku)^t\big).
$$
Hence rank greater than two is an obstruction. When $C\ne0$ and a solution exists, $u$ and $Ku$ are independent. This implies $\ker C\subseteq\ker L$.

Pick $C_{rs}\ne0$. For each $i\notin\{r,s\}$ take the vector supported at $(r,s,i)$ with entries $(C_{si},C_{ir},C_{rs})$. Its first two indicated rows in the product with $C$ vanish. The other rows vanish too when the skew rank is two. These independent vectors span the kernel. For each such $v$ solve
$$
 (Hv)x+(Jv)y=-Tv.
$$
Two independent scalar equations determine the only possible pair. The final check takes a nonzero diagonal entry $L_{kk}$ and tests $L_{kk}L_{ij}=L_{ik}L_{kj}$ for every entry. A nonzero symmetric rank-one matrix always has such a diagonal entry. No extraction of a square root is needed.

[rank_one.py](rank_one.py) implements the check for full matrices over a field, with exact rational tests. A singular first direction, zero skew matrix or deficient linear system leaves the problem undecided by this method. The routine uses no assumption about the source of the pencil. The four-variable arithmetic in the Fisher computation uses the same argument with a single kernel vector giving two independent equations.
