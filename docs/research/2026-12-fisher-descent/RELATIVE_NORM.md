# Reducing a quadratic norm equation to two quadrics over the base field

Let $M$ be a field of characteristic different from two, let $D,d,Dd$ be nonsquares in $M$, and set $N=M(z)$, $z^2=D$, $e^2=d$. Given $c=c_0+c_1z\ne 0$, seek $W\in N(e)$ with $W\bar W=c$, where the bar changes only the sign of $e$.

The following elementary reduction separates the calculation into a conic and a four-variable quadratic equation over $M$. [relative_norm.py](relative_norm.py) takes witnesses for these problems and checks the final norm. It does not find witnesses by itself.

1. Find $\xi,\eta\in M$ such that
$$
 \xi^2-d\eta^2=c_0^2-Dc_1^2.
$$
Choose the sign of $\xi$ so $s=2(c_0+\xi)\ne 0$. If both signs failed then $\xi=c_0=0$ and $Dd$ would be a square.
2. Find a nonzero solution over $M$ of
$$
 u^2-dv^2=s(h^2-Dd k^2).
$$
Both sides must then be nonzero. Set $U=u+ve$ and $V=h+kze$.
3. Return
$$
 W=(c+\xi+\eta e)V/U.
$$
Indeed $Z=c+\xi+\eta e$ has $Z\bar Z=c^2+2c\xi+c_0^2-Dc_1^2=sc$. The second equation then gives $W\bar W=c$.

**Necessity for every usable first witness.** If $W_0$ solves the original problem, taking its norm under the sign change of $z$ gives a first witness by transitivity. For any usable first witness, $Z/W_0$ has norm $s$ under the bar. Write $Z/W_0=x+yz$ with $x,y\in M(e)$. Then $x\bar y+\bar x y=0$. If $x\ne0$, $y/x$ is a multiple of $e$ by an element of $M$. Hence $Z/W_0$ factors as a product in $M(e)^\times M(ze)^\times$. If $x=0$, use $yz=(y/e)(ze)$. Inverting the second factor yields a quotient $U/V$, proving solubility of the four-variable equation.

For number fields the reduction changes the field of the coefficient arithmetic. It gives no claim that a particular implementation will be faster or that soluble forms are easy to solve. It uses only elementary quadratic identities. The tests use exact rational arithmetic, nontrivial elements of norm one, both signs in the first step, and rejection of an invalid second witness.
