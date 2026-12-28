"""Find signed scalar norms for both eighth scales after solve16.py."""

from math import isqrt
import json

from cypari2 import Pari
from trace16 import read, Q, k, d, e, alpha


def sqrtq(q):
    assert q > 0
    z = Q(isqrt(int(q.numerator)), isqrt(int(q.denominator)))
    assert z * z == q
    return z


def small(q):
    assert q > 0
    v = int(q.numerator * q.denominator)
    a = 1
    # Trial factors include factors shared with prior witnesses.
    # Only the final rational square and norm certificates matter.
    from plane16 import base
    from sympy import primerange
    for p in sorted(set(base+list(primerange(2,100001))+[2304434773,14561669,32995569870186991])):
        if v % p == 0:
            while v % p == 0:
                v //= p
                a = a * p if a % p else a // p
            if isqrt(v) ** 2 == v:
                break
    if isqrt(v) ** 2 != v:
        print("large factor", v.bit_length())
        return
    return a, sqrtq(q / a)


if __name__ == "__main__":
    gp = Pari()
    gp.allocatemem(256 * 1024**2, silent=True)
    z = read("trace_reduced16")
    a, b = map(Q, z["beta"])
    m = sqrtq(a * a - d * b * b)
    print("signed roots", a > 0, len(str(m)))
    w = {}
    for scale in read("eighth_16")["options"]:
        for sign in [1, -1]:
            A = 2 * alpha(scale) * (a + sign * m)
            value = small(A)
            if not value:
                continue
            q, h = value
            sol = gp.qfsolve(gp.matdiagonal([1, -k, -q]))
            print(scale, sign, q, sol, flush=True)
            if sol.type() != "t_COL":
                continue
            x, y, t = map(int, sol)
            assert x * x - k * y * y == q * t * t and t
            w[str(scale)] = dict(
                orientation=sign, norm=q, lam=[str(Q(x, t)), str(Q(y, t))]
            )
            break
    if len(w) == 2:
        z["scales"] = w
        with open("trace_replay16.json", "w") as file:
            json.dump(z, file, indent=2)
            file.write("\n")
