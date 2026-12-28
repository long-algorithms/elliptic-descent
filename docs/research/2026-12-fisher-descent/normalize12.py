"""Find signed scalar norms for both eighth scales after solve12.py."""

from math import isqrt
import json

from cypari2 import Pari
from trace12 import read, Q, k, d, e, alpha


def sqrtq(q):
    assert q > 0
    z = Q(isqrt(int(q.numerator)), isqrt(int(q.denominator)))
    assert z * z == q
    return z


def small(q):
    assert q > 0
    v = int(q.numerator * q.denominator)
    a = 1
    # Trial factors recovered from a gcd-free basis of beta and its norm root.
    # Only the final rational square and norm certificates matter.
    for p in list(e["S"][1:]) + [
        23,
        53,
        107,
        419,
        1051,
        31723,
        1015501,
        10707737,
        101215483,
        28675521821467,
        81979191500066633,
    ]:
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
    z = read("trace_reduced")
    a, b = map(Q, z["beta"])
    m = sqrtq(a * a - d * b * b)
    print("signed roots", a > 0, len(str(m)))
    w = {}
    for scale in read("eighth_12")["options"]:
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
        with open("trace_replay.json", "w") as file:
            json.dump(z, file, indent=2)
            file.write("\n")
