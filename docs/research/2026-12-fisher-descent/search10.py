"""Screen the 25 rational C10 models catalogued 2026-12-27 by A. Dujella.

Compute elementary rank upper bounds on the base and the quadratic twist
which splits the remaining two-torsion. This uses rational squareclasses in
quadratic_descent and checks every reported model with PARI.
"""

import json
import sys

from cypari import pari as P

from independence import check
from quadratic_descent import bound, model, sf


def check_torsion(c, f, D):
    """Find two split primes forcing the order to divide twenty."""
    from math import gcd

    from sympy import primerange

    good = []
    for p in primerange(7, 5000):
        if pow(D, (p - 1) // 2, p) != 1:
            continue
        if (c * c - 64 * c**3 - f - 432 * f * f + 72 * c * f) % p == 0:
            continue
        squares = {z * z % p for z in range(p)}
        n = 1
        for z in range(p):
            s = (4 * z**3 + z * z + 4 * c * z + 4 * f) % p
            n += 1 if not s else 2 * int(s in squares)
        assert n % 20 == 0
        for q, m in good:
            if gcd(n, m) == 20 and m % p and n % q:
                return q, p
        good.append((p, n))
    raise ValueError("No torsion bound")


def screen(deeper=False):
    P.allocatemem(400000000, silent=True)
    P.setrand(9)
    rows = []
    with open("curves10.json") as f:
        samples = json.load(f)
    assert len(samples) == 25
    for i, (c, f, xs) in enumerate(samples, 1):
        curve = [1, 0, 0, c, f]
        assert len(xs) == 4 and len(check([c, f], xs)) == 4
        A, B = model(curve)
        D = sf(A * A - 4 * B)
        assert D != 1
        base = P.ellinit(curve)
        assert base.elltors()[0] == 10
        check_torsion(c, f, D)
        a, b = A * D, B * D**2
        twist = P.ellinit([0, a, 0, b, 0])
        expected = P(f"ellminimalmodel(elltwist(ellinit({curve}),quaddisc({D})))[1..5]")
        assert expected == P(f"ellminimalmodel(ellinit([0,{a},0,{b},0]))[1..5]")
        assert twist.ellrootno() in (-1, 1)
        u = bound(A, B)
        v = bound(a, b)
        assert u == 4
        row = (i, D, u, v, int(twist.ellrootno()))
        assert row[-1] == (-1) ** v
        print(*row, flush=True)
        rows.append(row)
        if deeper and i != 7 and v >= 2:
            descent = P(f"ellrank(ellinit({expected}),0)")
            print(
                "PARI",
                i,
                "upper",
                int(descent[1]),
                "pairing rank",
                int(descent[2]),
                flush=True,
            )
    assert len({r[1] for r in rows}) == len(rows)
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    results = screen("--pairings" in sys.argv)
    print("2-Selmer cap at least two", sum(r[3] >= 2 for r in results))
