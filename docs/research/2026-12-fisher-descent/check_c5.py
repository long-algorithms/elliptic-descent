"""Verify local C5 witnesses independently over Q and with integral congruences."""

import json
import sys
from itertools import combinations
from pathlib import Path

import sympy as s

from audit import ij, t, val


def q(f, x):
    return sum(a * x[i] * x[j] for a, (i, j) in zip(f, ij, strict=True))


def g(f, x):
    y = [0] * 4
    for (i, j), v in zip(ij, f, strict=True):
        y[i] += x[j] * v
        y[j] += x[i] * v
    return y


def check(f, h, c, m, S, D):
    assert set(map(int, D)) == set(S)
    i, l, r = D["0"]
    a, b = s.Rational(l, 10**8), s.Rational(r, 10**8)
    assert a < b

    def abc(f):
        return f[9], f[3] + i * f[6] + t * f[8], q(f, [1, i, t, 0])

    A, B, C = abc(f)
    E, F, G = abc(h)
    z = A * F - E * B
    x = [z, i * z, t * z, E * C - A * G]
    P, R, T = [s.Poly(q(u, x), t) for u in (f, h, c)]
    assert A and P * E == R * A and P.eval(a) * P.eval(b) < 0
    assert z.subs(t, a) * z.subs(t, b) > 0
    assert m * T.eval(a) > 0 and m * T.eval(b) > 0 and T.count_roots(a, b) == 0
    worst = 1000
    for p in S:
        if not p:
            continue
        x, (w, d) = D[str(p)]
        assert d == 1 and any(y % p for y in x)
        u, v = g(f, x), g(h, x)
        e = min(val(u[i] * v[j] - u[j] * v[i], p) for i, j in combinations(range(4), 2))
        e += val(2 * m * w, p)
        n = min(val(y, p) for y in (q(f, x), q(h, x), q(c, x) - m * w * w))
        assert n > 2 * e, (p, n, e)
        worst = min(worst, n - e)
    return worst


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for i in sys.argv[1:]:
        E, _, _, lift, info = json.loads(Path(f"lfour{i}_1.json").read_text())
        print(
            i,
            "minimum absolute precision",
            check(
                lift["F"],
                lift["G"],
                info["form"],
                json.loads(Path(f"dlfour{i}_1.json").read_text())["m"],
                E["S"],
                json.loads(Path(f"c5_{i}.json").read_text()),
            ),
        )
