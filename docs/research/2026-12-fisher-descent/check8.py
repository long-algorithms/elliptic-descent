"""Verify eighth-stage adic coordinates independently of lift_adic8.py.

The input consists only of rational numbers. Each point certifies an actual
local point within a box of radii p^(-e). The root slack is the excess
valuation in the strong Hensel inequality. No root solver is used.
"""

import functools
import json
import operator
import sys
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import inf, prod
from pathlib import Path

from load_cover import load


def rat(x):
    assert len(x) == 2 and all(type(v) is int for v in x) and x[1] > 0
    return Q(*x)


def form(q, x, n):
    mons = combinations_with_replacement(x, n)
    return sum(a * prod(m) for a, m in zip(q, mons, strict=True))


def certify(p, pt, src, o, T, K, U, J, d, s, ts):
    def valuation(a):
        if not a:
            return inf
        if p == 2:
            return (a.numerator & -a.numerator).bit_length() - (
                a.denominator & -a.denominator
            ).bit_length()

        def v(n):
            if n % p:
                return 0
            e = 0
            while not n % pp:
                e += 64
                n //= pp
            while not n % p:
                e += 1
                n //= p
            return e

        pp = p**64
        return v(a.numerator) - v(a.denominator)

    class Ball:
        def __init__(self, x, e=inf):
            self.x = Q(x)
            self.e = e

        def __add__(self, b):
            if not isinstance(b, Ball):
                b = Ball(b)
            return Ball(self.x + b.x, min(self.e, b.e))

        __radd__ = __add__

        def __neg__(self):
            return Ball(-self.x, self.e)

        def __sub__(self, b):
            return self + (-b)

        def __mul__(self, b):
            if not isinstance(b, Ball):
                b = Ball(b)
            return Ball(
                self.x * b.x,
                min(self.e + b.e, self.e + valuation(b.x), b.e + valuation(self.x)),
            )

        __rmul__ = __mul__

        def __truediv__(self, b):
            if not isinstance(b, Ball):
                b = Ball(b)
            e = valuation(b.x)
            assert e < b.e
            return self * Ball(1 / b.x, b.e - 2 * e)

        def root(self, y):
            assert y
            err = min(self.e, valuation(y * y - self.x))
            loss = valuation(2 * y)
            assert err > 2 * loss, (p, "root", err, loss)
            return Ball(y, err - loss), err - 2 * loss

    x = pt["X"]
    assert len(x) == 4 and all(type(a) is int for a in x) and any(a % p for a in x)
    assert min(valuation(xi - yi) for xi, yi in zip(x, src[0], strict=True)) >= 120
    r, g = o["F"], o["G"]

    def gradient(q):
        def fx(i, z):
            xx = x.copy()
            xx[i] += z
            return form(q, xx, 2)

        return [(fx(i, 1) - fx(i, -1)) // 2 for i in range(4)]

    a, b = gradient(r), gradient(g)
    det = min(
        valuation(a[i] * b[j] - a[j] * b[i]) for i, j in combinations(range(4), 2)
    )
    n = min(valuation(form(r, x, 2)), valuation(form(g, x, 2)))
    assert n > 2 * det
    X = [Ball(q, n - det) for q in x]
    ev, od, top, bot, C = T
    w, sw = (form(o["f"], X, 2) / o["m"]).root(rat(pt["w"]))
    v, sv = (form(ev, X, 4) + w * form(od, X, 3)).root(rat(pt["v"]))
    assert min(valuation(w.x - rat(src[1])), valuation(v.x - rat(src[2]))) >= 120

    def part(qs):
        assert len(qs) in (2, 4)
        return sum(
            form(q, X, n) * c for n, (q, c) in enumerate(zip(qs, (w * v, v, w, 1)), 1)
        )

    u, j, A, V = part(U), part(J), part(top), part(bot) + C * v * v

    def is_square(f):
        vf = valuation(f.x)
        assert f.e - vf > 2 * valuation(2)
        if vf % 2:
            return False
        h = f.x / (Q(p) ** vf)
        if p == 2:
            return (h.numerator - h.denominator) % 8 == 0
        return pow(h.numerator * h.denominator, (p - 1) // 2, p) == 1

    assert is_square(A / (V * s))
    report = {
        "base": [n - det, w.e, v.e],
        "slack": [n - 2 * det, sw, sv],
        "classes": {},
    }
    assert set(pt["branches"]) == set(map(str, ts))
    for t in ts:
        rows = pt["branches"][str(t)]
        assert 1 <= len(rows) <= 2
        if len(rows) > 1:
            assert rat(rows[0]["R"]) == -rat(rows[1]["R"])
        reports = []
        for obj in rows:
            R, sR = (u * u - K * j * j).root(rat(obj["R"]))
            assert len(obj["z"]) == 2
            first, second = map(rat, obj["z"])
            assert first == -second
            W = (u + R) / (d * V * t)
            if len(rows) == 1:
                assert not is_square((u - R) / (d * V * t)), ("omitted R branch", p, t)
            z, sz = W.root(first)
            z2, sz2 = W.root(second)
            assert z.e == z2.e and sz == sz2
            reports.append({"R": R.e, "z": z.e, "slack": [sR, sz]})
        report["classes"][str(t)] = reports
    return report


def verify(i, src=Path("."), path=Path("."), cache=None, decoded=None):
    info = json.loads((path / f"adic8_{i}.json").read_text())
    e, o, T, K, U, J, d, s, classes, pts, _inf0 = (
        load(i, src, cache) if decoded is None else decoded
    )
    assert (info["row"], info["k7"], info["K"], info["d"], info["classes"]) == (
        i,
        s,
        K,
        d,
        classes,
    )
    assert sorted(map(int, info["finite"])) == e["S"][1:]
    stats = {}
    for p in e["S"][1:]:
        row = certify(
            p, info["finite"][str(p)], pts[str(p)], o, T, K, U, J, d, s, classes
        )
        rr = functools.reduce(operator.iadd, row["classes"].values(), [])
        slack = min(row["slack"] + [m for r in rr for m in r["slack"]])
        digits = min(row["base"] + [r[z] for r in rr for z in ["R", "z"]])
        assert min(slack, digits) >= 300
        print(
            i,
            p,
            "digits",
            digits,
            "minimum slack",
            slack,
            "z roots",
            2 * len(rr),
            flush=True,
        )
        stats[str(p)] = row
    expected = path / f"margins8_{i}.json"
    if expected.exists():
        assert stats == json.loads(expected.read_text())
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for i in map(int, sys.argv[1:]):
        verify(i)
