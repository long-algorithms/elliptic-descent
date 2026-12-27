"""Enclose both real branches of z with dyadic rational bounds."""

import json
import sys
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

from check_local import value
from load_cover import load


class Box:
    def __init__(self, a, b=None):
        self.a = Q(a)
        self.b = self.a if b is None else Q(b)
        assert self.a <= self.b

    def __add__(self, c):
        if not isinstance(c, Box):
            c = Box(c)
        return Box(self.a + c.a, self.b + c.b)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.b, -self.a)

    def __sub__(self, c):
        return self + (-c)

    def __mul__(self, c):
        if not isinstance(c, Box):
            c = Box(c)
        t = [x * y for x in (self.a, self.b) for y in (c.a, c.b)]
        return Box(min(t), max(t))

    __rmul__ = __mul__

    def __truediv__(self, c):
        if not isinstance(c, Box):
            c = Box(c)
        assert c.a * c.b > 0
        return self * Box(1 / c.b, 1 / c.a)

    def pad(self, bits):
        m = 2**bits
        l = self.a * m
        r = self.b * m
        gap = (r - l) // 16 + 4
        return Box(Q(l // 1 - gap, m), Q(r // 1 + gap, m))

    def root(self, sign=1, bits=1200):
        assert self.a > 0
        m = 2**bits
        l = isqrt((self.a * m * m) // 1)
        r = isqrt((self.b * m * m) // 1)
        gap = (r - l) // 16 + 4
        return sign * Box(Q(l - gap, m), Q(r + gap, m))

    def save(self):
        return [[x.numerator, x.denominator] for x in (self.a, self.b)]


def real(i, src=Path("."), cache=None):
    _e, o, T, K, U, J, d, s, classes, _, inf = load(i, src, cache)
    j, lo, hi, sw, sv = inf
    F, G = o["F"], o["G"]

    def coords(n, m):
        def part(q):
            return q[9], (q[3] + j * q[6]) * m + n * q[8], value(q, [m, j * m, n, 0], 2)

        a, b, c = part(F)
        h, u, v = part(G)
        Z = a * u - h * b
        return [Z * m, j * Z * m, n * Z, h * c - a * v]

    def sign(n, m):
        t = value(F, coords(n, m), 2)
        assert t
        return int(t > 0)

    m = 10**8
    a = sign(lo, m)
    assert sign(hi, m) != a
    for _ in range(1360):
        mid = lo + hi
        m *= 2
        lo *= 2
        hi *= 2
        if sign(mid, m) == a:
            lo = mid
        else:
            hi = mid
    b = Box(Q(lo, m), Q(hi, m))
    X = [x.pad(1280) for x in coords(b, 1)]
    ev, od, top, bot, C = T
    w = (value(o["f"], X, 2) / o["m"]).root(sw, 1152)
    v = (value(ev, X, 4) + w * value(od, X, 3)).root(sv, 1024)

    def part(rows):
        return sum(
            a * value(q, X, n + 1)
            for n, (a, q) in enumerate(zip([w * v, v, w, 1], rows))
        )

    A, V, u, j0 = part(top), part(bot) + C * v * v, part(U), part(J)
    assert (A / (V * s)).a > 0
    rho = (u * u - K * j0 * j0).root(bits=896)
    doc = {
        "row": i,
        "parameter": b.save(),
        "X": [x.save() for x in X],
        "w": w.save(),
        "v": v.save(),
        "branches": {},
    }
    for t in classes:
        rows = []
        for R in [-rho, rho]:
            c = (u + R) / (d * V * t)
            assert c.a * c.b > 0
            if c.a > 0:
                z = c.root(bits=768)
                rows.append({"R": R.save(), "z": [z.save(), (-z).save()]})
        assert rows
        doc["branches"][str(t)] = rows
        print(i, t, "real lifts", len(rows) * 2, flush=True)
    Path(f"real8_{i}.json").write_text(json.dumps(doc, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for i in map(int, sys.argv[1:]):
        real(i, cache=Path(f"cache_{i}.json"))
