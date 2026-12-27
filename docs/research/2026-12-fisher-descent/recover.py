"""Verify a primitive projective point from search.py and map it to Fisher's twist."""

import json
import sys
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import gcd


def quad(c, v):
    return sum(
        a * v[i] * v[j]
        for a, (i, j) in zip(
            c, combinations_with_replacement(range(len(v)), 2), strict=True
        )
    )


def binary(c, u, v):
    return sum(a * u ** (len(c) - 1 - i) * v**i for i, a in enumerate(c))


def recover(number, k, h, v):
    assert len(v) == 4 and gcd(*v) == 1 and number in (1, 2)
    group = json.load(open("covers4.json"))[number - 1]
    (z,) = [
        z
        for row in group["candidates"]
        if row["k"] == k
        for z in row["lifts"]
        if z["h"] == h
    ]
    assert not quad(z["F"], v) and not quad(z["G"], v)
    x, y, u, t = [quad(r, v) for r in z["map"][:4]]
    assert x or y
    w = k * binary(group["conic"][2], u, t)
    data = json.load(open("fisher.json"))
    q, r, s = [binary(c, x, y) for c in data["forms"][number - 1]]
    assert w and w * w == q
    X = Q(r, q)
    Y = (Q(s, w**3) - X) / 2
    a, b = data["curve"][3:]
    assert Y * Y + X * Y == X**3 + a * X + b and 2 * Y + X
    return X, Y


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    j, k, h, *v = map(int, sys.argv[1:])
    print(*recover(j, k, h, v))
