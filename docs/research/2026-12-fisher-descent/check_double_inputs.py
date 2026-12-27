"""Independent local alpha audit and low-degree identities for double32 data."""

import json
import sys
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, prod
from pathlib import Path

from eta_lift import input_data, multiply, norm, rational_square


def root(q):
    q = Q(q)
    if q < 0:
        return None
    r = Q(isqrt(q.numerator), isqrt(q.denominator))
    if r * r == q:
        return r
    return None


def square_k(q, d):
    a, b = q
    if not b:
        return root(a) is not None or root(Q(a, d)) is not None
    h = root(norm(q, d))
    if h is None:
        return False
    for n in (h, -h):
        u = root((a + n) / 2)
        if u:
            v = b / (2 * u)
            return u * u + d * v * v == a and 2 * u * v == b
    return False


def ev(c, a, b):
    return sum(x * a ** (len(c) - 1 - j) * b**j for j, x in enumerate(c))


def check(i, src=Path(".")):
    A, B, S, d, s, eta, u = input_data(i, src)
    e = json.loads((src / f"lfour{i}_1.json").read_text())[0]
    doc = json.loads((src / f"double32_{i}.json").read_text())
    alpha = e["alpha"]
    assert len(e["forms"]) == 1 and len(e["witnesses"]) == 1
    q, w = e["forms"][0]
    V = doc["V"]
    assert len(q) == len(w) == 5 and len(V) == 7
    # An identity of degree at most twelve follows from thirteen distinct inputs.
    for j in range(-6, 7):
        a, b = ev(q, j, 1), ev(w, j, 1)
        assert ev(V, j, 1) ** 2 == b * (b * b + A * a * b + B * a * a)
    z = doc["u"]
    ua = tuple(z["alpha"])
    assert (
        tuple(z["one"]) == (1, 0)
        and tuple(z["eta"]) == u
        and tuple(z["both"]) == multiply(ua, u, d)
    )
    assert root(Q(norm(ua, d), alpha))
    assert all(
        root(prod(v)) is None
        for k in [1, 2, 3]
        for v in combinations((B, alpha, eta), k)
    )
    places = e["witnesses"][0]
    assert sorted(map(int, places)) == S
    for p in S:
        a, b = places[str(p)]
        x, y = ev(q, a, b), ev(w, a, b)
        assert rational_square(x, p)
        assert root(Q(y, alpha)) and ev(V, a, b)
        # Compare the second coordinate via the *exact* field square
        # 4 u_alpha Q (W/Q-theta) at the supplied rational parameters.
        val = (4 * y + 2 * A * x, -2 * s * x)
        assert norm(val, d) and square_k(multiply(ua, val, d), d)
    print(
        i, "sextic, twists and alpha coordinates checked", len(S), "places", flush=True
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for i in map(int, sys.argv[1:] or [12, 16]):
        check(i)
