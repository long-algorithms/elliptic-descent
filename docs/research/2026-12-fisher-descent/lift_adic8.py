"""Adic continuation of the direct_eight coordinates. Usage: python lift_adic8.py 12 16."""

import json
import sys
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

from check8 import certify
from check_four import ij, label
from check_local import value
from check_seven import root
from load_cover import load


def val(a, p):
    if not a:
        return 10**8
    z = abs(a.numerator)
    if z % p:
        return -val(a.denominator, p) if a.denominator % p == 0 else 0
    lo, hi = 1, 2
    while not z % p**hi:
        lo, hi = hi, 2 * hi
    while lo + 1 < hi:
        j = (lo + hi) // 2
        if z % p**j:
            hi = j
        else:
            lo = j
    return lo


def reduced(x, M):
    return x.numerator * pow(x.denominator, -1, M) % M


def lift_base(o, x, p, N):
    x = x.copy()
    M = p**N

    def deriv(q):
        r = [0] * 4
        for a, (i, j) in zip(q, ij, strict=True):
            r[i] += a * x[j]
            r[j] += a * x[i]
        return r

    for _ in range(16):
        F, G = [value(o[h], x, 2) for h in ["F", "G"]]
        a, b = deriv(o["F"]), deriv(o["G"])

        def det(i, j, a=a, b=b):
            return a[i] * b[j] - a[j] * b[i]

        d, i, j = min((val(det(i, j), p), i, j) for i, j in combinations(range(4), 2))
        n = min(val(F, p), val(G, p))
        assert n > 2 * d
        if n >= N:
            return x
        D = det(i, j)
        x[i] = (x[i] - reduced(Q(F * b[j] - G * a[j], D), M)) % M
        x[j] = (x[j] - reduced(Q(G * a[i] - F * b[i], D), M)) % M
    raise ArithmeticError("Newton failed on two quadrics")


def extend(r, a, p, N):
    """Continue a chosen nonzero simple local square root, including p=2."""
    e = val(r, p)
    factor = Q(p) ** e
    u = r / factor
    b = a / factor**2
    assert val(b, p) == 0
    M = p**N
    u = reduced(u, M)
    for _ in range(16):
        n = val(u * u - b, p)
        assert n > 2 * (p == 2)
        if n >= N:
            return u * factor
        u = (u - reduced((u * u - b) / (2 * u), M)) % M
    raise ArithmeticError("Newton failed on square root")


def pair(x):
    return [x.numerator, x.denominator]


def make_point(o, T, k, U, J, d, scale, classes, p, src, N):
    x, w0, v0 = src
    x = lift_base(o, x, p, N + 8)
    w = extend(Q(*w0), Q(value(o["f"], x, 2), o["m"]), p, N + 6)
    ev, od, top, bot, C = T
    v = extend(Q(*v0), value(ev, x, 4) + w * value(od, x, 3), p, N + 4)

    def part(rows):
        return sum(
            a * value(q, x, j + 1)
            for j, (q, a) in enumerate(zip(rows, (w * v, v, w, 1)))
        )

    u, j, A, V = part(U), part(J), part(top), part(bot) + C * v * v
    assert A and V and not label(A / (scale * V), p)
    b = u * u - k * j * j
    rho = extend(root(b, p, 160), b, p, N + 2)
    docs = {}
    for t in classes:
        lifts = []
        for R in [-rho, rho]:
            c = (u + R) / (d * V * t)
            if c and not label(c, p):
                z = extend(root(c, p, 80), c, p, N)
                lifts.append({"R": pair(R), "z": [pair(z), pair(-z)]})
        assert lifts, ("no lift", p, t)
        docs[str(t)] = lifts
    return {"X": x, "w": pair(w), "v": pair(v), "branches": docs}


def make(i, src=Path("."), N=448, cache=None):
    e, o, T, k, U, J, d, s, classes, points, _inf = load(i, src, cache)
    assert d.denominator == 1
    d = int(d)
    doc = {
        "row": i,
        "working_digits": N,
        "k7": s,
        "classes": classes,
        "K": k,
        "d": d,
        "finite": {},
    }
    margins = {}
    for p in e["S"][1:]:
        w = make_point(o, T, k, U, J, d, s, classes, p, points[str(p)], N)
        margins[str(p)] = certify(p, w, points[str(p)], o, T, k, U, J, d, s, classes)
        doc["finite"][str(p)] = w
        print(
            i,
            p,
            "branches per class",
            *[len(v) for v in w["branches"].values()],
            flush=True,
        )
    Path(f"margins8_{i}.json").write_text(
        json.dumps(margins, separators=(",", ":")) + "\n"
    )
    Path(f"adic8_{i}.json").write_text(json.dumps(doc, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for i in map(int, sys.argv[1:]):
        make(i, cache=Path(f"cache_{i}.json"))
