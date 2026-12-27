"""Recover possible C5 scales using the first alternating descent pairing.

Run against the initial dlfour and c5 files. The output is a list of triples
(index in the C5 class list, new scale, twisting class). The candidates are
used to build the next covering, whose local points must be checked afresh.
"""

import json
import sys
from math import gcd
from pathlib import Path

from check_local import ETA, local
from descent import P, assign, image, label, mat, sf
from pushout import cons
from quadratic_descent import probes, val


def basis(ys):
    span = {1}
    r = []
    for y in ys:
        if y not in span:
            r.append(y)
            span |= {sf(y * t) for t in span}
    assert span == set(ys)
    return r


def point(A, B, u, p):
    """Point [x:y:sqrt(n)] on the conic with x/y locally square or infinite."""
    if label(u, p) == 0:
        return 1, 0, u
    if label(B * u, p) == 0:
        return 0, 1, B // u
    C = A * A - 4 * B
    for z in probes(A, B, C, p):
        if z and not label(2 * z * u, p):
            w = u * ((z + A) ** 2 - C)
            assert not label(w, p)
            return z, 2 * u, w
    raise ValueError(("no probe", u, p))


def tangent(p, T, x, y, n):
    """Return a local squareclass representative of a nonzero tangent evaluation."""
    a, b, c = T
    v = a * x + b * y
    assert n and label(n, p) == 0
    assert c or v
    if not p:
        # Choose the sign of the square root to add terms of the same sign.
        return 1 if v >= 0 else -1
    h = val(n, p) // 2
    e = min(val(v, p), val(c, p) + h)
    k = 5 if p == 2 else 2
    r = int((P(n // p ** (2 * h)) + P(f"O({p}^{k + 2})")).sqrt().lift()) * p**h
    assert (r * r - n) % (p ** (2 * h + k + 1)) == 0
    for z in [v + c * r, v - c * r]:
        if val(z, p) <= e + int(p == 2):
            return z
    raise ValueError(("Hensel", p))


def pair(A, B, S, u):
    assert B % u == 0
    M = mat([[2 * u, A, 0], [A, 2 * (B // u), 0], [0, 0, -2]])
    X = M.qfsolve()
    assert X.type() == "t_COL" and (X.mattranspose() * M * X)[0] == 0
    assert gcd(*X.python()) == 1
    T = (M * X).python()
    # The tangent is linear on the conic, quadratic on the quartic. Multiply
    # by y (or x at infinity) to get the class of tangent/y (or tangent/x).
    return {
        p: tangent(p, T, x, y, w) * (y or x)
        for p in S
        for x, y, w in [point(A, B, u, p)]
    }


def run(i):
    e, _, _, _, info = json.loads(Path(f"lfour{i}_1.json").read_text())
    A, B, S = [e[k] for k in ["A", "B", "S"]]
    o = json.loads(Path(f"dlfour{i}_1.json").read_text())
    z = json.loads(Path(f"c5_{i}.json").read_text())
    E, O, c = cons(o)
    vals, _ = local(o, z, [v / c for v in E], [v / c for v in O], S, ETA[i])
    groups = {p: image(A, B, p) for p in S}
    ys = assign(S, groups, {p: 0 for p in S})
    ys0 = basis(ys)

    def character(vals):
        return sum(
            (sum(1 for p in S if P.hilbert(vals[p], y, p) < 0) % 2) << j
            for j, y in enumerate(ys0)
        )

    target = character(vals)
    print(i, "basis", ys0, "target", target, "m", o["m"], flush=True)
    M = []
    table = {1: 0}
    for j, u in enumerate(ys0):
        C = character(pair(A, B, S, u))
        print("pair", j, u, C, flush=True)
        assert not (C >> j) & 1
        assert all((C >> k) & 1 == (v >> j) & 1 for k, v in enumerate(M))
        table.update({sf(u * v): C ^ c for v, c in table.items()})
        M.append(C)
    rs = [r for r, c in table.items() if c == target]
    lifts = sorted([(sf(o["m"] * r), r) for r in rs], key=lambda x: abs(x[0]))
    table = [(info["classes"].index(m), m, r) for m, r in lifts]
    print("lifts", i, table, flush=True)
    return table


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    P.setrand(2)
    for key in sys.argv[1:]:
        run(int(key))
