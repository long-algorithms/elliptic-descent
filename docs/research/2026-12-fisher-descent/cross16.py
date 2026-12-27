"""Independent p-adic evaluation of the unexpanded trace using PARI."""

import json
from itertools import combinations
from itertools import combinations_with_replacement as tuples
from math import prod

from cypari import pari as P

from pairs7 import get


def load(path):
    with open(path) as f:
        return json.load(f)


K = 1646853330721
data = load("theta7.json")
c7 = load("comp7.json")
o, T, scale, active = get()


def evalq(x, row, j):
    return sum(
        P(str(a)) * prod(x[i] for i in I)
        for a, I in zip(row, tuples(range(4), j), strict=True)
    )


def chart(p, offset):
    s = load("direct7.json")[str(p)][0]

    def jac(x, h):
        r = [0] * 4
        for a, (i, j) in zip(o[h], tuples(range(4), 2)):
            r[i] += x[j] * a
            r[j] += x[i] * a
        return r

    def matrix(x, i, j):
        a = jac(x, "F")
        b = jac(x, "G")
        return a[i], a[j], b[i], b[j], a[i] * b[j] - a[j] * b[i]

    def quality(ij):
        return P(matrix(s, *ij)[-1]).valuation(p)

    i, j = min(combinations(range(4), 2), key=quality)
    d = int(quality((i, j)))
    assert d < 30
    A, B = [k for k in range(4) if k not in (i, j)]
    if not s[A] % p:
        A, B = B, A
    change = p ** (2 * d + 6) * offset
    x = [P(z) + P(f"O({p}^180)") for z in s]
    x[A] += change
    for _ in range(7):
        a, b, c, e, h = matrix(x, i, j)
        f, g = [evalq(x, o[k], 2) for k in ("F", "G")]
        if min(f.valuation(p), g.valuation(p)) >= 110:
            break
        x[i] -= (e * f - b * g) / h
        x[j] -= (a * g - c * f) / h
    for k in ["F", "G"]:
        assert evalq(x, o[k], 2).valuation(p) >= 80
    return x


def pair(z):
    return tuple(P(k) for k in z)


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def times(t, x):
    return t * x[0], t * x[1]


def mult(x, y):
    return x[0] * y[0] + K * x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def norm(x):
    return x[0] ** 2 - K * x[1] ** 2


def inv(x):
    return x[0] / norm(x), -x[1] / norm(x)


def lin(z, x):
    t = (0, 0)
    for a, b in zip(z, x, strict=True):
        t = add(t, mult(pair(a), b))
    return t


def raw(x, w, v):
    # Evaluate the mixed coordinates and corrections before any polynomial divisions.
    X = [(a, 0) for a in x]

    def kval(s, j):
        return tuple(evalq(x, row, j) for row in zip(*s))

    Y = [times(1 / v, add(kval(a, 3), times(w, kval(b, 2)))) for a, b in data["forms"]]
    l, m = [lin(z, Y) for z in data["tangent"][0]]
    a, b = [lin(z, X) for z in data["plane"]]
    u, z = map(pair, data["mu"])
    q = pair(data["q"])
    tau = add(mult(u, add(l, a)), mult(mult(q, z), add(m, b)))
    g = times(2, add(mult(l, a), times(-1, mult(q, mult(m, b)))))
    y0 = list(map(P, c7["l0"]))
    V = [evalq(x, row, 2) for row in zip(*c7["transfer"])]
    J = list(tuples(range(4), 2))
    Y7 = [
        (sum(y0[j] * V[J.index(tuple(sorted((i, j))))] for j in range(4)) / w, 0)
        for i in range(4)
    ]
    yt = lin(data["y"], Y7)
    correction = add(times(P(1) / 2, yt), mult(g, inv(mult(pair(data["cc"]), yt))))
    R = times(w, add(tau, correction))
    return mult(mult(pair(data["multiplier"]), pair(data["norm"][:2])), R)


def pm(x):
    return x, -x


def check(p, shift):
    x = chart(p, shift)
    ev, od, top, bot, C = T
    a, b, c, d = [evalq(x, z, j) for j, z in enumerate(top, 1)]
    j, k = [evalq(x, z, i) for i, z in enumerate(bot, 1)]
    s = []
    for w in pm((evalq(x, o["f"], 2) / o["m"]).sqrt()):
        vv = evalq(x, ev, 4) + w * evalq(x, od, 3)
        if not vv.issquare():
            continue
        for v in pm(vv.sqrt()):
            D0 = j * w + k + P(str(C)) * v
            D1 = a * w + b + (c * w + d) / v
            if not (D1 / (scale * D0)).issquare():
                continue
            U, J = times(1 / D0, raw(x, w, v))
            z = U * U - K * J * J
            assert z.issquare()
            for h in pm(z.sqrt()):
                y = (U + h) / 641101494
                assert y.padicprec(p) - y.valuation(p) > 8
                s.append(int(P.hilbert(y.lift(), 1365, p)))
    assert s and len(set(s)) == 1
    print("PARI", p, shift, s, flush=True)
    return s[0]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for k in (0, 1, 2):
        signs = [check(p, k) for p in active]
        assert signs == [1, 1, -1, -1, -1]
