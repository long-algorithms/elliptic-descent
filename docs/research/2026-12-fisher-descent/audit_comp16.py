"""Standalone rational check of every entry of the Fisher 16 compression."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations
from functools import lru_cache
import json


def read(name):
    with open(name + ".json") as f:
        return json.load(f)


def vector(row):
    assert len(row) == 8
    return tuple(map(F, row))


zero = (F(0),) * 8
unit = (F(1),) + zero[1:]
theta = read("theta7_16")
q, h = ([F(x) for x in theta[name]] for name in ("q", "delta"))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def scale(x, t):
    return tuple(t * a for a in x)


@lru_cache(None)
def mon(i, j, k):
    # r^i epsilon^j e^k in the tower, by direct monomial reduction.
    if k >= 2:
        return add(scale(mon(i, j, k - 2), h[0]), scale(mon(i + 1, j, k - 2), h[1]))
    if j >= 2:
        return add(scale(mon(i, j - 2, k), q[0]), scale(mon(i + 1, j - 2, k), q[1]))
    if i >= 2:
        return scale(mon(i - 2, j, k), 288950584484881)
    return tuple(F(l == i + 2 * j + 4 * k) for l in range(8))


def mul(x, y):
    z = zero
    for i, a in enumerate(x):
        if not a:
            continue
        for j, b in enumerate(y):
            if b:
                z = add(
                    z,
                    scale(
                        mon(*[((i >> s) & 1) + ((j >> s) & 1) for s in range(3)]), a * b
                    ),
                )
    return z


def det(M):
    d = zero
    for perm in permutations(range(4)):
        term = unit
        for i, j in enumerate(perm):
            term = mul(term, M[i][j])
        n = sum(x > y for i, x in enumerate(perm) for y in perm[i + 1 :])
        d = add(d, scale(term, (-1) ** n))
    return d


pairs = list(combinations_with_replacement(range(4), 2))


def mat(rows):
    assert len(rows) == 10
    return [
        [vector(rows[pairs.index(tuple(sorted((i, j))))]) for j in range(4)]
        for i in range(4)
    ]


def verify():
    A = mat(read("short_comp_16")["quad"])
    doc = read("compressed16")
    c = vector(doc["scalar"])
    m = int(doc["modulus"])
    assert c != zero and m > 0
    B = mat(doc["quad"])
    assert all(
        x.denominator == 1 and x.numerator.bit_length() <= 174
        for row in B
        for col in row
        for x in col
    )
    X = []
    for row in doc["change"]:
        assert len(row) == 16
        X.append([vector(row[i : i + 4] + [0] * 4) for i in range(0, 16, 4)])
    assert len(X) == 4 and det(X) != zero and det(B) != zero
    for i, j in pairs:
        z = zero
        for u, v in pairs:
            t = mul(X[i][u], X[j][v])
            if u != v:
                t = add(t, mul(X[i][v], X[j][u]))
            z = add(z, mul(t, A[u][v]))
        assert mul(c, z) == scale(B[i][j], m * m)
    print("verified ten products, nonsingular change and 174-bit bound")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    verify()
