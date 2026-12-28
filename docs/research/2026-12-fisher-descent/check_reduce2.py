"""Exact L-congruence of the new entry 12 matrix. Requires short_comp_12.json."""

from math import prod
from flint import fmpq as Q
from third_pencil import det, extend, read
from quartic9 import key, quadratic

d = 828680528299
K = quadratic(d)
theta = read("theta7_12")
q, delta = [K(*theta[k]) for k in ("q", "delta")]
L = extend(K, q)
M = extend(L, L(delta))

# The coefficient tuple of each coordinate of a row is in this rational basis of L.
basis = [
    L(1),
    L(K(0, 1)),
    L(0, K(Q(542428886303031, 32128), Q(-1527870349, 64256))),
    L(0, K(Q(2571190162002047, 64256), Q(375772689, 8032))),
]


def unpack(row):
    assert len(row) == 8
    return M(*[L(K(*row[t : t + 2]), K(*row[t + 2 : t + 4])) for t in (0, 4)])


def entries(x):
    return [v for u in (x.a, x.b) for c in (u.a, u.b) for v in (c.a, c.b)]


def matrix(row):
    assert len(row) == 10
    return [[row[key(i, j)] for j in range(4)] for i in range(4)]


def congruence(A, X):
    Y = [[sum(a * M(x[i]) for i, a in enumerate(row)) for row in A] for x in X]
    return [
        [sum(a * M(b) for a, b in zip(row, y, strict=True)) for y in X] for row in Y
    ]


def coords(row):
    assert len(row) == 16
    return [
        sum(t * Q(x) for t, x in zip(basis, row[i : i + 4])) for i in range(0, 16, 4)
    ]


def verify(doc, changes):
    m = Q(doc["modulus"])
    assert m > 0 and m == prod(map(Q, doc["factors"]))
    assert len(changes) == 4
    X = list(map(coords, changes))
    assert det(X) != 0
    A = matrix(list(map(unpack, read("short_comp_12")["quad"])))
    B = matrix(list(map(unpack, doc["quad"])))
    assert congruence(A, X) == [[v * M(m * m) for v in row] for row in B]
    assert det(B) != 0
    sizes = [
        (v.numerator.bit_length(), v.denominator.bit_length())
        for row in B
        for x in row
        for v in entries(x)
    ]
    assert tuple(map(max, zip(*sizes))) == (135, 7)
    return [[v / L(m) for v in row] for row in X], B


def inputs():
    return read("reduce2_12"), read("change2_12_0") + read("change2_12_1")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    verify(*inputs())
    print("Entry 12: nonsingular transformation and all ten coefficients verified")
