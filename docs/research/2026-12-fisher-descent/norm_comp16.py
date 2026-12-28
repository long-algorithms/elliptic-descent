"""Exact binary reduction on the second Fisher 16 pencil."""

from comp_tangent16 import data
from reduce_comp16 import det, M, read, unpack, entries, matrix, congruence
from math import lcm


def mul(X, Y):
    return [
        [sum(a * b for a, b in zip(row, col, strict=True)) for col in zip(*Y)]
        for row in X
    ]


def det2(A):
    return A[0][0] * A[1][1] - A[0][1] * A[1][0]


def load(name):
    return [list(map(unpack, row)) for row in read(name)]


def reduced():
    F = load("bin16")
    assert len(F) == 2 and all(len(row) == 2 for row in F)
    assert F[0][1] == F[1][0] and det2(F) != 0
    xs = [x for row in F for v in row for x in entries(v)]
    assert max(x.numerator.bit_length() for x in xs) == 681
    assert lcm(*(int(x.denominator) for x in xs)).bit_length() == 339
    return F


def check():
    U, B, _ = data()
    h = load("h16b")[0][0]
    C = load("cov16")
    F = reduced()
    assert h != 0 and det2(C) != 0
    R = matrix(list(map(unpack, read("transfer_comp16"))))
    T = [[h * M(a.bar()) for a in row] for row in U[:2]]
    A = congruence(R, T)
    d = det2(A)
    assert d != 0
    Q = [[A[1][1] / d, -A[0][1] / d], [-A[1][0] / d, A[0][0] / d]]
    assert congruence(Q, C) == F
    Z = mul(mul(C, Q), T)
    assert congruence(R, Z) == F
    t = (-det2(F) / det(B)).sqrt()
    assert t * t * det(B) == -det2(F)
    print("Checked rank-two reduction and discriminant class", flush=True)
    return F, Z


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check()
