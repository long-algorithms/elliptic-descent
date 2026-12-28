"""Exact equivalence of the Fisher 12 norm equation to a smaller binary form."""

from math import lcm
from check_reduce2 import (
    M,
    unpack,
    matrix,
    read,
    entries,
    inputs,
    verify,
    congruence,
    det,
)
from section12 import norm


def binary_det(B):
    return B[0][0] * B[1][1] - B[0][1] * B[1][0]


def multiply(A, B):
    return [
        [sum(a * b for a, b in zip(row, col, strict=True)) for col in zip(*B)]
        for row in A
    ]


def reduced():
    doc = read("norm_small12")
    F = [[unpack(t) for t in row] for row in doc["gram"]]
    assert len(F) == 2 and all(len(row) == 2 for row in F)
    assert F[0][1] == F[1][0] and binary_det(F) != 0
    coords = [a for row in F for x in row for a in entries(x)]
    assert max(a.numerator.bit_length() for a in coords) == 401
    assert lcm(*(int(a.denominator) for a in coords)) == 303753
    return F


def check():
    U, B = verify(*inputs())
    doc = read("norm_small12")
    h = unpack(doc["scalar"])
    C = [[unpack(t) for t in row] for row in doc["covectors"]]
    assert len(C) == 2 and all(len(row) == 2 for row in C)
    assert h != 0 and binary_det(C) != 0
    R = matrix(list(map(unpack, read("rank_two12"))))
    T = [[h * M(a.bar()) for a in row] for row in U[:2]]
    A = congruence(R, T)
    d = binary_det(A)
    assert d != 0
    Q = [[A[1][1] / d, -A[0][1] / d], [-A[1][0] / d, A[0][0] / d]]
    F = reduced()
    assert congruence(Q, C) == F
    Z = multiply(multiply(C, Q), T)
    assert congruence(R, Z) == F
    delta = -binary_det(F)
    t = (delta / det(B)).sqrt()
    assert t * t * det(B) == delta
    print("Exact pullback checked, discriminant square class verified")
    print(
        "Absolute norm numerator lengths",
        int(norm(R[0][0]).numerator).bit_length(),
        int(norm(F[0][0]).numerator).bit_length(),
    )
    return F, Z


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check()
