"""Check the reduced point with plain rational polynomials, then mutate inputs."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
from comp_tangent16 import read, data, check, P, T, entries


def audit(doc):
    theta = read("theta7_16")
    q = tuple(map(Q, theta["q"]))
    delta = tuple(map(Q, theta["delta"]))
    d = 288950584484881
    zero = (Q(0),) * 8

    def basis(i):
        return i % 2, (i // 2) % 2, i // 4

    def monomial(a, b, c):
        if c >= 2:
            return add(
                scale(monomial(a, b, c - 2), delta[0]),
                scale(monomial(a + 1, b, c - 2), delta[1]),
            )
        if b >= 2:
            return add(
                scale(monomial(a, b - 2, c), q[0]),
                scale(monomial(a + 1, b - 2, c), q[1]),
            )
        if a >= 2:
            return scale(monomial(a - 2, b, c), d)
        return tuple(Q(int(i == a + 2 * b + 4 * c)) for i in range(8))

    def add(x, y):
        return tuple(a + b for a, b in zip(x, y, strict=True))

    def scale(x, t):
        return tuple(a * t for a in x)

    table = [
        [monomial(*(a + b for a, b in zip(basis(i), basis(j)))) for j in range(8)]
        for i in range(8)
    ]

    def mul(x, y):
        out = zero
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                out = add(out, scale(table[i][j], a * b))
        return out

    X, Y, Z = [tuple(map(Q, row)) for row in doc]
    t = tuple(Q(str(a)) for a in entries(T))
    w = [X, Y, scale(Z, P), mul(t, Z)]
    polar = [zero] * 4
    val = zero
    for (i, j), row in zip(
        combinations_with_replacement(range(4), 2),
        read("compressed16")["quad"],
        strict=True,
    ):
        a = tuple(map(Q, row))
        val = add(val, scale(mul(a, mul(w[i], w[j])), 1 if i == j else 2))
        polar[i] = add(polar[i], mul(a, w[j]))
        if i != j:
            polar[j] = add(polar[j], mul(a, w[i]))
    assert val == zero and any(z != zero for z in polar)


def run():
    doc = read("conic_point16")
    audit(doc)
    model = data()
    check(doc, model)
    for i in range(24):
        altered = [row[:] for row in doc]
        j, k = divmod(i, 8)
        altered[j][k] = str(int(altered[j][k]) + 1)
        try:
            check(altered, model)
        except AssertionError:
            continue
        raise AssertionError("mutation accepted")
    print("Independent polynomial substitution passed and 24 mutations rejected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
