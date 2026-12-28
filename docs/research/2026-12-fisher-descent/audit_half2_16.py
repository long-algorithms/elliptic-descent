"""Check the reduced point with plain rational polynomials, then mutate inputs."""

from fractions import Fraction as Q
from pathlib import Path
import json


def read(name):
    return json.loads(Path(__file__).with_name(name + ".json").read_text())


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
    assert Z != zero
    f = [[tuple(map(Q, v)) for v in row] for row in read("bin16")]
    assert f[0][1] == f[1][0]
    left = add(mul(f[0][0], mul(X, X)), mul(f[1][1], mul(Y, Y)))
    left = add(left, scale(mul(f[0][1], mul(X, Y)), 2))
    assert left == mul(Z, Z)


def run():
    doc = read("norm_point16")
    audit(doc)
    alt = read("norm_alt16")
    audit(alt)
    assert max(abs(int(x)).bit_length() for row in doc for x in row) == 1778
    assert max(abs(int(x)).bit_length() for row in alt for x in row) == 3285
    for i in range(24):
        altered = [row[:] for row in doc]
        j, k = divmod(i, 8)
        altered[j][k] = str(int(altered[j][k]) + 1)
        try:
            audit(altered)
        except AssertionError:
            continue
        raise AssertionError("mutation accepted")
    print("Independent polynomial substitution passed and 24 mutations rejected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
