"""Check quartic-field points on pencil members, using only rational arithmetic.

Give an entry number, the fifth-stage dlfour JSON and the saved point.
The point is an eight-component column over Q(sqrt(K)) representing
four coordinates over Q(sqrt(K), sqrt(q)).
"""

import json
import sys
from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations
from math import isqrt
from pathlib import Path

K_VALUES = {
    3: 1242408188659,
    12: 828680528299,
    13: -1605262625535,
    16: 288950584484881,
}
PAIRS = list(combinations_with_replacement(range(4), 2))


def square(x):
    return (
        x >= 0
        and isqrt(x.numerator) ** 2 == x.numerator
        and isqrt(x.denominator) ** 2 == x.denominator
    )


def determinant(f, g):
    """Monic det(X Hess(f)+Hess(g)), low-degree terms first."""

    def entry(h, i, j):
        return h[PAIRS.index((min(i, j), max(i, j)))] * (1 + (i == j))

    H = [0] * 5
    for sigma in permutations(range(4)):
        p = [(-1) ** sum(sigma[i] > sigma[j] for i, j in PAIRS)]
        for i, j in enumerate(sigma):
            a, b = entry(f, i, j), entry(g, i, j)
            p = [a * y + b * x for y, x in zip([0] + p, p + [0], strict=True)]
        H = [u + v for u, v in zip(H, p, strict=True)]
    assert H[4]
    return [Q(x, H[4]) for x in H]


def parameters(o, K):
    """Recover a and q by centering the rational determinant quartic."""
    D = o["D"]
    r, s = (Q(*x) for x in o["d"])
    assert s and not square(D) and not square(K)
    H = determinant(o["F"], o["G"])
    u = -H[3] / 4
    v = -(H[1] + 2 * H[2] * u + 3 * H[3] * u * u + 4 * u**3) / (D * s)
    # H(X) = Norm((X-u-v sqrt(D))^2-(r+s sqrt(D))/4).
    for x in range(5):
        y = x - u
        assert (
            sum(c * x**i for i, c in enumerate(H))
            == (y * y + D * v * v - r / 4) ** 2 - D * (2 * v * y + s / 4) ** 2
        )
    n = r * r - D * s * s
    assert square(n / K)
    b = Q(isqrt((n / K).numerator), isqrt((n / K).denominator))
    # a = u - D v s / (r + b sqrt(K)).
    z = -v / s
    w, t = z * r, -z * b
    a = (u + w, t)
    q = (w * w + K * t * t - D * v * v, 2 * w * t + b / 4)
    assert not square(q[0] ** 2 - K * q[1] ** 2)
    return a, q


def verify(index, o, point):
    K = K_VALUES[index]
    a, q = parameters(o, K)

    def plus(x, y):
        return (x[0] + y[0], x[1] + y[1])

    def times(x, y):
        return (x[0] * y[0] + K * x[1] * y[1], x[1] * y[0] + x[0] * y[1])

    def extprod(x, y):
        b, c = x
        d, e = y
        return (
            plus(times(b, d), times(q, times(c, e))),
            plus(times(b, e), times(c, d)),
        )

    def extadd(x, y):
        return (plus(x[0], y[0]), plus(x[1], y[1]))

    Z = (Q(0), Q(0))
    lam = (a, (Q(1), Q(0)))
    # The pencil member is nonsingular.
    h = (Z, Z)
    for c in reversed(determinant(o["F"], o["G"])):
        h = extadd(extprod(h, lam), ((c, Q(0)), Z))
    assert h != (Z, Z)
    (column,) = point
    assert len(column) == 8
    P = [(Q(u), Q(v)) for u, v in column]
    assert any(x != Z for x in P)
    X = list(zip(P[:4], P[4:], strict=True))
    h = (Z, Z)
    for (i, j), f, g in zip(PAIRS, o["F"], o["G"], strict=True):
        coeff = ((a[0] * f + g, a[1] * f), (f, Q(0)))
        h = extadd(h, extprod(coeff, extprod(X[i], X[j])))
    assert h == (Z, Z)
    return a, q


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    i, cover, point = sys.argv[1:]
    verify(
        int(i), json.loads(Path(cover).read_text()), json.loads(Path(point).read_text())
    )
    print(i, "quartic-field point verified")
