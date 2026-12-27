"""32-coverings in the fibres over ±2x8 and their rational translates.

Run after FOUR.md and the mixed input and sixth-stage orientation checks.
Maps use the monomial order of check_four.py.
"""

import json
from fractions import Fraction
from itertools import combinations
from math import isqrt, prod
from pathlib import Path

from flint import fmpq as Q
from sympy import Matrix, Poly, expand, symbols

from check_four import square
from eta_lift import input_data, multiply, norm, verify
from quartic9 import quadratic


def product(p, q):
    return [
        sum(p[i] * q[j] for i in range(len(p)) for j in range(len(q)) if i + j == k)
        for k in range(len(p) + len(q) - 1)
    ]


def root_of_polynomial(v):
    n = len(v) // 2
    assert len(v) == 2 * n + 1 and v[0]
    c = isqrt(v[0])
    assert c * c == v[0]
    z = [c]
    for k in range(1, n + 1):
        a = v[k] - sum(z[j] * z[k - j] for j in range(1, k))
        t, r = divmod(a, 2 * c)
        assert r == 0
        z.append(t)
    assert product(z, z) == v
    return z


def monic_check(v):
    z = v[0]
    b = v[1] / (2 * z)
    g = (v[2] / z - b * b) * Q(1, 2)
    assert [z * t for t in product([Q(1), b, g], [Q(1), b, g])] == v


def output(i):
    A, B, _S, d, s, eta, u = input_data(i)
    verify(i)
    e, c, mid, top, _ = json.loads(Path(f"lfour{i}_1.json").read_text())
    assert (A, B) == (e["A"], e["B"])
    alpha = e["alpha"]
    q, w = e["forms"][0]
    # V^2=W(W^2+AWQ+BQ^2).
    poly = [
        a + A * b + B * h
        for a, b, h in zip(product(w, w), product(w, q), product(q, q), strict=True)
    ]
    V = root_of_polynomial(product(w, poly))
    L = quadratic(d)
    th = L(Q(-A, 2), Q(s, 2))
    monic_check([L(x) - th * y for x, y in zip(w, q, strict=True)])
    assert square(Fraction(w[0], alpha))
    monic_check(list(map(Q, w)))
    # 4*(W0-theta Q0) differs by a square and has integral coordinates.
    ua = (4 * w[0] + 2 * A * q[0], -2 * s * q[0])
    assert all(
        not square(prod(v))
        for k in range(1, 4)
        for v in combinations([B, alpha, eta], k)
    )
    # Check z_2=k*conic[2](map_2,map_3).
    a, b, c0, h = symbols("a b c h")

    def ev(co, x, y):
        return sum(v * x ** (len(co) - 1 - j) * y**j for j, v in enumerate(co))

    conic = c["conic"]
    D = [ev(row, a, b) for row in c["p"]]
    H = [mid["k"] * ev(row, c0, h) for row in conic]
    C = Matrix(conic).adjugate()

    def rel(y):
        m, n, z = C * Matrix(y)
        return expand(m * z - n * n)

    x = symbols("x")
    P = Poly(rel([*D, x]), x)
    assert (
        rel(H) == 0
        and expand(P.as_expr() - P.nth(2) * (x * x - ev(q, a, b))) == 0
        and P.nth(2)
    )
    assert len(top["map"]) == 5 and mid["k"]
    options = json.loads(Path(f"eighth_{i}.json").read_text())["options"]
    twists = {"one": (1, 0), "alpha": ua, "eta": u, "both": multiply(ua, u, d)}
    for val, cls in zip(twists.values(), [1, alpha, eta, alpha * eta], strict=True):
        assert square(Fraction(norm(val, d), cls))
    return {
        "V": V,
        "k8": options[0],
        "u": twists,
        "signs": [1, -1],
        "translates": [0, 1],
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for i in (12, 16):
        actual = json.loads(json.dumps(output(i)))
        assert actual == json.loads(Path(f"double32_{i}.json").read_text())
        print(i, "4 twists, 2 signs, 2 translates, sextic and Kummer classes verified")
