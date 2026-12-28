"""Verify the small models independently from the reduction procedure."""

import json
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as sp


def read(name):
    return json.loads(Path(name + ".json").read_text())


def check(i, level):
    doc = read(f"small{i}")
    e, _, _, source, _ = read(f"lfour{i}_1")
    L = sp.Matrix(doc["change"])
    assert L.det()
    x = sp.Matrix(sp.symbols("x0:4"))
    t = sp.Symbol("t")

    def evaluate(f, X):
        return sum(
            c * u * v
            for c, (u, v) in zip(f, combinations_with_replacement(X, 2), strict=True)
        )

    def coeff(Q):
        return [
            sp.expand(Q).coeff(u * v) if u != v else sp.expand(Q).coeff(u, 2)
            for u, v in combinations_with_replacement(x, 2)
        ]

    def disc(F, G):
        z = sp.hessian(t * F + G, x)
        h = sp.Poly(z.det(method="berkowitz"), t)
        assert h.degree() == 4
        return h.discriminant()

    base = [source[k] for k in ["F", "G"]]
    Old = sp.Matrix([coeff(evaluate(f, L * x)) for f in base])
    New = sp.Matrix(doc["forms"])
    assert Old.rank() == New.rank() == Old.col_join(New).rank() == 2

    def det(fs):
        return disc(*(evaluate(f, x) for f in fs))

    a, b, c, d, h = e["curve"]
    b2, b4, b6 = a * a + 4 * b, a * c + 2 * d, c * c + 4 * h
    b8 = (b2 * b6 - b4**2) // 4
    D = -b2 * b2 * b8 - 8 * b4**3 - 27 * b6**2 + 9 * b2 * b4 * b6
    assert det(base) == 256 * level**12 * D
    assert det(doc["forms"]) == 256 * D != 0
    print(
        i,
        "change determinant",
        L.det(),
        "old level",
        level,
        "new level",
        1,
        "old and new max",
        max(map(abs, sum(base, []))),
        max(map(abs, New)),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check(12, 2**24)
    check(16, 22)
