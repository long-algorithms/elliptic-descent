"""Evaluate the first half-function over the octic field and test reductions on C7."""

from audit11 import maps, mon, dot, finite, inputs, flatten, read, Q
from audit_point11 import check
from trans11 import model
from local11 import basis
from scale11 import multiplier
from wedge11 import comb
from sympy import sqrt_mod


def coefficients():
    E = basis(12)

    def n(v):
        return comb(list(map(Q, v)) + [Q(0)] * (8 - len(v)), E)

    _, _, _, a, b, _, _ = inputs(12, 0)
    P = [n(flatten(t)) for t in a + b]
    small = read("basis11_12_0")
    L = [list(map(n, row)) for row in small["basis"]]

    def star(t):
        assert t.b == 0
        return type(t)(t.a.bar())

    A, S = [list(map(n, row)) for row in read("normalized11_12")]
    G = [n(z) for z in check()]
    k = multiplier(E)
    f = list(map(n, read("small_fac11_12_0")[0]))
    u = n(read("small_fx11_12_0")[0][0])
    w = f[6] + E[4] * u
    delta = w * w - 4 * (f[7] + E[4] * u * f[9])

    def lin(x, rows):
        return [dot(x, c) for c in zip(*rows)]

    return (
        E,
        [
            P,
            list(map(star, P)),
            lin(A, L),
            lin(S, L),
            lin(G, [list(map(star, row)) for row in L]),
        ],
        k,
        delta,
    )


def evaluate(rows, k, X, w):
    """Coordinates X and radical w have the same weight. Use the base field of X."""
    P, Pstar, A, S, G = [dot(row, X) for row in rows]
    assert w * w == k * P * Pstar
    if P == 0 or w == 0:
        raise ZeroDivisionError("outside the evaluation chart")
    return A / P + k * G / w, A / P - k * G / w, S / P


def audit(p=647):
    from flint import nmod

    E, rows, k, d = coefficients()
    doc = read("quartic11_12_0")
    pts = None
    total = 0
    for v in model(12, p, (E[4] * E[4]).a):

        def red(row):
            return nmod(
                int(
                    sum(
                        Q(t).numerator * pow(Q(t).denominator, -1, p) * c
                        for t, c in zip(row, v)
                    )
                    % p
                ),
                p,
            )

        def res(z):
            return red(flatten(z))

        def table(name):
            return [[int(red(z)) for z in r] for r in doc[name]]

        forms = table("pencil")
        lift = maps(table("products"), p)
        if pts is None or pts[0] != forms:
            pts = forms, list(finite(forms, p))
        R = [list(map(res, r)) for r in rows]
        c, delta = res(k), res(d)
        assert c != 0 and delta != 0
        n = 0
        for pt in pts[1]:
            X = [nmod(int(t), p) for t in lift(mon(pt))]
            val = c * dot(R[0], X) * dot(R[1], X)
            if val == 0:
                continue
            for w in sqrt_mod(int(val), p, all_roots=True):
                w = nmod(int(w), p)
                h, g, s = evaluate(R, c, X, w)
                assert h * g == delta * s * s and (h != 0 or g != 0)
                assert evaluate(R, c, X, -w) == (g, h, s)
                n += 1
        assert n
        total += n
        print("reduction", p, v[1], v[2], v[4], len(pts[1]), n, flush=True)
    assert total
    print("chart evaluations", total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    audit()
