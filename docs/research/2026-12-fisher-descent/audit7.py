"""Verify the seventh isogeny step without the conic or norm solvers."""

from local7 import terms, adic, real7
from fractions import Fraction as Fr
from audit8 import S
import json
from audit8 import issq, tangent
from audit_octic import Q, form, mons, x, t, projector
from compare7 import arrays
from itertools import combinations_with_replacement as tuples


def load(name):
    with open(name) as h:
        return json.load(h)


def verify_companion(o, l):
    assert l["D"] == 35
    tangent(l)
    pr = projector(o)
    J = list(tuples(range(4), 2))
    # Pullback of all ten products of companion coordinates.
    B = [form(list(map(Q, r)), mons(2)) for r in zip(*l["transfer"])]
    assert pr(B, 2).rank() == 8
    assert not any(pr([form(l[k], B) for k in ("F", "G")], 2).entries())

    def m(i, j):
        return B[J.index(tuple(sorted((i, j))))]

    minors = [
        m(i, a) * m(j, b) - m(i, b) * m(j, a)
        for i, j in J
        if i != j
        for a, b in J
        if a != b
    ]
    assert not any(pr(minors, 4).entries())
    mod = t**2 - 35

    def get(y):
        return Q(*y[0]) + t * Q(*y[1])

    d = get(l["d"])
    U, V, H, Z, p = [[get(x) for x in l[k]] for k in ("L", "Z", "H", "V", "plane")]
    l0 = list(map(Q, l["l0"]))

    def pull(u, v):
        return sum(m(i, j) * u[i] * v[j] for i in range(4) for j in range(4)) % mod

    W = form(o["f"], mons(2)) / o["m"]
    diffs = [
        pull(l0, l0) - W,
        pull(l0, U) - form(H, mons(2)),
        pull(l0, V) - form(Z, mons(2)),
        (pull(U, U) - d * pull(V, V) - form(p, x) ** 2) % mod,
    ]
    assert not any(pr([z.subs({"t": v}) for z in diffs for v in (0, 1)], 2).entries())
    print("Companion isomorphism, half-hyperplanes and transfer verified")


def verify_prod(o, l, r):
    pr = projector(o)
    W, P0, P1, H, X, T0, T1, N = arrays(o, l)
    a, b = [form(list(map(Q, r[k])), mons(j)) for k, j in [("A", 4), ("B", 3)]]
    from pushout import cons

    u = cons(o)[2] * 10230
    h = Q(r["h"])
    c = Q(u.numerator, u.denominator) * h
    assert not any(pr([T0 - c * (a * a + W * b * b)], 8).entries())
    assert not any(pr([T1 - 2 * c * a * b], 7).entries())
    j, k, s = r["mu"]
    assert Q(s) ** 2 == h * (int(j) ** 2 - 35 * int(k) ** 2) and Q(s) > 0
    print("Mixed product and norm multiplier verified")


def verify_places(o, l, r):
    j, k, s = r["mu"]
    T = terms(o, l, r, (int(j), int(k), Fr(s)))
    assert r["scale"] == -22494 and real7(o, T)
    c = load("places8.json")
    # Obtain the translated twist independently by factoring the rational cubic.
    import sympy as sym

    u = sym.Symbol("x")
    a, b = load("fisher.json")["curve"][3:]
    raw_a, raw_b = a, b
    roots = sym.polys.polytools.ground_roots(u**3 + u * u + 16 * a * u + 64 * b, u)
    assert len(roots) == 1
    z = int(next(iter(roots)))
    assert z**3 + z * z + 16 * a * z + 64 * b == 0
    A, B = 3 * z + 1, 3 * z * z + 2 * z + 16 * a
    assert set(map(int, r["points"])) == set(S)
    n = abs(r["scale"])
    for p in S:
        while n % p == 0:
            n //= p
        x0, w = c[str(p)]
        y = adic(x0, Fr(*w), p, o, T) / r["scale"]
        a = r["points"][str(p)]
        if a == "identity":
            assert issq(y, p)
        elif a == "torsion":
            assert issq(y * B, p)
        else:
            X = Fr(a)
            # A second check directly on the stored minimal twist.
            raw_x = (X + z) / 4
            discr = raw_x**2 + 4 * (raw_x**3 + raw_a * raw_x + raw_b)
            assert 16 * discr == X * (X * X + A * X + B) and issq(discr, p)
            assert issq(y * X, p) and issq(X * (X * X + A * X + B), p)
    assert n == 1
    print("Real sign, finite Hensel bounds and 12 local Kummer witnesses verified")


def run():
    o, l, r = map(load, ("cover8.json", "comp7.json", "lift7.json"))
    verify_companion(o, l)
    verify_prod(o, l, r)
    verify_places(o, l, r)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    run()
