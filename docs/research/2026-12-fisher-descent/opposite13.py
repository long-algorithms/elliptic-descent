"""Independent check of the third isogeny pairing on the other curve for entry 13."""

import json
from itertools import combinations, combinations_with_replacement
from math import gcd, isqrt, prod

import sympy as sp

D = -1605262625535
S = (2, 3, 5, 7, 11, 19, 37, 97, 2129, 2311, 21751, 13700201)
x = sp.Symbol("x")
pairs = tuple(combinations_with_replacement(range(4), 2))


def read(s):
    with open(s) as fp:
        return json.load(fp)


def smooth_integer(u):
    u = abs(int(u))
    assert u
    for p in S:
        while not u % p:
            u //= p
    assert u == 1, u


def gram(q):
    a, b, c = q
    return sp.Matrix([[2 * a, b], [b, 2 * c]])


def pullback(P, q):
    matrix = sp.diag(gram(q), -2)
    t = sp.Matrix([x * x, x, 1])
    assert P.det()
    assert sp.expand((t.T * P.T * matrix * P * t)[0]) == 0


def tangent(data):
    # Norm of a plane tangent to the first rank-three cone and its conjugate.
    p, q, _ = data["P0"]
    u, v, _ = data["P1"]
    m = data["m"]
    d = data["D"]
    assert d == 50266561 and isqrt(d) ** 2 != d
    g = sp.Poly(-(gram(p) + x * gram(q)).det(), x)
    a, b, _ = g.all_coeffs()
    c = sp.Rational(g.discriminant(), d)
    s = sp.sqrt(c)
    assert s.is_Rational and s > 0
    t = sp.sqrt(d)
    e = (-b + s * t) / (2 * a)

    def reduced(z):
        return sp.expand(sp.radsimp(z))

    f = gram(p) + e * gram(q)
    assert reduced(f.det()) == 0
    w = reduced(f[0, 1] / f[0, 0])
    k = sp.diag(2, -2 * m * (gram(u) + e * gram(v)) / f[0, 0]).applyfunc(reduced)
    assert reduced(k.det()) != 0
    z = sp.Matrix([sp.Rational(a) + t * sp.Rational(b) for a, b in data["z"]])
    assert any(z) and reduced((z.T * k * z)[0]) == 0
    h, i, j = map(reduced, k * z)
    L = sp.Matrix([h, reduced(h * w), i, j])
    B = L.applyfunc(lambda z: z.xreplace({t: -t}))
    A = (L * B.T + B * L.T).applyfunc(reduced)
    n = sp.Matrix(data["norm"])
    assert A.rank() == 2 and A[0, 0] * n[0]
    assert all(
        reduced(A[i, j] * n[0] - A[0, 0] * n[r] / (1 + (i != j))) == 0
        for r, (i, j) in enumerate(pairs)
    )
    return sp.Matrix(
        4, 4, lambda i, j: n[pairs.index(tuple(sorted((i, j))))] * (1 + (i == j))
    )


def val(n, p):
    n = int(n)
    if not n:
        return 10**6
    j = 0
    while not n % p:
        n //= p
        j += 1
    return j


def hilbert(t, p):
    b = 34665
    e, f = val(t, p), val(b, p)
    u, v = t // p**e, b // p**f
    if p == 2:
        return (-1) ** (
            ((u - 1) * (v - 1) // 4 + e * ((v * v - 1) // 8) + f * ((u * u - 1) // 8))
            % 2
        )
    return (
        (-1) ** (e * f * ((p - 1) // 2) % 2)
        * int(sp.legendre_symbol(u, p)) ** f
        * int(sp.legendre_symbol(v, p)) ** e
    )


def local(F, G, N, pts):
    signs = {}
    for p in S:
        z = sp.Matrix(pts[str(p)])
        assert any(h % p for h in z)
        J = sp.Matrix.hstack(F * z, G * z)
        e = min(val(J[list(ij), :].det(), p) for ij in combinations(range(4), 2))
        r = min(val((z.T * M * z)[0] // 2, p) for M in [F, G])
        assert r > 2 * e
        if N is not None:
            t = int((z.T * N * z)[0] // 2)
            assert t and r - e > val(t, p) + 2 * val(2, p)
            signs[p] = hilbert(t, p)
    return signs


def verify(data, a, b, first):
    alpha = data["alpha"]
    k = data["k"]
    m = data["m"]
    assert alpha == (-31935 if first else 34665)
    assert not b % alpha and k and m
    R, U, V = [sp.Matrix(data[key]) for key in ("R", "P0", "P1")]
    pullback(R, [alpha, a, b // alpha])
    for i, H in enumerate([U, V]):
        pullback(H, [k * h for h in R.row(i)])
    F, G = [sp.diag(gram(U.row(i)), -m * gram(V.row(i))) for i in range(2)]
    det = sp.Poly((F + x * G).det(), x)
    assert det.degree() == 4
    smooth_integer(det.discriminant())
    N = tangent(data) if first else None
    mats = [F, G] + ([N] if first else [])
    M = sp.Matrix([[h[i, j] // (1 + (i == j)) for i, j in pairs] for h in mats])
    smooth_integer(
        gcd(*(int(M[:, list(ix)].det()) for ix in combinations(range(10), len(mats))))
    )
    p, q = data["real"]
    t = U * sp.Matrix([p * p, p * q, q * q])
    g = sp.Matrix([t[0] ** 2, t[0] * t[1], t[1] ** 2])
    c = k * (R * g)[1]
    assert c > 0
    r, s, u = V.inv().row(0)
    # There is a sign of sqrt(c) making the first Veronese coordinate positive.
    assert m * (r * t[0] + s * t[1]) > 0 or c * u * u > (r * t[0] + s * t[1]) ** 2
    signs = local(F, G, N, data["pts"])
    print("Opposite third lift", alpha, k, m)
    if first:
        print("Local Hilbert signs", signs)
        assert prod(signs.values()) == -1


def run():
    c, f, _ = read("curves10.json")[12]
    roots = sp.ground_roots(x**3 + x**2 + 16 * c * x + 64 * f)
    assert len(roots) == 1
    r = next(iter(roots))
    assert r.is_Integer
    A, B = 3 * r + 1, 3 * r * r + 2 * r + 16 * c
    C = A * A - 4 * B
    assert C == D * isqrt(C // D) ** 2
    assert B == 10276534470301 * isqrt(B // 10276534470301) ** 2
    assert isqrt(10276534470301) ** 2 != 10276534470301
    a, b = -2 * A * D, C * D**2
    smooth_integer(2 * b * (a * a - 4 * b))
    first, second = read("opposite13.json")
    verify(first, a, b, True)
    verify(second, a, b, False)
    print("Opposite Theta_3(-31935,34665) has sign -1")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    run()
