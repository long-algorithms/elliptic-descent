"""Independent exact checker. No imports from the construction or the sieve."""

import json
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import gcd, isqrt

import sympy as s

from independence import check

S = [2, 3, 5, 7, 11, 13, 23, 31, 163, 2801, 5059, 3397291]
ij = list(combinations_with_replacement(range(4), 2))
ij4 = list(combinations_with_replacement(range(4), 4))
index = [[ij4.index(tuple(sorted(i + j))) for j in ij] for i in ij]


def val(n, p):
    if n == 0:
        return 999
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def loc(f, g, w):
    assert sorted(map(int, w)) == [0] + S
    for p in S:
        x = w[str(p)]
        assert any(u % p for u in x)

        def value(q):
            v = [0] * 4
            for a, (i, j) in zip(q, ij):
                v[i] += a * x[j]
                v[j] += a * x[i]
            return sum(a * b for a, b in zip(x, v)) // 2, v

        a, u = value(f)
        b, v = value(g)
        e = min(val(u[i] * v[j] - u[j] * v[i], p) for i, j in combinations(range(4), 2))
        assert e < 999 and min(val(a, p), val(b, p)) > 2 * e, (p, a, b, e)
    i, l, r = w["0"]
    assert f[9] != 0 and l < r

    def section(t):
        def abc(c):
            x = [1, i, t, 0]
            return (
                c[9],
                c[3] + i * c[6] + t * c[8],
                sum(h * x[j] * x[k] for h, (j, k) in zip(c, ij)),
            )

        a, b, c = abc(f)
        d, e, h = abc(g)
        u = a * e - d * b
        y = (d * c - a * h) / u
        return a * y * y + b * y + c, u

    f0, b0 = section(Q(l, 10**8))
    f1, b1 = section(Q(r, 10**8))
    assert f0 * f1 < 0 and b0 * b1 > 0


def mul(x, y):
    z = [0] * 35
    for a, row in zip(x, index):
        if a:
            for b, k in zip(y, row):
                z[k] += a * b
    return z


def quad(c, v):
    out = [0] * 35
    js = [(0, 0), (0, 1), (1, 1)] if len(v) == 2 else ij
    for a, (i, j) in zip(c, js):
        if a:
            for k, w in enumerate(mul(v[i], v[j])):
                out[k] += a * w
    return out


def span(rows):
    piv = {}

    def reduce(v):
        v = list(v)
        for i in range(len(v)):
            if v[i] == 0:
                continue
            if i not in piv:
                return i, v
            r = piv[i]
            u = gcd(v[i], r[i])
            v = [r[i] // u * a - v[i] // u * b for a, b in zip(v, r)]
        return None, v

    for r in rows:
        i, v = reduce(r)
        if i is not None:
            piv[i] = v
    return len(piv), lambda v: reduce(v)[0] is None


def matrix(f):
    A = s.zeros(4)
    for c, (i, j) in zip(f, ij):
        A[i, j] += c
        A[j, i] += c
    return A


t = s.Symbol("t")


def invariants(poly):
    a, b, c, d, e = [int(poly.coeff_monomial(t**i)) for i in range(4, -1, -1)]
    I = 12 * a * e - 3 * b * d + c * c
    J = 72 * a * c * e + 9 * b * c * d - 27 * a * d * d - 27 * b * b * e - 2 * c**3
    disc = 4 * I**3 - J**2
    assert disc
    return I, J, disc


def match(I, J, a, b):
    u = Q(I, 1 - 48 * a)
    v = Q(J, 2 * (-1 + 72 * a - 864 * b))
    w = Q(isqrt(isqrt(u.numerator)), isqrt(isqrt(u.denominator)))
    assert u == w**4 and v == w**6


def testlift(lift, row, C, cert, ec):
    f, g = lift["F"], lift["G"]
    I, J, disc = invariants(s.Poly((matrix(f) * t + matrix(g)).det(), t))
    _, _, _, a, b = ec["curve"]
    match(I, J, a, b)
    for p in S:
        disc //= p ** val(disc, p)
    assert abs(disc) == 1
    loc(f, g, cert)
    r = lift["map"]
    assert len(r) == 5 and all(len(v) == 10 for v in r)
    assert span([f, g] + r[:4])[0] == 6
    n, contains = span(
        mul(z, [int(i == j) for i in range(10)]) for z in [f, g] for j in range(10)
    )
    assert n == 19
    for p, q in zip(C["p"], C["conic"][:2]):
        assert contains(
            [a - row["k"] * b for a, b in zip(quad(p, r[:2]), quad(q, r[2:4]))]
        )
    assert contains(
        [a - lift["h"] * b for a, b in zip(quad(row["push"], r[:4]), mul(r[4], r[4]))]
    )
    assert span([f, g, r[4]])[0] == 3


def poly(c):
    return s.Poly.from_list(c, t)


def pointmodel(e):
    a, b = e[3:]
    f = t**3 + t * t + 16 * a * t + 64 * b
    roots = s.polys.polytools.ground_roots(f)
    assert len(roots) == 1
    r = int(next(iter(roots)))
    assert f.subs(t, r) == 0
    return 3 * r + 1, 3 * r * r + 2 * r + 16 * a, r


def check_chain(ec, j, C):
    A, B, T = pointmodel(ec["curve"])
    Q0, U, V = map(poly, ec["forms"][j])
    a, b = ec["curve"][3:]
    match(*invariants(Q0)[:2], a, b)
    assert V**2 == 4 * U**3 + U * U * Q0 + 4 * a * U * Q0**2 + 4 * b * Q0**3
    assert s.gcd(Q0, U).degree() == 0 and Q0.discriminant()
    c, fac = (4 * U - T * Q0).factor_list()
    assert (
        len(fac) == 1
        and fac[0][1] == 2
        and fac[0][0].degree() == 2
        and not Q0.ground_roots()
    )
    d = [1365, 35][j]
    assert int(c) > 0 and int(c) == d * isqrt(int(c) // d) ** 2
    P, R = C["p"], C["conic"]
    assert s.Matrix(R).det()
    M = s.Matrix(R).adjugate() * s.Matrix(
        [poly(p).as_expr() for p in P] + [s.Symbol("y")]
    )
    u = s.Symbol("y")
    q = s.Poly(s.expand(M[0] * M[2] - M[1] ** 2), u)
    assert (
        q.nth(2) != 0
        and q.nth(1) == 0
        and s.expand(q.nth(0) + q.nth(2) * Q0.as_expr()) == 0
    )
    assert poly(P[0]).resultant(poly(P[1])) != 0
    assert poly(R[0]).resultant(poly(R[1])) != 0
    ks = []
    for row in C["candidates"]:
        lifts = row["lifts"]
        if not lifts:
            continue
        assert len(lifts) == 2
        h = lifts[0]["h"] * lifts[1]["h"]
        assert h == ec["d"] * isqrt(h // ec["d"]) ** 2
        k = row["k"]
        ks.append(k)
        f, g = [
            [p[0], p[1], 0, 0, p[2], 0, 0, -k * r[0], -k * r[1], -k * r[2]]
            for p, r in zip(P, R)
        ]
        I, J, disc = invariants(s.Poly((matrix(f) * t + matrix(g)).det(), t))
        assert I**3 * 4 * (-1 + 72 * a - 864 * b) ** 2 != J * J * (1 - 48 * a) ** 3
        assert span([f, g, row["push"]])[0] == 3
    assert (
        len(C["candidates"]) == 32
        and len(ks) == 8
        and all(x * y < 0 or isqrt(x * y) ** 2 != x * y for x, y in combinations(ks, 2))
    )


def audit(ec, obj, certs):
    assert all(s.isprime(p) for p in S)
    E = ec["base"]
    a, b, r = pointmodel(E["a"])
    A, B, T = pointmodel(ec["curve"])
    d = ec["d"]
    assert d == 23 * 31 * 163 * 2801 * 5059 and (A, B) == (d * a, d * d * b)
    assert a * a - 4 * b == d * isqrt((a * a - 4 * b) // d) ** 2
    assert E["a"][:3] == ec["curve"][:3] == [1, 0, 0]
    assert B == 7847742210 * isqrt(B // 7847742210) ** 2
    assert all(
        isqrt(u) ** 2 != u
        for u in [
            35,
            1365,
            35 * 1365,
            7847742210,
            7847742210 * 35,
            7847742210 * 1365,
            7847742210 * 35 * 1365,
        ]
    )
    for p in (17, 19):
        u, v = E["a"][3:]
        assert (-v + u * u - 64 * u**3 - 432 * v * v + 72 * u * v) % p and pow(
            d, (p - 1) // 2, p
        ) == 1
        assert (
            p
            + 1
            + sum(
                s.legendre_symbol(4 * x**3 + x * x + 4 * u * x + 4 * v, p)
                for x in range(p)
            )
            == 20
        )
    print("Base independence at primes", check(E["a"][3:], E["abscissas"]))
    assert len(obj) == 2
    i = 0
    for j, C in enumerate(obj):
        check_chain(ec, j, C)
        for row in C["candidates"]:
            for z in row["lifts"]:
                testlift(z, row, C, certs[i], ec)
                i += 1
    assert i == len(certs) == 32
    print(
        i, "smooth models and their maps verified at all", len(S) + 1, "listed places"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    ec, obj, certs = (
        json.load(open(p)) for p in ["fisher.json", "covers4.json", "local.json"]
    )
    audit(ec, obj, certs)
