"""Verify fourth-step Cassels–Tate obstructions without the construction code or PARI."""

import json
from itertools import combinations
from math import gcd, isqrt, prod

import sympy as s

from audit import ij, invariants, match, matrix, pointmodel, t, val


def primes(*n):
    support = {2}
    for a in n:
        assert a
        for q in s.factorint(abs(a)):
            assert s.isprime(q)
            support.add(int(q))
    return sorted(support)


def symbol(a, b, p):
    if p == 0:
        return -1 if a < 0 and b < 0 else 1
    i, j = val(a, p), val(b, p)
    x, y = a // p**i, b // p**j
    if p == 2:
        k = (
            ((x - 1) // 2) * ((y - 1) // 2)
            + i * ((y * y - 1) // 8)
            + j * ((x * x - 1) // 8)
        )
        return (-1) ** (k % 2)
    return (
        (-1) ** (i * j * ((p - 1) // 2) % 2)
        * int(s.legendre_symbol(x, p)) ** j
        * int(s.legendre_symbol(y, p)) ** i
    )


def square(n, p):
    assert n
    if p == 0:
        return n > 0
    r = val(n, p)
    u = n // (p**r)
    return r % 2 == 0 and (u % 8 == 1 if p == 2 else pow(u, (p - 1) // 2, p) == 1)


def quad(f, v):
    return sum(a * v[i] * v[j] for a, (i, j) in zip(f, ij, strict=True))


def geometry(f, g, h, ec, S):
    I, J, disc = invariants(s.Poly((matrix(f) * t + matrix(g)).det(), t))
    match(I, J, *ec[3:])
    for p in S:
        disc //= p ** val(disc, p)
    assert abs(disc) == 1
    M = s.Matrix([f, g, h])
    assert gcd(*(int(M[:, c].det()) for c in combinations(range(10), 3))) == 1
    x, y, z = s.symbols("x y z")
    eqs = [quad(a, [1, x, y, z]) for a in (f, g, h)]
    gb = s.groebner(eqs, x, y, z, domain=s.QQ, order="grevlex")
    a, b, q = gb.fglm(order="lex")
    A = s.Poly(x - a, z, domain=s.QQ)
    B = s.Poly(y - b, z, domain=s.QQ)
    q = s.Poly(q, z, domain=s.QQ)
    r = q.sqf_part()
    assert r.degree() == 4 and q == r * r and r.is_sqf
    basis = [s.Poly(1, z, domain=s.QQ), A, B, s.Poly(z, z, domain=s.QQ)]
    for u in (f, g, h):
        assert quad(u, basis).rem(q).is_zero
    # The four simple points in the half-divisor span projective 3-space.
    assert s.Matrix([[m.rem(r).nth(i) for i in range(4)] for m in basis]).det() != 0


def local(f, g, h, w, p):
    if not p:
        i, l, r = w
        a, b = [s.Rational(j, 10**8) for j in (l, r)]
        assert a < b

        def abc(c):
            return c[9], c[3] + c[6] * i + c[8] * t, quad(c, [1, i, t, 0])

        u, v, w0 = abc(f)
        U, V, W = abc(g)
        assert u
        m = u * V - U * v
        x = [m, i * m, t * m, U * w0 - u * W]
        r0, r1, s0 = [s.Poly(quad(z, x), t) for z in (f, g, h)]
        assert (
            r1 * u == r0 * U
            and r0.eval(a) * r0.eval(b) < 0
            and m.subs(t, a) * m.subs(t, b) > 0
        )
        assert s0.eval(a) * s0.eval(b) > 0 and s0.count_roots(a, b) == 0
        return 1 if s0.eval(a) > 0 else -1
    assert len(w) == 4 and any(k % p for k in w)
    a, b = [list(map(int, matrix(z) * s.Matrix(w))) for z in (f, g)]
    e = min(val(a[i] * b[j] - a[j] * b[i], p) for i, j in combinations(range(4), 2))
    n = min(val(quad(z, w), p) for z in (f, g))
    q = quad(h, w)
    assert n > 2 * e and q and n - e > val(q, p) + 2 * int(p == 2)
    return q


def audit(i, row, base):
    E = row["equation"]
    assert E[:3] == [1, 0, 0]
    a, b, _ = pointmodel([1, 0, 0, *base[:2]])
    A, B, _ = pointmodel(E)
    d = A // a
    assert (A, B) == (d * a, d * d * b)
    C = A * A - 4 * B
    assert (
        d
        and C % d == 0
        and C // d == isqrt(C // d) ** 2
        and abs(d) == prod(s.factorint(abs(d)))
    )
    S = primes(B, C)
    beta = row["class"]
    assert beta and set(primes(beta)).issubset(S)
    f, g, h = [row[k] for k in ("F", "G", "pushout")]
    geometry(f, g, h, E, S)
    neg = []
    for p in [0, *S]:
        if not square(beta, p) and not square(C * beta, p):
            z = row["dual"][str(p)]
            assert square(2 * z * beta, p)
            assert square(2 * z * ((z - 2 * A) ** 2 - 16 * B), p)
        q = local(f, g, h, row["local"][str(p)], p)
        if symbol(q, beta, p) < 0:
            neg.append(p)
    assert len(neg) % 2 and neg == row["negative"]
    print(i, d, "negative places", neg, "product -1", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    with open("curves10.json") as f:
        models = json.load(f)
    with open("odd.json") as f:
        rows = json.load(f)
    assert set(rows) == {"6", "19"}
    for k, v in rows.items():
        audit(int(k), v, models[int(k) - 1])
