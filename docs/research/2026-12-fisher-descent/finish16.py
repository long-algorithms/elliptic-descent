"""Normalize the vertical ideal and compute the omitted local product."""

from vertical16 import K, Q, d, ideal, mul, sq, inv, div, principal, Z, lcm
from trace16 import e
from math import isqrt, prod
from eta_lift import symbol, delta as eta_constant
from fractions import Fraction
from sympy import factorint, sqrt_mod, isprime


def strip(x):
    def prime_to_S(a):
        t = abs(int(a))
        assert t
        for p in e["S"][1:]:
            while t % p == 0:
                t //= p
        return t

    return Q(prime_to_S(x.numerator), prime_to_S(x.denominator))


def fourth(q):
    a = strip(q)
    r = Q(isqrt(isqrt(int(a.numerator))), isqrt(isqrt(int(a.denominator))))
    assert r**4 == a
    return r


def unit(I):
    assert all(strip(t.denominator) == 1 for x in I for t in (x.a, x.b))
    assert strip(I[0].a * I[1].b - I[1].a * I[0].b) == 1


def small(I, index=0):
    A, B = I
    assert B.a == 0
    t = fourth(A.a)
    n = fourth(B.b / A.a)
    assert n.denominator == 1
    u = A.b / A.a
    m = int(n)
    w = (int(u.numerator) * pow(int(u.denominator), -1, m)) % m if m > 1 else 0
    J = ideal([K(t, t * w), K(0, t * n)])
    unit(div(I, sq(sq(J))))
    P = inv(J)
    d0 = lcm(*(int(y.denominator) for x in P for y in (x.a, x.b)))
    a = isqrt(d)
    H = Z([[int(z.a * d0), int(z.b * d0) * a] for z in P])
    U = H.lll()
    scale = K(Q(U[index, 0], d0), Q(U[index, 1], d0 * a))
    D = mul(J, principal(scale))
    assert all(y.denominator == 1 for z in D for y in (z.a, z.b))
    unit(div(mul(I, principal(scale * scale * scale * scale)), sq(sq(D))))
    return scale, D


def finite(D):
    N = abs(int(D[0].a * D[1].b - D[1].a * D[0].b))
    assert 0 < N < 2**64
    print("Reduced norm", N, factorint(N), flush=True)
    c, v = eta_constant(16)
    out = 1
    for p, m in factorint(N).items():
        if p in e["S"]:
            continue
        assert isprime(p)
        if pow(d, (p - 1) // 2, p) == p - 1:
            assert m % 2 == 0
            residues = [(m // 2, c * c - d * v * v)]
        else:
            roots = sqrt_mod(d, p ** (m + 1), all_roots=True)
            assert len(roots) == 2

            def order(y):
                for i in range(m + 1):
                    if y % p:
                        return i
                    y //= p
                return m + 1

            residues = [
                (min(order(int(a.a) + r * int(a.b)) for a in D), c + v * r)
                for r in roots
            ]
            assert sum(t for t, x in residues) == m
        for t, z in residues:
            if not t:
                continue
            assert z % p
            out *= (1 if pow(int(z), (p - 1) // 2, p) == 1 else -1) ** t
    return out


def finish(s, I, index=0, direct=None):
    m, D = small(I, index)
    y = finite(D)
    if direct is not None:
        assert y == direct
    a, b = map(lambda q: Fraction(str(q)), [m.a, m.b])
    W = [symbol(16, a, b, p) for p in e["S"]]
    print(
        "scale", s, "corrections", W, "residual", y, "outside", prod(W) * y, flush=True
    )
    return prod(W) * y
