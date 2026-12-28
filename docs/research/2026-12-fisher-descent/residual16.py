"""Evaluate the rescaled mixed function directly at the residual primes."""

from fractions import Fraction
from flint import nmod_poly
from sympy import sqrt_mod
from mixed16 import balls, gp, value, symbol
from trace16 import T, o, theta, d, alpha
from recover_star2_16 import mon, dot
from quartic9 import IJ
from fibre9 import rat
from finish16 import small


def points(p, s, N=80):
    # Work at odd split primes. The two successive nonunit roots
    # lose at most 3 and 7+4 absolute digits (strip valuations < 8).
    # At least 66 digits remain for the final 64-digit evaluation.
    assert p > 2 and N >= 80
    m = p**N

    def inv(t):
        return pow(t, -1, m)

    def red(z):
        u = rat(z)
        return int(u.numerator) * inv(int(u.denominator)) % m

    def roots(x):
        if x % p == 0:
            return
        for t in sqrt_mod(x % p, p, all_roots=True):
            for _ in range(N.bit_length()):
                t = (t - (t * t - x) * inv(2 * t)) % m
            assert (t * t - x) % m == 0
            yield t

    def scaled(x, y=1):
        i = j = 0
        while i < 8 and x % p == 0:
            i += 1
            x //= p
        while j < 8 and y % p == 0:
            j += 1
            y //= p
        if max(i, j) >= 8 or (i - j) % 2:
            return
        for t in roots(x * inv(y)):
            k = (i - j) // 2
            yield t * p**k if k >= 0 else Fraction(t, p ** (-k))

    def plain(A, X, n):
        return dot(map(red, A), mon(X, n)) % m

    def pair(A, X, n, j):
        return plain([a[j] for a in A], X, n)

    F, G = o["F"], o["G"]
    a = red(alpha(s))
    for i in range(min(p, 256)):
        h = nmod_poly([0, 1], p)

        def pieces(Q):
            return dot(Q, mon([1, i, h, 0], 2)), Q[3] + i * Q[6] + h * Q[8], Q[9]

        c, b, l = pieces(F)
        z, y, k = pieces(G)
        D = b * k - y * l
        H = z * l - c * k
        for j, order in (c * D * D + b * H * D + l * H * H).roots():
            if order != 1 or not D(j):
                continue
            X = [1, i, int(j), int(H(j) / D(j))]
            for _ in range(N.bit_length()):

                def grad(row):
                    return [
                        sum(
                            t * ((j == x) * X[y] + (j == y) * X[x])
                            for t, (x, y) in zip(row, IJ)
                        )
                        for j in (2, 3)
                    ]

                (j0, j1), (j2, j3) = grad(F), grad(G)
                det = inv(j0 * j3 - j1 * j2)
                u, v = [dot(row, mon(X, 2)) for row in (F, G)]
                X[2] = (X[2] + det * (j1 * v - j3 * u)) % m
                X[3] = (X[3] + det * (j2 * u - j0 * v)) % m
            assert all(dot(row, mon(X, 2)) % m == 0 for row in (F, G))
            for w in roots(dot(o["f"], mon(X, 2)) * inv(o["m"])):
                for v in roots(plain(T[0], X, 4) + w * plain(T[1], X, 3)):
                    D0 = (
                        w * plain(T[3][0], X, 1) + plain(T[3][1], X, 2) + v * red(T[4])
                    ) % m
                    if D0 == 0:
                        continue

                    def comp(j):
                        b1, b2, b3, b4 = [
                            pair(row, X, h, j)
                            for h, row in enumerate(theta["sections"], 1)
                        ]
                        return ((w * b1 + b2) * v + w * b3 + b4) % m

                    x0, x1 = comp(0), comp(1)
                    a0, a1 = map(red, theta["norm"][:2])
                    U = (x0 * a0 + d * x1 * a1) % m
                    J = (x1 * a0 + x0 * a1) % m
                    for R in scaled((U * U - d * J * J) % m):
                        for z0 in scaled((U + R) % m, (a * v * D0) % m):
                            yield X, w, v, R, z0


def extras(D):
    from sympy import factorint
    from trace16 import e

    n = abs(int(D[0].a * D[1].b - D[1].a * D[0].b))
    assert 0 < n < 2**64
    factors = [p for p in factorint(n) if p not in e["S"]]
    assert all(n % (p * p) != 0 and pow(d, (p - 1) // 2, p) == 1 for p in factors)
    return factors


def test(data, s, I, index):
    c, D = small(I, index)
    result = 1
    for p in extras(D):
        X, *t = next(points(p, s))
        cv = balls(p, 64)
        g = value(s, data, list(map(cv, X)), *map(cv, t))
        v = type(g)(c.a, c.b) * g
        z = [v.a.v, v.b.v]
        err = min(int(a.padicprec(p)) for a in z)
        sym = symbol(16, *[Fraction(str(gp.lift(a))) for a in z], p, err)
        assert int(v.norm().v.valuation(p)) == 1
        print("Direct check", p, "norm valuation 1, symbol", sym, flush=True)
        result *= sym
    return result
