"""Finite field arithmetic on a smooth intersection of two quadrics."""

from jet_search import value, gradient, solve, product
from itertools import combinations


def chart(forms, p, x):
    r = next(i for i in range(4) if x[i])
    assert x[r] == 1
    u, v = [gradient(f, x) for f in forms]
    for j, k in combinations([i for i in range(4) if i != r], 2):
        if (u[j] * v[k] - v[j] * u[k]) % p:
            return r, 6 - r - j - k, j, k
    raise ValueError("singular reduction")


def finite(forms, p):
    # Eliminate the square of the last coordinate between the two equations.
    f, g = ([a % p for a in row] for row in forms)
    a, b = f[9], g[9]
    if a == b == 0:
        yield (0, 0, 0, 1)
    for j in range(3):
        for tail in product(range(p), repeat=2 - j):
            h = (0,) * j + (1,) + tail + (0,)
            u, v = value(f, h) % p, value(g, h) % p
            l = (f[3] * h[0] + f[6] * h[1] + f[8] * h[2]) % p
            m = (g[3] * h[0] + g[6] * h[1] + g[8] * h[2]) % p
            t = (a * m - b * l) % p
            c = (a * v - b * u) % p
            if not t and c:
                continue
            for z in [(-c * pow(t, -1, p)) % p] if t else range(p):
                if (u + z * (l + z * a)) % p == 0 and (v + z * (m + z * b)) % p == 0:
                    yield (*h[:3], z)


def tangent(forms, p, x):
    r, s, j, k = chart(forms, p, x)
    u, v = [gradient(f, x) for f in forms]
    t = [0] * 4
    t[s] = 1
    a, b, c, d = u[j], u[k], v[j], v[k]
    w = pow(a * d - b * c, -1, p)
    t[j] = (b * v[s] - d * u[s]) * w % p
    t[k] = (c * u[s] - a * v[s]) * w % p
    return tuple(t)


def plane(A, B, C, p):
    def minor(i, j, k):
        return (
            A[i] * (B[j] * C[k] - B[k] * C[j])
            - A[j] * (B[i] * C[k] - B[k] * C[i])
            + A[k] * (B[i] * C[j] - B[j] * C[i])
        ) % p

    w = minor(1, 2, 3), -minor(0, 2, 3), minor(0, 1, 3), -minor(0, 1, 2)
    assert any(w)
    a, b, c, d = w
    return lambda X: (a * X[0] + b * X[1] + c * X[2] + d * X[3]) % p == 0


def image(forms, p, base, O, power=3):
    # With origin O, a plane cuts out a divisor with fixed group sum.
    assert O in base
    tan = {x: tangent(forms, p, x) for x in base}

    def double(A):
        if O == A:
            return O
        for C in base:
            if C in (A, O):
                continue
            P = plane(A, tan[A], C, p)
            B = next((X for X in base if P(X) and X not in (A, C, O)), None)
            if B is None:
                continue
            Q = plane(B, C, O, p)
            for X in (B, C, O):
                if Q(tan[X]):
                    return X
            return next(X for X in base if Q(X) and X not in (B, C, O))
        raise ValueError("no auxiliary point")

    S = set(base)
    for _ in range(power):
        S = {double(x) for x in S}
    return sorted(S)
