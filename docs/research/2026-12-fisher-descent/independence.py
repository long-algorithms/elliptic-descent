from fractions import Fraction
from math import isqrt


def point(ab, x):
    a, b = ab
    x = Fraction(x)
    D = 4 * x**3 + x * x + 4 * a * x + 4 * b
    assert D > 0
    w = Fraction(isqrt(D.numerator), isqrt(D.denominator))
    assert w * w == D, x
    y = (w - x) / 2
    assert y * y + x * y == x**3 + a * x + b
    return x, y


def add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x != u:
        lam = (y - v) * pow(x - u, -1, p) % p
    elif (y + v + x) % p == 0:
        return None
    else:
        lam = (3 * x * x + a - y) * pow(2 * y + x, -1, p) % p
    r = (lam * lam + lam - x - u) % p
    return r, (lam * (x - r) - y - r) % p


def mul(n, P, a, p):
    Q = None
    while n:
        if n % 2:
            Q = add(P, Q, a, p)
        n //= 2
        P = add(P, P, a, p)
    return Q


def projection(ab, pts, p):
    a, b = ab
    if (-b + a * a - 64 * a**3 - 432 * b * b + 72 * a * b) % p == 0:
        return
    squares = {x * x % p for x in range(p)}
    t = [(4 * x**3 + x * x + 4 * a * x + 4 * b) % p for x in range(p)]
    N = 1 + sum(1 if u == 0 else 2 if u in squares else 0 for u in t)
    if N % 3 or not N % 9:
        return

    def reduce(q):
        return q.numerator * pow(q.denominator, -1, p) % p

    images = []
    for x, y in pts:
        P = None if x.denominator % p == 0 else (reduce(x), reduce(y))
        Q = mul(N // 3, P, a, p)
        assert mul(3, Q, a, p) is None
        images.append(Q)
    T = next((Q for Q in images if Q is not None), None)
    if T is None:
        return
    U = add(T, T, a, p)
    return [[None, T, U].index(Q) for Q in images]


def check(ab, xs):
    pts = [point(ab, x) for x in xs]
    rows = {}
    for p in range(5, 4000, 2):
        if any(p % j == 0 for j in range(3, isqrt(p) + 1, 2)):
            continue
        v = projection(ab, pts, p)
        if not v:
            continue
        for j in sorted(rows):
            v = [(x - v[j] * y) % 3 for x, y in zip(v, rows[j][0])]
        if any(v):
            j = next(j for j, x in enumerate(v) if x)
            rows[j] = [(v[j] * x) % 3 for x in v], p
        if len(rows) == len(xs):
            return [q for _, q in rows.values()]
    raise ArithmeticError("rank not witnessed modulo 3")
