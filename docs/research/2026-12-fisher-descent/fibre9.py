"""Exact degree-sixteen fibres of X for the ninth pairing."""

from fractions import Fraction
from itertools import combinations_with_replacement
from math import prod
from flint import fmpq as Q, fmpq_poly as P


def rat(x):
    return Q(str(x)) if isinstance(x, Fraction) else Q(x)


def quotient(m):
    class Base:
        def __init__(self, x=0):
            if type(x) is Base:
                self.x = x.x
            else:
                self.x = x % m if type(x) is P else P([rat(x)])

        def __neg__(self):
            return Base(-self.x)

        def __add__(self, o):
            return Base(self.x + Base(o).x)

        __radd__ = __add__

        def __sub__(self, o):
            return self + -o

        def __rsub__(self, o):
            return -self + o

        def __mul__(self, o):
            return Base(self.x * Base(o).x)

        __rmul__ = __mul__

        def inv(self):
            g, s, _ = self.x.xgcd(m)
            assert g == 1
            return Base(s)

        def __truediv__(self, o):
            return self * Base(o).inv()

        def __rtruediv__(self, o):
            return self.inv() * o

        def __eq__(self, o):
            return self.x == Base(o).x

        def coeffs(self):
            return [self.x[i] for i in range(4)]

    return Base


def extension(base, d):
    d = base(d)

    class E:
        def __init__(self, a=0, b=0):
            if type(a) is E:
                self.a, self.b = a.a, a.b
            else:
                self.a, self.b = base(a), base(b)

        def __neg__(self):
            return E(-self.a, -self.b)

        def __add__(self, o):
            if type(o) is E:
                return E(self.a + o.a, self.b + o.b)
            return E(self.a + o, self.b)

        __radd__ = __add__

        def __sub__(self, o):
            return self + -o

        def __rsub__(self, o):
            return -self + o

        def __mul__(self, o):
            if type(o) is not E:
                return E(self.a * o, self.b * o)
            return E(self.a * o.a + self.b * o.b * d, self.a * o.b + self.b * o.a)

        __rmul__ = __mul__

        def bar(self):
            return E(self.a, -self.b)

        def norm(self):
            return self.a * self.a - self.b * self.b * d

        def inv(self):
            return self.bar() * self.norm().inv()

        def __truediv__(self, o):
            return self * E(o).inv()

        def __rtruediv__(self, o):
            return self.inv() * o

        def __eq__(self, o):
            o = E(o)
            return self.a == o.a and self.b == o.b

        def coeffs(self):
            return self.a.coeffs() + self.b.coeffs()

    return E


def dot(xs, ys):
    return sum(x * y for x, y in zip(xs, ys, strict=True))


def mons(X, n):
    return [prod(s) for s in combinations_with_replacement(X, n)]


def form(row, X, n):
    return dot(mons(X, n), map(rat, row))


def fibre(o, T, i, diff=False):
    """Intersect with x_1 = i x_0. Optionally prolong by dt^2=0 for discovery."""
    h = P([0, 1])

    def pieces(row):
        return (
            form(row, [1, i, h, P([])], 2),
            row[3] + row[6] * i + row[8] * h,
            row[9],
        )

    a, b, c = pieces(o["F"])
    u, z, k = pieces(o["G"])
    l = b * k - z * c
    n = u * c - a * k
    m = a * l * l + b * n * l + c * n * n
    assert m.degree() == 4 and m.gcd(m.derivative()) == 1
    R = quotient(m)
    X = [R(1), R(i), R(h), R(n) / R(l)]

    def W2(X):
        return form(o["f"], X, 2) / o["m"]

    def V2(X, w):
        return form(T[0], X, 4) + w * form(T[1], X, 3)

    W = extension(R, W2(X))
    w = W(0, 1)
    V = extension(W, V2(list(map(W, X)), w))
    v = V(0, 1)
    w = V(w)
    X = list(map(V, X))
    w.inv()
    v.inv()
    if diff:
        D = extension(V, 0)

        def gradient(row):
            return [
                form(row, [D(x, int(j == s)) for j, x in enumerate(X)], 2).b
                for s in (1, 2, 3)
            ]

        a, b, c = gradient(o["F"])
        h, g, k = gradient(o["G"])
        den = b * k - c * g
        X = [
            D(x, t)
            for x, t in zip(X, [0, 1, (c * h - a * k) / den, (a * g - b * h) / den])
        ]
        w = D(w, W2(X).b / (2 * w))
        v = D(v, V2(X, w).b / (2 * v))
    assert all(form(o[s], X, 2) == 0 for s in ["F", "G"])
    assert w * w == W2(X) and v * v == V2(X, w)
    return X, w, v
