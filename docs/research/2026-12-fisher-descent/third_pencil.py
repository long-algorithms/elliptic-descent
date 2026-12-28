"""The model-two pencil over K(sqrt(q)) and its distinguished factorization."""

from flint import fmpq_poly as P
from itertools import permutations
from math import prod, lcm
from pencil9 import read
from quartic9 import form_matrix, quadratic
from last_char import discriminant
from check_seven import get


def extend(base, k):
    class L:
        def __init__(self, a=0, b=0):
            if type(a) == L:
                self.a, self.b = a.a, a.b
            else:
                self.a, self.b = base(a), base(b)

        def __add__(self, y):
            y = L(y)
            return L(self.a + y.a, self.b + y.b)

        __radd__ = __add__

        def __neg__(self):
            return L(-self.a, -self.b)

        def __sub__(self, y):
            return self + -L(y)

        def __rsub__(self, y):
            return -self + y

        def __mul__(self, y):
            y = L(y)
            return L(self.a * y.a + k * self.b * y.b, self.a * y.b + self.b * y.a)

        __rmul__ = __mul__

        def norm(self):
            return self.a * self.a - k * self.b * self.b

        def bar(self):
            return L(self.a, -self.b)

        def __truediv__(self, y):
            z = self * L(y).bar()
            n = L(y).norm()
            return L(z.a / n, z.b / n)

        def __eq__(self, y):
            v = self - y
            return v.a == 0 and v.b == 0

        def save(self):
            return [self.a.save(), self.b.save()]

        def sqrt(self):
            if self.b == 0:
                try:
                    return L(self.a.sqrt())
                except AssertionError:
                    return L(0, (self.a / k).sqrt())
            t = self.norm().sqrt()
            for u in (t, -t):
                try:
                    a = ((self.a + u) / 2).sqrt()
                except AssertionError:
                    continue
                result = L(a, self.b / (2 * a))
                assert result * result == self
                return result
            raise AssertionError("no square root")

    return L


def det(A):
    return sum(
        (-1) ** sum(a > b for k, a in enumerate(p) for b in p[k + 1 :])
        * prod(A[j][p[j]] for j in range(4))
        for p in permutations(range(4))
    )


def setup(i):
    d = discriminant(get(i, verify=False)[0])
    K = quadratic(d)
    t = read(f"theta7_{i}")
    q, delta = [K(*t[n]) for n in ["q", "delta"]]

    def nonsquare(t):
        try:
            t.sqrt()
        except AssertionError:
            return True
        return False

    assert nonsquare(q) and nonsquare(delta) and nonsquare(delta / q)
    L = extend(K, q)
    D = L(delta)
    M = extend(L, D)
    S = [
        [L(K(*v[:2]), K(*v[2:])) for v in col]
        for col in read(f"pair9_{i}_2_0") + read(f"pair9_{i}_2_1")
    ]
    A = [list(row) for row in zip(*S)]
    pivots = []
    for j in range(10):
        k = len(pivots)
        r = next((h for h in range(k, 8) if A[h][j] != 0), None)
        if r is None:
            continue
        pivots.append(j)
        A[k], A[r] = A[r], A[k]
        A[k] = [v / A[k][j] for v in A[k]]
        for h in range(8):
            if h != k:
                A[h] = [u - A[h][j] * v for u, v in zip(A[h], A[k])]
    assert len(pivots) == 8

    def relation(j):
        c = [L(0) for _ in range(10)]
        c[j] = L(1)
        for h, p in enumerate(pivots):
            c[p] = -A[h][j]
        assert all(sum(x * y for x, y in zip(row, c)) == 0 for row in zip(*S))
        t = lcm(*(int(x.denominator) for v in c for x in [v.a.a, v.a.b, v.b.a, v.b.b]))
        return form_matrix([v * (2 * t) for v in c])

    H, J = [relation(j) for j in range(10) if j not in pivots]
    return K, L, M, H, J, D, d, q


def coefficients(H, J):
    lead = det(H)
    c = det(J)

    def val(t):
        return (
            det([[a * t + b for a, b in zip(u, v)] for u, v in zip(H, J)])
            - lead * t**4
            - c
        )

    u, v, z = val(1), val(-1), val(2)
    w = (u + v) / 2
    p = (z - 4 * w - (u - v)) / 6
    r = (u - v) / 2 - p
    print("determinant computed", flush=True)
    return [x / lead for x in [p, w, r, c]]


def roots(F, d, q):
    L = type(F[0])

    def n(u):
        a, b, c, e = [
            P([f(x) for x in u])
            for f in (
                lambda x: x.a.a,
                lambda x: x.a.b,
                lambda x: x.b.a,
                lambda x: x.b.b,
            )
        ]
        v = c * c + d * e * e
        w = 2 * c * e
        h = a * a + d * b * b - q.a * v - d * q.b * w
        j = 2 * a * b - q.a * w - q.b * v
        return h * h - d * j * j

    f = n(F)
    print("norm degree", f.degree(), "height", max(len(str(x)) for x in f), flush=True)
    for fac, _ in f.factor()[1]:
        print("degree", fac.degree(), flush=True)
        if fac.degree() > 4:
            continue
        u = [L(x) for x in fac]
        v = list(F)
        while len(v) > 1:
            while len(u) >= len(v):
                c = u[-1] / v[-1]
                k = len(u) - len(v)
                for j, x in enumerate(v):
                    u[k + j] = u[k + j] - c * x
                while u and u[-1] == 0:
                    u.pop()
            u, v = v, u
        if not v and len(u) == 2:
            yield -u[0] / u[1]


def run(i):
    K, L, M, H, J, D, d, q = setup(i)
    p, w, r, s = coefficients(H, J)
    b = p / 2
    z = b * b - w
    F = [-s * z - r * r / 4, b * r - 2 * s, -w, L(2)]
    for c in roots(F, d, q):
        try:
            hb = ((z + 2 * c) / D).sqrt()
            hc = (b * c - r / 2) / (D * hb)
            y = -(hc / hb).bar()
            g = ((y * y + c.bar() + y * b.bar()) / D).sqrt()
        except AssertionError as err:
            print("skip", err, flush=True)
            continue
        print("found fixed", flush=True)
        B = M(b, hb)
        C = M(c, hc)
        E = B * B - 4 * C
        for v in (g, -g):
            t = M(y, v)
            value = (((t + M(p.bar())) * t + M(w.bar())) * t + M(r.bar())) * t + M(
                s.bar()
            )
            value = value * M(det(H).bar())
            try:
                l = (value / E).sqrt()
            except AssertionError:
                continue
            assert l != 0 and value == E * l * l
            assert D * g * g == y * y + c.bar() + y * b.bar() and g != 0 and hb != 0
            assert (
                D * hb * hb == b * b + 2 * c - w
                and D * hb * hc == b * c - r / 2
                and D * hc * hc == c * c - s
            )
            print(i, "verified, relative sign", 1 if g == v else -1, flush=True)
            return dict(
                fixed=[y.save(), v.save()], factor=[a.save() for a in (B, C, E, l)]
            )
    raise ValueError(i)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    import json

    for i in [12, 16]:
        out = run(i)
        with open(f"fixed2_{i}.json", "w") as f:
            json.dump(out, f, indent=2)
            f.write("\n")
