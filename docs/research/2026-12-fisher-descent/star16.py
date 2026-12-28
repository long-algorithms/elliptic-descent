"""Exact norm check for the first half-section on entry 16. Run in the Fisher directory."""

from fractions import Fraction

from audit_octic import projector, form, mons, t
from check_seven import primitive
from flint import fmpq as Q
from check_norm16 import half_coefficients
from pencil9 import read
from quartic9 import quadratic, key

o, l, r, beta = [read(s) for s in ("dlfour16_1", "comp7_16", "lift7_16", "beta_16")]
k, j = o["D"], l["D"]
L = quadratic(k)
assert k == 14595 and j == 1226417483


def contents():
    h, a, s = map(Fraction, r["mu"])
    u, b, C = map(Fraction, beta)

    def trace(g, x, y, name):
        return [x * Fraction(*p[0]) + g["D"] * y * Fraction(*p[1]) for p in g[name]]

    _, c1 = primitive(
        o,
        [trace(l, h, a, z) for z in ("plane", "H")]
        + [[s * Fraction(x) for x in r[z]] for z in ("B", "A")],
    )
    _, c0 = primitive(o, [trace(o, u, b, z) for z in ("L", "cross")], [C])
    return Q(str(r["scale"] * c1 / c0))


def extension(D):
    class Field:
        def __init__(self, a=0, b=0):
            self.x, self.y = L(a), L(b)

        def __add__(a, b):
            if not isinstance(b, Field):
                b = Field(b)
            return Field(a.x + b.x, a.y + b.y)

        __radd__ = __add__

        def __mul__(a, b):
            if not isinstance(b, Field):
                b = Field(b)
            return Field(a.x * b.x + a.y * b.y * D, a.x * b.y + a.y * b.x)

        __rmul__ = __mul__

        def bar(a):
            return Field(a.x, -a.y)

        def norm(a):
            return a.x * a.x - D * a.y * a.y

    return Field


delta = L(*[Q(*p) for p in o["d"]])
M = extension(delta)
U = extension(L(j))


def first():
    record = half_coefficients()

    def parse(v):
        return [M(L(a, b), L(c, d)) for a, b, c, d in record[v]]

    m, A, B = map(parse, ("m", "A", "B"))
    assert all(not a.y for a in m)
    return [z.x for z in m], A, B


def second(doc):
    def load(pair):
        return [L(*x) for x in pair]

    c = L(*doc["c"])
    eta = M(*load(doc["multiplier"]))
    assert c and eta.norm() == c * j / contents(), "scalar norm"
    z = [U(*load(pair)) for pair in doc["W"]]
    assert len(z) == 4
    S = [[U(L(x), L(y)) for x, y in col] for col in read("pair9_16_1")[0]]
    lam = [U(L(x), L(y)) for x, y in read("line_16_1")]

    def project(g, h):
        v = [
            sum(g[p] * h[q] * S[key(p, q)][i] for p in range(4) for q in range(4))
            for i in range(8)
        ]
        return v[4:] + v[:4]

    return c, project(z, z), project(z, lam)


def value(a):
    return a.a + t * a.b


W = form(o["f"], mons(2)) / o["m"]
wy = [form([Q(v) for v in row], mons(2)) for row in zip(*l["transfer"])]
wy = [sum(Q(d) * wy[key(i, h)] for h, d in enumerate(l["l0"])) for i in range(4)]


def check(root):
    m, A, B = first()
    c, V, Z = second(root)

    # Evaluate in the graded ring of C with w^2 = W. Homogenize
    # each linear expression by multiplying by w before reduction.
    def pair(a, b):
        p, q = a
        h, g = b
        return red(p * h + W * q * g), red(p * g + q * h)

    def red(z):
        return z % (t * t - k)

    def add(a, b):
        return [x + y for x, y in zip(a, b)]

    def scale(a, z):
        return [red(value(z) * v) for v in a]

    def linear(a):
        return form(list(map(value, a[4:])), wy), form(list(map(value, a[:4])), mons(1))

    def split(a):
        return linear([v.x for v in a]), linear([v.y for v in a])

    def norm(a, d):
        x, y = split(a)
        return add(pair(x, x), scale(pair(y, y), -d))

    pr = projector(o)

    def coeffs(a, n):
        cols = []
        for g, degree in zip(a, (n, n - 1)):
            H = pr([g.subs({"t": i}) for i in (0, 1)], degree)
            cols.extend(H.entries())
        return cols

    # Even part in the X/D involution. Clear m and its conjugate.
    m0 = linear(m)
    m1 = linear([L(z.a, -z.b) for z in m])
    left = scale(add(pair(norm(A, delta), m1), pair(norm(B, delta), m0)), c)
    right = pair(pair(m0, m1), scale(linear([z.x for z in V]), L(2)))
    assert not any(coeffs(add(left, scale(right, L(-1))), 6)), "even"
    # Odd part. The product of the two distinguished sections on each
    # pencil is n0=2Cv/w and n1=2s(A7+w B7)/(vw).
    aa, ab = split(A)
    ba, bb = split(B)
    O = add(pair(aa, ba), scale(pair(ab, bb), -delta))
    E = norm(Z, L(j))
    C = Q(beta[2])
    s = Q(r["mu"][2])
    c6 = C * C / (Q(beta[0]) ** 2 - k * Q(beta[1]) ** 2)
    cross = [L(*[Q(*b) for b in a]) for a in o["cross"]]
    LL = [L(*[Q(*b) for b in a]) for a in o["L"]]
    P = form(list(map(value, cross)), mons(2)), form(list(map(value, LL)), mons(1))
    P = pair(P, [v.compose(*mons(1), -t) for v in P])
    Z7 = [form(list(map(Q, r[key0])), mons(n)) for key0, n in (("A", 4), ("B", 3))]
    left = coeffs(scale(pair(O, Z7), c * s * c6), 8)
    right = coeffs(scale(pair(E, P), L(C)), 8)
    assert any(left)
    assert left == [-v for v in right], "odd"
    return True


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check(read("star_16"))
    print("16: scalar norm and even/odd identities verified over L")
