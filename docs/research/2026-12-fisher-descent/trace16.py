"""Functions used to descend the first half-section to Q on entry 16."""

from functools import lru_cache
from fibre9 import Q, dot, extension, fibre, form, mons, rat
from check_seven import get, SIXTH
from last_geometry import companion
from last_char import discriminant
from pencil9 import read
import star16 as sc
from quartic9 import key

e, o, l, r, T = get(16, verify=False)
d = discriminant(e)
theta = read("theta7_16")
doc = read("star_16")
j, k = sc.j, sc.k
from math import isqrt
u=(sc.delta.a**2-k*sc.delta.b**2)/d
s=Q(isqrt(int(u.numerator)),isqrt(int(u.denominator)))
assert s * s * d == sc.delta.a**2 - k * sc.delta.b**2
assert d == 288950584484881


def alpha(scale):
    assert scale in read("eighth_16")["options"]
    obj = companion(o, l, d, SIXTH[16])
    return rat(obj.content(obj.scale(theta["sections"], theta["norm"][:2]))) * scale


@lru_cache(None)
def lines():
    m, A, B = sc.first()
    eta = sc.M(*[sc.L(*x) for x in doc["multiplier"]])
    V = sc.second(doc)[2]
    lam = [sc.U(sc.L(a), sc.L(b)) for a, b in read("line_16_1")]
    mat = read("pair9_16_1")[0]

    def product(h):
        return sum(
            lam[a] * lam[b] * sc.U(sc.L(x), sc.L(y))
            for a in range(4)
            for b in range(4)
            for x, y in [mat[key(a, b)][h]]
        )

    m1 = [product((i + 4) % 8) for i in range(8)]
    return m, [eta * x for x in A], [eta * x for x in B], V, m1


def half(X, w, v):
    L = extension(type(w), k)
    pairs = [form(row, X, 2) for row in zip(*l["transfer"])]
    Y = [
        sum(pairs[key(i, h)] * Q(z) for h, z in enumerate(l["l0"])) / w
        for i in range(4)
    ]
    assert mons(Y, 2) == pairs

    def lin(row):
        return dot([L(a.a, a.b) for a in row], X + Y)

    def block(row):
        return lin([a.x for a in row]), lin([a.y for a in row])

    m, A, B, V, m1 = lines()
    m = lin(m)
    n0 = v * (2 * Q(sc.beta[2])) / w
    assert m.norm() == n0 * n0
    ratio = m / n0
    x, y = [(a + ratio * b) / (m + n0) for a, b in zip(block(A), block(B))]
    M, N = block(m1)
    a, b = block(V)
    n1 = (form(r["A"], X, 4) + w * form(r["B"], X, 3)) * (2 * Q(r["mu"][2])) / (v * w)
    assert M * M - N * N * j == L(n1 * n1)
    B = j * (b + (M * b - N * a) / n1) / (M + n1)
    _, _, top, bot, c = T
    D0 = w * form(bot[0], X, 1) + form(bot[1], X, 2) + v * rat(c)
    D1 = (
        w * form(top[0], X, 1)
        + form(top[1], X, 2)
        + (w * form(top[2], X, 3) + form(top[3], X, 4)) / v
    )
    u2 = D1 / (D0 * r["scale"])
    assert x * x - B * B * u2 == y * y * L(sc.delta.a, sc.delta.b)
    g = x.norm() + B.norm() * u2
    ell = 2 * (x * B.bar()).a
    h = y.norm() * s
    assert g * g - h * h * d == ell * ell * u2
    return x, B, g, ell, h, D0, u2


def system(X, w, v, D0):
    K = extension(type(w), d)

    def parse(a):
        return K(*map(Q, a))

    def at(row, n):
        return dot(list(map(parse, row)), mons(X, n))

    t = theta
    q = parse(t["q"])
    YY = [(at(a, 3) + at(b, 2) * w) / v for a, b in t["forms"]]
    assert mons(YY, 2) == [2 * at(row, 2) for row in t["transfer"]]
    f1, f2, f3, f4 = [at(row, i) for i, row in enumerate(t["sections"], 1)]
    F = f1 * w + f2 + (f3 * w + f4) / v
    f = F * parse(t["norm"][:2]) / D0

    def col(row):
        return [dot([parse(a[i : i + 2]) for a in row], YY + X) for i in (0, 2)]

    S = [col(row) for row in read("pair9_16_2_0")[:4]]
    M, N = S[0]
    n = 2 * F / (parse(t["multiplier"]) * w) - M
    assert n * n == M * M - q * N * N

    def trace(a, b):
        return (a + (M * a - q * N * b) / n) / (M + n)

    basis = [trace(a, b) for a, b in S] + [trace(q * b, a) for a, b in S]
    assert basis[0] == 1
    return f, basis


def data(i, diff=False):
    X, w, v = fibre(o, T, i, diff)
    x, B, g, ell, h, D0, u2 = half(X, w, v)
    f, basis = system(X, w, v, D0)
    return type(f)(g, h), f, basis, ell, u2
