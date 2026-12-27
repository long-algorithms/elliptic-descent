"""Arithmetic on Fisher's quartic. The last indeterminate denotes sqrt(K)."""

from math import lcm

from flint import fmpz_mat

from audit_octic import (
    Mat,
    Q,
    form,
    json,
    lru_cache,
    mons,
    projector,
    ring,
    t,
    tuples,
    x,
)

K = 1646853330721
mod = t * t - K


def read(f):
    with open(f) as fp:
        return json.load(fp)


o = read("cover8.json")
l = read("comp7.json")
space = projector(o)
W = form(o["f"], mons(2)) / o["m"]


def one(a):
    return Q(a[0]) + t * Q(a[1])


def load(a):
    return [one(k) for k in a]


def lin(a):
    return form(a, x)


def cross(a, b):
    return [
        a[i] * b[j] + (a[j] * b[i] if i != j else 0) for i, j in tuples(range(4), 2)
    ]


def cut(a):
    return a % mod


def bar(a):
    return a.compose(*x, -t)


def parts(a):
    a = cut(a)
    p = a.subs({"t": 0})
    return p, (a - p) // t


def const(a):
    z = a.to_dict()
    f = z.pop((0,) * 5, 0)
    assert not z
    return Q(f)


def inv(a):
    return bar(a) / const(cut(a * bar(a)))


def pull(V, u, v):
    return cut(form(cross(u, v), V))


def equal(a, d):
    return not any(space(list(parts(a)), d).entries())


def div(a, b, d):
    num, den = a, b
    # division by a quadric on C over K
    a = cut(a * bar(b))
    b = cut(b * bar(b))
    T = space([b * m for m in mons(d)] + list(parts(a)), d + 4).rref()[0]
    c = [ring.constant(0)] * len(mons(d))
    for row in T.tolist():
        if not any(row):
            continue
        j = next(i for i, z in enumerate(row) if z)
        assert j < len(c)
        c[j] = one(row[-2:])
    out = form(c, mons(d))
    assert equal(num - den * out, d + 2)
    return out


def array(f, d):
    a, b = parts(f)
    z0, z1 = a.to_dict(), b.to_dict()
    return [[str(z.get(next(iter(m.to_dict())), 0)) for z in (z0, z1)] for m in mons(d)]


def compute(data):
    T = [form(list(map(Q, v)), mons(2)) for v in zip(*l["transfer"])]
    p0, p1 = [lin(load(u)) for u in data["plane"]]
    (l0, l1), (_z0, _z1) = [[load(u) for u in row] for row in data["tangent"]]
    q = one(data["q"])
    y = load(data["y"])
    cc = one(data["cc"])
    h = pull(T, y, list(map(Q, l["l0"])))
    u, v = map(one, data["mu"])
    A, B = zip(
        *[[form(load(s), mons(j)) for s, j in zip(f, (3, 2))] for f in data["forms"]]
    )

    def with_y(X):
        a, b = form(l0, X), form(l1, X)
        return cut(u * a + q * v * b), cut(2 * W * (p0 * a - q * p1 * b) * inv(cc))

    a, b = with_y(A)
    c, d = with_y(B)
    return [
        cut(u * p0 + q * v * p1),
        h / 2,
        cut(a + div(d, h, 3)),
        cut(W * c + div(b, h, 4)),
    ]


# integral lattice of the quotient, retained for content computations
@lru_cache(None)
def lattice(d):
    if d == 1:
        return fmpz_mat([[int(i == j) for j in range(4)] for i in range(4)])

    def col(y):
        f = y.to_dict()
        return [int(f.get(next(iter(m.to_dict())), 0)) for m in mons(d)]

    M = fmpz_mat(
        [col(form(o[k], mons(2)) * m) for k in ["F", "G"] for m in mons(d - 2)]
    ).transpose()
    H, T = M.hnf(transform=True)
    assert H == T * M and abs(T.det()) == 1 and M.rank() == len(mons(d)) - 4 * d
    return fmpz_mat(T.tolist()[-4 * d :])


def coeffs(a):
    out = []
    for j, q in enumerate(a, 1):
        V = Mat([[Q(y) for y in row] for row in q])
        out.extend((Mat(lattice(j)) * V).tolist())
    return out


def prim(rows):
    d = lcm(*(int(y.denominator) for row in rows for y in row))
    z = [[int(y * d) for y in row] for row in rows]
    return z, d


def hnf(a):
    z, d = prim(coeffs(a))
    B = fmpz_mat(z + [[K * y, x] for x, y in z]).hnf()
    H = fmpz_mat(B.tolist()[:2])
    return H, d


def scale(a, s):
    return [array(cut(form(load(q), mons(d)) * one(s)), d) for d, q in enumerate(a, 1)]
