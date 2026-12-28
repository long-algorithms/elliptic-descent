"""Compute four times the good vertical divisor as a quadratic fractional ideal."""

from reduce_comp16 import K, L, M, d, q, read, unpack
from trace16 import lines, l, o, key, theta, k, j, sc, alpha
from check_four import relations
from quartic9 import IJ, quadratic
from lastnorm16 import check
from check_star2_16 import second, normalize
from descend2_16 import multipliers
from flint import fmpz_mat as Z, fmpq_mat as R, fmpq as Q
from math import lcm
from functools import lru_cache


def hnf(A):
    H = Z(A).hnf()
    return Z([r for r in H.tolist() if any(r)])


def ideal(values):
    W = [[z.a, z.b] for z in values]
    W += [[d * y, x] for x, y in W]
    n = lcm(*(int(x.denominator) for t in W for x in t))
    H = hnf([[int(x * n) for x in t] for t in W])
    assert H.nrows() == 2
    return [K(Q(a, n), Q(b, n)) for a, b in H.tolist()]


def mul(A, B):
    return ideal([a * b for a in A for b in B])


def inv(A):
    v = abs(A[0].a * A[1].b - A[0].b * A[1].a)
    return [K(z.a, -z.b) / v for z in A]


def div(A, B):
    return mul(A, inv(B))


def sq(A):
    return mul(A, A)


def principal(x):
    return ideal([K(x)])


@lru_cache(None)
def projection(n):
    A = Z(relations(o["F"], o["G"], n))
    H, T = A.transpose().hnf(transform=True)
    R0 = Z(T.tolist()[H.rank() :])
    assert abs(T.det()) == 1 and R0 * A.transpose() == Z(R0.nrows(), A.nrows())
    return R0.tolist()


def project(n, A):
    if n == 1:
        return A
    return [
        sum(t * int(y) for t, y in zip(A, row, strict=True)) for row in projection(n)
    ]


def ordinate(model, W):
    if model == 0:
        X, Y = W[:4], W[4:]
    else:
        Y, X = W[:4], W[4:]
    if model == 2:
        T = [[K(*a) * 2 for a in row] for row in theta["transfer"]]
    else:
        T = [[K(a) for a in row] for row in zip(*l["transfer"])]
    A = [
        sum(Y[i] * Y[j] * t * (1 + (i != j)) for (i, j), t in zip(IJ, col))
        for col in zip(*T)
    ]
    return ideal([t * t for t in X] + project(2, A))


@lru_cache(None)
def model(i):
    if i == 2:
        P = [
            [L(K(*a[:2]), K(*a[2:])) for a in row]
            for row in read("pair9_16_2_0") + read("pair9_16_2_1")
        ]
        return [L(1), L(0), L(0), L(0)], P
    G = quadratic([k, j][i])
    return [G(*t) for t in read(f"line_16_{i}")], [
        [G(*v) for v in row] for row in read(f"pair9_16_{i}")[0]
    ]


def product(i, v, w):
    P = model(i)[1]
    return [
        sum(v[x] * w[y] * P[key(x, y)][a] for x in range(4) for y in range(4))
        for a in range(8)
    ]


def image(i, v):
    return ordinate(i, [K(t.b) for t in product(i, v, v)])


@lru_cache(None)
def denominator(i):
    return image(i, model(i)[0])


def order4(i, v):
    return div(image(i, v), denominator(i))


def solve0(col):
    lam, P = model(0)
    G = type(lam[0])
    rows = [
        [sum(lam[x] * P[key(x, y)][a] for x in range(4)) for y in range(4)]
        + [G(z.a, z.b)]
        for a, z in enumerate(col)
    ]
    for i in range(4):
        h = next(h for h in range(i, 8) if rows[h][i])
        rows[h], rows[i] = rows[i], rows[h]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for h in range(8):
            if h != i:
                rows[h] = [a - b * rows[h][i] for a, b in zip(rows[h], rows[i])]
    assert all(not r[-1] for r in rows[4:])
    return [row[-1] for row in rows[:4]]


def rational(scale):
    m, A, B, V, m1 = lines()
    lam = sc.L(*read("trace_16")["scales"][str(scale)]["lam"])

    def bar(z):
        return sc.L(z.a, -z.b)

    col = [(lam * a.x - bar(lam * b.x)) / sc.L(0, 2) for a, b in zip(A, B)]
    W = solve0(col)
    U = order4(0, W)
    G = type(model(1)[0][0])
    W1 = [
        G(j * (lam * sc.L(*y)).b, (lam * sc.L(*x)).b) for x, y in read("star_16")["W"]
    ]
    V = order4(1, W1)
    return mul(principal(k * k), ideal(U + V))


def fideal():
    assert any(t != 0 for t in project(2, [K(*a) for a in theta["sections"][1]]))
    c = K(*theta["norm"][:2])
    return ideal(
        [
            t * c
            for i, row in enumerate(theta["sections"], 1)
            for t in project(i, [K(*x) for x in row])
        ]
    )


def quadratic_part(s, mu, coeff):
    a = check(s)
    x = [(a * (mu * t).a).b for t in coeff]
    W = [L(x[i], x[i + 4]) for i in range(4)]
    V2 = order4(2, W)
    S = [(a * L(*[K(*z) for z in row])).b for row in read("star2_16")["coeff"]]
    from third_pencil import extend

    D = extend(K, K(k))
    W0 = [D(S[i], S[i + 4]) for i in range(4)]
    P = [[D(v.a, v.b) for v in col] for col in model(0)[1]]
    diff = [
        sum(W0[i] * W0[h] * P[key(i, h)][l0] for i in range(4) for h in range(4)).b
        for l0 in range(8)
    ]
    V0 = div(ordinate(0, diff), denominator(0))
    b2 = mul(fideal(), principal(2 / alpha(s)))
    return mul(principal(q * q), ideal(mul(sq(b2), V2) + V0))


def calc(coeff):
    for s, mu in multipliers():
        I = div(quadratic_part(s, mu, coeff), rational(s))
        yield s, ideal([K(x.a, -x.b) for x in I])
