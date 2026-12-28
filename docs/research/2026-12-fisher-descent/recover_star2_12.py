"""Interpolate the model-zero square root of the octic norm at 1289."""

from transfer12 import (
    IJ,
    key,
    fmpz,
    fmpq,
    pa,
    fields,
    solve,
    lift,
    reduce,
    root,
    product,
    sqrt_mod,
)
from half2_12 import half_coefficients
from check_reduce2 import read, unpack, K, L, M, entries
from rebuild_reduce2 import dual, R
import json
from trace12 import o, T, l, theta, sc, k
from audit_half2_12 import lift as points, dot, mon
from solve12 import log
from functools import lru_cache

p = 1289
lam = list(map(lambda t: sc.L(*t), read("line_12_0")))
P0 = [[sc.L(*x) for x in col] for col in read("pair9_12_0")[0]]
V = [
    [sum(a * P0[key(i, j)][z] for i, a in enumerate(lam)) for z in range(8)]
    for j in range(4)
]
A0 = [sum(a * row[z] for a, row in zip(lam, V)) for z in range(8)]


@lru_cache(None)
def coefficients():
    return half_coefficients()


def red(x, m):
    y = fmpq(str(x)) if isinstance(x, str) else x
    return fmpz(int(y.numerator)) * pow(fmpz(int(y.denominator)), -1, m) % m


def getpts():
    def r(x):
        return int(red(x, fmpz(p)))

    out = []
    for X, w, v in points(p, r):
        i = X[1]

        def jac(A):
            return [
                sum(
                    (int(a == h) * X[b] + int(b == h) * X[a]) * int(z)
                    for (a, b), z in zip(IJ, A)
                )
                % p
                for h in (2, 3)
            ]

        (a, b), (c, d) = map(jac, [o["F"], o["G"]])
        if (a * d - b * c) % p == 0:
            continue
        if sum(t[0][1] == i for t in out) >= 1:
            continue
        out.append((X, w, v))
        if len(out) == 13:
            break
    return out


def prepare(m):
    inv = lambda x: pow(fmpz(x), -1, m)

    def r(x):
        return red(x, m)

    s = root(k, 12, m)

    def split(a):
        return [[(r(t.a) + z * r(t.b)) % m for t in a] for z in (s, -s)]

    P = [split(row) for row in [A0] + V]
    G = [[r(x) for x in row] for row in zip(*l["transfer"])]
    U, V1 = [[r(x) for x in row] for row in T[:2]]
    top, bot, c = T[2:]
    d1, d2 = [[r(x) for x in row] for row in bot]
    out = []
    for X0, w0, v0 in getpts():
        X = list(map(fmpz, X0))
        for j in range(18):

            def jac(A):
                return [
                    sum(
                        (int(a == h) * X[b] + int(b == h) * X[a]) * z
                        for (a, b), z in zip(IJ, A)
                    )
                    % m
                    for h in (2, 3)
                ]

            (a, b), (g, h) = map(jac, [o["F"], o["G"]])
            u, v = [dot(mon(X, 2), row) % m for row in (o["F"], o["G"])]
            if u == v == 0:
                break
            D = inv(a * h - b * g)
            X[2] = (X[2] - (u * h - v * b) * D) % m
            X[3] = (X[3] - (v * a - u * g) * D) % m
        assert u == v == 0
        fs = [None] + [[x % m for x in mon(X, n)] for n in range(1, 5)]
        w = root(dot(fs[2], o["f"]) * inv(o["m"]) % m, w0, m)
        v = root((dot(fs[4], U) + w * dot(fs[3], V1)) % m, v0, m)
        D0 = (w * dot(fs[1], d1) + dot(fs[2], d2) + v * r(c)) % m
        pairs = [dot(row, fs[2]) % m for row in G]
        Y = [
            sum(pairs[key(i, h)] * r(t) for h, t in enumerate(l["l0"])) * inv(w) % m
            for i in range(4)
        ]
        n = v * 2 * r(sc.beta[2]) * inv(w) % m
        (a, b), *cols = [[dot(row, X + Y) % m for row in mat] for mat in P]
        assert (a * b - n * n) % m == 0
        basis = [
            (x * n + i * y * a) * inv(n * (a + n)) % m for i in [1, -1] for x, y in cols
        ]
        basis[4:] = [y * s % m for y in basis[4:]]
        assert (
            sum(r(z.a) * x + r(z.b) * y for z, x, y in zip(lam, basis, basis[4:])) - 1
        ) % m == 0
        out.append((fs, w, v, D0, basis))
    return out


def evals(place, m, pts):
    r, a, b = lift(place, m)

    def K(x):
        return (red(x[0], m) + r * red(x[1], m)) % m

    def mat(z):
        return [[reduce(x, m, [r, a, z]) for x in row] for row in coefficients()]

    E, H = mat(b), mat(-b)
    W = [reduce(x, m, [r, -a, b]) for x in coefficients()[0]]
    inv = lambda x: pow(fmpz(x), -1, m)
    out = []
    for fs, w, v, D0, basis in pts:

        def f(row, i):
            return dot(map(K, row), fs[i]) % m

        Y = [(f(row, 3) + w * f(row2, 2)) * inv(v) % m for row, row2 in theta["forms"]]
        f1, f2, f3, f4 = [f(row, i) for i, row in enumerate(theta["sections"], 1)]
        F = (w * f1 + f2 + (w * f3 + f4) * inv(v)) % m
        Q = Y + fs[1]
        m0, m1 = dot(E[0], Q) % m, dot(W, Q) % m
        n = (2 * F * inv(w * K(theta["multiplier"])) - (m0 + m1) * inv(2)) % m
        assert (n * n - m0 * m1) % m == 0

        def fun(C):
            _, A, B = [dot(row, Q) % m for row in C]
            return (n * A + m0 * B) * inv(n * (m0 + n)) % m

        z = fun(E) * fun(H) * F * inv(D0) % m
        assert z % p
        out.append(z)
    return [1, r, a, r * a % m], out


def signs(pts, z):
    R = [sqrt_mod(int(x * pow(z[0], -1, p) % p), p) for x in z]
    assert None not in R
    B = [row[-1] for row in pts]
    I = solve(
        [row + [int(i == j) for j in range(8)] for i, row in enumerate(B[:8])],
        8,
        fmpz(p),
    )
    for sig in product([1, -1], repeat=7):
        a = [x * y for x, y in zip((1,) + sig, R)]
        c = [dot(row, a) % p for row in I]
        if all((dot(row, c) ** 2 - r * r) % p == 0 for row, r in zip(B, R)):
            return a
    raise ValueError("no signs")


def solve2(k):
    P = list(fields(p))[::2]
    pts = prepare(fmpz(p))
    sig = [signs(pts, evals(t, fmpz(p), pts)[1]) for t in P]
    log("signs", sig)
    m = fmpz(p) ** k
    pts = prepare(m)
    log("lifted")
    B = [row[-1] for row in pts]
    I = solve(
        [row + [int(i == j) for j in range(8)] for i, row in enumerate(B[:8])], 8, m
    )
    data = []
    for t, sg in zip(P, sig):
        field, z = evals(t, m, pts)
        a = [root(x * pow(z[0], -1, m) % m, s, m) for x, s in zip(z, sg)]
        c = [dot(row, a) % m for row in I]
        assert all((dot(row, c) ** 2 * z[0] - x) % m == 0 for row, x in zip(B, z))
        y = pow(c[0], -1, m)
        data.append(field + [(x * y) % m for x in c] + [z[0] * pow(y, -2, m) % m])
        log("embedded", t)
    C = solve(data, 4, m)

    def frac(x):
        y = pa.bestappr(pa.Mod(int(x), int(m)))
        if y.type() == "t_VEC":
            raise ValueError
        return str(fmpq(int(y.numerator()), int(y.denominator())))

    result = [list(map(frac, col)) for col in zip(*C)]
    log("lengths", [[len(x) for x in row] for row in result])
    return result


def compress(rows):
    def un(row):
        return unpack(row + [0] * 4).a

    raw = list(map(un, rows))

    def coord(x):
        return entries(M(x))[:4]

    B = [un([int(i == j) for i in range(4)]) for j in range(4)]
    X = R([[a for t in raw[:8] for a in coord(u * t)] for u in B])
    U, F = dual(X)
    print("LLL", max(a.bit_length() for a in F.entries()), flush=True)
    _, A = (F * F.transpose()).lll(rep="gram", gram="exact", transform=True)
    h = un((R(A) * U).tolist()[0])
    S = [h * t for t in raw[:8]]
    beta = raw[8] * L(K(*theta["norm"][:2])) / (h * h)
    info = lambda row: max(
        max(a.numerator.bit_length(), a.denominator.bit_length())
        for t in row
        for a in coord(t)
    )
    print("heights", info(S), info([beta]))
    assert all(a.denominator == 1 for t in S for a in coord(t))
    return dict(coeff=[x.save() for x in S], beta=beta.save())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    doc = compress(solve2(16384))
    with open("star2_replay.json", "w") as file:
        json.dump(doc, file, indent=1)
