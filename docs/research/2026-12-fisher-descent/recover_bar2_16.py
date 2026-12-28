"""Regenerate the final section coefficients on both scales."""

from recover_star2_16 import *
from transfer_comp16 import S
from descend2_16 import multipliers
from trace16 import alpha, r as liftdata
from check_star2_16 import second, normalize
from shrink16 import compress as shorten

j = 1226417483
J = sc.quadratic(j)
lm = [J(*z) for z in read("line_16_1")]
pr1 = [[J(*x) for x in col] for col in read("pair9_16_1")[0]]
p1 = [
    [sum(a * pr1[key(i, z)][h] for i, a in enumerate(lm)) for h in range(8)]
    for z in range(4)
]
l1 = [sum(a * row[h] for a, row in zip(lm, p1)) for h in range(8)]


def model1(m):
    rt = root(j, 61, m)

    def r(x):
        return red(x, m)

    inv = lambda x: pow(fmpz(x), -1, m)

    def split(row):
        return [[(r(t.a) + u * r(t.b)) % m for t in row] for u in (rt, -rt)]

    P = list(map(split, [l1] + p1))
    E, H = [[r(t) for t in liftdata[key0]] for key0 in ["A", "B"]]
    top = [[r(t) for t in row] for row in T[2]]
    G = [[r(t) for t in row] for row in zip(*l["transfer"])]
    out = []
    for fs, w, v, D0, basis in prepare(m):
        X = fs[1]
        pairs = [dot(row, fs[2]) % m for row in G]
        Y = [
            sum(pairs[key(i, h)] * r(t) for h, t in enumerate(l["l0"])) * inv(w) % m
            for i in range(4)
        ]
        n = (
            (dot(E, fs[4]) + w * dot(H, fs[3]))
            * 2
            * r(liftdata["mu"][2])
            * inv(v * w)
            % m
        )
        (a, b), *cols = [[dot(row, Y + X) % m for row in mat] for mat in P]
        assert (a * b - n * n) % m == 0
        U = [
            (x * n + i * y * a) * inv(n * (a + n)) % m for i in [1, -1] for x, y in cols
        ]
        U[4:] = [z * rt % m for z in U[4:]]
        g1, g2, g3, g4 = [dot(row, fs[i]) % m for i, row in enumerate(top, 1)]
        D1 = (g1 * w + g2 + (g3 * w + g4) * inv(v)) % m
        u2 = D1 * inv(D0 * liftdata["scale"]) % m
        out.append((fs, w, v, D0, basis, u2, U))
    return out


def evalb(t, m, pts, allmus):
    r, a, e = lift(t, m)
    inv = lambda x: pow(fmpz(x), -1, m)

    def K(x):
        return (red(x[0], m) + r * red(x[1], m)) % m

    def at(z):
        return dot([red(x, m) for x in entries(M(z))[:4]], [1, r, a, r * a % m]) % m

    def bar(z):
        return M(z.a.bar(), z.b.bar())

    doc = read("star2_16")
    scols = [unpack(z[0] + z[1] + [0] * 4) for z in doc["coeff"]]
    scols = [list(map(at, row)) for row in [scols, list(map(bar, scols))]]
    Q0 = [[at(x) for x in row] for row in S[:4]]
    Q1 = [[at(x.bar()) for x in row] for row in S[:4]]
    M0 = {
        s: [[at(t) for t in v] for v in mu + [[bar(z) for z in y] for y in mu]]
        for s, mu in allmus
    }
    out = {s: [] for s in M0}
    for fs, w, v, D0, W, u2, U in pts:

        def f(row, i):
            return dot(map(K, row), fs[i]) % m

        Y = [(f(row, 3) + w * f(row2, 2)) * inv(v) % m for row, row2 in theta["forms"]]
        f1, f2, f3, f4 = [f(row, i) for i, row in enumerate(theta["sections"], 1)]
        F = (w * f1 + f2 + (w * f3 + f4) * inv(v)) % m
        Q = Y + fs[1]

        A, A1 = [[dot(row, Q) % m for row in vals] for vals in [Q0, Q1]]
        m0, m1 = A[0], A1[0]
        n = (2 * F * inv(w * K(theta["multiplier"])) - (m0 + m1) * inv(2)) % m
        assert (n * n - m0 * m1) % m == 0
        I = inv(n * (m0 + n))
        O = [(x * n + i * m0 * y) * I % m for i in [1, -1] for x, y in zip(A, A1)]
        O[4:] = [x * a % m for x in O[4:]]
        sa, sb = [dot(row, W) % m for row in scols]
        f0 = F * K(theta["norm"][:2]) * inv(D0) % m
        for s, mu in M0.items():
            x, y, xb, yb = [dot(row, O) % m for row in mu]
            invb = red(alpha(s), m) * inv(2 * f0) % m
            assert (x * x - e * e * y * y - sa * sa * invb) % m == 0
            assert (xb * xb - e * e * yb * yb - sb * sb * invb) % m == 0
            g = (x * xb + sa * sb * invb) % m
            h = e * e * y * yb % m
            val = (g + h) * f0 * inv(u2) % m
            assert val % p
            out[s].append(val)
    return [1, r], out


def run(k):
    P = list(fields(p))[::4]
    allmus = []
    b, g, _ = normalize()
    coeff = second(b, g)
    for scale, mu in multipliers():
        z = [mu * v for v in coeff]
        allmus.append((scale, [[M(v.a) for v in z], [M(v.b) for v in z]]))
    pts = model1(fmpz(p))
    sg = [
        {s: signs(pts, z) for s, z in evalb(t, fmpz(p), pts, allmus)[1].items()}
        for t in P
    ]
    log("signs", sg)
    m = fmpz(p) ** k
    pts = model1(m)
    B = [row[-1] for row in pts]
    I = solve(
        [row + [int(i == j) for j in range(8)] for i, row in enumerate(B[:8])], 8, m
    )
    data = {s: [] for s, _ in allmus}
    for t, dct in zip(P, sg):
        field, obs = evalb(t, m, pts, allmus)
        for s, z in obs.items():
            a = [root(x * pow(z[0], -1, m) % m, u, m) for x, u in zip(z, dct[s])]
            c = [dot(row, a) % m for row in I]
            assert all((dot(row, c) ** 2 * z[0] - x) % m == 0 for row, x in zip(B, z))
            y = pow(c[0], -1, m)
            data[s].append(
                field + [(x * y) % m for x in c] + [z[0] * pow(y, -2, m) % m]
            )
        log("embedded", t)

    def frac(x):
        y = pa.bestappr(pa.Mod(int(x), int(m)))
        if y.type() == "t_VEC":
            raise ValueError
        return str(fmpq(int(y.numerator()), int(y.denominator())))

    res = {}
    for s, mat in data.items():
        C = solve(mat, 2, m)
        result = [list(map(frac, col)) for col in zip(*C)]
        res[str(s)] = shorten(dict(coeff=result[:8], beta=result[8]))
    with open("bar2_replay16.json", "w") as file:
        json.dump(res, file, indent=1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(16384)
