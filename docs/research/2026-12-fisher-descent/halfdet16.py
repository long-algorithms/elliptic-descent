from sample16 import *
from itertools import product


def build():
    nf, *_ = field(16)
    G, S, F, W = get(6)

    def det(c):
        H = section(S, F, W, *c)
        return values(nf, G, H)[2]

    mul = lambda x, y: gp.nfeltmul(nf, x, y)
    r = det((1, 0, 0, 0))
    q0 = 8 * mul(r, r)

    def pieces(v):
        a, b, c, d = [det((1, *(x * y for y in v))) for x in (1, -1, 2, -2)]
        r1 = (8 * (a - b) - (c - d)) / 12
        r2 = (16 * (a + b - 2 * r) - (c + d - 2 * r)) / 24
        l = 4 * mul(r, r1)
        t = 4 * mul(r, r2) - mul(r1, r1)
        assert mul(r, mul(q0 + l + t, q0 + l + t)) == mul(a, mul(q0, q0))
        return l, t

    h = eye(3).tolist()
    l, t = zip(*(pieces(v) for v in h))
    cross = [
        pieces([a + b for a, b in zip(h[j], h[k])])[1] - t[j] - t[k]
        for j, k in combinations(range(3), 2)
    ]
    coeff = [q0, *l, *t, *cross]
    print("coeff", flush=True)
    I0 = gp.idealhnf(nf, 0)
    for z in coeff:
        if any(z):
            I0 = gp.idealadd(nf, I0, z)
    I1 = gp.idealinv(nf, I0)
    dd = gp.denominator(I1)
    J1 = Z((dd * I1).python()).transpose().lll()
    scale = gp.Col(list(map(int, J1.tolist()[0]))) / dd
    vals = [gp.nfeltmul(nf, scale, z) for z in coeff]
    assert all(gp.denominator(z) == 1 for z in vals)
    E1 = Z([list(map(int, gp.nfalgtobasis(nf, z))) for z in vals])
    g = int(gp.idealnorm(nf, gp.idealmul(nf, I0, scale)))
    print("small", bits(E1), g, flush=True)
    save("halfdet16", dict(E=rows(E1), g=str(g)))

    def poly(a):
        w, x, y, z = a
        return mat(
            (
                Z(
                    [
                        [
                            w * w,
                            w * x,
                            w * y,
                            w * z,
                            x * x,
                            y * y,
                            z * z,
                            x * y,
                            x * z,
                            y * z,
                        ]
                    ]
                )
                * E1
            ).transpose()
        )[0]

    for a in [(1, 0, 0, 0), (-89, 42, 93, 50), (12, -19, 10, 17)]:
        b = poly(a)
        assert mul(det(a), mul(vals[0], vals[0])) == mul(mul(b, b), r) * a[0] ** 2
        n = abs(int(gp.nfeltnorm(nf, b))) // g
        print(
            a,
            n.bit_length(),
            [
                (p if p < 100000 else p.bit_length(), e)
                for p, e in gp.factor(n, 10000).python()
            ],
            flush=True,
        )


if __name__ == "__main__":
    build()
