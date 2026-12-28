from checkl8 import *


def audit():
    nf, A, U, B = field(16)
    Y = load(read("octic_plane_16_32"))
    H = Z(Y.tolist()[-3:])
    V = []
    M = H
    for j in range(8):
        V += M.tolist()
        M = M * A.transpose()
    assert Z(V).rank() == 24
    E = Z(
        [
            [
                (H * g * H.transpose())[j, k]
                for j, k in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
            ]
            for g in source(16)
        ]
    )
    R0 = Z([(u * Z(16, 1, E.transpose().tolist()[-1])).entries() for u in U])
    M = B * R(R0)
    Z0, q = (R(E.transpose()) * M.transpose() * (M * M.transpose()).inv()).numer_denom()
    assert R(Z0) * M == q * R(E.transpose())
    a, b, c, d, e, f = [gp.Col(list(map(int, r))) for r in Z0.tolist()]

    def mul(x, y):
        return gp.nfeltmul(nf, x, y)

    u = mul(a, d) - mul(b, b)
    det = mul(u, f) - mul(d, mul(c, c)) - mul(a, mul(e, e)) + 2 * mul(b, mul(c, e))
    X, Y = -u, -mul(mul(a, u), det)
    for p in (3, 5, 7, 139):
        row = []
        for P in gp.idealprimedec(nf, p):
            v = lambda z: int(gp.nfeltval(nf, z, P))
            Q = p ** int(P[3])
            pi = P[1]
            assert v(pi) == 1

            def data(x):
                k = v(x)
                y = gp.nfeltdiv(nf, x, gp.nfeltpow(nf, pi, k))
                assert v(y) == 0
                t = gp.nfmodpr(nf, y, P) ** ((Q - 1) // 2)
                assert t == 1 or t == -1
                return k, 1 if t == 1 else -1

            j, r = data(X)
            k, s = data(Y)
            h = (-1) ** (j * k * ((Q - 1) // 2)) * r**k * s**j
            row.append(h)
            if h == -1:
                print(p, "bad", int(P[2]), int(P[3]), j, r, k, s, flush=True)
        print(p, row, flush=True)
        assert (
            row
            == {
                3: [1, 1, 1, 1, 1, -1],
                5: [1, 1, -1, 1],
                7: [-1, 1, 1, 1],
                139: [1, 1, -1, 1, 1, 1],
            }[p]
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    audit()
