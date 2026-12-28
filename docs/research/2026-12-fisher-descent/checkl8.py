from transfer64 import *
from audit_octic64 import source
from flint import fmpq


def field(i):
    doc = read(f"section_actions{i}")
    V = R(load(read(f"pari_order{i}")["Y"])).inv().numer_denom()[0]
    C = [Z(16, 16, r) for r in (V * load(doc["values"])).tolist()]
    j = next(k for k, a in enumerate(C) if a.minpoly().degree() == 8)
    z = C[j]
    A = Z(48, 48, (V * load(doc["variables"])).tolist()[j])
    U = [eye(16)]
    for _ in range(7):
        U.append(U[-1] * z)
    M = load(doc["values"])
    T = R([g.entries() for g in U]) * R(M.transpose()) * R(M * M.transpose()).inv()
    assert T * R(M) == R([g.entries() for g in U])
    L, X = dual(T)
    h, d = L.numer_denom()
    H = Z([r[::-1] for r in Z([r[::-1] for r in h.tolist()]).hnf().tolist()[::-1]])
    O = R(H) / d
    assert (O * T).numer_denom()[1] == 1 and abs((O * L.inv()).det()) == 1
    assert O.tolist()[0] == [1] + [0] * 7
    f = gp.Polrev(list(map(int, z.minpoly().coeffs())))
    P = [gp(1)] + [gp.Polrev([gp(str(a)) for a in r]) for r in O.tolist()[1:]]
    nf = gp.nfinit([f, P])
    print("field", nf[1], nf[2], flush=True)
    B = R([[fmpq(str(a.polcoef(j))) for j in range(8)] for a in nf.nf_get_zk()])
    assert abs((B * O.inv()).det()) == 1 and (B * O.inv()).numer_denom()[1] == 1
    return nf, A, U, B


def run():
    nf, A, U, B = field(16)
    Y = load(read("octic_plane_16_32"))
    H = Z(Y.tolist()[:3])
    M = H
    J = []
    for j in range(8):
        J += M.tolist()
        M = M * A.transpose()
    assert Z(J).rank() == 24
    E = Z([(H * g * H.transpose()).entries() for g in source(16)])
    V = Z([(Z([E.transpose().tolist()[0]]) * u.transpose()).entries() for u in U])
    D = R(E.transpose()) * R(V.transpose()) * R(V * V.transpose()).inv()
    assert D * R(V) == R(E.transpose())
    S, d = (D * B.inv()).numer_denom()
    print("frame", bits(S), d.bit_length(), flush=True)
    save("octic_frame16", rows(S))
    a, b, c, _, d, e, _, _, f = [gp.Col(list(map(int, r))) for r in S.tolist()]

    def mul(x, y):
        return gp.nfeltmul(nf, x, y)

    u = mul(a, d) - mul(b, b)
    w = mul(u, mul(a, f) - mul(c, c)) - mul(
        mul(a, e) - mul(b, c), mul(a, e) - mul(b, c)
    )
    x, y = -u, -mul(u, w)
    print("real", gp.nfeltsign(nf, x), gp.nfeltsign(nf, y), flush=True)
    for p in [
        3,
        5,
        7,
        11,
        13,
        17,
        19,
        23,
        29,
        31,
        37,
        41,
        43,
        47,
        53,
        59,
        61,
        67,
        71,
        73,
        79,
        83,
        89,
        97,
        139,
        227,
        251,
        401,
        2069,
        5981,
        2,
    ]:
        vals = []
        for P in gp.idealprimedec(nf, p):

            def trim(a):
                e = int(P[2])
                k = int(gp.nfeltval(nf, a, P))
                m = p ** (k // e + 1 + 2 * (p == 2))
                v = gp.Col([int(z) % m for z in a])
                assert gp.nfeltval(nf, v, P) == k
                return v

            h = gp.nfhilbert(nf, trim(x), trim(y), P)
            vals.append(int(h))
        print(p, vals, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run()
