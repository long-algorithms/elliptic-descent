from framefamily import *
from collections import Counter


def get(j):
    s = read(f"fam_16_32_-1_{j}")
    D, S, F = map(load, [s[k] for k in ("D", "S", "F")])
    h, m = (F * S.transpose()).hnf(transform=True)
    C = Z(m.tolist()[:3])
    C = R(C * F * S.transpose()).inv() * R(C)
    C = C - C * R(F) * C.transpose() * R(S) / 2
    W, q = C.numer_denom()
    assert W * F * S.transpose() == eye(3) * q and not any(
        (W * F * W.transpose()).entries()
    )
    return [Z(6, 6, r) for r in D.transpose().tolist()], S, F, W


def section(S, F, W, w, x, y, z):
    K = Z([[0, x, y], [-x, 0, z], [-y, -z, 0]])
    H = w * S + K * W
    assert H.rank() == 3 and not any((H * F * H.transpose()).entries())
    return H


def values(nf, G, H):
    A = Z([(H * g * H.transpose()).entries() for g in G])
    a, b, c, _, d, e, _, _, f = list(mat(A))
    mul = lambda x, y: gp.nfeltmul(nf, x, y)
    u = mul(a, d) - mul(b, b)
    det = mul(u, f) - mul(d, mul(c, c)) - mul(a, mul(e, e)) + 2 * mul(b, mul(c, e))
    return -u, -mul(mul(a, u), det), det


def test(nf, X, Y, P):
    def trim(a):
        p = int(P[0])
        k = int(gp.nfeltval(nf, a, P))
        m = p ** (k // int(P[2]) + 1 + 2 * (p == 2))
        v = gp.Col([int(z) % m for z in a])
        return v

    return int(gp.nfhilbert(nf, trim(X), trim(Y), P))
