from check_new64 import *


def verify(h):
    t = 100000 + h
    p = int(read(f"likely16_{h}")["p"], 16)
    check(16, [t])
    Y = load(read(f"octic_plane_16_{t}"))
    nf, A, U, B = field(16)
    D = Z([(Y * g * Y.transpose()).entries() for g in source(16)])
    _, G = dual(R(Z(D.rref()[0].tolist()[:8])))
    assert G.rank() == 8 and Z(G.tolist() + D.tolist()).rank() == 8
    mats = [Z(24, 24, r) for r in G.tolist()]
    dets = [abs(int(m.det())) for m in mats]
    a = gcd(*dets)
    assert p.bit_length() == 5528
    target = 2**40 * 3**17 * 5**6 * 7**3 * 139**3
    assert a == target * p * p
    print("determinant after extension", target, flush=True)
    y = R(Y)
    inv = y.transpose() * (y * y.transpose()).inv()
    V = [eye(48)]
    for j in range(7):
        V.append(V[-1] * A)
    T = B * R([v.entries() for v in V])
    cs = []
    for r in T.tolist():
        M = y * R(48, 48, r).transpose()
        C = M * inv
        assert C.numer_denom()[1] == 1 and C * y == M
        cs.append(C.numer_denom()[0])
    X = load(read(f"line16_{h}"))
    assert X.nrows() == 1 and X.ncols() == 24
    j = next(k for k in range(24) if gcd(int(X[0, k]), p) == 1)
    for c in cs:
        u = X * c
        b = int(u[0, j]) * pow(int(X[0, j]), -1, p) % p
        assert all(x % p == 0 for x in (u - b * X).entries())
    for g in mats:
        assert g == g.transpose()
        assert all(x % p == 0 for x in (X * g).entries())
        assert (X * g * X.transpose())[0, 0] % (p * p) == 0
        assert all(c * g == g * c.transpose() for c in cs)
    print("integral stable extension verified", flush=True)
    for last in (True, False):
        local(16, Y, nf, A, U, B, last)
    print("octic conic soluble by Hasse-Minkowski", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    verify(765)
