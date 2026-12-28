"""Change the integral ternary model at the single large auxiliary prime."""

from section64 import *
from block_reduce11 import mod, null, load
from stageddual11 import reduce_tri


def plane(i):
    k, K, p, v = loadsection(i)
    F, B = data(i)
    T = [Z(64, 64, list(map(I, r))) for r in read(f"module_actions{i}")["variables"]]
    G = [K * g * K.transpose() for g in F]
    D = prod(profile(G))
    assert D % p == 0 and D % (p * p) != 0
    w = null(G[0], p)
    assert w.nrows() == 1 and all(not any(mod(w * g, p).entries()) for g in G)
    z = mod(K.transpose() * w.transpose(), p)
    h = next(j for j, b in enumerate(z.entries()) if b)
    L = []
    for u, b in zip(T, B):
        t = (u * z)[h, 0] * pow(z[h, 0], -1, p) % p
        assert not any(mod(u * z - z * t, p).entries())
        L += (b.transpose() - eye(16) * t).tolist()
    a = null(Z(L), p)
    assert a.nrows() == 1
    a = mod(a * pow(a[0, 0], -1, p), p)
    C = Z(48, 48, mod(a * Z([g.entries() for g in G]), p).entries())
    assert null(C, p).nrows() == 46
    # Split the binary quotient into two lines.
    x, y, b = C[0, 0], C[0, 1], C[1, 1]
    delta = (y * y - x * b) % p
    assert x and delta
    gp = Pari()
    r = I(int(gp.sqrt(gp.Mod(int(delta), int(p))).lift()))
    assert r and r * r % p == delta
    f = mod((Z([C.tolist()[0]]) * (r - y) + Z([C.tolist()[1]]) * x), p)
    assert f[0, 47]
    A = eye(48)
    for j in range(47):
        A[j, 47] = (-f[0, j] * pow(f[0, 47], -1, p)) % p
    A[47, 47] = p
    assert not any(mod(A * C * A.transpose(), p).entries())
    print("split", p.bit_length(), flush=True)
    W = eye(16) * p
    for j in range(16):
        W[0, j] = a[0, j]
    W = reduce_tri(W)
    A = reduce_tri(A)
    assert abs(W.det()) == p**15 and abs(A.det()) == p
    H = Z([(A * g * A.transpose()).entries() for g in G])
    Y = W * H
    assert not any(mod(Y, p).entries())
    G = [Z(48, 48, r) for r in (Y / p).tolist()]
    Q, d = W.inv().numer_denom()
    assert p % d == 0
    Q = Q * (p // d)
    assert Q * W == eye(16) * p
    assert all(t[j, j] % 2 == 0 for t in G for j in range(48))
    E = prod(profile(G))
    print(
        "new",
        max(z.bit_length() for g in G for z in g.entries()),
        D.bit_length(),
        E.bit_length(),
        flush=True,
    )
    assert E * p == D
    save(f"shortsection{i}", dict(rows=rows(A * K), change=rows(Q), forms=rows(Y / p)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    plane(int(sys.argv[1]))
