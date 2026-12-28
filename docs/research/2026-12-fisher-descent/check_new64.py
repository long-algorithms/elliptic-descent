"""Check two saturated octic maps, local symbols and a finite support bound."""

from checkl8 import *
from audit_octic64 import check


def support(Y, A, B):
    D = Z([(Y * g * Y.transpose()).entries() for g in source(16)])
    _, G = dual(R(Z(D.rref()[0].tolist()[:8])))
    assert G.rank() == 8 and Z(G.tolist() + D.tolist()).rank() == 8
    dets = [abs(int(Z(24, 24, r).det())) for r in G.tolist()]
    h = gcd(*dets)
    c = 2**34 * 3**17 * 5**6 * 7**3 * 139**3
    n = isqrt(h // c)
    assert n.bit_length() == 4883 and c * n * n == h and gcd(n, c) == 1
    assert not gp.ispseudoprime(n)
    V = [eye(48)]
    for j in range(7):
        V.append(V[-1] * A)
    # Explicitly check the full octic integer ring acts on this lattice.
    T = B * R([v.entries() for v in V])
    y = R(Y)
    inv = y.transpose() * (y * y.transpose()).inv()
    for r in T.tolist():
        M = y * R(48, 48, r).transpose()
        C = M * inv
        assert C.numer_denom()[1] == 1 and C * y == M
    print("support", h.bit_length(), n.bit_length(), flush=True)
    save("residual16", hex(n))


def local(i, Y, nf, A, U, B, last):
    H = Z(Y.tolist()[-3:] if last else Y.tolist()[:3])
    J = []
    Z0 = H
    for k in range(8):
        J += Z0.tolist()
        Z0 = Z0 * A.transpose()
    assert Z(J).rank() == 24
    E = Z([(H * g * H.transpose()).entries() for g in source(i)])
    r = Z([E.transpose().tolist()[8 if last else 0]])
    V = B * R([(r * u.transpose()).entries() for u in U])
    D, q = (R(E.transpose()) * V.transpose() * (V * V.transpose()).inv()).numer_denom()
    assert R(D) * V == q * R(E.transpose())
    a, b, c, _, d, e, _, _, f = list(mat(D.transpose()))
    mul = lambda x, y: gp.nfeltmul(nf, x, y)
    u = mul(a, d) - mul(b, b)
    w = mul(a, e) - mul(b, c)
    y = mul(u, mul(a, f) - mul(c, c)) - mul(w, w)
    x, y = -u, -mul(u, y)
    assert any(x) and any(y)
    real = list(zip(list(gp.nfeltsign(nf, x)), list(gp.nfeltsign(nf, y))))
    assert sum(r == s == -1 for r, s in real) == int(i == 12)
    print("real", i, real, flush=True)
    for p in ([67, 73] if i == 12 else [3, 5, 7, 59, 139, 2]):
        signs = []
        for P in gp.idealprimedec(nf, p):
            val = lambda z: int(gp.nfeltval(nf, z, P))

            def trim(a):
                k = val(a)
                m = p ** (k // int(P[2]) + 1 + 2 * (p == 2))
                v = gp.Col([int(z) % m for z in a])
                assert val(v) == k
                return v

            if last and p == 2:
                from scan16 import Dyad

                h = Dyad(nf, P).test(x, y)
            elif last:

                def unit(a):
                    k = val(a)
                    assert val(P[1]) == 1
                    t = gp.nfeltdiv(nf, a, gp.nfeltpow(nf, P[1], k))
                    r = gp.nfmodpr(nf, t, P) ** ((p ** int(P[3]) - 1) // 2)
                    assert r == 1 or r == -1
                    return k, 1 if r == 1 else -1

                j, r = unit(x)
                k, s = unit(y)
                h = (-1) ** (j * k * ((p ** int(P[3]) - 1) // 2)) * r**k * s**j
            else:
                h = int(gp.nfhilbert(nf, trim(x), trim(y), P))
            signs.append(h)
        print("local", i, last, p, signs, flush=True)
        assert signs.count(-1) == {67: 1, 73: 2}.get(p, 0)


def run(i):
    t = {12: 425, 16: 59490}[i]
    check(i, [t])
    Y = load(read(f"octic_plane_{i}_{t}"))
    nf, A, U, B = field(i)
    if i == 16:
        support(Y, A, B)
    for last in (True, False):
        local(i, Y, nf, A, U, B, last)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run(int(sys.argv[1]))
