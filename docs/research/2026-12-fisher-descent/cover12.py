from transfer64 import *
from sympy.ntheory import sqrt_mod
from collections import Counter

d = 828680528299


def getforms():
    v = load(read("pencil12forms"))
    G, H = [tuple(Z(6, 6, r[j : j + 36]) for j in [0, 36, 72]) for r in v.tolist()]
    return G, H


def coeff(r):
    a, b, c = r
    return a, (b - c) / 2, (b + c) / 2 - a


def chart(r, inf):
    if not inf:
        return r
    s = [Z(6, 6) for _ in range(3)]
    for i in range(6):
        for j in range(6):
            k = (i < 2) + (j < 2)
            for h in range(3):
                if h > k:
                    assert not r[h][i, j]
                else:
                    s[k - h][i, j] = r[h][i, j]
    return s


def symbol(x, y, p):
    a, u = x
    b, v = y
    return (-1) ** (a * b * ((p - 1) // 2)) * u**b * v**a


def check(p, second):
    mod = p**40
    z = next(
        int(u) for u in sqrt_mod(d, mod, all_roots=True) if u % p == {7: 6, 73: 49}[p]
    )
    assert z % p == {7: 6, 73: 49}[p] and (z * z - d) % mod == 0
    G, H = getforms()
    Q = tuple(x * z + y for x, y in zip(coeff(G), coeff(H)))
    rng = Random(104 if second else 48)

    def red(A):
        return Z(6, 6, [x % mod for x in A.entries()])

    hist = Counter()

    def ball(r, a, m):
        U = red(r[0] + a * r[1] + a * a * r[2])
        V = red(m * (r[1] + 2 * a * r[2]))
        W = red(m * m * r[2])
        mats = [red(U + i * V + i * i * W) for i in range(5)]
        for it in range(20):
            P = (
                eye(6)
                if it == 0 and not second
                else Z(6, 6, [rng.randrange(p) for _ in range(36)])
            )
            if not P.det() % p:
                continue
            M = [(P * A * P.transpose()).tolist() for A in mats]
            data = [(0, 1)]
            for k in range(1, 7):
                vals = [int(Z([r0[:k] for r0 in A[:k]]).det()) % mod for A in M]
                if not vals[0]:
                    break
                n = 0
                u = vals[0]
                while u % p == 0:
                    n += 1
                    u //= p
                if any((x - vals[0]) % p ** (n + 1) for x in vals):
                    break
                data.append((n, 1 if pow(u, (p - 1) // 2, p) == 1 else -1))
            if len(data) == 7:
                v = [(a1 + a2, u1 * u2) for (a1, u1), (a2, u2) in zip(data, data[1:])]
                n, w = data[-1]
                hasse = prod(symbol(x, y, p) for x, y in combinations(v, 2))
                if second:
                    a0 = M[0]
                    mm = [1] + [
                        int(Z([u[:k] for u in a0[:k]]).det()) for k in range(1, 7)
                    ]
                    diag = [a * b for a, b in zip(mm, mm[1:])]
                    assert (
                        prod(int(gp.hilbert(x, y, p)) for x, y in combinations(diag, 2))
                        == hasse
                    )
                hist[(m, n, w * (-1) ** ((p - 1) // 2), hasse)] += 1
                return
        raise AssertionError(("uncovered residue", p, a))

    for a in range(p):
        ball(Q, a, p)
    ball(chart(Q, True), 0, p)
    assert hist == (
        {(7, 4, 1, -1): 7, (7, 6, 1, -1): 1} if p == 7 else {(73, 6, 1, -1): 74}
    )
    print(p, z % p, second, hist, flush=True)


def verify():
    L = load(read("pencil12map"))
    assert L.nrows() == 8 and L.ncols() == 48
    P = load(read("quartic_plane_12")["C"])
    doc = read("section_actions12")
    V = R(load(read("pari_order12")["Y"])).inv().numer_denom()[0]
    A = Z(48, 48, (V * load(doc["variables"])).tolist()[1])
    U = [Z(16, 16, r) for r in (V * load(doc["values"])).tolist()]
    assert A * A == 4 * d * eye(48) and U[1] * U[1] == 4 * d * eye(16)
    assert Z(L.tolist() + (L * A.transpose()).tolist()).rank() == 16
    z = next(h for h in U if h.minpoly().degree() == 8)
    C = Z(P.tolist() + (P * z).tolist())
    assert C.rank() == 8 and Z(C.tolist() + (C * U[1]).tolist()).rank() == 8
    D = Z([(L * g * L.transpose()).entries() for g in source(12)])

    def sample(M):
        out = []
        for t in [0, 1, -1]:
            u = Z(eye(8).tolist()[:6])
            u[0, 6] = u[1, 7] = t
            out.append(
                Z([(u * Z(8, 8, r) * u.transpose()).entries() for r in M.tolist()])
            )
        return Z([sum(r, []) for r in zip(*(a.tolist() for a in out))])

    v = load(read("pencil12forms"))
    S = sample(C * D)
    W = R(S * v.transpose()) * R(v * v.transpose()).inv()
    assert R(S) == W * R(v) and W.rank() == 2
    assert R(sample(C * U[1] * D)) == W * R([[0, 2], [2 * d, 0]]) * R(v)
    for r in getforms():
        assert all(x == x.transpose() for x in r)
        chart(coeff(r), True)
    print("original forms and quadratic action verified", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    verify()
    for p in (7, 73):
        check(p, False)
        check(p, True)
