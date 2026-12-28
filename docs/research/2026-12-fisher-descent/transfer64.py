"""Replay the two rational transfers using the selected sparse reflections."""

from section64 import Z, I, R, read, save, eye, rows, sys, prod, Pari, hnf
from block_reduce11 import mod, load
from short11 import dual
from plane_audit64 import source, matrix as mat, gp
from math import isqrt, gcd
from itertools import combinations
from random import Random
from time import monotonic


def dim(W):
    if W.type() == "t_MAT":
        return W.ncols()
    if W.type() == "t_COL":
        return 1
    return 0


def solve(V):
    w = mat(V).qfsolve()
    if dim(w) == 0:
        return None
    W = Z(gp.Mat(w).python()).transpose()
    assert W * V * W.transpose() == Z(W.nrows(), W.nrows())
    return W.lll()


def ker(A):
    H, N = A.hnf(transform=True)
    return Z(N.tolist()[A.rank() :]).lll()


def orth(V, W):
    # Saturate first. Extend to a unimodular matrix.
    K = ker(W.transpose())
    H, N = K.transpose().hnf(transform=True)
    X = Z(N.tolist()[: K.nrows()]).lll()
    Y = Z(N.tolist()[K.nrows() :]).lll()
    assert Y.rank() == W.rank() and Y * V * Y.transpose() == Z(W.nrows(), W.nrows())
    K = ker(X * V * Y.transpose())
    return K * X, Y


def big(V):
    W = solve(V)
    if not W:
        return None
    n = V.nrows()
    while 2 * W.nrows() < n:
        X, Y = orth(V, W)
        F = X * V * X.transpose()
        F = F / gcd(*map(int, F.entries()))
        print("part", W.nrows(), F.nrows(), int(F.det()).bit_length(), flush=True)
        Z0 = solve(F)
        if Z0 is None:
            break
        W = Z(Y.tolist() + (Z0 * X).tolist()).lll()
    W = ker(ker(W.transpose()).transpose())
    assert W * V * W.transpose() == Z(W.nrows(), W.nrows())
    return W


def prim(X):
    return X / gcd(*map(int, X.entries()))


def bits(X):
    return max(x.bit_length() for x in X.entries())


def integral(X):
    a, q = X.numer_denom()
    assert q == 1
    return a


def three(M):
    return Z(
        [[0] * (16 * i) + r + [0] * (32 - 16 * i) for i in range(3) for r in M.tolist()]
    )


def lattice(X):
    H = hnf(X)
    assert H.nrows() == 48 and H.ncols() == 48 and H.det()
    return H


def input64(i):
    C = [Z(16, 16, r) for r in load(read(f"section_actions{i}")["values"]).tolist()]
    G = source(i)
    J = Z([c.transpose().tolist()[0] for c in C]).transpose()
    U, q = R(J).inv().numer_denom()
    B = U.transpose()
    B = B / gcd(*map(int, B.entries()))
    L = R(B).inv()
    M = [integral(L * R(c.transpose()) * R(B)) for c in C]
    assert M[0] == eye(16) and Z([a.tolist()[0] for a in M]) == eye(16)
    return B, M, G


def wedge(i):
    t = monotonic()
    B, M, G = input64(i)
    print(
        "value", bits(B), B.det().bit_length(), "table", max(map(bits, M)), flush=True
    )

    def mult(r):
        return sum((v * m for m, v in zip(M, r, strict=True)), Z(16, 16))

    H = [
        [(Z([[g[j, k] for g in G]]) * B).entries() for k in range(3)] for j in range(48)
    ]
    T = [[mult(x) for x in r] for r in H]
    A, B0, C = T[0]
    _, D, E = T[1]
    _, _, F = T[2]
    det = A * (D * F - E * E) + B0 * (E * C - B0 * F) + C * (B0 * E - C * D)
    assert det.det()
    print("det", bits(det), det.det().bit_length(), monotonic() - t, flush=True)
    P = []
    for a, b in combinations(range(48), 2):
        row = []
        for j, k in [(1, 2), (2, 0), (0, 1)]:
            row += (Z([H[a][j]]) * T[b][k] - Z([H[a][k]]) * T[b][j]).entries()
        P.append(row)
    print("pre", bits(Z(P)), monotonic() - t, flush=True)
    V = lattice(Z(P))
    print("wedge", bits(V), monotonic() - t, flush=True)
    J = hnf(Z([r for v in B.tolist() for r in mult(v).transpose().tolist()]))
    U, d = R(J).inv().transpose().numer_denom()
    print("inverse", bits(U), d.bit_length(), monotonic() - t, flush=True)
    W = lattice(Z([r for v in U.tolist() for r in (V * three(mult(v))).tolist()]))
    print("prelll", bits(W), monotonic() - t, flush=True)
    W = W.lll()
    print("postlll", bits(W), monotonic() - t, flush=True)
    L = [Z([r[16 * j : 16 * j + 16] for r in W.tolist()]) for j in range(3)]
    Y = [sum((x * m for x, m in zip(L, r)), Z(48, 16)) for r in T[:3]]

    Y0 = [
        sum((L[j] * mult(Y[j].tolist()[k]) for j in range(3)), Z(48, 16))
        for k in range(48)
    ]
    X = Z([r for x in Y0 for r in x.tolist()])
    S = integral(R(X) * R(det).inv() / (d * d))
    print("integral", bits(S), monotonic() - t, flush=True)
    A = [Z(48, 48, r) for r in S.transpose().tolist()]
    assert all(g == g.transpose() for g in A)
    save(f"wedge64_{i}", dict(W=rows(W), d=str(d), A=rows(S.transpose())))


def initial(i):
    s = read(f"wedge64_{i}")
    A = load(s["A"])
    _, M, _ = input64(i)
    P = load(read(f"pari_order{i}")["Y"])
    V, n = R(P).inv().numer_denom()
    U = [sum((a * m for a, m in zip(r, M)), Z(16, 16)) for r in V.tolist()]
    print("deg", [u.minpoly().degree() for u in U], flush=True)
    y = next(u for u in U if u.minpoly().degree() == 8)
    W = [eye(16)]
    for _ in range(7):
        W.append(W[-1] * y)
    L = Z([m.tolist()[0] for m in W])
    assert L.rank() == 8
    h, p = L.transpose().hnf(transform=True)
    K = Z(p.tolist()[8:]).lll()
    assert K * L.transpose() == Z(8, 8)
    T, X = dual(R(K * A))
    C = (T * R(K)).numer_denom()[0]
    save(f"pure64_{i}", dict(C=rows(C), X=rows(X)))


def check(i):
    s = read(f"wedge64_{i}")
    W = load(s["W"])
    A = load(s["A"])
    d = read(f"section_actions{i}")
    T = [Z(48, 48, r) for r in load(d["variables"]).tolist()]
    S = Z([t.transpose().tolist()[j] for j in range(3) for t in T])
    assert S.det() and W.det()
    X = W * S
    F = []
    for k in range(4):
        for r in read(f"ternary_{i}_{k}"):
            assert len(r) == 1176
            g = Z(48, 48)
            it = iter(r)
            for j in range(48):
                for l in range(j, 48):
                    g[j, l] = g[l, j] = next(it)
            F.append(g)
    D = Z([(X * g * X.transpose()).entries() for g in F])
    assert len(F) == 16
    H = Z([r[:16] for r in A.tolist()])
    assert H.det()
    Q = integral(R(Z([r[:16] for r in D.tolist()])) * R(H).inv())
    assert Q.det() and Q * A == D
    print("pullback verified", bits(X), bits(Q), flush=True)
    P = load(read(f"pure64_{i}")["C"])
    G = load(read(f"pure64_{i}")["X"])
    c = (P * A)[0, 0]
    e = G[0, 0]
    assert c and e and P.rank() == 8 and (P * A) * e == G * c
    save(f"wedge_map_{i}", dict(X=rows(X), Q=rows(Q)))


def prep(i, j):
    s = read(f"pure64_{i}")
    A = Z(48, 48, load(s["X"]).tolist()[j])
    c = Z([load(s["C"]).tolist()[j]]).transpose()
    _, M, _ = input64(i)
    P = load(read(f"pari_order{i}")["Y"])
    V, n = R(P).inv().numer_denom()
    u = sum((m * t for m, t in zip(M, V.tolist()[1])), Z(16, 16))
    assert u.minpoly().degree() == 2
    B = prim(
        Z(48, 48, ((u * c).transpose() * load(read(f"wedge64_{i}")["A"])).entries())
    )
    return A, B


def radical(A, p):
    mat0 = gp.Mod(1, int(p)) * mat(A)
    H = gp.matker(mat0).lift()
    return Z(H.python()).transpose() if H.ncols() else Z(0, A.ncols())


def isotropic(A, p):
    n = A.nrows()
    for j in range(n):
        if not A[j, j] % p:
            return Z([eye(n).tolist()[j]])
    if p == 2:
        return Z([[1, 1] + [0] * (n - 2)]) if n >= 2 else None
    if n < 2:
        return
    a, b, c = A[0, 0], A[0, 1], A[1, 1]

    def root(x):
        x = int(x % p)
        if gp.kronecker(x, int(p)) < 0:
            return
        return I(int(gp.sqrt(gp.Mod(x, int(p))).lift()))

    for t in range(1 if n < 3 else 500):
        h = b + (t * A[0, 2] if t else 0)
        q = c + (2 * t * A[1, 2] + t * t * A[2, 2] if t else 0)
        r = root(h * h - a * q)
        if r is not None:
            x = ((r - h) * pow(a, -1, p)) % p
            return Z([[x, 1] + ([t] + [0] * (n - 3) if n > 2 else [])])
    if n >= 3:
        for j, k in combinations(range(n), 2):
            r = root(A[j, k] ** 2 - A[j, j] * A[k, k])
            if r is not None:
                w = Z(1, n)
                w[0, j] = ((r - A[j, k]) * pow(A[j, j], -1, p)) % p
                w[0, k] = 1
                return w
        raise ValueError("try different 3-space")


def sub(A, p):
    U = radical(A, p)
    H = mod((U * A * U.transpose()) / p, p)
    C = eye(U.nrows())
    V = []
    while C.nrows():
        G = mod(C * H * C.transpose(), p)
        x = isotropic(G, p)
        if x is None:
            break
        v = mod(x * C, p)
        assert not (v * H * v.transpose())[0, 0] % p
        V += v.tolist()
        r = next(k for k, h in enumerate(x.entries()) if h)
        L = radical(Z((x * G).tolist() + [eye(C.nrows()).tolist()[r]]), p)
        if not L.nrows():
            break
        C = mod(L * C, p)
    assert V
    X = mod(Z(V) * U, p)
    assert not any(mod(X * A * X.transpose(), p * p).entries())
    return X


def enlarge(A, ps):
    n = A.nrows()
    initial = A
    B = eye(n)
    q = I(1)
    det = abs(A.det())
    t = monotonic()
    for p in ps:
        p = I(p)
        while det % p == 0:
            X = sub(A, p)
            U = hnf(Z(X.tolist() + (eye(n) * p).tolist()))
            assert abs(U.det()) == p ** (n - X.nrows())
            det //= p ** (2 * X.nrows())
            q *= p
            B = U * B
            g = gcd(int(q), *map(int, B.entries()))
            q //= g
            B = B / g
            B = B.lll()
            A = (B * initial * B.transpose()) / (q * q)
            assert abs(A.det()) == det
            print(
                "advance",
                p.bit_length(),
                X.nrows(),
                det.bit_length(),
                bits(B),
                bits(A),
                monotonic() - t,
                flush=True,
            )
    assert det == 1 and B * initial * B.transpose() == A * (q * q)
    return A, B, q


def over(i, j):
    A, V = prep(i, j)
    D = isqrt(int(A.det()))
    ps = []
    for p in [2, 3, 5, 7, 19, 59, 73, 89, 139, 251, 401, 451947809, 1146714946224949]:
        if D % p == 0:
            ps.append(p)
        while D % p == 0:
            D //= p
    assert int(I(D).root(3)) ** 3 == D
    for p, e in gp.factor(int(I(D).root(3))).python():
        assert gp.isprime(p)
        ps.append(p)
    U, B, q = enlarge(A, sorted(ps, reverse=True))
    save(f"over64_{i}_{j}", dict(U=rows(U), B=rows(B), q=str(q)))


def major(A):
    n = A.nrows()
    k = bits(A.inv().numer_denom()[0]) + 32
    b = 2 * (bits(A) + k) + 48
    gp.set_real_precision_bits(b)
    D, V = gp.qfjacobi(mat(A), precision=b)
    M = V * gp.matdiagonal([abs(x) for x in D]) * V.mattranspose()
    H = Z(gp.round(M * 2**k).python())
    assert H == H.transpose()
    L = Z(gp.qflllgram(mat(H), 1).python()).transpose()
    assert abs(L.det()) == 1
    return L


def reduced(i, j):
    t = monotonic()
    A, B = prep(i, j)
    s = read(f"over64_{i}_{j}")
    G, U = map(load, (s["U"], s["B"]))
    assert U * A * U.transpose() == G * I(s["q"]) ** 2
    L = major(G)
    F = L * G * L.transpose()
    print("majorant", bits(G), bits(F), bits(L), monotonic() - t, flush=True)
    Y = big(F)
    assert Y.nrows() == 24
    print("space", bits(Y), monotonic() - t, flush=True)
    X = (Y * L * U).lll()
    assert X.rank() == 24 and not any((X * A * X.transpose()).entries())
    save(f"majorhalf64_{i}_{j}", rows(X))
    print("X", bits(X), monotonic() - t, flush=True)
    Q = prim(X * B * X.transpose())
    d = int(Q.det())
    print("second", bits(Q), d.bit_length(), gp.qfsign(mat(Q)), flush=True)


def vary(i, j, N):
    A, B = prep(i, j)
    X = load(read(f"majorhalf64_{i}_{j}"))
    d = read(f"over64_{i}_{j}")
    G, U = map(load, [d["U"], d["B"]])
    L = major(G)
    F = L * G * L.transpose()
    assert abs(F.det()) == 1
    H = L * U
    Y = integral(R(X) * R(H).inv()).lll()
    assert Y.rank() == 24 and Y * F * Y.transpose() == Z(24, 24)
    D = prim(H * B * H.transpose())
    rng = Random(5128)
    t = monotonic()
    print("data", bits(Y), bits(D), bits(F), flush=True)

    def reflect(Y):
        while True:
            r = [0] * 48
            for l in rng.sample(range(48), rng.randrange(1, 9)):
                r[l] = rng.choice([1, -1])
            v = Z([r])
            h = (v * F * v.transpose())[0, 0]
            if abs(h) in (1, 2):
                return Y - ((Y * F * v.transpose()) * v) * (2 // h)

    for a in range(N):
        W = Y
        for _ in range(2 + 2 * rng.randrange(2)):
            W = reflect(W)
        Q = prim(W * D * W.transpose())
        z = int(Q.det())
        if z <= 0:
            continue
        p = isqrt(z)
        if p * p != z:
            continue
        S = [
            2,
            3,
            5,
            7,
            19,
            59,
            73,
            89,
            139,
            251,
            401,
            451947809,
            1146714946224949,
            13,
            647,
            1867,
            11,
            17,
            23,
            29,
            31,
            37,
            41,
            43,
            47,
            53,
            61,
            67,
            71,
            79,
            83,
            97,
            101,
        ]
        for l in S:
            while p % l == 0:
                p //= l
        if a % 250 == 0:
            print("at", a, p.bit_length(), monotonic() - t, flush=True)
        if not gp.ispseudoprime(p):
            continue
        if a != {12: 97, 16: 18}[i]:
            continue
        print("selected reflection", a, p.bit_length(), flush=True)
        X = W * H
        assert X.rank() == 24 and X * A * X.transpose() == Z(24, 24)
        assert Q == prim(X * B * X.transpose())
        save(f"neighbor64_{i}_{j}_{a}", dict(X=rows(X), Q=rows(Q), p=str(p)))
        return
    raise ValueError("changed reflection basis")


def lift(i, j, k):
    s = read(f"neighbor64_{i}_{j}_{k}")
    X, Q = map(load, [s["X"], s["Q"]])
    A, B = prep(i, j)
    assert (
        X.rank() == 24
        and X * A * X.transpose() == Z(24, 24)
        and Q == prim(X * B * X.transpose())
    )
    ps = [
        2,
        3,
        5,
        7,
        19,
        59,
        73,
        89,
        139,
        251,
        401,
        451947809,
        1146714946224949,
        13,
        647,
        1867,
        11,
        17,
        23,
        29,
        31,
        37,
        41,
        43,
        47,
        53,
        61,
        67,
        71,
        79,
        83,
        97,
        101,
        int(s["p"]),
    ]
    assert gp.isprime(ps[-1])
    G, U, q = enlarge(Q, sorted(ps, reverse=True))
    L = major(G)
    F = L * G * L.transpose()
    print("reduced", bits(F), flush=True)
    Y = big(F)
    assert Y.nrows() == 12
    save(f"route64_{i}_{j}_{k}", dict(Y=rows(Y), F=rows(F), W=rows(L * U * X)))
    R0 = Y * L * U * X
    assert (
        R0.rank() == 12
        and not any((R0 * A * R0.transpose()).entries())
        and not any((R0 * B * R0.transpose()).entries())
    )
    print("lift", bits(R0), flush=True)
    save(f"lift64_{i}_{j}_{k}", rows(R0))
    V = R(R0 * B) * R(A).inv()
    T = R(R0).tolist() + V.tolist()
    assert R(T).rank() == 24
    _, H = dual(R(T))
    print("saturated", bits(H), flush=True)
    assert (
        H.rank() == 24
        and not any((H * A * H.transpose()).entries())
        and not any((H * B * H.transpose()).entries())
    )
    save(f"k2plane64_{i}_{j}_{k}", rows(H))


def study(i, j, k):
    H = load(read(f"k2plane64_{i}_{j}_{k}"))
    c = Z([load(read(f"pure64_{i}")["C"]).tolist()[j]]).transpose()
    _, M, _ = input64(i)
    P = load(read(f"pari_order{i}")["Y"])
    V, n = R(P).inv().numer_denom()
    U = [sum((m * t for m, t in zip(M, r)), Z(16, 16)) for r in V.tolist()]
    a, b = U[1:3]
    assert a.minpoly().degree() == 2 and b.minpoly().degree() == 4
    u = Z([m.tolist()[0] for m in (eye(16), a, b, a * b)])
    assert u.rank() == 4 and Z(u.tolist() + [(b * b).tolist()[0]]).rank() == 4
    A = load(read(f"wedge64_{i}")["A"])
    L = Z([(m * c).entries() for m in (eye(16), a, b, a * b)])
    assert L.rank() == 4
    G = [Z(48, 48, r) for r in (L * A).tolist()]
    D = Z([(H * g * H.transpose()).entries() for g in G])
    assert D.rank() == 2 and not any(D.tolist()[0] + D.tolist()[1])
    T, X = dual(R(Z(D.tolist()[2:])))
    save(f"quart64_{i}_{j}_{k}", dict(X=rows(X), L=rows(L)))


def choose(i, j, k, n):
    s = read(f"route64_{i}_{j}_{k}")
    Y, F, W = map(load, [s["Y"], s["F"], s["W"]])
    A, B = prep(i, j)
    P = R(W * B) * R(A).inv()
    M, d = P.numer_denom()
    rng = Random(7210)
    print("base", bits(M), d.bit_length(), bits(W), flush=True)
    for t in range(n):
        V = Y
        for _ in range(1 + 2 * (t % 3)):
            while True:
                r = [0] * 24
                for l in rng.sample(range(24), rng.randrange(1, 10)):
                    r[l] = rng.choice([-1, 1])
                u = Z([r])
                h = (u * F * u.transpose())[0, 0]
                if abs(h) in (1, 2):
                    break
            V = V - ((V * F * u.transpose()) * u) * (2 // h)
        H = Z((V * W).tolist() + (V * M).tolist())

        if t not in targets[i]:
            continue
        _, S = dual(R(H))
        assert (
            S.rank() == 24
            and not any((S * A * S.transpose()).entries())
            and not any((S * B * S.transpose()).entries())
        )
        save(f"replay64_{i}_{j}_{k}_{t}", dict(S=rows(S)))


def pack(i, j, k, t):
    d = read(f"replay64_{i}_{j}_{k}_{t}")
    H = load(d["S"])
    X, Q = map(load, [read(f"wedge_map_{i}")[l] for l in ("X", "Q")])
    L = load(read(f"quart64_{i}_{j}_{k}")["L"])
    _, Y = dual(R(H * X))
    c = (R(L) * R(Q).inv()).numer_denom()[0]
    C = Z([prim(Z([r])).entries() for r in c.tolist()])
    G = source(i)
    D = Z([(Y * g * Y.transpose()).entries() for g in G])
    assert D.rank() == 14 and not any((Z(C.tolist()[:2]) * D).entries())
    _, V = dual(R(Z((C * D).tolist()[2:])))
    print("final", bits(Y), bits(C), bits(V), flush=True)
    save(f"plane64_{i}_{t}", dict(Y=rows(Y), C=rows(C), V=rows(V)))


targets = {12: [128], 16: [134]}
if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    i = int(sys.argv[1])
    j = 5
    k = {12: 97, 16: 18}[i]
    stages = [
        lambda: wedge(i),
        lambda: initial(i),
        lambda: check(i),
        lambda: over(i, j),
        lambda: reduced(i, j),
        lambda: vary(i, j, k + 1),
        lambda: lift(i, j, k),
        lambda: study(i, j, k),
        lambda: choose(i, j, k, max(targets[i]) + 1),
        lambda: [pack(i, j, k, t) for t in targets[i]],
    ]
    stages[int(sys.argv[2])]()
