from transfer64 import *


def third(i, t, n):
    s = read(f"success64_{i}_{t}_{n}")
    S, X = map(load, [s["S"], s["X"]])
    Q = Z(24, 24, X.tolist()[n])
    B = Z(24, 24, X.tolist()[1 - n])
    ps = list(map(int, s["ps"]))
    G, U, q = enlarge(Q, sorted(ps, reverse=True))
    L = major(G)
    F = L * G * L.transpose()
    assert abs(F.det()) == 1
    Y = big(F)
    assert Y.nrows() == 12
    W = L * U
    R0 = Y * W
    assert R0.rank() == 12 and not any((R0 * Q * R0.transpose()).entries())
    print("success", t, bits(R0), bits(F), flush=True)
    save(f"third64_{i}_{t}_{n}", dict(W=rows(W), Y=rows(Y), F=rows(F), q=str(q)))
    T = prim(R0 * B * R0.transpose())
    d = int(T.det())
    print(
        "next",
        bits(T),
        d.bit_length(),
        d > 0 and isqrt(d) ** 2 == d,
        gp.qfsign(mat(T)),
        flush=True,
    )


def fourth(i, t, n):
    s = read(f"success64_{i}_{t}_{n}")
    S, X = map(load, [s["S"], s["X"]])
    Q = Z(24, 24, X.tolist()[n])
    B = Z(24, 24, X.tolist()[1 - n])
    z = read(f"third64_{i}_{t}_{n}")
    Y, F, W = map(load, [z["Y"], z["F"], z["W"]])
    rng = Random(1804)
    P = prim(W * B * W.transpose())
    for k in range(5000):
        V = Y
        for _ in range(0 if k == 0 else 2 + 2 * (k % 2)):
            while True:
                r = [0] * 24
                for l in rng.sample(range(24), rng.randrange(1, 10)):
                    r[l] = rng.choice([-1, 1])
                u = Z([r])
                h = (u * F * u.transpose())[0, 0]
                if abs(h) in (1, 2):
                    break
            V = V - ((V * F * u.transpose()) * u) * (2 // h)
        R0 = V * W
        T = prim(V * P * V.transpose())
        d = int(T.det())
        if d <= 0 or isqrt(d) ** 2 != d:
            continue
        a = isqrt(d)
        ps = []
        for p in [
            2,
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
            73,
            89,
            139,
            251,
            401,
            451947809,
            1146714946224949,
        ]:
            if a % p == 0:
                ps.append(p)
            while a % p == 0:
                a //= p
        if not gp.ispseudoprime(a):
            continue
        ps.append(a)
        if k != {12: 10, 16: 71}[i]:
            continue
        assert gp.isprime(a)
        G, U, q = enlarge(T, sorted(ps, reverse=True))
        L = major(G)
        Z0 = big(L * G * L.transpose())
        assert Z0.nrows() == 6
        H = Z0 * L * U * R0
        assert (
            H.rank() == 6
            and not any((H * Q * H.transpose()).entries())
            and not any((H * B * H.transpose()).entries())
        )
        save(f"fourth64_{i}_{t}_{n}", dict(H=rows(H), k=k))
        print("hit", k, bits(H), flush=True)
        return


def close(i, t, n):
    k = {12: 97, 16: 18}[i]
    d = read(f"success64_{i}_{t}_{n}")
    S = load(d["S"])
    H = load(read(f"fourth64_{i}_{t}_{n}")["H"])
    R0 = H * S
    L = load(read(f"quart64_{i}_5_{k}")["L"])
    A = load(read(f"wedge64_{i}")["A"])
    G = [Z(48, 48, r) for r in (L * A).tolist()]
    assert all(not any((R0 * g * R0.transpose()).entries()) for g in G)
    U = R(G[0]).inv()
    B = R([r for g in G for r in (R(R0 * g) * U).tolist()])
    print("K4 rank", B.rank(), flush=True)
    assert B.rank() == 24
    _, D = dual(B)
    assert all(not any((D * g * D.transpose()).entries()) for g in G)
    print("normal", bits(D), flush=True)
    save(f"closed64_{i}_{t}", rows(D))
    X, Q = map(load, [read(f"wedge_map_{i}")[l] for l in ("X", "Q")])
    _, Y = dual(R(D * X))
    c = (R(L) * R(Q).inv()).numer_denom()[0]
    C = Z([prim(Z([r])).entries() for r in c.tolist()])
    Z0 = Z([(Y * g * Y.transpose()).entries() for g in source(i)])
    print("final", bits(Y), Z0.rank(), flush=True)
    assert Z0.rank() == 12 and not any((C * Z0).entries())
    save(f"quartic_plane_{i}", dict(Y=rows(Y), C=rows(C)))


def certify(i, t, n):
    k = {12: 97, 16: 18}[i]
    S = load(read(f"replay64_{i}_5_{k}_{t}")["S"])
    s = read(f"success64_{i}_{t}_{n}")
    assert S == load(s["S"])
    A = load(read(f"wedge64_{i}")["A"])
    L = load(read(f"quart64_{i}_5_{k}")["L"])
    D = Z([(S * Z(48, 48, r) * S.transpose()).entries() for r in (L * A).tolist()])
    assert D.rank() == 2 and not any(D.tolist()[0] + D.tolist()[1])
    _, X = dual(R(Z(D.tolist()[2:])))
    assert X == load(s["X"])
    assert all(gp.isprime(int(p)) for p in s["ps"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    i = int(sys.argv[1])
    t = {12: 128, 16: 134}[i]
    [certify, third, fourth, close][int(sys.argv[2])](i, t, 0)
