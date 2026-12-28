"""Replay the degree-eight determinant sieve and the selected six contractions."""

from transfer64 import *
from flint import fmpz_poly
from sympy import primerange


def build(i, t, n):
    s = read(f"success64_{i}_{t}_{n}")
    S, X = map(load, [s["S"], s["X"]])
    z = read(f"third64_{i}_{t}_{n}")
    Y, F, W = map(load, [z["Y"], z["F"], z["W"]])
    rng = Random(1804)
    f = read(f"fourth64_{i}_{t}_{n}")
    for k in range(f["k"] + 1):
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
    A = V * W
    H = load(f["H"])
    T = integral(R(H * A.transpose()) * R(A * A.transpose()).inv())
    assert T * A == H
    Q = prim(A * Z(24, 24, X.tolist()[1 - n]) * A.transpose())
    assert not any((T * Q * T.transpose()).entries())
    print("T", bits(T), bits(Q), flush=True)
    _, T = dual(R(T))
    L = load(read(f"quart64_{i}_5_{97 if i==12 else 18}")["L"])
    N = load(read(f"octic_{i}_{t}")["N"])
    G = load(read(f"wedge64_{i}")["A"])
    J = [Z(48, 48, r) for r in (L * G).tolist()]
    P = R(J[0]).inv()
    U = R([r for g in J for r in (R(A * S * g) * P).tolist()]).numer_denom()[0]
    R0 = Z(48, 48, (N * G).tolist()[0])
    B = prim(U * R0 * U.transpose())
    print("sizes", bits(B), bits(T), bits(U), flush=True)
    # Extend the saturated six-space using its dual for Q.
    h, m = (Q * T.transpose()).hnf(transform=True)
    C = Z(m.tolist()[:6])
    R1 = R(C * Q * T.transpose()).inv() * R(C)
    R1 = R1 - R1 * R(Q) * R1.transpose() * R(T) / 2
    D, q = R1.numer_denom()
    assert D * Q * T.transpose() == eye(6) * q and not any(
        (D * Q * D.transpose()).entries()
    )
    print("dual", bits(D), q.bit_length(), flush=True)
    save(
        f"family_{i}",
        dict(
            T=rows(T), Q=rows(Q), D=rows(D), q=str(q), B=rows(B), A=rows(A), U=rows(U)
        ),
    )


def four(X):
    return Z(
        [[0] * (12 * j) + r + [0] * (36 - 12 * j) for j in range(4) for r in X.tolist()]
    )


def flip(i):
    s = read(f"family_{i}")
    T, Q, D = map(load, [s[y] for y in ["T", "Q", "D"]])
    x = Z([eye(12).tolist()[0]])
    y = (x * Q * x.transpose())[0, 0]
    assert y
    F = eye(12) * y - 2 * Q * x.transpose() * x
    assert F * Q * F.transpose() == Q * y * y
    W = T * F
    _, W = dual(R(W))
    assert W.rank() == 6 and not any((W * Q * W.transpose()).entries())
    h, m = (Q * W.transpose()).hnf(transform=True)
    C = Z(m.tolist()[:6])
    R1 = R(C * Q * W.transpose()).inv() * R(C)
    R1 = R1 - R1 * R(Q) * R1.transpose() * R(W) / 2
    D, q = R1.numer_denom()
    assert D * Q * W.transpose() == eye(6) * q and not any(
        (D * Q * D.transpose()).entries()
    )
    U = load(s["U"])
    L = four(T) * U
    J = four(W) * U
    print("ranks", L.rank(), J.rank(), Z(L.tolist() + J.tolist()).rank(), flush=True)
    s.update(T=rows(W), D=rows(D), q=str(q))
    save(f"reflected_{i}", s)


def pencil(i, reflected=False):
    s = read(f"reflected_{i}" if reflected else f"family_{i}")
    T, Q, D, B = map(load, [s[x] for x in ["T", "Q", "D", "B"]])
    q = I(s["q"])
    # Shorten the dual rows by adding an alternating multiple of the original basis.
    X = R(D * T.transpose()) * R(T * T.transpose()).inv() / q
    C = Z(6, 6)
    for a in range(6):
        for b in range(a):
            z = (X[a, b] - X[b, a]) / 2
            C[a, b] = int((2 * z.numerator + z.denominator) // (2 * z.denominator))
            C[b, a] = -C[a, b]
    D = D - C * T * q
    assert D * Q * T.transpose() == eye(6) * q and not any(
        (D * Q * D.transpose()).entries()
    )
    print("short", bits(D), flush=True)
    E = Z([D.tolist()[1], [-x for x in D.tolist()[0]]] + [[0] * 12 for _ in range(4)])
    E = prim(E)
    assert not any((E * Q * E.transpose()).entries()) and E.rank() == 2
    assert not any(((T + E) * Q * (T + E).transpose()).entries())
    H, J = four(T), four(E)
    A = H * B * H.transpose()
    U = H * B * J.transpose()
    V = J * B * J.transpose()
    U = U + U.transpose()
    print("coefs", bits(A), bits(U), bits(V), flush=True)
    t = monotonic()
    L = []
    for x in range(17):
        y = (A + U * x + V * (x * x)).det()
        assert y >= 0 and y.root(2) ** 2 == y
        L.append(y)
        print(x, y.bit_length(), monotonic() - t, flush=True)

    def interp(L):
        F = fmpz_poly([0])
        m = prod(range(1, 17))
        for x, y in enumerate(L):
            P = fmpz_poly([1])
            a = 1
            for h in range(17):
                if h == x:
                    continue
                P *= fmpz_poly([-h, 1])
                a *= x - h
            F += P * (y * (m // a))
        return F // m

    F = interp(L)
    assert all(F(j) == z for j, z in enumerate(L))
    K = [F[0].root(2)]
    for j in range(1, 9):
        c = F[j] - sum(K[h] * K[j - h] for h in range(1, j))
        K.append(c // (2 * K[0]))
    assert fmpz_poly(K) ** 2 == F
    g = gcd(*map(int, K))
    R0 = [int(x) // g for x in K]
    print("poly", g.bit_length(), [abs(x).bit_length() for x in R0], flush=True)
    save(
        f"refpoly_{i}" if reflected else f"poly_{i}",
        dict(E=rows(E), P=list(map(str, R0)), g=hex(g)),
    )


def scan(i, n, reflected=False):
    s = read(f"reflected_{i}" if reflected else f"family_{i}")
    T, Q, D, B = map(load, [s[x] for x in ["T", "Q", "D", "B"]])
    d = read(f"refpoly_{i}" if reflected else f"poly_{i}")
    E = load(d["E"])
    P = fmpz_poly(list(map(I, d["P"])))
    g = I(int(d["g"], 16))
    for x in (-23, 53, 1127):
        H = T + x * E
        assert not any((H * Q * H.transpose()).entries())
        V = four(H)
        assert (V * B * V.transpose()).det() == (g * P(x)) ** 2
    print("verified", bits(E), flush=True)
    values = [abs(P(x)) for x in range(1, n + 1)]
    assert all(values)
    t = monotonic()
    for p in primerange(2, 5000):
        coeff = [int(c % p) for c in P.coeffs()][::-1]
        for x in range(1, p + 1):
            z = 0
            for c in coeff:
                z = (z * x + c) % p
            if not z:
                for j in range(x - 1, n, p):
                    while values[j] % p == 0:
                        values[j] //= p
    print("sieved", monotonic() - t, flush=True)
    for x, p in enumerate(values, 1):
        if x % 250 == 0:
            print("test", x, p.bit_length(), monotonic() - t, flush=True)
        if p.is_probable_prime():
            print("hit", x, p.bit_length(), str(abs(P(x)) // p), flush=True)
            save(f"refhit_{i}_{x}" if reflected else f"polyhit_{i}_{x}", str(p))


def pick(i, x, reflected=False):
    s = read(f"reflected_{i}" if reflected else f"family_{i}")
    T, Q, D, B, U = map(load, [s[y] for y in ["T", "Q", "D", "B", "U"]])
    d = read(f"refpoly_{i}" if reflected else f"poly_{i}")
    E = load(d["E"])
    H = T + E * x
    J = four(H) * U
    assert J.rank() == 24 and not any((H * Q * H.transpose()).entries())
    _, R0 = dual(R(J))
    t = 128 if i == 12 else 134
    L = load(read(f"quart64_{i}_5_{97 if i==12 else 18}")["L"])
    N = load(read(f"octic_{i}_{t}")["N"])
    A = load(read(f"wedge64_{i}")["A"])
    G = [Z(48, 48, r) for r in (Z(L.tolist() + N.tolist()) * A).tolist()]
    X = Z([(R0 * m * R0.transpose()).entries() for m in G])
    assert X.rank() == 4 and not any(Z(X.tolist()[:4]).entries())
    C, V = dual(R(Z(X.tolist()[4:])))
    print("compact", bits(R0), bits(V), flush=True)
    save(
        f"refnext_{i}_{x}" if reflected else f"next64_{i}_{x}",
        dict(R=rows(R0), V=rows(V)),
    )


def fifth(i, x):
    V = load(read(f"next64_{i}_{x}" if x == 183 else f"refnext_{i}_{x}")["V"])
    p = int(read(f"polyhit_{i}_{x}" if x == 183 else f"refhit_{i}_{x}"))
    r = [1, 2, -1, 0] if x == 183 else [0, 0, 0, 1]
    g = Z(24, 24, (Z([r]) * V).entries())
    a = isqrt(int(g.det())) // p
    assert (a * p) ** 2 == g.det()
    ps = [z for z, e in gp.factor(a).python()]

    save(f"combo_{i}_{x}", dict(r=r, ps=list(map(str, ps))))
    print("start", flush=True)
    G, U, q = enlarge(g, [p] + ps[::-1])
    L = major(G)
    F = L * G * L.transpose()
    print("major", bits(L), bits(F), flush=True)
    Y = big(F)
    R0 = Y * L * U
    assert R0.rank() == 12 and not any((R0 * g * R0.transpose()).entries())
    print("fifth", bits(R0), flush=True)
    save(f"fifth_{i}_{x}", dict(R=rows(R0), Y=rows(Y), W=rows(L * U), q=str(q)))
    return


def prepare6(i, x):
    s = read(f"next64_{i}_{x}" if x == 183 else f"refnext_{i}_{x}")
    H = load(s["R"])
    V = load(s["V"])
    g = Z(24, 24, (Z([read(f"combo_{i}_{x}")["r"]]) * V).entries())
    L = load(read(f"quart64_{i}_5_{97 if i==12 else 18}")["L"])
    A, B = [Z(48, 48, r) for r in (L * load(read(f"wedge64_{i}")["A"])).tolist()[:2]]
    K = R(H * B) * R(A).inv()
    M = K * R(H.transpose()) * R(H * H.transpose()).inv()
    assert M * R(H) == K and M.minpoly().degree() == 2
    G = prim((M * R(g)).numer_denom()[0])
    assert G == G.transpose()
    s = read(f"fifth_{i}_{x}")
    Y, W = map(load, [s["Y"], s["W"]])
    Q = prim(W * G * W.transpose())
    F = W * g * W.transpose() / (I(s["q"]) ** 2)
    assert abs(F.det()) == 1
    T = prim(Y * Q * Y.transpose())
    d = int(T.det())
    print(
        "sixth",
        bits(Q),
        bits(T),
        d.bit_length(),
        d > 0 and isqrt(d) ** 2 == d,
        gp.qfsign(mat(T)),
        flush=True,
    )
    save(f"six_{i}_{x}", dict(Q=rows(Q), F=rows(F)))


def sixth(i, x):
    z = read(f"fifth_{i}_{x}")
    Y, W = map(load, [z["Y"], z["W"]])
    P, F = map(load, [read(f"six_{i}_{x}")[j] for j in ["Q", "F"]])
    rng = Random(1804)
    for k in range(5000):
        V = Y
        for _ in range(
            1 + 2 * (k % 2) if x == 1377 else (0 if k == 0 else 2 + 2 * (k % 2))
        ):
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
        if k != {183: 81, 1377: 6, 1216: 25}[x]:
            continue
        assert gp.isprime(a)
        G, U, q = enlarge(T, sorted(ps, reverse=True))
        L = major(G)
        Z0 = big(L * G * L.transpose())
        assert Z0.nrows() == 6

        F0 = L * G * L.transpose()
        save(f"reflect6_{i}_{x}", dict(F=rows(F0), Y=rows(Z0), A=rows(L * U * V)))
        H = Z0 * L * U * V
        assert (
            H.rank() == 6
            and not any((H * F * H.transpose()).entries())
            and not any((H * P * H.transpose()).entries())
        )
        save(f"sixth64_{i}_{x}", dict(H=rows(H), k=k))
        print("hit", k, bits(H), flush=True)
        return


def close(i, x):
    H = load(read(f"sixth64_{i}_{x}")["H"])
    W = load(read(f"fifth_{i}_{x}")["W"])
    S = load(read(f"next64_{i}_{x}" if x == 183 else f"refnext_{i}_{x}")["R"])
    X = load(read(f"wedge_map_{i}")["X"])
    J = H * W * S
    L = load(read(f"quart64_{i}_5_{97 if i==12 else 18}")["L"])
    G = load(read(f"wedge64_{i}")["A"])
    A, B = [Z(48, 48, r) for r in (L * G).tolist()[:2]]
    K = R(J * B) * R(A).inv()
    _, R0 = dual(R(R(J).tolist() + K.tolist()))
    print("normal", bits(R0), flush=True)
    assert R0.rank() == 12
    save(f"normal6_{i}_{x}", rows(R0))
    _, Y = dual(R(R0 * X))
    print("small", bits(Y), flush=True)
    D = Z([(Y * g * Y.transpose()).entries() for g in source(i)])
    print("rank", D.rank(), flush=True)
    A, N = D.hnf(transform=True)
    C = Z(N.tolist()[D.rank() :]).lll()
    assert C.nrows() == 6 and not any((C * D).entries())
    print("covectors", bits(C), flush=True)
    save(f"six_plane_{i}_{x}", dict(Y=rows(Y), C=rows(C)))
    N = load(read(f"octic_{i}_{128 if i==12 else 134}")["N"])
    J = Z([(R0 * Z(48, 48, r) * R0.transpose()).entries() for r in (N * G).tolist()])
    assert J.rank() == 2
    _, V = dual(R(Z(J.rref()[0].tolist()[:2])))
    save(f"after6_{i}_{x}", rows(V))
    for r in V.tolist():
        g = Z(12, 12, r)
        d = int(g.det())
        print(
            "next",
            bits(g),
            d.bit_length(),
            d > 0 and isqrt(d) ** 2 == d,
            gp.qfsign(mat(g)),
            flush=True,
        )


def opposite(i, x):
    d = read(f"reflect6_{i}_{x}")
    F, Y, A = map(load, [d["F"], d["Y"], d["A"]])
    for v in eye(12).tolist() + [
        [int(l in (j, k)) for l in range(12)] for j, k in combinations(range(12), 2)
    ]:
        u = Z([v])
        q = (u * F * u.transpose())[0, 0]
        if q:
            break
    H = prim((Y * q - 2 * (Y * F * u.transpose()) * u) * A)
    P, T = map(load, [read(f"six_{i}_{x}")[j] for j in ["Q", "F"]])
    assert (
        H.rank() == 6
        and not any((H * P * H.transpose()).entries())
        and not any((H * T * H.transpose()).entries())
    )
    W = load(read(f"fifth_{i}_{x}")["W"])
    S = load(read(f"next64_{i}_{x}" if x == 183 else f"refnext_{i}_{x}")["R"])
    X = load(read(f"wedge_map_{i}")["X"])
    J = H * W * S
    L = load(read(f"quart64_{i}_5_{97 if i==12 else 18}")["L"])
    G = load(read(f"wedge64_{i}")["A"])
    A, B = [Z(48, 48, r) for r in (L * G).tolist()[:2]]
    K = R(J * B) * R(A).inv()
    _, R0 = dual(R(R(J).tolist() + K.tolist()))
    print("normal", bits(R0), flush=True)
    assert R0.rank() == 12
    save(f"opp_normal6_{i}_{x}", rows(R0))
    _, Y = dual(R(R0 * X))
    print("small", bits(Y), flush=True)
    D = Z([(Y * g * Y.transpose()).entries() for g in source(i)])
    print("rank", D.rank(), flush=True)
    A, N = D.hnf(transform=True)
    C = Z(N.tolist()[D.rank() :]).lll()
    assert C.nrows() == 6 and not any((C * D).entries())
    print("covectors", bits(C), flush=True)
    save(f"opp_plane_{i}_{x}", dict(Y=rows(Y), C=rows(C)))
    N = load(read(f"octic_{i}_{128 if i==12 else 134}")["N"])
    J = Z([(R0 * Z(48, 48, r) * R0.transpose()).entries() for r in (N * G).tolist()])
    assert J.rank() == 2
    _, V = dual(R(Z(J.rref()[0].tolist()[:2])))
    save(f"opp_after6_{i}_{x}", rows(V))
    for r in V.tolist():
        g = Z(12, 12, r)
        d = int(g.det())
        print(
            "next",
            bits(g),
            d.bit_length(),
            d > 0 and isqrt(d) ** 2 == d,
            gp.qfsign(mat(g)),
            flush=True,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    i = int(sys.argv[1])
    t = {12: 128, 16: 134}[i]
    j = int(sys.argv[2])
    x = 183
    if j == 9:
        flip(i)
        if i == 12:
            s = read("reflected_12")
            T, U = map(load, [s["T"], s["U"]])
            X = load(read("wedge_map_12")["X"])
            _, Y = dual(R(four(T) * U * X))
            save("opposite_quartic_12", rows(Y))
        pencil(i, True)
        scan(i, int(sys.argv[3]) if len(sys.argv) > 3 else 8000, True)
        sys.exit()
    if 10 <= j <= 15:
        x = {12: 1377, 16: 1216}[i]
        j -= 7
    else:
        assert i == 12 or j <= 2
    [
        lambda: build(i, t, 0),
        lambda: pencil(i),
        lambda: scan(i, int(sys.argv[3]) if len(sys.argv) > 3 else 8000),
        lambda: pick(i, x, x != 183),
        lambda: fifth(i, x),
        lambda: prepare6(i, x),
        lambda: sixth(i, x),
        lambda: close(i, x),
        lambda: opposite(i, x),
    ][j]()
