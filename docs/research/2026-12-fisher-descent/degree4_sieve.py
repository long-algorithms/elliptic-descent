from degree8_sieve import *
from shrink11 import coprime


def build(i, x, trial):
    d = read(f"reflect6_{i}_{x}")
    F, Y, A = map(load, [d["F"], d["Y"], d["A"]])
    W = load(read(f"fifth_{i}_{x}")["W"])
    S = load(read(f"refnext_{i}_{x}")["R"])
    U = A * W * S
    L = load(read(f"quart64_{i}_5_{97 if i==12 else 18}")["L"])
    G = load(read(f"wedge64_{i}")["A"])
    A0, B = [Z(48, 48, r) for r in (L * G).tolist()[:2]]
    K = R(U * B) * R(A0).inv()
    J = R(R(U).tolist() + K.tolist()).numer_denom()[0]
    N = load(read(f"octic_{i}_{128 if i==12 else 134}")["N"])
    rng = Random(1701)
    for t in range(trial + 1):
        V = Y
        for _ in range(1 + 2 * (t % 3)):
            while True:
                r = [0] * 12
                for l in rng.sample(range(12), rng.randrange(1, 7)):
                    r[l] = rng.choice([-1, 1])
                u = Z([r])
                h = (u * F * u.transpose())[0, 0]
                if abs(h) in (1, 2):
                    break
            V = V - ((V * F * u.transpose()) * u) * (2 // h)
    B = prim(J * Z(48, 48, (N * G).tolist()[0]) * J.transpose())
    Q = F
    _, W = dual(R(V))
    assert W.rank() == 6 and not any((W * Q * W.transpose()).entries())
    h, m = (Q * W.transpose()).hnf(transform=True)
    C = Z(m.tolist()[:6])
    R1 = R(C * Q * W.transpose()).inv() * R(C)
    R1 = R1 - R1 * R(Q) * R1.transpose() * R(W) / 2
    D, q = R1.numer_denom()
    assert D * Q * W.transpose() == eye(6) * q and not any(
        (D * Q * D.transpose()).entries()
    )
    save(
        f"curve4_{i}_{trial}",
        dict(T=rows(W), Q=rows(Q), B=rows(B), D=rows(D), q=str(q), J=rows(J)),
    )


def double(H):
    return Z([r + [0] * 12 for r in H.tolist()] + [[0] * 12 + r for r in H.tolist()])


def pencil(i, trial):
    s = read(f"curve4_{i}_{trial}")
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
    H, J = double(T), double(E)
    A = H * B * H.transpose()
    U = H * B * J.transpose()
    V = J * B * J.transpose()
    U = U + U.transpose()
    print("coefs", bits(A), bits(U), bits(V), flush=True)
    t = monotonic()
    L = []
    for x in range(9):
        y = (A + U * x + V * (x * x)).det()
        assert y >= 0 and y.root(2) ** 2 == y
        L.append(y)
        print(x, y.bit_length(), monotonic() - t, flush=True)

    def interp(L):
        F = fmpz_poly([0])
        m = prod(range(1, 9))
        for x, y in enumerate(L):
            P = fmpz_poly([1])
            a = 1
            for h in range(9):
                if h == x:
                    continue
                P *= fmpz_poly([-h, 1])
                a *= x - h
            F += P * (y * (m // a))
        return F // m

    F = interp(L)
    assert all(F(j) == z for j, z in enumerate(L))
    K = [F[0].root(2)]
    for j in range(1, 5):
        c = F[j] - sum(K[h] * K[j - h] for h in range(1, j))
        K.append(c // (2 * K[0]))
    assert fmpz_poly(K) ** 2 == F
    g = gcd(*map(int, K))
    R0 = [int(x) // g for x in K]
    print("poly", g.bit_length(), [abs(x).bit_length() for x in R0], flush=True)
    save(
        f"pol4_{i}_{trial}",
        dict(E=rows(E), P=list(map(str, R0)), g=hex(g)),
    )


def scan(i, n, trial):
    s = read(f"curve4_{i}_{trial}")
    T, Q, D, B = map(load, [s[x] for x in ["T", "Q", "D", "B"]])
    d = read(f"pol4_{i}_{trial}")
    E = load(d["E"])
    P = fmpz_poly(list(map(I, d["P"])))
    g = I(int(d["g"], 16))
    for x in (-23, 53, 1127):
        H = T + x * E
        assert not any((H * Q * H.transpose()).entries())
        V = double(H)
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
            save(f"hit4_{i}_{trial}_{x}", str(p))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    i, t, n = map(int, sys.argv[1:])
    assert (i, t) in [(12, 424), (16, 32), (16, 40)]
    build(i, {12: 1377, 16: 1216}[i], t)
    pencil(i, t)
    scan(i, n, t)
