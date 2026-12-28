from degree4_sieve import *


def pencil(i, trial):
    s = read(f"curve4_{i}_{trial}")
    T, Q, D, B = map(load, [s[x] for x in ["T", "Q", "D", "B"]])
    assert not any((T * Q * T.transpose()).entries())
    E = load(read("pol4_12_424")["E"]) * (7**2 * 73**2 * 4 * 3 * 5)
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


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    s = read("curve4_12_424")
    U = load(read("new12"))
    T = load(s["T"]) + U * load(s["D"])
    s["T"] = rows(T)
    save("curve4_12_425", s)
    pencil(12, 425)
    scan(12, int(sys.argv[1]), 425)
