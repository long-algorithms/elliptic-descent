from degree4_sieve import *


def close(i, t):
    H = load(read(f"eight_{i}_{t}")["R"])
    A = load(read(f"wedge64_{i}")["A"])
    L = load(read(f"quart64_{i}_5_{97 if i==12 else 18}")["L"])
    N = load(read(f"octic_{i}_{128 if i==12 else 134}")["N"])
    b = Z(48, 48, (L * A).tolist()[0])
    c = Z(48, 48, (N * A).tolist()[0])
    W = R(H * c) * R(b).inv()
    V = R(R(H).tolist() + W.tolist())
    print("rank", V.rank(), flush=True)
    _, M = dual(V)
    X = load(read(f"wedge_map_{i}")["X"])
    _, Y = dual(R(M * X))
    D = Z([(Y * g * Y.transpose()).entries() for g in source(i)])
    print("space", bits(M), bits(Y), D.rank(), flush=True)
    assert D.rank() == 8 and Y.rank() == 24
    save(f"octic_plane_{i}_{t}", rows(Y))
    save(f"octic_normal_{i}_{t}", rows(M))
    P = Z([(M * Z(48, 48, r) * M.transpose()).entries() for r in A.tolist()])
    assert P.rank() == 8
    _, G = dual(R(Z(P.rref()[0].tolist()[:8])))
    save(f"octic_forms_{i}_{t}", rows(G))
    for r in G.tolist():
        g = Z(24, 24, r)
        d = int(g.det())
        print(
            "forms",
            bits(g),
            d.bit_length(),
            d > 0 and isqrt(d) ** 2 == d,
            gp.qfsign(mat(g)),
            flush=True,
        )


if __name__ == "__main__":
    close(*map(int, sys.argv[1:]))
