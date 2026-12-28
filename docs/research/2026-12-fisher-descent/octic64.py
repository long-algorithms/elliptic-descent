from transfer64 import *


def test(i, t):
    D = load(read(f"closed64_{i}_{t}"))
    _, M, _ = input64(i)
    P = load(read(f"pari_order{i}")["Y"])
    V, n = R(P).inv().numer_denom()
    U = [sum((m * t for m, t in zip(M, r)), Z(16, 16)) for r in V.tolist()]
    z = next(x for x in U if x.minpoly().degree() == 8)
    L = load(read(f"quart64_{i}_5_{97 if i==12 else 18}")["L"])
    N = L * z.transpose()
    A = load(read(f"wedge64_{i}")["A"])
    G = [Z(48, 48, r) for r in (N * A).tolist()]
    R0 = Z([(D * g * D.transpose()).entries() for g in G])
    T, X = dual(R(R0))
    save(f"octic_{i}_{t}", dict(X=rows(X), N=rows(N)))
    for l, r in enumerate(X.tolist()):
        Q = Z(24, 24, r)
        d = int(Q.det())
        print(
            "next",
            l,
            bits(Q),
            d.bit_length(),
            d > 0 and isqrt(d) ** 2 == d,
            gp.qfsign(mat(Q)),
            flush=True,
        )


if __name__ == "__main__":
    test(*map(int, sys.argv[1:]))
