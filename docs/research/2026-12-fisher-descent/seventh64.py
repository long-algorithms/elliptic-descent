from degree4_sieve import *
from local_pencil64 import hasse
from pathlib import Path


def run(i, t):
    s = read(f"curve4_{i}_{t}")
    T, B, J = map(load, [s[x] for x in ["T", "B", "J"]])
    d = read(f"pol4_{i}_{t}")
    E = load(d["E"])
    g = int(d["g"], 16)
    ps = list(map(int, read(f"fixedfac_{i}_{t if i==12 else 32}")))
    for p in ps:
        while g % p == 0:
            g //= p
    assert g == 1
    P = fmpz_poly(list(map(I, d["P"])))
    hits = sorted(
        int(f.stem.split("_")[-1]) for f in Path(".").glob(f"hit4_{i}_{t}_*.json")
    )
    if i == 12 or t == 32:
        hits = [0] + hits
    for x in hits:
        if x > 1000 and x % 250 == 0:
            print("parameter", x, flush=True)
        H = double(T + E * x)
        G = H * B * H.transpose()
        a = int(G.det())
        assert a > 0 and isqrt(a) ** 2 == a
        pp = set(ps)
        u = abs(int(P(x)))
        if x:
            p = int(read(f"hit4_{i}_{t}_{x}"))
            assert u % p == 0
            pp.add(p)
            u //= p
        pp.update(p for p, e in gp.factor(u).python())
        m = isqrt(a)
        for p in pp:
            while m % p == 0:
                m //= p
        assert m == 1
        fail = next(
            (p for p in sorted(pp) if hasse(G, p) != int(gp.hilbert(-1, -1, p)) ** 15),
            None,
        )
        if fail:
            print(x, "bad", fail, flush=True)
            continue
        if list(gp.qfsign(mat(G))) != [6, 6]:
            continue
        assert all(gp.isprime(p) for p in pp)
        print("cleared", x, flush=True)
        A, U, q = enlarge(G, sorted(pp, reverse=True))
        W = major(A)
        F = W * A * W.transpose()
        Y = big(F)
        assert Y.nrows() == 6
        R0 = Y * W * U * H * J
        assert R0.rank() == 6
        X = load(read(f"wedge_map_{i}")["X"])
        _, Z0 = dual(R(R0 * X))
        D = Z([(Z0 * m * Z0.transpose()).entries() for m in source(i)])
        print("final", D.rank(), bits(Z0), flush=True)
        assert D.rank() <= 9
        save(
            f"seven_{i}_{t}",
            dict(x=x, Y=rows(Y), F=rows(F), W=rows(W * U), H=rows(H * J), q=str(q)),
        )
        save(f"seven_map_{i}_{t}", rows(Z0))
        return


if __name__ == "__main__":
    run(*map(int, sys.argv[1:]))
