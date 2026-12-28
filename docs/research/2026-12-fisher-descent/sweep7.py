from degree4_sieve import *
from local_pencil64 import hasse
from pathlib import Path


def short_hasse(A, p):
    m = [1] + [int(Z([r[:j] for r in A.tolist()[:j]]).det()) for j in range(1, 7)]
    assert all(m)
    return prod(
        int(gp.hilbert(x, y, p))
        for x, y in combinations([a * b for a, b in zip(m, m[1:])], 2)
    )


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
    L = load(read(f"quart64_{i}_5_{97 if i==12 else 18}")["L"])
    D0 = load(read(f"wedge64_{i}")["A"])
    N = load(read(f"octic_{i}_{128 if i==12 else 134}")["N"])
    j0, j1 = [Z(48, 48, r) for r in (L * D0).tolist()[:2]]
    aa = Z(48, 48, (N * D0).tolist()[0])
    Q = prim((R(J * j1) * R(j0).inv() * R(aa * J.transpose())).numer_denom()[0])
    assert Q == Q.transpose()
    disc = {12: 828680528299, 16: 288950584484881}[i]
    for x in hits:
        if x <= {425: 0, 424: 4380, 32: 0, 40: 15}[t]:
            continue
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
        Z1 = Y * W * U * H
        V = prim(Z1 * Q * Z1.transpose())
        d = -int(V.det())
        sq = d > 0 and isqrt(d) ** 2 == d
        if not sq and not (d > 0 and isqrt(d * disc) ** 2 == d * disc):
            print(x, "wrong disc", flush=True)
            continue
        ps1 = [2] + [p for p in primerange(3, 501) if not d % p]

        def obstruct(p):
            return (
                gp.kronecker(disc, p) == 1
                and short_hasse(V, p) != int(gp.hilbert(-1, -1, p)) ** 3
            )

        obs = [p for p in ps1 if obstruct(p)]
        print(x, "split failures", obs, sq, d.bit_length(), flush=True)
        if obs:
            continue
        save(
            f"sevenalt_{i}_{t}_{x}",
            dict(x=x, Y=rows(Y), F=rows(F), W=rows(W * U), H=rows(H * J), q=str(q)),
        )
        print("potential", x, flush=True)
        if t == 425:
            return


if __name__ == "__main__":
    run(*map(int, sys.argv[1:]))
