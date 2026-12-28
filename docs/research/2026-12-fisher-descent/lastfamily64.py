from degree4_sieve import *
from local_pencil64 import hasse


def run(i, t, x=-1, limit=1):
    found = 0
    s = read(f"seven_{i}_{t}") if x < 0 else read(f"sevenalt_{i}_{t}_{x}")
    Y, F, W, H = map(load, [s[y] for y in ("Y", "F", "W", "H")])
    L = load(read(f"quart64_{i}_5_{97 if i==12 else 18}")["L"])
    G = load(read(f"wedge64_{i}")["A"])
    J = [Z(48, 48, r) for r in (L * G).tolist()]
    N = load(read(f"octic_{i}_{128 if i==12 else 134}")["N"])
    a = Z(48, 48, (N * G).tolist()[0])
    U = R(W * H)
    Q = prim((U * R(J[1]) * R(J[0]).inv() * R(a) * U.transpose()).numer_denom()[0])
    assert Q == Q.transpose()
    u, v = R(F).inv().numer_denom()
    assert (u * Q).minpoly().degree() == 2
    rng = Random(4109)
    for j in range(30000):
        T = Y
        for l in range(0 if j == 0 else 1 + (j % 4)):
            while True:
                z = [0] * 12
                for k in rng.sample(range(12), rng.randrange(1, 7)):
                    z[k] = rng.choice([1, -1])
                r = Z([z])
                h = (r * F * r.transpose())[0, 0]
                if abs(h) in (1, 2):
                    break
            T = T - (T * F * r.transpose()) * r * (2 // h)
        A = prim(T * Q * T.transpose())
        d = -int(A.det())
        if j < 4:
            print(
                "eighth",
                j,
                bits(A),
                d.bit_length(),
                d > 0 and isqrt(d) ** 2 == d,
                gp.qfsign(mat(A)),
                flush=True,
            )
        if d <= 0 or isqrt(d) ** 2 != d:
            continue
        if list(gp.qfsign(mat(A))) != [3, 3]:
            continue
        b = isqrt(d)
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
        ]:
            if b % p == 0:
                ps.append(p)
            while b % p == 0:
                b //= p

        m = [1] + [int(Z([r[:k] for r in A.tolist()[:k]]).det()) for k in range(1, 7)]
        if not all(m):
            continue
        vals = [x * y for x, y in zip(m, m[1:])]
        if any(
            prod(int(gp.hilbert(x, y, p)) for x, y in combinations(vals, 2))
            != int(gp.hilbert(-1, -1, p)) ** 3
            for p in [2] + ps
        ):
            continue
        extra = [p for p, e in gp.factor(b).python()]
        if any(
            prod(int(gp.hilbert(x, y, p)) for x, y in combinations(vals, 2))
            != int(gp.hilbert(-1, -1, p)) ** 3
            for p in extra
        ):
            continue
        ps += extra
        assert all(gp.isprime(p) for p in ps)
        B, C, q = enlarge(A, sorted(ps, reverse=True))
        M = major(B)
        S = big(M * B * M.transpose())
        assert S.nrows() == 3
        L0 = M * C * T * W * H
        F0 = M * B * M.transpose()
        assert not any((S * F0 * S.transpose()).entries())
        print("success", j, bits(L0), F0, S, flush=True)
        save(f"last_{i}_{t}_{x}_{j}", dict(F=rows(F0), S=rows(S), L=rows(L0)))
        found += 1
        if found >= limit:
            return


if __name__ == "__main__":
    run(*map(int, sys.argv[1:]))
