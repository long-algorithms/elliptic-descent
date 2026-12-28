from degree8_sieve import *
from shrink11 import coprime


def waves(i, x, n):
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
    for t in range(n):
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
        R0 = Z([r + [0] * 12 for r in V.tolist()] + [[0] * 12 + r for r in V.tolist()])
        if t not in selected[i]:
            continue
        assert V.rank() == 6 and not any((V * F * V.transpose()).entries())
        _, S0 = dual(R(R0 * J))
        out = Z(
            [(S0 * Z(48, 48, r) * S0.transpose()).entries() for r in (N * G).tolist()]
        )
        assert out.rank() == 2
        _, M = dual(R(Z(out.rref()[0].tolist()[:2])))
        save(f"vary6_{i}_{x}_{t}", dict(S=rows(S0), M=rows(M)))
        if t in survivors[i]:
            X = load(read(f"wedge_map_{i}")["X"])
            _, Y0 = dual(R(S0 * X))
            save(f"candidate_{i}_{t}", rows(Y0))


def check(i, x):
    for pref in ([424] if i == 12 else [5, 32, 38, 40, 47]):
        print("choice", pref, flush=True)
        X = load(read(f"vary6_{i}_{x}_{pref}")["M"])
        A, B = [Z(12, 12, r) for r in X.tolist()]
        assert A.det() > 0 and isqrt(int(A.det())) ** 2 == A.det()
        l = [
            2,
            3,
            5,
            7,
            13,
            19,
            59,
            73,
            89,
            139,
            251,
            401,
            451947809,
            1146714946224949,
            47,
            11,
            17,
            23,
            31,
            37,
            41,
            43,
            53,
            61,
            67,
            71,
            79,
            83,
            97,
            227,
            2069,
            5981,
            203659,
        ]
        J = hnf(Z(A.tolist() + B.tolist())).snf()
        L = [abs(int(J[j, j])) for j in range(12)]
        for q in sorted(coprime(L + l)):
            if q.bit_length() < 35:
                continue
            e = sum(a % q == 0 for a in L)
            if not e:
                continue
            fac = gp.factor(q, 20000).python()
            print(
                q.bit_length(),
                e,
                [
                    (f if f < 10**8 else f.bit_length(), e, bool(gp.ispseudoprime(f)))
                    for f, e in fac
                ],
                flush=True,
            )
            l.extend(f for f, e in fac if gp.isprime(f))
        for G in (A, B):
            diag = [1] + [
                int(Z([r[:j] for r in G.tolist()[:j]]).det()) for j in range(1, 13)
            ]
            d = diag[-1]
            assert all(diag) and d > 0 and isqrt(d) ** 2 == d
            print("signature", gp.qfsign(mat(G)), flush=True)
            vals = [u * v for u, v in zip(diag, diag[1:])]
            print(
                "obs",
                [
                    p
                    for p in l
                    if (p == 2 or d % p == 0)
                    and prod(int(gp.hilbert(u, v, p)) for u, v in combinations(vals, 2))
                    != int(gp.hilbert(-1, -1, p)) ** 15
                ],
                flush=True,
            )


selected = {12: [424], 16: [5, 32, 38, 40, 47]}
survivors = {12: [424], 16: [32, 40]}


def direct(i):
    F = source(i)
    C = load(read(f"quartic_plane_{i}")["C"])
    U = R(load(read(f"pari_order{i}")["Y"])).inv().numer_denom()[0]
    val = [
        Z(16, 16, r) for r in (U * load(read(f"section_actions{i}")["values"])).tolist()
    ]
    z = next(h for h in val if h.minpoly().degree() == 8)
    for t in survivors[i]:
        Y = load(read(f"candidate_{i}_{t}"))
        assert Y.nrows() == Y.rank() == 12 and abs(hnf(Y.transpose()).det()) == 1
        D = Z([(Y * g * Y.transpose()).entries() for g in F])
        assert D.rank() == 10 and not any((C * D).entries()) and (C * z * D).rank() == 2
        print(i, t, "verified", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    i = int(sys.argv[1])
    x = {12: 1377, 16: 1216}[i]
    if "--replay" in sys.argv:
        waves(i, x, max(selected[i]) + 1)
        check(i, x)
    direct(i)
