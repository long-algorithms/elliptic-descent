from itertools import combinations
from math import prod
from transfer64 import *
from shrink11 import coprime


def bad(G, ls):
    n = G.nrows()
    d = int(G.det())
    assert (
        n == 24 and d > 0 and isqrt(d) ** 2 == d and list(gp.qfsign(mat(G))) == [12, 12]
    )
    a = [1] + [int(Z([r[:j] for r in G.tolist()[:j]]).det()) for j in range(1, n + 1)]
    assert all(a)
    diag = [x * y for x, y in zip(a, a[1:])]
    return [
        p
        for p in ls
        if (p == 2 or d % p == 0)
        and gp.isprime(p)
        and prod(int(gp.hilbert(x, y, p)) for x, y in combinations(diag, 2)) != 1
    ]


def screen(i, t):
    X = load(read(f"octic_{i}_{t}")["X"])
    P = [Z(24, 24, r) for r in X.tolist()]
    Z0 = hnf(Z([r for g in P for r in g.tolist()])).snf()
    L = [abs(int(Z0[j, j])) for j in range(24)]
    ls = [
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
    ]
    for q in sorted(coprime(L + ls)):
        if q.bit_length() < 40:
            continue
        e = []
        for x in L:
            v = 0
            while x % q == 0:
                x //= q
                v += 1
            if v:
                e.append(v)
        fac = gp.factor(q, 50000).python()
        print(
            "base",
            q.bit_length(),
            e,
            [
                (p if p < 10**10 else p.bit_length(), r, bool(gp.ispseudoprime(p)))
                for p, r in fac
            ],
            flush=True,
        )
        ls += [p for p, r in fac if gp.ispseudoprime(p)]
    for g in P:
        print("obstruction", bad(g, ls), flush=True)


if __name__ == "__main__":
    screen(*map(int, sys.argv[1:]))
