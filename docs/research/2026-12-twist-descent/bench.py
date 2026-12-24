from descent8 import P, curve, solve, profile, nullity, pair_graph, query
from time import perf_counter
from collections import Counter
import json

A = [1, -1, 1, -9, -8]


def bench(m):
    ps = [p for p in range(7, 5000, 8) if P(p).isprime() and pow(p, 215, 431) == 430][
        :m
    ]
    t = perf_counter()
    g = pair_graph(A, ps)
    build = perf_counter() - t
    print(m, "built", build, flush=True)
    if m > 20:
        with open("built.json", "w") as f:
            json.dump(g, f, indent=2)
        return
    counts = Counter()
    top = (0, 0)
    t = perf_counter()
    for j in range(1 << (m - 1)):
        mask = 2 * j + (j.bit_count() & 1)
        c = nullity(g["rows"], mask)
        counts[c] += 1
        if c > top[0]:
            top = (c, mask)
    sweep = perf_counter() - t
    q = query(g, top[1])
    print(counts, sweep, q, flush=True)
    with open("graph%d.json" % m, "w") as f:
        json.dump(
            dict(graph=g, counts=counts, first_max=q, build=build, sweep=sweep),
            f,
            indent=2,
        )
    if m <= 8:
        t = perf_counter()
        for j in range(1 << (m - 1)):
            u = query(g, 2 * j + (j.bit_count() & 1))
            e = curve(A)
            if u["twist"] != 1:
                e = e.elltwist(u["twist"])
            if len(e.ell2cover()) != u["sel2"]:
                raise ArithmeticError(u)
        print("direct", perf_counter() - t, flush=True)


if __name__ == "__main__":
    import sys
    from statistics import median

    P.allocatemem(256000000)
    for n in sys.argv[1:]:
        if n == "single":
            a = [0, 0, 0, -12769, 0]
            for f in (lambda: profile(curve(a)), lambda: solve(a)):
                times = []
                for _ in range(21):
                    t = perf_counter()
                    r = f()
                    times.append(1000 * (perf_counter() - t))
                print(r, "median ms", median(times))
        else:
            if not 1 < int(n) <= 30:
                raise ValueError(n)
            bench(int(n))
