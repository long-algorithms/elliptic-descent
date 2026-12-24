"""Rebuild all pair data without shared rankinit. Check both C++ methods."""

from descent8 import P, curve, pair_graph, query, replay, solve
from itertools import combinations
import json
import random
import subprocess
import sys
from collections import Counter
from time import perf_counter


def require(ok):
    if not ok:
        raise ArithmeticError("audit failed")


def histogram(cmd, rows):
    data = " ".join(map(str, [len(rows), *rows]))
    raw = subprocess.check_output(["./" + cmd], input=data, text=True)
    return {int(s.split()[0]): int(s.split()[1]) for s in raw.splitlines()}


def brute(rows):
    # Count kernel vectors, without row reduction.
    out = Counter()
    for m in range(1 << len(rows)):
        if m.bit_count() % 2:
            continue
        k = 0
        b = m
        while True:
            if not any(
                (row & b).bit_count() % 2 for j, row in enumerate(rows) if m >> j & 1
            ):
                k += 1
            if b == 0:
                break
            b = (b - 1) & m
        out[k.bit_length() - 1] += 1
    return out


def tests():
    rng = random.Random(331)
    for n in range(1, 10):
        for density in [0, 0.25, 0.5, 0.75, 1]:
            a = [0] * n
            for i, j in combinations(range(n), 2):
                if rng.random() < density:
                    a[i] |= 1 << j
                    a[j] |= 1 << i
            require(brute(a) == histogram("sweep", a) == histogram("audit", a))
    for d, expected in [
        (17, [2] * 4),
        (41, [2, 2, 8, 8]),
        (113, [2, 2, 4, 4]),
        (337, [2, 2, 4, 4]),
    ]:
        a = [0, 0, 0, -d * d, 0]
        r = solve(a)
        require(r["sel8"] == expected and replay(a, r))
        r["sel8"][0] = 16
        require(not replay(a, r))
    # x -> x+2 and y -> y+x+1 on E113.
    require(solve([2, 5, 2, 10 - 12769, 7 - 2 * 12769])["sel8"] == [2, 2, 4, 4])
    require(solve([0, 0, 0, 4, 0])["sel8"] == [4])
    require(solve([0, -1, 1, -929, -10595])["sel8"] == [2, 2])
    require(solve([-1, -163, -217, -400365, -79203698])["status"] == "unresolved")
    # Independent family-specific Bruin-Hemenway check, never used in solve.
    p, z, t = 113, 18, 41
    i = z * z % p
    require(i * i % p == p - 1 and (t * t - 1 - i) % p == 0)
    require((9 - 2j) ** 2 - (6j) ** 2 * (1 + 1j) == p)
    delta = (9 - 2 * i + 6 * i * t) % p
    require(pow(z * t * delta, 56, p) == p - 1)
    g = json.load(open("family.json"))
    for bad in [[7, 7], [7, 9], [7, 17], [7, 431], [7, 23]]:
        try:
            pair_graph(g["model"], bad)
        except ValueError:
            continue
        raise ArithmeticError(bad)
    require(query(g, 191669517)["sel2"] == 8)
    print("small tests OK", flush=True)
    if "--full" in sys.argv:
        a, ps = g["rows"], g["primes"]
        require(pair_graph(g["model"], ps) == g)
        e = curve(g["model"])
        t0 = perf_counter()
        for i, j in combinations(range(len(ps)), 2):
            # Independent model, factor and descent initialization.
            f = e.elltwist(ps[i] * ps[j])
            dim = len(f.ell2cover())
            require(dim == 2 - 2 * (a[i] >> j & 1))
        print("direct pairs", perf_counter() - t0, flush=True)
        h = {0: 55786480, 2: 75386950, 4: 3036376, 6: 7921, 8: 1}
        require(histogram("audit", a) == h == histogram("sweep", a))
        print("full audit OK")


if __name__ == "__main__":
    P.allocatemem(256000000)
    tests()
