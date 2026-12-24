"""Held-out direct comparisons. Run after calibration, with the saved data."""

from itertools import combinations
from time import perf_counter
from math import prod
import json, sys
from cypari import pari as P
from pairing import evaluate, distribution


def recover(cert, tests):
    from audit_pairing import table

    r = table(len(cert["vertices"]))
    possible = set(range(len(r)))
    for mask, s in tests:
        if mask.bit_count() < 2:
            raise ValueError("not held out")
        delta = 0
        for i, (p, b) in enumerate(cert["observations"][1:]):
            if (mask >> i) & 1:
                delta ^= b ^ cert["observations"][0][1]
        possible = {b for b in possible if r[b ^ delta] == s}
    if possible != {cert["constant"]}:
        raise ArithmeticError("holdout ranks did not recover the constant uniquely")


def run(n, m):
    with open(f"ct{n}.json") as f:
        cert = json.load(f)
    e = P.ellinit(cert["model"])
    ctx = e.ellrankinit()
    masks = [sum(1 << i for i in u) for u in combinations(range(30), 2)][:m]
    if n == 4:
        masks += [7, 21, 45, 63]
    t = perf_counter()
    expected = [evaluate(cert, z) for z in masks]
    print("lookup", len(masks), perf_counter() - t, flush=True)
    checks = []
    start = perf_counter()
    for mask, info in zip(masks, expected):
        d = prod(
            cert["vertices"]
            + [r[0] for i, r in enumerate(cert["observations"][1:]) if mask >> i & 1]
        )
        v = P.ellrank([ctx, e.elltwist(d)])
        if (
            d != info["d"]
            or int(v[1]) != info["rank_upper"]
            or int(v[2]) != n - info["rank_upper"]
        ):
            raise ArithmeticError((mask, info, v))
        checks.append([mask, int(v[2])])
        print(mask, int(v[2]), perf_counter() - start, flush=True)
    elapsed = perf_counter() - start
    recover(cert, checks)
    print("PASS", n, len(masks), elapsed)
    d = distribution(cert)["least_zero_d"]
    result = P.ellrank([ctx, e.elltwist(d)])
    if int(result[2]) or int(result[1]) != n:
        raise ArithmeticError(result)
    print(d, result)


if __name__ == "__main__":
    P.allocatemem(512000000)
    run(int(sys.argv[1]), int(sys.argv[2]))
