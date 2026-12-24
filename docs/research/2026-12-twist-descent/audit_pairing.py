"""Standalone arithmetic and combinatorial transcript audit for the 431 fixtures."""

import json, sys
from itertools import combinations
from math import prod
from time import perf_counter
from cypari import pari as P


def require(flag, msg):
    if not flag:
        raise ArithmeticError(msg)


def table(n):
    # kernel size by direct evaluation at every vector for every form
    pairs = list(combinations(range(n), 2))
    totals = [1] * (1 << len(pairs))
    for v in range(1, 1 << n):
        images = [0]
        for i, j in pairs:
            z = (((v >> i) & 1) << j) | (((v >> j) & 1) << i)
            images += [x ^ z for x in images]
        for b, x in enumerate(images):
            if x == 0:
                totals[b] += 1
    return [n - (k.bit_length() - 1) for k in totals]


def check(n, fresh):
    start = perf_counter()
    with open(f"ct{n}.json") as f:
        g = json.load(f)
    require(g["model"] == [1, -1, 1, -9, -8], "base")
    v = g["vertices"]
    require(len(v) == n and len(set(v)) == n, "vertices")
    e = P.ellinit(g["model"])
    require(int(e[11]) == -431 and len(e.ell2cover()) == 0, "base Selmer")
    obs = g["observations"]
    require(
        len(obs) == 31 and obs[0][0] == 1 and len(set(p for p, _ in obs)) == 31,
        "columns",
    )
    for p in v:
        require(
            p > 2 and P.isprime(p) and pow(-431, (p - 1) // 2, p) == p - 1,
            "transposition",
        )
    for x, y in combinations(v, 2):
        require(x * y % 8 == 1 and pow(x * y, 215, 431) == 1, "local marks")
        require(len(e.elltwist(x * y).ell2cover()) == 2, "pair")
    # independent root test: gcd(X^p-X, 4X^3-3X^2-34X-31) mod p
    X = P("x")
    for p, b in obs:
        if p != 1:
            require(
                p > 1
                and P.isprime(p)
                and p % 8 == 1
                and all(pow(p, (t - 1) // 2, t) == 1 for t in v + [431]),
                "local",
            )
            f = P.Mod(1, p) * (4 * X**3 - 3 * X**2 - 34 * X - 31)
            require(P.gcd(f, (P.Mod(X, f) ** p).lift() - X).poldegree() == 0, "3-cycle")
        require(0 <= b < 1 << (n * (n - 1) // 2), "word")
        if fresh:
            bits = 0
            for x, y in reversed(list(combinations(v, 2))):
                r = e.elltwist(p * x * y).ellrank()
                require(int(r[1] + r[2]) == 2 and int(r[2]) in (0, 2), "pair rank")
                bits = 2 * bits + int(r[2]) // 2
            require(bits == b, "direction")
    weights = table(n)
    print("pair checks", perf_counter() - start, flush=True)
    options = set(range(len(weights)))
    require(0 < len(g["anchors"]) <= len(obs), "anchors")
    for (p, s, num), (q, b) in zip(g["anchors"], obs):
        require(p == q, "anchor order")
        if fresh:
            r = e.elltwist(prod(v) * p).ellrank()
            require(int(r[1] + r[2]) == n and int(r[2]) == s, "anchor rank")
        options.intersection_update(
            {j ^ b ^ obs[0][1] for j, w in enumerate(weights) if w == s}
        )
        require(len(options) == num, "anchor count")
    require(options == {g["constant"]}, "uniqueness")

    # Meet in the middle, independent of the forward count/minimum DP.
    def half(L):
        d = {0: 1}
        for p, b in L:
            old = list(d.items())
            for j, x in old:
                k = j ^ b ^ obs[0][1]
                d[k] = min(p * x, d.get(k, p * x))
        return d

    u, w = half(obs[1:16]), half(obs[16:])
    least = min(
        prod(v) * x * w[g["constant"] ^ j]
        for j, x in u.items()
        if g["constant"] ^ j in w
    )
    span = {0}
    for _, b in obs[1:]:
        span |= {i ^ b ^ obs[0][1] for i in span}
    require(len(span) == len(weights), "span")
    print(
        "histogram",
        {n - i: weights.count(i) * (1 << 30) // len(span) for i in set(weights)},
        "least",
        least,
        "elapsed",
        perf_counter() - start,
    )


if __name__ == "__main__":
    P.allocatemem(512000000)
    check(int(sys.argv[1]), "--fresh" in sys.argv)
