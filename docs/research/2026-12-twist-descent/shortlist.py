"""Score an affine space of zero pairings by a truncated prime sum."""

from math import prod, log
from time import perf_counter
import json
from pairing import curve, P, evaluate


def fiber(g):
    pivots = {}
    basis = []
    obs = g["observations"]
    for i, (_, v) in enumerate(obs[1:]):
        w = v ^ obs[0][1]
        mask = 1 << i
        while w:
            j = w.bit_length()
            if j not in pivots:
                pivots[j] = w, mask
                break
            y, h = pivots[j]
            w ^= y
            mask ^= h
        if not w:
            basis.append(mask)
    w = g["constant"]
    t = 0
    while w:
        if w.bit_length() not in pivots:
            raise ValueError("no zero form")
        a, b = pivots[w.bit_length()]
        w ^= a
        t ^= b
    return t, basis


def walsh(x):
    step = 1
    while step < len(x):
        for i in range(0, len(x), step * 2):
            for j in range(i, i + step):
                x[j], x[j + step] = x[j] + x[j + step], x[j] - x[j + step]
        step *= 2


def sieve(g, limit):
    t, basis = fiber(g)
    if len(basis) > 20:
        raise ValueError("explicit score vector too large")
    e = curve(g["model"])
    ps = [p for p, _ in g["observations"][1:]]
    D = prod(g["vertices"])
    bad = 2 * int(e[11]) * D * prod(ps)
    scores = [0.0] * (1 << len(basis))
    for p in map(int, P.primes([3, limit])):
        if bad % p == 0:
            continue
        neg = sum(1 << i for i, q in enumerate(ps) if pow(q, (p - 1) // 2, p) == p - 1)
        u = sum(((neg & b).bit_count() % 2) << j for j, b in enumerate(basis))
        sign = (-1 if pow(D, (p - 1) // 2, p) == p - 1 else 1) * (-1) ** (
            (neg & t).bit_count() % 2
        )
        scores[u] -= sign * int(e.ellap(p)) * log(p) / p
    walsh(scores)
    masks = [t]
    for b in basis:
        masks += [m ^ b for m in masks]
    return sorted(zip(scores, masks), reverse=True)


def direct(g, d, limit):
    e = curve(g["model"])
    bad = 2 * int(e[11]) * prod(g["vertices"]) * prod(q for q, _ in g["observations"])
    return -sum(
        int(P.kronecker(d, p)) * int(e.ellap(p)) * log(p) / p
        for p in map(int, P.primes([3, limit]))
        if bad % p
    )


if __name__ == "__main__":
    with open("ct6.json") as f:
        g = json.load(f)
    start = perf_counter()
    limit = 100000
    results = sieve(g, limit)
    print(len(results), perf_counter() - start, flush=True)
    best = []
    for score, mask in results[:10]:
        t = evaluate(g, mask)
        if t["word"] or abs(direct(g, t["d"], limit) - score) > 1e-8:
            raise ArithmeticError(mask)
        best.append(dict(score=score, mask=mask, d=t["d"]))
    print(best)
    with open("leaders.json", "w") as f:
        json.dump(best, f, indent=2)
