"""Reconstruct marked alternating forms on edgeless twist families over Q."""

from itertools import combinations
from math import prod
from time import perf_counter
from descent8 import P, curve, pair_graph, nullity


def edges(n):
    return list(combinations(range(n), 2))


def rows(n, b):
    out = [0] * n
    for h, (i, j) in enumerate(edges(n)):
        if (b >> h) & 1:
            out[i] |= 1 << j
            out[j] |= 1 << i
    return out


def ranks(n):
    if n not in (2, 4, 6):
        raise ValueError("implemented dimensions: 2,4,6")
    return bytes(
        n - nullity(rows(n, b), (1 << n) - 1) for b in range(1 << len(edges(n)))
    )


def admissibility(e, vertices):
    cubic = P.Pol([4, e[5], 2 * e[6], e[7]])
    odd = {int(q) for q in P(abs(int(e[11]))).factor()[0] if int(q) != 2}
    places = sorted(odd.union(vertices))

    def good(p):
        return (
            type(p) is int
            and p > 2
            and p % 8 == 1
            and P(p).isprime()
            and all(pow(p, (q - 1) // 2, q) == 1 for q in places)
            and len(cubic.factormod(p)[0]) == 1
        )

    return good


def directions(a, v, k, limit=1000000):
    good = admissibility(curve(a), v)
    out = []
    for p in range(17, limit, 8):
        if good(p):
            out.append(p)
            if len(out) == k:
                return out
    raise ValueError("too few admissible primes")


def oracle(e, ctx, d, n):
    r = P.ellrank([ctx, e.elltwist(d)])
    upper, s = map(int, r[1:3])
    if upper + s != n or s % 2 or not 0 <= s <= n:
        raise ArithmeticError((d, n, str(r)))
    return s


def observe(a, v, ps, progress=None):
    start = perf_counter()
    n = len(v)
    if n not in (2, 4, 6) or not ps or len(ps) != len(set(ps)):
        raise ValueError("invalid size or repeated prime")
    e = curve(a)
    good = admissibility(e, v)
    if not all(good(p) for p in ps):
        raise ValueError("inadmissible prime")
    if any(pair_graph(a, v)["rows"]):
        raise ValueError("nonzero graph")
    ctx = e.ellrankinit()
    data = dict(model=a, vertices=v, observations=[])
    for p in [1] + ps:
        word = 0
        for h, (x, y) in enumerate(combinations(v, 2)):
            s = oracle(e, ctx, p * x * y, 2)
            word |= (s // 2) << h
        data["observations"].append([p, word])
        if progress:
            progress(p, word, perf_counter() - start)
    return data


def reconstruct(data, progress=None):
    start = perf_counter()
    v = data["vertices"]
    e = curve(data["model"])
    ctx = e.ellrankinit()
    obs = data["observations"]
    n = len(v)
    table = ranks(n)
    pool = list(range(len(table)))
    base = obs[0][1]
    transcript = []
    for p, word in obs:
        s = oracle(e, ctx, p * prod(v), n)
        b = word ^ base
        pool = [c for c in pool if table[c ^ b] == s]
        transcript.append([p, s, len(pool)])
        if progress:
            progress(p, s, len(pool), perf_counter() - start)
        if not pool:
            raise ArithmeticError("inconsistent ranks")
        if len(pool) == 1:
            break
    if len(pool) != 1:
        raise ValueError(f"ambiguous: {len(pool)} choices")
    return dict(**data, anchors=transcript, constant=pool[0])


def radical(a):
    # Track the linear dependence of each row on the preceding rows.
    pivots = {}
    out = []
    for i, x in enumerate(a):
        c = 1 << i
        while x:
            j = x.bit_length()
            if j not in pivots:
                pivots[j] = x, c
                break
            y, t = pivots[j]
            x ^= y
            c ^= t
        if not x:
            out.append(c)
    return out


def evaluate(cert, mask):
    v = cert["vertices"]
    obs = cert["observations"]
    if type(mask) is not int or not 0 <= mask < 1 << (len(obs) - 1):
        raise ValueError("invalid mask")
    d = prod(v)
    b = cert["constant"]
    for i, (p, x) in enumerate(obs[1:]):
        if mask >> i & 1:
            d *= p
            b ^= x ^ obs[0][1]
    a = rows(len(v), b)
    bound = nullity(a, (1 << len(v)) - 1)
    return dict(
        d=d,
        word=b,
        rows=a,
        radical=radical(a),
        rank_upper=bound,
        sel4=[2] * (len(v) - bound) + [4] * bound,
    )


def distribution(cert):
    """DP on forms. Keep multiplicity and least multiplier per form."""
    table = ranks(len(cert["vertices"]))
    obs = cert["observations"]
    states = {cert["constant"]: (1, 1)}
    for p, x in obs[1:]:
        delta = x ^ obs[0][1]
        nxt = states.copy()
        for b, (m, d) in states.items():
            c = b ^ delta
            count, least = nxt.get(c, (0, p * d))
            nxt[c] = (count + m, min(least, p * d))
        states = nxt
    counts = {}
    for b, (multiplicity, _) in states.items():
        bound = len(cert["vertices"]) - table[b]
        counts[bound] = counts.get(bound, 0) + multiplicity
    least = prod(cert["vertices"]) * states[0][1] if 0 in states else None
    return dict(forms=len(states), bounds=counts, least_zero_d=least)
