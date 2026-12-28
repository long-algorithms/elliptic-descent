"""Exclude small rational lines on each auxiliary quadric by split-prime tests."""

from itertools import product, combinations, combinations_with_replacement
from math import gcd
from sympy import primerange, sqrt_mod
from last_char import discriminant
from pencil9 import read
from check_seven import get
from flint import fmpq as Q


def vectors(h):
    return [
        v
        for v in product(range(-h, h + 1), repeat=4)
        if gcd(*v) == 1 and v > tuple(-a for a in v)
    ]


def lines(h):
    points = vectors(h)
    out = {}
    for x, y in combinations(points, 2):
        v = [x[i] * y[j] - x[j] * y[i] for i, j in combinations(range(4), 2)]
        a = gcd(*v)
        if next(z for z in v if z) < 0:
            a = -a
        out.setdefault(tuple(z // a for z in v), (x, y))
    return list(out.values())


def embeddings(i):
    t = read(f"theta7_{i}")
    d = discriminant(get(i, verify=False)[0])
    for p in primerange(101, 5000):
        if d % p == 0:
            continue

        def red(v):
            x = Q(v)
            return int(x.numerator) * pow(int(x.denominator), -1, p) % p

        for r in sqrt_mod(d, p, all_roots=True):
            try:
                q, a = [(red(t[z][0]) + r * red(t[z][1])) % p for z in ["q", "delta"]]
            except ValueError:
                continue
            if not q * a:
                continue
            for u in sqrt_mod(q, p, all_roots=True):
                for v in sqrt_mod(a, p, all_roots=True):
                    yield p, [1, r, u, r * u, v, r * v, u * v, r * u * v]


def run(i, h=2):
    rows = [[int(x) for x in row] for row in read(f"short_comp_{i}")["quad"]]
    active = lines(h)
    print(i, len(active), "distinct lines", flush=True)
    for p, emb in embeddings(i):
        m = [[0] * 4 for _ in range(4)]
        for (u, v), row in zip(
            combinations_with_replacement(range(4), 2), rows, strict=True
        ):
            m[u][v] = m[v][u] = sum(a * b for a, b in zip(emb, row, strict=True)) % p
        squares = {x * x % p for x in range(p)}

        def value(x, y):
            return sum(a * b for a, b in zip(x, y)) % p

        pts = {v for line in active for v in line}
        image = {v: [value(row, v) for row in m] for v in pts}
        q = {v: value(v, image[v]) for v in pts}
        active = [
            (x, y)
            for x, y in active
            if (value(x, image[y]) ** 2 - q[x] * q[y]) % p in squares
        ]
        print(p, *[emb[i] for i in (1, 2, 4)], len(active), flush=True)
        if not active:
            return
    raise ArithmeticError(f"{len(active)} lines still to test")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for i in (12, 16):
        run(i)
