"""Search intersections of two integral quadrics in P^3 by p-adic jets.
Requires python-flint. Row bases throughout. No floating-point cutoff.
"""

import argparse, json
from itertools import product, combinations_with_replacement, combinations
from math import gcd, prod
from flint import fmpz_mat as Z

IJ = list(combinations_with_replacement(range(4), 2))


def value(f, x):
    a, b, c, d = x
    return (
        (f[0] * a + f[1] * b + f[2] * c + f[3] * d) * a
        + (f[4] * b + f[5] * c + f[6] * d) * b
        + (f[7] * c + f[8] * d) * c
        + f[9] * d * d
    )


def gradient(f, x):
    a, b, c, d = x
    return (
        2 * f[0] * a + f[1] * b + f[2] * c + f[3] * d,
        f[1] * a + 2 * f[4] * b + f[5] * c + f[6] * d,
        f[2] * a + f[5] * b + 2 * f[7] * c + f[8] * d,
        f[3] * a + f[6] * b + f[8] * c + 2 * f[9] * d,
    )


def charts(f, g, p):
    for r in range(4):
        for tail in product(range(p), repeat=3 - r):
            x = (0,) * r + (1,) + tail
            if value(f, x) % p or value(g, x) % p:
                continue
            u, v = gradient(f, x), gradient(g, x)
            for j, k in combinations([i for i in range(4) if i != r], 2):
                if (u[j] * v[k] - v[j] * u[k]) % p:
                    s = 6 - r - j - k
                    yield (r, s, j, k), x
                    break
            else:
                raise ValueError("singular reduction, choose another prime")


def reorder(f, order):
    table = dict(zip(IJ, f, strict=True))
    return [table[tuple(sorted((order[i], order[j])))] for i, j in IJ]


def solve(u, v, x, y, m):
    w = pow(u[2] * v[3] - u[3] * v[2], -1, m)
    return (v[3] * x - u[3] * y) * w % m, (u[2] * y - v[2] * x) * w % m


def jet(f, g, p, q, t, y, z):
    m = p
    while m < q**3:
        m = min(m * m, q**3)
        h = (1, t, y, z)
        dy, dz = solve(gradient(f, h), gradient(g, h), -value(f, h), -value(g, h), m)
        y, z = (y + dy) % m, (z + dz) % m
    h = (1, t, y, z)
    assert not (value(f, h) % m or value(g, h) % m)
    u, v = gradient(f, h), gradient(g, h)
    a, b = solve(u, v, -u[1], -v[1], q * q)
    first = (0, 1, a, b)
    c, d = solve(u, v, -value(f, first), -value(g, first), q)
    # Include both last-coordinate multiples of q^3 even at a flex.
    J = Z(
        [
            [1, t, y, z],
            [0, q, q * a, q * b],
            [0, 0, q * q * c, q * q * d],
            [0, 0, m, 0],
            [0, 0, 0, m],
        ]
    )
    # HNF only in the last two coordinates.
    last = Z([[c, d], [q, 0], [0, q]]).hnf().tolist()
    L = Z(
        [J.tolist()[0], J.tolist()[1]]
        + [[0, 0, q * q * e, q * q * h] for e, h in last[:2]]
    )
    return L, J


def candidates(L, J, H, audit):
    B = L.lll()
    inv = B.inv()
    if audit:
        assert abs(B.det()) == abs(L.det())
        assert all(z.denominator == 1 for z in (J * inv).entries())
    R = [[int(x) for x in row] for row in B.tolist()]
    lim = [int((H * sum(abs(x) for x in col)).floor()) for col in zip(*inv.tolist())]
    idx = [i for i, k in enumerate(lim) if k]
    if len(idx) == 1:
        v = R[idx[0]]
        if max(map(abs, v)) <= H and gcd(*v) == 1:
            yield v
    elif idx:
        for n in product(*(range(-lim[j], lim[j] + 1) for j in idx)):
            if next((k for k in n if k), 0) <= 0 or gcd(*n) != 1:
                continue
            v = [sum(k * R[j][i] for j, k in zip(idx, n)) for i in range(4)]
            if max(map(abs, v)) <= H and gcd(*v) == 1:
                yield v


def search(forms, p, e, H, audit=True, start=0, stop=None):
    assert p >= 2 and all(p % d for d in range(2, int(p**0.5) + 1)) and H > 0 and e >= 1
    q = p**e
    base = list(charts(*forms, p))
    assert 0 <= start <= len(base) and (stop is None or start <= stop <= len(base))
    points = set()
    counters = [0, 0, 0]
    for order, h in base[start:stop]:
        f, g = [reorder(z, order) for z in forms]
        r, s, j, k = order
        for t in range(h[s], q, p):
            counters[0] += 1
            L, J = jet(f, g, p, q, t, h[j], h[k])
            for v in candidates(L, J, H, audit):
                counters[1] += 1
                if value(f, v):
                    continue
                counters[2] += 1
                if value(g, v):
                    continue
                w = tuple(v[order.index(i)] for i in range(4))
                assert all(not value(z, w) for z in forms)
                if next(z for z in w if z) < 0:
                    w = tuple(-z for z in w)
                points.add(w)
    return dict(
        base=len(base),
        discs=counters[0],
        primitive=counters[1],
        first=counters[2],
        points=sorted(points),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("file")
    for a in ["p", "e", "height"]:
        ap.add_argument(a, type=int)
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--stop", type=int)
    z = ap.parse_args()
    forms = json.load(open(z.file))["forms"]
    print(json.dumps(search(forms, z.p, z.e, z.height, start=z.start, stop=z.stop)))
