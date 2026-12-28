"""Recover the unique rank-two lift by linearizing the third minors at a split prime."""

from comp_tangent16 import check, data, read, K, L, M
from flint import fmpz, fmpq
from cypari2 import Pari

pa = Pari()
pa.allocatemem(512 * 1024**2, silent=True)
import json
from quartic9 import IJ, key
from itertools import permutations, product

from math import prod
from reduce_comp16 import q, delta, d
from sympy import sqrt_mod

S = [
    [L(K(*t[:2]), K(*t[2:])) for t in col]
    for col in read("pair9_16_2_0") + read("pair9_16_2_1")
]
_, gam = check(read("conic_point16"), data())


def reduce(z, p, T):
    if type(z) == M:
        return (reduce(z.a, p, T) + T[2] * reduce(z.b, p, T)) % p
    if type(z) == L:
        return (reduce(z.a, p, T) + T[1] * reduce(z.b, p, T)) % p
    if type(z) == K:
        return (reduce(z.a, p, T) + T[0] * reduce(z.b, p, T)) % p
    return (int(z.numerator) * pow(int(z.denominator), -1, p)) % p


def fields(p):
    for r in sqrt_mod(d, p, all_roots=True):
        for a in sqrt_mod(reduce(q, p, [r]), p, all_roots=True):
            for b in sqrt_mod(reduce(delta, p, [r]), p, all_roots=True):
                yield r, a, b


def lin(p, T):
    g = [reduce(x, p, T) for x in gam]
    return [
        [(1 + (i != j)) * reduce(r[l], p, T) % p for (i, j), r in zip(IJ, S)]
        + [
            sum(
                (1 + (i != j)) * g[i] * g[j] * reduce(r[l].bar(), p, T)
                for (i, j), r in zip(IJ, S)
            )
            % p
        ]
        for l in range(8)
    ]


mons = [(i, j) for n in range(4) for i in range(n + 1) for j in [n - i]]


def minors(A, p):
    out = []
    for i, j in IJ:
        B = [[A[key(k, l)] for l in range(4) if l != j] for k in range(4) if k != i]
        c = [0] * 10
        for a in permutations(range(3)):
            sign = (-1) ** sum(a[x] > a[y] for x in range(3) for y in range(x + 1, 3))
            for v in product(range(3), repeat=3):
                c[mons.index((v.count(1), v.count(2)))] += sign * prod(
                    B[u][a[u]][v[u]] for u in range(3)
                )
        out.append([z % p for z in c])
    return out


def solve(A, n, m):
    A = [row[:] for row in A]
    for i in range(n):
        j = next(j for j in range(i, len(A)) if A[j][i] % 4483)
        A[i], A[j] = A[j], A[i]
        h = pow(A[i][i], -1, m)
        A[i] = [x * h % m for x in A[i]]
        for j in range(len(A)):
            if j != i:
                u = A[j][i]
                A[j] = [(x - y * u) % m for x, y in zip(A[j], A[i])]
    return [row[n:] for row in A[:n]]


def root(x, r, m):
    r = fmpz(r)
    for _ in range(17):
        y = (r - (r * r - x) * pow(2 * r, -1, m)) % m
        if r == y:
            return r
        r = y
    raise ArithmeticError("root did not lift")


def lift(t, m):
    r = root(d, t[0], m)
    return r, root(reduce(q, m, [r]), t[1], m), root(reduce(delta, m, [r]), t[2], m)


def recover(t, m):
    r, a, b = lift(t, m)
    A = lin(m, [r, a, b])
    R = solve(A, 8, m)
    D = [[z, -x % m, -y % m] for x, y, z in R] + [[0, 1, 0], [0, 0, 1]]
    C = minors(D, m)
    U = solve([row[1:] + [-row[0]] for row in C], 9, m)
    i, j = U[1][0], U[0][0]
    assert all(
        u[0] == pow(i, v, m) * pow(j, w, m) % m for u, (v, w) in zip(U, mons[1:])
    )
    return [1, r, a, a * r % m, b, b * r % m, b * a % m, b * a * r % m] + [
        (x + i * y + j * z) % m for x, y, z in D
    ]


def replay(k):
    m = fmpz(4483) ** k
    B = []
    for t in fields(4483):
        B.append(recover(t, m))
    C = solve(B, 8, m)

    def frac(x):
        y = pa.bestappr(pa.Mod(int(x), int(m)))
        assert y.type() != "t_VEC"
        a, b = int(y.numerator()), int(y.denominator())
        assert (a - x * b) % m == 0
        return fmpq(a, b)

    R = [[frac(x) for x in row] for row in zip(*C)]

    return [list(map(str, row)) for row in R]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    data16 = replay(4096)
    with open("transfer_comp16.json", "w") as f:
        json.dump(data16, f)
    print(
        "Recovered 80 coefficients, run check_comp_transfer16.py for exact verification"
    )
