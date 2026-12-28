"""Product matrices and split-prime transfer via the linearized third minors."""

from quartic11 import read, lin, Q, bits, flatten, IJ
from fixed11 import setup
from point11 import validate
from quartic9 import key
from itertools import product, permutations
from math import prod
from sympy import sqrt_mod


def inputs11(i):
    F, unpack, D = setup(i, 0)
    doc = read(f"quartic11_{i}_0")
    W = [[unpack(z) for z in r] for r in read(f"short11_{i}_0")["W"]]
    A = [[unpack(z) for z in r] for r in doc["products"]]
    _, gam = validate(i)
    U = []
    for a, b in IJ:
        row = [W[a][h] * W[b][k] + (W[a][k] * W[b][h] if h != k else 0) for h, k in IJ]
        U.append(lin(row, A))
    print("table bits", bits(U), flush=True)
    return U, gam, D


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


def solve(A, n, m, p):
    A = [row[:] for row in A]
    for i in range(n):
        j = next(j for j in range(i, len(A)) if A[j][i] % p)
        A[i], A[j] = A[j], A[i]
        h = pow(A[i][i], -1, m)
        A[i] = [x * h % m for x in A[i]]
        for j in range(len(A)):
            if j != i:
                u = A[j][i]
                A[j] = [(x - y * u) % m for x, y in zip(A[j], A[i])]
    return [row[n:] for row in A[:n]]


def model(i, p, D):
    doc = read(f"dlfour{i}_1")

    def red(t):
        return int(t.numerator) * pow(int(t.denominator), -1, p) % p

    for r in sqrt_mod(doc["D"], p, all_roots=True):
        a, b = [red(Q(*z)) for z in doc["d"]]
        for e in sqrt_mod((a + b * r) % p, p, all_roots=True):
            v = [1, r, e, e * r]
            d = sum(red(t) * s for t, s in zip(flatten(D), v)) % p
            for w in sqrt_mod(d, p, all_roots=True):
                yield v + [x * w for x in v]


def get(U, gam, basis, m, p):
    def red(x):
        return (
            sum(
                int(t.numerator) * pow(int(t.denominator), -1, m) * c
                for t, c in zip(flatten(x), basis)
            )
            % m
        )

    g = list(map(red, gam))
    A = [
        [(1 + (a != b)) * red(r[l]) % m for (a, b), r in zip(IJ, U)]
        + [
            sum(
                (1 + (a != b)) * g[a] * g[b] * red(r[l].bar())
                for (a, b), r in zip(IJ, U)
            )
            % m
        ]
        for l in range(8)
    ]
    R = solve(A, 8, m, p)
    D = [[z, -x % m, -y % m] for x, y, z in R] + [[0, 1, 0], [0, 0, 1]]
    C = minors(D, m)
    Z = solve([row[1:] + [-row[0]] for row in C], 9, m, p)
    i, j = Z[1][0], Z[0][0]
    assert all(
        u[0] == pow(i, v, m) * pow(j, w, m) % m for u, (v, w) in zip(Z, mons[1:])
    )
    assert all(sum(a * b[0] for a, b in zip(r[1:], Z)) % m == -r[0] % m for r in C)
    return [(x + i * y + j * z) % m for x, y, z in D]
