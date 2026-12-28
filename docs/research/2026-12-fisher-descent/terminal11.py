"""Test for further integral superlattices without using the local search bases."""

from flint import fmpz_mat as Z, fmpz as I, nmod_mat as N
from itertools import combinations_with_replacement as tuples
from math import prod
from audit_joined11 import matrix
from block_reduce11 import modulus
from audit_block11 import read
from index64 import small
import numpy as np


def check(G, p):
    A = N([[int(x % p) for x in row] for T in G for row in T.tolist()], p)
    _, k = A.nullspace()
    if not k:
        return 0
    H, rank = A.rref()
    piv = [next(i for i, x in enumerate(r) if x) for r in H.tolist()[:rank]]
    free = [i for i in range(64) if i not in piv]
    U = Z(
        [
            [int(t == j) if t in free else -int(H[piv.index(t), j]) for t in range(64)]
            for j in free
        ]
    )
    assert U.nrows() == k and rank + k == 64
    F = [(U * T * U.transpose()) / p for T in G]
    assert small(G, p) == [k]
    print("test", p, k, flush=True)
    if p == 2:
        assert k <= 12
        for i in range(1, 1 << k):
            x = Z([[(i >> j) & 1 for j in range(k)]])
            assert any((x * T * x.transpose())[0, 0] % 4 for T in F)
        return k
    assert 1 <= k <= 4
    mons = list(tuples(range(k), 5))
    R = []
    for T in F:
        for u in tuples(range(k), 3):
            r = [0] * len(mons)
            for i, j in tuples(range(k), 2):
                r[mons.index(tuple(sorted(u + (i, j))))] += int(T[i, j] % p) * (
                    1 + (i != j)
                )
            R.append(r)
    d = N(R, p).rank()
    print("degree five", p, d, flush=True)
    if d == len(mons):
        return k
    assert p ** (k - 1) < 1000000 and p < 1000000
    D = np.array(
        [[[int(x % p) for x in r] for r in T.tolist()] for T in F], dtype=np.int64
    )
    for j in range(k):
        X = np.zeros((p**j, k), dtype=np.int64)
        X[:, j] = 1
        for i in range(j):
            X[:, i] = np.arange(len(X)) // p**i % p
        for M in D:
            X = X[np.sum((X @ M) * X, axis=1) % p == 0]
            if not len(X):
                break
        assert not len(X)
    print("exhausted", p, flush=True)
    return k


def run():
    d = read("maximal16")
    G = [Z(64, 64, list(map(I, r))) for r in d["forms"]]
    assert len(G) == 16
    B = matrix(read("joined_quad16")["dual"])
    C = matrix(d["dual"])
    L, b = B.transpose().inv().numer_denom()
    D = (L * C.transpose()) / b
    assert B.transpose() * D == C.transpose()
    records = read("maxlocal16")
    gain = prod(I(p) ** sum(k) for p, k, U in records)
    assert abs(D.det()) == gain and abs(C.det()) == gain * abs(B.det())
    for p, steps, U in records:
        m = I(p) ** len(steps)
        A = matrix(U)
        assert abs(A.det()) * I(p) ** sum(steps) == m**64
        assert all(not x % m for x in (A * D).entries())
    for T, r in zip(G, read("quad16_16")["forms"], strict=True):
        assert T == T.transpose() and all(not T[i, i] % 2 for i in range(64))
        R = C.transpose() * T * C
        assert len(r) == 2080
        assert all(
            R[i, j] == I(r[i * 64 - i * (i + 1) // 2 + j]) * (1 + (i == j))
            for i in range(64)
            for j in range(i, 64)
        )
    print("index and original coefficients verified", flush=True)
    remaining = {2: 1, 11: 4, 17: 4, 23: 4, 59: 4, 61: 4, 89: 4, 2069: 4, 5981: 4}
    support = [p for p, _ in read("residual16")["small"]] + [442271]
    for p in support:
        k = check(G, p)
        assert k == remaining.get(p, 0)
    c, a = modulus(4), modulus(5)
    assert abs(D.det()).gcd(c * a) == 1
    order = c**6 * a**24 * prod(I(p) ** k for p, k in remaining.items())
    print("residual bits", order.bit_length(), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run()
