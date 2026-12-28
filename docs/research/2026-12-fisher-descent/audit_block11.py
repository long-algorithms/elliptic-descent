"""Verify an enlargement against the original quadratic coefficients without local kernels."""

import json
from pathlib import Path
from math import prod
from flint import fmpz as I, fmpz_mat as Z


def read(name):
    return json.loads(Path(name + ".json").read_text())


def divide(A, m):
    B = A / m
    assert B * m == A
    return B


def verify(stem):
    d = read(stem)
    H, L = [Z([[I(y) for y in r] for r in d[k]]) for k in ("basis", "inverse")]
    m = I(d["M"])
    n = 64
    assert m > 0 and n == H.nrows() == H.ncols() == L.nrows() == L.ncols()
    assert all(
        L[i, i] > 0 and all(not L[i, j] for j in range(i + 1, n)) for i in range(n)
    )
    assert H * L == Z([[m * (i == j) for i in range(n)] for j in range(n)])
    index = prod(L[i, i] for i in range(n))
    assert index == I(d["gain"])
    G = read("quad16_12" if stem == "checkedjoin12" else "quad16_16")["forms"]
    assert len(G) == 16
    largest = 0
    for s in G:
        assert len(s) == n * (n + 1) // 2
        U = Z(n, n)
        for i in range(n):
            for j in range(i, n):
                U[i, j] = I(s[n * i - i * (i + 1) // 2 + j])
        A = U + U.transpose()
        B = divide(divide(H * A, m) * H.transpose(), m)
        assert B == B.transpose() and all(B[i, i] % 2 == 0 for i in range(n))
        largest = max(largest, max(x.bit_length() for x in B.entries()))
    print(stem, "index bits", index.bit_length(), "max polar bits", largest, flush=True)


if __name__ == "__main__":
    import sys

    if not __debug__:
        raise RuntimeError
    for s in sys.argv[1:] or ["checkedjoin16"]:
        verify(s)
