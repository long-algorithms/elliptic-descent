"""Enumerate the common binary zeros by splitting high and low bits and walking a Gray code."""

import numpy as np
from block_reduce11 import Z, mod


def solutions(G):
    assert len(G) == 16
    n = G[0].nrows()
    assert n <= 30 and all(g[i, i] % 2 == 0 for g in G for i in range(n))
    h = min(14, n)
    diag = [
        sum((int(g[i, i] // 2) % 2) << t for t, g in enumerate(G)) for i in range(n)
    ]
    C = [
        [sum((int(g[i, j]) % 2) << t for t, g in enumerate(G)) for j in range(n)]
        for i in range(n)
    ]
    assert not any(C[i][i] for i in range(n))

    def combo(r):
        A = np.zeros(1 << h, dtype=np.uint16)
        for j in range(h):
            w = 1 << j
            A[w : 2 * w] = A[:w] ^ r[j]
        return A

    values = np.zeros(1 << h, dtype=np.uint16)
    for j in range(h):
        w = 1 << j
        values[w : 2 * w] = values[:w] ^ diag[j] ^ combo(C[j])[:w]
    slopes = [combo(r) for r in C[h:]]
    hi = 0
    out = []
    for j in range(1 << (n - h)):
        if j:
            a = (j & -j).bit_length() - 1
            change = diag[a + h]
            for t, x in enumerate(C[a + h][h:]):
                if (hi >> t) & 1:
                    change ^= x
            values ^= slopes[a]
            values ^= change
            hi ^= 1 << a
        out.extend((hi << h) + int(x) for x in np.flatnonzero(values == 0))
    return out


def select(G):
    n = G[0].nrows()
    S = set(solutions(G))
    assert 0 in S
    B = []
    span = {0}
    for v in sorted(S):
        if v in span:
            continue
        if all((v ^ x) in S for x in B):
            B.append(v)
            span |= {x ^ v for x in span}
    assert span <= S
    print("binary", n, len(S), len(B), flush=True)
    if not B:
        return
    return Z([[(v >> i) & 1 for i in range(n)] for v in B])


if __name__ == "__main__":
    from block_reduce11 import load, read

    select([load(r) for r in read("binaryterm16")["G"]])
