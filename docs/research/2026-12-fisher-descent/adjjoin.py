"""Merge the two residual changes, then reduce dual variables and equation rows."""

from block_reduce11 import rows, read, save, load, I, Z, mod, modulus
from stageddual11 import reduce_tri
from primeblock11 import eye
from math import prod
import sys


def factors(i):
    if i == 12:
        return [(I(m), k // 6) for m, k in read("largerows12") if k in [6, 24]]
    assert i == 16
    return [(modulus(4), 1), (modulus(5), 4)]


def rev(T):
    return Z([r[::-1] for r in T.tolist()[::-1]])


def merge(changes):
    n = changes[0][1].ncols()
    N = prod(m for m, _ in changes)
    H = Z(n, n)
    for m, T in changes:
        assert all(
            T[i, i] in [1, m] and all(T[i, j] == 0 for j in range(i)) for i in range(n)
        )
        assert all(
            T[i, i] == 1 or T.tolist()[i] == (eye(n) * m).tolist()[i] for i in range(n)
        )
    for i in range(n):
        H[i, i] = prod(T[i, i] for m, T in changes)
        for m, T in changes:
            u = N // m * pow(N // m, -1, m) * (H[i, i] // T[i, i]) % N
            for j in range(i + 1, n):
                H[i, j] = (H[i, j] + u * T[i, j]) % N
    return H


def prepare(i):
    v = []
    w = []
    L = I(1)
    for m, d in factors(i):
        rec = read("adjust" + str(m.bit_length()))
        A, W = map(load, (rec["A"], rec["W"]))
        assert m == I(rec["m"])
        k = 7 * d
        assert A.tolist()[-k:] == eye(k).tolist()
        B = eye(64)
        for t in range(64):
            for j in range(k):
                B[t, 64 - k + j] = -A[t, j] if t < 64 - k else m * (t == 64 - k + j)
        assert not any(mod(B * A, m).entries())
        w.append((m, rev(W)))
        v.append((m, B))
        L *= m**d
    V = merge(v)
    W = rev(reduce_tri(merge(w)))
    assert abs(W.det()) == L and abs(V.det()) == L**7
    for m, d in factors(i):
        rec = read("adjust" + str(m.bit_length()))
        A, T = map(load, (rec["A"], rec["W"]))
        assert not any(mod(V * A, m).entries())
        R, b = T.inv().numer_denom()
        assert not any(mod(W * R, b).entries())
    save(f"rebase{i}", dict(V=rows(V), W=rows(W), gain=str(L)))
    B = reduce_tri(V)
    assert abs(B.det()) == L**7
    for m, d in factors(i):
        A = load(read("adjust" + str(m.bit_length()))["A"])
        assert not any(mod(B * A, m).entries())
    print(
        "index bits",
        L.bit_length(),
        (L**7).bit_length(),
        "sizes",
        max(t.bit_length() for t in W.entries()),
        max(t.bit_length() for t in B.entries()),
        flush=True,
    )
    save(f"rebasedual{i}", rows(B))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    prepare(int(sys.argv[1]))
