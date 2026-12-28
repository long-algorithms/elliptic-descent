"""Combine the large radical lattices and the small-prime steps in one triangular change."""

from block_reduce11 import (
    data,
    null,
    read,
    save,
    load,
    rows,
    Z,
    I,
    hnf,
    modulus,
    mod,
    test,
)
from primeblock11 import eye
from math import prod


def lower(A):
    return Z([r[::-1] for r in hnf(Z([r[::-1] for r in A.tolist()])).tolist()[::-1]])


def extra(W, F, m):
    try:
        U = null(W, m)
        assert U.nrows()
        T = Z([r for a in F for r in (U * a * U.transpose()).tolist()])
        assert not any(mod(T, m).entries())
        V = null(T / m, m)
    except ValueError as e:
        kind, g = e.args[0]
        assert kind == "split" and g.gcd(m // g) == 1 and 1 < g < m and m % g == 0
        return extra(W, F, g) + extra(W, F, m // g)
    print("extra", m.bit_length(), U.nrows(), V.nrows(), flush=True)
    if V.nrows() == 0:
        return []
    B = mod(V * U, m)
    H = lower(Z(B.tolist() + (eye(64) * m).tolist()))
    assert prod(H[i, i] for i in range(64)) == m ** (64 - V.nrows())
    return [(m, H)]


def combine(A, stem="checkedjoin16", center=False):
    M = prod(m for m, _ in A)
    n = 64
    H = Z(n, n)
    for m, K in A:
        assert m.gcd(M // m) == 1
        assert all(
            K[i, i] > 0
            and not m % K[i, i]
            and all(K[i, j] == 0 for j in range(i + 1, n))
            for i in range(n)
        )
    pre = [(M // m) * pow(M // m, -1, m) for m, _ in A]
    for i in range(n):
        H[i, i] = prod(K[i, i] for _, K in A)
        for j in range(i):
            H[i, j] = (
                sum(t * (H[i, i] // K[i, i]) * K[i, j] for t, (m, K) in zip(pre, A)) % M
            )
    if center:
        # Unimodular operations on earlier rows keep the CRT lattice.
        for i in range(n):
            for j in range(i - 1, -1, -1):
                q = (H[i, j] + H[j, j] // 2) // H[j, j]
                if q:
                    for k in range(j + 1):
                        H[i, k] -= q * H[j, k]
    L = Z(n, n)
    for k in range(n):
        for t in range(k, -1, -1):
            z = M * (k == t) - sum(L[k, b] * H[b, t] for b in range(t + 1, k + 1))
            assert z % H[t, t] == 0
            L[k, t] = z // H[t, t]
    assert L * H == eye(n) * M
    gain = prod(L[i, i] for i in range(n))
    assert gain == prod(m**n // prod(K[i, i] for i in range(n)) for m, K in A)
    print("total", M.bit_length(), gain.bit_length(), flush=True)
    save(stem, dict(M=str(M), basis=rows(H), inverse=rows(L), gain=str(gain)))
    return H, M


def main():
    F = data(16)
    W = load(read("wblock16"))
    r = read("join16")
    A = [(I(r["M"]), load(r["basis"]))]
    for j in [3, 1, 0]:
        A += extra(W, F, modulus(j))
    A += [(I(m), lower(load(K))) for m, K in read("checkedprimes16")]
    H, M = combine(A)
    test(H, M)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    main()
