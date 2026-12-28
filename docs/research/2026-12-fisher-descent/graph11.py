"""Staged basis reduction on the integral points of a rational graph."""

from flint import fmpz_mat as Z, fmpq_mat as R
from short11 import select
from quartic11 import bits


def reduce_graph(P, width=128):
    """Return an integral row basis of the saturated span of [I P]."""
    X, d = P.numer_denom()
    n = P.nrows()
    I = Z([[int(i == j) for j in range(n)] for i in range(n)])
    H = Z(Z((I * d).tolist() + X.transpose().tolist()).hnf().tolist()[:n])
    assert all(H[i, i] > 0 and all(H[i, j] == 0 for j in range(i)) for i in range(n))
    # Solve d H^(-T), reducing each completed row against previous rows.
    A = Z(n, n)
    for j in range(n):
        for i in range(j, -1, -1):
            z = (d if i == j else 0) - sum(
                A[j, k] * H[i, k] for k in range(i + 1, j + 1)
            )
            assert not z % H[i, i]
            A[j, i] = z // H[i, i]
        for i in range(j - 1, -1, -1):
            c = (A[j, i] + A[i, i] // 2) // A[i, i]
            for k in range(i + 1):
                A[j, k] -= c * A[i, k]
    b = [A[i, i].bit_length() - 1 for i in range(n)]
    count = max(1, (max(b) + width - 1) // width)
    print("graph", n, P.ncols(), d.bit_length(), count, flush=True)
    for j in range(1, count + 1):
        shift = [(count - j) * k // count for k in b]
        avg = sum(k - l for k, l in zip(b, shift)) // n
        T = Z(
            [
                [
                    (x << max(0, 224 - avg)) >> (l + max(0, avg - 224))
                    for l, x in zip(shift, r)
                ]
                for r in A.tolist()
            ]
        )
        _, U = T.lll(delta=0.89, transform=True)
        assert abs(U.det()) == 1
        A = U * A
    A, U = A.lll(transform=True)
    assert abs(U.det()) == 1
    Y = (A * X) / d
    assert d * Y == A * X
    W = Z([a + b for a, b in zip(A.tolist(), Y.tolist(), strict=True)])
    G, U = W.lll(transform=True)
    assert abs(U.det()) == 1 and U * W == G
    return G


def basis(T, pivots, F, u):
    n = len(T)
    cols = pivots + [j for j in range(len(T[0])) if j not in pivots]
    assert len(pivots) == n and all(
        T[i][pivots[j]] == int(i == j) for i in range(n) for j in range(n)
    )
    e = [F(u([int(i == j) for j in range(8)])) for i in range(8)]
    P = R([[x for j in cols[n:] for x in (r[j] * c).coords()] for r in T for c in e])
    W = reduce_graph(P)

    def decode(r):
        V = [F(u(r[t : t + 8])) for t in range(0, len(r), 8)]
        return [V[cols.index(j)] for j in range(len(cols))]

    out = select([decode(r) for r in W.tolist()], n)
    print("selected", bits(out), flush=True)
    return out
