"""Recover the action of the multiplier order directly from sixteen integral polar forms."""

from flint import fmpq_mat as R, fmpz_mat as Z, fmpz as I
from block_reduce11 import read, save, rows
from short11 import dual
from primeblock11 import eye
import sys


def forms(i):
    G = []
    for j in range(4):
        for r in read(f"polar_{i}_{j}"):
            assert len(r) == 2080
            T = Z(64, 64)
            it = iter(r)
            for a in range(64):
                for b in range(a, 64):
                    T[a, b] = T[b, a] = next(it)
            assert all(T[a, a] % 2 == 0 for a in range(64))
            G.append(T)
    assert len(G) == 16
    return G


def run(i):
    G = forms(i)
    A = G[0]
    E = Z([T.tolist()[0] for T in G]).transpose()
    S = R(E.tolist()[:16]).inv()
    P = R(A).inv() * R(E)
    B = [R((R(T) * P).tolist()[:16]) for T in G]
    C = []
    for j in range(16):
        Y = R([[M[t, j] for t in range(16)] for M in B]) * S.transpose()
        C.append(Y.entries())
    L, H = dual(R(C))
    J = [Z(16, 16, r) for r in H.tolist()]
    D = Z(
        [
            [
                sum(x * y for x, y in zip(a.entries(), b.transpose().entries()))
                for b in J
            ]
            for a in J
        ]
    )
    print("disc", D.det(), flush=True)
    print("value action", max(x.bit_length() for x in H.entries()), flush=True)
    X = Z([g.entries() for g in G])
    Ainv = R(A).inv()
    res = []
    for j, U in enumerate(J):
        T, q = (Ainv * R(Z(64, 64, (Z([U.tolist()[0]]) * X).entries()))).numer_denom()
        Y = q * (U * X)
        for g, r in zip(G, Y.tolist(), strict=True):
            assert g * T == Z(64, 64, r)
        print(
            "operator",
            j,
            "den",
            q,
            "bits",
            max(x.bit_length() for x in T.entries()),
            flush=True,
        )
        res.append([str(q), [str(x) for x in T.entries()]])
    save(f"order_action{i}", dict(variables=res, values=rows(H), disc=str(D.det())))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run(int(sys.argv[1]))
