"""Alternate variable and equation reductions on the small integral systems."""

from block_reduce11 import read, save, rows, load, I, Z
from primeblock11 import eye
import sys


def norm(F):
    return sum(x * x for T in F for x in T.entries())


def adjust(F):
    G = [Z(64, 64, T.entries()) for T in F]
    R, S = eye(16), eye(64)
    for j in range(50):
        print(
            "balance",
            j,
            norm(G).bit_length(),
            max(x.bit_length() for g in G for x in g.entries()),
            flush=True,
        )
        start = norm(G)
        X = Z([g.entries() for g in G])
        A = X * X.transpose()
        _, B = A.lll(rep="gram", transform=True)
        assert abs(B.det()) == 1
        H = [Z(64, 64, r) for r in (B * X).tolist()]
        if norm(H) < norm(G):
            R = B * R
            G = H
        M = sum((T * T for T in G), Z(64, 64))
        _, U = M.lll(rep="gram", transform=True)
        assert abs(U.det()) == 1
        H = [U * T * U.transpose() for T in G]
        if norm(H) < norm(G):
            S = U * S
            G = H
        if norm(G) >= start:
            break
    assert abs(R.det()) == abs(S.det()) == 1
    Y, q = S.transpose().inv().numer_denom()
    assert q == 1
    X = R * Z([g.entries() for g in F])
    for t, T in enumerate(G):
        assert (Y.transpose() * T * Y).entries() == X.tolist()[t]
    return R, Y, G


def run(i):
    r = read(f"reducedsystem{i}")
    F = [Z(64, 64, list(map(I, v))) for v in r["forms"]]
    R, Y, G = adjust(F)
    save(
        f"balanced_system{i}",
        dict(
            dual=rows(Y * load(r["dual"])),
            change=rows(R * load(r["change"])),
            forms=[[str(x) for x in g.entries()] for g in G],
        ),
    )
    for t in range(4):
        save(
            f"polar_{i}_{t}",
            [
                [int(T[a, b]) for a in range(64) for b in range(a, 64)]
                for T in G[4 * t : 4 * t + 4]
            ],
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run(int(sys.argv[1]))
