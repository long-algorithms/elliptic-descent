"""Extend the variable and value lattices to modules over the ring of integers."""

from fieldaction import forms, read, save, rows, R, Z, I, eye, sys
from flint import fmpq as Q
from shrink11 import hnf, profile
from math import prod
from shorten_system import adjust


def rational(y):
    return R(Z([list(map(I, r)) for r in y["Y"]])) / I(y["den"])


def pair(A):
    G, d = A.numer_denom()
    return dict(Y=rows(G), den=str(d))


def lift(T, n):
    A, m = T.numer_denom()
    G = Z(
        [
            w
            for j in range(n)
            for v in A.tolist()
            for w in [[a % m for a in v[j * n : j * n + n]]]
        ]
        + (m * eye(n)).tolist()
    )
    H = hnf(G).lll()
    assert H.nrows() == n
    V = R(H) / m
    assert V.inv().numer_denom()[1] == 1
    print("module", n, "gain", 1 / V.det(), "den", m, flush=True)
    return V


def run(i):
    s = read(f"order_action{i}")
    O = rational(read(f"pari_order{i}"))
    T = O * R([[Q(I(z), I(q)) for z in r] for q, r in s["variables"]])
    A = O * R(Z([list(map(I, r)) for r in s["values"]]))
    U = lift(R([R(64, 64, r).transpose().entries() for r in T.tolist()]), 64)
    V = lift(R([R(16, 16, r).transpose().entries() for r in A.tolist()]), 16)
    L = V.transpose().inv()
    S = U.transpose().inv()
    print("verify", flush=True)
    for v, w in zip(T.tolist(), A.tolist()):
        assert (S * R(64, 64, v) * U.transpose()).numer_denom()[1] == 1
        assert (L * R(16, 16, w) * V.transpose()).numer_denom()[1] == 1
    F = forms(i)
    X = L * R([(U * R(g) * U.transpose()).entries() for g in F])
    H, q = X.numer_denom()
    assert q == 1
    G = [Z(64, 64, r) for r in H.tolist()]
    assert all(not g[j, j] % 2 for g in G for j in range(64))
    print("polar bits", prod(profile(G)).bit_length(), flush=True)
    J, D, B = adjust(G)
    b = R(J) * L
    y = R(D) * S
    assert b.numer_denom()[1] == 1 and y.numer_denom()[1] == 1
    assert b * R([g.entries() for g in F]) == R(
        [(y.transpose() * R(g) * y).entries() for g in B]
    )
    save(
        f"integral_system{i}",
        dict(dual=pair(y), change=pair(b), forms=rows(Z([g.entries() for g in B]))),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run(int(sys.argv[1]))
