"""Construct the model-two sections and recover their pencil from even products."""

from compact11 import convert
from quartic11 import inputs, elimination, pack, mul, join, save, IJ
from fixed11 import setup
from graph11 import basis
import argparse


def project(i):
    F, U, V, A, B, S, k = convert(*inputs(i, 2))
    _, u, _ = setup(i, 2)
    e = [[F(int(a == b)) for b in range(4)] for a in range(4)]
    ker, solve = elimination([mul(B, x, V) for x in e] + [mul(S, x, U) for x in e])
    assert not ker
    T = [x + solve(mul(A, x, U))[:4] for x in e]
    W = basis(T, [0, 1, 2, 3], F, u)
    cols = [join(mul(W[j][:4], W[l][:4], U), mul(W[j][4:], W[l][4:], V)) for j, l in IJ]
    P, _ = elimination(cols)
    print("even kernel", len(P), flush=True)
    assert len(P) == 2
    pivots = [
        next(j for j in range(10) if all(P[t][j] == int(t == h) for t in range(2)))
        for h in range(2)
    ]
    Q = basis(P, pivots, F, u)
    save(f"basis11_{i}_2", dict(basis=pack(W), pencil=pack(Q)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("row", type=int, choices=(12, 16))
    project(p.parse_args().row)
