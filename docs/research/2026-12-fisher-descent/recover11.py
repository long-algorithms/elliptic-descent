"""Recover the entry 12 auxiliary point from the rational restriction. Discovery only."""

from wedge11 import *
from point11 import lift
from math import isqrt
from cypari2 import Pari


def rational(C, k):
    gp = Pari()
    gp.allocatemem(512 * 1024**2, silent=True)

    def mat(A):
        return gp.matrix(A.nrows(), A.ncols(), [int(x) for x in A.entries()])

    # Discovery hints only, in a dedicated PARI process.
    for p in map(int, read("factors11_12")):
        if p > 1000:
            assert gp.ispseudoprime(p)
            gp.addprimes(p)
    adj = Z(mat(C).matadjoint().python())
    J = Z([row + [0] for row in adj.tolist()] + [[0, 0, 0, k]])
    J = prim(R(J))
    print("rational solve", bits(J), flush=True)
    h = mat(J).qfsolve()
    assert h.type() in ("t_MAT", "t_COL")
    B = Z(gp.Mat(h).python()).transpose().lll()
    assert B * J * B.transpose() == Z(B.nrows(), B.nrows())
    w = B.tolist()[0]
    x = Z([w[:3]])
    if not w[3]:
        return x * adj, Z(1, 3)
    U = Z(x.transpose().hnf(transform=True)[1].tolist()[1:]).lll()
    assert U * x.transpose() == Z(2, 1)
    G = U * C * U.transpose()
    d = isqrt(-int(G.det()) // k)
    assert -int(G.det()) == k * d * d
    X = Z([U.tolist()[0]])
    Y = Z([U.tolist()[1]])
    return Y * int(G[0, 0]) - X * int(G[0, 1]), X * d


def run():
    doc = read("wedge11_12")
    T = matrix(doc["T"])
    A = [Z(24, 24, list(map(int, row))) for row in doc["A"]]
    D = integral(matrix(read("overQ11_0")))
    assert D.rank() == 3 and all(D * a * D.transpose() == Z(3, 3) for a in A[1:])
    C = prim(R(D * A[0] * D.transpose()))
    assert C.det()
    k = -42697082055
    x, y = rational(C, k)
    assert x * C * y.transpose() == Z(
        1, 1
    ) and x * C * x.transpose() + y * C * y.transpose() * k == Z(1, 1)
    E = basis(12)
    r = T * three(action(E[1], E)) * T.inv()
    X = prim(R(x * D) + R(y * D) * r)
    assert X.rank() == 1 and all(X * a * X.transpose() == Z(1, 1) for a in A)
    save("zero11_12", pack(R(X).tolist()))
    lift(12)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run()
