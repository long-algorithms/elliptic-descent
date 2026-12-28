"""Reproduce the two successive trace restrictions with PARI.
Requires the cached initial rational subspace and field basis.
This is discovery code. The independent checker uses neither.
"""

from check_reduce2 import K, L, M, Q, read, inputs, verify, entries, congruence
from check_plane2 import check
from rebuild_reduce2 import integral, Z, R
from cypari2 import Pari
from math import gcd
import json

p = Pari()
p.allocatemem(512 * 1024**2, silent=True)
for l in [
    1249338306145726421857,
    206253114990847763081202284111243297675789,
    6656483,
    7884004440166457,
]:
    assert p.isprime(l)
    p.addprimes(l)


def par(G):
    return p.matrix(G.nrows(), G.ncols(), [int(x) for x in G.entries()])


def bordered(F, t, sign):
    n = F.nrows()
    d = int(F.det())
    a = int(par(F).matadjoint()[0, 0])
    g = gcd(a, d)
    u = abs(d // g)
    q = (-a // g) % u + t * u
    v = -sign * pow(d // g, -1, q) % q
    b = int(p.sqrt(p.Mod(v, q)).lift())
    c = (sign + b * b * (d // g)) // q
    h = (g * q + a) // d
    A = Z(
        [[int(x) for x in row] + [int(i == 0), 0] for i, row in enumerate(F.tolist())]
        + [[int(i == 0) for i in range(n)] + [h, b], [0] * n + [b, c]]
    )
    assert int(A.det()) == sign * g
    return A


def ker(F):
    return Z(p.matkerint(par(F)).python())


def prim(F):
    return ker(ker(F.transpose()).transpose())


def isotropic(G):
    H = par(G)
    U = H.qfsolve()
    if U.type() == "t_COL":
        U = p.Mat(U)
    assert U.type() == "t_MAT"
    assert U.mattranspose() * H * U == p.matrix(U.ncols(), U.ncols())
    return Z(U.python())


def reduce(X, J):
    W = ker(X.transpose() * J)
    V = W.transpose() * J * W
    inds = [int(t) - 1 for t in par(V).matindexrank()[1]]

    B = Z([[row[i] for i in inds] for row in W.tolist()])
    return B, B.transpose() * J * B


def intersect(A):
    X = isotropic(A)
    return Z(X.tolist()[:-2]) * ker(Z(X.tolist()[-2:]))


def solve(Y):
    S = prim(intersect(bordered(Y, 183, -1)))
    assert S.ncols() == 4
    B, W = reduce(S, Y)
    Q = intersect(bordered(W, 118, 159))
    S = prim(Z([a + b for a, b in zip(S.tolist(), (B * Q).tolist())]))
    assert S.ncols() == 5 and S.transpose() * Y * S == Z(5, 5)
    return S


def run():
    _, B = verify(*inputs())
    T = [[L(*[K(*v) for v in x]) for x in row] for row in read("transfer_basis12")]
    directions = [[M(t) * y for t in row] for row in T for y in (M(1), M(0, 856047))]
    H = congruence(B, directions)
    F, G = [integral(R([[entries(a)[j] for a in row] for row in H]))[0] for j in (4, 5)]
    Z1 = Z(read("rational14_12"))
    assert Z1.rank() == 14 and Z1.transpose() * F * Z1 == Z(14, 14)
    S = Z1 * solve(Z1.transpose() * G * Z1)
    data = [
        [sum(a * t for a, t in zip(v, col)).save() for v in zip(*directions)]
        for col in S.transpose().tolist()
    ]
    check(B, data)
    print("Reproduced archive", data == read("plane2_12"))
    with open("plane2_replay.json", "w") as f:
        json.dump(data, f)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
