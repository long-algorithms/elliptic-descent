"""Check the rational restriction, recover a conic point and shorten it."""

from section_field16 import M, K, d, p as gp, entries, read, unpack, congruence, R, Z, Q
from section_field16 import det3
from norm_lat16 import H
from reduce_comp16 import integral, dual
from math import gcd, isqrt
import json


def mat(A):
    return gp.matrix(A.nrows(), A.ncols(), [int(v) for v in A.entries()])


def dim(g):
    return g.type() in ("t_COL", "t_MAT")


def prim(X):
    return X / gcd(*map(int, X.entries()))


def ker(x):
    H, N = x.hnf(transform=True)
    return Z(N.tolist()[x.rank() :]).lll()


def restriction():
    U = [[unpack(x) for x in row] for row in read("norm_sec16")]
    assert len(U) == 3 and all(len(row) == 3 for row in U) and det3(U) != 0
    scale = unpack(read("norm_scale16"))
    assert scale != 0
    J = [[v / scale for v in row] for row in congruence(H, U)]
    assert all(not any(entries(v)[1:]) for row in J for v in row)
    G = integral(R([[entries(v)[0] for v in row] for row in J]))[0]
    assert G.det() != 0 and max(t.bit_length() for t in G.entries()) == 5826
    return U, H, G


def evaluate(x, A, y):
    return sum(u * int(A[i, j]) * v for i, u in enumerate(x) for j, v in enumerate(y))


def rational(A0):
    D = A0.det()
    adj = R(A0).inv() * D
    G = prim(integral(adj)[0])
    # Use the exact adjugate so that the fourth coefficient is d.
    J = Z([[int(a) for a in row] + [0] for row in adj.tolist()] + [[0, 0, 0, d]])
    J = prim(J)
    print("qfsolve", max(x.bit_length() for x in J.entries()), flush=True)
    w = mat(J).qfsolve()
    if not dim(w):
        print("obstruction", str(w)[:120], flush=True)
        return
    if w.type() == "t_MAT":
        w = w[0]
    x = Z([[int(w[i])] for i in range(3)])
    if not w[3]:
        return [K(t) for t in (adj * R(x)).entries()]
    B = ker(x)
    H = B * A0 * B.transpose()
    u = isqrt(-int(H.det()) // d)
    assert d * u * u == -H.det()
    return [
        K(int(b * H[0, 0] - a * H[0, 1]), int(a * u)) for a, b in B.transpose().tolist()
    ]


def short(v):
    V = [unpack([int(i == j) for i in range(8)]) for j in range(8)]
    G = R([[t for x in v for t in entries(x * a)] for a in V])
    U, Z0 = dual(G)
    _, T = (Z0 * Z0.transpose()).lll(transform=True, rep="gram")
    c = sum(x * y for x, y in zip(V, (R(T) * U).tolist()[0]))
    return [z * c for z in v]


def run():
    U, H, G = restriction()
    t = abs(int(G.det()))
    for a in map(int, read("norm_aux16")):
        assert a > 1 and t % a == 0
        while not t % a:
            t //= a
        gp.addprimes(a)
    for a, k in gp.factor(t).python():
        if a > 1000:
            gp.addprimes(a)
    v = rational(G)
    assert v and evaluate(v, G, v) == 0 and any(v)
    z = short([sum(t * M(a) for t, a in zip(col, v)) for col in zip(*U)])
    assert any(a != 0 for a in z) and congruence(H, [z]) == [[M(0)]]
    data = [[str(x) for x in entries(t)] for t in z]
    with open("norm_point16_replay.json", "w") as f:
        json.dump(data, f)
    print("same as archive", data == read("norm_point16"))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
