"""Normalize a ternary quadratic lattice through exterior squares."""

from local11 import *
from trace11 import pack, save
from itertools import combinations
from math import gcd


def comb(v, E):
    return sum((x * t for t, x in zip(v, E, strict=True)), type(E[0])(0))


def prim(X):
    Z0 = X.numer_denom()[0]
    return Z0 / gcd(*(int(x) for x in Z0.entries()))


def bits(X):
    return max(v.bit_length() for v in X.entries())


def three(P):
    return R(
        [
            ([0] * (8 * i)) + r + ([0] * (16 - 8 * i))
            for i in range(3)
            for r in P.tolist()
        ]
    )


def det3(H):
    (a, b, c), (_, d, e), (_, _, f) = H
    return a * (d * f - e * e) + b * (c * e - b * f) + c * (b * e - c * d)


def algebra(i):
    E = basis(i)
    O = matrix(read(f"ob11_{i}"))
    ZK = [comb(r, E) for r in O.tolist()]
    table = [integral(O * action(y, E) * O.inv()) for y in ZK]
    return E, O, ZK, table


def normrows(i):
    W, L, F = verify(i)
    E, O, ZK, table = algebra(i)
    C = L.inv().transpose()
    w = comb(C.tolist()[0], E)
    B = prim(R([flatten(comb(r, E) / w) for r in C.tolist()]) * O.inv())
    print("ideal", bits(B), B.det().bit_length(), flush=True)

    def mult(v):
        return sum((m * t for m, t in zip(table, v)), Z(8, 8))

    def dot(v, w):
        return (Z([v]) * mult(w)).entries()

    H = [
        [(Z([[f[j, k] for f in F]]) * B).entries() for k in range(3)] for j in range(24)
    ]
    h0 = [[comb(row, ZK) for row in t] for t in H[:3]]
    D = det3(h0)
    assert D != 0
    # Lattice of wedges of the pairings with the first three basis elements.
    P = []
    for a, b in combinations(H, 2):
        out = []
        for j, k in ((1, 2), (2, 0), (0, 1)):
            out.extend([x - y for x, y in zip(dot(a[j], b[k]), dot(a[k], b[j]))])
        P.append(out)
    V = lattice(Z(P))
    print("wedges", bits(V), flush=True)
    # The inverse value ideal consists of y such that y times each generator is integral.
    J = lattice(Z([r for v in B.tolist() for r in mult(v).transpose().tolist()]))
    K = R(J).inv().transpose()
    U, d = K.numer_denom()
    T = lattice(
        Z(
            [
                r
                for v in U.tolist()
                for r in (R(V) * three(mult(v))).numer_denom()[0].tolist()
            ]
        )
    )
    T = T.lll()
    print("lattice", bits(T), d.bit_length(), flush=True)

    def eval0(v, k):
        return [comb(v[a : a + 8], ZK) for a in range(0, 24, 8)]

    rows = [eval0(v, 0) for v in T.tolist()]
    Y = [[sum(t * x for x, t in zip(r, col)) for col in h0] for r in rows]
    cols = []
    for j, v in enumerate(rows):
        for k in range(j + 1):
            cols.append(flatten(sum(a * b for a, b in zip(v, Y[k]))))
    print("products", len(cols), flush=True)
    G = R(cols) * action(type(D)(1) / (D * d * d), E)
    check = G * O.inv()
    print("integrality", check.numer_denom()[1], flush=True)
    assert check.numer_denom()[1] == 1

    def sym(v):
        A = Z(24, 24)
        n = 0
        for j in range(24):
            for k in range(j + 1):
                A[k, j] = A[j, k] = v[n]
                n += 1
        return A

    A = [sym(prim(R([v])).entries()) for v in G.transpose().tolist()]
    print("transfer", bits(A[7]), A[7].det().bit_length(), flush=True)
    save(
        f"wedge11_{i}",
        dict(
            T=pack((R(T) * three(O)).tolist()),
            A=[[str(t) for t in m.entries()] for m in A],
        ),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    normrows(int(sys.argv[1]))
