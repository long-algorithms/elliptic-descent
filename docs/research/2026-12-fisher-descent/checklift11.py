"""Independent check of the transfer, binary determinant class and base locus."""

from quartic11 import read, IJ, flatten, Q
from audit_point11 import check
from local11 import basis
from wedge11 import comb
from trans11 import model
from quartic9 import key
from flint import nmod_mat as Mat


def run():
    E = basis(12)
    N = type(E[0])

    def n(row):
        return comb(list(map(Q, row)) + [Q(0)] * (8 - len(row)), E)

    R = list(map(n, read("rank11_12")))
    assert len(R) == 10
    a, b, c = R[0], R[1], R[4]
    disc = b * b - a * c
    assert disc != 0
    for i in range(2, 4):
        for j in range(i, 4):
            assert -disc * R[key(i, j)] == R[i] * (c * R[j] - b * R[key(1, j)]) + R[
                key(1, i)
            ] * (a * R[key(1, j)] - b * R[j])
    f = list(map(n, read("small_fac11_12_0")[0]))
    u = n(read("small_fx11_12_0")[0][0])
    y = f[6] + E[4] * u
    old = y * y - 4 * (f[7] + E[4] * u * f[9])
    d = (disc / old).sqrt()
    assert d * d * old == disc
    print("verified rank and discriminant", flush=True)
    mat = [[R[key(i, j)] for j in range(4)] for i in range(4)]
    p = 647
    for base in model(12, p, (E[4] * E[4]).a):

        def red(z):
            return (
                sum(
                    int(t.numerator) * pow(int(t.denominator), -1, p) * h
                    for t, h in zip(flatten(z), base)
                )
                % p
            )

        M = Mat([[red(x) for x in row] for row in mat], p)
        K, k = M.nullspace()
        if k != 2:
            continue
        v, w = [[int(K[j, l]) for j in range(4)] for l in range(2)]

        def evaluate(x, r):
            return sum(red(n(t)) * x[i] * x[j] for t, (i, j) in zip(r, IJ)) % p

        T = []
        for r in read("basis11_12_0")["pencil"]:
            a, c = evaluate(v, r), evaluate(w, r)
            b = (evaluate([x + y for x, y in zip(v, w)], r) - a - c) % p
            T.extend([[a, b, c, 0], [0, a, b, c]])
        if Mat(T, p).det():
            print("verified disjoint kernel", p, base, flush=True)
            break
    else:
        raise ValueError
    W = [list(map(n, row)) for row in read("short11_12_0")["W"]]
    G = list(map(n, check()))
    raw = [list(map(n, r)) for r in read("quartic11_12_0")["products"]]

    def star(z):
        return N(z.a.bar())

    assert all(z.b == 0 for r in W + raw for z in r)
    H = [
        [
            sum(W[i][j] * sum(mat[i][h] * W[h][k] for h in range(4)) for i in range(4))
            for j in range(4)
        ]
        for k in range(4)
    ]
    t = [sum(g * star(x) for g, x in zip(G, r)) for r in zip(*W)]
    for l in range(8):
        assert sum(
            H[i][j] * raw[key(i, j)][l] for i in range(4) for j in range(4)
        ) == sum(
            t[i] * t[j] * star(raw[key(i, j)][l]) for i in range(4) for j in range(4)
        )
    print("all eight original products verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run()
