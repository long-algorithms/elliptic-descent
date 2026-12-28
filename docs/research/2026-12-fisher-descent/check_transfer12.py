"""Check the tangent square, rank, square class and the factor line independently."""

from flint import nmod_mat
from quartic9 import IJ
from check_reduce2 import K, L, M, read, entries, matrix, unpack, d, q, delta
from tangent12 import check, data


def products():
    return [
        [L(K(*x[:2]), K(*x[2:])) for x in col]
        for col in read("pair9_12_2_0") + read("pair9_12_2_1")
    ]


def factor():
    B, C, D, z = [
        M(*[L(*[K(*t) for t in pair]) for pair in x])
        for x in read("fixed2_12")["factor"]
    ]
    assert D == B * B - 4 * C and z != 0
    return D


def exact(S, gamma, R, D):
    assert len(R) == len(S) == 10 and all(len(col) == 8 for col in S)
    for l in range(8):
        assert (
            sum(
                (1 + (i != j)) * (r * M(c[l]) - gamma[i] * gamma[j] * M(c[l].bar()))
                for (i, j), r, c in zip(IJ, R, S, strict=True)
            )
            == 0
        )
    H = matrix(R)
    a = H[0][0]
    ell = H[0]
    disc = ell[1] * ell[1] - a * H[1][1]
    assert a != 0 and disc != 0
    u = (disc / D).sqrt()
    assert u != 0 and u * u * D == disc
    Z = [(ell[1] * ell[j] - a * H[1][j]) / (D * u) for j in range(4)]
    assert Z[0] == 0 and Z[1] == u
    for i, j in IJ:
        assert a * H[i][j] == ell[i] * ell[j] - D * Z[i] * Z[j]
    return ell, Z


def line(S, gamma, R, D, t, p=1289):
    # Use the full product map, not the minor linearization.
    r, u, v = t
    basis = [1, r, u, r * u, v, r * v, u * v, r * u * v]

    def red(x):
        return (
            sum(
                b * int(a.numerator) * pow(int(a.denominator), -1, p)
                for a, b in zip(entries(M(x)), basis, strict=True)
            )
            % p
        )

    assert (r * r - d) % p == (u * u - red(q)) % p == (v * v - red(delta)) % p == 0
    A = nmod_mat(
        [[(1 + (i != j)) * red(c[k]) for (i, j), c in zip(IJ, S)] for k in range(8)], p
    )
    RR = list(map(red, R))
    g = list(map(red, gamma))
    for k in range(8):
        assert (
            sum(
                (1 + (i != j)) * (val * red(c[k]) - g[i] * g[j] * red(c[k].bar()))
                for (i, j), val, c in zip(IJ, RR, S)
            )
            % p
            == 0
        )
    H = nmod_mat(matrix(RR), p)
    disc = int(H[0, 1] * H[0, 1] - H[0, 0] * H[1, 1])
    assert disc and H[0, 0]
    N, k = H.nullspace()
    assert k == 2
    Y = nmod_mat([[N[i, j] for j in range(2)] for i in range(4)], p)
    U, n = A.nullspace()
    assert n == 2

    def binary(j):
        Q = Y.transpose() * nmod_mat(matrix([U[i, j] for i in range(10)]), p) * Y
        return [int(Q[0, 0]), int(2 * Q[0, 1]), int(Q[1, 1])]

    f, g = map(binary, [0, 1])
    res = int(nmod_mat([f + [0], [0] + f, g + [0], [0] + g], p).det())
    assert res and red(D) and pow(red(D) * disc, (p - 1) // 2, p) == 1
    return res, pow(disc, (p - 1) // 2, p)


def run():
    S = products()
    _, gamma = check(read("conic_point12"), data())
    R = list(map(unpack, read("rank_two12")))
    D = factor()
    ell, Z = exact(S, gamma, R, D)
    print("All eight products and the rank-two decomposition verified", flush=True)
    results = []
    for r, b in [(317, 134), (972, 527)]:
        for u in [b, 1289 - b]:
            for e in [592, 697] if r == 317 else [620, 669]:
                results.append(line(S, gamma, R, D, (r, u, e)))
    assert any(k == 1288 for _, k in results)
    print("Resultants and discriminant characters", results)
    for p0, t in [(151, (142, 7, 99)), (179, (14, 129, 2)), (211, (28, 6, 28))]:
        res, k = line(S, gamma, R, D, t, p0)
        assert k == p0 - 1
        print("Additional prime", p0, "resultant", res)
    return R, D, ell, Z


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
