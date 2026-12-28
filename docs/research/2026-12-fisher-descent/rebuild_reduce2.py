"""Reconstruct the change of coordinates from the recorded modulus and basis.
The output may depend on LLL choices. Use check_reduce2.py for exact verification.
"""

from check_reduce2 import (
    K,
    L,
    M,
    Q,
    basis,
    delta,
    d,
    entries as coords,
    matrix,
    unpack,
    read,
    q,
)
from math import lcm, gcd
from flint import fmpz_mat as Z, fmpq_mat as R, nmod_mat
import mpmath as mp
import json

mp.mp.prec = 1800
A = matrix(list(map(unpack, read("short_comp_12")["quad"])))
V = [unpack([int(i == j) for i in range(8)]) for j in range(8)]


def combi(V, c):
    return sum(x * y for x, y in zip(V, c, strict=True))


def log(*x):
    print(*x, flush=True)


def integral(m):
    den = lcm(*(int(x.denominator) for x in m.entries()))
    g = gcd(*(int(x * den) for x in m.entries()))
    return Z(m.nrows(), m.ncols(), [int(x * den) // g for x in m.entries()]), Q(g, den)


def hnf(X):
    H = X.hnf()
    return Z([r for r in H.tolist() if any(r)])


def HnfDual(X, n):
    b = X.nrows()
    A = Z(
        [[int(x) % n for x in row] for row in X.transpose().tolist()]
        + [[n * int(i == j) for j in range(b)] for i in range(b)]
    )
    log("start HNF", b)
    H = hnf(A)
    B = R(H).inv().transpose() * n
    assert all(q.denominator == 1 for q in B.entries())
    return Z([[q.numerator for q in row] for row in B.tolist()])


def dual(X):
    G, g = integral(X)
    H = hnf(G.transpose())
    log("hnf", max(x.bit_length() for x in H.entries()))
    U = R(H).inv().transpose() / g
    T = U * X
    assert all(x.denominator == 1 for x in T.entries())
    return U, Z([[x.numerator for x in row] for row in T.tolist()])


def ev(x, s):
    if type(x) == M:
        return ev(x.a, s) + s[2] * ev(x.b, s)
    if type(x) == L:
        return ev(x.a, s) + s[1] * ev(x.b, s)
    if type(x) == K:
        return ev(x.a, s) + s[0] * ev(x.b, s)
    return mp.mpf(int(x.numerator)) / int(x.denominator)


signs = []
for r in [mp.sqrt(d), -mp.sqrt(d)]:
    for e in [1, -1]:
        for h in [1, -1]:
            signs.append([r, e * mp.sqrt(ev(q, [r])), h * mp.sqrt(ev(delta, [r]))])


def lg(x):
    return int(mp.log(abs(x), 2))


def IR(G, h=1500):
    u = mp.power(2, h - max(lg(x) for x in G if x))
    return Z(
        [
            [int(mp.nint((G[i, j] + G[j, i]) * u)) for i in range(G.cols)]
            for j in range(G.rows)
        ]
    )


def block(U):
    V = basis
    return [[combi(V, row[4 * i : 4 * i + 4]) for i in range(4)] for row in U.tolist()]


def prodmat(A, X):
    T = [[sum(B * M(x[i]) for i, B in enumerate(row)) for row in A] for x in X]
    return [[sum(a * M(b) for a, b in zip(row, y)) for y in X] for row in T]


def rows(A):
    return R([coords(a) for row in A for a in row])


def first():
    bb = basis
    Y, g = integral(
        R([[x for a in row for x in coords(a * M(v))] for row in A for v in bb])
    )
    m = int(read("reduce2_12")["modulus"])
    H = HnfDual(Y, m)
    w = [1, 2**20, 2**40, 2**40] * 4
    C = Z([[v * x for v, x in zip(row, w)] for row in H.tolist()]).lll()
    U = Z([[v // x for v, x in zip(row, w)] for row in C.tolist()])
    log("reduced initial")
    X = block(U)
    F = prodmat(A, X)
    Z0 = [[a / M(m * m) for a in row] for row in F]
    data = rows(Z0)
    return U, data


def gram(data):

    G = mp.zeros(16, 16)
    for s in signs:
        # Nonzero eigenvalues; absolute value detects the common nullspace at each place
        W = [ev(c, s) for c in V]
        H = mp.matrix(
            [
                [
                    sum(
                        ev(r, s) * v
                        for r, v in zip([data[16 * i + j, h] for h in range(8)], W)
                    )
                    for j in range(16)
                ]
                for i in range(16)
            ]
        )
        E, P = mp.eigsy(H)
        G += P * mp.diag([abs(y) for y in E]) * P.T
    return IR(G)


def basisM(data):
    U, C = dual(data.transpose())
    return [Z(16, 16, row) for row in C.tolist()]


def radical(X, p):
    W = nmod_mat([[int(x) % p for x in row] for Y in X for row in Y.tolist()], p)
    N, k = W.nullspace()
    return Z([[int(N[j, i]) for j in range(16)] for i in range(k)]) if k else None


def step(F, p):
    U = radical(F, p)
    if U == None:
        return
    V = U.transpose()
    X = [U * G * V for G in F]
    W = nmod_mat([[int(x // p) % p for x in row] for Y in X for row in Y.tolist()], p)
    N, k = W.nullspace()
    if not k:
        return
    Y = Z([[int(N[j, i]) for j in range(U.nrows())] for i in range(k)]) * U
    H = hnf(Z(Y.tolist() + [[p * int(i == j) for i in range(16)] for j in range(16)]))
    assert int(H.det()) == p ** (16 - k)
    return H, k


def stages(F):
    I = Z([[int(i == j) for i in range(16)] for j in range(16)])
    X = R(I)
    primes = [
        2,
        3,
        5,
        7,
        13,
        19,
        29,
        43,
        71,
        73,
        83,
        89,
        97,
        173,
        251,
        281,
        401,
        743,
        4019,
        14851,
        15149,
        19121,
        23059,
        24799,
        49787,
        203659,
        381817,
    ]
    for p in primes:
        r = 0
        for _ in range(30):
            res = step(F, p)
            if res is None:
                break
            H, k = res
            X = R(H) * X / p
            F = [(H * G * H.transpose()) / (p * p) for G in F]
            r += k
        if r:
            log("sat", p, r)

    return X


def contract(X, F):
    return R(
        [
            ((X * R(16, 16, row) * X.transpose()).entries())
            for row in F.transpose().tolist()
        ]
    ).transpose()


def select(A):
    basis = []
    piv = []
    chosen = []
    for i, z in enumerate(A):
        x = z[:]
        for row, j in zip(basis, piv):
            x = [a - x[j] * b for a, b in zip(x, row)]
        if all(v == 0 for v in x):
            continue
        j = next(j for j, v in enumerate(x) if v != 0)
        piv.append(j)
        basis.append([v / x[j] for v in x])
        chosen.append(i)
        if len(basis) == 4:
            return chosen
    raise ValueError


def small():
    U, F = first()
    G = gram(F)
    log("gram")
    X = stages(basisM(F))
    g, _ = integral(X * R(G) * X.transpose())
    red, T = g.lll(transform=True, rep="gram", gram="exact")
    X = R(T) * X
    Y = contract(X, F)
    log("contracted", max(a.numerator.bit_length() for a in Y.entries()))
    Z1, _ = integral(X * R(U))
    indices = select(block(Z1))
    print("indices", indices)
    C = R([(X * R(U)).tolist()[j] for j in indices])
    W = [
        [combi(V, row) for row in [Y.tolist()[j * 16 + k] for k in indices]]
        for j in indices
    ]

    doc = read("reduce2_12")
    result = [[str(x) for x in row] for row in C.tolist()]
    with open("reduced_replay.json", "w") as stream:
        json.dump(
            dict(
                change=result,
                quad=[
                    [str(v) for v in coords(W[i][j])]
                    for i in range(4)
                    for j in range(i, 4)
                ],
            ),
            stream,
        )
    print(
        "Reproduced archived change",
        result == read("change2_12_0") + read("change2_12_1"),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    small()
