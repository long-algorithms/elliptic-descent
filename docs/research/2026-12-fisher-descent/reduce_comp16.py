"""Congruence and final scalar reduction of the Fisher 16 octic pencil."""

from math import prod
from flint import fmpq as Q
from third_pencil import det, extend, read
from quartic9 import key, quadratic

d = 288950584484881
K = quadratic(d)
theta = read("theta7_16")
q, delta = [K(*theta[k]) for k in ("q", "delta")]
L = extend(K, q)
M = extend(L, L(delta))

# The coefficient tuple of each coordinate of a row is in this rational basis of L.
basis = [
    L(1),
    L(K(0, 1)),
    L(0, K(1)),
    L(0, K(0, 1)),
]


def unpack(row):
    assert len(row) == 8
    return M(*[L(K(*row[t : t + 2]), K(*row[t + 2 : t + 4])) for t in (0, 4)])


def entries(x):
    return [v for u in (x.a, x.b) for c in (u.a, u.b) for v in (c.a, c.b)]


def matrix(row):
    assert len(row) == 10
    return [[row[key(i, j)] for j in range(4)] for i in range(4)]


def congruence(A, X):
    Y = [[sum(a * M(x[i]) for i, a in enumerate(row)) for row in A] for x in X]
    return [
        [sum(a * M(b) for a, b in zip(row, y, strict=True)) for y in X] for row in Y
    ]


coords = entries
from math import lcm, gcd
from flint import fmpz_mat as Z, fmpq_mat as R, nmod_mat
import mpmath as mp
import json

mp.mp.prec = 1800
A = matrix(list(map(unpack, read("short_comp_16")["quad"])))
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


def first(m):
    bb = basis
    Y, g = integral(
        R([[x for a in row for x in coords(a * M(v))] for row in A for v in bb])
    )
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
        E, P = mp.eighe(H.H * H)
        W = P * mp.diag([mp.sqrt(abs(y)) for y in E]) * P.H
        G += W.apply(mp.re)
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
    primes = SMALL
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
    m = trial_modulus()
    U, F = first(m)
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

    # Decode the final rows independently of select() and verify the actual congruence.
    xrows = [
        [
            sum(a * Q(t) for t, a in zip(row[4 * j : 4 * j + 4], basis)) / L(m)
            for j in range(4)
        ]
        for row in C.tolist()
    ]
    assert det(xrows) != 0 and det(W) != 0 and congruence(A, xrows) == W
    result = dict(
        modulus=str(m),
        change=[[str(v) for v in row] for row in C.tolist()],
        quad=[[str(v) for v in coords(W[i][j])] for i in range(4) for j in range(i, 4)],
    )
    return result
    print("verified all coefficients")


SMALL = [
    2,
    3,
    5,
    7,
    11,
    17,
    23,
    47,
    53,
    59,
    61,
    79,
    83,
    89,
    97,
    1021,
    1153,
    1373,
    1493,
    1583,
    2069,
    5981,
    12899,
    82721,
    271129,
    442271,
]


def split_factors(items):
    from itertools import combinations

    factors = {abs(int(x)) for x in items if abs(x) > 1}
    while True:
        for a, b in combinations(factors, 2):
            g = gcd(a, b)
            if g > 1:
                factors -= {a, b}
                factors |= {a // g, b // g, g}
                factors.discard(1)
                break
        else:
            return sorted(factors)


def trial_modulus():
    P, _ = integral(
        R([[v for a in row for v in coords(a * M(b))] for row in A for b in basis])
    )
    H = hnf(P.transpose()).snf()
    diagonal = [int(H[i, i]) for i in range(16)]
    assert [x.bit_length() for x in diagonal] == [
        1,
        3,
        9,
        10,
        65,
        66,
        76,
        78,
        188,
        190,
        221,
        237,
        1502,
        4112,
        7081,
        7769,
    ]
    m = diagonal[-1]
    for p in SMALL:
        while m % p == 0:
            m //= p
    assert m.bit_length() == 7356
    _, F = first(m)
    den = lcm(*(int(v.denominator) for v in F.entries()))
    large = [x for x in split_factors(diagonal + SMALL + [den]) if x > 10**6]
    assert [x.bit_length() for x in large] == [36, 40, 112, 315, 665, 993, 2600]
    from math import isqrt

    assert all(isqrt(x) ** 2 == x for x in large if x.bit_length() in (315, 993))
    return (
        prod(x for x in large if x.bit_length() in (40, 112, 665, 2600))
        * isqrt(large[3])
        * isqrt(large[5])
    )


def scalar(B):
    z = [B[i][j] for i in range(4) for j in range(i, 4)]
    G = R([[t for a in z for t in coords(a * b)] for b in V])
    U, H = dual(G)
    _, T = (H * H.transpose()).lll(transform=True, rep="gram")
    r = (R(T) * U).tolist()[0]
    c = combi(V, r)
    W = [[a * c for a in row] for row in B]
    assert [x for a in z for x in coords(a * c)] == (T * H).tolist()[0]
    return W, c


def run():
    f = small()
    B = matrix(list(map(unpack, f["quad"])))
    W, c = scalar(B)
    print("rescaled", max(v.numerator.bit_length() for v in rows(W).entries()))
    f["scalar"] = [str(x) for x in coords(c)]
    f["quad"] = [
        [str(v) for v in coords(W[i][j])] for i in range(4) for j in range(i, 4)
    ]
    json.dump(f, open("compressed16_replay.json", "w"))

    print("same as archive", f == read("compressed16"))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
