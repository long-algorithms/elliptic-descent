"""Recover the binary norm reduction. Compare the outputs to the certificates."""

from section_field16 import *
from comp_tangent16 import data
from conic_lat16 import om
from reduce_comp16 import dual, R, Z, hnf, integral, rows, ev, signs, SMALL
from math import lcm, isqrt


def inv(A):
    a, b = A[0]
    _, c = A[1]
    d = a * c - b * b
    return [[c / d, -b / d], [-b / d, a / d]]


def base():
    U, _, _ = data()
    X = [[M(a.bar()) for a in row] for row in U]
    R0 = matrix(list(map(unpack, read("transfer_comp16"))))
    return X, congruence(R0, X)


def save(X, n):
    json.dump(
        [[[str(t) for t in entries(v)] for v in row] for row in X],
        open(n + ".json", "w"),
    )


def load(n):
    return [list(map(unpack, row)) for row in read(n)]


def diag(X):
    Y = rows(X)
    den = lcm(*(int(t.denominator) for t in Y.entries()))
    w = den
    small = []
    for a in SMALL + [35094717199, 1181]:
        n = 0
        while w % a == 0:
            n += 1
            w //= a
        if n:
            small.append((a, n))
    print(
        "sizes",
        max(t.numerator.bit_length() for t in Y.entries()),
        den.bit_length(),
        small,
        w.bit_length(),
        "square",
        isqrt(w) ** 2 == w,
        flush=True,
    )
    return w


def compress(X, O):
    C = R([[t for x in row[:2] for t in entries(x * y)] for row in X for y in O])
    F, u = integral(C)
    H = hnf(F)
    print("H", max(x.bit_length() for x in H.entries()), flush=True)
    L0 = [unpack([int(j == i) for i in range(8)]) for j in range(8)]
    wt = [max(1, int(max(abs(ev(x, s)) for s in signs))) for x in L0] * 2
    W = Z([[a * b for a, b in zip(row, wt)] for row in H.tolist()])
    Y = W.lll()
    V = [
        [
            unpack([u * int(a // b) for a, b in zip(row[k : k + 8], wt[k : k + 8])])
            for k in (0, 8)
        ]
        for row in Y.tolist()
    ]
    for j in range(1, 16):
        A = [V[0], V[j]]
        if A[0][0] * A[1][1] != A[0][1] * A[1][0]:
            break
    B = congruence(inv([row[:2] for row in X[:2]]), A)
    diag(B)
    return A, B


from reduce_comp16 import V, combi


def reduce(X, O, N):
    xs = [X[i][j] for i in range(4) for j in range(i, 4)]
    G = R([[t for x in xs for t in entries(x * v)] for v in V])
    H, _ = dual(G)
    print("dual", flush=True)
    W = R([entries(o) for o in O])
    J, v = integral(H * W.inv() * N)
    B = hnf(
        Z(
            (J * int(v.numerator)).tolist()
            + [
                [N * N * int(i == j) * int(v.denominator) for i in range(8)]
                for j in range(8)
            ]
        )
    )
    # lattice Y=B/v.denominator, containing N^2 O
    G = R(B) / v.denominator
    D, x = integral(G.inv().transpose())
    K = hnf(
        Z(
            (D * int(x.numerator)).tolist()
            + [[int(i == j) * int(x.denominator) for i in range(8)] for j in range(8)]
        )
    )
    P = R(K).inv().transpose() * int(x.denominator) / N * W
    J, g = integral(P)
    wt = [max(1, int(max(abs(ev(x, s)) for s in signs))) for x in V]
    Y = Z([[a * b for a, b in zip(row, wt)] for row in J.tolist()]).lll()
    return unpack([g * (int(a) // b) for a, b in zip(Y.tolist()[0], wt)])


def run():
    _, X = base()
    O = om()
    w = diag(X)
    N = isqrt(w)
    assert N * N == w
    h = reduce(X, O, N)
    Y = [[x * h * h for x in row] for row in X]
    assert diag(Y) == 1
    C, F = compress(Y, O)
    for name, obj in [("h16b", [[h]]), ("cov16", C), ("bin16", F)]:
        save(obj, name + "_replay")
        print(name, load(name) == obj)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
