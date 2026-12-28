"""Level reduction for the two archived Fisher models. Replay in the Fisher directory."""

from flint import fmpz_mat as Z
from itertools import combinations, combinations_with_replacement, product
import json

ij = list(combinations_with_replacement(range(4), 2))
I = Z([[int(i == j) for j in range(4)] for i in range(4)])


def mat(q):
    M = Z(4, 4)
    for a, (i, j) in zip(q, ij):
        M[i, j] += a
        M[j, i] += a
    return M


def vec(M):
    return [int(M[i, j]) // (1 + (i == j)) for i, j in ij]


def sub(P, T):
    return Z([vec(T.transpose() * mat(q) * T) for q in P.tolist()])


def sat(P, p):
    a, b = [list(map(int, q)) for q in P.tolist()]
    k = 0
    while True:
        if not any(z % p for z in a):
            a, b = b, a
        if not any(z % p for z in a):
            a = [u // p for u in a]
            b = [u // p for u in b]
            k += 2
            continue
        i = next(i for i, z in enumerate(a) if z % p)
        t = (-b[i] * pow(a[i], -1, p)) % p
        c = [v + t * u for u, v in zip(a, b)]
        if any(z % p for z in c):
            break
        b = [z // p for z in c]
        k += 1
    return Z([a, b]).lll(), k


def spaces(p, cs=[1, 2, 3]):
    for c in cs:
        for J in combinations(range(4), c):
            V = [(j, k) for j in J for k in range(j) if k not in J]
            for vals in product(range(p), repeat=len(V)):
                T = Z(I)
                for i in J:
                    T[i, i] = p
                for (j, k), v in zip(V, vals):
                    T[j, k] = v
                yield T, c


def load(i):
    e, _, _, h, _ = json.load(open("lfour%d_1.json" % i))
    return Z([h["F"], h["G"]])


def cand(P, p, cs=[1, 2, 3]):
    for T, c in spaces(p, cs):
        Q, k = sat(sub(P, T), p)
        if k >= c:
            yield k - c, T, Q


def run(i, p, level):
    P = load(i)
    L = I
    for tt in range(50):
        opts = list(cand(P, p))

        if not opts:
            break
        k, T, Q = max(opts, key=lambda t: t[0])
        if not k:
            break
        L = L * T
        L = L.transpose().lll().transpose()
        P, _ = sat(sub(load(i), L), p)
        level -= k
        if level == 0:
            break
    assert level == 0
    return L, P, level


def normal(i, L):
    M = sub(load(i), L)
    for p in [2, 11] if i == 16 else [2]:
        M = sat(M, p)[0]
    return M


def norm(P):
    return sum(a * a for a in P.entries())


def reduce(i, L):
    M = normal(i, L)
    for steps in range(40):
        X, Y = map(mat, M.tolist())
        n = 1
        while n * n * norm(X) * 2 < norm(Y):
            n += 1
        mode = [
            Z([a + b for a, b in zip((k * X).tolist(), Y.tolist())])
            for k in set([1, n, (n + 2) // 2])
        ]
        for a in range(4):
            for b in range(4):
                if a != b:
                    for u in [1, -1]:
                        Z1 = Z(I)
                        Z1[a, b] = u
                        mode.append(Z1)

        def transform(B):
            if B.ncols() == 4:
                return B
            U, V = B.lll(transform=True)
            return V.transpose()

        trial = [L * transform(B) for B in mode]
        L1 = min(trial, key=lambda T: norm(normal(i, T)))
        N = normal(i, L1)
        if norm(N) >= norm(M):
            return L, M
        L, M = L1, N
    raise RuntimeError


def generate(i):
    L, P, _ = run(i, 2, 24 if i == 12 else 1)
    if i == 16:
        T = next(t for k, t, q in cand(P, 11, [1]) if k == 1)
        L = L * T
    L = L.transpose().lll().transpose()
    L, M = reduce(i, L)
    return dict(
        change=[list(map(int, r)) for r in L.tolist()],
        forms=[list(map(int, r)) for r in M.tolist()],
    )


if __name__ == "__main__":
    for i in (12, 16):
        assert generate(i) == json.load(open(f"small{i}.json"))
        print(i, "reproduced")
