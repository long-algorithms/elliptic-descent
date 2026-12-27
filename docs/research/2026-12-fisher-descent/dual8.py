"""Independent search audit. Interpolate seven lifts, then use short dual vectors."""

from flint import fmpz_mat, nmod_mat
from itertools import combinations
from residue import mon, dot
import json, sys
from collections import Counter
from multiprocessing import get_context


def inverse(data, p):
    G = nmod_mat(data, p)
    A, n = G.transpose().rref()
    assert n == 6
    I = [next(j for j in range(20) if A[i, j]) for i in range(6)]
    for cols in combinations(range(7), 6):
        V = nmod_mat([[data[i][j] for j in cols] for i in I], p)
        if V.det():
            return I, cols, [[int(a) for a in row] for row in V.inv().tolist()]
    raise ValueError("no regular parameter")


def dual(pt, p, Q):
    i = pt.index(1)
    idx = [j for j in range(8) if j != i]
    b = mon(pt)
    assert all(not dot(q, b, p) for q in Q)

    def diff(j):
        x = pt.copy()
        x[j] += 1
        y = pt.copy()
        y[j] -= 1
        d = [(u - v) // 2 for u, v in zip(mon(x), mon(y))]
        return [dot(q, d, p) for q in Q]

    I, C, R = inverse(list(map(list, zip(*(diff(j) for j in idx)))), p)
    param = idx[next(j for j in range(7) if j not in C)]
    m = p**7

    def sample(a):
        x = pt.copy()
        x[param] += p * a
        for k in range(1, 7):
            u = p**k
            vals = mon(x)
            res = [dot(Q[i], vals, p * u) for i in I]
            assert all(t % u == 0 for t in res)
            for j, r in zip(C, R):
                x[idx[j]] += u * dot(r, [-(t // u) for t in res], p)
        vals = mon(x)
        assert all(not dot(q, vals, m) for q in Q)
        return x

    lifts = [sample(j) for j in range(7)]
    A = fmpz_mat(lifts + [[m * int(i == j) for j in range(8)] for i in range(8)])
    X = fmpz_mat(A.hnf().tolist()[:8])
    assert X.det() == p**28
    D, c = X.inv().numer_denom()
    Z = (D.transpose() * (m // int(c))).hnf()
    assert Z.det() == p**28 and not any(a % m for a in (Z * A.transpose()).entries())
    return [[int(a) for a in row] for row in Z.tolist()]


def cert(B):
    stats = Counter()
    for V in Ys:
        W = []
        for i in range(8):
            h = [0] * i + [B[i][i] * V[i][i]]
            a = V[i][i] * cr
            b = B[i][i] * (1 - cr)
            h.extend((a * B[i][j] + b * V[i][j]) % mod for j in range(i + 1, 8))
            W.append(h)
        T = fmpz_mat(W)
        # Any short row of the dual lattice kills a bounded point.
        U = T.lll(delta=0.98)
        assert abs(U.det()) == mod**4
        rows = [
            [int(k) % prime for k in r]
            for r in U.tolist()
            if sum(abs(k) for k in r) * height < mod
        ]
        if len(rows) == 8:
            stats[0] += 1
            continue
        N, n = nmod_mat(rows, prime).nullspace()
        assert 1 <= n <= 5
        basis = [[int(N[i, j]) for i in range(8)] for j in range(n)]
        cols = [mon(u) for u in basis]
        for i, a in enumerate(basis):
            for b in basis[:i]:
                cols.append(mon([r + s for r, s in zip(a, b)]))
        assert (nmod_mat(cols, prime) * Qs).rank() == len(cols)
        stats[n] += 1
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    from points8 import allpoints
    from residue import fibre

    p, r = 359, 401
    height = 2 * 10**17
    mod = (p * r) ** 7
    cr = r**7 * pow(r**7, -1, p**7)
    prime = 1000003
    Q = json.load(open("octic.json"))["quadrics"]
    Qs = nmod_mat([[x % prime for x in f] for f in Q], prime).transpose()

    def init(z):
        a = allpoints(z)
        assert a == fibre(z)
        print("residues", z, len(a), flush=True)
        return [dual(list(v), z, Q) for v in a]

    Xs, Ys = init(p), init(r)
    D = Counter()
    with get_context("fork").Pool(
        int(sys.argv[1]) if len(sys.argv) > 1 else 1
    ) as workers:
        for i, S in enumerate(workers.imap(cert, Xs)):
            D += S

    assert sum(D.values()) == len(Xs) * len(Ys)
    print("dual exclusions", dict(D))
