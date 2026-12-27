"""Taylor lattices on complete intersections locally cut by six quadrics."""

from flint import nmod_mat, fmpz_mat
from residue import J


def pivots(A, p):
    W, r = nmod_mat(A, p).rref()
    return [next(i for i in range(W.ncols()) if W[j, i]) for j in range(r)]


def gradient(q, x):
    g = [0] * 8
    for (i, j), a in zip(J, q):
        g[i] += a * x[j]
        g[j] += a * x[i]
    return g


def inverse(A, m):
    T, d = fmpz_mat(A).inv().numer_denom()
    b = pow(int(d), -1, m)
    return [[int(a) * b % m for a in row] for row in T.tolist()]


def jet(y, q, p):
    i = y.index(1)
    G = [gradient(f, y) for f in q]
    rows = pivots([list(v) for v in zip(*G)], p)
    assert len(rows) == 6
    a = [q[r] for r in rows]
    cols = [j for j in range(8) if j != i]
    J0 = pivots([[G[r][j] for j in cols] for r in rows], p)
    assert len(J0) == 6
    dep = [cols[j] for j in J0]
    t = next(j for j in cols if j not in dep)
    m = p**7

    def inv(x):
        return inverse([[g[k] for k in dep] for g in (gradient(f, x) for f in a)], m)

    def err(v):
        h = len(v) - 1
        b = [sum(v[l][j] * v[h - l][k] for l in range(h + 1)) % m for j, k in J]
        return [sum(i * j for i, j in zip(f, b)) % m for f in a]

    def correct(v, R):
        b = err(v)
        for k, row in zip(dep, R):
            v[-1][k] = (v[-1][k] - sum(i * j for i, j in zip(b, row))) % m

    v = [list(y)]
    for _ in range(3):
        correct(v, inv(v[0]))
    R = inv(v[0])
    for h in range(1, 7):
        v.append([int(h == 1 and j == t) for j in range(8)])
        correct(v, R)
    assert not any(any(err(v[: j + 1])) for j in range(7))
    # every lift has x = v0 + (p u)v1 + ... + (p u)^6 v6 mod p^7
    basis = [[c * p**j % m for c in row] for j, row in enumerate(v)] + [
        [m * int(i == j) for i in range(8)] for j in range(8)
    ]
    L = fmpz_mat(fmpz_mat(basis).hnf().tolist()[:8])
    assert L.det() == p**28
    return L


def jets(p, pts, q):
    return [jet(y, q, p) for y in pts]
