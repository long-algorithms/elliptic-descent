"""Exhaustive projective solutions of the 20 equations modulo an auxiliary prime."""

from itertools import combinations_with_replacement as tuples
from flint import nmod_mat
from residue import base, project, mon, dot, J
import json


def kernel(X):
    K, r = X.nullspace()
    return nmod_mat(
        [[K[i, j] for j in range(r)] for i in range(K.nrows())], X.modulus()
    )


def products(q, k, p):
    col = {x: i for i, x in enumerate(tuples(range(8), 2 + k))}
    terms = [[col[tuple(sorted(a + b))] for a in J] for b in tuples(range(8), k)]
    out = []
    for r in q:
        for ix in terms:
            row = [0] * len(col)
            for j, v in zip(ix, r):
                row[j] = v % p
            out.append(row)
    return nmod_mat(out, p)


def graded(data, o, p):
    q, h = data["quadrics"], data["map"]
    V = kernel(products(q, 1, p))
    assert V.ncols() == 24
    W = products(h, 1, p) * V
    assert W.rank() == 24
    # ensure F(h) and G(h) vanish modulo the 20 quadrics
    T = kernel(products(q, 2, p))
    assert T.ncols() == 32
    A = products(h, 2, p) * T

    def pull(f):
        return [
            sum(
                e * int(A[36 * i + l, k]) * h[j][l]
                for e, (i, j) in zip(f, tuples(range(4), 2))
                for l in range(36)
            )
            % p
            for k in range(T.ncols())
        ]

    assert not any(pull(o["F"]) + pull(o["G"]))
    return V, [
        nmod_mat([[W[8 * j + i, k] for k in range(24)] for i in range(8)], p)
        for j in range(4)
    ]


def fibres(V, B, x, p):
    a = x.index(1)
    Z = nmod_mat(
        [r for j in range(4) if j != a for r in (B[j] - x[j] * B[a]).tolist()], p
    )
    K = V * kernel(Z)
    n = K.ncols()
    assert n == 4
    # columns are cubic functionals; project onto a 4 x 4 slice
    ix = {u: i for i, u in enumerate(tuples(range(8), 3))}

    def rows(j):
        return [ix[tuple(sorted(a + (j,)))] for a in J]

    for j in range(8):
        U = nmod_mat([[K[i, l] for l in range(n)] for i in rows(j)], p)
        D, r = U.transpose().rref()
        if r == n:
            break
    else:
        raise ValueError("no patch")
    L = [next(i for i in range(36) if D[l, i]) for l in range(n)]

    def patch(j):
        R = rows(j)
        return nmod_mat([[K[R[i], l] for l in range(n)] for i in L], p)

    U = patch(j).inv()
    A = [U * patch(i) for i in range(8)]
    for i in range(1, 18):
        M = sum((pow(i, k, p) * b for k, b in enumerate(A)), 0 * A[0])
        f = M.charpoly()
        if f.gcd(f.derivative()).degree() == 0:
            break
    else:
        raise ValueError("no separator")
    Id = nmod_mat([[int(i == l) for i in range(n)] for l in range(n)], p)
    for r, e in f.roots():
        assert e == 1
        z = kernel(M - r * Id)
        assert z.ncols() == 1
        h = next(i for i in range(n) if z[i, 0])
        yield project([int((t * z)[h, 0]) for t in A], p)


def allpoints(P, fn="octic.json"):
    data = json.load(open(fn))
    o = json.load(open("cover8.json"))
    V, B = graded(data, o, P)
    out = []
    for x in base(o["F"], o["G"], P):
        for y in fibres(V, B, x, P):
            z = mon(y)
            assert not any(dot(q, z, P) for q in data["quadrics"])
            assert project([dot(q, z, P) for q in data["map"]], P) == tuple(x)
            out.append(y)
    assert len(set(out)) == len(out)
    return sorted(out)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    from residue import expected

    for p in [113, 149, 359, 401, 827]:
        L = allpoints(p)
        assert len(L) == expected(p)
        print(p, len(L))
