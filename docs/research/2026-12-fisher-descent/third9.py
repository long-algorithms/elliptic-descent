"""Third quartic descent over K(epsilon), verified by restriction of scalars."""

import json
from itertools import combinations_with_replacement
from pathlib import Path

from flint import nmod_mat
from sympy import primerange, sqrt_mod

from eta_lift import INPUT
from quartic9 import IJ, Mat, Q, key, mons, project, quadratic


def read(n):
    return json.loads(Path(n + ".json").read_text())


def splitrank(S, d, q):
    for p in primerange(101, 1000):
        try:

            def mod(x, p=p):
                return (int(x.numerator) * pow(int(x.denominator), -1, p)) % p

            r = sqrt_mod(d, p)
            if not r:
                continue
            e = sqrt_mod((mod(q.a) + mod(q.b) * r) % p, p)
            if not e:
                continue

            def sp(x, r=r, e=e, p=p):
                return (
                    sum(mod(a) * b for a, b in zip(x, [1, r, e, r * e], strict=True))
                    % p
                )

            if nmod_mat([[sp(x) for x in col] for col in S], p).rank() == 8:
                return p, int(r), int(e)
        except ValueError:
            continue
    raise ArithmeticError("no witness for rank eight")


def check(i, S):
    d = INPUT[i][0]
    K = quadratic(d)
    t = read(f"theta7_{i}")
    o = read(f"dlfour{i}_1")
    q = K(*t["q"])
    pr = splitrank(S, d, q)

    def from2(pair):
        return K(*pair[0]), K(*pair[1])

    def prod(x, y):
        a, b = x
        c, e = y
        return a * c + q * b * e, a * e + b * c

    def encode(v):
        return [x for a in v for x in [a.a, a.b]]

    Lp = [
        from2(a)
        for name in (t["tangent"][0], t["plane"])
        for a in zip(*name, strict=True)
    ]
    assert S[0] == [encode([2 * c for c in prod(from2(t["mu"]), v)]) for v in Lp]
    P = project(o, 2)
    J = project(o, 3)
    transfer = [[2 * K(*a) for a in v] for v in t["transfer"]]

    def projections(attr):
        M = Mat([[getattr(a, attr) for a in row] for row in transfer])
        C = M * P
        B = []
        I = mons(3)
        for h in range(4):
            for j in range(4):
                z = [Q(0)] * 20
                for k, mon in enumerate(IJ):
                    z[I.index(tuple(sorted((h, *mon))))] += M[key(0, j), k]
                B.append(z)
        return C, Mat(B) * J

    Cr, Br = projections("a")
    Ci, Bi = projections("b")
    pairs = {}
    diff = []
    for a, b in combinations_with_replacement(range(10), 2):
        j = tuple(sorted(IJ[a] + IJ[b]))
        if j in pairs:
            diff.append((a, b, *pairs[j]))
        else:
            pairs[j] = (a, b)
    assert len(diff) == 20
    basis = [(K(1), K()), (K(0, 1), K()), (K(), K(1)), (K(), K(0, 1))]
    M = [[encode(prod(x, y)) for y in basis] for x in basis]
    coords = [Mat([[a[k] for a in col] for col in S]) for k in range(4)]

    def mult(h, k):
        A, B = coords[h], coords[k]
        return Mat(
            [
                [
                    A[a, u] * B[b, v] - A[c, u] * B[e, v]
                    for u in range(8)
                    for v in range(8)
                ]
                for a, b, c, e in diff
            ]
        )

    D = [Mat(20, 64) for _ in range(4)]
    for h in range(4):
        for k in range(4):
            X = mult(h, k)
            for j, z in enumerate(M[h][k]):
                if z:
                    D[j] += X * z

    def sym(off):
        return Mat(
            [
                [
                    int(
                        i >= off
                        and h >= off
                        and i < off + 4
                        and h < off + 4
                        and tuple(sorted((i - off, h - off))) == pair
                    )
                    for pair in IJ
                ]
                for i in range(8)
                for h in range(8)
            ]
        )

    X, Y = sym(4), sym(0)
    B = Mat(
        [
            [
                int((i, h) == (a + 4, b) or (i, h) == (b, a + 4))
                for a in range(4)
                for b in range(4)
            ]
            for i in range(8)
            for h in range(8)
        ]
    )
    for A0, A1 in [(D[0], D[1]), (D[2], D[3])]:
        for V, W in [(X * P + Y * Cr, Y * Ci), (B * Br, B * Bi)]:
            assert not any((A0 * V + d * A1 * W).entries()), "real component"
            assert not any((A0 * W + A1 * V).entries()), "radical component"
    print(i, pr, "rank 8, distinguished square, 20 Veronese relations", flush=True)
    return pr


def load(i):
    return [
        [[Q(x) for x in a] for a in col]
        for k in range(2)
        for col in read(f"pair9_{i}_2_{k}")
    ]


if __name__ == "__main__":
    import sys

    if not __debug__:
        raise RuntimeError("Assertions required")
    for i in map(int, sys.argv[1:] or [12, 16]):
        S = load(i)
        assert len(S) == 10 and all(
            len(c) == 8 and all(len(a) == 4 for a in c) for c in S
        )
        check(i, S)
