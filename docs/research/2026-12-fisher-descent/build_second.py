"""Compute the second companion by linear algebra on the fourth-stage quartic.

No choice of a point on the desired rational twist is used.
Compare all ten transfer quadrics and the four resulting sections with the
separately checked certificate. The PARI kernel and LLL basis order matter.
"""

import json
import sys
from math import isqrt
from pathlib import Path

from check_seven import SIXTH
from descent import P as p
from descent import block, curved, flat, ij, integral, mat
from fifth import mul, quotient
from last_char import discriminant
from make8 import field
from pushout import cons


def build(i):
    K = discriminant(
        json.loads(Path(f"lfour{i}_{7 if i == 13 else 1}.json").read_text())[0]
    )
    k6 = SIXTH[i]
    o = json.loads(Path(f"dlfour{i}_{7 if i == 13 else 1}.json").read_text())
    data = json.loads(Path(f"theta7_{i}.json").read_text())
    D = o["D"]
    t = p(f"Mod(t,t^2-({D}))")
    load, _dump = field(t)
    d = load(o["d"])
    m = o["m"]
    A, B = 2 * curved(o["F"]), 2 * curved(o["G"])
    L, Z, R = [p([load(x) for x in o[k]]).Col() for k in ("L", "Z", "cross")]

    def blocks(grid):
        return p.matconcat(
            [p.matconcat(row).mattranspose() for row in grid]
        ).mattranspose()

    r = p(f"Mod(r,r^2-({K}))")

    def bar(a):
        return a.lift().subst("t", -t)

    def sqrtq(a):
        assert a >= 0 and a.issquare()
        return p(isqrt(int(a.numerator()))) / isqrt(int(a.denominator()))

    sd = sqrtq(d.norm() / K)

    def prod(u, v):
        return flat((u * v.mattranspose() + v * u.mattranspose()) / 2)

    def w():
        # zi=xi*xj; z1+z2 , k*(z1-z2) where k=s+s'
        # z1^2= (l+sz)(lb+s'zb); z1*z2=R*Rb/W
        ll = prod(L, bar(L)).lift().subst("t", 0) + r * sd * prod(
            Z, bar(Z)
        ).lift().subst("t", 0)
        lz = (d * prod(Z, bar(L)) + bar(d) * prod(bar(Z), L)).lift().subst(
            "t", 0
        ) + sd * r * (prod(Z, bar(L)) + prod(bar(Z), L)).lift().subst("t", 0)
        J = quotient(A, B)
        f = p(o["f"]).Col() / m
        W = J * p.matconcat([mul(f, u) for u in p.matid(10)])
        F = J * mul(R, bar(R)).lift().subst("t", 0)
        J0 = W.matinverseimage(F)
        assert W * J0 == F
        return ll + J0, lz, ll - J0

    def matrixparts(J):
        return [
            mat(
                [
                    [J[i, j].lift().polcoef(k) for j in range(J.ncols())]
                    for i in range(J.nrows())
                ]
            )
            for k in (0, 1)
        ]

    def rblock(Y):
        M, N = matrixparts(Y)
        return blocks([[M, K * N], [N, M]])

    def rker(Y):
        U = rblock(Y).matker()
        n = Y.ncols()
        V = mat(
            [[U[i, j] + r * U[i + n, j] for j in range(U.ncols())] for i in range(n)]
        )
        return p.matconcat([V[int(i) - 1] for i in V.matindexrank()[1]])

    def invimg(Y, V):
        W = rblock(Y)
        u = blocks([[a] for a in matrixparts(V)])
        X = W.matinverseimage(u)
        assert W * X == u
        n = Y.ncols()
        return mat(
            [[X[i, j] + r * X[i + n, j] for j in range(X.ncols())] for i in range(n)]
        )

    def saved(X):
        return [[[str(x.lift().polcoef(j)) for j in [0, 1]] for x in col] for col in X]

    def comp():
        J = quotient(A, B)
        W = p.matconcat([flat(A), flat(B)])
        E = p.matconcat(
            [
                p.matid(10)[int(i) - 1]
                for i in list(p.matconcat([W, p.matid(10)]).matindexrank()[1])[2:]
            ]
        )
        u, v, _n = w()
        print("w", flush=True)

        def X(f):
            return J * p.matconcat([mul(f, b) for b in E])

        U, V = X(u), X(v)
        G = rker(block(V, -U))
        print("ker", G.ncols(), flush=True)
        T = E * mat([[G[i, j] for j in range(G.ncols())] for i in range(8)])
        T = redbasis(T)
        N = p.matconcat([mul(T[i], T[j]) for i, j in ij])
        M = E * invimg(U, J * N)
        print("B", len(str(M)), flush=True)
        S = rker(M)
        print("S", len(str(S)), flush=True)
        return M, S, T, u

    def redbasis(T):
        H = rblock(T)
        U = integral(H).mattranspose().mathnf() * H.content()
        L = U.mattranspose() ** -1
        X = H * L
        W = p.matdiagonal([1] * 10 + [isqrt(abs(K))] * 10)
        X = X * (W * X).qflll()
        R = block(p.matid(10), r * p.matid(10)) * X
        return p.matconcat([R[int(i) - 1] for i in R.matindexrank()[1]])

    M, _, V, u = comp()
    _, _od, co = cons(o)
    c = co * k6
    M = M * (p(c.numerator) / c.denominator)
    assert saved(M) == data["transfer"]
    # The other numerator is determined by a cubic division modulo the pencil.
    pick = data["forms"]
    assert saved(V) == [v[1] for v in pick]
    return saved(u.Mat())[0], saved(V)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for i in list(map(int, sys.argv[1:])) or SIXTH:
        u, V = build(i)
        Path(f"rebuilt-basis_{i}.json").write_text(json.dumps([u, V]))
        print(i, "second companion verified")
