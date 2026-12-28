"""Check the swapped-block identity on three disjoint fibres of X."""

from aligned11 import tau, multipliers
from quartic11 import read
from fibre9 import Q, dot, extension, fibre, form, rat
from importlib import import_module
import sys


def audit(i, j, blocks, data):
    src = import_module(f"check_bar2_{i}")
    X, w, v = fibre(src.o, src.T, j)
    _, _, top, bot, c = src.T
    d0 = w * form(bot[0], X, 1) + form(bot[1], X, 2) + v * rat(c)
    d1 = (
        w * form(top[0], X, 1)
        + form(top[1], X, 2)
        + (w * form(top[2], X, 3) + form(top[3], X, 4)) / v
    )
    u2 = d1 / (d0 * src.lift7["scale"])
    f, U = src.system(X, w, v, d0)
    K = type(f)

    def K0(x):
        return K(x.a, x.b)

    q = K0(src.q)
    L = extension(K, q)
    M = extension(L, L(K0(src.delta)))

    def embed(z):
        return M(*[L(K0(x.a), K0(x.b)) for x in (z.a, z.b)])

    # U is over K. In this affine chart xi_0 + xi'_0 = 1.
    xi = [L(x / 2, y / (2 * q)) for x, y in zip(U[:4], U[4:], strict=True)]
    yi = [z.bar() for z in xi]
    assert xi[0] + yi[0] == 1
    b, g = blocks
    row = b + g

    def lin(r):
        return dot([embed(z) for z in r], xi + yi)

    p = lin(row)
    pt = lin([tau(z, i) for z in g + b])
    assert p != 0 and pt == tau(p, i)
    B = src.first(X, w, v)
    C = src.model_one(X, w, v)
    S = dot([L(*[K(*map(Q, t)) for t in r]) for r in read(f"star2_{i}")["coeff"]], B)
    print("blocks", i, j, flush=True)
    for scale, mu, kappa in data:
        h = embed(mu) * p
        ht = embed(tau(mu, i)) * pt
        a = src.alpha(scale) / 2
        entry = read(f"bar2_{i}")[str(scale)]
        J = dot([K(*map(Q, z)) for z in entry["coeff"]], C)
        assert J != 0 and S != 0
        t = (h * S.bar() + ht * S) * a
        assert t != 0 and t == tau(t, i)
        assert t * t == embed(kappa) * p * pt * (J * J * u2)
        print("verified", i, j, scale, flush=True)


def run(i):
    field = import_module("check_reduce2" if i == 12 else "reduce_comp16")
    blocks = [list(map(field.unpack, r)) for r in read(f"blocks11_{i}")]
    data = multipliers(i)
    for j in (0, 1, 2):
        audit(i, j, blocks, data)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run(int(sys.argv[1]))
