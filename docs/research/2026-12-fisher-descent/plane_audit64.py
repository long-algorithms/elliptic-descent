"""Verify maximal simultaneous isotropic spaces using the section archive."""

from section64 import Z, R, I, Pari, read, save, sys, hnf, rows, eye, prod
from block_reduce11 import load
from math import isqrt
from itertools import combinations

gp = Pari()
gp.allocatemem(512 * 1024**2, silent=True)


def matrix(A):
    return gp.matrix(A.nrows(), A.ncols(), list(map(int, A.entries())))


def source(i):
    G = []
    for k in range(4):
        for r in read(f"ternary_{i}_{k}"):
            g = Z(48, 48)
            assert len(r) == 1176
            z = iter(r)
            for j in range(48):
                for l in range(j, 48):
                    g[j, l] = g[l, j] = next(z)
            G.append(g)
    assert len(G) == 16
    return G


def check(i):
    s = read(f"quartic_plane_{i}")
    Y, C = map(load, [s["Y"], s["C"]])
    assert Y.nrows() == 24 and Y.rank() == 24 and abs(hnf(Y.transpose()).det()) == 1
    doc = read(f"section_actions{i}")
    U, q = R(load(read(f"pari_order{i}")["Y"])).inv().numer_denom()
    u, v = U.tolist()[1:3]

    def act(key, n, x):
        return Z(n, n, (Z([x]) * load(doc[key])).entries())

    A = act("variables", 48, u)
    b = act("values", 16, u)
    c = act("values", 16, v)
    assert b.minpoly().degree() == 2 and c.minpoly().degree() == 4
    assert Z([m.entries() for m in (eye(16), b, c, b * c, c * c)]).rank() == 4
    assert Z(Y.tolist() + (Y * A.transpose()).tolist()).rank() == 24
    assert (
        Z(Y.tolist() + (Y * act("variables", 48, v).transpose()).tolist()).rank() == 24
    )
    a = Z([C.tolist()[0]])
    assert C.rank() == 4
    for r, m in zip(C.tolist(), (eye(16), b, c, b * c), strict=True):
        assert Z([r, (a * m).entries()]).rank() == 1
    G = source(i)
    D = Z([(Y * g * Y.transpose()).entries() for g in G])
    assert D.rank() == 12 and not any((C * D).entries())
    # Prove maximality for each selected contraction by checking nondegeneracy.
    J = Z([g.entries() for g in G])
    for r in (C * J).tolist():
        assert Z(48, 48, r).det()
    print("Quartic span verified", i, Y.rank(), D.rank(), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    check(int(sys.argv[1]))
