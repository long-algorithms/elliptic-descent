"""Direct verification of a restriction to a conic over the octic subfield."""

from plane_audit64 import *
from itertools import combinations
from math import prod, isqrt


def check(i, selected):
    P = load(read(f"quartic_plane_{i}")["C"])
    act = read(f"section_actions{i}")
    U = R(load(read(f"pari_order{i}")["Y"])).inv().numer_denom()[0]
    T = [Z(48, 48, r) for r in (U * load(act["variables"])).tolist()]
    B = [Z(16, 16, r) for r in (U * load(act["values"])).tolist()]
    j = next(j for j, b in enumerate(B) if b.minpoly().degree() == 8)
    M, Z0 = T[j].transpose(), B[j]
    assert M.minpoly() == Z0.minpoly()
    C = Z(P.tolist() + (P * Z0).tolist())
    assert C.rank() == 8 and Z(C.tolist() + (C * Z0).tolist()).rank() == 8
    for t in selected:
        A = load(read(f"octic_plane_{i}_{t}"))
        assert A.nrows() == A.rank() == 24 and abs(hnf(A.transpose()).det()) == 1
        assert Z(A.tolist() + (A * M).tolist()).rank() == 24
        D = Z([(A * g * A.transpose()).entries() for g in source(i)])
        assert D.rank() == 8 and not any((C * D).entries())
        H = Z(24, 24, next(r for r in D.tolist() if any(r)))
        assert H == H.transpose() and H.det()
        print(
            "octic span", A.rank(), "equations", D.rank(), "nondegenerate", flush=True
        )
    for t in ([424] if i == 12 else [32, 40]):
        Y = load(read(f"seven_map_{i}_{t}"))
        assert Y.nrows() == Y.rank() == 6 and abs(hnf(Y.transpose()).det()) == 1
        J = Z([(Y * g * Y.transpose()).entries() for g in source(i)])
        assert J.rank() == 9 and (C * J).rank() == 1
        act = T[1].transpose()
        span = Z(Y.tolist() + (Y * act).tolist())
        assert span.rank() == 12
        DD = Z([(span * g * span.transpose()).entries() for g in source(i)])
        assert (C * DD).rank() == 2 and DD.rank() == 10
        assert Z(C.tolist() + (C * B[1]).tolist()).rank() == 8
        assert Z0.minpoly().degree() == 8
        q0 = Z(6, 6, next(r for r in (C * J).tolist() if any(r)))
        d = -int(q0.det())
        f = act.minpoly()
        assert f.degree() == 2
        disc = int(f[1] ** 2 - 4 * f[0])
        print("square", d > 0 and isqrt(d) ** 2 == d, "disc", disc, flush=True)
        m = [1] + [int(Z([r[:k] for r in q0.tolist()[:k]]).det()) for k in range(1, 7)]
        assert all(m)
        v = [a * b for a, b in zip(m, m[1:])]
        from sympy import primerange

        obs = []
        for p in primerange(3, 500):
            if d % p:
                continue
            x = disc
            while x % (p * p) == 0:
                x //= p * p
            if gp.kronecker(x, p) != 1:
                continue
            if prod(int(gp.hilbert(a, b, p)) for a, b in combinations(v, 2)) != 1:
                obs.append(p)
        if t in (424, 40):
            assert d > 0 and isqrt(d) ** 2 == d and obs == {424: [7, 73], 40: [5, 7]}[t]
        print("split-prime failures", obs, flush=True)
        print("previous", t, J.rank(), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    check(int(sys.argv[1]), [int(t) for t in sys.argv[2:]])
