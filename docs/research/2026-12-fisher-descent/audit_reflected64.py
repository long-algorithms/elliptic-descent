"""Verify both reflected six-equation spans and test a seventh scalar contraction."""

from plane_audit64 import *
from math import prod, isqrt
from itertools import combinations


def run(i):
    x = {12: 1377, 16: 1216}[i]
    Z0 = load(read(f"opp_plane_{i}_{x}")["Y"])
    C = load(read(f"opp_plane_{i}_{x}")["C"])
    assert Z0.nrows() == Z0.rank() == 12 and C.rank() == C.nrows() == 6
    assert abs(hnf(Z0.transpose()).det()) == 1
    D = Z([(Z0 * g * Z0.transpose()).entries() for g in source(i)])
    assert D.rank() == 10 and not any((C * D).entries())
    U = R(load(read(f"pari_order{i}")["Y"])).inv().numer_denom()[0]
    doc = read(f"section_actions{i}")
    T = [Z(16, 16, r) for r in (U * load(doc["values"])).tolist()]
    b = next(y for y in T if y.minpoly().degree() == 8)
    P = load(read(f"quartic_plane_{i}")["C"])
    B = Z(P.tolist() + (P * b).tolist())
    assert B.rank() == 8 and Z(B.tolist() + C.tolist()).rank() == 8
    A = B * D
    assert A.rank() == 2
    J = Z(12, 12, next(r for r in A.tolist() if any(r)))
    d = int(J.det())
    print(
        i,
        "rank",
        D.rank(),
        "square",
        d > 0 and isqrt(d) ** 2 == d,
        "sig",
        gp.qfsign(matrix(J)),
        flush=True,
    )
    assert d > 0 and isqrt(d) ** 2 == d
    z = [1] + [int(Z([r[:k] for r in J.tolist()[:k]]).det()) for k in range(1, 13)]
    assert all(z)
    diag = [u * v for u, v in zip(z, z[1:])]
    fail = []
    for p in [
        2,
        3,
        5,
        7,
        11,
        13,
        17,
        19,
        23,
        29,
        31,
        37,
        41,
        43,
        47,
        53,
        59,
        61,
        67,
        71,
        73,
        79,
        83,
        89,
        97,
        139,
        227,
        251,
        401,
    ]:
        if (
            prod(int(gp.hilbert(x, y, p)) for x, y in combinations(diag, 2))
            != int(gp.hilbert(-1, -1, p)) ** 15
        ):
            fail.append(p)
    print("direct scalar obstruction", fail, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run(int(sys.argv[1]))
