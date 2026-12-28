"""Verify the two six-equation certificates directly on section 680."""

from plane_audit64 import source, read, load, Z, R, hnf, eye, gp, matrix
from math import isqrt


def check(prefix):
    s = read(f"{prefix}_plane_12_183")
    Y, C = map(load, [s["Y"], s["C"]])
    assert Y.nrows() == Y.rank() == 12 and C.nrows() == C.rank() == 6
    assert abs(hnf(Y.transpose()).det()) == 1
    G = source(12)
    D = Z([(Y * g * Y.transpose()).entries() for g in G])
    assert D.rank() == 10 and not any((C * D).entries())
    P = load(read("quartic_plane_12")["C"])
    act = read("section_actions12")
    U = R(load(read("pari_order12")["Y"])).inv().numer_denom()[0]
    A = Z(48, 48, (Z([U.tolist()[1]]) * load(act["variables"])).entries())
    val = [Z(16, 16, r) for r in (U * load(act["values"])).tolist()]
    b = val[1]
    assert (
        b.minpoly().degree() == 2
        and Z(Y.tolist() + (Y * A.transpose()).tolist()).rank() == 12
    )
    z = next(h for h in val if h.minpoly().degree() == 8)
    B = Z(P.tolist() + (P * z).tolist())
    assert B.rank() == 8 and Z(B.tolist() + (B * z).tolist()).rank() == 8
    assert Z(B.tolist() + C.tolist()).rank() == 8
    assert not any((P * D).entries()) and Z(C.tolist() + (C * b).tolist()).rank() == 6
    J = B * D
    assert J.rank() == 2
    row = next(r for r in J.tolist() if any(r))
    Q = Z(12, 12, row)
    d = int(Q.det())
    assert d > 0 and isqrt(d) ** 2 != d
    c = val[2]
    m = c.minpoly()
    assert m.degree() == 4
    disc = int(gp.poldisc(gp.Polrev(list(map(int, m.coeffs())))))
    print(
        "quartic discriminant",
        disc,
        "second class square",
        disc > 0 and isqrt(d * disc) ** 2 == d * disc,
        flush=True,
    )
    assert disc > 0 and isqrt(d * disc) ** 2 != d * disc
    assert Z(B.tolist() + (B * c).tolist()).rank() == 8
    M = Z(48, 48, (Z([U.tolist()[2]]) * load(act["variables"])).entries())
    Z0 = Z(Y.tolist() + (Y * M.transpose()).tolist())
    assert (
        Z0.rank() == 24 and Z(Z0.tolist() + (Z0 * M.transpose()).tolist()).rank() == 24
    )
    D0 = Z([(Z0 * g * Z0.transpose()).entries() for g in G])
    assert not any((P * D0).entries()) and (B * D0).rank() == 4
    # Check that an arbitrary combination scales the determinant by a sixth power.
    a = next(Z([r]) for r in B.tolist() if any((Z([r]) * D).entries()))
    assert Z((a * D).tolist() + (a * b * D).tolist()).rank() == 2
    T = R(Y * A.transpose()) * R(Y.transpose()) * R(Y * Y.transpose()).inv()
    assert T * R(Y) == R(Y * A.transpose())
    assert T * R(Q) == R(Z(12, 12, (a * b * D).entries()))
    f = b.minpoly()
    assert f.degree() == 2 and T.charpoly() == f**6
    print(
        prefix,
        "verified",
        Y.rank(),
        C.rank(),
        D.rank(),
        d.bit_length(),
        gp.qfsign(matrix(Q)),
        flush=True,
    )

    return Z0, C


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    X, C = check("six")
    Y, D = check("opp")
    assert (
        Z(X.tolist() + Y.tolist()).rank() == 24
        and Z(C.tolist() + D.tolist()).rank() == 6
    )
    P = load(read("quartic_plane_12")["C"])
    W = load(read("quartic_plane_12")["Y"])
    V = load(read("opposite_quartic_12"))
    A = R(load(read("pari_order12")["Y"])).inv().numer_denom()[0]
    act = read("section_actions12")
    T = [Z(48, 48, r).transpose() for r in (A * load(act["variables"])).tolist()]
    z = next(m for m in T if m.minpoly().degree() == 8)
    G = source(12)
    for H in (X, W, V):
        assert H.rank() == 24 and Z(H.tolist() + (H * z).tolist()).rank() == 48
        assert Z(H.tolist() + (H * T[2]).tolist()).rank() == 24
        D0 = Z([(H * g * H.transpose()).entries() for g in G])
        assert D0.rank() == 12 and not any((P * D0).entries())
    assert Z(X.tolist() + W.tolist()).rank() == 32
    assert Z(X.tolist() + V.tolist()).rank() == 36
    assert Z(W.tolist() + V.tolist()).rank() == 28
    print("Three transverse quartic spaces verified")
