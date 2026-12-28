"""Verify a proposed integral basis by power-basis products and an independent PARI check."""

from fieldaction import read, Z, I, R, eye, save, rows
from flint import fmpq as Q
from cypari2 import Pari
import sys


def verify(i):
    doc = read(f"order_action{i}")
    o = read(f"enlarge_order{i}")
    A = [Z(16, 16, list(map(I, r))) for r in doc["values"]]
    T = next(a for a in A if a.minpoly().degree() == 16)
    f = T.minpoly()
    gp = Pari()
    gp.allocatemem(512 * 1024**2, silent=True)
    P = gp.Polrev(list(map(int, f.coeffs())))
    assert gp.polisirreducible(P)
    W = [eye(16)]
    for _ in range(15):
        W.append(W[-1] * T)
    Y = R([v.entries() for v in W])
    B = R([a.entries() for a in A])
    J = B * Y.transpose() * (Y * Y.transpose()).inv()
    assert J * Y == B
    U = R(Z([list(map(I, r)) for r in o["Y"]])) / I(o["den"])
    assert U.inv().numer_denom()[1] == 1
    L, d = (U * J).numer_denom()
    H = Z([row[::-1] for row in Z([r[::-1] for r in L.tolist()]).hnf().tolist()[::-1]])
    O = R(H) / d
    V = O * (U * J).inv()
    assert V.numer_denom()[1] == 1 and abs(V.det()) == 1
    assert O.tolist()[0] == [1] + [0] * 15
    D = I(int(gp.poldisc(P))) * O.det() ** 2
    assert D == I(o["disc"])
    print("power basis and discriminant", int(D).bit_length(), flush=True)
    polys = [gp(1)] + [gp.Polrev([gp(str(z)) for z in r]) for r in O.tolist()[1:]]
    N = gp.nfinit([P, polys])
    assert int(N[2]) == D
    print("signature", N[1], flush=True)
    check = gp.nfcertify(N)
    print("nfcertify", str(check)[:130], flush=True)
    assert len(check) == 0
    L = R([[Q(str(z.polcoef(k))) for k in range(16)] for z in N.nf_get_zk()])
    H = L * J.inv()
    assert H.inv().numer_denom()[1] == 1
    assert abs((H * U.inv()).det()) == 1 and (H * U.inv()).numer_denom()[1] == 1
    A, d = H.numer_denom()
    save(f"pari_order{i}", dict(Y=rows(A), den=str(d), disc=o["disc"]))
    return N, H


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    verify(int(sys.argv[1]))
