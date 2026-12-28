"""Use the square residual base on the compact Fisher 12 polar system."""

from fieldaction import forms, Z, I, save, rows, read, eye
from block_reduce11 import null, mod
from shrink11 import hnf, profile
from shorten_system import adjust
from math import prod


def run():
    G = forms(12)
    m = I(next(int(x) for x, k in read("largerows12") if k == 16))
    q = m.sqrt()
    assert q * q == m and q % 2
    T = sum((g * (j + 1) for j, g in enumerate(G)), Z(64, 64))
    A = null(T, m)
    assert A.nrows() == 16 and all(
        not any(mod(g * A.transpose(), m).entries()) for g in G
    )
    H = hnf(Z(mod(A, q).tolist() + (eye(64) * q).tolist())).lll()
    assert abs(H.det()) == q**48
    B, d = H.transpose().inv().numer_denom()
    assert q % d == 0
    B = B * (q // d)
    assert B * H.transpose() == eye(64) * q and abs(B.det()) == q**16
    F = []
    for g in G:
        r = H * g * H.transpose()
        t = r / m
        assert t * m == r and all(t[j, j] % 2 == 0 for j in range(64))
        assert B.transpose() * t * B == g
        F.append(t)
    print(
        "square root",
        q,
        "gain bits",
        (q**16).bit_length(),
        "new bits",
        max(x.bit_length() for t in F for x in t.entries()),
        flush=True,
    )
    D = prod(profile(F))
    assert D == 2**9 * 13**2 * (19 * 29 * 43 * 89 * 203659) ** 4 * 251**2
    print("polar index bits", D.bit_length(), flush=True)
    R, Y, F = adjust(F)
    V = Y * B
    X = R * Z([g.entries() for g in G])
    assert X == Z([(V.transpose() * t * V).entries() for t in F])
    save(
        "square_step12",
        dict(dual=rows(V), change=rows(R), forms=rows(Z([g.entries() for g in F]))),
    )
    old = read("balanced_system12")
    save(
        "square_final12",
        dict(
            dual=rows(V * Z([list(map(I, r)) for r in old["dual"]])),
            change=rows(R * Z([list(map(I, r)) for r in old["change"]])),
            forms=rows(Z([g.entries() for g in F])),
        ),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run()
