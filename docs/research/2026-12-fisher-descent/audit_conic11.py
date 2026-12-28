"""Check all 8 x 24 x 24 coefficients from the binary block, using rational matrices."""

from local11 import R, Z, Q, basis, read, matrix, flatten
from wedge11 import comb, bits
from shrink11 import profile
from sympy import factorint
import star_check as sc


def run():
    E = basis(12)
    # Compute the scale from the companion instead of multiplying eta by eta*.
    k = sc.L(*read("star_12")["c"]) * sc.j / sc.contents()
    scale = k.a * E[0] + k.b * E[1]
    r = read("rank11_12")
    a, b, c = [scale * comb(list(map(Q, r[j])), E) for j in (0, 1, 4)]
    doc = read("scnorm11")
    red = read("scred11")
    L, P, O, X = map(matrix, [doc["L"], doc["P"], read("ob11_12"), red["X"]])
    T = X * R([r + [0] * 8 for r in P.tolist()] + [[0] * 16 + r for r in O.tolist()])
    assert T.nrows() == 24 and T.det() and L.det()
    # Original coefficient blocks in the unmodified tower basis.
    H = [
        R([flatten((s * x) * y) for x in E for y in E]) * L.transpose()
        for s in (a, b, c, -E[0])
    ]
    assert len(red["forms"]) == 8
    F = []
    for j, w in enumerate(red["forms"]):
        A, B, C, D = [R(8, 8, [h[i, j] for i in range(64)]).tolist() for h in H]
        M = R(
            [x + y + [0] * 8 for x, y in zip(A, B)]
            + [x + y + [0] * 8 for x, y in zip(B, C)]
            + [[0] * 16 + x for x in D]
        )
        G = Z(24, 24, list(map(int, w)))
        assert T * M * T.transpose() == R(G)
        F.append(G)
    print("verified scaled conic", max(map(bits, F)), factorint(profile(F)[-1]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
