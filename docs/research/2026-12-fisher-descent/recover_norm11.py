"""Verify a reduced zero and recover the octic projective point for entry 12."""

from wedge11 import R, Z, read, matrix, basis, comb, flatten, bits, pack, save
from short11 import dual


def run():
    w = Z([list(map(int, read("conic_zero11_12")))])
    doc = read("scred11")
    assert w.ncols() == 24 and w.rank() == 1 and len(doc["forms"]) == 8
    for f in doc["forms"]:
        G = Z(24, 24, list(map(int, f)))
        assert w * G * w.transpose() == Z(1, 1)
    P = matrix(read("scnorm11")["P"])
    O = matrix(read("ob11_12"))
    v = R(w) * matrix(doc["X"])
    h = (R([v.entries()[:16]]) * P).entries() + (R([v.entries()[16:]]) * O).entries()
    E = basis(12)
    xyz = [comb(h[j : j + 8], E) for j in range(0, 24, 8)]
    assert xyz[2] != 0
    C = R([[t for x in xyz for t in flatten(x * y)] for y in E])
    L, G = dual(C)
    assert L * C == R(G) and L.det()
    point = [comb(G.tolist()[0][j : j + 8], E) for j in range(0, 24, 8)]
    assert all(x * point[2] == z * xyz[2] for x, z in zip(xyz, point))
    print(
        "reduced zero and projective representative", bits(w), bits(Z([G.tolist()[0]]))
    )
    save("norm_point11_12", pack([point]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
