"""Norm witness and a second half-divisor over the octic field, Fisher 16."""

from reduce_comp16 import M, read, unpack, matrix, congruence
from norm_comp16 import reduced, check as pullback, mul as multiply
from comp_tangent16 import check as tangent, data, dot
from check_comp_transfer16 import products


def point(doc):
    assert len(doc) == 3 and all(len(row) == 8 for row in doc)
    x, y, t = map(unpack, doc)
    assert t != 0 and congruence(reduced(), [[x, y]]) == [[t * t]]
    return x, y, t


def normalize():
    x, y, t = point(read("norm_point16"))
    _, Z = pullback()
    v = multiply([[x, y]], Z)[0]
    R = matrix(list(map(unpack, read("transfer_comp16"))))
    b = multiply([v], R)[0]
    assert dot(b, v) == t * t
    # Work homogeneously. Dividing through by t causes coefficient swell.
    residual = [[b[i] * b[j] - t * t * R[i][j] for j in range(4)] for i in range(4)]
    assert residual[0][0] != 0
    for i in range(1, 4):
        for j in range(i, 4):
            assert residual[i][j] * residual[0][0] == residual[i][0] * residual[0][j]
    _, gamma = tangent(read("conic_point16"), data())
    return b, [t * c for c in gamma], t


def forms(b, g):
    # m, A and B as linear forms on the eight rows (Y^(2), X).
    cols = products()[:4]
    m = list(map(M, cols[0]))
    A = [dot(b, list(map(M, row))) for row in zip(*cols)]
    B = [dot(g, [M(x.bar()) for x in row]) for row in zip(*cols)]
    return m, A, B


def half_coefficients():
    b, g, _ = normalize()
    return forms(b, g)


def evaluate(m, A, B, n):
    # Values at a point on the common affine chart. n fixes the relative sign.
    assert n != 0 and m + n != 0
    return (n * A + m * B) / (n * (m + n))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    x, y, z = point(read("norm_point16"))
    X, Y, Z = point(read("norm_alt16"))
    assert x * Z != X * z
    m, A, B = half_coefficients()
    assert all(any(y != 0 for y in row) for row in (m, A, B))
    print(
        "Octic norm witness, rank-one residual and all three half-section forms checked"
    )
