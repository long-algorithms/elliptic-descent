"""Verify an octic point and its tangent in Fisher 16, model two."""

from reduce_comp16 import (
    M,
    L,
    K,
    read,
    unpack,
    entries,
    matrix,
    congruence,
    A,
    Q,
    basis,
)
from third_pencil import setup, det

P, T = 1, M(629)


def section(B):
    return congruence(B, [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, T]])


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def data():
    f = read("compressed16")
    m = int(f["modulus"])
    c = unpack(f["scalar"])
    B = matrix(list(map(unpack, f["quad"])))
    U = [
        [
            sum(a * Q(t) for a, t in zip(basis, row[k : k + 4])) / L(m)
            for k in range(0, 16, 4)
        ]
        for row in f["change"]
    ]
    assert (
        det(U) != 0
        and c != 0
        and [[z * c for z in row] for row in congruence(A, U)] == B
    )
    return U, B, A


def check(doc, model):
    U, B, A = model
    assert len(doc) == 3 and all(len(row) == 8 for row in doc)
    x = list(map(unpack, doc))
    assert any(z != 0 for z in x) and congruence(section(B), [x]) == [[M(0)]]
    w = [x[0], x[1], P * x[2], T * x[2]]
    assert congruence(B, [w]) == [[M(0)]]
    v = [dot(w, list(map(M, col))) for col in zip(*U)]
    gamma = [dot(row, v) for row in A]
    assert any(z != 0 for z in gamma) and dot(v, gamma) == 0
    return v, gamma


def original(v, gamma):
    # Reconstruct the two relations from the ten product columns.
    K0, L0, M0, H, J, D, d, q = setup(16)

    def lv(z):
        return L(*[K(*t) for t in z])

    t = M(*map(lv, read("fixed2_16")["fixed"]))
    scale = M(*map(lv, read("short_comp_16")["mul"]))
    assert scale != 0
    Q = [
        [t * M(lv(a.bar().save())) + M(lv(b.bar().save())) for a, b in zip(g, h)]
        for g, h in zip(H, J)
    ]
    polar = [dot(row, v) for row in Q]
    assert [scale * a for a in polar] == gamma
    assert dot(polar, v) == 0
    return Q, polar


def run():
    doc = read("conic_point16")
    v, gamma = check(doc, data())
    original(v, gamma)
    assert max(abs(int(x)).bit_length() for row in doc for x in row) == 3833
    print(
        "Nonzero conic point, original companion point and all four tangent coefficients verified"
    )
    return v, gamma


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
