"""Verify an octic point and its tangent in Fisher 12, model two."""

from check_reduce2 import (
    M,
    L,
    K,
    unpack,
    entries,
    read,
    verify,
    inputs,
    matrix,
    congruence,
)
from section12 import P, T, section
from third_pencil import setup


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def data():
    U, B = verify(*inputs())
    A = matrix([unpack(row) for row in read("short_comp_12")["quad"]])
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
    K0, L0, M0, H, J, D, d, q = setup(12)

    def lv(z):
        return L(*[K(*t) for t in z])

    t = M(*map(lv, read("fixed2_12")["fixed"]))
    scale = M(*map(lv, read("short_comp_12")["mul"]))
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
    doc = read("conic_point12")
    v, gamma = check(doc, data())
    original(v, gamma)
    assert max(abs(int(x)).bit_length() for row in doc for x in row) == 1009
    print(
        "Nonzero conic point, original companion point and all four tangent coefficients verified"
    )
    return v, gamma


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
