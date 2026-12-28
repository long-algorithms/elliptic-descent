"""Replay the two quartic norm solves from three-dimensional restrictions."""

from check_reduce2 import K, L, M, delta, q, read
from scalar2_12 import load
from trace12 import alpha
from recover_point12 import solve, integral, R


def recover():
    doc = read("planes2_12")
    b = load("scalar2_12")
    x, y, z = [K(*t) for t in doc["theta"]]
    assert z and x * x - delta * y * y == b.norm() * z * z
    theta = M(L(x / z), L(y / z))
    a, c, s, t = [K(*u) for u in doc["change"]]
    j = M(L(a), L(c)) / M(L(s), L(0, t))
    assert j.norm().b == 0
    for scale in read("eighth_12")["options"]:
        h = (M(b) + theta) * 2 / M(alpha(scale)) * j
        k = (b.a + x / z) * 4 / K(alpha(scale)) * j.norm().a
        assert h.norm() == 2 * b / L(alpha(scale)) * L(k)
        diag = [K(1), -delta, -k, k * q * delta]
        plane = doc["planes"][str(scale)]
        U = [[K(*row[i : i + 2]) for i in range(0, 8, 2)] for row in plane["rows"]]

        def pair(v, w):
            return sum(x * y * d for x, y, d in zip(v, w, diag, strict=True))

        G = [[pair(v, w) for w in U] for v in U]
        assert all(not x.b for row in G for x in row)
        A, _ = integral(R([[x.a for x in row] for row in G]))
        assert A.det() != 0
        r = solve(A, [plane["factor"]])
        v = [sum(x * y for x, y in zip(r, col, strict=True)) for col in zip(*U)]
        assert any(v) and pair(v, v) == 0
        a0, a1, a2, a3 = v
        u = M(L(a0), L(a1)) / M(L(a2), L(0, a3))
        assert u.norm() == L(k)
        w = h / u
        assert w.norm() == 2 * b / L(alpha(scale))
        print(scale, "reconstructed a verified norm solution")
        yield scale, w


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    list(recover())
