"""Reconstruct both scalar norms via three-plane restrictions over Q."""

from recover_half2_16 import rational, prim, gp
from reduce_comp16 import read, K, L, M, unpack, R, Z, integral, q, delta, d
from scalar2_16 import load
from trace16 import alpha


def restrictions(C):
    a, b = [R(2 * len(C), 2 * len(C)) for _ in range(2)]
    for i, u in enumerate(C):
        j = 2 * i
        a[j, j] = u.a
        a[j + 1, j] = a[j, j + 1] = d * u.b
        a[j + 1, j + 1] = d * u.a
        b[j, j] = u.b
        b[j + 1, j] = b[j, j + 1] = u.a
        b[j + 1, j + 1] = d * u.b
    return [integral(F)[0] for F in [a, b]]


def reconstruct():
    doc = read("planes2_16")
    B = load("scalar2_16")
    t = unpack(doc["theta"])
    assert t.norm() == L(B.norm()) and t.a.b == t.b.b == 0
    for scale in read("eighth_16")["options"]:
        alpha0 = alpha(scale)
        k = 4 * (B.a + t.a.a) / K(alpha0)
        P = 2 * (M(B) + t) / M(L(alpha0))
        assert k != 0 and P.norm() == 2 * B * L(k) / L(alpha0)
        A, J = restrictions([K(1), -delta, -k, k * delta * q])
        Y = Z([list(map(int, row)) for row in doc["planes"][str(scale)]])
        assert Y * J * Y.transpose() == Z(3, 3)
        H = prim(Y * A * Y.transpose())
        assert H.det() != 0
        for r in [
            132309797,
            25771080061,
            1257407993981,
            31460296808975052047534969,
            57937714273758976081037312753301190156767893542115125240452191,
        ]:
            gp.addprimes(r)
        v = rational(H)
        assert v
        u = [sum(a * int(b) for a, b in zip(v, col)) for col in Y.transpose().tolist()]
        a, b, c, f = [x + y * K(0, 1) for x, y in zip(u[::2], u[1::2])]
        assert a * a - delta * b * b == k * (c * c - delta * q * f * f)
        w = P * M(L(c), L(0, f)) / M(L(a), L(b))
        assert w.norm() * L(alpha0) == 2 * B
        print(
            scale,
            "norm solution verified, same as stored",
            w == unpack(read("scalar2_16")["solutions"][str(scale)]),
            flush=True,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    reconstruct()
