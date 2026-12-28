"""Independent exact replay without differentiation or coefficient solving."""

from math import isqrt
from trace12 import Q, read, alpha, data, k, d, dot


def sqrtq(q):
    assert q > 0
    u = Q(isqrt(int(q.numerator)), isqrt(int(q.denominator)))
    assert u * u == q
    return u


def test_fibre(w, i):
    a, f, b, ell, u2 = data(i)
    K = type(f)
    v = dot([K(*map(Q, c)) for c in w["coeff"]], b)
    beta = K(*map(Q, w["beta"]))
    assert w["sign"] == 1
    assert a == beta * f * v * v
    a.inv()
    ell.inv()
    assert a.norm() == u2 * ell * ell
    print("Exact identity on fibre", i, flush=True)


def verify(w):
    a, b = map(Q, w["beta"])
    m = sqrtq(a * a - d * b * b)
    assert b
    assert set(w["scales"]) == set(map(str, read("eighth_12")["options"]))
    for scale, s in w["scales"].items():
        assert s["orientation"] in (-1, 1)
        A = 2 * alpha(int(scale)) * (a + s["orientation"] * m)
        x, y = map(Q, s["lam"])
        assert x * x - k * y * y == s["norm"]
        sqrtq(A / s["norm"])
        print("Scale", scale, "norm", s["norm"])
    for i in [0, 1]:
        test_fibre(w, i)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    verify(read("trace_12"))
