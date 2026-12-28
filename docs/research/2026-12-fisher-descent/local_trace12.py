"""Finite-place evaluation of h_0 for both eighth scales, conditional on audit_inputs.py."""

from cypari2 import Pari
from read8 import finite_points
from trace12 import half, system, dot, rat, read, Q, alpha, e, d
from check_trace12 import sqrtq
from functools import lru_cache

gp = Pari()
gp.allocatemem(128 * 1024**2, silent=True)


def balls(p, precision):
    err = gp(f"O({p}^{precision})")

    @lru_cache(maxsize=1024)
    def exact(x):
        return gp(int(x.numerator)) / int(x.denominator)

    class Ball:
        def __init__(self, x=0):
            if type(x) == Ball:
                self.v = x.v
            elif type(x) == type(err):
                self.v = x
            else:
                self.v = exact(rat(x))

        def __neg__(self):
            return Ball(-self.v)

        def __add__(self, o):
            return Ball(self.v + Ball(o).v)

        __radd__ = __add__

        def __sub__(self, o):
            return self + -o

        def __rsub__(self, o):
            return -self + o

        def __mul__(self, o):
            return Ball(self.v * Ball(o).v)

        __rmul__ = __mul__

        def inv(self):
            assert self.v != 0
            return Ball(1 / self.v)

        def __truediv__(self, o):
            return self * Ball(o).inv()

        def __rtruediv__(self, o):
            return self.inv() * o

        # Congruence to working precision, never used to prove an identity.
        def __eq__(self, o):
            return (self - Ball(o)).v == 0

    return lambda x: Ball(exact(rat(x)) + err)


@lru_cache(None)
def constants(scale):
    doc = read("trace_12")
    a, b = map(Q, doc["beta"])
    entry = doc["scales"][str(scale)]
    m = sqrtq(a * a - d * b * b) * entry["orientation"]
    al = alpha(scale)
    c = sqrtq(2 * al * (a + m) / entry["norm"])
    return (
        al,
        m,
        c,
        list(map(Q, entry["lam"])),
        [list(map(Q, pair)) for pair in doc["coeff"]],
    )


def value(scale, X, w, v, R, z):
    al, m, c, lam, coeff = constants(scale)
    x, B, g, ell, h, D0, u2 = half(X, w, v)
    f, basis = system(X, w, v, D0)
    K = type(f)
    V = v * D0
    root = dot([K(a, b) for a, b in coeff], basis)
    u = R * m * root.norm() / (V * ell)
    assert u * u == u2 and z * z * al == f.a + R / V
    b = K(z, f.b / (z * al))
    assert b * b * al == 2 * f
    G = g + u * ell
    q = K(G, h) / (root * b)
    t = 2 * q.a / c
    H = x + B * u
    D = type(x)(*lam) * H
    assert H.norm() == G and D.norm() == t * t
    return 2 * (D.a + t)


def run():
    for p in e["S"][1:]:
        out = []
        for scale in read("eighth_12")["options"]:
            for P in finite_points(12, p, scale):
                cv = balls(p, P.precision)
                v = value(scale, list(map(cv, P.X)), *map(cv, P[1:5])).v
                assert v != 0
                a = int(v.valuation(p))
                n = int(v.padicprec(p)) - a
                assert n > 2 * (p == 2)
                unit = gp.lift(v / gp(p) ** a)
                out.append(
                    (a, int(unit) % 8 if p == 2 else int(gp.kronecker(unit, p)), n)
                )
        print(
            p,
            len(out),
            min(r[2] for r in out),
            " ".join(f"{a}/{c}" for a, c, n in out),
            flush=True,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
