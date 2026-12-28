"""Evaluate the mixed function on the stored branches."""

from fractions import Fraction
from flint import arb, ctx
from components16 import components, balls, gp
from fibre9 import Q, dot, extension, rat
from check_bar2_16 import first, model_one, second, normalize
from reduce_comp16 import q, delta, read
from descend2_16 import multipliers
from trace16 import e, d, alpha
from lastnorm16 import check
from eta_lift import symbol
from read8 import finite_points, real_points
from orientation import identify


def prepare(coeff):
    return {s: ([x * mu for x in coeff], check(s)) for s, mu in multipliers()}


def value(scale, data, X, w, v, R, z):
    h0, u, b, f, U = components(scale, X, w, v, R, z)
    K = type(b)
    L = extension(K, K(q.a, q.b))
    coeff, lam = data[scale]

    def toL(a):
        return L(K(a.a.a, a.a.b), K(a.b.a, a.b.b))

    x = dot([toL(t.a) for t in coeff], U)
    y = dot([toL(t.b) for t in coeff], U)
    S = dot(
        [L(*[K(*map(Q, a)) for a in t]) for t in read("star2_16")["coeff"]],
        first(X, w, v),
    )
    W = S / L(b)
    assert x * x - y * y * L(K(delta.a, delta.b)) == W * W
    H = x + W
    E = K(delta.a, delta.b) * y.norm()
    G = H.norm()
    doc = read("bar2_16")[str(scale)]
    J = dot([K(*map(Q, z)) for z in doc["coeff"]], model_one(X, w, v))
    A = K(*map(Q, doc["beta"]))
    assert (x.norm() + W.norm() + E) * f == A * J * J * K(u * u)
    T = b * (G + E) / (2 * J * u)
    B = toL(lam) * H
    assert T * T == B.norm()
    h2 = 2 * (B.a + T)
    return (b * h2 / K(h0)).bar()


def finite(data, p, s):
    pts = list(finite_points(16, p, s))
    rows = []
    for P in pts:
        cv = balls(p, P.precision)
        a = value(s, data, list(map(cv, P.X)), *map(cv, P[1:5]))
        v = [a.a.v, a.b.v]
        E = min(int(t.padicprec(p)) for t in v)
        pair = [Fraction(str(gp.lift(t))) for t in v]
        rows.append((pair, E, symbol(16, *pair, p, E)))
    if p == 3:
        for i, P in enumerate(pts):
            j = next(
                j
                for j, T in enumerate(pts)
                if P.R == T.R and P.z == -T.z and P[:3] == T[:3]
            )
            assert (
                identify(16, rows[i][0], rows[j][0], precision=(rows[i][1], rows[j][1]))
                == "T2"
            )
    return [t[2] for t in rows]


class Real:
    def __init__(self, x=0):
        if isinstance(x, Real):
            self.v = x.v
        elif isinstance(x, arb):
            self.v = x
        elif isinstance(x, tuple):
            self.v = arb(rat(x[0])).union(arb(rat(x[1])))
        else:
            self.v = arb(rat(x))

    def __neg__(self):
        return Real(-self.v)

    def __add__(self, y):
        return Real(self.v + Real(y).v)

    __radd__ = __add__

    def __sub__(self, y):
        return self + -Real(y)

    def __rsub__(self, y):
        return Real(y) + (-self)

    def __mul__(self, y):
        return Real(self.v * Real(y).v)

    __rmul__ = __mul__

    def inv(self):
        assert not self.v.contains(0)
        return Real(1 / self.v)

    def __truediv__(self, y):
        return self * Real(y).inv()

    def __rtruediv__(self, y):
        return self.inv() * Real(y)

    def __eq__(self, y):
        return self.v.overlaps(Real(y).v)


def real(data, s):
    out = []
    with ctx.workprec(4096):
        for P in real_points(16, s):
            a = value(s, data, list(map(Real, P.X)), *map(Real, P[1:5]))
            x, y = a.a.v, a.b.v * arb(d).sqrt()
            assert not (x + y).contains(0) and not (x - y).contains(0)
            from eta_lift import delta as hilbertarg

            c, h = hilbertarg(16)
            assert c > 0 and c * c > d * h * h
            out.append(1)
    return out


def run(data):
    result = {s: 1 for s in data}
    for p in e["S"]:
        for s in data:
            out = finite(data, p, s) if p else real(data, s)
            assert out and len(set(out)) == 1 and out[0] in (-1, 1)
            result[s] *= out[0]
            print(p, s, len(out), *out, flush=True)
    print("Stored products only", result, flush=True)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    b, g, _ = normalize()
    run(prepare(second(b, g)))
