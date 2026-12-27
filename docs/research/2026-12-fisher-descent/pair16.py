"""Verify the seventh pairing after replaying the earlier covering certificates."""

from itertools import combinations

from cert16 import characters, rows
from core16 import K, o, read, scale
from geometry16 import check_geom, rebuild
from local7 import I3, Fr, expand, ij, ij4, issq, root, value, vp
from pairs7 import get, local_sign
from scale7 import prim


def inputs():
    data = read("theta7.json")
    check_geom(data)
    b = rebuild(data)
    u, v, t = data["norm"]
    h = data["h"]
    _, T, c7, S = get()
    characters(data, b, T)
    assert t and u * u - K * v * v == c7 * h * t * t
    R, I = rows(scale(b, [u, v]))
    d = prim(I, o)
    assert d == 641101494
    return R, I, d, T, S


def point(p, T):
    x, w, sgn = read("direct7.json")[str(p)]
    w = Fr(*w)
    F, G = o["F"], o["G"]

    def grad(a):
        r = [0] * 4
        for (i, j), c in zip(ij, a):
            r[i] += c * x[j]
            r[j] += c * x[i]
        return r

    a, b = grad(F), grad(G)
    D = min(vp(a[i] * b[j] - a[j] * b[i], p) for i, j in combinations(range(4), 2))
    n = min(vp(value(x, g, ij), p) for g in (F, G))
    assert n > 2 * D
    ex = n - D
    u = Fr(value(x, o["f"], ij), o["m"])
    e = min(ex - vp(o["m"], p), vp(w * w - u, p))
    assert e > 2 * vp(2 * w, p)
    ew = e - vp(2 * w, p)
    ev, od, _top, bot, C = T
    z = value(x, ev, ij4) + w * value(x, od, I3)
    v = sgn * root(z, p, 70)
    err = min(vp(v * v - z, p), min(ex, ew) + min(vp(r, p) for r in ev + od))
    assert min(vp(w, p), vp(v, p)) >= 0 and err > 2 * vp(2 * v, p)
    e0 = min(ex, ew, err - vp(2 * v, p))
    j, k = expand(x, p, bot)
    V = (k + w * j + C * v) * v
    eV = e0 + min([vp(C, p)] + [vp(r, p) for a in bot for r in a])
    return x, w, v, V, e0, eV


def evaluate(p, T, R, I, d):
    x, w, v, V, e0, eV = point(p, T)

    def piece(row):
        a, b, c, f = expand(x, p, row)
        return (a * w + b) * v + c * w + f, e0 + min(
            vp(q, p) for vec in row for q in vec
        )

    U, eU = piece(R)
    J, eJ = piece(I)
    g = U * U - K * J * J
    err = min(eU + min(vp(U, p), eU), vp(K, p) + eJ + min(vp(J, p), eJ))
    assert issq(g, p), (p, "nonsquare", vp(g, p), err)
    Y = root(g, p, 70)
    err = min(err, vp(Y * Y - g, p))
    assert err > 2 * vp(2 * Y, p)
    e = min(eU, err - vp(2 * Y, p))
    signs = []
    for j in [1, -1]:
        t = U + j * Y
        assert V and t and min(e - vp(t, p), eV - vp(V, p)) > 2 * vp(Fr(2), p), (
            p,
            e,
            eV,
            vp(t, p),
            vp(V, p),
        )
        a = t / (d * V)
        signs.append(local_sign(p, a))
        print(
            p,
            j,
            "valuation",
            vp(a, p),
            "margin",
            min(e - vp(t, p), eV - vp(V, p)),
            "sign",
            signs[-1],
            flush=True,
        )
    assert signs[0] == signs[1]
    return signs[0]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    from math import prod

    from pairs7 import verify

    verify()
    R, I, d, T, S = inputs()
    signs = [evaluate(p, T, R, I, d) for p in S]
    assert signs == [1, 1, -1, -1, -1]
    print("Theta_7(35,1365)", prod(signs))
