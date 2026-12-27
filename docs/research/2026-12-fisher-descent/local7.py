from scale7 import calc, prim, Fr, gcd, lcm
from audit8 import ij4, ij, I3, vp, issq, value, cons
from math import isqrt
from sympy import sqrt_mod
from itertools import combinations

I = [[(i,) for i in range(4)], ij, I3, ij4]


def square(a):
    q = Fr(isqrt(a.numerator), isqrt(a.denominator))
    assert q * q == a
    return q


def terms(o, l, r, mu):
    ev, od, c = cons(o)
    co = c * 10230
    v0, v1 = [[x / co for x in z] for z in (ev, od)]
    top, h = calc(o, l, r, mu)
    b = 1674430678894159878792723677300947472503768194
    a = 86297335720578045581755366202937134460533
    d = o["D"]

    def trace(z):
        return [b * Fr(*x[0]) + d * a * Fr(*x[1]) for x in o[z]]

    C = square((b * b - d * a * a) * co)
    bot = [trace("L"), trace("cross")]
    k = prim(bot, o)
    k = Fr(gcd(k.numerator, C.numerator), lcm(k.denominator, C.denominator))
    return v0, v1, top, [[x / k for x in z] for z in bot], C / k


def expand(x, p, q):
    return [value(x, a, b) for a, b in zip(q, I)]


def root(u, p, n):
    e = vp(u, p) // 2
    assert issq(u, p), (p, e)
    a = u / Fr(p) ** (2 * e)
    r = Fr(p) ** e * int(sqrt_mod(a.numerator * pow(a.denominator, -1, p**n), p**n))
    return r


def adic(x, w, p, o, T, sign=1):
    assert any(u % p for u in x)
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
    ev, od, top, bot, C = T
    v2 = value(x, ev, ij4) + w * value(x, od, I3)
    err = min(ex, ew) + min(vp(r, p) for r in ev + od)
    assert sign in (-1, 1)
    v = sign * root(v2, p, 70)
    assert vp(v, p) >= 0 and vp(w, p) >= 0
    err = min(err, vp(v * v - v2, p))
    assert err > 2 * vp(2 * v, p)
    e0 = min(ex, ew, err - vp(2 * v, p))
    h, g, b, a = expand(x, p, top)
    j, k = expand(x, p, bot)
    y = (g + w * h) * v + a + w * b
    z = (k + w * j + C * v) * v
    ey = e0 + min(vp(r, p) for row in top for r in row)
    ez = e0 + min([vp(C, p)] + [vp(r, p) for row in bot for r in row])
    assert y and z
    assert ey > vp(y, p) + 2 * vp(2, p) and ez > vp(z, p) + 2 * vp(2, p)
    return y / z


def real7(o, T):
    from flint import ctx, arb

    ctx.prec = 1300
    a, b = Fr(-70137017, 10**8), Fr(-70137016, 10**8)

    def point(t):
        def core(f):
            return f[9], f[3] + t * f[8], f[0] + t * f[2] + t * t * f[7]

        j, k, l = core(o["F"])
        r, s, u = core(o["G"])
        x = j * s - r * k
        return [x, 0, x * t, r * l - j * u]

    def test(q):
        return value(point(q), o["F"], ij)

    assert test(a) * test(b) < 0 and point(a)[0] * point(b)[0] > 0
    for _ in range(850):
        h = (a + b) / 2
        if test(a) * test(h) < 0:
            b = h
        else:
            a = h

    def real(u):
        return arb(u.numerator) / u.denominator

    t = real(a).union(real(b))
    x = point(t)

    def val(q, I):
        return value(x, [real(z) for z in q], I)

    v0, v1, top, bot, C = T
    h, g, b, a = [val(q, h) for q, h in zip(top, I)]
    j, k = [val(q, h) for q, h in zip(bot, I)]
    W = val(o["f"], ij) / o["m"]
    assert W > 0
    for w in (W.sqrt(), -W.sqrt()):
        f = val(v0, ij4) + w * val(v1, I3)
        if f > 0:
            for v in (f.sqrt(), -f.sqrt()):
                r = ((g + w * h) * v + a + w * b) / ((k + w * j + real(C) * v) * v)
                if r < 0:
                    return True
    return False
