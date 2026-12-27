"""Generate p-adic C6 points with exact Hensel certification."""

import json
import sys
from itertools import combinations, product
from math import isqrt
from pathlib import Path

from audit8 import I3, Q, cons, ij, ij4, issq, value, vp
from check_c5 import g
from check_local import real
from descent import assign, image
from fifth import real_label
from find_c5 import P, candidates, evalq, label, lift, val
from scale7 import Fr, gcd, lcm, prim
from witnesses import curved, flat, residual, section, smooth, step

scales = {3: 739059, 12: 41610, 13: -28490, 16: 1122}


def arch(f, g0, h, m, o, E, O):
    for i in [0, *[k for j in range(1, 150) for k in [j, -j]]]:
        r, _, q = section(f, g0, i)
        if not q or not f[9]:
            continue
        for t in q.polrootsreal():
            l = int((t * 10**8).floor())
            a, b = P(l) / 10**8, P(l + 1) / 10**8
            w = [i, l, l + 1]
            if not (
                P.subst(q, "x", a) * P.subst(q, "x", b) < 0
                and P.subst(r, "x", a) * P.subst(r, "x", b) > 0
            ):
                continue
            if real_label(w, f, g0, h) != int(m < 0):
                continue
            for sign in [1, -1]:
                try:
                    if real(o, w, E, [sign * u for u in O]) == 1:
                        return w + [sign]
                except ArithmeticError:
                    pass
    raise ValueError("Real")


def proot(q, p, n):
    a, b = q.numerator, q.denominator
    v = val(a, p) - val(b, p)
    assert not v % 2
    e = v // 2
    t = q / (Q(p) ** v)
    r = int((P(t.numerator) / t.denominator + P(f"O({p}^{n})")).sqrt().lift())
    return Q(p) ** e * r


def checkpt(f, g0, h, m, E, O, x, w, p):
    u, v = g(f, x), g(g0, x)
    d = min(val(u[i] * v[j] - u[j] * v[i], p) for i, j in combinations(range(4), 2))
    n = min(val(evalq(q, x), p) for q in [f, g0])
    ex = n - d
    assert n > 2 * d and any(y % p for y in x)
    W = Q(evalq(h, x), m)
    e = min(ex - val(m, p), vp(W - w * w, p))
    assert vp(w, p) >= 0 and e > 2 * vp(w * 2, p)
    ew = e - vp(2 * w, p)
    ret = value(x, E, ij4) + w * value(x, O, I3)
    err = min(ew, ex) + min(vp(c, p) for c in E + O)
    assert ret and err > vp(ret, p) + 2 * (p == 2) and issq(ret, p)
    return min(ex, ew), err - vp(ret, p)


def finite(f, g0, h, m, E, O, p, seed, n):
    def sources():
        yield from candidates(f, g0, p, 80 if p > 2 else 175, seed)
        if p == 2:
            yield from deep(f, g0, p, 175)

    for ix, x in enumerate(sources()):
        H = evalq(h, x)
        if not H or label(H * m, p):
            continue
        x = lift(f, g0, x, p, n)
        W = Q(evalq(h, x), m)
        if not issq(W, p):
            continue
        w0 = proot(W, p, n)
        A = value(x, E, ij4)
        B = value(x, O, I3)
        for w in [w0, -w0]:
            q = A + w * B
            if not issq(q, p):
                continue
            e, d = checkpt(f, g0, h, m, E, O, x, w, p)
            print(p, "candidate", ix, "precision", e, d, flush=True)
            assert e >= 200 and d >= 180
            return [x, [w.numerator, w.denominator]]
    raise ValueError(("none", p))


def deep(f, g0, p, n):
    F, G = curved(f), curved(g0)

    def rec(A, B, V, d):
        if d >= 26:
            return
        for v in residual(A, B, p):
            j = v.index(1)
            if smooth(A, B, v, p):
                a, b = flat(A).python(), flat(B).python()

                def sub(v, t, a=a, b=b, j=j):
                    if t == 4 or p != 2:
                        X = lift(a, b, v, p, n + 25)
                        z = V * P(X).Col()
                        e = int(z.content().valuation(p))
                        if e >= 12:
                            return
                        yield [int(c // p**e) % p**n for c in z.python()]
                        return
                    for k in product(range(2), repeat=3):
                        k = list(k)
                        k.insert(j, 0)
                        y = [u + h * 2**t for u, h in zip(v, k)]
                        if (
                            evalq(a, y) % 2 ** (t + 1)
                            == evalq(b, y) % 2 ** (t + 1)
                            == 0
                        ):
                            yield from sub(y, t + 1)

                yield from sub(v, 1)
            else:
                T = P.matconcat(
                    [P(v).Col() if i == j else p * P.matid(4)[i] for i in range(4)]
                )
                if int((V * T).content()) % p:
                    yield from rec(*step(A, B, T), V * T, d + 1)

    yield from rec(F, G, P.matid(4), 0)


I = [[(i,) for i in range(4)], ij, I3, ij4]


def square(a):
    q = Fr(isqrt(a.numerator), isqrt(a.denominator))
    assert q * q == a
    return q


def calc(o, l, r, mu):
    a, b, k = mu

    def trace(v):
        return [a * Fr(*u[0]) + l["D"] * b * Fr(*u[1]) for u in v]

    # (u2+w*u1+(u4+w*u3)/v)/w
    qs = [trace(l["plane"]), trace(l["H"])] + [
        [k * Fr(x) for x in r[name]] for name in ("B", "A")
    ]
    c = prim(qs, o)
    return [[z / c for z in v] for v in qs], c


def terms(o, l, r, mu, k6, beta):
    ev, od, c = cons(o)
    co = c * k6
    v0, v1 = [[x / co for x in z] for z in (ev, od)]
    top, _ = calc(o, l, r, mu)
    b, a, zeta = beta
    d = o["D"]

    def trace(z):
        return [b * Fr(*x[0]) + d * a * Fr(*x[1]) for x in o[z]]

    C = square((b * b - d * a * a) * co)
    assert C == Fr(zeta)
    bot = [trace("L"), trace("cross")]
    k = prim(bot, o)
    k = Fr(gcd(k.numerator, C.numerator), lcm(k.denominator, C.denominator))
    return v0, v1, top, [[x / k for x in z] for z in bot], C / k


def expand(x, p, q):
    return [value(x, a, b) for a, b in zip(q, I)]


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

    v = sign * proot(v2, p, 245)
    assert vp(w, p) >= 0
    err = min(err, vp(v * v - v2, p))
    assert err > 2 * vp(2 * v, p)
    e0 = min(ex, ew, err - vp(2 * v, p))
    e0 += 2 * min(0, vp(v, p))
    h, g, b, a = expand(x, p, top)
    j, k = expand(x, p, bot)
    y = (g + w * h) * v + a + w * b
    z = (k + w * j + C * v) * v
    ey = e0 + min(vp(r, p) for row in top for r in row)
    ez = e0 + min([vp(C, p)] + [vp(r, p) for row in bot for r in row])
    assert y and z
    assert ey > vp(y, p) + 2 * vp(2, p) and ez > vp(z, p) + 2 * vp(2, p)
    return y / z, v, min(ey - vp(y, p), ez - vp(z, p))


def real7(o, T, coord):
    from flint import arb, ctx

    ctx.prec = 1900
    ix, lo, hi, sw = coord
    a, b = Fr(lo, 10**8), Fr(hi, 10**8)

    def point(t):
        def core(f):
            return f[9], f[3] + ix * f[6] + t * f[8], value([1, ix, t, 0], f, ij)

        j, k, l = core(o["F"])
        r, s, u = core(o["G"])
        x = j * s - r * k
        return [x, ix * x, x * t, r * l - j * u]

    def test(q):
        return value(point(q), o["F"], ij)

    assert test(a) * test(b) < 0 and point(a)[0] * point(b)[0] > 0
    L, R, q = lo, hi, 10**8

    def poly(n, d):
        def core(f):
            return (
                f[9],
                (f[3] + ix * f[6]) * d + n * f[8],
                value([d, d * ix, n, 0], f, ij),
            )

        p, z, c = core(o["F"])
        u, v, w = core(o["G"])
        k = p * v - u * z
        return value([d * k, d * k * ix, n * k, u * c - p * w], o["F"], ij)

    pos = poly(L, q) > 0
    for _ in range(1250):
        t = L + R
        L, R, q = 2 * L, 2 * R, 2 * q
        if (poly(t, q) > 0) == pos:
            L = t
        else:
            R = t
    a, b = Fr(L, q), Fr(R, q)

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
    for w in [sw * W.sqrt()]:
        f = val(v0, ij4) + w * val(v1, I3)
        if f > 0:
            for sign in (1, -1):
                v = sign * f.sqrt()
                r = ((g + w * h) * v + a + w * b) / ((k + w * j + real(C) * v) * v)
                if r < 0:
                    yield -1, sign
                if r > 0:
                    yield 1, sign


def tryw(o, T, x, w, p, scale):
    for a in (w, -w):
        z = value(x, T[0], ij4) + a * value(x, T[1], I3)
        if not issq(z, p):
            continue
        for sign in (1, -1):
            try:
                r, v, err = adic(x, a, p, o, T, sign)
            except AssertionError:
                continue
            if issq(r / scale, p) and err > 60:
                return [x, [a.numerator, a.denominator], [v.numerator, v.denominator]]


def find(o, T, prev, p, scale):
    x, w = prev
    hit = tryw(o, T, x, Fr(*w), p, scale)
    if hit:
        return hit
    f, g, h, m = (o[n] for n in ("F", "G", "f", "m"))

    def sources():
        if p == 2:
            yield from deep(f, g, p, 185)
        else:
            yield from candidates(f, g, p, 24 if p > 19 else 60, x)
            if p < 17:
                yield from deep(f, g, p, 90)

    for ix, y in enumerate(sources()):
        z = evalq(h, y)
        if not z or label(z * m, p):
            continue
        x = lift(f, g, y, p, 460 if p == 2 else 260)
        W = Fr(evalq(h, x), m)
        if not issq(W, p):
            continue
        w = proot(W, p, 355)
        a = tryw(o, T, x, w, p, scale)
        if a:
            return a
    raise ArithmeticError(("No point", p))


def infinity(o, T, co, scale):
    def sections():
        yield co
        yield [*co[:3], -co[3]]
        f, g, h, m = (o[n] for n in ("F", "G", "f", "m"))
        for i in [0, *[k for j in range(1, 100) for k in [j, -j]]]:
            r, _, q = section(f, g, i)
            if not q or not f[9]:
                continue
            for t in q.polrootsreal():
                l = int((t * 10**8).floor())
                a, b = P(l) / 10**8, P(l + 1) / 10**8
                w = [i, l, l + 1]
                if not (
                    P.subst(q, "x", a) * P.subst(q, "x", b) < 0
                    and P.subst(r, "x", a) * P.subst(r, "x", b) > 0
                ):
                    continue
                if real_label(w, f, g, h) != int(m < 0):
                    continue
                for sign in [1, -1]:
                    yield w + [sign]

    for q in sections():
        for y, sign in real7(o, T, q):
            if y * scale > 0:
                return q + [sign]
    raise ArithmeticError("No real point")


def rebuild(i, src, index=0):
    def load(name):
        return json.loads((src / f"{name}.json").read_text())

    o = load(f"dlfour{i}_{7 if i == 13 else 1}")
    ec = load(f"lfour{i}_{7 if i == 13 else 1}")[0]
    l, r, beta = [load(f"{name}_{i}") for name in ("comp7", "lift7", "beta")]
    c5 = load("c5_13_7" if i == 13 else f"c5_{i}")
    S, A, B = [ec[q] for q in ["S", "A", "B"]]
    s = scales[i]
    a, b, q = r["mu"]
    T = terms(o, l, r, (int(a), int(b), Fr(q)), s, beta)
    E, O = T[:2]
    f, g0, h, m = [o[z] for z in ["F", "G", "f", "m"]]
    inf = arch(f, g0, h, m, o, E, O)
    c6 = {}
    sign, _ = next(real7(o, T, inf))
    offsets = {0: int(sign < 0)}
    for p in S[1:]:
        n = 500 if p == 2 and i == 3 else 420 if p == 2 else 285
        x, w = finite(f, g0, h, m, E, O, p, c5[str(p)][0], n)
        c6[str(p)] = [x, w]
        y, _, _ = adic(x, Fr(*w), p, o, T)
        offsets[p] = label(y.numerator * y.denominator, p)
    groups = {p: image(A, B, p) for p in S}
    sol = assign(S, groups, offsets)
    print(i, "seventh step", len(sol), "admissible scales", flush=True)
    scale = r["scale"] if index is None else sol[index]
    assert scale in sol
    c7 = {str(p): find(o, T, c6[str(p)], p, scale) for p in S[1:]}
    inf7 = infinity(o, T, inf, scale)
    for name, obj in [
        ("places8", c6),
        ("real6", inf),
        ("scales", sol),
        ("direct7", c7),
        ("real7", inf7),
    ]:
        Path(f"rebuilt_{name}_{i}.json").write_text(json.dumps(obj))
    print(i, "seventh scale", scale, "verified places", len(S), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    rebuild(
        int(sys.argv[1]),
        Path(sys.argv[2]) if len(sys.argv) > 2 else Path("."),
        int(sys.argv[3]) if len(sys.argv) > 3 else None,
    )
