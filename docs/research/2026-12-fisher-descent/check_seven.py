"""Verify the rational companion and enumerate locally soluble seventh scales.

The checker reads the certified C4/C5 equations from check_four and
check_five. Its terms() result uses the ordering in Fisher's local7.py.
"""

import json
import sys
from fractions import Fraction as R
from itertools import combinations
from math import gcd, lcm
from pathlib import Path

from flint import arb, ctx
from sympy import primerange, sqrt_mod

import check_five as five
import check_four as four
from audit_octic import Q, form, mons, projector, t, x
from check_local import value

SIXTH = {3: 739059, 12: 41610, 13: -28490, 16: 1122}


def read(path):
    return json.loads(Path(path).read_text())


def norm0(Y, d):
    return ((Y * Y.compose(*x, -t)) % (t * t - d)).subs({"t": 0})


def verify_companion(o, l):
    d = l["D"]
    assert d and not four.square(d)
    pr = projector(o)
    B = [form(list(map(Q, v)), mons(2)) for v in zip(*l["transfer"], strict=True)]
    assert len(B) == 10 and pr(B, 2).rank() == 8
    assert not any(pr([form(l[k], B) for k in ["F", "G"]], 2).entries())

    def ij(i, j):
        return B[four.ij.index(tuple(sorted([i, j])))]

    pairs = list(combinations(range(4), 2))
    minors = [
        ij(i, a) * ij(j, b) - ij(i, b) * ij(j, a) for i, j in pairs for a, b in pairs
    ]
    assert not any(pr(minors, 4).entries())

    def load(y):
        return Q(*y[0]) + t * Q(*y[1])

    m = t * t - d
    L, Z, H, V, P = [[load(y) for y in l[k]] for k in ("L", "Z", "H", "V", "plane")]
    l0 = list(map(Q, l["l0"]))

    def pull(a, b):
        return sum(ij(i, j) * a[i] * b[j] for i in range(4) for j in range(4)) % m

    W = form(o["f"], mons(2)) / o["m"]
    delta = load(l["d"])
    assert delta and any(P)
    diffs = [
        pull(l0, l0) - W,
        pull(l0, L) - form(H, mons(2)),
        pull(l0, Z) - form(V, mons(2)),
        (pull(L, L) - delta * pull(Z, Z) - form(P, x) ** 2) % m,
    ]
    assert not any(pr([u.subs({"t": j}) for u in diffs for j in [0, 1]], 2).entries())

    # Disjoint linear forms on the smooth companion give even divisors
    # of L ± sqrt(delta) Z, since their product equals P^2.
    def check(p, r):
        def red(y):
            a = R(*y[0]) + r * R(*y[1])
            return a.numerator * pow(a.denominator, -1, p) % p

        U, V = [[red(a) for a in l[k]] for k in ("L", "Z")]
        return five.disjoint(l["F"], l["G"], U, V, p)

    for p in primerange(101, 5000):
        if pow(d, (p - 1) // 2, p) != 1:
            continue
        try:
            if check(p, int(sqrt_mod(d, p))):
                return p
        except ValueError:
            pass
    raise ArithmeticError("Disjointness not verified")


def verify_product(o, l, r, c6):
    pr = projector(o)
    W = form(o["f"], mons(2)) / o["m"]

    def norms(z, names):
        d = z["D"]
        a, b = [
            form([Q(*s[0]) + t * Q(*s[1]) for s in z[k]], mons(j))
            for j, k in zip((2, 1), names, strict=True)
        ]
        P, U = norm0(a, d), norm0(b, d)
        return P + W * U, norm0(a + b, d) - P - U

    e, f = norms(o, ("cross", "L"))
    g, h = norms(l, ("H", "plane"))
    a = form(list(map(Q, r["A"])), mons(4))
    b = form(list(map(Q, r["B"])), mons(3))
    c = Q(c6.numerator, c6.denominator) * Q(r["h"])
    assert c and not any(pr([e * g + W * f * h - c * (a * a + W * b * b)], 8).entries())
    assert not any(pr([e * h + f * g - 2 * c * a * b], 7).entries())


def primitive(o, coeffs, extra=()):
    def component(i, a):
        if i == 1:
            vals, d = five.clear(a)
            return R(gcd(*vals), d)
        return five.content(four.relations(o["F"], o["G"], i), a)

    values = list(extra) + [component(i, a) for i, a in enumerate(coeffs, 1)]
    c = R(gcd(*(a.numerator for a in values)), lcm(*(a.denominator for a in values)))
    assert c > 0
    return [[a / c for a in row] for row in coeffs], c


def terms(o, l, r, beta, k, verify=True):
    ev, od, c = five.reconstruct(o)
    c6 = c * k
    if verify:
        print("companion split prime", verify_companion(o, l), flush=True)
        verify_product(o, l, r, c6)
    j, a, s = map(R, r["mu"])
    u, b, C = map(R, beta)
    assert s and s * s == (j * j - l["D"] * a * a) * R(r["h"])
    assert C and C * C == (u * u - o["D"] * b * b) * c6

    def trace(g, X, Y, k):
        return [X * R(*p[0]) + g["D"] * Y * R(*p[1]) for p in g[k]]

    top, _ = primitive(
        o,
        [trace(l, j, a, z) for z in ["plane", "H"]]
        + [[s * R(x) for x in r[z]] for z in ["B", "A"]],
    )
    bot, c0 = primitive(o, [trace(o, u, b, z) for z in ["L", "cross"]], [C])
    return [x / k for x in ev], [x / k for x in od], top, bot, C / c0


def vp(a, p):
    a = R(a)
    return four.v(a.numerator, p) - four.v(a.denominator, p)


def representative(a):
    return a.numerator * a.denominator


def root(a, p, n=96):
    a = R(a)
    assert a and four.label(a, p) == 0
    c = R(p) ** (vp(a, p) // 2)
    y = a / (c * c)
    m = p**n
    return c * int(sqrt_mod(y.numerator * pow(y.denominator, -1, m), m))


def pieces(row, X, w, v, e, p):
    # Coefficients multiply (wv,v,w,1) or (wv,v). Allow negative
    # valuations on w,v by shifting the common precision accordingly.
    evaluated = [value(row[j], X, j + 1) for j in range(len(row))]
    h = sum(c * a for c, a in zip(evaluated, [w * v, v, w, 1]))
    err = (
        e + min(0, vp(w, p)) + min(0, vp(v, p)) + min(vp(c, p) for q in row for c in q)
    )
    return h, err


def finite(o, T, witness, p):
    ev, od, top, bot, C = T
    X, w, *z = witness
    w = R(*w)
    assert len(X) == 4 and all(type(a) is int for a in X) and any(a % p for a in X)
    f, g = o["F"], o["G"]

    def grad(f):
        A = [0] * 4
        for a, (i, j) in zip(f, four.ij, strict=True):
            A[i] += a * X[j]
            A[j] += a * X[i]
        return A

    A, B = grad(f), grad(g)
    d = min(vp(A[i] * B[j] - A[j] * B[i], p) for i, j in combinations(range(4), 2))
    n = min(vp(four.value(q, X), p) for q in (f, g))
    assert n > 2 * d
    ex = n - d
    a = R(four.value(o["f"], X), o["m"])

    def precision(r, y, bound):
        # Relative Hensel on y/r^2 at 1 also works if r is not integral.
        err = min(vp(r * r - y, p), bound)
        assert r and err > 2 * vp(2 * r, p), ("root precision", p, err, vp(r, p))
        return err - vp(2 * r, p)

    ew = precision(w, a, ex - vp(o["m"], p))
    b = value(ev, X, 4) + w * value(od, X, 3)
    v = R(*z[0]) if z else root(b, p)
    e = precision(v, b, min(ew, ex + min(0, vp(w, p))) + min(vp(c, p) for c in ev + od))
    e0 = min(ex, ew, e)
    assert e0 >= min(0, vp(w, p), vp(v, p))
    U, eU = pieces(top, X, w, v, e0, p)
    V, eV = pieces(bot, X, w, v, e0, p)
    V += C * v * v
    eV = min(eV, vp(C, p) + e0 + min(e0, vp(v, p)))
    assert U and V and min(eU - vp(U, p), eV - vp(V, p)) > 2 * vp(2, p), (
        "value precision",
        p,
    )
    return X, w, v, e0, U, V, eV


def real(o, T, witness, extra=None):
    i, l, r, sw, *sv = witness
    assert sw in [-1, 1] and (not sv or sv[0] in [-1, 1])
    a, b = R(l, 10**8), R(r, 10**8)
    F, G = o["F"], o["G"]

    def point(t):
        def part(f):
            return f[9], f[3] + i * f[6] + t * f[8], four.value(f, [1, i, t, 0])

        A, B, C = part(F)
        D, E, H = part(G)
        z = A * E - D * B
        return [z, i * z, t * z, D * C - A * H]

    def fun(t):
        return four.value(F, point(t))

    assert a < b and F[9] and fun(a) * fun(b) < 0 and point(a)[0] * point(b)[0] > 0

    def cv(q):
        q = R(q)
        return arb(q.numerator) / q.denominator

    ev, od, top, bot, C = T
    for prec in [256, 512, 1024, 2048, 4096, 8192]:
        # Bisection with a common integer denominator.
        for _ in range(prec // 2):
            m = (a + b) / 2
            if not fun(m):
                a = b = m
                break
            if fun(a) * fun(m) < 0:
                b = m
            else:
                a = m
        with ctx.workprec(prec):
            X = point(cv(a).union(cv(b)))

            def val(q, j, X=X):
                return value([cv(c) for c in q], X, j)

            W = val(o["f"], 2) / o["m"]
            if not W > 0:
                continue
            w = sw * W.sqrt()
            Z = val(ev, 4) + w * val(od, 3)
            if not Z > 0:
                continue
            v = (sv[0] if sv else 1) * Z.sqrt()

            def piece(q, w=w, v=v):
                return sum(
                    val(c, j + 1) * z
                    for j, (c, z) in enumerate(zip(q, [w * v, v, w, 1]))
                )

            U, V = piece(top), piece(bot) + cv(C) * Z
            if U.contains(0) or V.contains(0):
                continue
            if extra:
                t = extra(piece, cv, U, V)
                if t is not None:
                    return t
            else:
                return 1 if U * V > 0 else -1
    raise ArithmeticError("Real evaluation unresolved")


def get(i, path=Path("."), verify=True):
    e = read(path / f"lfour{i}_{7 if i == 13 else 1}.json")[0]
    o = read(path / f"dlfour{i}_{7 if i == 13 else 1}.json")
    l, r, beta = [read(path / f"{s}_{i}.json") for s in ("comp7", "lift7", "beta")]
    assert e["i"] == i and l["D"] == e["alpha"] and four.supported(SIXTH[i], e["S"][1:])
    T = terms(o, l, r, beta, SIXTH[i], verify)
    return e, o, l, r, T


def admissible(e, o, T, witness, inf):
    S = e["S"]
    assert sorted(map(int, witness)) == S[1:]
    vals = {0: real(o, T, inf)}
    for p in S[1:]:
        _, _, _, _, U, V, _ = finite(o, T, witness[str(p)], p)
        vals[p] = representative(U / V)
    U, V, scales = four.local_classes(e["A"], e["B"], S, vals)
    assert bool(scales) == all(
        sum(four.hilbert(vals[p], b, p) < 0 for p in S) % 2 == 0 for b in V
    )
    assert not scales or len(scales) == len(U)
    return sorted(scales, key=lambda z: (abs(z), z))


def audit(i, path=Path(".")):
    e, o, _l, r, T = get(i, path)
    finite_wit = read(path / f"places8_{i}.json")
    inf = read(path / f"real6_{i}.json")
    scales = admissible(e, o, T, finite_wit, inf)
    print(i, "seventh scale count", len(scales), "first", scales[:5], flush=True)
    if scales:
        scale = r["scale"]
        assert scale in scales
        witness = read(path / f"direct7_{i}.json")
        assert sorted(map(int, witness)) == e["S"][1:]
        for p in e["S"][1:]:
            z = witness[str(p)]
            assert len(z) == 3
            _, _, _, _, U, V, _ = finite(o, T, z, p)
            assert four.label(U / (V * scale), p) == 0, p
        assert real(o, T, read(path / f"real7_{i}.json")) * scale > 0
        print(i, "direct seventh witnesses verified", scale, flush=True)
    else:
        assert "scale" not in r
    return scales


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for i in sys.argv[1:] or SIXTH:
        audit(int(i))
