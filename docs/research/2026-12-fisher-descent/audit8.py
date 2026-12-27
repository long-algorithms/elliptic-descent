"""Verify the selected 8-covering over Q, including every place."""

from audit import (
    Q,
    S,
    combinations,
    combinations_with_replacement,
    ij,
    ij4,
    json,
    matrix,
    s,
    t,
    val,
)
from pushout import cons, value

I3 = list(combinations_with_replacement(range(4), 3))


def vp(a, p):
    a = Q(a)
    return val(a.numerator, p) - val(a.denominator, p)


def issq(a, p):
    v = vp(a, p)
    if not a or v % 2:
        return False
    u = a / (Q(p) ** v)
    n = 8 if p == 2 else p
    r = u.numerator * pow(u.denominator, -1, n) % n
    return r == 1 if p == 2 else pow(r, (p - 1) // 2, p) == 1


def hensel(o, cert, ev, od, k):
    assert sorted(map(int, cert)) == S
    for p in S:
        x, w = cert[str(p)]
        w = Q(*w)
        assert any(a % p for a in x)
        F, G = o["F"], o["G"]
        a, b = [list(map(int, matrix(H) * s.Matrix(x))) for H in [F, G]]
        e = min(val(a[i] * b[j] - a[j] * b[i], p) for i, j in combinations(range(4), 2))
        r = min(val(value(x, H, ij), p) for H in (F, G))
        assert r > 2 * e
        # A solution exists in x+p^(r-e)Zp^4 with the same two free coordinates.
        u = Q(value(x, o["f"], ij), o["m"])
        N = min(r - e - val(o["m"], p), vp(w * w - u, p))
        assert vp(w, p) >= 0 and N > 2 * vp(2 * w, p)
        E = min(N - vp(2 * w, p), r - e) + min(vp(c, p) for c in ev + od)
        y = value(x, ev, ij4) + w * value(x, od, I3)
        assert E > vp(y, p) + 2 * val(2, p) and issq(y / k, p), p


def real(o, ev, od, k, wit):
    i, l, r = wit

    def section(f):
        return f[9], f[3] + i * f[6] + t * f[8], value([1, i, t, 0], f, ij)

    a, b, c = section(o["F"])
    u, v, w = section(o["G"])
    x, y = a * v - u * b, u * c - a * w
    z = [x, i * x, t * x, y]
    H = s.Poly(value(z, o["F"], ij), t)
    assert s.Poly(value(z, o["G"], ij), t) * a == H * u
    f = s.Poly(value(z, o["f"], ij) / o["m"], t, domain=s.QQ)
    e = s.Poly(value(z, ev, ij4), t, domain=s.QQ) / k
    h = s.Poly(value(z, od, I3), t, domain=s.QQ) / k
    e = s.Poly(e, t, domain=s.QQ)
    h = s.Poly(h, t, domain=s.QQ)
    g = e**2 - f * h**2
    l, r = s.Rational(l, 10**8), s.Rational(r, 10**8)
    assert H.eval(l) * H.eval(r) < 0 and x.subs(t, l) * x.subs(t, r) > 0
    for _ in range(200):
        if f.eval(l) > 0 and f.count_roots(l, r) == 0:
            if e.eval(l) > 0 and not e.count_roots(l, r):
                return
            if g.eval(l) < 0 and not g.count_roots(l, r):
                return
        mid = (l + r) / 2
        if H.eval(l) * H.eval(mid) < 0:
            r = mid
        else:
            l = mid
    raise ArithmeticError("real sign inconclusive")


def tangent(o):
    # Both conjugate tangent sections must have the same pair of singular quadrics.
    D = o["D"]
    u = s.sqrt(D)
    F, G = [matrix(o[a]) for a in ["F", "G"]]
    H = (F * t + G).det()
    assert s.Poly(H, t).is_irreducible

    def ext(a):
        return s.Rational(*a[0]) + u * s.Rational(*a[1])

    d = ext(o["d"])
    polys = s.factor_list(H, t, extension=u)[1]
    assert len(polys) == 2
    R = next(q for q, _ in polys if s.expand(s.discriminant(q, t) - d) == 0)
    assert s.degree(R, t) == 2
    # Work in the quartic field using ANP arithmetic.
    K = s.QQ.algebraic_field(s.sqrt(d))

    def rat(x):
        return K.from_sympy(s.sympify(x))

    r = (K.unit**2 - rat(s.Rational(*o["d"][0]))) / rat(s.Rational(*o["d"][1]))
    assert r * r == rat(D)

    def k(x):
        a = s.expand(x).coeff(u)
        return rat(s.expand(x - a * u)) + rat(a) * r

    T = (k(-R.coeff(t, 1)) + K.unit) / 2
    L, Z = [[k(ext(x)) for x in o[n]] for n in ["L", "Z"]]
    M = [[k(F[i, j]) * T + k(G[i, j]) for j in range(4)] for i in range(4)]
    for sign in (1, -1):
        v = [l + sign * K.unit * z for l, z in zip(L, Z)]
        assert v[0]
        A = [
            [
                M[i][j] * v[0] ** 2
                - v[i] * v[0] * M[0][j]
                - v[j] * v[0] * M[i][0]
                + v[i] * v[j] * M[0][0]
                for i in range(1, 4)
            ]
            for j in range(1, 4)
        ]
        if A[0][0] and all(
            A[i][j] * A[0][0] == A[i][0] * A[0][j] for i in range(3) for j in range(3)
        ):
            return
    raise ArithmeticError("the plane is not tangent")


def run():
    o = json.load(open("cover8.json"))
    z = [
        z
        for g in json.load(open("covers4.json"))
        for row in g["candidates"]
        for z in row["lifts"]
    ][16]
    assert (z["F"], z["G"]) == (o["F"], o["G"])
    stage5 = json.load(open("covers5.json"))[16]
    assert o["f"] == stage5["form"] and o["m"] in stage5["classes"]
    M = s.Matrix([o["F"], o["G"], o["f"]])
    import math

    assert math.gcd(*(int(M[:, idx].det()) for idx in combinations(range(10), 3))) == 1
    for n in (o["m"], 10230):
        for prime in S:
            n //= prime ** val(n, prime)
        assert abs(n) == 1
    tangent(o)
    print("Tangent orbit and nonsplit pencil verified", flush=True)
    ev, od, c = cons(o)
    assert c > 0
    ev, od = [x / c for x in ev], [x / c for x in od]
    hensel(o, json.load(open("places8.json")), ev, od, 10230)
    print("Norm identity and finite Hensel inequalities verified", flush=True)
    real(o, ev, od, 10230, json.load(open("local.json"))[16]["0"])
    print("Real place verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    run()
