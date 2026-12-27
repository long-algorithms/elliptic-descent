"""Independent audit of fourth-step maps and fifth-step obstruction.

Run python check_four.py lfour5_1.json in the directory containing curves10.json.
Arithmetic uses only Python integers, SymPy and FLINT, with no solver imports.
"""

import json
import sys
from fractions import Fraction as R
from itertools import combinations
from itertools import combinations_with_replacement as tuples
from math import gcd, isqrt, prod
from pathlib import Path

import sympy as sp
from flint import fmpz_mat, nmod_mat

X = sp.symbols("X")
indices = [list(tuples(range(4), j)) for j in range(6)]
ij = indices[2]


def square(v):
    v = R(v)
    return (
        v >= 0
        and isqrt(v.numerator) ** 2 == v.numerator
        and isqrt(v.denominator) ** 2 == v.denominator
    )


def exact_root(v):
    assert square(v)
    return R(isqrt(v.numerator), isqrt(v.denominator))


def supported(n, primes):
    assert n
    for p in primes:
        while n % p == 0:
            n //= p
    return abs(n) == 1


def v(n, p):
    if not n:
        return float("inf")
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


def model(co):
    a, b, c, f, g = co
    u, w, z = a * a + 4 * b, 8 * (a * c + 2 * f), 16 * (c * c + 4 * g)
    roots = sp.ground_roots(X**3 + u * X**2 + w * X + z)
    assert len(roots) == 1
    t = int(next(iter(roots)))
    assert t**3 + u * t * t + w * t + z == 0
    return 3 * t + u, 3 * t * t + 2 * u * t + w


def invariants(Q, A, B):
    a, b, c, d, e = (int(Q.nth(i)) for i in range(4, -1, -1))
    I = 12 * a * e - 3 * b * d + c * c
    J = 72 * a * c * e + 9 * b * c * d - 27 * a * d * d - 27 * b * b * e - 2 * c**3
    c4, c6 = 16 * (A * A - 3 * B), -64 * A**3 + 288 * A * B
    # Jacobian of the binary quartic, and hence of the quadric
    # intersection in the determinant case, up to rational isomorphism.
    u = exact_root(exact_root(R(I, c4)))
    assert J == 2 * c6 * u**6
    assert 4 * I**3 != J**2
    return 4 * I**3 - J**2


def poly_square(poly, scale):
    c, fac = poly.factor_list()
    assert c and square(R(int(c), scale))
    assert all(not e % 2 for _, e in fac)


def target(e, base):
    A, B = e["A"], e["B"]
    assert model(e["curve"]) == (A, B)
    u, w = model([1, 0, 0, *base[:2]])
    s = R(A, u)
    assert s * s * w == B and square(s / (u * u - 4 * w))
    assert not square(B) and not square(A * A - 4 * B)
    Q, W = (sp.Poly.from_list(row, X) for row in e["forms"][0])
    assert Q.degree() == W.degree() == 4 and sp.gcd(Q, W).degree() == 0
    invariants(Q, A, B)
    # x=W/Q, y=V/z^3 with z^2=Q and V a sextic. Check degree and
    # the degree-2 quotient squareclass directly on the quartic.
    poly_square(W, e["alpha"])
    poly_square(W * (W * W + A * W * Q + B * Q * Q), 1)
    return A, B


def mat(h):
    M = sp.zeros(4)
    for u, (i, j) in zip(h, ij, strict=True):
        M[i, j] += u
        M[j, i] += u
    return M


def linear(k, forms):
    return [
        sum(a * b for a, b in zip(k, row, strict=True))
        for row in zip(*forms, strict=True)
    ]


def product(g, h):
    w = [0] * 35
    for a, u in zip(g, ij, strict=True):
        for b, z in zip(h, ij, strict=True):
            w[indices[4].index(tuple(sorted(u + z)))] += a * b
    return w


def subst(q, forms):
    return linear(
        q, [product(forms[i], forms[j]) for i, j in tuples(range(len(forms)), 2)]
    )


def relations(f, g, n):
    # Rows span the degree-n part of the ideal.
    out = []
    for z in (f, g):
        for js in indices[n - 2]:
            row = [0] * len(indices[n])
            for a, ab in zip(z, ij, strict=True):
                row[indices[n].index(tuple(sorted(ab + js)))] = a
            out.append(row)
    return out


def disjoint(f, g, h, k):
    # Degree 5 in a complete intersection of four quadrics.
    M = relations(f, g, 5) + relations(h, k, 5)
    for p in [1000003, 1000033, 1000037]:
        if nmod_mat([[x % p for x in row] for row in M], p).rank() == 56:
            return
    assert fmpz_mat(M).rank() == 56


def nonsquare(f, g, h):
    # If h equals a square on C, h+x f+y g has rank one for some x,y.
    # All 2 by 2 minors would vanish simultaneously.
    rows = []
    for M in [
        mat(h),
        mat(f),
        mat(g),
        mat(h) + mat(f),
        mat(h) + mat(g),
        mat(f) + mat(g),
    ]:
        rows.append(
            [
                int(M[i, k] * M[j, l] - M[j, k] * M[i, l])
                for i, j in combinations(range(4), 2)
                for k, l in combinations(range(4), 2)
            ]
        )
    assert fmpz_mat(rows).rank() == 6


def forms(data, primes):
    e, c, mid, top, push = data
    A, B = e["A"], e["B"]
    f, g, h = top["F"], top["G"], push["form"]
    assert all(type(y) is int for a in (f, g, h) for y in a)
    disc = invariants(sp.Poly((X * mat(f) + mat(g)).det(method="berkowitz"), X), A, B)
    assert supported(disc, primes)
    # Saturation and primitivity on the integral quotient.
    assert (
        gcd(
            *(
                abs(int(sp.Matrix([f, g, h])[:, list(I)].det()))
                for I in combinations(range(10), 3)
            )
        )
        == 1
    )
    maps = top["map"]
    assert len(maps) == 5
    disjoint(f, g, *maps[:2])
    rels = relations(f, g, 4)
    assert fmpz_mat(rels).rank() == 19

    def zero(co):
        assert fmpz_mat([*rels, co]).rank() == 19

    for p, q in zip(c["p"], c["conic"][:2], strict=True):
        zero(linear([1, -mid["k"]], [subst(p, maps[:2]), subst(q, maps[2:4])]))
    # The conic parametrization gives the original binary quartic.
    a, b, d = [sp.Poly.from_list(r, X).as_expr() for r in c["conic"]]
    Q = sp.Poly.from_list(e["forms"][0][0], X).as_expr()
    s, t = [sp.Poly.from_list(r, X).as_expr() for r in c["p"]]
    assert sp.resultant(s, t, X) and sp.resultant(a, b, X)
    assert max(sp.degree(s, X), sp.degree(t, X)) == 2
    assert max(sp.degree(a, X), sp.degree(b, X)) == 2
    L = sp.Matrix(c["conic"])
    assert L.det() and d != 0
    y = sp.symbols("y")
    m, n, r = L.adjugate() * sp.Matrix([s, t, y])
    residual = sp.Poly(m * r - n * n, y)
    assert residual.nth(2) and residual.nth(1) == 0
    assert sp.expand(residual.nth(0) + residual.nth(2) * Q) == 0
    assert mid["k"] and top["h"] and fmpz_mat([f, g, maps[4]]).rank() == 3
    zero(
        linear(
            [1, -top["h"]], [subst(mid["push"], maps[:4]), product(maps[4], maps[4])]
        )
    )
    # A direct pushout proof on the top curve, bypassing the intermediate
    # tangent construction. Conjugate factors have disjoint zero sets.
    D, p, q = push["dual"]
    u, w = push["mu"]
    P, T = [linear(vv, maps[:4]) for vv in (p, q)]
    disjoint(f, g, P, T)
    cn, cd = push["c"]
    root = push["root"]
    zero(
        linear([cd, -D * cd, -cn], [product(P, P), product(T, T), product(root, root)])
    )
    z = exact_root(R((u * u - D * w * w) * cd, cn))
    assert z and D and not square(D)
    fn, fd = push["factor"]
    assert fn and fd
    co = linear([u, D * w, z * R(cn, cd), -R(fn, fd)], [P, T, root, h])
    denom = prod(t.denominator for t in co)
    assert fmpz_mat([f, g, [int(t * denom) for t in co]]).rank() == 2
    nonsquare(f, g, h)


def value(h, z):
    return sum(c * z[i] * z[j] for c, (i, j) in zip(h, ij, strict=True))


def places(data):
    e, _, _, top, push = data
    f, g, h = top["F"], top["G"], push["form"]
    w = push["ws"]
    assert sorted(map(int, w)) == e["S"]
    t, lo, hi = w["0"]
    a, b = [sp.Rational(u, 10**8) for u in (lo, hi)]
    assert a < b and f[9]

    def part(q):
        return q[9], q[3] + q[6] * t + q[8] * X, value(q, [1, t, X, 0])

    i, j, k = part(f)
    l, m, n = part(g)
    C, D = i * m - l * j, l * k - i * n
    z = [C, t * C, X * C, D]
    F, G, H = [sp.Poly(value(u, z), X) for u in (f, g, h)]
    assert i * G - l * F == 0
    assert C.subs(X, a) * C.subs(X, b) > 0 and F.eval(a) * F.eval(b) < 0
    for _ in range(128):
        if H.eval(a) and H.eval(b) and H.count_roots(a, b) == 0:
            break
        mid = (a + b) / 2
        if not F.eval(mid):
            a = b = mid
            break
        if F.eval(mid) * F.eval(a) < 0:
            b = mid
        else:
            a = mid
    else:
        raise ValueError("Unresolved real sign")
    assert H.eval(a)
    vals = {0: 1 if H.eval(a) > 0 else -1}
    for p in e["S"][1:]:
        z = w[str(p)]
        assert len(z) == 4 and any(u % p for u in z)
        a, b = mat(f) * sp.Matrix(z), mat(g) * sp.Matrix(z)
        j = min(
            v(int(a[u] * b[k] - a[k] * b[u]), p) for u, k in combinations(range(4), 2)
        )
        prec = min(v(value(f, z), p), v(value(g, z), p))
        assert prec > 2 * j
        vals[p] = value(h, z)
        assert vals[p] and prec - j > v(vals[p], p) + 2 * (p == 2)
    return vals


def label(z, p):
    assert z
    if not p:
        return int(z < 0)
    z = R(z)
    u = z.numerator * z.denominator
    k = v(u, p)
    u //= p**k
    # Unit residues 1,3,5,7 encode a multiplicative group under xor.
    return (k & 1) + ((u % 8) - 1 if p == 2 else 2 * int(pow(u, (p - 1) // 2, p) != 1))


def hilbert(a, b, p):
    if not p:
        return -1 if a < 0 and b < 0 else 1
    r, s = v(a, p), v(b, p)
    x, y = a // (p**r), b // (p**s)
    if p == 2:
        return (-1) ** (
            (
                (x - 1) // 2 * ((y - 1) // 2)
                + r * ((y * y - 1) // 8)
                + s * ((x * x - 1) // 8)
            )
            % 2
        )
    return (-1) ** (
        ((p - 1) // 2 * r * s + s * (label(x, p) // 2) + r * (label(y, p) // 2)) % 2
    )


def probes(A, B, p):
    yield label(B, p)
    C = A * A - 4 * B
    if not p:
        if C > 0 and A > 0:
            yield 1
        return
    e = v(C, p)
    n = max(e, v(B, p)) + 6
    starts = [0, -A]
    if label(C, p) == 0:
        s = int(sp.sqrt_mod(C // p**e, p**n)) * p ** (e // 2)
        starts += [-A + s, -A - s]
    for j in range(n):
        for t in starts:
            for a in range(-20, 21):
                if a % p:
                    z = R(t + a * p**j, 2)
                    if (
                        z
                        and z * z + A * z + B
                        and label(z * (z * z + A * z + B), p) == 0
                    ):
                        yield label(z, p)


def both(A, B, p):
    """Local images, certified complete by the local isogeny index product."""
    from itertools import zip_longest

    U, V = {0}, {0}
    for a, b in zip_longest(
        probes(A, B, p), probes(-2 * A, A * A - 4 * B, p), fillvalue=0
    ):
        U |= {y ^ a for y in U}
        V |= {y ^ b for y in V}
        if len(U) * len(V) == (2 if p == 0 else 8 if p == 2 else 4):
            return U, V
    raise ArithmeticError(p, A, B)


def local_classes(A, B, places, vals):
    U, V = zip(*(both(A, B, p) for p in places), strict=True)
    # Enumerate all global squareclasses supported at S. Each tuple
    # records the local squareclasses of a single product of generators.
    group = [(1, [0] * len(places))]
    for a in [-1] + places[1:]:
        step = [label(a, p) for p in places]
        group += [(m * a, [x ^ y for x, y in zip(row, step)]) for m, row in group]

    def select(test):
        return {m for m, row in group if all(z in ok for z, ok in zip(row, test))}

    shifts = [{a ^ label(vals[p], p) for a in sub} for p, sub in zip(places, U)]
    return select(U), select(V), select(shifts)


def audit(path):
    e, _, _, _, push = data = json.loads(path.read_text())
    curves = json.loads(path.with_name("curves10.json").read_text())
    A, B = target(e, curves[e["i"] - 1])
    S = e["S"]
    assert S == sorted(set(S)) and S[:2] == [0, 2]
    assert all(2 <= p < 2**64 and sp.isprime(p) for p in S[1:])
    assert supported(B * (A * A - 4 * B), S[1:])
    forms(data, S[1:])
    vals = places(data)
    U, V, lifts = local_classes(A, B, S, vals)
    assert sorted(lifts) == sorted(push["classes"])
    assert any(four_class != 1 and square(B * four_class) for four_class in U)
    assert any(
        dual_class != 1 and square((A * A - 4 * B) * dual_class) for dual_class in V
    )
    alpha = e["alpha"]
    assert alpha in U and not square(alpha * B) and not square(alpha)
    obs = {b: [p for p in S if hilbert(vals[p], b, p) == -1] for b in V}
    assert bool(lifts) == all(len(q) % 2 == 0 for q in obs.values())
    if e["i"] == 5:
        assert len(U) == len(V) == 4 and not lifts
        assert obs[319] == [2] and not square(319 * (A * A - 4 * B))
    print(
        path.name,
        "alpha",
        alpha,
        "isogeny dimensions",
        len(U).bit_length() - 1,
        len(V).bit_length() - 1,
        "scale count",
        len(lifts),
        "negative places",
        obs,
        flush=True,
    )
    return U, V, lifts, obs


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    for f in sys.argv[1:] or ["lfour5_1.json"]:
        audit(Path(f))
