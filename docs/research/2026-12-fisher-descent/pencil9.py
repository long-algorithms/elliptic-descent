"""Check fixed pencil members and a descent of one quadric to a ternary search."""

import json
from fractions import Fraction
from itertools import permutations
from math import prod
from pathlib import Path

from check_four import square
from quartic9 import Q, form_matrix, quadratic


def read(stem):
    return json.loads(Path(stem + ".json").read_text())


def test(i, j, tangent=False):
    inp = read(f"comp7_{i}" if j else f"dlfour{i}_1")
    L = quadratic(inp["D"])
    d = L(*[Q(*z) for z in inp["d"]])

    def bar(x):
        return L(x.a, -x.b)

    def nonsquare(x):
        return not square(Fraction(str((x * bar(x)).a)))

    assert nonsquare(d)
    h = read(f"pencil9_{i}")[str(j)]
    y, g = [L(*v) for v in h["fixed"]]
    (b, hb), (c, hc), D, z = [tuple(L(*v) for v in w) for w in h["factor"]]

    class M:
        def __init__(self, x=0, y=0):
            self.x = L(x)
            self.y = L(y)

        def __mul__(a, b):
            if not isinstance(b, M):
                b = M(b)
            return M(a.x * b.x + d * a.y * b.y, a.x * b.y + a.y * b.x)

        __rmul__ = __mul__

        def __add__(a, b):
            if not isinstance(b, M):
                b = M(b)
            return M(a.x + b.x, a.y + b.y)

        __radd__ = __add__

        def __neg__(a):
            return M(-a.x, -a.y)

        def __sub__(a, b):
            return a + -b

        def __eq__(a, b):
            t = a - b
            return not (t.x or t.y)

    def det(H):
        n = len(H)
        return sum(
            (-1) ** sum(a > b for k, a in enumerate(p) for b in p[k + 1 :])
            * prod(H[k][p[k]] for k in range(n))
            for p in permutations(range(n))
        )

    A, B = [form_matrix([L(*v) for v in w]) for w in read(f"pair9_{i}_{j}")[1]]
    lead = det(A)
    assert lead
    for u in range(5):
        H = [
            [u * a + b0 for a, b0 in zip(l, r, strict=True)]
            for l, r in zip(A, B, strict=True)
        ]
        assert det(H) == lead * (
            (u * u + u * b + c) * (u * u + u * b + c)
            - d * (u * hb + hc) * (u * hb + hc)
        )
    assert hb and g and y == -bar(hc / hb)
    assert d * g * g == y * y + bar(c) + y * bar(b)
    E = M(*D)
    assert E == M(b, hb) * M(b, hb) - 4 * M(c, hc)
    lam = M(y, g)
    T = [[lam * bar(A[a][b0]) + bar(B[a][b0]) for b0 in range(4)] for a in range(4)]
    assert det(T) != 0 and det(T) == E * M(*z) * M(*z)
    print(i, j, "factorization, fixed parameter and determinant verified", flush=True)
    if (i, j) != (12, 0):
        return
    eta = M(*[L(*v) for v in h["eta"][0]])
    assert eta != 0
    W = [[M(L(*col[k]), L(*col[k + 4])) for k in range(4)] for col in h["spaceL"]]
    assert len(W) == 3 and all(len(z) == 8 for z in h["spaceL"])
    R = [
        [
            eta * sum(v[a] * T[a][b0] * w[b0] for a in range(4) for b0 in range(4))
            for w in W
        ]
        for v in W
    ]
    H = [[L(*u) for u in v] for v in h["HL"]]
    assert R == [[M(z) for z in v] for v in H] and det(H)
    print(i, j, "three independent columns over M, ternary over L", flush=True)
    assert "point" in h
    v = [M(*[L(*z) for z in c]) for c in h["point"]]
    assert len(v) == 4 and any(a != 0 for a in v)
    assert sum(v[a] * T[a][b0] * v[b0] for a in range(4) for b0 in range(4)) == 0
    print(i, j, "isotropic vector verified", flush=True)
    from quartic9 import IJ, key

    lin = [sum(row[k] * v[k] for k in range(4)) for row in T]
    R = [M(*[L(*a) for a in z]) for z in h["rank_two"]]
    assert len(R) == 10
    S = [[L(*a) for a in row] for row in read("pair9_12_0")[0]]
    for u in range(8):
        assert (
            sum(
                (1 if k == l else 2) * (R[x] * S[x][u] - lin[k] * lin[l] * bar(S[x][u]))
                for x, (k, l) in enumerate(IJ)
            )
            == 0
        )

    def r(k, l):
        return R[key(k, l)]

    a = r(0, 0)
    assert a != 0
    Y = [[r(0, k) * r(0, l) - a * r(k, l) for k in range(4)] for l in range(4)]

    # If the discriminant gives the right extension, Y=D Z Z^t.
    def divide(t, u):
        N = u.x * u.x - d * u.y * u.y
        assert N
        p = t * M(u.x, -u.y)
        return M(p.x / N, p.y / N)

    def root(t):
        n = (t.x * t.x - d * t.y * t.y).sqrt()
        for s in (n, -n):
            try:
                z = ((t.x + s) / 2).sqrt()
            except AssertionError:
                continue
            if z:
                b = M(z, t.y / (2 * z))
                assert b * b == t
                return b
        if not t.y:
            b = M(0, (t.x / d).sqrt())
            assert b * b == t
            return b
        raise AssertionError("no square root")

    w = root(divide(Y[1][1], E))
    Z = [divide(x, w * E) for x in Y[1]]
    assert Z[0] == 0 and Z[1] != 0
    assert Y == [[E * z * u for z in Z] for u in Z]
    print(i, j, "transferred tangent and rank-two factorization verified", flush=True)
    # Disjointness of the two factors, checked on the quartic over L.
    from flint import nmod_mat
    from sympy import primerange, sqrt_mod

    from quartic9 import mons

    def witness():
        for p in primerange(101, 3000):
            try:

                def mod(q, p=p):
                    return int(q.numerator) * pow(int(q.denominator), -1, p) % p

                for t in sqrt_mod(inp["D"], p, all_roots=True):

                    def val(u, t=t, p=p):
                        return (mod(u.a) + t * mod(u.b)) % p

                    for e in sqrt_mod(val(d), p, all_roots=True):

                        def spec(u, e=e, p=p):
                            return (val(u.x) + e * val(u.y)) % p

                        if pow(spec(E), (p - 1) // 2, p) != p - 1:
                            continue
                        rows = []
                        for l in (0, 1):
                            rows.append((1, [spec(r(l, k)) for k in range(4)]))
                        for H in (A, B):
                            rows.append(
                                (
                                    2,
                                    [
                                        val(H[l][k]) * (1 if l == k else 2)
                                        for l, k in IJ
                                    ],
                                )
                            )
                        out = []
                        for a0, co in rows:
                            for t0 in mons(3 - a0):
                                row = [0] * 20
                                for u, f0 in zip(mons(a0), co, strict=True):
                                    row[mons(3).index(tuple(sorted(u + t0)))] = f0 % p
                                out.append(row)
                        if nmod_mat(out, p).rank() == 20:
                            return p, t, e
            except ValueError:
                continue
        raise AssertionError("disjointness")

    print(i, j, "disjointness", witness(), flush=True)
    # Compression of the coefficient of the binary norm equation.
    data = h["norm_form"]

    def to_M(q):
        return M(L(*q[0]), L(*q[1]))

    s0, s1 = map(to_M, data["direction"])
    d1, sd = map(to_M, data["D"])
    a1, sa = map(to_M, data["a"])
    assert d1 == E * sd * sd and d1 != 0 and a1 != 0
    assert a1 == sa * sa * (s0 * s0 * a + 2 * s0 * s1 * r(0, 1) + s1 * s1 * r(1, 1))
    m = L(*data["basis"])
    assert m and d * m * m == L(*data["square"])
    for v, name in [(d1, "D"), (a1, "a")]:
        assert v == M(L(*data[name + "_short"][0]), m * L(*data[name + "_short"][1]))
    print(i, j, "reduced norm equation verified", flush=True)
    s, t0 = [M(L(*x), m * L(*y)) for x, y in zip(*h["norm_solution"], strict=True)]
    assert s * s - d1 * t0 * t0 == a1
    # Change direction on the rank-two form and normalize the norm to 1.
    l = [sa * (s0 * r(0, k) + s1 * r(1, k)) for k in range(4)]
    zs = sa * (s0 * Z[0] + s1 * Z[1])
    w = [divide(l[0] * Z[k] - zs * r(0, k), a * sd) for k in range(4)]
    L0 = [divide(s * x - d1 * t0 * y, a1) for x, y in zip(l, w, strict=True)]
    Z0 = [divide(s * y - t0 * x, a1) for x, y in zip(l, w, strict=True)]
    assert all(L0[k] * L0[j] - d1 * Z0[k] * Z0[j] == r(k, j) for k, j in IJ)
    print(i, j, "norm witness and normalized tangent identity verified", flush=True)
    # Compute on X without taking any new roots. Rows are linear in (x,y).
    lam = [M(L(*z)) for z in read("line_12_0")]

    def project(first, second, conjugate=False):
        def col(k, l):
            vector = S[key(k, l)]
            return [bar(z) for z in vector] if conjugate else vector

        terms = [
            (u * v, col(k, l))
            for k, u in enumerate(first)
            for l, v in enumerate(second)
        ]
        return [sum(c * seq[h] for c, seq in terms) for h in range(8)]

    def coord(z):
        return [str(u) for u in (z.x.a, z.x.b, z.y.a, z.y.b)]

    if tangent:
        return [list(map(coord, row)) for row in [L0, lin, Z0]], coord(d1)
    m0 = project(lam, lam)
    gamma = project([M(bar(x.x)) for x in lam], lin, True)
    alpha = project(lam, L0)
    assert (
        any(z != 0 for z in m0)
        and any(z != 0 for z in gamma)
        and any(z != 0 for z in alpha)
    )
    return {
        "m": list(map(coord, m0)),
        "A": list(map(coord, alpha)),
        "B": list(map(coord, gamma)),
        "cross": str(2 * Q(read("beta_12")[2])),
    }


def half_coefficients():
    """Return the exact coefficient rows for h_{0,M} in HALVES9.md on entry 12."""
    import contextlib
    import io

    if not __debug__:
        raise RuntimeError("Assertions required")
    with contextlib.redirect_stdout(io.StringIO()):
        return test(12, 0)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for i in (12, 16):
        for j in (0, 1):
            test(i, j)
