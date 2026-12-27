"""Generate split local fibres for searching the degree-eight model."""

import json
from itertools import product, combinations_with_replacement as tuples

from fractions import Fraction

I = list(tuples(range(4), 2))
J = list(tuples(range(8), 2))


def dot(a, b, P):
    return sum(x * y for x, y in zip(a, b)) % P


def mon(x):
    return [x[i] * x[j] for i, j in tuples(range(len(x)), 2)]


def roots(P):
    s = [-1] * P
    for k in range((P + 1) // 2):
        s[k * k % P] = k
    return s


def base(F, G, P):
    # affine patch first nonzero x_0 or x_1 or x_2. Eliminate last coord by canceling last square
    a, b = ([x % P for x in h] for h in (F, G))
    assert a[-1]
    c = [(u * b[-1] - v * a[-1]) % P for u, v in zip(a, b)]
    rt = roots(P)
    for i in range(3):
        for t in product(range(P), repeat=2 - i):
            x = [0] * i + [1] + list(t)

            def lin(q):
                return (q[3] * x[0] + q[6] * x[1] + q[8] * x[2]) % P

            def con(q):
                X, Y, Z = x
                return (
                    (q[0] * X + q[1] * Y + q[2] * Z) * X
                    + (q[4] * Y + q[5] * Z) * Y
                    + q[7] * Z * Z
                ) % P

            b1, b0 = lin(c), con(c)
            if b1:
                cand = [-b0 * pow(b1, -1, P) % P]
            elif b0:
                continue
            else:
                d = lin(a)
                r = rt[(d * d - 4 * a[-1] * con(a)) % P]
                cand = (
                    []
                    if r == -1
                    else sorted(
                        {(s * r - d) * pow(2 * a[-1], -1, P) % P for s in [-1, 1]}
                    )
                )
            for y in cand:
                if not (a[-1] * y * y + lin(a) * y + con(a)) % P:
                    yield x + [y]


def rat(z, P):
    f = Fraction(z)
    return f.numerator * pow(f.denominator, -1, P) % P


def pair(z, T, P):
    return (rat(Fraction(*z[0]), P) + T * rat(Fraction(*z[1]), P)) % P


def project(x, P):
    d = pow(next(i for i in x if i % P), -1, P)
    return tuple(i * d % P for i in x)


def expected(P):
    # Weierstrass model y^2+xy=x^3+ax+b before twisting
    a, b = json.load(open("fisher.json"))["base"]["a"][3:]
    d = 1646853330721
    assert (
        -16
        * (
            4 * (16 * a) ** 3
            - (16 * a) ** 2
            + 4 * (64 * b)
            + 27 * (64 * b) ** 2
            - 18 * (16 * a) * (64 * b)
        )
        * d
    ) % P
    rt = roots(P)
    return 1 + sum(
        1
        if (z := rt[(d * (4 * (x**3 + a * x + b) + x * x)) % P]) == 0
        else 2 * int(z > 0)
        for x in range(P)
    )


def fibre(P, fn="octic.json", tf="tspace.json"):
    # On this open chart, all four tangent square roots can be compared.
    # Skip exceptional points here. Completeness is tested by points8.
    o = json.load(open("cover8.json"))
    Y, e = json.load(open(tf))
    data = json.load(open(fn))
    r = roots(P)
    t = r[o["D"] % P]
    assert t > 0

    def embed(T):
        s = r[pair(o["d"], T, P)]
        assert s > 0
        L, Z, R = [[pair(a, T, P) for a in o[k]] for k in ("L", "Z", "cross")]
        b = (
            (
                1674430678894159878792723677300947472503768194
                + 86297335720578045581755366202937134460533 * T
            )
            * pow(rat(e, P), -1, P)
            % P
        )
        for S in (s, -s):
            q = [(a + S * c) * b % P for a, c in zip(L, Z)]
            M = [
                [
                    dot(
                        [1, T, S, T * S], [rat(Y[4 * i + k][j], P) for k in range(4)], P
                    )
                    for i in range(4)
                ]
                for j in range(8)
            ]
            yield q, M, [(b * z) % P for z in R]

    (a, b), (c, d) = [tuple(embed(T)) for T in (t, -t)]
    out = set()
    for x in base(o["F"], o["G"], P):
        m = mon(x)
        if not dot(o["f"], m, P):
            continue
        v = [dot(j[0], x, P) for j in (a, b, c, d)]
        if 0 in v:
            continue
        mu = pow(v[0], -1, P)
        z = [r[j * mu % P] for j in v]
        if min(z) < 1:
            continue
        h = dot(a[2], m, P)
        k = dot(c[2], m, P)
        if not (h and k):
            continue
        A = [[dot(m0, x, P) for m0 in u[1]] for u in (a, b, c, d)]
        for sig in product((1, -1), repeat=3):
            g = [u * j for u, j in zip((1,) + sig, z)]
            if (g[0] * g[1] * k - g[2] * g[3] * h) % P:
                continue
            vec = [pow(u, -1, P) for u in g]
            w = project([dot(row, vec, P) for row in zip(*A)], P)
            assert not any(dot(q, mon(w), P) for q in data["quadrics"])
            assert project([dot(q, mon(w), P) for q in data["map"]], P) == tuple(x)
            out.add(w)
    return sorted(out)
