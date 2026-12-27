"""Verify a trace model by polynomial identities, without the PARI construction."""

import json
from itertools import combinations_with_replacement as tuples
from math import prod
from flint import fmpq as Q, fmpq_mat as Mat, fmpq_mpoly_ctx
from functools import lru_cache
from pushout import cons

ring = fmpq_mpoly_ctx.get(("x", "y", "z", "w", "t"))
*x, t = ring.gens()
J = list(tuples(range(8), 2))


def form(c, v):
    return sum(a * b for a, b in zip(c, v, strict=True))


@lru_cache(None)
def mons(d):
    return [
        prod((x[i] for i in I), start=ring.constant(1)) for I in tuples(range(4), d)
    ]


def projector(o):
    F, G = [form(o[k], mons(2)) for k in ("F", "G")]

    @lru_cache(None)
    def projection(d):
        ix = {next(iter(y.to_dict())): i for i, y in enumerate(mons(d))}

        def col(y):
            a = [0] * len(ix)
            for r, b in y.to_dict().items():
                a[ix[r]] = b
            return a

        A = Mat([col(q * r) for q in (F, G) for r in mons(d - 2)])
        T, n = A.rref()
        piv = [next(j for j in range(len(ix)) if T[i, j]) for i in range(n)]
        V = [
            [
                int(i == j) if i not in piv else -T[piv.index(i), j]
                for i in range(len(ix))
            ]
            for j in range(len(ix))
            if j not in piv
        ]
        assert len(V) == 4 * d
        Z = Mat(V)
        assert not any((A * Z.transpose()).entries())
        return Z, col

    def project(v, d):
        H, c = projection(d)
        return H * Mat([c(g) for g in v]).transpose()

    return project


def ratios(space, o):
    Y, e = space
    assert Mat([[Q(v) for v in row] for row in Y]).rank() == 8
    D = o["D"]
    modulus = t * t - D

    def bar(a):
        return a.compose(*x, -t)

    def red(a):
        return a % modulus

    def tr(a):
        return 2 * red(a).subs({"t": 0})

    def norm(a):
        return red(a * bar(a))

    def load(y):
        return Q(*y[0]) + t * Q(*y[1])

    f = form(o["f"], mons(2)) / o["m"]
    L, Z, R = [
        form([load(a) for a in o[k]], mons(1 if k != "cross" else 2))
        for k in ("L", "Z", "cross")
    ]
    d = load(o["d"])
    b = (
        1674430678894159878792723677300947472503768194
        + 86297335720578045581755366202937134460533 * t
    ) / Q(e)
    bn = norm(b).to_dict()[(0,) * 5]
    co = cons(o)[2] * 10230
    c = bn * Q(co.numerator, co.denominator)
    assert c > 0 and c.sqrt() ** 2 == c
    ib = bar(b) / bn
    A = red(L**2 - d * Z**2)
    PJ = projector(o)
    assert not any(PJ([tr(A * f - R**2), tr(t * (A * f - R**2))], 4).entries())

    def line(k, j):
        return form(
            [Q(Y[4 * i + k][j]) + t * Q(Y[4 * i + k + 1][j]) for i in range(4)], x
        )

    u, v = [[line(k, j) for j in range(8)] for k in (0, 2)]
    N = [red(g * R) for g in u]
    M = [red(a * L - d * y * Z) for a, y in zip(u, v)]

    def render(i, j):
        g = u[i] * u[j]
        h = d * v[i] * v[j]
        r = u[i] * v[j] + u[j] * v[i]
        diag = 2 * tr(red((g + h) * L - d * r * Z) * red(bar(A) * ib))
        pair = 2 * tr(red(g - h) * red(bar(R) * ib))
        even = tr(N[i] * bar(N[j]) + f * M[i] * bar(M[j]))
        odd = tr(N[i] * bar(M[j]) + M[i] * bar(N[j]))
        return diag, pair, even, odd

    diag, pair, even, odd = zip(*(render(*a) for a in J))
    matrices = [PJ(u, j) for u, j in zip((diag, pair, even, odd), (5, 4, 6, 5))]
    U = PJ([v * norm(A) for v in x], 5)
    assert U.rank() == 4
    return matrices, U


def check(space, o, data):
    Z, U = ratios(space, o)
    Qs, maps = map(Mat, (data["quadrics"], data["map"]))
    assert Qs.nrows() == Qs.rank() == 20 and maps.nrows() == 4
    T = Mat([r for M in Z for r in M.tolist()])
    assert T.rank() == 16
    assert not any((T * Qs.transpose()).entries())
    for M in Z[1:]:
        assert not any((M * maps.transpose()).entries())
    R = Z[0] * maps.transpose()
    u = next(i for i, z in enumerate(U.entries()) if z)
    a = R.entries()[u] / U.entries()[u]
    assert a and R == U * a
    # Degree-three products of the quadrics and the four map entries
    # span all cubics mod 359, hence in characteristic zero. No base points.
    from points8 import products

    assert products(data["quadrics"] + data["map"], 1, 359).rank() == 120
    print(
        "20 independent quadrics verified. Product rank 16. Projection verified up to a single nonzero scale."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    check(*[json.load(open(k)) for k in ("tspace.json", "cover8.json", "octic.json")])
