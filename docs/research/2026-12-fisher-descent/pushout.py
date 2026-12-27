"""Rational polynomial and primitive-content arithmetic for the last pushout."""

from math import lcm

from flint import fmpz_mat

from audit import Q, combinations_with_replacement, gcd, ij, mul, span


def dual(x):
    return [[Q(*v[i]) for v in x] for i in [0, 1]]


def coeff(a, b):
    return [a[i] * b[j] + (a[j] * b[i] if i != j else 0) for i, j in ij]


def combine(*terms):
    return [sum(a * v[i] for a, v in terms) for i in range(len(terms[0][1]))]


def norm(a, b, d):
    return combine((1, coeff(a, a)), (-d, coeff(b, b)))


def clear(v):
    n = lcm(*(x.denominator for x in v))
    return [int(x * n) for x in v], n


def cons(o):
    D = o["D"]
    F, G, h = o["F"], o["G"], o["f"]
    m = o["m"]
    X, Y = dual(o["L"])
    U, V = dual(o["Z"])
    A, B = dual(o["cross"])
    r, s = [Q(*v) for v in o["d"]]
    E = combine((1, coeff(U, U)), (D, coeff(V, V)))
    I = coeff(U, V)
    J = combine((1, coeff(X, X)), (D, coeff(Y, Y)), (-r, E), (-2 * D * s, I))
    K = combine((2, coeff(X, Y)), (-s, E), (-2 * r, I))
    gens = [mul(q, e) for q in [F, G] for e in identity(10)]
    _, test = span(gens)
    assert test(clear(combine((1, mul(h, J)), (-m, mul(A, A)), (-D * m, mul(B, B))))[0])
    assert test(clear(combine((1, mul(h, K)), (-2 * m, mul(A, B))))[0])
    ev = combine((Q(1, m), mul(h, norm(X, Y, D))), (1, mul(A, A)), (-D, mul(B, B)))
    I3 = list(combinations_with_replacement(range(4), 3))

    def cubic(L, F):
        c = [0] * 20
        for i, a in enumerate(L):
            for (j, k), b in zip(ij, F):
                c[I3.index(tuple(sorted([i, j, k])))] += a * b
        return c

    od = combine((2, cubic(X, A)), (-2 * D, cubic(Y, B)))
    gen3 = [cubic(e, q) for q in [F, G] for e in identity(4)]

    def primitive(gens, v):
        M = fmpz_mat([list(u) for u in zip(*gens)])
        H, T = M.hnf(transform=True)
        assert H == T * M and abs(T.det()) == 1
        assert all(
            not H[i, j] for i in range(M.rank(), H.nrows()) for j in range(H.ncols())
        )
        a, b = clear(v)
        y = T * fmpz_mat([[z] for z in a])
        value = gcd(*[int(y[i, 0]) for i in range(M.rank(), T.nrows())])
        return Q(value, b)

    a, b = primitive(gens, ev), primitive(gen3, od)
    c = Q(gcd(a.numerator, b.numerator), lcm(a.denominator, b.denominator))
    return ev, od, c


def identity(n):
    return [[int(i == j) for i in range(n)] for j in range(n)]


def value(x, cs, J):
    from math import prod

    return sum(c * prod(x[i] for i in js) for c, js in zip(cs, J))
