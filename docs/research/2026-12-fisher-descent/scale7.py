from audit import ij
from fractions import Fraction as Fr
from math import gcd, lcm
from itertools import combinations_with_replacement as tuples


def normscale(h):
    from descent import P, witness
    from math import isqrt

    h = P(h)
    # Extract the square class without factoring factors already known to be squares.
    s = 1
    for q, k in P.factor(abs(h), 100000).python():
        if k % 2:
            for r, j in P.factor(q).python():
                if j % 2:
                    s *= r
    if h < 0:
        s = -s
    assert (h / s).issquare()
    P.setrand(1)
    v = witness(P.matdiagonal([1, -35, -s]))
    print("mu", v, s, flush=True)
    n = (v[0] ** 2 - 35 * v[1] ** 2) * h
    q = P(isqrt(int(n.numerator()))) / isqrt(int(n.denominator()))
    assert q * q == n
    return int(v[0]), int(v[1]), Fr(str(q))


def prim(qs, o):
    from pushout import clear
    from flint import fmpz_mat

    def coord(d, a):
        y, n = clear(a)
        if d == 1:
            return Fr(gcd(*y), n)
        ix = list(tuples(range(4), d))
        M = []
        for Q in (o["F"], o["G"]):
            for js in tuples(range(4), d - 2):
                x = [0] * len(ix)
                for h, b in zip(ij, Q):
                    x[ix.index(tuple(sorted(h + js)))] = b
                M.append(x)
        N = fmpz_mat([list(s) for s in zip(*M)])
        H, T = N.hnf(transform=True)
        assert T * N == H and abs(T.det()) == 1 and N.rank() == len(ix) - 4 * d
        z = T * fmpz_mat([[a] for a in y])
        return Fr(gcd(*[int(z[i, 0]) for i in range(N.rank(), len(ix))]), n)

    a = [coord(d, v) for d, v in enumerate(qs, 1)]
    return Fr(gcd(*[x.numerator for x in a]), lcm(*[x.denominator for x in a]))


def calc(o, l, r, mu):
    a, b, k = mu

    def trace(v):
        return [a * Fr(*u[0]) + 35 * b * Fr(*u[1]) for u in v]

    # (u2+w*u1+(u4+w*u3)/v)/w
    qs = [trace(l["plane"]), trace(l["H"])] + [
        [k * Fr(x) for x in r[name]] for name in ("B", "A")
    ]
    c = prim(qs, o)
    return [[z / c for z in v] for v in qs], c
