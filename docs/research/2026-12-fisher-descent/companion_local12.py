"""Prove isotropy of B over M. No global point coordinates are computed."""

from math import gcd, lcm, isqrt, prod
from itertools import combinations
from flint import fmpq_mat as R
from cypari2 import Pari
from check_reduce2 import M, L, d, q, delta, entries, inputs, verify, det

p = Pari()
p.allocatemem(256 * 1024**2, silent=True)


def norm(x):
    u = x.norm().norm()
    return u.a**2 - d * u.b**2


def minors(B):
    for i in range(4):
        for j in range(i, 4):
            x, y, z = [
                [v for k, v in enumerate(row) if k != j]
                for r, row in enumerate(B)
                if r != i
            ]
            yield (
                x[0] * (y[1] * z[2] - y[2] * z[1])
                - x[1] * (y[0] * z[2] - y[2] * z[0])
                + x[2] * (y[0] * z[1] - y[1] * z[0])
            )


def support(B):
    den = lcm(
        *(int(t.denominator) for row in B for v in row for t in entries(v)),
        *(int(t.denominator) for t in (q.a, q.b, delta.a, delta.b))
    )
    g = gcd(*(int(norm(t).numerator) for t in minors(B)))
    assert g.bit_length() == 1971
    n = 2 * g * den
    # Prove primality separately, and check completeness by division.
    for r in (
        6656483,
        7884004440166457,
        1249338306145726421857,
        206253114990847763081202284111243297675789,
    ):
        assert p.isprime(r)
        p.addprimes(r)
    primes = [int(a) for a in p.factor(n, 100000)[0]]
    for a in primes:
        assert p.isprime(a)
        while n % a == 0:
            n //= a
    assert n == 1 and len(primes) == 23
    return sorted(primes)


def field():
    t = M(L(0, isqrt(int(q.a.denominator))), 856047)
    a = M(1)
    rows = []
    for i in range(8):
        rows.append(entries(a))
        a *= t
    V = R(rows).inv()

    def poly(x):
        return p.Polrev([p(str(s)) for s in (R([entries(x)]) * V).entries()])

    P = p("x^8") - poly(a)
    assert p.polisirreducible(P) and all(p.denominator(z) == 1 for z in P.Vec())
    nf = p.nfinit([P, 100000])
    assert not len(p.nfcertify(nf)) and nf[0] == P and list(nf[1]) == [8, 0]

    def emb(x):
        return p.Mod(poly(x), P)

    return nf, emb


def diagonal(G):
    while G:
        a = G[0][0]
        assert a != 0
        yield a
        G = [
            [v - row[0] * G[0][j] / a for j, v in enumerate(row) if j] for row in G[1:]
        ]


def witness(nf, pr, a):
    def val(x):
        return int(p.nfeltval(nf, x, pr))

    pi = p.nfbasistoalg(nf, pr[1])
    assert val(pi) == 1

    def unit(x):
        v = val(x)
        assert v % 2 == 0
        return x / pi**v

    if pr[0] == 2:
        assert pr[2] == 4 and pr[3] == 1 and val(p(2)) == 4
        for t in (0, 1):
            z = unit(-(a[0] + t * a[2]) * a[1])
            for j in range(16):
                y = 1 + sum(((j >> (i - 1)) & 1) * pi**i for i in range(1, 5))
                if val(z - y * y) >= 9:
                    print("dyadic", val(a[0]), "t", t, "mask", j)
                    return "dyadic"
        raise AssertionError("no dyadic witness")
    parity = [val(x) % 2 for x in a]
    if sum(parity) != 2:
        return "three"
    mod = p.nfmodprinit(nf, pr)
    for i, j in combinations(range(4), 2):
        if parity[i] != parity[j]:
            continue
        z = p.nfmodpr(nf, unit(-a[i] * a[j]), mod)
        if z and z ** ((int(pr[0]) ** int(pr[3]) - 1) // 2) == 1:
            return "binary"
    raise AssertionError("no binary witness")


def run():
    _, B = verify(*inputs())
    nf, emb = field()
    a = list(map(emb, diagonal(B)))
    assert prod(a) == emb(det(B))
    real = list(zip(*(p.nfeltsign(nf, x) for x in a)))
    assert len(real) == 8 and all(set(map(int, col)) == {-1, 1} for col in real)
    counts = dict(dyadic=0, three=0, binary=0)
    ds = 0
    for r in support(B):
        places = p.idealprimedec(nf, r)
        assert sum(pr[2] * pr[3] for pr in places) == 8
        for pr in places:
            counts[witness(nf, pr, a)] += 1
            if p.nfislocalpower(nf, pr, prod(a), 2):
                ds += 1
                assert p.nfhilbert(nf, -a[0] * a[1], -a[0] * a[2], pr) == 1
    print("indefinite at all eight real places", counts, "square determinants", ds)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
