"""Octic field and section calculations for Fisher 16."""

from reduce_comp16 import *
from cypari2 import Pari
from math import isqrt
from functools import lru_cache

p = Pari()
p.allocatemem(512 * 1024**2, silent=True)
B = matrix(list(map(unpack, read("compressed16")["quad"])))


def nm(x):
    y = x.norm().norm()
    return y.a**2 - d * y.b**2


def diagonal(G):
    while G:
        a = G[0][0]
        assert a != 0
        yield a
        G = [
            [v - row[0] * G[0][j] / a for j, v in enumerate(row) if j] for row in G[1:]
        ]


@lru_cache(None)
def field():
    t = M(
        L(0, K("221726658999/1210", "68524341/5204210")),
        L(K("28/5", "199262/335910932905")),
    )
    a = M(1)
    rows = []
    for i in range(8):
        rows.append(entries(a))
        a *= t
    change = R(rows).inv()

    def poly(x):
        return p.Polrev([p(str(s)) for s in (R([entries(x)]) * change).entries()])

    P = p("x^8") - poly(a)
    assert p.polisirreducible(P) and all(p.denominator(z) == 1 for z in P.Vec())
    nf = p.nfinit(P)

    assert not len(p.nfcertify(nf)) and nf[0] == P and list(nf[1]) == [0, 4]

    def emb(x):
        return p.Mod(poly(x), P)

    def unemb(z):
        l = z.lift()
        v = R([[Q(str(l.polcoef(i))) for i in range(8)]]) * R(rows)
        return unpack(v.tolist()[0])

    return nf, emb, unemb


nf, emb, unemb = field()
B = [[a * 9 for a in row] for row in B]


def section(t):
    return congruence(B, [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, t]])


def det3(H):
    a, b, c = H
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


a = det3(section(0))
b = (det3(section(1)) - det3(section(-1))) / 2
c = det3(section(1)) - b - a
D = B[0][1] * B[0][1] - B[0][0] * B[1][1]
G = emb(D)
b0 = emb(-B[0][0])
fa, fb, fc = map(emb, [a, b, c])


def f(t):
    return (fc * t + fb) * t + fa


I = p.idealhnf(nf, emb(B[0][0]))
for row in B:
    for u in row:
        I = p.idealadd(nf, I, emb(u))
I3 = p.idealnorm(nf, I) ** 3
primes = [2, 3, 5, 7, 11, 17, 23, 47, 53, 59, 61, 79, 89, 139, 442271]


def test(t, P):
    return p.nfhilbert(nf, G, b0 * f(t), P) == 1
