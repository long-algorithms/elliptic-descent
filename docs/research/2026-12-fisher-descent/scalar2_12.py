"""Verify the reduced constant and both norm existence claims for Fisher 12."""

from check_reduce2 import K, L, M, read, entries, unpack, delta, q, Q
from companion_local12 import p
from math import isqrt
from flint import fmpq_mat as R
from trace12 import alpha


def fieldL():
    t = L(0, K(isqrt(int(q.a.denominator))))
    a = L(1)
    rows = []
    for _ in range(4):
        rows.append(entries(M(a))[:4])
        a *= t
    W = R(rows)
    V = W.inv()

    def poly(x):
        return p.Polrev([p(str(s)) for s in (R([entries(M(x))[:4]]) * V).entries()])

    P = p("x^4") - poly(a)
    nf = p.nfinit(P)
    assert not len(p.nfcertify(nf))

    def emb(x):
        return p.Mod(poly(x), P)

    def rev(y):
        v = list(p.lift(y).Vecrev())
        assert len(v) <= 4
        row = R([[Q(str(t)) for t in v] + [Q(0)] * (4 - len(v))]) * W
        x = unpack(row.entries() + [0] * 4).a
        assert emb(x) == y
        return x

    return nf, emb, rev


def load(file):
    return L(*[K(*z) for z in read(file)["beta"]])


def support(nf, a):
    primes, exps = p.idealfactor(nf, a)
    I = p.idealhnf(nf, 1)
    out = set()
    for P, v in zip(primes, exps, strict=True):
        l = int(P[0])
        assert p.isprime(l) and any(Q == P for Q in p.idealprimedec(nf, l))
        out.add(l)
        I = p.idealmul(nf, I, p.idealpow(nf, P, v))
    assert I == p.idealhnf(nf, a)
    return out


def verify():
    nf, emb, rev = fieldL()
    assert list(nf[1]) == [4, 0]
    D = emb(delta)
    assert all(x > 0 for x in [delta.a, delta.a**2 - 828680528299 * delta.b**2])
    h = unpack(read("scalar2_12")["h"])
    b = load("scalar2_12")
    assert b != 0 and b == load("star2_12") * h.norm()
    assert rev(emb(b)) == b
    S = support(nf, D) | {2}
    for scale in read("eighth_12")["options"]:
        a = emb(2 * b / L(alpha(scale)))
        places = S | support(nf, a)
        count = 0
        for l in sorted(places):
            for P in p.idealprimedec(nf, l):
                count += 1
                assert p.nfhilbert(nf, D, a, P) == 1

                def val(x):
                    return int(p.nfeltval(nf, x, P))

                if l == 2:
                    assert P[2] == 4 and P[3] == 1 and val(D) == 0
                    pi = emb(
                        L(
                            K(Q(3, 2), Q(-1, 2)),
                            K(
                                Q(-132841917167, 963840),
                                Q(-209702867603317, 2857658105172480),
                            ),
                        )
                    )
                    assert val(pi) == 1 and val((1 + pi**2 + pi**3) ** 2 - D) >= 9
                else:
                    m, n = val(D), val(a)
                    u = (-1) ** ((m * n) % 2) * D**n / a**m
                    assert val(u) == 0
                    r = p.nfmodpr(nf, u, P)
                    assert r ** ((l ** int(P[3]) - 1) // 2) == 1
        assert len(places) == 26 and count == 73
        print(scale, "verified", count, "finite places and four real places")
    return h, b


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    verify()
