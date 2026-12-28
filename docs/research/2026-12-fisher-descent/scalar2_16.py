"""Verify the reduced constant and both norm existence claims for Fisher 16."""

from reduce_comp16 import K, L, M, read, entries, unpack, delta, q, Q
from section_field16 import p

from flint import fmpq_mat as R
from trace16 import alpha


def fieldL():
    t = L(0, K(int(q.a.denominator)))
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
    assert list(nf[1]) == [2, 1]
    D = emb(L(delta))
    d = 288950584484881
    assert q.a > 0 and q.b > 0 and q.a**2 < d * q.b**2
    assert delta.a > 0 and delta.b < 0 and delta.a**2 < d * delta.b**2
    h = unpack(read("scalar2_16")["h"])
    b = load("scalar2_16")
    assert b != 0 and b == load("star2_16") * h.norm()
    assert rev(emb(b)) == b
    S = support(nf, D) | {2}
    for scale in read("eighth_16")["options"]:
        c = 2 * b / L(alpha(scale))
        assert min(c.a.a, c.a.b, c.norm().a, c.norm().b) > 0
        a = emb(c)
        places = S | support(nf, a)
        count = 0
        for l in sorted(places):
            for P in p.idealprimedec(nf, l):
                count += 1
                assert p.nfhilbert(nf, D, a, P) == 1

                def val(x):
                    return int(p.nfeltval(nf, x, P))

                if l != 2:
                    m, n = val(D), val(a)
                    u = (-1) ** ((m * n) % 2) * D**n / a**m
                    assert val(u) == 0
                    r = p.nfmodpr(nf, u, P)
                    assert r ** ((l ** int(P[3]) - 1) // 2) == 1
        assert len(places) == 22 and count == 58
        print(scale, "verified", count, "finite places and two real places")
    return h, b


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    verify()
