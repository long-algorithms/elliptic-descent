"""An isotropic ternary section of the Fisher 12 companion over M."""

from itertools import product
from math import prod
from check_reduce2 import M, unpack, congruence, inputs, verify
from companion_local12 import p, field, norm, support, diagonal
from audit_companion12 import sgn

P = 1075886018481
T = unpack(
    [
        "-5379396976012",
        "-16",
        "17997912175399/481920",
        "13799740335743917/714414526293120",
        "-2632859870/401",
        "-2926/401",
        "-422505287067987/28182280",
        "-10987432156754629021/668453858434929280",
    ]
)


def section(B):
    return congruence(B, [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, P, T]])


def witness(nf, pr, a):
    pi = p.nfbasistoalg(nf, pr[1])

    def val(x):
        return int(p.nfeltval(nf, x, pr))

    assert val(pi) == 1

    def unit(x):
        v = val(x)
        assert v % 2 == 0
        return x / pi**v

    if pr[0] == 2:
        assert val(p(2)) == 4
        for t in (0, 1):
            x = -(a[0] + t * a[2]) * a[1]
            if val(x) % 2:
                continue
            z = unit(x)
            for mask in range(16):
                y = 1 + sum(((mask >> (i - 1)) & 1) * pi**i for i in range(1, 5))
                if val(z - y * y) >= 9:
                    print("dyadic", val(a[0]), t, mask, val(x))
                    return "dyadic"
        raise AssertionError("dyadic test")
    v = [val(x) % 2 for x in a]
    if v[0] == v[1] == v[2]:
        return "three"
    i, j = [i for i in range(3) if v.count(v[i]) == 2]
    z = p.nfmodpr(nf, unit(-a[i] * a[j]), p.nfmodprinit(nf, pr))
    assert z and z ** ((int(pr[0]) ** int(pr[3]) - 1) // 2) == 1, pr[0]
    return "binary"


def run():
    _, B = verify(*inputs())
    nf, emb = field()
    assert all(p.denominator(x) == 1 for x in p.nfalgtobasis(nf, emb(T)))
    H = section(B)
    D = list(diagonal(H))
    assert len(D) == 3
    signs = [sum(sgn(x, *s) > 0 for x in D) for s in product((-1, 1), repeat=3)]
    assert min(signs) > 0 and max(signs) < 3
    print("positive indices", signs, flush=True)
    det = prod(D)
    a = list(map(emb, D))
    A = p.matrix(3, 3, [emb(x) for row in H for x in row])
    assert A.matdet() == emb(det) == prod(a)
    N = abs(norm(det))
    assert N.denominator == 1 and p.nfeltnorm(nf, emb(det)) in (
        int(N.numerator),
        -int(N.numerator),
    )
    n = int(N)
    counts = dict(dyadic=0, three=0, binary=0)
    for r in support(B):
        while n % r == 0:
            n //= r
        for pr in p.idealprimedec(nf, r):
            counts[witness(nf, pr, a)] += 1
            if r != 2:
                assert p.nfhilbert(nf, -a[0] * a[1], -a[0] * a[2], pr) == 1
    print(counts, "remaining bits", n.bit_length(), flush=True)
    assert n.bit_length() == 1825 and p.isprime(n)
    print("prime proved, one remaining place by the norm formula")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
