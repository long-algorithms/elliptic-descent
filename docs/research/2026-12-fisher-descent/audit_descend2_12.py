"""Check the original scalar identity by independent PARI polynomial arithmetic."""

from companion_local12 import field, p
from check_reduce2 import K, L, M, unpack, read
from scalar2_12 import load
from trace12 import alpha


def audit():
    nf, emb = field()
    z = read("scalar2_12")
    # Independent involution on the primitive element of the octic field.
    from check_reduce2 import q
    from math import isqrt

    gen = M(L(0, isqrt(int(q.a.denominator))), 856047)
    co = emb(M(gen.a, -gen.b))

    def norm(x):
        return x * p.subst(p.lift(x), "x", co)

    beta = emb(M(load("star2_12")))
    v = emb(unpack(z["h"]))
    assert beta * norm(v) == emb(M(load("scalar2_12")))
    for s, rows in z["solutions"].items():
        scale = int(s)
        a = p(str(alpha(scale)))
        assert a == -555198069 * abs(scale)

        def correct(t):
            w = emb(unpack(t))
            return a * norm(w) == 2 * beta * norm(v)

        assert correct(rows)
        for i in range(8):
            T = rows[:]
            T[i] = str(p(T[i]) + 1)
            assert not correct(T)
        print(s, "PARI polynomial identity verified and eight mutations rejected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    audit()
