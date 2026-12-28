"""Check the original scalar identity by independent PARI polynomial arithmetic."""

from section_field16 import field, p
from reduce_comp16 import K, L, M, unpack, read
from scalar2_16 import load
from trace16 import alpha


def audit():
    nf, emb, _ = field()
    z = read("scalar2_16")
    # Independent involution on the primitive element of the octic field.
    gen = M(
        L(0, K("221726658999/1210", "68524341/5204210")),
        L(K("28/5", "199262/335910932905")),
    )
    assert emb(gen) == p.Mod(p("x"), nf[0])
    co = emb(M(gen.a, -gen.b))

    def norm(x):
        return x * p.subst(p.lift(x), "x", co)

    beta = emb(M(load("star2_16")))
    v = emb(unpack(z["h"]))
    assert beta * norm(v) == emb(M(load("scalar2_16")))
    for s, rows in z["solutions"].items():
        scale = int(s)
        a = p(str(alpha(scale)))
        assert a == -149783235656 * abs(scale)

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
