"""Cross-check the finite support, signatures and Hasse invariants for B."""

from itertools import product
from math import prod
from check_plane2 import sign
from check_reduce2 import q, delta, K, M, inputs, verify
from companion_local12 import support, field, p, minors, diagonal


def sgn(x, r, t, u):
    if x == 0:
        return 0
    if type(x) == K:
        return sign(x, r)
    a = sgn(x.a, r, t, u)
    b = sgn(x.b, r, t, u) * (u if type(x) == M else t)
    if not a or not b or a == b:
        return a or b
    return a * sgn(x.norm(), r, t, u)


def run():
    _, B = verify(*inputs())
    assert all(sign(x, r) == 1 for x in (q, delta) for r in (-1, 1))
    rev = [row[::-1] for row in B[::-1]]
    D = list(diagonal(rev))
    signatures = [sum(sgn(x, *v) > 0 for x in D) for v in product((-1, 1), repeat=3)]
    print("real positive indices", signatures)
    assert min(signatures) > 0 and max(signatures) < 4
    nf, emb = field()
    H = p.matrix(4, 4, [emb(x) for row in B for x in row])
    # Recompute all cofactors by inverting over the primitive element field.
    J = H.matdet() * H ** (-1)
    for x, (i, j) in zip(
        minors(B), [(i, j) for i in range(4) for j in range(i, 4)], strict=True
    ):
        assert emb(x) == (-1) ** (i + j) * J[j, i]
    assert H.matdet() == prod(map(emb, D))
    a = list(map(emb, D))
    counts = [0, 0]
    for r in support(B):
        for v in p.idealprimedec(nf, r):
            sq = int(p.nfislocalpower(nf, v, H.matdet(), 2))
            counts[sq] += 1
            if sq:
                h = prod(
                    int(p.nfhilbert(nf, x, y, v))
                    for i, x in enumerate(a)
                    for y in a[:i]
                )
                assert h == p.nfhilbert(nf, -1, -1, v)
    assert counts == [60, 33]
    print("independent Hasse test passed", counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
