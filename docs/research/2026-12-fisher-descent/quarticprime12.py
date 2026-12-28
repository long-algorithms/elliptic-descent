from localiso11 import field, N, identity, Random, read
from block_reduce11 import load


def check():
    p = 23059
    G = [field(load(r), p) for r in read("left12_23059")["forms"]]
    rng = Random(p)

    def generic():
        return sum((g * rng.randrange(p) for g in G), N(8, 8, p))

    A = generic()
    T = A.inv() * generic()
    f = T.charpoly().factor()[1][0][0]
    assert f.degree() == 4
    B = identity(8, p)
    C = N(8, 8, p)
    bases = []
    for i, x in enumerate(f.coeffs()):
        C += B * int(x)
        if i < 4:
            bases.append(A * B)
        B = B * T

    def rank(L):
        return N([[int(x) for x in g.entries()] for g in L], p).rank()

    assert not C.rank() and rank(G) == rank(G + bases) == 4
    from flint import fmpz_mod_poly_ctx, fq_default_ctx
    from block_reduce11 import rows, Z, save

    K = fq_default_ctx(modulus=fmpz_mod_poly_ctx(p)([int(x) for x in f.coeffs()]))
    z = K.gen()
    L = N(
        [[int((z ** (i + j)).to_list()[3]) for j in range(4)] for i in range(4)], p
    ).inv()

    def pair(u, v):
        w = N(4, 1, [int((u * g * v.transpose())[0, 0]) for g in bases], p)
        return K([int(c) for c in (L * w).entries()])

    def act(u, a):
        return sum(
            (u * (T**i).transpose() * int(c) for i, c in enumerate(a.to_list())),
            N(1, 8, p),
        )

    x = N([[1] + [0] * 7], p)
    for j in range(1, 8):
        y = N([[int(t == j) for t in range(8)]], p)
        a, b, c = pair(x, x), pair(x, y), pair(y, y)
        disc = b * b - a * c
        if disc.is_zero():
            continue
        v = x if a.is_zero() else act(x, disc.sqrt() - b) + act(y, a)
        W = N([act(v, z**i).tolist()[0] for i in range(4)], p)
        assert W.rank() == 4 and not any((W * g * W.transpose()).rank() for g in G)
        print("quartic prime", p, f, "dimension", W.rank(), flush=True)
        U = load(read("left12_23059")["U"])
        V = W * field(U, p)
        assert V.rank() == 4
        save("quarticprime12", rows(Z([[int(x) for x in r] for r in V.tolist()])))
        return
    raise ArithmeticError


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    check()
