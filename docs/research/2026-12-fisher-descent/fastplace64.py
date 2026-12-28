"""Recover the four-dimensional field form in module coordinates."""

from audit_order import verify
from fieldaction import read, save, Z, I, R, sys, rows
from cypari2 import Pari
from math import prod


def prepare(i, cross=False):
    nf, H = verify(i)
    gp = Pari()
    gp.allocatemem(512 * 1024**2, silent=True)
    s = read(f"module_actions{i}")
    B = [Z(16, 16, list(map(I, r))) for r in s["values"]]
    T = [Z(64, 64, list(map(I, r))) for r in s["variables"]]
    offset = 60 if cross else 0
    J = Z([g.transpose().tolist()[-1 if cross else 0] for g in B]).transpose()
    assert J.det() != 0
    S = Z([r for g in T for r in g.transpose().tolist()[offset : offset + 4]])
    assert S.det() != 0
    # The coefficients in the verified integral basis use a common scaling.
    G = [Z(64, 64, list(map(I, r))) for r in read(f"integral_system{i}")["forms"]]
    V = Z([[g[u + offset, v + offset] for u in range(4) for v in range(4)] for g in G])
    N, d = (R(J).inv() * R(V)).numer_denom()
    assert J * N == d * V

    from itertools import permutations

    X = [gp.Col(list(map(int, r))) for r in N.transpose().tolist()]

    def mul(a, b):
        return gp.nfeltmul(nf, a, b)

    def product(seq):
        it = iter(seq)
        t = next(it)
        for y in it:
            t = mul(t, y)
        return t

    dets = [gp.Col([1] + [0] * 15)]
    for k in range(1, 5):
        z = 0 * dets[0]
        for p in permutations(range(k)):
            inv = sum(p[a] > p[b] for b in range(k) for a in range(b))
            z += (-1) ** inv * product(X[a * 4 + b] for a, b in enumerate(p))
        assert any(z)
        dets.append(z)
    sig = [
        list(map(int, gp.nfeltsign(nf, mul(dets[k], dets[k + 1])))) for k in range(4)
    ]
    positive = [sum(x == 1 for x in col) for col in zip(*sig)]
    print("positive", positive, flush=True)
    assert positive == ([2] * 8 if i == 12 else [])
    return (
        gp,
        nf,
        [dets[4], -dets[2], -product(dets[1:4])],
        [mul(dets[j], dets[j + 1]) for j in range(4)],
    )


def dyadic(gp, nf, P, diag, index):
    from random import Random

    rng = Random(481 + index)
    e = int(P[2])
    pi = P[1]

    def val(a):
        return int(gp.nfeltval(nf, a, P))

    def mul(a, b):
        return gp.nfeltmul(nf, a, b)

    assert val(pi) == 1
    vs = [val(a) for a in diag]
    h = max(vs)
    if sum((h - v) % 2 == 0 for v in vs) < 2:
        h += 1
    C = []
    for a, v in zip(diag, vs):
        c = a
        for j in range((h - v + 1) // 2):
            c = mul(mul(c, pi), pi)
        assert val(c) in (h, h + 1)
        C.append(c)
    pivot = next(j for j, c in enumerate(C) if val(c) == h)
    for count in range(30000):
        X = [
            [1] + [0] * 15 if j == pivot else [rng.randrange(8) for _ in range(16)]
            for j in range(4)
        ]
        z = sum(mul(c, mul(gp.Col(x), gp.Col(x))) for c, x in zip(C, X))
        if z == 0 or val(z) > h + 2 * e:
            print("dyadic", index, count, h, pivot, flush=True)
            save(f"dyadic16_{index}", dict(h=h, pivot=pivot, coords=X))
            return
    raise ArithmeticError("dyadic witness search exhausted")


def local(i, cross=False):
    gp, nf, vectors, diag = prepare(i, cross)
    from shrink11 import profile

    G = [Z(64, 64, list(map(I, r))) for r in read(f"integral_system{i}")["forms"]]
    N = prod(profile(G))
    primes = (
        [
            2,
            3,
            5,
            7,
            13,
            19,
            29,
            43,
            73,
            89,
            251,
            401,
            203659,
            451947809,
            1146714946224949,
        ]
        if i == 12
        else [2, 3, 5, 7, 11, 17, 23, 59, 61, 89, 139, 2069, 5981]
    )
    # Determinant and the two quaternion parameters up to squares.
    out = []
    for p in primes:
        assert gp.isprime(p) and N % p == 0
        while N % p == 0:
            N //= p
        signs = []
        for P in gp.idealprimedec(nf, p):

            def trim(v):
                k = int(gp.nfeltval(nf, v, P))
                assert k >= 0
                bound = k + 1 + (2 * int(P[2]) if p == 2 else 0)
                q = p ** ((bound + int(P[2]) - 1) // int(P[2]))
                y = gp.Col([int(t) % q for t in v])
                assert gp.nfeltval(nf, y, P) == k
                return y

            if p == 2 and i == 16 and not cross:
                dyadic(gp, nf, P, diag, len(signs))
                signs.append(2)
                continue
            z = trim(vectors[0])
            if not gp.nfislocalpower(nf, P, z, 2):
                signs.append(0)
            else:
                signs.append(
                    int(gp.nfhilbert(nf, trim(vectors[1]), trim(vectors[2]), P))
                )
        print("local", p, signs, flush=True)
        out.append([p, signs])
    assert N == 1 and all(-1 not in v for _, v in out)
    save(("cross_system" if cross else "local_fast") + str(i), out)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    local(int(sys.argv[1]), "--cross" in sys.argv)
