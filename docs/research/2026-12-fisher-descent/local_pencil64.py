"""Test all scalar square classes in a binary rational pencil at selected odd places."""

from plane_audit64 import gp, Z, R, eye, load, read, sys, source
from math import prod
from itertools import combinations, product


def hasse(G, p):
    # Reduce each diagonal square class to valuation parity and its leading unit.
    minors = [1] + [int(Z([r[:j] for r in G.tolist()[:j]]).det()) for j in range(1, 13)]
    assert all(minors)

    def red(x):
        e = 0
        while x % p == 0:
            e += 1
            x //= p
        return x % (8 if p == 2 else p) * p ** (e % 2)

    diag = [red(x * y) for x, y in zip(minors, minors[1:])]
    return prod(int(gp.hilbert(x, y, p)) for x, y in combinations(diag, 2))


def reverse_hasse(G, p):
    # Use trailing minors and the elementary formula for the odd Hilbert symbol.
    a = G.tolist()
    z = [1] + [int(Z([r[-j:] for r in a[-j:]]).det()) for j in range(1, 13)]
    assert all(z)

    def pair(v):
        e = 0
        while v % p == 0:
            v //= p
            e += 1
        return e % 2, 1 if pow(v % p, (p - 1) // 2, p) == 1 else -1

    y = [pair(v * w) for v, w in zip(z, z[1:])]
    return prod(
        (-1) ** (e * f * ((p - 1) // 2)) * u**f * v**e
        for (e, u), (f, v) in combinations(y, 2)
    )


def cases(H, p):
    assert p > 2 and gp.isprime(p)
    d = int((H * H)[0, 0])
    assert d and H * H == eye(12) * d
    z = 1
    while d % (p * p) == 0:
        d //= p * p
        z *= p
    n = next(x for x in range(2, p) if gp.kronecker(x, p) == -1)
    if d % p == 0:
        return "ramified", [(z, 0), (z * n, 0), (0, 1), (0, n)]
    if gp.kronecker(d, p) == -1:
        a = next(x for x in range(p) if gp.kronecker(x * x - d, p) == -1)
        return "inert", [(z, 0), (a * z, 1), (p * z, 0), (a * z * p, p)]
    t = next(x for x in range(1, p * p) if (x * x - d) % (p * p) == 0)
    classes = [1, n, p, n * p]
    out = []
    for a, b in product(classes, repeat=2):
        # Under the two embeddings the values agree with a,b modulo p^2.
        u = ((a + b) * pow(2, -1, p * p)) % (p * p)
        v = ((a - b) * pow(2 * t, -1, p * p)) % (p * p)
        assert (u + v * t - a) % (p * p) == (u - v * t - b) % (p * p) == 0
        out.append((z * u, v))
    return "split", out


def check(i, x):
    S = load(read(f"opp_plane_{i}_{x}")["Y"])
    P = load(read(f"quartic_plane_{i}")["C"])
    U = R(load(read(f"pari_order{i}")["Y"])).inv().numer_denom()[0]
    val = [
        Z(16, 16, r) for r in (U * load(read(f"section_actions{i}")["values"])).tolist()
    ]
    b = val[1]
    z = next(y for y in val if y.minpoly().degree() == 8)
    D = Z([(S * g * S.transpose()).entries() for g in source(i)])
    J = P * z * D
    assert J.rank() == 2
    a = next(Z([r]) for r in (P * z).tolist() if any((Z([r]) * D).entries()))
    h = 2 * b + b.minpoly()[1] * eye(16)
    H = Z(12, 12, (a * D).entries())
    V = Z(12, 12, (a * h * D).entries())
    assert H.det() and Z(J.tolist() + [H.entries(), V.entries()]).rank() == 2
    assert Z([H.entries(), V.entries()]).rank() == 2
    A, F = H, V
    T = R(A).inv() * R(F)
    f = T.minpoly()
    assert f.degree() == 2
    W, q = (T * 2 + R(eye(12)) * f[1]).numer_denom()
    G = A * W
    assert G == G.transpose() and W.charpoly() == W.minpoly() ** 6
    assert W.minpoly().degree() == 2 and gp.polisirreducible(
        gp.Polrev(list(map(int, W.minpoly().coeffs())))
    )
    for p in ([3, 7, 73] if i == 12 else [5]):
        kind, allpairs = cases(W, p)
        data = [hasse(A * u + G * v, p) for u, v in allpairs]
        assert kind == "split" and len(allpairs) == 16 and data == [-1] * 16
        assert data == [reverse_hasse(A * u + G * v, p) for u, v in allpairs]
        print(p, kind, data, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    i = int(sys.argv[1])
    check(i, {12: 1377, 16: 1216}[i])
