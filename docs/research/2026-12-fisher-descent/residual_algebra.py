"""Check free modules over the algebras acting on residual polar systems."""

from flint import fmpz_mod_ctx, fmpz_mod_mat as M
from block_reduce11 import I, Z, modulus, mod, read
from primeblock11 import eye
from random import Random


def test(m, P, d, cross):
    k = P.ncols()
    assert k % d == 0 and m % 2 and P.nrows() == 16 * k
    r = k // d
    L = fmpz_mod_ctx(m)
    G = [M(Z(k, k, v), L) for v in Z(16, k * k, P.entries()).tolist()]
    A = G[-2] if cross else G[0]
    Id = M(eye(k), L)
    Ai = A.inv()
    assert Ai * A == Id and all(g == g.transpose() for g in G)
    print("unimodular", m.bit_length(), k, d, flush=True)
    T = Ai * G[-1 if cross else 1] if d > 1 else Id
    assert A * T == T.transpose() * A
    powers = [Id]
    for i in range(d):
        powers.append(powers[-1] * T)
    rng = Random(431 if cross else 421)
    V = M([[rng.randrange(2000) for j in range(k)] for i in range(r)], L)
    U = M(
        [
            row
            for v in V.tolist()
            for B in powers[:-1]
            for row in (M([v], L) * B.transpose()).tolist()
        ],
        L,
    ).transpose()
    Y = U.inv()
    assert U * Y == Id
    print("cyclic generators", r, flush=True)
    x = M([V.tolist()[0]], L).transpose()

    def relation(C):
        c = (Y * C * x).entries()
        assert not any(c[d:]), sum(bool(i) for i in c)
        assert C == sum((B * int(y) for B, y in zip(powers[:-1], c[:d])), M(k, k, L))
        return c[:d]

    c = relation(powers[d])
    D = sum((powers[i - 1] * int(c[i] * i) for i in range(1, d)), M(k, k, L))
    D = powers[d - 1] * d - D
    assert D * D.inv() == Id
    R = [relation(Ai * g) for g in G]
    W = M(R[:d], L)
    assert W * W.inv() == M(eye(d), L)
    print("all forms passed", m.bit_length(), flush=True)
    return M(R, L) * W.inv()


def restrict(F, m, k, cross, with_kernel=False):
    L = fmpz_mod_ctx(m)
    n = 64 - k
    rng = Random(513 if cross else 1247)
    A = sum((M(g, L) * rng.randrange(1, 100) for g in F), M(64, 64, L))
    B = M([r[:n] for r in A.tolist()[:n]], L)
    Y = B.inv()
    assert Y * B == M(eye(n), L)
    V = -Y * M([r[n:] for r in A.tolist()[:n]], L)
    U = Z([[I(int(z)) for z in r] for r in V.tolist()] + eye(k).tolist())
    P = []
    for g in F:
        T = mod(g, m * m) * U
        assert not any(mod(T, m).entries())
        P += mod(U.transpose() * (T / m), m).tolist()
    return (Z(P), U) if with_kernel else Z(P)


def run(i, cross):
    assert i in (12, 16)
    F = [Z(64, 64, list(map(I, r))) for r in read(f"maximal{i}")["forms"]]
    assert len(F) == 16 and all(g == g.transpose() for g in F)
    if i == 12:
        S = [(I(m), k) for m, k in read("largerows12") if k and m != "203659"]
    else:
        S = [(modulus(4), 6), (modulus(5), 24)]
    assert [k for _, k in S] == ([16, 6, 24] if i == 12 else [6, 24])
    if i == 12:
        order = I(2) ** 9 * 13**2 * (19 * 29 * 43 * 89 * 203659) ** 4 * 251**2
    else:
        order = I(2) * (11 * 17 * 23 * 59 * 61 * 89 * 2069 * 5981) ** 4
    gain = I(1)
    base = I(1)
    for m, k in S:
        assert m > 1 and m % 2 and base.gcd(m) == 1
        base *= m
        order *= m**k
        d = {16: 8, 6: 1, 24: 4}[k]
        test(m, restrict(F, m, k, cross), d, cross)
        if k == 6 or k == 24:
            gain *= m ** (2 * d)
    print("guaranteed additional index in bits", gain.bit_length(), flush=True)
    D = abs(Z([list(map(I, r)) for r in read(f"maximal{i}")["dual"]]).det())
    print("attainable index in bits", (D * gain).bit_length(), flush=True)
    assert order % (gain**2) == 0
    print(
        "polar order before and after in bits",
        order.bit_length(),
        (order // gain**2).bit_length(),
        flush=True,
    )


if __name__ == "__main__":
    import argparse

    if not __debug__:
        raise RuntimeError
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("entry", type=int, choices=[12, 16])
    parser.add_argument(
        "--cross",
        action="store_true",
        help="use different generators, matrices and kernel probe",
    )
    args = parser.parse_args()
    run(args.entry, args.cross)
