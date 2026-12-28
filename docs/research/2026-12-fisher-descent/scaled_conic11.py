"""Generate a reduced rational system for the corrected norm conic of entry 12."""

from wedge11 import algebra, comb, lattice, bits, save, pack, R, Z, Q, read, eye
from shrink11 import profile, lattice as modlattice, coprime, step
from sympy import primerange
from math import gcd, prod
from scale11 import multiplier
from compact11 import compact
from quartic9 import key
from short11 import dual


def normsystem(i):
    E, O, ZK, table = algebra(i)
    N = type(E[0])
    C = compact(N, N(1))
    B = [C(comb(list(map(Q, r)), E)) for r in read(f"rank11_{i}")]
    scale = C(multiplier(E))
    B = [scale * h for h in B]
    a, b, c = B[0], B[1], B[4]
    det = a * c - b * b
    Y = [
        ((c * B[j] - b * B[key(1, j)]) / det, (a * B[key(1, j)] - b * B[j]) / det)
        for j in range(4)
    ]
    V = R([(s * C(t)).coords() + (v * C(t)).coords() for s, v in Y for t in ZK])
    F, d = V.numer_denom()
    print("integral", bits(F), d.bit_length(), flush=True)
    G = lattice(F)
    print("basis", bits(G), flush=True)
    H = G.lll()
    print("reduced", bits(H), flush=True)
    P = [(C(comb(r[:8], E)), C(comb(r[8:], E))) for r in (R(H) / d).tolist()]
    Z0 = R(
        [
            (x * (a * s + b * t) + y * (b * s + c * t)).coords()
            for x, y in P
            for s, t in P
        ]
    )
    print(
        "norm", bits(Z0.numer_denom()[0]), Z0.numer_denom()[1].bit_length(), flush=True
    )
    V = R([(-(C(x) * C(y))).coords() for x in ZK for y in ZK])
    W = R(Z0.tolist() + V.tolist()).transpose()
    L, G = dual(W)
    assert L * W == R(G) and L.det() and H.det()
    print("primitive", bits(G), flush=True)
    save(
        "scnorm11",
        dict(
            P=pack((R(H) / d).tolist()),
            L=pack(L.tolist()),
            G=[[str(x) for x in r] for r in G.tolist()],
        ),
    )


def nmforms():
    out = []
    for r in read("scnorm11")["G"]:
        row = list(map(int, r))
        A = Z(24, 24)
        for j in range(24):
            for k in range(24):
                if j < 16 and k < 16:
                    A[j, k] = row[j * 16 + k]
                if j >= 16 and k >= 16:
                    A[j, k] = row[256 + 8 * (j - 16) + k - 16]
        assert A == A.transpose()
        out.append(A)
    return out


def run0():
    F = nmforms()
    print("dets", F[0].det().bit_length(), flush=True)
    D = profile(F)
    print("profile", [x.bit_length() for x in D], flush=True)
    save("scprof11", [str(t) for t in D])


def reduce():
    F = nmforms()
    A = F
    X = R(eye(24))
    D = list(map(int, read("scprof11")))
    small = [p for p in primerange(2, 100000) if D[-1] % p == 0]
    print(small, flush=True)
    for p in small:
        while out := step(F, p):
            H, k = out
            X = R(H) * X / p
            F = [H * B * H.transpose() / (p * p) for B in F]
    T = X.numer_denom()[0].lll(transform=True)[1]
    X = R(T) * X
    F = [T * B * T.transpose() for B in F]
    D = profile(F)
    print("small", F[0].det().bit_length(), flush=True)
    E = gcd(*(int(B.det()) for B in F)) // prod(D)
    L = []
    for u, v in zip([1] + D, D + [E * D[-1]]):
        z = v // u
        for p in small:
            while z % p == 0:
                z //= p
        if z > 1:
            L.append(z)
    print("blocks", [z.bit_length() for z in coprime(L)], flush=True)
    for m in coprime(L):
        while True:
            U = modlattice(F, m)
            V = modlattice([U * B * U.transpose() / m for B in F], m)
            H = (V * U).lll()
            det = abs(int(H.det()))
            assert m**24 % det == 0
            if det == m**24:
                break
            print(m.bit_length(), (m**24 // det).bit_length(), flush=True)
            X = R(H) * X / m
            F = [H * B * H.transpose() / (m * m) for B in F]
    T = X.numer_denom()[0].lll(transform=True)[1]
    X = R(T) * X
    F = [T * B * T.transpose() for B in F]
    assert all(X * R(B) * X.transpose() == R(C) for B, C in zip(A, F))
    print(
        "remaining",
        F[0].det().bit_length(),
        [x.bit_length() for x in profile(F)],
        flush=True,
    )
    save(
        "scred11",
        dict(X=pack(X.tolist()), forms=[[str(z) for z in r.entries()] for r in F]),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    normsystem(12)
    run0()
    reduce()
