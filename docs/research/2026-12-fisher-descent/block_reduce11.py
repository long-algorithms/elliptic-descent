"""Compress and enlarge the common lattice of the degree-sixteen fixed quadric (entry 16)."""

from flint import fmpz as I, fmpz_mat as Z, fmpq_mat as R
from fixed11 import setup, read, save
from shrink11 import coprime, hnf
from math import prod
from sympy import primerange
from time import monotonic
import argparse


def data(i):
    r = read("quad16_" + str(i))
    G = Z([[int(x) for x in row] for row in r["forms"]])

    def matrix(r):
        P = Z(64, 64)
        v = iter(r)
        for j in range(64):
            for k in range(j, 64):
                P[j, k] = P[k, j] = next(v) * (2 if j == k else 1)
        return P

    rows = [matrix(r) for r in G.tolist()]

    return rows


def rows(A):
    return [[str(x) for x in row] for row in A.tolist()]


def load(r):
    return Z([[I(x) for x in row] for row in r])


def mod(A, m):
    return Z(A.nrows(), A.ncols(), [x % m for x in A.entries()])


def null(A, m):
    n = A.ncols()
    B = mod(A, m)
    T = Z([[I(j == k) for k in range(n)] for j in range(n)])
    for j in range(n):
        if B.nrows() == 0:
            break
        g = None
        pivot = None
        for idx, z in enumerate(B.entries()):
            if not z:
                continue
            d = z.gcd(m)
            if d == 1:
                pivot = divmod(idx, B.ncols())
                break
            g = d
        if pivot is None:
            if g:
                raise ValueError(("split", g))
            break
        a, b = pivot
        c = pow(B[a, b], -1, m)
        x = Z([[B[t, b]] for t in range(B.nrows()) if t != a])
        r = Z([[(c * B[a, t]) % m for t in range(B.ncols()) if t != b]])
        y = Z([[T[t, b]] for t in range(n)])
        t0 = Z([[z for t, z in enumerate(l) if t != b] for l in T.tolist()])
        B0 = Z(
            [
                [z for t, z in enumerate(l) if t != b]
                for i, l in enumerate(B.tolist())
                if i != a
            ]
        )
        T = mod(t0 - y * r, m)
        if T.ncols() == 0:
            return Z(0, n)
        if B.nrows() == 1:
            break
        B = mod(B0 - x * r, m)
    assert not any(mod(A * T, m).entries())
    return T.transpose()


def compress(i):
    t = monotonic()
    F = data(i)
    g = [f.tolist() for f in F]
    out = []
    for j in range(4):
        S = Z([A[16 * j] for A in g])
        V = Z([r[:16] for A in g for r in A[16 * j : 16 * j + 16]])
        H = hnf(V)
        X = Z([r[:16] for r in S.tolist()])
        assert X.det()
        print(
            "orbit",
            j,
            H.det().bit_length(),
            X.det().bit_length(),
            monotonic() - t,
            flush=True,
        )
        B = R(H) * R(X).inv() * R(S)
        Y, d = B.numer_denom()
        assert d == 1
        print(
            "sizes",
            max(x.bit_length() for x in Y.entries()),
            monotonic() - t,
            flush=True,
        )
        W = (R(V) * R(H).inv()).numer_denom()
        assert W[1] == 1
        assert W[0] * Y == Z([r for A in g for r in A[16 * j : 16 * j + 16]])
        print("orbit checked", j, monotonic() - t, flush=True)
        Y, P = Y.lll(transform=True)
        assert abs(P.det()) == 1 and Y == P * B.numer_denom()[0]
        print(
            "reduced",
            j,
            max(x.bit_length() for x in Y.entries()),
            monotonic() - t,
            flush=True,
        )
        out += Y.tolist()
    W = Z(out)
    print("determinant", W.det().bit_length(), monotonic() - t, flush=True)
    save(f"wblock{i}", [[str(z) for z in r] for r in out])
    return W


def spl(m, v):
    d = m.gcd(v)
    n = 1
    while d != 1:
        n *= d
        m //= d
        d = m.gcd(v)
    return n


def findparts(W):
    D = abs(W.det())
    E = W.inv().numer_denom()[1]
    assert D.bit_length() == 165938 and E.bit_length() == 16824
    for p in primerange(2, 200000):
        while D % p == 0:
            D //= p
    _, u, _ = setup(16, 2)
    B = [D]
    for f in read("small_fac11_16_2")[0]:
        q = u(f).norm().norm()
        N = q.a * q.a - 288950584484881 * q.b * q.b
        for y in (N.numerator, N.denominator):
            z = spl(D, y)
            if z != 1:
                B.append(z)
    assert all(x.root(4) ** 4 == x for x in B)
    A = coprime(list(map(int, [spl(E, D)] + [x.root(4) for x in B])))
    assert (
        len(A) == 6 and prod(I(x) ** k for x, k in zip(A, [20, 16, 4, 8, 4, 16])) == D
    )
    assert prod(I(x) ** k for x, k in zip(A, [1, 1, 1, 2, 1, 1])) == spl(E, D)
    save("idxparts", list(map(str, A)))


def modulus(j):
    m = I(read("idxparts")[j])
    if j > 3:
        assert m.root(3) ** 3 == m
        m = m.root(3)
    return m


def radicals(W):
    F = data(16)
    for j, k, d in [(4, 6, 3), (5, 24, 12), (2, 4, 4)]:
        m = modulus(j)
        U = null(W, m)
        assert U.nrows() == k
        T = Z([r for a in F for r in (U * a * U.transpose()).tolist()])
        assert not any(mod(T, m).entries())
        V = null(T / m, m)
        assert V.nrows() == d
        B = mod(V * U, m)
        assert not any(
            mod(
                Z([r for a in F for r in (B * a * B.transpose()).tolist()]), m * m
            ).entries()
        )
        save(f"rad16_{j}", rows(B))
        print("radical", j, m.bit_length(), k, d, flush=True)


def join():
    n = 64
    A = []
    for j in [4, 5, 2]:
        m = modulus(j)
        V = load(read(f"rad16_{j}"))
        piv = [max(t for t, z in enumerate(r) if z) for r in V.tolist()]
        assert len(set(piv)) == V.nrows()
        assert all(
            V[i, k] == (i == u) for i in range(len(piv)) for u, k in enumerate(piv)
        )
        A.append((m, dict(zip(piv, V.tolist()))))
    M = prod(m for m, D in A)
    H = Z(n, n)
    for k in range(n):
        d = prod(m for m, D in A if k in D)
        H[k, k] = M // d
        for t in range(k):
            H[k, t] = (M // d) * (
                sum(D[k][t] * (d // m) * pow(d // m, -1, m) for m, D in A if k in D) % d
            )
    gain = prod(m ** len(D) for m, D in A)
    print("gain", gain.bit_length(), flush=True)
    assert prod(H[j, j] for j in range(n)) * gain == M**n
    L = Z(n, n)
    for k in range(n):
        for t in range(k, -1, -1):
            z = M * (k == t) - sum(L[k, b] * H[b, t] for b in range(t + 1, k + 1))
            assert z % H[t, t] == 0
            L[k, t] = z // H[t, t]
    assert L * H == Z([[M * (i == j) for i in range(n)] for j in range(n)])
    save("join16", dict(M=str(M), basis=rows(H), inverse=rows(L), gain=str(gain)))
    print("inverse checked", flush=True)
    return H, M


def test(H, M):
    for j, G in enumerate(data(16)):
        B = H * G * H.transpose()
        assert not any(mod(B, M * M).entries())
        assert all((B[i, i] // (M * M)) % 2 == 0 for i in range(64))
        print(j, max(x.bit_length() for x in (B / (M * M)).entries()), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--resume", action="store_true", help="reuse wblock16 and idxparts")
    args = ap.parse_args()
    if args.resume:
        W = load(read("wblock16"))
    else:
        W = compress(16)
        findparts(W)
    radicals(W)
    test(*join())
