"""Reduce simultaneous integral quadrics by common radicals at primes and composite moduli."""

from trace11 import R, Z, read, save, pack, sys
from math import gcd, isqrt, prod
from itertools import combinations
from flint import nmod_mat
from sympy import primerange


def data(i):
    r = read("trace11_" + str(i))
    G = Z([[int(x) for x in row] for row in r["forms"]])

    def matrix(r):
        P = Z(32, 32)
        v = iter(r)
        for j in range(32):
            for k in range(j, 32):
                P[j, k] = P[k, j] = next(v) * (2 if j == k else 1)
        return P

    rows = [matrix(r) for r in G.tolist()]

    return rows


def hnf(P):
    H = P.hnf()
    return Z([r for r in H.tolist() if any(r)])


def profile(F):
    p = hnf(Z([r for A in F for r in A.tolist()]))
    S = p.snf()
    return [int(S[i, i]) for i in range(S.nrows())]


def kernel(F, p):
    n = F[0].ncols()
    W = nmod_mat([[int(t % p) for t in r] for A in F for r in A.tolist()], p)
    V, d = W.nullspace()
    return Z([[int(V[i, j]) for i in range(n)] for j in range(d)]) if d else None


def step(F, p):
    U = kernel(F, p)
    if U is None:
        return
    B = kernel([(U * A * U.transpose()) / p for A in F], p)
    if B is None:
        return
    V = B * U
    n = V.ncols()
    H = hnf(Z(V.tolist() + [[p * int(i == j) for j in range(n)] for i in range(n)]))
    assert abs(H.det()) == p ** (n - V.nrows())
    return H, V.nrows()


def run(i):
    F = data(i)
    X = R([[int(j == k) for j in range(32)] for k in range(32)])
    D = profile(F)
    print(i, "before", D[-1].bit_length(), flush=True)
    for p in primerange(2, 100000):
        if D[-1] % p:
            continue
        s = 0
        while result := step(F, p):
            H, k = result
            X = R(H) * X / p
            F = [(H * A * H.transpose()) / (p * p) for A in F]
            s += k
        if s:
            print(i, p, s, flush=True)
    T = X.numer_denom()[0].lll(transform=True)[1]
    X = R(T) * X
    F = [T * A * T.transpose() for A in F]
    assert all(
        X * R(A) * X.transpose() == R(B) for A, B in zip(data(i), F, strict=True)
    )
    print("det", [A.det().bit_length() for A in F], flush=True)
    return X, F


def lattice(F, m):
    n = F[0].nrows()
    I = Z([[m * int(i == j) for i in range(n)] for j in range(n)])
    H = hnf(Z(I.tolist() + [[a % m for a in row] for A in F for row in A.tolist()]))
    V, d = (R(H).inv().transpose() * m).numer_denom()
    assert d == 1
    return V


def big(F, m):
    U = lattice(F, m)
    W = [(U * A * U.transpose()) / m for A in F]
    B = lattice(W, m)
    H = (B * U).lll()
    assert m**32 % int(H.det()) == 0
    idx = m**32 // abs(int(H.det()))
    return H, idx


def coprime(A):
    S = set(q for q in A if q > 1)
    while True:
        for a, b in combinations(sorted(S), 2):
            g = gcd(a, b)
            if g > 1:
                S -= {a, b}
                S.update(w for w in (a // g, b // g, g) if w > 1)
                break
        else:
            for a in sorted(S):
                b = isqrt(a)
                if b * b == a:
                    S.remove(a)
                    S.add(b)
                    break
            else:
                return sorted(S)


def minimize(i):
    X, F = run(i)
    D = profile(F)
    E = gcd(*(int(A.det()) for A in F)) // prod(D)
    L = []
    for u, v in zip([1] + D, D + [E * D[-1]]):
        z = v // u
        for p in primerange(2, 100000):
            while z % p == 0:
                z //= p
        if z > 1:
            L.append(z)
    print("blocks", [m.bit_length() for m in coprime(L)], flush=True)
    for m in coprime(L):
        while True:
            H, k = big(F, m)
            if k == 1:
                break
            print(i, m.bit_length(), k.bit_length(), flush=True)
            X = R(H) * X / m
            F = [(H * A * H.transpose()) / (m * m) for A in F]
    T = X.numer_denom()[0].lll(transform=True)[1]
    X = R(T) * X
    F = [T * A * T.transpose() for A in F]
    assert all(
        X * R(A) * X.transpose() == R(B) for A, B in zip(data(i), F, strict=True)
    )
    print("det", [A.det().bit_length() for A in F], flush=True)
    print("profile", [m.bit_length() for m in profile(F)], flush=True)
    return X, F


def norm(F):
    return sum(int(z) ** 2 for A in F for z in A.entries())


def balance(i):
    X, F = minimize(i)
    print("start", norm(F).bit_length(), flush=True)
    for k in range(20):
        M = sum((A * A for A in F), Z(32, 32))
        _, T = M.lll(transform=True, rep="gram")
        G = [T * A * T.transpose() for A in F]
        print("new", k, norm(G).bit_length(), flush=True)
        if norm(G) >= norm(F):
            break
        F = G
        X = R(T) * X
    assert all(
        X * R(A) * X.transpose() == R(B) for A, B in zip(data(i), F, strict=True)
    )
    assert X.det() != 0
    print(
        "matrix bits", max(t.bit_length() for A in F for t in A.entries()), flush=True
    )
    save(
        f"bal11_{i}",
        dict(X=pack(X.tolist()), forms=[[str(z) for z in A.entries()] for A in F]),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    balance(int(sys.argv[1]))
