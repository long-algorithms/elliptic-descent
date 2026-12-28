"""Discovery of integral octic models and simultaneous quadratic reductions.

The compact certificate verifier local11.py is independent of this search.
Run in a dedicated process from the research directory, after shrink11.py.
"""

from trace11 import prep, R, Z, read, flatten, save, pack
from short11 import dual
from shrink11 import hnf, profile, kernel
from flint import fmpq as Q, nmod_mat as Mat
from cypari2 import Pari
import sys
from math import gcd, prod
from random import Random

gp = Pari()
gp.allocatemem(512 * 1024**2, silent=True)


def rational(rows):
    return R([[Q(x[0]) for x in r] for r in rows])


def mat(r):
    return gp.matrix(r.nrows(), r.ncols(), [int(z) for z in r.entries()])


def bits(X):
    return max(a.bit_length() for a in X.entries())


def mats(i):
    return [Z(32, 32, [int(s) for s in row]) for row in read(f"bal11_{i}")["forms"]]


def basis(i):
    F, unpack, N, H = prep(i)
    e = [unpack([int(h == k) for h in range(4)]) for k in range(4)]
    return [N(x) for x in e] + [N(F(0), x) for x in e]


def mv(row, E):
    return sum((x * a for x, a in zip(E, row, strict=True)), type(E[0])(0))


def center(i):
    """Recover field multiplications stabilizing the rational variable lattice."""
    A = mats(i)
    U = R(A[0]).inv()
    T = R([(R(B) * U).entries() for B in A])
    L, G = dual(T)
    E = basis(i)
    S = rational(read(f"trace11_{i}")["change"])
    M = R([[sum(flatten(x * y)[j] * S[0, j] for j in range(8)) for y in E] for x in E])
    coeff = L * S * M.inv()
    fn = [list(map(str, r)) for r in coeff.tolist()]
    save(f"order11_{i}", fn)
    W = rational(read(f"bal11_{i}")["X"])
    V = R([W.tolist()[0]])
    for row, w in zip(G.tolist(), coeff.tolist()):
        g = Z(32, 32, row)
        t = mv(w, E)
        assert all(
            flatten(mv(V.tolist()[0][k : k + 8], E) * t)
            == (R([row[:32]]) * W).tolist()[0][k : k + 8]
            for k in range(0, 32, 8)
        )
        f = g.minpoly()
        print(i, bits(g), f.degree(), str(f)[:166], flush=True)
        if f.degree() == 8:
            P = gp.Polrev([int(p) for p in f])
            print(
                "disc",
                [
                    (p if abs(p).bit_length() < 45 else abs(p).bit_length(), k)
                    for p, k in gp.factor(gp.poldisc(P), 10**5).python()
                ],
                flush=True,
            )
            save(f"center11_{i}", dict(t=[str(x) for x in w], poly=[str(x) for x in f]))
            break


def number(i):
    d = read(f"center11_{i}")
    E = basis(i)
    t = mv(list(map(Q, d["t"])), E)
    a = type(t)(1)
    powers = []
    for j in range(8):
        powers.append(flatten(a))
        a *= t
    U = R(powers).inv()
    P = gp.Polrev([int(x) for x in d["poly"]])
    assert (R([flatten(a)]) * U).entries() == [-Q(s) for s in d["poly"][:-1]]
    B = R([[Q(z) for z in r] for r in read(f"order11_{i}")]) * U
    disc = Q(int(gp.poldisc(P))) * B.det() ** 2
    print(
        "order disc bits",
        int(disc).bit_length(),
        gp.factor(int(disc), 10**6),
        flush=True,
    )
    print("irreducible", gp.polisirreducible(P), flush=True)
    primes = [
        int(p)
        for p, k in gp.factor(int(disc), 10**6).python()
        if p > 1 and p.bit_length() < 60
    ]
    print("small", primes, flush=True)
    basis0 = gp.nfbasis([P, primes])
    print("pmax", len(basis0), flush=True)
    O = R([[Q(str(r.polcoef(j))) for j in range(8)] for r in basis0])
    C, d = R(B.tolist() + O.tolist()).numer_denom()
    G = (
        R(
            Z(
                [
                    r[::-1]
                    for r in Z([w[::-1] for w in C.tolist()]).hnf().tolist()[:8][::-1]
                ]
            )
        )
        / d
    )
    print(
        "new disc",
        gp.factor(int(Q(int(gp.poldisc(P))) * G.det() ** 2), 10**6),
        flush=True,
    )
    N = gp.nfinit(
        [P, [gp(1)] + [gp.Polrev([gp(str(z)) for z in r]) for r in G.tolist()[1:]]]
    )
    print("nf", N[1], N[2], flush=True)
    assert not len(gp.nfcertify(N))
    V = R([[Q(str(r.polcoef(j))) for j in range(8)] for r in N.nf_get_zk()]) * R(powers)
    save(f"ob11_{i}", pack(V.tolist()))
    return N


def balance(F):
    H = Z([[int(i == j) for i in range(32)] for j in range(32)])

    def size(F):
        return sum(int(t) ** 2 for A in F for t in A.entries())

    for _ in range(8):
        G = sum((A * A for A in F), Z(32, 32))
        _, T = G.lll(transform=True, rep="gram")
        B = [T * A * T.transpose() for A in F]
        if size(B) >= size(F):
            break
        H = T * H
        F = B
    return H, F


def actions(i):
    F = mats(i)
    O = rational(read(f"ob11_{i}"))
    E = basis(i)
    S = rational(read(f"trace11_{i}")["change"])
    M = R([[sum(flatten(x * y)[j] * S[0, j] for j in range(8)) for y in E] for x in E])
    C = O * M * S.inv()
    V = R(F[0]).inv()
    T = R([(R(B) * V).entries() for B in F])
    return [R(32, 32, r) for r in (C * T).tolist()]


def lift(i):
    F = mats(i)
    T = actions(i)
    H, d = R([r for m in T for r in m.tolist()]).numer_denom()
    U = R(hnf(H).lll()) / d
    print(
        "lattice",
        bits(U.numer_denom()[0]),
        "index",
        gp.factor(int(1 / U.det()), 10**6),
        flush=True,
    )
    L, G = dual(R([(U * R(f) * U.transpose()).entries() for f in F]))
    V, B = balance([Z(32, 32, r) for r in G.tolist()])
    U = R(V) * U
    M = [U * m * U.inv() for m in T]
    assert all(A.numer_denom()[1] == 1 for A in M)
    print("matrices", bits(G), max(map(bits, B)), flush=True)
    D = profile(B)
    print("common det", prod(D).bit_length(), gp.factor(prod(D), 10**6), flush=True)
    print("dets", [a.det().bit_length() for a in B])
    print(
        "scalar gcd",
        gp.factor(gcd(*(int(A.det()) for A in B)) // prod(D), 10**6),
        flush=True,
    )
    save(
        f"orderlat11_{i}",
        dict(
            U=pack(U.tolist()),
            L=pack(L.tolist()),
            forms=[[str(z) for z in r.entries()] for r in B],
            actions=[[str(z) for z in r.entries()] for r in M],
        ),
    )


def load(i):
    doc = read(f"orderlat11_{i}")
    F, M = [
        [Z(32, 32, [int(z) for z in row]) for row in doc[u]]
        for u in ("forms", "actions")
    ]
    return F, M, rational(doc["U"]), rational(doc["L"])


def ident(n):
    return Z([[int(j == k) for j in range(n)] for k in range(n)])


def mod(A, p):
    return Mat([[int(x % p) for x in row] for row in A.tolist()], p)


def null(A):
    U, d = A.nullspace()
    return (
        Z([[int(U[j, k]) for j in range(U.nrows())] for k in range(d)]) if d else None
    )


def lin(z, M):
    return sum(
        (int(c) * m for c, m in zip(z, M, strict=True)), Z(M[0].nrows(), M[0].ncols())
    )


def make(O, p):
    return hnf(Z(O.tolist() + (p * ident(32)).tolist())).lll()


def test(A, M, nf, pr):
    """Look for an integral enlargement in the socle at this prime ideal."""
    p, f = int(pr[0]), int(pr[3])
    T = lin(pr[1], M)
    U = kernel(A + [T.transpose()], p)
    if U is None:
        return 0, None
    assert U.nrows() % f == 0
    d = U.nrows() // f
    C = [(U * B * U.transpose()) / p for B in A]
    V = kernel(C, p)
    if V is not None:
        return d, make(V * U, p)
    if d < 2:
        return d, None

    def orbit(x):
        return Z([(x * m).entries() for m in M])

    r = Random(p)
    x = Z([U.tolist()[0]])

    def val(x, y):
        return [int(((x * B * y.transpose())[0, 0] // p) % p) for B in A]

    W = orbit(x)
    assert mod(W, p).rank() == f
    if not any(val(x, x)):
        return d, make(W, p)
    a = Z([val(Z([w]), x) for w in W.tolist()]).transpose()
    red = gp.nfmodprinit(nf, pr)

    def elem(t):
        return gp.nfmodpr(nf, gp.Col(t), red)

    def vec(t):
        return [int(c) % p for c in gp.nfalgtobasis(nf, gp.nfmodprlift(nf, t, red))]

    for j in range(1, 65):
        y = (
            Z([U.tolist()[j]])
            if j < U.nrows()
            else Z([[r.randrange(p) for h in range(U.nrows())]]) * U
        )
        if mod(Z(W.tolist() + y.tolist()), p).rank() == f:
            continue
        b, c = val(x, y), val(y, y)
        if not any(c):
            return d, make(orbit(y), p)
        if p == 2:
            for t in range(1 << 8):
                z = y + Z([[(t >> k) & 1 for k in range(8)]]) * W
                if not any(val(z, z)):
                    return d, make(orbit(z), p)
            if d == 2:
                return d, None
            continue
        R0, n = mod(
            Z([row + [s, t] for row, s, t in zip(a.tolist(), b, c, strict=True)]), p
        ).rref()
        assert n == f

        def solve(k):
            w = [0] * 8
            for row in R0.tolist()[:f]:
                w[next(h for h, t in enumerate(row) if t)] = int(row[k])
            return elem(w)

        h = solve(8)
        delta = h * h - solve(9)
        if gp.issquare(delta):
            t = vec(-h + gp.sqrt(delta))
            z = y + Z([t]) * W
            assert not any(val(z, z))
            return d, make(orbit(z), p)
        if d == 2:
            return d, None
    raise ArithmeticError((p, d))


def transform(H, p, A, M):
    G = [(H * B * H.transpose()) / (p * p) for B in A]
    J, d = (p * R(H).inv()).numer_denom()
    assert d == 1
    return G, [(H * m * J) / p for m in M]


def run(i, nf):
    A, M, U, L = load(i)
    F = A
    X = R(ident(32))
    for p, k in gp.factor(prod(profile(A)), 10**6).python():
        for j, pr in enumerate(gp.idealprimedec(nf, p)):
            s = 0
            while True:
                d, H = test(A, M, nf, pr)
                if H is None:
                    break
                s += 1
                assert abs(H.det()) < p**32
                A, M = transform(H, p, A, M)
                X = R(H) * X / p
            print(p, j, "steps", s, "left", d, flush=True)
    T = X.numer_denom()[0].lll(transform=True)[1]
    X = R(T) * X
    A = [T * B * T.transpose() for B in A]
    V, A = balance(A)
    X = R(V) * X
    assert all(X * R(B) * X.transpose() == R(C) for B, C in zip(F, A))
    print(
        "det",
        A[0].det().bit_length(),
        "residue",
        gp.factor(prod(profile(A)), 10**6),
        flush=True,
    )
    save(
        f"prime11_{i}",
        dict(X=pack(X.tolist()), forms=[[str(z) for z in r.entries()] for r in A]),
    )


def flip(A, M, pr):
    """Switch the two rank-two Jordan blocks and resaturate the equations."""
    p, f = int(pr[0]), int(pr[3])
    T = lin(pr[1], M)
    V = null(mod(Z([(T * B).entries() for B in A]).transpose(), p))
    assert V.nrows() == f
    C = kernel([lin(v, A) for v in V.tolist()], p)
    H = make(C, p)
    assert abs(H.det()) == p ** (2 * f)
    Z0, d = R(H).inv().numer_denom()
    N = [(H * m * Z0) / d for m in M]
    L, G = dual(R([(H * B * H.transpose()).entries() for B in A]))
    assert abs(L.det()) == Q(1, p**f)
    return H, L, [Z(32, 32, row) for row in G.tolist()], N


def compose(X, L, F):
    C = L * R([(X * R(B) * X.transpose()).entries() for B in F])
    T, d = C.numer_denom()
    assert d == 1
    return [Z(32, 32, r) for r in T.tolist()]


def runflip(i, nf):
    F, M, _, _ = load(i)
    X = rational(read(f"prime11_{i}")["X"])
    L = R(ident(8))
    A = compose(X, L, F)
    M = [(X * R(m) * X.inv()).numer_denom()[0] for m in M]
    for p, k in gp.factor(prod(profile(A)), 10**6).python():
        for j, pr in enumerate(gp.idealprimedec(nf, p)):
            d, H = test(A, M, nf, pr)
            assert H is None
            if d == 2:
                print("flip", p, j, flush=True)
                T, Y, A, M = flip(A, M, pr)
                L = Y * L
                X = R(T) * X
                d, H = test(A, M, nf, pr)
                assert H is not None
                A, M = transform(H, p, A, M)
                X = R(H) * X / p
                assert test(A, M, nf, pr) == (0, None)
    T = X.numer_denom()[0].lll(transform=True)[1]
    X = R(T) * X
    A = [T * B * T.transpose() for B in A]
    V, A = balance(A)
    X = R(V) * X
    assert compose(X, L, F) == A
    print(
        "det",
        A[0].det().bit_length(),
        "residue",
        gp.factor(prod(profile(A)), 10**6),
        "max",
        max(map(bits, A)),
        flush=True,
    )
    save(
        f"flip11_{i}",
        dict(
            X=pack(X.tolist()),
            L=pack(L.tolist()),
            forms=[[str(z) for z in r.entries()] for r in A],
        ),
    )


def small(i):
    doc = read(f"flip11_{i}")
    B = [Z(32, 32, [int(z) for z in r]) for r in doc["forms"]]
    X = rational(doc["X"])
    M = load(i)[1]
    V = X.inv()
    actions = []
    for m in M:
        r, d = (X * R(m) * V).numer_denom()
        assert d == 1
        actions.append(r)
    return B, actions


def dualize(i):
    A, M = small(i)
    V = R(A[0]).inv()
    L, G = dual(R([(V * R(a) * V).entries() for a in A]))
    T, B = balance([Z(32, 32, row) for row in G.tolist()])
    N = [T * m.transpose() * T.inv(integer=True) for m in M]
    print(
        "dual",
        max(map(bits, B)),
        B[0].det().bit_length(),
        gp.factor(prod(profile(B)), 10**5),
        flush=True,
    )
    # action on the value lattice from U*B
    C = R([a.entries() for a in B])
    J = C.transpose() * (C * C.transpose()).inv()
    Y = []
    for m in N:
        D = R([(m * a).entries() for a in B])
        s, d = (D * J).numer_denom()
        assert d == 1 and R(s) * C == D
        Y.append(s)

    def val(v):
        return Z([[(v * b * v.transpose())[0, 0]] for b in B])

    def norm(v):
        w = val(v)
        return abs(int(Z([(m * w).entries() for m in Y]).det()))

    print("norms", [norm(Z([r])).bit_length() for r in ident(32).tolist()[:8]])
    for v in ident(32).tolist()[:3]:
        print(gp.factor(norm(Z([v])), 1000))
    save(
        f"dual11_{i}",
        dict(
            T=pack(R(T).tolist()),
            L=pack(L.tolist()),
            forms=[[str(z) for z in r.entries()] for r in B],
            values=[[str(z) for z in r.entries()] for r in Y],
        ),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    i = int(sys.argv[1])
    center(i)
    nf = number(i)
    lift(i)
    run(i, nf)
    runflip(i, nf)
    dualize(i)
